!> \file mo_zarr.F90
!> \copydoc mo_zarr

!> \brief Spatial windows in unsharded Zarr v3 directory stores.
!! \details All selections are one-based in Fortran (x,y[,z],time) order.
!! The caller owns the grid. Fields own their handles and local time buffers.
!! Only the metadata owner creates arrays. All ranks open them after publication.
!> \ingroup f_io
module mo_zarr
  use mo_kind, only: i4, i8, sp, dp
  use mo_constants, only: nodata_dp
  use mo_forces_message, only: error_message
  use mo_grid, only: grid_t, cartesian, bottom_up, top_down
  use mo_netcdf_utils, only: var
  use zarr, only: zarr_group, zarr_array, zarr_open_group, zarr_create_group, zarr_ok, &
    zarr_codec_spec, zarr_zstd, zarr_gzip, zarr_blosc
#ifdef MPI
  use mpi_f08, only: MPI_Comm, MPI_COMM_WORLD, MPI_Initialized, MPI_Comm_rank, MPI_Barrier, MPI_Abort, &
    MPI_Comm_size, MPI_Allgather, MPI_INTEGER
#endif
  implicit none
  private
  public :: zarr_field, zarr_dataset, zarr_tile_counts, is_zarr

  !> \brief Handle for one variable, with a reusable buffer for output.
  type zarr_field
    private
    type(zarr_array) :: array
    integer(i4) :: first(2) = 1 !< first global x,y cell
    integer(i4) :: records = 0 !< total time records
    real(dp), allocatable :: block(:,:,:,:) !< x, y, layer, time within current chunk
  contains
    procedure :: open => field_open
    procedure :: read => field_read
    procedure :: put => field_put
  end type

  !> \brief Group and the common time axis of a regular gridded dataset.
  type zarr_dataset
    private
    type(zarr_group) :: root
    integer(i4) :: first(2) = 1 !< first global x,y cell
    integer(i4) :: extent(2) !< global x,y dimensions
    integer(i4) :: chunks(3) !< x,y,time chunk shape
    integer(i4) :: rank = 0 !< MPI process index
    logical :: parallel = .false. !< collective store creation
#ifdef MPI
    type(MPI_Comm) :: comm
#endif
    integer(i4), allocatable :: time(:) !< time stamps in CF units
    integer(i4), allocatable :: bounds(:,:) !< interval bounds (2,time)
  contains
    procedure :: open => dataset_open
    procedure :: create => dataset_create
    procedure :: publish => dataset_publish
    procedure :: stamp => dataset_stamp
    procedure :: finish => dataset_finish
    procedure :: layer_attribute
  end type

contains

  !> \brief Identify a directory store by its suffix.
  pure logical function is_zarr(path)
    character(*), intent(in) :: path !< file or directory name
    integer :: n
    n = len_trim(path)
    is_zarr = .false.
    if (n >= 5) is_zarr = path(n-4:n) == ".zarr"
  end function

  !> \brief Stop the job on a failed operation, including errors before a barrier.
  subroutine check(stat, message)
    integer, intent(in) :: stat
    character(:), allocatable, intent(in) :: message
#ifdef MPI
    logical :: active
    integer :: ierr
#endif
    if (stat == zarr_ok) return
#ifdef MPI
    call MPI_Initialized(active, ierr)
    if (active) then
      if (allocated(message)) write(*,'(a)') "Zarr: "//message
      call MPI_Abort(MPI_COMM_WORLD, stat, ierr)
    end if
#endif
    if (allocated(message)) call error_message("Zarr: ", message)
    call error_message("Zarr operation failed")
  end subroutine

  !> \brief Read the compact per-chunk mask histogram used for partition planning.
  subroutine zarr_tile_counts(path, name, cells, extent, chunks)
    character(*), intent(in) :: path !< store path
    character(*), intent(in) :: name !< reference field
    integer(i4), allocatable, intent(out) :: cells(:,:) !< active cells per spatial chunk
    integer(i4), intent(out) :: extent(2) !< global x,y dimensions
    integer(i4), intent(out) :: chunks(3) !< x,y,time chunk dimensions
    type(zarr_group) :: root
    type(zarr_array) :: a
    character(:), allocatable :: msg
    integer(i8), allocatable :: dims(:)
    integer :: stat
    call zarr_open_group(path, root, stat, msg)
    call check(stat, msg)
    call root%open_array(name, a, stat, msg)
    call check(stat, msg)
    dims = a%shape()
    if (size(dims) /= 3 .or. size(a%shards()) /= 0) call error_message("Expected unsharded x,y,time array")
    extent = int(dims(:2), i4)
    chunks = int(a%chunks(), i4)
    call root%open_array("tile_cells", a, stat, msg)
    call check(stat, msg)
    dims = (extent - 1) / chunks(:2) + 1
    if (any(a%shape() /= dims)) call error_message("Invalid tile_cells dimensions")
    allocate(cells(dims(1),dims(2)))
    call a%read(cells, stat, msg)
    call check(stat, msg)
    if (any(cells < 0) .or. any(cells > product(chunks(:2)))) call error_message("Invalid tile counts")
  end subroutine

  !> \brief Open a regular grid and decode its integer CF time coordinates.
  subroutine dataset_open(self, path, grid, init_grid, times, bounds, units, start, cnt)
    class(zarr_dataset), intent(out) :: self !< current handle
    character(*), intent(in) :: path !< directory path
    type(grid_t), intent(inout) :: grid !< caller-owned local grid
    logical, intent(in) :: init_grid !< initialize geometry from the mask
    integer(i4), allocatable, intent(out) :: times(:) !< CF time stamps
    integer(i4), allocatable, intent(out) :: bounds(:,:) !< time intervals
    character(:), allocatable, intent(out) :: units !< CF units
    integer(i4), optional, intent(in) :: start(2) !< one-based x,y origin
    integer(i4), optional, intent(in) :: cnt(2) !< x,y shape
    type(zarr_array) :: a
    character(:), allocatable :: msg
    integer :: stat, n, direction
    integer(i4), allocatable :: mask(:,:)
    real(dp), allocatable :: x(:), y(:)
    real(dp) :: dx, x0, y0
    call zarr_open_group(path, self%root, stat, msg)
    call check(stat, msg)
    call read_axis(self%root, "x", x)
    call read_axis(self%root, "y", y)
    self%extent = [size(x),size(y)]
    if (present(start).neqv.present(cnt)) call error_message("Zarr: supply both start and cnt")
    if (present(start)) self%first = start
    n = size(x)
    dx = x(2)-x(1)
    if (dx <= 0 .or. any(abs(x(2:)-x(:n-1)-dx) > 1.e-5_dp)) call error_message("Invalid Zarr x axis")
    n = size(y)
    direction = merge(bottom_up, top_down, y(2)>y(1))
    if (any(abs(y(2:)-y(:n-1)-sign(dx,y(2)-y(1))) > 1.e-5_dp)) call error_message("Invalid Zarr y axis")
    block
      integer(i4) :: local(2), last(2)
      local = self%extent
      if (present(cnt)) local = cnt
      last = self%first + local - 1
      if (any(self%first < 1) .or. any(local < 1) .or. any(last > self%extent)) call error_message("Invalid Zarr window")
      x0 = x(self%first(1)) - dx/2
      y0 = min(y(self%first(2)),y(last(2))) - dx/2
      if (init_grid) then
        call self%root%open_array("mask", a, stat, msg)
        call check(stat, msg)
        allocate(mask(local(1),local(2)))
        call a%read(mask, stat, msg, start=int(self%first,i8))
        call check(stat, msg)
        call grid%init(local(1),local(2),x0,y0,dx,cartesian,mask/=0,direction)
      else
        if (any(local /= [grid%nx,grid%ny]) .or. grid%y_direction /= direction .or. &
            maxval(abs([x0-grid%xllcorner,y0-grid%yllcorner,dx-grid%cellsize])) > 1.e-5_dp) &
          call error_message("Zarr input grid mismatch: ",path)
      end if
    end block
    call self%root%open_array("time", a, stat, msg)
    call check(stat, msg)
    call a%get_attribute("units",units,stat,msg)
    call check(stat, msg)
    n = int(a%size(),i4)
    if (n < 1) call error_message("Empty Zarr time axis")
    allocate(times(n),bounds(2,n))
    call a%read(times,stat,msg)
    call check(stat,msg)
    call self%root%open_array("time_bnds", a, stat, msg)
    call check(stat,msg)
    call a%read(bounds,stat,msg)
    call check(stat,msg)
    if (any(bounds(1,2:) /= bounds(2,:n-1)) .or. any(bounds(1,:) >= bounds(2,:)) .or. &
        any(times < bounds(1,:)) .or. any(times > bounds(2,:))) call error_message("Invalid Zarr time bounds")
    self%time = times
  end subroutine

  subroutine read_axis(root, name, axis)
    type(zarr_group), intent(in) :: root
    character(*), intent(in) :: name !< array name
    real(dp), allocatable, intent(out) :: axis(:)
    type(zarr_array) :: a
    integer :: stat
    character(:), allocatable :: msg
    call root%open_array(name,a,stat,msg)
    call check(stat,msg)
    if (a%rank() /= 1 .or. a%size() < 2) call error_message("Expected regular axis: ",name)
    allocate(axis(a%size()))
    call a%read(axis,stat,msg)
    call check(stat,msg)
  end subroutine

  !> \brief Open a field after its metadata is complete.
  subroutine field_open(self, ds, name, grid, layers, writing)
    class(zarr_field), intent(out) :: self !< current handle
    type(zarr_dataset), intent(in) :: ds !< parent dataset
    character(*), intent(in) :: name !< array name
    type(grid_t), intent(in) :: grid !< local grid
    integer(i4), intent(in) :: layers !< zero for an unlayered variable
    logical, intent(in) :: writing !< allocate output buffers
    character(:), allocatable :: msg, names(:)
    integer(i8), allocatable :: dims(:), chunk(:)
    integer :: stat
    call ds%root%open_array(name,self%array,stat,msg)
    call check(stat,msg)
    self%first = ds%first
    self%records = size(ds%time)
    dims = self%array%shape()
    names = self%array%dimension_names()
    chunk = self%array%chunks()
    if (self%array%data_type() /= "float32" .and. self%array%data_type() /= "float64") &
      call error_message("Expected floating-point Zarr array: ",name)
    if (self%array%has_attribute("scale_factor") .or. self%array%has_attribute("add_offset")) &
      call error_message("Packed Zarr fields must be decoded before input: ",name)
    if (size(dims) /= merge(4,3,layers>0) .or. size(self%array%shards()) /= 0) call error_message("Invalid rank or shards: ",name)
    if (any(dims(:2) /= ds%extent) .or. dims(size(dims)) /= self%records .or. &
        any(names(:2) /= ["x","y"]) .or. names(size(dims)) /= "time") call error_message("Invalid axes: ",name)
    if (layers > 0 .and. dims(3) /= layers) call error_message("Invalid layer count: ",name)
    if (any(mod(self%first-1,chunk(:2)) /= 0) .or. &
        any(mod(self%first-1+[grid%nx,grid%ny],chunk(:2)) /= 0 .and. self%first-1+[grid%nx,grid%ny] /= ds%extent)) &
      call error_message("Window splits a Zarr chunk: ",name)
    if (writing) allocate(self%block(grid%nx,grid%ny,max(1,layers),ds%chunks(3)))
  end subroutine

  !> \brief Read a local rectangle, optionally including multiple time steps.
  subroutine field_read(self, data, start, cnt)
    class(zarr_field), intent(in) :: self !< current handle
    class(*), contiguous, intent(inout) :: data(..) !< destination plane or time block
    integer(i4), intent(in) :: start(:) !< first x,y,time sample
    integer(i4), intent(in) :: cnt(:) !< selection extent
    character(:), allocatable :: msg
    integer :: stat
    select rank(data)
    rank(2)
      select type(data)
      type is(real(dp))
        call self%array%read(data,stat,msg,int(start,i8),int(cnt,i8))
      type is(real(sp))
        call self%array%read(data,stat,msg,int(start,i8),int(cnt,i8))
      class default
        call error_message("Zarr input requires real data")
      end select
    rank(3)
      select type(data)
      type is(real(dp))
        call self%array%read(data,stat,msg,int(start,i8),int(cnt,i8))
      type is(real(sp))
        call self%array%read(data,stat,msg,int(start,i8),int(cnt,i8))
      class default
        call error_message("Zarr input requires real data")
      end select
    rank default
      call error_message("Expected a Zarr field or time block")
    end select
    call check(stat,msg)
  end subroutine

  !> \brief Reject missing, overlapping or shared chunks before publishing metadata.
  subroutine validate_window(self,grid)
    class(zarr_dataset), intent(in) :: self !< current handle
    type(grid_t), intent(in) :: grid !< local grid
    integer(i4) :: last(2)
#ifdef MPI
    integer :: ierr, n, i, j
    integer(i4), allocatable :: boxes(:,:)
    integer(i8) :: area
#endif
    last = self%first - 1 + [grid%nx,grid%ny]
    if (any(mod(self%first-1,self%chunks(:2)) /= 0) .or. &
        any(mod(last,self%chunks(:2)) /= 0 .and. last /= self%extent)) call error_message("Output cuts through a chunk")
#ifdef MPI
    if (.not.self%parallel) return
    call MPI_Comm_size(self%comm,n,ierr)
    allocate(boxes(4,n))
    call MPI_Allgather([self%first,last],4,MPI_INTEGER,boxes,4,MPI_INTEGER,self%comm,ierr)
    area = 0_i8
    do i=1,n
      area = area + product(int(boxes(3:4,i)-boxes(1:2,i)+1,i8))
      do j=1,i-1
        if (all(boxes(1:2,i) <= boxes(3:4,j)) .and. all(boxes(1:2,j) <= boxes(3:4,i))) &
          call error_message("Overlapping MPI output windows")
      end do
    end do
    if (area /= product(int(self%extent,i8))) call error_message("Incomplete MPI output domain")
#endif
  end subroutine

  !> \brief Predeclare a finite time axis and all spatial arrays on the owner.
  subroutine dataset_create(self,path,grid,vars,units,records,start,extent,chunks,layer,vertices,positive_up,parallel, &
#ifdef MPI
                            comm, &
#endif
                            compression)
    class(zarr_dataset), intent(out) :: self !< current handle
    character(*), intent(in) :: path !< store path
    character(*), intent(in) :: units !< CF time units
    type(grid_t), intent(in) :: grid !< local grid
    type(var), intent(in) :: vars(:) !< field definitions
    integer(i4), intent(in) :: records !< total output times, including the final partial block
    integer(i4), optional, intent(in) :: start(2) !< one-based first cell
    integer(i4), optional, intent(in) :: extent(2) !< global shape
    integer(i4), optional, intent(in) :: chunks(3) !< spatial and temporal chunk dimensions
    real(dp), optional, intent(in) :: layer(:) !< vertical coordinates
    real(dp), optional, intent(in) :: vertices(:) !< layer interfaces
    logical, intent(in) :: positive_up !< vertical axis direction
    logical, intent(in) :: parallel !< collective creation
#ifdef MPI
    type(MPI_Comm), optional, intent(in) :: comm !< borrowed until finish
#endif
    character(*), optional, intent(in) :: compression !< none, zstd, gzip or lz4
    type(zarr_codec_spec), allocatable :: codecs(:)
    type(zarr_array) :: a
    character(:), allocatable :: msg, dtype
    integer :: stat, i, nx, ny, nz
    real(dp) :: x0, y0, dy
    real(dp), allocatable :: axis(:), zb(:,:)
    if (records < 1 .or. grid%coordsys /= cartesian) call error_message("Zarr requires a projected grid and positive record count")
    self%parallel = parallel
#ifdef MPI
    if (parallel) then
      self%comm = MPI_COMM_WORLD
      if (present(comm)) self%comm = comm
      call MPI_Comm_rank(self%comm,self%rank,stat)
    end if
#else
    if (parallel) call error_message("Zarr: parallel creation requires FORCES_WITH_MPI")
#endif
    self%extent = [grid%nx,grid%ny]
    if (present(start)) self%first = start
    if (present(extent)) self%extent = extent
    self%chunks = [32,32,24]
    if (present(chunks)) self%chunks = chunks
    if (any(self%chunks < 1) .or. any(self%first < 1) .or. any(self%first-1+[grid%nx,grid%ny] > self%extent)) &
      call error_message("Invalid output window or chunk size")
    call validate_window(self,grid)
    self%chunks(3) = min(records,self%chunks(3))
    allocate(self%time(records),self%bounds(2,records))
    if (self%rank /= 0) return
    if (present(compression)) then
      select case(compression)
      case("none")
        allocate(codecs(0))
      case("gzip")
        codecs = [zarr_gzip(level=6)]
      case("zstd")
        codecs = [zarr_zstd()]
      case("lz4")
        codecs = [zarr_blosc(cname="lz4",shuffle="shuffle")]
      case default
        call error_message("Unknown Zarr compressor: ",compression)
      end select
    end if
    call zarr_create_group(path,self%root,stat,msg,zarr_format=3)
    call check(stat,msg)
    nx = self%extent(1)
    ny = self%extent(2)
    x0 = grid%xllcorner - (self%first(1)-1)*grid%cellsize
    dy = merge(1,-1,grid%y_direction==bottom_up)*grid%cellsize
    y0 = grid%yllcorner - (self%first(2)-1)*dy
    if (dy < 0) y0 = y0 + grid%ny*grid%cellsize
    axis = [(x0+(i-0.5_dp)*grid%cellsize,i=1,nx)]
    call create_axis(self%root,"x",axis,"m")
    axis = [(y0+(i-0.5_dp)*dy,i=1,ny)]
    call create_axis(self%root,"y",axis,"m")
    call self%root%create_array("time",a,"int32",[records],[records],stat,msg,dimension_names=["time"])
    call check(stat,msg)
    call attribute(a,"units",units)
    call attribute(a,"bounds","time_bnds")
    call attribute(a,"axis","T")
    call attribute(a,"standard_name","time")
    call attribute(a,"long_name","time")
    call self%root%create_array("time_bnds",a,"int32",[2,records],[2,records],stat,msg,dimension_names=["bnds","time"])
    call check(stat,msg)
    if (present(layer)) then
      nz = size(layer)
      call create_axis(self%root,"z",layer,"",a)
      call attribute(a,"positive",merge("up  ","down",positive_up))
      call attribute(a,"bounds","z_bnds")
      call attribute(a,"axis","Z")
      call attribute(a,"standard_name","depth")
      allocate(zb(2,nz))
      zb(1,:) = vertices(:nz)
      zb(2,:) = vertices(2:)
      call self%root%create_array("z_bnds",a,"float64",[2,nz],[2,nz],stat,msg,dimension_names=[character(4)::"bnds","z"])
      call check(stat,msg)
      call a%write(zb,stat,msg)
      call check(stat,msg)
    end if
    if (grid%has_aux_coords()) then
      call create_aux(self%root,"lat","degrees_north",self%extent,self%chunks(:2))
      call create_aux(self%root,"lon","degrees_east",self%extent,self%chunks(:2))
    end if
    do i=1,size(vars)
      dtype = "float64"
      if (allocated(vars(i)%dtype)) then
        if (vars(i)%dtype == "f32") dtype = "float32"
        if (vars(i)%dtype /= "f32" .and. vars(i)%dtype /= "f64") call error_message("Zarr output requires a real dtype")
      end if
      if (vars(i)%static .or. allocated(vars(i)%scale_factor)) call error_message("Expected unpacked temporal Zarr field")
      if (vars(i)%layered) then
        call self%root%create_array(vars(i)%name,a,dtype,[nx,ny,nz,records],[self%chunks(:2),1,self%chunks(3)], &
          stat,msg,compressors=codecs,fill_value=nodata_dp,dimension_names=[character(4)::"x","y","z","time"])
      else
        call self%root%create_array(vars(i)%name,a,dtype,[nx,ny,records],self%chunks,stat,msg, &
          compressors=codecs,fill_value=nodata_dp,dimension_names=[character(4)::"x","y","time"])
      end if
      call check(stat,msg)
      call a%set_attribute("_FillValue",nodata_dp,stat,msg)
      call check(stat,msg)
      if (allocated(vars(i)%units)) call attribute(a,"units",vars(i)%units)
      if (allocated(vars(i)%long_name)) call attribute(a,"long_name",vars(i)%long_name)
      if (allocated(vars(i)%standard_name)) call attribute(a,"standard_name",vars(i)%standard_name)
      if (grid%has_aux_coords()) call attribute(a,"coordinates","lat lon")
    end do
  end subroutine

  !> rief Attach application-specific layer metadata on the sole metadata writer.
  subroutine layer_attribute(self,key,value)
    class(zarr_dataset), intent(inout) :: self !< current handle
    character(*), intent(in) :: key !< attribute name
    character(*), intent(in) :: value !< attribute text
    type(zarr_array) :: axis
    integer :: stat
    character(:), allocatable :: msg
    if (self%rank /= 0) return
    call self%root%open_array("z",axis,stat,msg)
    call check(stat,msg)
    call attribute(axis,key,value)
  end subroutine

  subroutine attribute(a,key,value)
    type(zarr_array), intent(inout) :: a
    character(*), intent(in) :: key !< attribute name
    character(*), intent(in) :: value !< attribute text
    character(:), allocatable :: msg
    integer :: stat
    call a%set_attribute(key,trim(value),stat,msg)
    call check(stat,msg)
  end subroutine

  subroutine create_axis(root,name,values,units,handle)
    type(zarr_group), intent(inout) :: root
    character(*), intent(in) :: name, units
    real(dp), intent(in) :: values(:)
    type(zarr_array), optional, intent(out) :: handle
    type(zarr_array) :: a
    integer :: stat
    character(:), allocatable :: msg
    call root%create_array(name,a,"float64",shape(values),shape(values),stat,msg,dimension_names=[name])
    call check(stat,msg)
    call a%write(values,stat,msg)
    call check(stat,msg)
    if (len(units)>0) call attribute(a,"units",units)
    if (present(handle)) handle = a
    if (name=="x" .or. name=="y") then
      block
        real(dp), allocatable :: edges(:,:)
        real(dp) :: half
        call attribute(a,"axis",merge("X","Y",name=="x"))
        call attribute(a,"standard_name","projection_"//name//"_coordinate")
        call attribute(a,"long_name",name//" coordinate of projection")
        call attribute(a,"bounds",name//"_bnds")
        if (size(values)<2) call error_message("Zarr grid requires at least two cells per global axis")
        half = (values(2)-values(1))/2
        allocate(edges(2,size(values)))
        edges(1,:) = values-half
        edges(2,:) = values+half
        call root%create_array(name//"_bnds",a,"float64",shape(edges),shape(edges),stat,msg, &
          dimension_names=[character(4)::"bnds",name])
        call check(stat,msg)
        call a%write(edges,stat,msg)
        call check(stat,msg)
      end block
    end if
  end subroutine

  subroutine create_aux(root,name,units,dims,chunks)
    type(zarr_group), intent(inout) :: root
    character(*), intent(in) :: name,units
    integer(i4), intent(in) :: dims(2), chunks(2)
    type(zarr_array) :: a
    integer :: stat
    character(:), allocatable :: msg
    call root%create_array(name,a,"float64",dims,chunks,stat,msg,dimension_names=["x","y"])
    call check(stat,msg)
    call attribute(a,"units",units)
    call attribute(a,"long_name",trim(merge("latitude ","longitude",name=="lat")))
    call attribute(a,"standard_name",trim(merge("latitude ","longitude",name=="lat")))
  end subroutine

  !> \brief Wait until metadata is durable before opening shared arrays.
  subroutine dataset_publish(self,path,grid)
    class(zarr_dataset), intent(inout) :: self !< current handle
    character(*), intent(in) :: path !< directory path
    type(grid_t), intent(in) :: grid !< local grid
    integer :: stat
    character(:), allocatable :: msg
    type(zarr_array) :: a
#ifdef MPI
    if (self%parallel) call MPI_Barrier(self%comm,stat)
#endif
    if (self%rank /= 0) then
      call zarr_open_group(path,self%root,stat,msg)
      call check(stat,msg)
    end if
    if (.not.grid%has_aux_coords()) return
    call self%root%open_array("lat",a,stat,msg)
    call check(stat,msg)
    call a%write(grid%lat,stat,msg,start=int(self%first,i8))
    call check(stat,msg)
    call self%root%open_array("lon",a,stat,msg)
    call check(stat,msg)
    call a%write(grid%lon,stat,msg,start=int(self%first,i8))
    call check(stat,msg)
  end subroutine

  !> \brief Save a CF time interval for the owner's final coordinate write.
  subroutine dataset_stamp(self,index,stamp,left,right)
    class(zarr_dataset), intent(inout) :: self !< current handle
    integer(i4), intent(in) :: index !< one-based time index
    integer(i4), intent(in) :: stamp !< CF time value
    integer(i4), intent(in) :: left !< start of interval
    integer(i4), intent(in) :: right !< end of interval
    if (index > size(self%time)) call error_message("Too many Zarr output records")
    self%time(index) = stamp
    self%bounds(:,index) = [left,right]
  end subroutine

  !> \brief Flush whole time chunks, including a shorter final chunk.
  subroutine field_put(self,data,start)
    class(zarr_field), intent(inout) :: self !< current handle
    class(*), intent(in) :: data(:,:) !< unpacked local x,y plane
    integer(i4), intent(in) :: start(:) !< local x,y[,layer],global time
    integer :: slot, layer, t, stat
    character(:), allocatable :: msg
    t = start(size(start))
    layer = 1
    if (size(start)==4) layer = start(3)
    slot = mod(t-1,size(self%block,4))+1
    select type(data)
    type is(real(sp))
      self%block(:,:,layer,slot) = real(data,dp)
    type is(real(dp))
      self%block(:,:,layer,slot) = data
    class default
      call error_message("Expected real output plane")
    end select
    if (layer /= size(self%block,3)) return
    if (slot /= size(self%block,4) .and. t /= self%records) return
    if (size(start)==4) then
      call self%array%write(self%block(:,:,:,:slot),stat,msg,start=int([self%first,1,t-slot+1],i8))
    else
      call self%array%write(self%block(:,:,1,:slot),stat,msg,start=int([self%first,t-slot+1],i8))
    end if
    call check(stat,msg)
  end subroutine

  !> \brief Validate record count and publish the time coordinates once.
  subroutine dataset_finish(self,records)
    class(zarr_dataset), intent(inout) :: self !< current handle
    integer(i4), intent(in) :: records !< number of writes completed
    integer :: stat
    character(:), allocatable :: msg
    type(zarr_array) :: a
    if (records /= size(self%time)) call error_message("Incomplete Zarr output")
    if (self%rank==0) then
      call self%root%open_array("time",a,stat,msg)
      call check(stat,msg)
      call a%write(self%time,stat,msg)
      call check(stat,msg)
      call self%root%open_array("time_bnds",a,stat,msg)
      call check(stat,msg)
      call a%write(self%bounds,stat,msg)
      call check(stat,msg)
    end if
#ifdef MPI
    if (self%parallel) call MPI_Barrier(self%comm,stat)
#endif
  end subroutine
end module mo_zarr
