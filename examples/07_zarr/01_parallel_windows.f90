!> \file    07_zarr/01_parallel_windows.f90
!> \copydoc parallel_windows
!> \example 07_zarr/01_parallel_windows.f90
!> \details \copydoc parallel_windows

!> \brief Read back exclusive spatial windows and a partial final time chunk.
!! \details Requires MPI and Zarr. Arguments are a new output path, codec,
!! horizontal tile length and time chunk length. No input files are needed.
!! A single rank also supports NetCDF for the baseline measurement.
program parallel_windows
  use mpi_f08
  use mo_kind, only: i4, dp, sp
  use mo_grid, only: grid_t
  use mo_datetime, only: datetime, timedelta
  use mo_grid_io, only: input_dataset, output_dataset, var
  implicit none
  integer :: rank, workers, provided, ierr, tile, block, variant, iteration, method
  character(1024) :: path
  character(32) :: codec, arg
  character(6), parameter :: methods(*) = [character(6) :: "netcdf","none","gzip","zstd","lz4"]
  integer, parameter :: tiles(*) = [32,64,128,64], blocks(*) = [24,24,24,168]
  call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
  if (provided < MPI_THREAD_FUNNELED) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,workers,ierr)
  call get_command_argument(1,path)
  if (trim(path) == "--matrix") then
    if (workers /= 1) error stop "Run the thread matrix with one MPI process"
    do method=1,size(methods)
      do variant=1,size(tiles)
        do iteration=0,5
          write(path,'("trial-",i0,"-",i0,"-",i0)') method,variant,iteration
          path = trim(path)//trim(merge(".nc  ",".zarr",method==1))
          call roundtrip(trim(path),methods(method),tiles(variant),blocks(variant),iteration)
        end do
      end do
    end do
  else
    if (command_argument_count() /= 4) error stop "Expected output path, codec, tile length and block length"
    call get_command_argument(1,path)
    call get_command_argument(2,codec)
    call get_command_argument(3,arg)
    read(arg,*) tile
    call get_command_argument(4,arg)
    read(arg,*) block
    call roundtrip(trim(path),trim(codec),tile,block,1)
  end if
  call MPI_Finalize(ierr)

contains
  !> rief Time one complete store and verify all local values after reopening.
  subroutine roundtrip(path,codec,tile,block,trial)
    character(*), intent(in) :: path, codec
    integer(i4), intent(in) :: tile, block, trial
    type(grid_t), target :: grid
    type(input_dataset) :: reader
    type(output_dataset) :: writer
    type(datetime) :: origin, finish
    type(var) :: fields(1)
    integer(i4) :: first(2), extent(2), nx, ny, i, j, t
    real(sp), allocatable :: plane(:,:), packed(:), loaded(:,:,:)
    real(dp) :: start, elapsed(2), longest(2)
    if (tile < 1 .or. block < 1) error stop "Invalid chunk shape"
    if (workers /= 1 .and. codec=="netcdf") error stop "NetCDF baseline requires one rank"
    extent = [256,128]
    if (mod(extent(1),workers*tile) /= 0) error stop "Each rank needs complete x tiles"
    nx = extent(1)/workers
    ny = extent(2)
    first = [1+rank*nx,1]
    call grid%init(nx,ny,real(first(1)-1,dp),0._dp,1._dp)
    allocate(plane(nx,ny),packed(grid%ncells))
    do j=1,ny
      do i=1,nx
        plane(i,j) = real(first(1)+i-1 + 1000*j,sp)
      end do
    end do
    call grid%pack_into(plane,packed)
    fields(1) = var(name="pre",kind="sp",dtype="f32",units="mm")
    origin = datetime("1984-08-01")
    finish = origin+timedelta(hours=block+1)
    call writer%init(trim(path),grid,fields,start_time=origin,records=block+1, &
      start=first,extent=extent,chunks=[tile,tile,block],parallel=workers>1, &
      compression=trim(codec),deflate_level=0)
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    start = MPI_Wtime()
    do t=1,block+1
      call writer%update("pre",packed+real(t,sp))
      call writer%write(origin+timedelta(hours=t))
    end do
    call writer%close()
    elapsed(1) = MPI_Wtime()-start
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    call reader%init(trim(path),fields,grid,start=first,cnt=[nx,ny])
    start = MPI_Wtime()
    call reader%read_chunk("pre",loaded,origin,finish)
    elapsed(2) = MPI_Wtime()-start
    call reader%close()
    do t=1,block+1
      if (any(loaded(:,:,t) /= plane+real(t,sp))) error stop "Roundtrip mismatch"
    end do
    call MPI_Reduce(elapsed,longest,2,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
    if (rank == 0) write(*,'(a,1x,a,3(1x,i0),2(1x,es16.8))') "FORCES_IO",trim(codec),tile,block,trial,longest
  end subroutine roundtrip
end program parallel_windows
