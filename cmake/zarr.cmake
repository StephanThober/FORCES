# The upstream releases use fpm. Build only their library sources, with
# isolated module output and the int64 JSON feature required for Zarr shapes.
include(FetchContent)
function(forces_zarr_sources name repository tag)
  FetchContent_Declare(${name}
    GIT_REPOSITORY https://github.com/jacobwilliams/${repository}.git
    GIT_TAG ${tag} GIT_SHALLOW TRUE SOURCE_SUBDIR forces-sources-only)
  FetchContent_MakeAvailable(${name})
  file(GLOB_RECURSE files CONFIGURE_DEPENDS "${${name}_SOURCE_DIR}/src/*.[fF]90")
  set(${name}_files "${files}" PARENT_SCOPE)
endfunction()

forces_zarr_sources(json_fortran json-fortran 10.2.0)
forces_zarr_sources(zip_fortran zip-fortran 0.8.0)
forces_zarr_sources(zarr_fortran zarr-fortran 0.2.0)
set_source_files_properties(${json_fortran_files} PROPERTIES COMPILE_DEFINITIONS INT64=1)
add_library(forces_zarr_fortran STATIC ${json_fortran_files} ${zip_fortran_files} ${zarr_fortran_files})
set_target_properties(forces_zarr_fortran PROPERTIES POSITION_INDEPENDENT_CODE ON
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/zarr-modules")
target_include_directories(forces_zarr_fortran PUBLIC "${CMAKE_CURRENT_BINARY_DIR}/zarr-modules")
if(WIN32)
  target_compile_definitions(forces_zarr_fortran PRIVATE ZARR_WINDOWS)
endif()
if(FORCES_WITH_OpenMP)
  target_link_libraries(forces_zarr_fortran PRIVATE project_openmp)
endif()
