cmake_minimum_required(VERSION 3.18.0)

project(ICONBindings
  LANGUAGES CXX Fortran   # ragnarok declares Fortran (its Fortran bindings are always built)
  DESCRIPTION "ICON AES one-moment microphysics Python bindings for SDM-1D-KiD"
)

message(STATUS "ICONBindings source from ICONBindings_SOURCE_DIR: ${ICONBindings_SOURCE_DIR}")
message(STATUS "ICONBindings build in ICONBindings_BINARY_DIR: ${ICONBindings_BINARY_DIR}")

# ragnarok options: only the python bindings, no standalone (NetCDF) or tests (GTest)
set(RGK_ENABLE_PYTHON_BINDINGS ON)
set(RGK_ENABLE_STANDALONE OFF)
set(RGK_ENABLE_SINGLE_PRECISION OFF)
set(BUILD_TESTING OFF)

# fetch icon-model but only configure its ragnarok/ subdirectory
include(FetchContent)
set(icon_source_dir "${FETCHCONTENT_BASE_DIR}/ragnarok-src")
set(FETCHCONTENT_SOURCE_DIR_KOKKOS "${icon_source_dir}/externals/kokkos")
set(FETCHCONTENT_SOURCE_DIR_MTIME "${icon_source_dir}/externals/mtime")
set(FETCHCONTENT_SOURCE_DIR_MEMMAN "${icon_source_dir}/externals/memman")
set(FETCHCONTENT_SOURCE_DIR_ICONMATH "${icon_source_dir}/externals/iconmath")
FetchContent_Declare(
  ragnarok
  GIT_REPOSITORY https://gitlab.dkrz.de/icon/icon-model.git
  GIT_TAG icon-2026.10-public
  GIT_SUBMODULES externals/kokkos externals/mtime externals/memman externals/iconmath
  GIT_SHALLOW TRUE
  SOURCE_SUBDIR ragnarok
)
FetchContent_MakeAvailable(ragnarok)
message(STATUS "ICON version release-2026.10-public, installation in: ${ragnarok_BINARY_DIR}")

# print default compiler flags
message(STATUS "ICON primary CMAKE_CXX_FLAGS: ${CMAKE_CXX_FLAGS}")
