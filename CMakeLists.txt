cmake_minimum_required(VERSION 3.25)
project(molscf VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(MOLSCF_BUILD_TESTS "Build tests" ON)
option(MOLSCF_WITH_LIBXC "Build libxc (FetchContent) and link it" ON)
set(MOLSCF_ENV_PREFIX "D:/Claude_Integration/.mambaenv/env" CACHE PATH "micromamba env prefix (MKL, Intel OpenMP)")

# gtoint's package config finds MKL (static, lp64, intel_thread) and carries the OpenMP flags + libiomp5md
# through gtoint::gtoint; point it at our env instead of the path it was built with.
set(MKL_DIR "${MOLSCF_ENV_PREFIX}/Library/lib/cmake/mkl" CACHE PATH "MKL CMake package directory")
find_package(gtoint CONFIG REQUIRED PATHS "${CMAKE_SOURCE_DIR}/extern/gtoint" NO_DEFAULT_PATH)

add_library(molscf STATIC src/core/version.cpp)
add_library(molscf::molscf ALIAS molscf)
target_include_directories(molscf PUBLIC include)
target_link_libraries(molscf PUBLIC gtoint::gtoint)
if(MSVC)
  target_compile_options(molscf PRIVATE /W4 /clang:-ffp-contract=off)
  target_compile_definitions(molscf PRIVATE _CRT_SECURE_NO_WARNINGS NOMINMAX)
endif()

if(MOLSCF_WITH_LIBXC)
  enable_language(C)
  include(FetchContent)
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
  set(ENABLE_XHOST OFF CACHE BOOL "" FORCE)          # no -march=native in the object files
  set(ENABLE_FORTRAN OFF CACHE BOOL "" FORCE)
  set(ENABLE_PYTHON OFF CACHE BOOL "" FORCE)
  set(DISABLE_KXC ON CACHE BOOL "" FORCE)            # vxc + fxc stay
  set(DISABLE_LXC ON CACHE BOOL "" FORCE)
  set(CMAKE_POLICY_VERSION_MINIMUM 3.5)              # libxc declares cmake_minimum_required 3.1
  set(_shared ${BUILD_SHARED_LIBS})
  set(BUILD_SHARED_LIBS OFF)
  FetchContent_Declare(libxc URL "https://gitlab.com/libxc/libxc/-/archive/6.2.2/libxc-6.2.2.tar.gz")
  FetchContent_MakeAvailable(libxc)
  set(BUILD_SHARED_LIBS ${_shared})
  target_include_directories(molscf PUBLIC "${libxc_SOURCE_DIR}/src" "${libxc_BINARY_DIR}/src" "${libxc_BINARY_DIR}")  # not on xc: its install export rejects source-tree paths
  target_link_libraries(molscf PUBLIC xc)
  target_compile_definitions(molscf PUBLIC MOLSCF_WITH_LIBXC=1)
endif()

if(MOLSCF_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
