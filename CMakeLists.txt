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
set(MOLSCF_GTOINT_PREFIX "${CMAKE_SOURCE_DIR}/extern/gtoint" CACHE PATH "gtoint install prefix")
if(NOT EXISTS "${MOLSCF_GTOINT_PREFIX}")
  # shortcut: git worktrees of this repo have no extern/ (git-ignored) and use the main checkout's install;
  # remove when gtoint has a proper shared install location
  set(MOLSCF_GTOINT_PREFIX "D:/Claude_SCF/extern/gtoint" CACHE PATH "gtoint install prefix" FORCE)
endif()
find_package(gtoint CONFIG REQUIRED PATHS "${MOLSCF_GTOINT_PREFIX}" NO_DEFAULT_PATH)

# glob: several agents add files at the same time; a list here would be a merge point
file(GLOB_RECURSE MOLSCF_SOURCES CONFIGURE_DEPENDS src/*.cpp)
add_library(molscf STATIC ${MOLSCF_SOURCES})
add_library(molscf::molscf ALIAS molscf)
target_include_directories(molscf PUBLIC include)
target_include_directories(molscf PRIVATE src)
target_compile_definitions(molscf PRIVATE MOLSCF_DEFAULT_BASIS_DIR="${CMAKE_SOURCE_DIR}/data/basis")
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

add_executable(run_scf examples/run_scf.cpp)
target_link_libraries(run_scf PRIVATE molscf::molscf)
add_executable(field_scan examples/field_scan.cpp)
target_link_libraries(field_scan PRIVATE molscf::molscf)
add_executable(molscf_bench bench/bench_scf.cpp)
target_include_directories(molscf_bench PRIVATE src)
target_link_libraries(molscf_bench PRIVATE molscf::molscf psapi)
add_executable(molscf_rijk bench/bench_rijk.cpp)
target_include_directories(molscf_rijk PRIVATE src)
target_link_libraries(molscf_rijk PRIVATE molscf::molscf psapi)
target_compile_definitions(molscf_rijk PRIVATE MOLSCF_JK_ORBITALS)
if(gtoint_OPENMP_RUNTIME AND EXISTS "${gtoint_OPENMP_RUNTIME}")
  add_custom_command(TARGET molscf_bench POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${gtoint_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:molscf_bench>")
endif()
if(NOT CMAKE_C_COMPILER_LOADED)  # libxc (above) already enables C
  enable_language(C)
endif()
add_executable(c_api_demo examples/c_api_demo.c)
target_link_libraries(c_api_demo PRIVATE molscf::molscf)
set_target_properties(c_api_demo PROPERTIES LINKER_LANGUAGE CXX)  # molscf is C++ (STL runtime)
add_executable(dft_vs_occ examples/dft_vs_occ.cpp)
target_link_libraries(dft_vs_occ PRIVATE molscf::molscf)
if(gtoint_OPENMP_RUNTIME AND EXISTS "${gtoint_OPENMP_RUNTIME}")
  add_custom_command(TARGET run_scf POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${gtoint_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:run_scf>")
  add_custom_command(TARGET c_api_demo POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${gtoint_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:c_api_demo>")
endif()

if(MOLSCF_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
