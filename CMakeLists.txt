cmake_minimum_required(VERSION 3.25)
project(dusk VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# As a subproject (add_subdirectory from NoSpherA2) only the library is built by default.
option(DUSK_BUILD_TESTS "Build tests" ${PROJECT_IS_TOP_LEVEL})
option(DUSK_BUILD_PROGRAMS "Build the example and benchmark programs" ${PROJECT_IS_TOP_LEVEL})
option(DUSK_WITH_LIBXC "Build libxc (FetchContent) and link it" ON)
# for a parent that ships an executable without this source tree: install this directory, then set_basis_directory()
set(DUSK_BASIS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/basis" CACHE INTERNAL "DUSK's basis set directory")

if(TARGET bite::bite)
  # the parent added BITE's source tree before this one: MKL, OpenMP and the C runtime are the parent's choice
  set(bite_BLAS "${BITE_BLAS}")
else()
  set(DUSK_ENV_PREFIX "D:/Claude_Integration/.mambaenv/env" CACHE PATH "micromamba env prefix (MKL, Intel OpenMP)")
  # bite's package config finds MKL (static, lp64, intel_thread) and carries the OpenMP flags + libiomp5md
  # through bite::bite; point it at our env instead of the path it was built with.
  if(WIN32)
    set(MKL_DIR "${DUSK_ENV_PREFIX}/Library/lib/cmake/mkl" CACHE PATH "MKL CMake package directory")
  else()
    set(MKL_DIR "${DUSK_ENV_PREFIX}/lib/cmake/mkl" CACHE PATH "MKL CMake package directory")
  endif()
  set(DUSK_BITE_PREFIX "${CMAKE_CURRENT_SOURCE_DIR}/extern/bite" CACHE PATH "bite install prefix")
  if(NOT EXISTS "${DUSK_BITE_PREFIX}")
    # shortcut: git worktrees of this repo have no extern/ (git-ignored) and use the main checkout's install;
    # remove when bite has a proper shared install location
    set(DUSK_BITE_PREFIX "D:/Claude_SCF/extern/bite" CACHE PATH "bite install prefix" FORCE)
  endif()
  find_package(bite CONFIG REQUIRED PATHS "${DUSK_BITE_PREFIX}" NO_DEFAULT_PATH)
endif()

# glob: several agents add files at the same time; a list here would be a merge point
file(GLOB_RECURSE DUSK_SOURCES CONFIGURE_DEPENDS src/*.cpp)
add_library(dusk STATIC ${DUSK_SOURCES})
add_library(dusk::dusk ALIAS dusk)
target_include_directories(dusk PUBLIC include)
target_include_directories(dusk PRIVATE src)
target_compile_definitions(dusk PRIVATE DUSK_DEFAULT_BASIS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/basis")
target_link_libraries(dusk PUBLIC bite::bite)
# cblas / LAPACKE come through bite::bite (src/core/blas.hpp): MKL, or our own OpenBLAS where there is no MKL (Apple silicon)
if(bite_BLAS STREQUAL "MKL")
  target_compile_definitions(dusk PUBLIC DUSK_BLAS_MKL)
elseif(bite_BLAS STREQUAL "ACCELERATE")  # macOS; never built so far (docs/TODO.md)
  target_compile_definitions(dusk PUBLIC DUSK_BLAS_ACCELERATE ACCELERATE_NEW_LAPACK)
  target_link_libraries(dusk PUBLIC "-framework Accelerate")
elseif(bite_BLAS STREQUAL "NONE")
  find_package(OpenBLAS CONFIG REQUIRED)  # conda-forge's package sets variables only, no imported target
  target_include_directories(dusk PUBLIC ${OpenBLAS_INCLUDE_DIRS})
  target_link_libraries(dusk PUBLIC ${OpenBLAS_LIBRARIES})
else()
  message(FATAL_ERROR "DUSK needs cblas and LAPACK: build BITE with BITE_BLAS=MKL or ACCELERATE, or NONE for OpenBLAS (it has ${bite_BLAS})")
endif()
if(MSVC)
  target_compile_options(dusk PRIVATE /W4 /clang:-ffp-contract=off)
  target_compile_definitions(dusk PRIVATE _CRT_SECURE_NO_WARNINGS NOMINMAX)
else()
  target_compile_options(dusk PRIVATE -Wall -Wextra -ffp-contract=off)
endif()

if(DUSK_WITH_LIBXC AND TARGET xc)
  # a parent project builds libxc already (NoSpherA2 through occ): one libxc, its headers from the target's directories
  get_target_property(_xc_src xc SOURCE_DIR)
  get_target_property(_xc_bin xc BINARY_DIR)
  target_include_directories(dusk PRIVATE "${_xc_src}/src" "${_xc_bin}/src" "${_xc_bin}")
  target_link_libraries(dusk PUBLIC xc)
  target_compile_definitions(dusk PUBLIC DUSK_WITH_LIBXC=1)
elseif(DUSK_WITH_LIBXC)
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
  target_include_directories(dusk PUBLIC "${libxc_SOURCE_DIR}/src" "${libxc_BINARY_DIR}/src" "${libxc_BINARY_DIR}")  # not on xc: its install export rejects source-tree paths
  target_link_libraries(dusk PUBLIC xc)
  target_compile_definitions(dusk PUBLIC DUSK_WITH_LIBXC=1)
endif()

if(DUSK_BUILD_PROGRAMS)
add_executable(run_scf examples/run_scf.cpp)
target_link_libraries(run_scf PRIVATE dusk::dusk)
add_executable(field_scan examples/field_scan.cpp)
target_link_libraries(field_scan PRIVATE dusk::dusk)
add_executable(tour examples/tour.cpp)
target_link_libraries(tour PRIVATE dusk::dusk)
add_executable(tour_more examples/tour_more.cpp)
target_link_libraries(tour_more PRIVATE dusk::dusk)
add_executable(dusk_bench bench/bench_scf.cpp)
target_include_directories(dusk_bench PRIVATE src)
target_link_libraries(dusk_bench PRIVATE dusk::dusk $<$<PLATFORM_ID:Windows>:psapi>)
add_executable(dusk_rijk bench/bench_rijk.cpp)
target_include_directories(dusk_rijk PRIVATE src)
target_link_libraries(dusk_rijk PRIVATE dusk::dusk $<$<PLATFORM_ID:Windows>:psapi>)
target_compile_definitions(dusk_rijk PRIVATE DUSK_JK_ORBITALS)
if(bite_OPENMP_RUNTIME AND EXISTS "${bite_OPENMP_RUNTIME}")
  add_custom_command(TARGET dusk_bench POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:dusk_bench>")
endif()
if(NOT CMAKE_C_COMPILER_LOADED)  # libxc (above) already enables C
  enable_language(C)
endif()
add_executable(c_api_demo examples/c_api_demo.c)
target_link_libraries(c_api_demo PRIVATE dusk::dusk)
set_target_properties(c_api_demo PROPERTIES LINKER_LANGUAGE CXX)  # dusk is C++ (STL runtime)
add_executable(c_tour examples/c_tour.c)
target_link_libraries(c_tour PRIVATE dusk::dusk)
set_target_properties(c_tour PROPERTIES LINKER_LANGUAGE CXX)
add_executable(dft_vs_occ examples/dft_vs_occ.cpp)
target_link_libraries(dft_vs_occ PRIVATE dusk::dusk)
if(bite_OPENMP_RUNTIME AND EXISTS "${bite_OPENMP_RUNTIME}")
  add_custom_command(TARGET run_scf POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:run_scf>")
  add_custom_command(TARGET tour POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:tour>")
  add_custom_command(TARGET tour_more POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:tour_more>")
  add_custom_command(TARGET c_tour POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:c_tour>")
  add_custom_command(TARGET c_api_demo POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:c_api_demo>")
endif()
endif()  # DUSK_BUILD_PROGRAMS

if(DUSK_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
