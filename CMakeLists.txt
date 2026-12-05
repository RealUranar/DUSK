cmake_minimum_required(VERSION 3.25)
project(dusk VERSION 0.0.1 LANGUAGES CXX)
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# As a subproject (add_subdirectory from NoSpherA2) only the library is built by default.
# shared library: only the C interface (include/dusk/dusk.h) is exported, so tests and programs (C++ API) need the static one
if(DEFINED BUILD_SHARED_LIBS)
  set(_dusk_shared_default ${BUILD_SHARED_LIBS})
else()
  set(_dusk_shared_default OFF)
endif()
option(DUSK_SHARED "Build DUSK as a shared library exporting the C interface only" ${_dusk_shared_default})
if(DUSK_SHARED)
  set(_dusk_top_default OFF)
else()
  set(_dusk_top_default ${PROJECT_IS_TOP_LEVEL})
endif()
option(DUSK_BUILD_TESTS "Build tests" ${_dusk_top_default})
option(DUSK_BUILD_PROGRAMS "Build the example and benchmark programs" ${_dusk_top_default})
option(DUSK_INSTALL "Generate install rules and the package config" ${PROJECT_IS_TOP_LEVEL})
option(DUSK_WITH_LIBXC "Build libxc (FetchContent) and link it" ON)
# for a parent that ships an executable without this source tree: install this directory, then set_basis_directory()
set(DUSK_BASIS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/basis" CACHE INTERNAL "DUSK's basis set directory")

# BITE, in this order: a bite::bite target of the parent (NoSpherA2 adds BITE before DUSK), an installed BITE in
# DUSK_BITE_PREFIX (or bite_DIR), the submodule extern/bite-src built as a subproject.
set(DUSK_BITE_PREFIX "" CACHE PATH "installed BITE to use instead of the submodule extern/bite-src (empty: the submodule)")
# prefix holding MKL's CMake package (micromamba env, oneAPI); the environment variable of the same name is the default
set(_dusk_env_default "")
if(DEFINED ENV{DUSK_ENV_PREFIX})
  set(_dusk_env_default "$ENV{DUSK_ENV_PREFIX}")
endif()
set(DUSK_ENV_PREFIX "${_dusk_env_default}" CACHE PATH "prefix holding MKL's CMake package (lib/cmake/mkl; Windows Library/lib/cmake/mkl)")
if(TARGET bite::bite)
  # the parent added BITE's source tree before this one: MKL, OpenMP and the C runtime are the parent's choice
  set(bite_BLAS "${BITE_BLAS}")
  get_target_property(bite_OPENMP_RUNTIME bite::bite BITE_OPENMP_RUNTIME_DLL)
  message(STATUS "DUSK: BITE from the parent project's bite::bite target")
elseif(NOT DUSK_BITE_PREFIX AND NOT bite_DIR AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/extern/bite-src/CMakeLists.txt")
  # the submodule, with the choices tools/build.sh made for an installed BITE (cache: -DBITE_...=... wins).
  # As a subproject BITE builds only its library (tests, benchmarks and the libcint reference default to OFF).
  set(BITE_BUILD_SHARED OFF CACHE BOOL "")  # static even with BUILD_SHARED_LIBS=ON: a shared DUSK carries BITE inside
  if(APPLE)
    set(BITE_OPENMP SYSTEM CACHE STRING "")
    set(BITE_BLAS ACCELERATE CACHE STRING "")
  elseif(DUSK_ENV_PREFIX)
    set(BITE_OPENMP IOMP CACHE STRING "")
    set(BITE_BLAS MKL CACHE STRING "")
    # BITE and MKL's package cache paths found in the env (MKL_DIR, MKL_INCLUDE, BITE_IOMP_LIB, ...): a changed
    # DUSK_ENV_PREFIX would leave the subproject on the old env without a word, so stop instead
    if(DEFINED _DUSK_BITE_ENV_SEED AND NOT _DUSK_BITE_ENV_SEED STREQUAL DUSK_ENV_PREFIX
       AND BITE_ENV_PREFIX STREQUAL _DUSK_BITE_ENV_SEED)
      message(FATAL_ERROR "DUSK_ENV_PREFIX changed from '${_DUSK_BITE_ENV_SEED}' to '${DUSK_ENV_PREFIX}', but the BITE "
                          "subproject cached its MKL and OpenMP paths from the old env: use a fresh build directory.")
    endif()
    set(BITE_ENV_PREFIX "${DUSK_ENV_PREFIX}" CACHE PATH "")
    set(_DUSK_BITE_ENV_SEED "${DUSK_ENV_PREFIX}" CACHE INTERNAL "")
  elseif(WIN32 AND (NOT BITE_OPENMP OR BITE_OPENMP STREQUAL "IOMP") AND NOT BITE_ENV_PREFIX AND NOT BITE_IOMP_LIB)
    # BITE's Windows default is IOMP + MKL; its own error would name BITE_ENV_PREFIX, not DUSK's variable
    message(FATAL_ERROR "BITE submodule on Windows needs MKL and Intel OpenMP: set DUSK_ENV_PREFIX (the presets take it "
                        "from DUSK_TOOLCHAIN_PREFIX) to the env holding them. See docs/building.md.")
  endif()
  block()
    if(DUSK_SHARED)
      set(CMAKE_POSITION_INDEPENDENT_CODE ON)  # the static BITE goes into the shared DUSK
    endif()
    add_subdirectory(extern/bite-src)
  endblock()
  if(MSVC)
    # shortcut: BITE f3438fc spells its clang-cl flags /clang:-ffp-contract=off and /clang:-march=..., which
    # ccache >= 4.14.1 refuses; respelled to the same cc1 flags (same object bytes, checked 2026-12-05).
    # Drop this when BITE's cmake/Options.cmake uses cacheable spellings itself.
    get_target_property(_bite_opts bite COMPILE_OPTIONS)
    list(TRANSFORM _bite_opts REPLACE "^/clang:-ffp-contract=off$" "SHELL:-Xclang -ffp-contract=off")
    list(TRANSFORM _bite_opts REPLACE "^/clang:-march=" "-march=")
    set_target_properties(bite PROPERTIES COMPILE_OPTIONS "${_bite_opts}")
  endif()
  set(bite_BLAS "${BITE_BLAS}")
  get_target_property(bite_OPENMP_RUNTIME bite::bite BITE_OPENMP_RUNTIME_DLL)
  message(STATUS "DUSK: BITE from the submodule extern/bite-src (BLAS ${BITE_BLAS})")
else()
  # bite's package config finds MKL (static, lp64, intel_thread) and carries the OpenMP flags + libiomp5md
  # through bite::bite; with a prefix given, point it at that env instead of the path it was built with.
  if(DUSK_ENV_PREFIX)
    if(WIN32)
      set(MKL_DIR "${DUSK_ENV_PREFIX}/Library/lib/cmake/mkl" CACHE PATH "MKL CMake package directory")
    else()
      set(MKL_DIR "${DUSK_ENV_PREFIX}/lib/cmake/mkl" CACHE PATH "MKL CMake package directory")
    endif()
  endif()
  find_package(bite CONFIG QUIET PATHS "${DUSK_BITE_PREFIX}" NO_DEFAULT_PATH)
  if(NOT bite_FOUND AND (DUSK_BITE_PREFIX OR bite_DIR))
    message(FATAL_ERROR "BITE not found: no BITE install in '${DUSK_BITE_PREFIX}' (bite_DIR '${bite_DIR}'). "
                        "Leave DUSK_BITE_PREFIX and bite_DIR empty to build the submodule extern/bite-src. See docs/building.md.")
  elseif(NOT bite_FOUND)
    message(FATAL_ERROR "BITE not found: no submodule in extern/bite-src (git submodule update --init) and no BITE install "
                        "(-DDUSK_BITE_PREFIX=<BITE install prefix>). See docs/building.md.")
  endif()
  # a cached DUSK_BITE_PREFIX or bite_DIR (also one from an older configure) keeps this install: say which one
  message(STATUS "DUSK: BITE installed in ${bite_DIR} (clear DUSK_BITE_PREFIX and bite_DIR for the submodule)")
  if(DUSK_BITE_PREFIX STREQUAL "${CMAKE_CURRENT_SOURCE_DIR}/extern/bite")
    message(WARNING "DUSK_BITE_PREFIX is the old default extern/bite, which is older than the pinned submodule; "
                    "clear DUSK_BITE_PREFIX and bite_DIR to build extern/bite-src.")
  endif()
endif()

# glob: several agents add files at the same time; a list here would be a merge point
file(GLOB_RECURSE DUSK_SOURCES CONFIGURE_DEPENDS src/*.cpp)
if(DUSK_SHARED)
  add_library(dusk SHARED ${DUSK_SOURCES})
  target_compile_definitions(dusk PRIVATE DUSK_BUILDING_SHARED)
  target_compile_definitions(dusk INTERFACE DUSK_SHARED)
  set_target_properties(dusk PROPERTIES CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON
                                        POSITION_INDEPENDENT_CODE ON)
  if(UNIX AND NOT APPLE)
    target_link_options(dusk PRIVATE -Wl,--exclude-libs,ALL)  # the static BITE and libxc stay inside
  endif()
else()
  add_library(dusk STATIC ${DUSK_SOURCES})
endif()
set_target_properties(dusk PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
add_library(dusk::dusk ALIAS dusk)
target_include_directories(dusk PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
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
  # -Xclang, not /clang: (same code; ccache >= 4.14.1 refuses every /clang: option)
  target_compile_options(dusk PRIVATE /W4 "SHELL:-Xclang -ffp-contract=off")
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
  set(BUILD_SHARED_LIBS OFF)                         # libxc is always a static archive, linked into DUSK
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)            # in case DUSK is shared
  # EXCLUDE_FROM_ALL (CMake 3.28): libxc's own install rules stay out, xc goes into dusk's export set. With an older CMake
  # `cmake --install` also installs libxc's own files (headers, Libxc package): harmless.
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.28)
    FetchContent_Declare(libxc URL "https://gitlab.com/libxc/libxc/-/archive/6.2.2/libxc-6.2.2.tar.gz" EXCLUDE_FROM_ALL)
  else()
    FetchContent_Declare(libxc URL "https://gitlab.com/libxc/libxc/-/archive/6.2.2/libxc-6.2.2.tar.gz")
  endif()
  FetchContent_MakeAvailable(libxc)
  set(BUILD_SHARED_LIBS ${_shared})
  # BUILD_INTERFACE: the in-tree tests include xc.h; an installed DUSK needs no libxc headers
  target_include_directories(dusk PUBLIC "$<BUILD_INTERFACE:${libxc_SOURCE_DIR}/src;${libxc_BINARY_DIR}/src;${libxc_BINARY_DIR}>")  # not on xc: its install export rejects source-tree paths
  if(DUSK_SHARED)
    target_link_libraries(dusk PRIVATE xc)           # inside the .so
  else()
    target_link_libraries(dusk PUBLIC xc)            # static: consumers link libxc.a too (installed below)
  endif()
  target_compile_definitions(dusk PUBLIC DUSK_WITH_LIBXC=1)
endif()

if(DUSK_BUILD_PROGRAMS)
add_executable(run_scf examples/run_scf.cpp)
target_link_libraries(run_scf PRIVATE dusk::dusk)
add_executable(dusk_cli examples/dusk_cli.cpp)  # key=value driver, JSON out (docs/user-guide.md)
target_link_libraries(dusk_cli PRIVATE dusk::dusk)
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
add_executable(dusk_post bench/bench_post.cpp)
target_include_directories(dusk_post PRIVATE src)
target_link_libraries(dusk_post PRIVATE dusk::dusk $<$<PLATFORM_ID:Windows>:psapi>)
target_compile_definitions(dusk_post PRIVATE "$<$<PLATFORM_ID:Windows>:NOMINMAX;_CRT_SECURE_NO_WARNINGS>")  # windows.h (bench/proc.hpp) before blas.hpp; getenv
add_executable(dusk_local bench/bench_local.cpp)
target_include_directories(dusk_local PRIVATE src)
target_link_libraries(dusk_local PRIVATE dusk::dusk $<$<PLATFORM_ID:Windows>:psapi>)
target_compile_definitions(dusk_local PRIVATE $<$<PLATFORM_ID:Windows>:NOMINMAX>)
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

if(DUSK_INSTALL AND PROJECT_IS_TOP_LEVEL)
  include(CMakePackageConfigHelpers)
  set(_dusk_install_targets dusk)
  if(TARGET xc AND NOT DUSK_SHARED AND DUSK_WITH_LIBXC)
    list(APPEND _dusk_install_targets xc)  # static DUSK needs the libxc archive it was built with: exported as dusk::xc
  endif()
  install(TARGETS ${_dusk_install_targets} EXPORT duskTargets
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY include/dusk DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY data/basis DESTINATION ${CMAKE_INSTALL_DATADIR}/dusk)
  install(EXPORT duskTargets NAMESPACE dusk:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/dusk)
  set(DUSK_CONFIG_BLAS "${bite_BLAS}")
  configure_package_config_file(cmake/duskConfig.cmake.in "${CMAKE_CURRENT_BINARY_DIR}/duskConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/dusk PATH_VARS CMAKE_INSTALL_DATADIR)
  write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/duskConfigVersion.cmake" COMPATIBILITY SameMinorVersion)
  install(FILES "${CMAKE_CURRENT_BINARY_DIR}/duskConfig.cmake" "${CMAKE_CURRENT_BINARY_DIR}/duskConfigVersion.cmake"
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/dusk)
endif()
