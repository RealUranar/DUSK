# Building DUSK

DUSK is a C++20 library (static by default; a shared build exports the C interface, see below). It builds in two steps: first the integral library BITE, installed into
`extern/bite` inside the DUSK checkout, then DUSK itself. libxc (the functionals) is downloaded and built by
DUSK's CMake on the first configure, unless a parent project already provides it.

## Requirements

| | Linux x86-64 | macOS (Apple silicon) | Windows x64 |
|---|---|---|---|
| Compiler | clang (tested: clang 22) | Apple clang (tested: 21) | clang-cl (tested: 22) with the Visual Studio C++ tools (MSVC STL, Windows SDK) |
| Build tools | CMake >= 3.25, Ninja | CMake >= 3.25, Ninja (Homebrew) | CMake >= 3.25, Ninja |
| BLAS / LAPACK | Intel MKL, static LP64; or OpenBLAS | Accelerate (part of macOS) | Intel MKL, static LP64 |
| OpenMP | Intel OpenMP (`libiomp5`) | Homebrew `libomp` | Intel OpenMP (`libiomp5md`) |
| Other | BITE checkout; network on the first configure (libxc 6.2.2) | same | same |

The tested platforms pass the whole test suite. Other compilers (gcc, MSVC's own `cl`) have not been tried.

Only one OpenMP runtime and one BLAS may end up in a process. BITE's CMake package carries both (MKL, OpenMP flags
and the runtime) to everything that links `bite::bite`, so DUSK and your program automatically use BITE's choice.
On Windows, LLVM's `libomp.dll` must not be on the `PATH` at run time.

## Linux and macOS: the script route

`tools/build.sh` sets up a self-contained toolchain with micromamba (nothing is installed system-wide) and builds
BITE and DUSK with it. It needs bash, curl and a BITE checkout. On macOS it uses Apple clang, Accelerate and
Homebrew's `libomp` instead (`brew install cmake ninja libomp`); its `toolchain` step only checks for them.

```bash
git clone https://github.com/RealUranar/DUSK.git dusk
git clone https://github.com/RealUranar/BITE.git bite
cd dusk
tools/build.sh toolchain ~/dusk-tools ../bite   # once: clang, CMake, Ninja, MKL + Intel OpenMP into ~/dusk-tools
tools/build.sh bite      ~/dusk-tools ../bite   # BITE into extern/bite (again after every BITE update)
tools/build.sh dusk      ~/dusk-tools -L fast   # configure, build into build/release, run the fast tests
```

`JOBS=8` limits parallel compile jobs, `BUILD_DIR` changes the build directory, `CMAKE_ARGS` passes extra configure
arguments, `dusk ... --no-test` builds without running ctest.

## Linux and macOS: by hand

With clang, CMake, Ninja and a BLAS on the system. CMake takes the compiler from `CC` and `CXX`, otherwise the system default
(usually gcc, which has not been tried), so name clang first:

```bash
export CC=clang CXX=clang++      # full paths if clang is not on the PATH

# 1. BITE, installed into DUSK's extern/bite
cmake -S bite -B bite/build -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DBITE_BLAS=MKL -DBITE_OPENMP=IOMP -DBITE_ENV_PREFIX=/path/to/mkl-prefix \
      -DBITE_BUILD_TESTS=OFF -DBITE_BUILD_BENCH=OFF -DBITE_WITH_LIBCINT_REF=OFF
cmake --build bite/build
cmake --install bite/build --prefix dusk/extern/bite

# 2. DUSK
cmake -S dusk -B dusk/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DDUSK_ENV_PREFIX=/path/to/mkl-prefix
cmake --build dusk/build
ctest --test-dir dusk/build -L fast
```

The commands above were run as written on Linux (clang 22, fresh clones of DUSK and BITE main). `/path/to/mkl-prefix` is a prefix with `lib/cmake/mkl` in it (a conda environment with `mkl-devel` and
`intel-openmp`, or an oneAPI installation). On macOS, replace the BLAS and OpenMP arguments (not run as written: these
lines are assembled from the macOS runs of `tools/build.sh`'s arguments):

```bash
# BITE
-DBITE_BLAS=ACCELERATE -DBITE_OPENMP=SYSTEM -DOpenMP_ROOT=/opt/homebrew/opt/libomp
# DUSK
-DOpenMP_ROOT=/opt/homebrew/opt/libomp
```

Without MKL on Linux: build BITE with `-DBITE_BLAS=NONE` and give DUSK an OpenBLAS that ships a CMake config
(conda-forge's `openblas`), for example with `-DCMAKE_PREFIX_PATH=/path/to/openblas-prefix`.

## Windows

The presets of `CMakePresets.json` contain no paths of their own: they read the environment variable
`DUSK_TOOLCHAIN_PREFIX`, the directory that holds `llvm\Library\bin` (clang-cl, lld-link, llvm-lib) and `env`
(Ninja, MKL, Intel OpenMP), normally BITE's `<BITE>\.mambaenv`. Set it before configuring, for example
`$env:DUSK_TOOLCHAIN_PREFIX = 'D:/path/to/.mambaenv'` (forward slashes). The presets set `DUSK_ENV_PREFIX` to
`$env{DUSK_TOOLCHAIN_PREFIX}/env`. `tools\coverage.ps1` needs the same variable. A machine that wants fixed paths
copies `CMakeUserPresets.json.example` to `CMakeUserPresets.json` (git-ignored) and edits it; its presets are
`local-release` and `local-debug`.

1. Toolchain. BITE's bootstrap installs clang-cl, lld, Ninja, MKL and Intel OpenMP into `<BITE>\.mambaenv`:

   ```powershell
   cd <BITE>; cmake -P cmake/Bootstrap.cmake
   ```

2. BITE, installed into DUSK's `extern\bite`:

   ```powershell
   cd <BITE>; tools\build.ps1 -Preset win-clang-release -BuildDir build\dusk-install -CMakeArgs '-DBITE_BUILD_TESTS=OFF -DBITE_WITH_LIBCINT_REF=OFF'
   ```

   ```powershell
   cmake --install <BITE>\build\dusk-install --prefix <DUSK>\extern\bite
   ```

3. Set `DUSK_TOOLCHAIN_PREFIX` as above (or use a `CMakeUserPresets.json`; its presets inherit `win-clang-release`
   and can override any cache variable, `PATH` included).

4. DUSK (`tools\build.ps1` enters the Visual Studio environment itself):

   ```powershell
   cd <DUSK>; tools\build.ps1 -Preset win-clang-release -Test
   ```

`-Test` runs the fast tests (about a minute), `-Slow` adds the long ones, `-Clean` wipes the build directory,
`-CMakeArgs '...'` passes configure arguments. Presets: release, debug (uses `/MD`, because a `/MDd` build cannot
link a release BITE), `asan`, `cov` (coverage, `tools\coverage.ps1`). The test executables get `libiomp5md.dll`
copied next to them; your own programs need it next to the `.exe` or on the `PATH`.

## CMake options

| Option | Default | Meaning |
|---|---|---|
| `DUSK_BUILD_TESTS` | ON at top level, OFF as a subproject | the doctest suite and its ctest entries |
| `DUSK_BUILD_PROGRAMS` | ON at top level, OFF as a subproject | example and benchmark programs |
| `DUSK_SHARED` | `BUILD_SHARED_LIBS`, else OFF | shared library exporting only the C interface (`include/dusk/dusk.h`); tests and programs off by default, they use the C++ API |
| `DUSK_INSTALL` | ON at top level | install rules and the `dusk` package config |
| `DUSK_WITH_LIBXC` | ON | libxc 6.2.2 via FetchContent. Keep it ON: the DFT sources include libxc unconditionally, a build without it is not supported |
| `DUSK_BITE_PREFIX` | `extern/bite` | where BITE was installed; configuring stops with a message when it is not there |
| `DUSK_ENV_PREFIX` | the environment variable of the same name, else empty | prefix holding MKL's CMake package (`lib/cmake/mkl`, Windows `Library/lib/cmake/mkl`); empty: the MKL path BITE was built with |

Without network access, point FetchContent at an unpacked libxc 6.2.2 source:
`-DFETCHCONTENT_SOURCE_DIR_LIBXC=/path/to/libxc-6.2.2`.

## Using DUSK in your own CMake project

As source trees next to each other (git submodules, for example): add BITE first, then DUSK, and link `dusk::dusk`.

```cmake
cmake_minimum_required(VERSION 3.25)
project(myapp LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 20)

set(BITE_BUILD_TESTS OFF CACHE BOOL "")
set(BITE_WITH_LIBCINT_REF OFF CACHE BOOL "")
add_subdirectory(external/bite EXCLUDE_FROM_ALL)   # BITE_BLAS / BITE_OPENMP chosen here apply to DUSK too
add_subdirectory(external/dusk EXCLUDE_FROM_ALL)   # only the library; no tests, no programs

add_executable(myapp main.cpp)
target_link_libraries(myapp PRIVATE dusk::dusk)
```

In this mode DUSK reuses the parent's `bite::bite` target and BLAS choice and a parent's `xc` target if one exists.
The variable `DUSK_BASIS_DIR` holds DUSK's basis set directory; a program that is shipped without the source tree
installs that directory and calls `dusk::set_basis_directory()` (or sets the `DUSK_BASIS_DIR` environment
variable) before loading a basis. Tested on Linux; not yet on Windows and macOS.

Against an installed BITE instead: build DUSK as above with `-DDUSK_BITE_PREFIX=<install>` and
`add_subdirectory(dusk)`.

## Install and `find_package(dusk)`

```bash
cmake --install build/release --prefix /opt/dusk
```

installs `include/dusk/`, `lib/libdusk.a` (and `lib/libxc.a`, which the static DUSK needs; it is exported as
`dusk::xc` and pulled in by `dusk::dusk`), `share/dusk/basis/*.gbs` and `lib/cmake/dusk/` (`duskConfig.cmake`,
version file, targets). A consumer:

```cmake
find_package(dusk CONFIG REQUIRED)       # CMAKE_PREFIX_PATH: the DUSK prefix and BITE's prefix (and MKL_DIR if MKL moved)
target_link_libraries(myapp PRIVATE dusk::dusk)
target_compile_definitions(myapp PRIVATE BASIS_DIR="${dusk_BASIS_DIR}")   # <prefix>/share/dusk/basis
```

The library's built-in basis directory is the source tree it was built from, which an installed copy does not
have: call `dusk::set_basis_directory(BASIS_DIR)` (or set the `DUSK_BASIS_DIR` environment variable) first.
`tests/install_check` is a complete consumer (water RHF/STO-3G against the reference energy).

## Shared library (C interface)

`-DDUSK_SHARED=ON` (or `BUILD_SHARED_LIBS=ON`) builds `libdusk.so` with hidden symbol visibility, position-independent
code (also for libxc), and BITE and libxc linked inside. Only the C functions of `dusk.h` (`DUSK_API`) are exported;
the C++ API has no export annotations and is not usable from the shared library. Use it from Python with `ctypes`:
`ctypes.CDLL("libdusk.so")`. BITE is a static library and a shared DUSK can only link a BITE that is position
independent (the default build fails with `relocation R_X86_64_TPOFF32 ... can not be used when making a shared
object`). Configure BITE with `-DCMAKE_POSITION_INDEPENDENT_CODE=ON`; with the script route:

```bash
BITE_CMAKE_ARGS=-DCMAKE_POSITION_INDEPENDENT_CODE=ON tools/build.sh bite ~/dusk-tools ../bite
CMAKE_ARGS=-DDUSK_SHARED=ON BUILD_DIR=build/shared tools/build.sh dusk ~/dusk-tools --no-tests=ignore
```

Tested on Linux (clang, MKL static, Intel OpenMP): `nm -D` shows the 20 `dusk_` functions plus a few inline
libstdc++ template instances and OpenMP `.gomp_critical` variables; water RHF/STO-3G through ctypes agrees with
the static build. The speed of a position-independent BITE has not been measured.

## Continuous integration

`.github/workflows/ci.yml` runs on every push to `main`, on pull requests and by hand. One job per platform, each
building BITE and DUSK with `tools/build.sh` and running the `fast` ctest label:

| Job | Runner | Compiler, BLAS, OpenMP |
|---|---|---|
| linux | `ubuntu-24.04` (x86-64) | conda-forge clang 22, static MKL, Intel OpenMP |
| macos | `macos-15` (arm64) | Apple clang, Accelerate, Homebrew `libomp` |
| windows | `windows-2025` (x64) | clang-cl 22 (BITE's `environment-llvm-win.yaml`) with the VS developer environment, static MKL, Intel OpenMP |

BITE is cloned over HTTPS at the commit in `BITE_REF` (top of the workflow). Moving BITE forward is a one-line
change there; read BITE's `docs/breaking-changes.md` first.

Caches (GitHub keeps 10 GB per repository and evicts the least recently used entries):

| Cache | Key | Rebuilt when |
|---|---|---|
| `.toolchain` (micromamba: clang, ninja, ccache; MKL; without the package download cache `.toolchain/root`) | OS + hash of `tools/env/*.yaml` and BITE's `environment*.yaml` + `v2` | an environment file changes, or the `v2` is bumped (MKL is not pinned) |
| `extern/bite` (BITE install) | OS + `BITE_REF` + compiler version + hash of `tools/build.sh` | BITE, the compiler or the script changes |
| `.deps/libxc-6.2.2` (source tarball, passed as `FETCHCONTENT_SOURCE_DIR_LIBXC`) | libxc version | never |
| `.ccache` (objects of libxc and DUSK) | OS + compiler + commit, restored from the newest entry | every commit (a new entry, mostly hits) |

Each cache is saved right after its step, so a failing test does not throw away a toolchain or BITE build.
After saving, a job deletes its OS's older ccache entries on the same branch (one entry per OS and branch), and
`.github/workflows/cache-cleanup.yml` deletes all caches of a pull request when it is closed or merged.
Not in CI: the slow tests (everything outside `fast`), OpenBLAS (`BITE_BLAS=NONE`), the shared build
(`DUSK_SHARED=ON`), install/`find_package`, the subproject route, Debug and sanitizer builds.

## Tests

```bash
ctest --test-dir build -L fast          # about a minute on 16 threads
ctest --test-dir build                  # everything, several minutes
build/dusk_tests -tc="mp2*"             # one group of doctest cases directly
```

One ctest entry per test group (`unit`, `physics`, `reference`, `jk`, `dft`, `perturbation`, `convergence`, `capi`,
`ecp`, `hard`, `mp2`, `cc`, ...). Do not run two ctest processes in the same build tree at the same time: one test
writes a fixed temporary file. Reference values come from occ, ORCA and pyscf and are stored in `tests/ref/`;
running the tests does not need those programs.
