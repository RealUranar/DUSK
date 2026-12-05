# Building DUSK

DUSK is a C++20 library (static by default; a shared build exports the C interface, see below). The integral
library BITE is a git submodule, `extern/bite-src`, pinned to the BITE commit DUSK is tested with; DUSK's configure
builds it as a CMake subproject, so one configure and one build make both. Clone with `--recursive` (or run
`git submodule update --init` in an existing checkout). libxc (the functionals) is downloaded and built by
DUSK's CMake on the first configure, unless a parent project already provides it.

Which BITE a configure uses, in this order: a `bite::bite` target of a parent project (NoSpherA2 adds BITE before
DUSK), an installed BITE given by `-DDUSK_BITE_PREFIX=<install prefix>` (or `bite_DIR`), the submodule. Moving BITE
forward is a submodule bump in a DUSK commit (`git -C extern/bite-src checkout <commit>`, then `git add extern/bite-src`);
BITE keeps no backward compatibility, so read its `docs/breaking-changes.md` first.

### The BITE subproject

The submodule is built with only its library (BITE's tests, benchmarks and libcint reference are off when it is
not the top-level project) and with the choices DUSK made for an installed BITE before:

| Platform | `BITE_OPENMP` | `BITE_BLAS` | where from |
|---|---|---|---|
| Linux, Windows, `DUSK_ENV_PREFIX` set | `IOMP` | `MKL` | `BITE_ENV_PREFIX` = `DUSK_ENV_PREFIX` (the presets and `tools/build.sh` set it) |
| Linux without `DUSK_ENV_PREFIX` | `SYSTEM` (the compiler's OpenMP) | `NONE` (DUSK then needs OpenBLAS) | BITE's defaults |
| Windows without `DUSK_ENV_PREFIX` | - | - | configure stops: set `DUSK_ENV_PREFIX` (or `-DBITE_OPENMP=...`/`-DBITE_IOMP_LIB=...` yourself) |
| macOS | `SYSTEM` (Homebrew `libomp`, `-DOpenMP_ROOT=...`) | `ACCELERATE` | |

A value given on the command line wins (`-DBITE_BLAS=NONE`, `-DBITE_ARCH=native`, ...). The compiler, the build
type, `CMAKE_MSVC_RUNTIME_LIBRARY` and the compiler launcher (ccache) are DUSK's, so a debug or sanitizer preset now
builds BITE the same way. With `DUSK_SHARED=ON` BITE is compiled position independent. BITE's `.mambaenv` is not
used by the subproject: on Windows the toolchain comes from `DUSK_TOOLCHAIN_PREFIX` (below).

With clang-cl, DUSK respells BITE's `/clang:-ffp-contract=off` and `/clang:-march=...` as
`-Xclang -ffp-contract=off` and `-march=...`: ccache >= 4.14.1 refuses every `/clang:` option, so BITE's objects
would otherwise never be cached on Windows. The cc1 flags are the same; all 54 BITE objects of the
`win-clang-release` build were byte-identical in code, data, relocations and symbols (2026-12-05; only the command
line recorded in `.debug$T` differs). The subproject caches the MKL and Intel OpenMP paths it finds under
`DUSK_ENV_PREFIX`: changing `DUSK_ENV_PREFIX` in an existing build directory stops the configure with a message;
use a fresh build directory. Configure prints the BITE it uses (`DUSK: BITE from ...`); a build directory that
cached `DUSK_BITE_PREFIX` or `bite_DIR` keeps that install until both are cleared.

## Requirements

| | Linux x86-64 | macOS (Apple silicon) | Windows x64 |
|---|---|---|---|
| Compiler | clang (tested: clang 22) | Apple clang (tested: 21) | clang-cl (tested: 22) with the Visual Studio C++ tools (MSVC STL, Windows SDK) |
| Build tools | CMake >= 3.25, Ninja | CMake >= 3.25, Ninja (Homebrew) | CMake >= 3.25, Ninja |
| BLAS / LAPACK | Intel MKL, static LP64; or OpenBLAS | Accelerate (part of macOS) | Intel MKL, static LP64 |
| OpenMP | Intel OpenMP (`libiomp5`) | Homebrew `libomp` | Intel OpenMP (`libiomp5md`) |
| Other | git (the BITE submodule); network on the first configure (libxc 6.2.2) | same | same |

The tested platforms pass the whole test suite. Other compilers (gcc, MSVC's own `cl`) have not been tried.

Only one OpenMP runtime and one BLAS may end up in a process. BITE's CMake package carries both (MKL, OpenMP flags
and the runtime) to everything that links `bite::bite`, so DUSK and your program automatically use BITE's choice.
On Windows, LLVM's `libomp.dll` must not be on the `PATH` at run time.

## Linux and macOS: the script route

`tools/build.sh` sets up a self-contained toolchain with micromamba (nothing is installed system-wide) and builds
BITE and DUSK with it. It needs bash, curl and git. On macOS it uses Apple clang, Accelerate and
Homebrew's `libomp` instead (`brew install cmake ninja libomp`); its `toolchain` step only checks for them.

```bash
git clone --recursive https://github.com/RealUranar/DUSK.git dusk
cd dusk
tools/build.sh toolchain ~/dusk-tools           # once: clang, CMake, Ninja, MKL + Intel OpenMP into ~/dusk-tools
tools/build.sh dusk      ~/dusk-tools -L fast   # configure, build BITE + DUSK into build/release, run the fast tests
```

`toolchain` reads BITE's environment files from the submodule (a third argument names another BITE checkout).
`dusk` runs `git submodule update --init` itself when the submodule is missing. `JOBS=8` limits parallel compile
jobs, `BUILD_DIR` changes the build directory, `CMAKE_ARGS` passes extra configure arguments (BITE's options too),
`dusk ... --no-test` builds without running ctest. There is no separate BITE step any more.

## Linux and macOS: by hand

With clang, CMake, Ninja and a BLAS on the system. CMake takes the compiler from `CC` and `CXX`, otherwise the system default
(usually gcc, which has not been tried), so name clang first:

```bash
export CC=clang CXX=clang++      # full paths if clang is not on the PATH
git clone --recursive https://github.com/RealUranar/DUSK.git dusk
cmake -S dusk -B dusk/build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DDUSK_ENV_PREFIX=/path/to/mkl-prefix
cmake --build dusk/build
ctest --test-dir dusk/build -L fast
```

Run this way on Linux (conda clang 22, MKL, 2026-12-04; with `CMAKE_AR`/`CMAKE_RANLIB` of that clang). `/path/to/mkl-prefix` is a prefix with `lib/cmake/mkl` in it (a conda environment with `mkl-devel` and
`intel-openmp`, or an oneAPI installation); BITE gets `IOMP` + `MKL` from it. On macOS, drop `DUSK_ENV_PREFIX`
and add `-DOpenMP_ROOT=/opt/homebrew/opt/libomp` (BITE then gets `SYSTEM` + `ACCELERATE`; not run as written).

Without MKL on Linux: `-DBITE_BLAS=NONE` and an OpenBLAS that ships a CMake config for DUSK
(conda-forge's `openblas`), for example with `-DCMAKE_PREFIX_PATH=/path/to/openblas-prefix`.

A prebuilt BITE instead of the submodule: install BITE (`cmake --install <BITE build> --prefix <install>`, built
with `-DBITE_BUILD_TESTS=OFF -DBITE_WITH_LIBCINT_REF=OFF` and the BLAS/OpenMP choice above) and configure DUSK
with `-DDUSK_BITE_PREFIX=<install>`.

## Windows

The presets of `CMakePresets.json` contain no paths of their own: they read the environment variable
`DUSK_TOOLCHAIN_PREFIX`, the directory that holds `llvm\Library\bin` (clang-cl, lld-link, llvm-lib) and `env`
(Ninja, MKL, Intel OpenMP), normally BITE's `<BITE>\.mambaenv`. Set it before configuring, for example
`$env:DUSK_TOOLCHAIN_PREFIX = 'D:/path/to/.mambaenv'` (forward slashes). The presets set `DUSK_ENV_PREFIX` to
`$env{DUSK_TOOLCHAIN_PREFIX}/env`. `tools\coverage.ps1` needs the same variable. A machine that wants fixed paths
copies `CMakeUserPresets.json.example` to `CMakeUserPresets.json` (git-ignored) and edits it; its presets are
`local-release` and `local-debug`.

1. Toolchain, once. BITE's bootstrap installs clang-cl, lld, Ninja, MKL and Intel OpenMP into its `.mambaenv`;
   the submodule's copy of it works (any existing `.mambaenv` does too):

   ```powershell
   git clone --recursive https://github.com/RealUranar/DUSK.git dusk; cd dusk\extern\bite-src; cmake -P cmake/Bootstrap.cmake
   ```

2. Set `DUSK_TOOLCHAIN_PREFIX` as above, here `<DUSK>/extern/bite-src/.mambaenv` (or use a
   `CMakeUserPresets.json`; its presets inherit `win-clang-release` and can override any cache variable, `PATH`
   included).

3. BITE and DUSK (`tools\build.ps1` enters the Visual Studio environment itself and runs
   `git submodule update --init` when the submodule is missing):

   ```powershell
   cd <DUSK>; tools\build.ps1 -Preset win-clang-release -Test
   ```

`-Test` runs the fast tests (about a minute), `-Slow` adds the long ones, `-Clean` wipes the build directory,
`-CMakeArgs '...'` passes configure arguments (`'-DDUSK_BITE_PREFIX=D:/path/to/bite-install'` for a prebuilt BITE).
Presets: release, debug (uses `/MD`, which a prebuilt release BITE needs; the subproject follows the preset),
`asan`, `cov` (coverage, `tools\coverage.ps1`). The test executables get `libiomp5md.dll`
copied next to them; your own programs need it next to the `.exe` or on the `PATH`.

## CMake options

| Option | Default | Meaning |
|---|---|---|
| `DUSK_BUILD_TESTS` | ON at top level, OFF as a subproject | the doctest suite and its ctest entries |
| `DUSK_BUILD_PROGRAMS` | ON at top level, OFF as a subproject | example and benchmark programs |
| `DUSK_SHARED` | `BUILD_SHARED_LIBS`, else OFF | shared library exporting only the C interface (`include/dusk/dusk.h`); tests and programs off by default, they use the C++ API |
| `DUSK_INSTALL` | ON at top level | install rules and the `dusk` package config |
| `DUSK_WITH_LIBXC` | ON | libxc 6.2.2 via FetchContent. Keep it ON: the DFT sources include libxc unconditionally, a build without it is not supported |
| `DUSK_BITE_PREFIX` | empty (the submodule `extern/bite-src`) | an installed BITE to use instead of the submodule; configuring stops with a message when neither is there |
| `DUSK_ENV_PREFIX` | the environment variable of the same name, else empty | prefix holding MKL's CMake package (`lib/cmake/mkl`, Windows `Library/lib/cmake/mkl`); the BITE subproject takes MKL and Intel OpenMP from it; for an installed BITE, empty means the MKL path BITE was built with |
| `BITE_*` | see "The BITE subproject" | BITE's own options, for the submodule build |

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

A parent that does not use BITE itself can skip the first `add_subdirectory`: DUSK then builds its own submodule
(`extern/bite-src`, checked out recursively). A parent that adds BITE itself must do it before DUSK, so that the
process holds one BITE. Against an installed BITE instead: build DUSK as above with
`-DDUSK_BITE_PREFIX=<install>` and `add_subdirectory(dusk)`.

## Install and `find_package(dusk)`

```bash
cmake --install build/release --prefix /opt/dusk
```

installs `include/dusk/`, `lib/libdusk.a` (and `lib/libxc.a`, which the static DUSK needs; it is exported as
`dusk::xc` and pulled in by `dusk::dusk`), `share/dusk/basis/*.gbs` and `lib/cmake/dusk/` (`duskConfig.cmake`,
version file, targets).

With the BITE submodule, the install also puts BITE into the same prefix (`lib/bite.lib` or `lib/libbite.a`,
`include/bite/`, `lib/cmake/bite/`): BITE's own install rules run as part of DUSK's, and DUSK's package config
finds it there with `find_dependency(bite)`. With `DUSK_BITE_PREFIX`, BITE stays where it was installed and the
consumer adds that prefix too. Checked on Windows (2026-12-05, BITE f3438fc): `tests/install_check` built against
an install of the submodule build with only the DUSK prefix on `CMAKE_PREFIX_PATH` (and `MKL_DIR`) gives the water
energy within 6e-11 Eh of the reference. A consumer:

```cmake
find_package(dusk CONFIG REQUIRED)       # CMAKE_PREFIX_PATH: the DUSK prefix (and BITE's, if it was installed separately; MKL_DIR if MKL moved)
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
independent (otherwise: `relocation R_X86_64_TPOFF32 ... can not be used when making a shared
object`). The submodule build does this by itself; a prebuilt BITE (`DUSK_BITE_PREFIX`) must have been configured
with `-DCMAKE_POSITION_INDEPENDENT_CODE=ON`. With the script route:

```bash
CMAKE_ARGS=-DDUSK_SHARED=ON BUILD_DIR=build/shared tools/build.sh dusk ~/dusk-tools --no-tests=ignore
```

Tested on Linux (clang, MKL static, Intel OpenMP): `nm -D` shows the 20 `dusk_` functions plus a few inline
libstdc++ template instances and OpenMP `.gomp_critical` variables; water RHF/STO-3G through ctypes agrees with
the static build. Windows (clang-cl, MKL, submodule BITE, 2026-12-05): `dusk.dll` exports exactly the 21 `dusk_`
functions, and `examples/c_api_demo.c` linked against it prints the same energies and gradient as the static build
(to the printed 10 digits). macOS shared and install builds have not been checked. The speed of a
position-independent BITE has not been measured.

## Continuous integration

`.github/workflows/ci.yml` runs on every push to `main`, on pull requests and by hand. One job per platform, each
checking out DUSK with its BITE submodule, building both with `tools/build.sh` and running the `fast` ctest label:

| Job | Runner | Compiler, BLAS, OpenMP |
|---|---|---|
| linux | `ubuntu-24.04` (x86-64) | conda-forge clang 22, static MKL, Intel OpenMP |
| macos | `macos-15` (arm64) | Apple clang, Accelerate, Homebrew `libomp` |
| windows | `windows-2025` (x64) | clang-cl 22 (BITE's `environment-llvm-win.yaml`) with the VS developer environment, static MKL, Intel OpenMP |

BITE is the commit the submodule `extern/bite-src` points at (`actions/checkout` with `submodules: true`). Moving
BITE forward is a submodule bump; read BITE's `docs/breaking-changes.md` first.

Caches (GitHub keeps 10 GB per repository and evicts the least recently used entries):

| Cache | Key | Rebuilt when |
|---|---|---|
| `.toolchain` (micromamba: clang, ninja, ccache; MKL; without the package download cache `.toolchain/root`) | OS + hash of `tools/env/*.yaml` and the submodule's `extern/bite-src/environment*.yaml` + `v2` | an environment file changes, or the `v2` is bumped (MKL is not pinned) |
| `.deps/libxc-6.2.2` (source tarball, passed as `FETCHCONTENT_SOURCE_DIR_LIBXC`) | libxc version | never |
| `.ccache` (objects of libxc, BITE and DUSK) | OS + compiler + commit, restored from the newest entry | every commit (a new entry, mostly hits; a BITE bump recompiles BITE once) |

Each cache is saved right after its step, so a failing test does not throw away a toolchain build.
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
