#!/usr/bin/env bash
# Toolchain, BITE and DUSK from a shell: Linux, macOS (Apple silicon) and the Windows CI job (Git Bash inside a
# Visual Studio developer environment). The Windows development machine uses tools\build.ps1 and the presets.
#
#   tools/build.sh toolchain <root> <BITE checkout>   micromamba prefixes, nothing system-wide:
#                                                       <root>/llvm  clang, OpenMP header, cmake, ninja, ccache
#                                                       <root>/env   static MKL + Intel OpenMP
#                                                     macOS: nothing; Apple clang, Accelerate and Homebrew's
#                                                       libomp (brew install cmake ninja libomp [ccache])
#   tools/build.sh bite <root> <BITE checkout>        build BITE without its tests, install into extern/bite
#   tools/build.sh dusk <root> [ctest arguments]      configure, build, test (e.g. -L fast; none = all tests;
#                                                       --no-test = build only)
#
# Environment: JOBS (parallel compile jobs, default: ninja's), BUILD_DIR (build/release), CMAKE_ARGS (extra
# configure arguments for DUSK, split on spaces), BITE_CMAKE_ARGS (the same for the `bite` step, e.g.
# -DCMAKE_POSITION_INDEPENDENT_CODE=ON for a BITE that a shared DUSK can link).
set -euo pipefail
cmd=$1
mkdir -p "$2"
root=$(cd "$2" && (pwd -W 2>/dev/null || pwd))   # pwd -W: D:/... under Git Bash, for cmake and micromamba
src=$(cd "$(dirname "$0")/.." && (pwd -W 2>/dev/null || pwd))
shift 2
case "$(uname -s)" in
  Linux)  os=linux;   plat=linux-64;  mm=bin/micromamba ;;
  Darwin) os=macos;   plat=osx-arm64; mm=bin/micromamba ;;   # micromamba unused on macOS
  *)      os=windows; plat=win-64;    mm=Library/bin/micromamba.exe ;;
esac
M=$root/bootstrap/$mm
export MAMBA_ROOT_PREFIX=$root/root

toolchain() {
  if [ $os = macos ]; then
    [ -d "$(brew --prefix libomp 2>/dev/null)" ] || { echo 'macOS: brew install cmake ninja libomp' >&2; exit 1; }
    return
  fi
  local bite=$1 llvm=$src/tools/env/llvm-$plat.yaml
  [ $os != windows ] || llvm=$bite/environment-llvm-win.yaml
  mkdir -p "$root/bootstrap"
  [ -x "$M" ] || curl -Ls "https://micro.mamba.pm/api/micromamba/$plat/latest" | tar -xj -C "$root/bootstrap" "$mm"
  if [ ! -d "$root/llvm/conda-meta" ]; then
    "$M" create -y -q -p "$root/llvm" -f "$llvm"
    [ $os != windows ] || "$M" install -y -q -p "$root/llvm" -c conda-forge ccache
  fi
  # MKL and Intel OpenMP in their own prefix, as BITE does it: llvm-openmp installs a libiomp5 of its own
  [ -d "$root/env/conda-meta" ] || "$M" create -y -q -p "$root/env" -f "$bite/environment.yaml"
}

# compilers on PATH and in CC/CXX; tc_args = configure arguments common to BITE and DUSK
use_toolchain() {
  tc_args=(-G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo)
  case $os in
    windows)
      PATH="$(cygpath -u "$root/llvm/Library/bin"):$(cygpath -u "$root/env/Library/bin"):$PATH"
      export CC=clang-cl CXX=clang-cl
      tc_args+=("-DCMAKE_LINKER=$root/llvm/Library/bin/lld-link.exe" "-DCMAKE_AR=$root/llvm/Library/bin/llvm-lib.exe") ;;
    linux)
      PATH="$root/llvm/bin:$PATH"
      export CC=$root/llvm/bin/x86_64-conda-linux-gnu-clang CXX=$root/llvm/bin/x86_64-conda-linux-gnu-clang++
      unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS ;;
    macos)
      export CC=/usr/bin/clang CXX=/usr/bin/clang++
      tc_args+=("-DOpenMP_ROOT=$(brew --prefix libomp)") ;;
  esac
}

bite() {
  local b=$1 flags
  use_toolchain
  if [ $os = macos ]; then flags=(-DBITE_OPENMP=SYSTEM -DBITE_BLAS=ACCELERATE)
  else flags=(-DBITE_OPENMP=IOMP -DBITE_BLAS=MKL "-DBITE_ENV_PREFIX=$root/env"); fi
  cmake -S "$b" -B "$b/build/dusk-install" "${tc_args[@]}" "${flags[@]}" \
    -DBITE_BUILD_TESTS=OFF -DBITE_BUILD_BENCH=OFF -DBITE_WITH_LIBCINT_REF=OFF ${BITE_CMAKE_ARGS:-}
  cmake --build "$b/build/dusk-install" ${JOBS:+-j "$JOBS"}
  cmake --install "$b/build/dusk-install" --prefix "$src/extern/bite"
}

dusk() {
  local B=${BUILD_DIR:-$src/build/release}
  use_toolchain
  if command -v ccache > /dev/null; then
    tc_args+=(-DCMAKE_C_COMPILER_LAUNCHER=ccache -DCMAKE_CXX_COMPILER_LAUNCHER=ccache)
    # clang-cl: debug information in the object files, a shared .pdb cannot be cached
    [ $os != windows ] || tc_args+=(-DCMAKE_MSVC_DEBUG_INFORMATION_FORMAT=Embedded
                                    "-DCMAKE_USER_MAKE_RULES_OVERRIDE=$src/tools/clang-cl-showincludes.cmake")
  fi
  # shellcheck disable=SC2086
  cmake -S "$src" -B "$B" "${tc_args[@]}" "-DDUSK_ENV_PREFIX=$root/env" ${CMAKE_ARGS:-}
  cmake --build "$B" ${JOBS:+-j "$JOBS"}
  [ "${1-}" = --no-test ] || ctest --test-dir "$B" --no-tests=error --output-on-failure --timeout 1800 ${1+"$@"}
}

case $cmd in
  toolchain | bite | dusk) $cmd ${1+"$@"} ;;
  *) sed -n '2,16p' "$0"; exit 2 ;;
esac
