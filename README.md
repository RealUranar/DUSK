# molscf

C++20 molecular SCF library (work in progress). Build chain only; no SCF code yet.

Needs: Visual Studio (C++ tools), CMake >= 3.25, and the gtoint toolchain env
(`D:\Claude_Integration\.mambaenv`: clang-cl, lld, Ninja, static MKL, libiomp5md).

    # 1. gtoint, installed into extern\gtoint (once, or after gtoint changes)
    cd D:\Claude_Integration; tools\build.ps1 -BuildDir build\scf-install -CMakeArgs '-DGTOINT_BUILD_TESTS=OFF -DGTOINT_WITH_LIBCINT_REF=OFF'
    cmake --install D:\Claude_Integration\build\scf-install --prefix D:\Claude_SCF\extern\gtoint
    # 2. molscf
    tools\build.ps1 -Preset win-clang-release -Test        # or win-clang-debug; -Clean wipes the build dir

Options: `MOLSCF_BUILD_TESTS` (ON), `MOLSCF_WITH_LIBXC` (ON, libxc 6.2.2 via FetchContent, needs network on the first
configure), `MOLSCF_ENV_PREFIX`. Extra configure args: `-CMakeArgs '-DMOLSCF_WITH_LIBXC=OFF'`.
Basis files (Gaussian94) in `data\basis`.
