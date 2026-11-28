# DUSK

DUSK (DFT and Unrestricted/restricted SCF Kernel) is a C++20 library for molecular Hartree-Fock and Kohn-Sham
calculations with Gaussian basis sets. All integrals come from the integral library BITE (formerly "gtoint");
functionals come from libxc. Windows + clang-cl is the only platform built and tested so far.

**New here? Read [docs/HANDOVER.md](docs/HANDOVER.md) first**: state of the project, how to build on a fresh
machine, what is verified, what is open. Conventions (units, basis-function order, options): `docs/conventions.md`.

Elsewhere (no `D:\` env): BITE's own bootstrap builds the same toolchain, and a git-ignored `CMakeUserPresets.json` points the
presets at it (`tools\build.ps1` finds Visual Studio's CMake when there is no standalone one):

    cd <BITE>; cmake -P cmake/Bootstrap.cmake          # clang-cl, lld, ninja, MKL, Intel OpenMP into <BITE>\.mambaenv
    tools\build.ps1 -Preset win-clang-release -BuildDir build\dusk-install -CMakeArgs '-DBITE_BUILD_TESTS=OFF -DBITE_WITH_LIBCINT_REF=OFF'
    cmake --install build\dusk-install --prefix <DUSK>\extern\bite
    # <DUSK>\CMakeUserPresets.json: presets local-release / local-debug inheriting win-clang-*, with CMAKE_C/CXX_COMPILER,
    # CMAKE_LINKER, CMAKE_AR, CMAKE_MAKE_PROGRAM, DUSK_ENV_PREFIX and PATH pointing into <BITE>\.mambaenv (llvm\Library\bin, env)
    cd <DUSK>; tools\build.ps1 -Preset local-release -Test

    # 1. bite, installed into extern\bite (once, or after bite changes)
    cd D:\Claude_Integration; tools\build.ps1 -BuildDir build\scf-install -CMakeArgs '-DBITE_BUILD_TESTS=OFF -DBITE_WITH_LIBCINT_REF=OFF'
    cmake --install D:\Claude_Integration\build\scf-install --prefix D:\Claude_SCF\extern\bite
    # 2. dusk
    tools\build.ps1 -Preset win-clang-release -Test        # or win-clang-debug; -Clean wipes the build dir
What it does: RHF/UHF/RKS/UKS (LDA, GGA, meta-GGA, global and range-separated hybrids); J/K integral-direct,
from stored integrals, or density-fitted (RI-J, RI-JK, AutoAux); ECPs (def2, Rb-Rn); SAD / core / small-basis
guesses; CDIIS + ADIIS and a trust-region second-order solver; external perturbations with a strength scan
(the hook for X-ray constrained wavefunction fitting); Molden and JSON output; a C interface.

```cpp
#include <dusk/scf.hpp>
dusk::Molecule mol = dusk::read_xyz("water.xyz");
dusk::Options opt;  opt.method = "pbe";                       // default: RHF
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), opt);
scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));   // optional: density fitting
dusk::Result r = scf.run();                                   // r.energy, r.wfn.C, r.wfn.D, ...
```

## Build

Needs: Visual Studio (C++ tools: MSVC STL and Windows SDK), CMake >= 3.25, and the BITE toolchain environment
(a micromamba prefix with clang-cl 22, lld, Ninja, static MKL and libiomp5md; on the development machine
`D:\Claude_Integration\.mambaenv`, created by BITE's own set-up - see BITE's README). `CMakePresets.json` pins
those paths: on another machine change them there (or in a `CMakeUserPresets.json`) and set `DUSK_ENV_PREFIX`.

    # 1. BITE (commit eb8e903 or later), installed into extern\bite (once, and again after BITE changes)
    cd <BITE checkout>; tools\build.ps1 -Preset win-clang-release -BuildDir build\dusk-install -CMakeArgs '-DBITE_BUILD_TESTS=OFF -DBITE_WITH_LIBCINT_REF=OFF'
    cmake --install <BITE checkout>\build\dusk-install --prefix <DUSK checkout>\extern\bite
    # 2. DUSK
    tools\build.ps1 -Preset win-clang-release -Test        # fast tests (~1 min); add -Slow for the long ones
                                                           # presets: win-clang-debug, win-clang-asan; -Clean wipes the build dir

Linux (x86-64) and macOS (Apple silicon) are built with `tools/build.sh`, which also runs the three CI jobs
(`.github/workflows/ci.yml`: Windows, Linux, macOS; fast tests). It needs bash, curl and a BITE checkout; clang 22,
CMake, Ninja, static MKL and Intel OpenMP (macOS: OpenBLAS and LLVM OpenMP) come from micromamba into `<root>`:

    tools/build.sh toolchain <root> <BITE checkout>   # once
    tools/build.sh bite <root> <BITE checkout>        # BITE into extern/bite (again after BITE changes)
    tools/build.sh dusk <root> -L fast                # configure, build, fast tests; no label = all tests

Options: `DUSK_BUILD_TESTS` (ON), `DUSK_WITH_LIBXC` (ON, libxc 6.2.2 via FetchContent, needs network on the first
configure; a parent project's `xc` target is reused), `DUSK_ENV_PREFIX`, `DUSK_BITE_PREFIX`. Extra configure
args: `-CMakeArgs '-DDUSK_WITH_LIBXC=OFF'`. Basis files (Gaussian94, with def2 ECPs) in `data\basis`.
DUSK can be consumed with `add_subdirectory` (NoSpherA2 does this on its branch `dusk-xcw`).

## C interface

`include\dusk\dusk.h` (C99) and `src\capi\capi.cpp` wrap SCF, options, perturbations and output for C, Fortran
(iso_c_binding) and Python. Opaque handle `dusk_scf*`; functions return 0 / negative status (`dusk_run`: 0 converged,
1 not converged), no exception crosses the boundary, `dusk_last_error()` gives a thread-local message. Atomic units,
row-major matrices in bite's basis-function order, explicit lengths on every buffer. `dusk::scan` is not wrapped:
loop over `dusk_set_strength` + `dusk_run`. Demo: `examples\c_api_demo.c`.
A host with its own basis library passes the shells instead of a name: `dusk_create_shells` with `dusk_shells` (per shell its atom,
l, primitive count; exponents and coefficients concatenated), orbital basis and optionally the auxiliary one; C++ hosts use
`dusk::Input` (`include\dusk\input.hpp`).

```c
#include "dusk/dusk.h"
static double quad(void* u, size_t n, const double* D, double* F) { F[0] = D[0]; return 0.5 * D[0] * D[0]; }
...
dusk_scf* s = dusk_create(3, Z, xyz_bohr, 0, 1, "def2-svp", NULL);   /* aux: NULL, "auto" or a name */
dusk_options o; dusk_options_default(&o); o.method = "pbe"; dusk_set_options(s, &o);
dusk_result r; r.struct_size = sizeof r;
dusk_add_callback(s, quad, NULL, 0.01);                                /* returns the perturbation index */
if (dusk_run(s, &r) < 0) fprintf(stderr, "%s\n", dusk_last_error());
dusk_destroy(s);
```

Python (ctypes) sketch, UNTESTED. dusk is built as a static library and ctypes cannot load that; a shared build
(`DUSK_BUILDING_SHARED`, export macro already in the header) does not exist yet.

```python
import ctypes as C
lib = C.CDLL("dusk.dll")                       # needs the shared build
lib.dusk_create.restype = C.c_void_p
lib.dusk_create.argtypes = [C.c_size_t, C.POINTER(C.c_int), C.POINTER(C.c_double), C.c_int, C.c_int, C.c_char_p, C.c_char_p]
lib.dusk_last_error.restype = C.c_char_p
Z = (C.c_int * 3)(8, 1, 1); xyz = (C.c_double * 9)(0, 0, .2226, 0, 1.4276, -.8904, 0, -1.4276, -.8904)
h = lib.dusk_create(3, Z, xyz, 0, 1, b"def2-svp", None) or exit(lib.dusk_last_error())
class R(C.Structure): _fields_ = [("n", C.c_size_t), ("energy", C.c_double), ("iters", C.c_int), ("conv", C.c_int)] + [(k, C.c_double) for k in ("en", "e1", "ej", "ek", "exc", "ep")]
r = R(); r.n = C.sizeof(R)
print(lib.dusk_run(C.c_void_p(h), C.byref(r)), r.energy); lib.dusk_destroy(C.c_void_p(h))
```

## Effective core potentials

`data\basis\def2-svp.gbs` and `def2-tzvp.gbs` hold the orbital basis and the def2 ECP of Rb-Rn (converted from occ's JSON by
`tools\convert_occ_basis.py`; `def2-universal-jkfit.gbs` has Rb-Rn as well), so one name serves both:

```cpp
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
scf.set_ecp(dusk::load_ecp(mol, "def2-svp"));   // include/dusk/ecp.hpp; C: dusk_set_ecp(scf, "def2-svp")
```
`set_ecp` adds the ECP matrix to the core Hamiltonian and uses Z - ncore for the electron count, nuclear attraction and repulsion
(`Molecule::ncore`, `Molecule::z_eff`); `Atom::Z` stays the true atomic number (grid radii, Molden `[Pseudo]` section, SAD). An all-electron
basis name gives an empty list and changes nothing. The SAD guess uses the atom's ECP and the valence occupations. bite's ECP
integrals are slow and `bite::ecp` throws for many geometries ("radial quadrature did not converge"), see `tests\ref\README.md`.

## Performance

Overnight benchmark (2026-11-26/27, i9-13900 with 8-11 % median background load, def2-SVP, def2-universal-jkfit, DUSK e85d50d against occ): SCF time DUSK / occ, median ratio [95 % interval], n = 7 pairs.
Alanine HF is the one case where DUSK is slower (1.13 [1.09, 1.15] at 8 threads, n = 14). Details, caveats, thread scaling and profile: [`docs\performance.md`](docs/performance.md).

| sucrose | HF (8 threads) | PBE (8) | B3LYP (8) | r2SCAN (24) |
|---|---|---|---|---|
| DUSK / occ | 0.93 [0.92, 0.94] | 0.72 [0.72, 0.77] | 0.79 [0.79, 0.80] | 0.84 [0.84, 0.86] |
