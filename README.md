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

## C interface

`include\molscf\molscf.h` (C99) and `src\capi\capi.cpp` wrap SCF, options, perturbations and output for C, Fortran
(iso_c_binding) and Python. Opaque handle `molscf_scf*`; functions return 0 / negative status (`molscf_run`: 0 converged,
1 not converged), no exception crosses the boundary, `molscf_last_error()` gives a thread-local message. Atomic units,
row-major matrices in gtoint's basis-function order, explicit lengths on every buffer. `molscf::scan` is not wrapped:
loop over `molscf_set_strength` + `molscf_run`. Demo: `examples\c_api_demo.c`.

```c
#include "molscf/molscf.h"
static double quad(void* u, size_t n, const double* D, double* F) { F[0] = D[0]; return 0.5 * D[0] * D[0]; }
...
molscf_scf* s = molscf_create(3, Z, xyz_bohr, 0, 1, "def2-svp", NULL);   /* aux: NULL, "auto" or a name */
molscf_options o; molscf_options_default(&o); o.method = "pbe"; molscf_set_options(s, &o);
molscf_result r; r.struct_size = sizeof r;
molscf_add_callback(s, quad, NULL, 0.01);                                /* returns the perturbation index */
if (molscf_run(s, &r) < 0) fprintf(stderr, "%s\n", molscf_last_error());
molscf_destroy(s);
```

Python (ctypes) sketch, UNTESTED. molscf is built as a static library and ctypes cannot load that; a shared build
(`MOLSCF_BUILDING_SHARED`, export macro already in the header) does not exist yet.

```python
import ctypes as C
lib = C.CDLL("molscf.dll")                       # needs the shared build
lib.molscf_create.restype = C.c_void_p
lib.molscf_create.argtypes = [C.c_size_t, C.POINTER(C.c_int), C.POINTER(C.c_double), C.c_int, C.c_int, C.c_char_p, C.c_char_p]
lib.molscf_last_error.restype = C.c_char_p
Z = (C.c_int * 3)(8, 1, 1); xyz = (C.c_double * 9)(0, 0, .2226, 0, 1.4276, -.8904, 0, -1.4276, -.8904)
h = lib.molscf_create(3, Z, xyz, 0, 1, b"def2-svp", None) or exit(lib.molscf_last_error())
class R(C.Structure): _fields_ = [("n", C.c_size_t), ("energy", C.c_double), ("iters", C.c_int), ("conv", C.c_int)] + [(k, C.c_double) for k in ("en", "e1", "ej", "ek", "exc", "ep")]
r = R(); r.n = C.sizeof(R)
print(lib.molscf_run(C.c_void_p(h), C.byref(r)), r.energy); lib.molscf_destroy(C.c_void_p(h))
```

## Effective core potentials

`data\basis\def2-svp.gbs` and `def2-tzvp.gbs` hold the orbital basis and the def2 ECP of Rb-Rn (converted from occ's JSON by
`tools\convert_occ_basis.py`; `def2-universal-jkfit.gbs` has Rb-Rn as well), so one name serves both:

```cpp
molscf::SCF scf(mol, molscf::load_basis(mol, "def2-svp"));
scf.set_ecp(molscf::load_ecp(mol, "def2-svp"));   // include/molscf/ecp.hpp; C: molscf_set_ecp(scf, "def2-svp")
```
`set_ecp` adds the ECP matrix to the core Hamiltonian and uses Z - ncore for the electron count, nuclear attraction and repulsion
(`Molecule::ncore`, `Molecule::z_eff`); `Atom::Z` stays the true atomic number (grid radii, Molden `[Pseudo]` section, SAD). An all-electron
basis name gives an empty list and changes nothing. The SAD guess uses the atom's ECP and the valence occupations. gtoint's ECP
integrals are slow and `gtoint::ecp` throws for many geometries ("radial quadrature did not converge"), see `tests\ref\README.md`.