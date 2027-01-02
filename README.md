# DUSK

DUSK (DFT and Unrestricted/restricted SCF Kernel) is a C++20 library for molecular Hartree-Fock, Kohn-Sham DFT and
small-molecule correlated calculations with Gaussian basis sets. It is meant to be embedded: a host program builds an
`SCF` object, adds its own terms to the energy if it needs to, runs it and reads the wavefunction back. Integrals
come from the integral library [BITE](https://github.com/RealUranar/BITE), functionals from
[libxc](https://libxc.gitlab.io).

New to DUSK, and here to compute molecules rather than to write programs? Start with the **[manual](docs/manual/README.md)**.

## Features

- **SCF**: RHF, UHF, RKS, UKS; LDA, GGA, meta-GGA (with tau or the laplacian), global and range-separated
  hybrids, VV10 non-local correlation (wB97X-V, wB97M-V, B97M-V, ...) from libxc's definitions.
- **Coulomb and exchange**: integral-direct, from stored integrals, or density-fitted (RI-J, RI-K, with a given
  or an automatically generated auxiliary basis).
- **Effective core potentials**: def2 ECPs for Rb-Rn.
- **Convergence**: SAD, core and small-basis guesses; CDIIS and ADIIS; a trust-region second-order solver;
  stability analysis that follows saddle points; damping, level shifts, rescue of diverging runs.
- **External terms**: electric fields, point charges, one-electron operators, or any user-defined functional of
  the density, with a continuation scan in their strength (for example X-ray constrained wavefunction fitting).
- **Correlated methods** on RHF/UHF: MP2 energy with unrelaxed and relaxed density; CCSD, CCSD(T) and the
  unrelaxed and relaxed CCSD and CCSD(T) densities; MP3, MP4, double hybrids, local and density-fitted correlation,
  CASCI/FCI. In-memory implementations with disk spill for small and medium molecules.
- **Nuclear derivatives**: analytic gradients (RHF, UHF, RKS, UKS with exact or RI integrals, ECPs, fields and point
  charges, VV10, C-PCM, X2C by finite differences of the X2C term, COSX without the overlap fit); geometry
  optimiser (BFGS/RFO in redundant internals); Hessians by finite differences of gradients or analytic (RHF, RKS,
  UHF, UKS, RI-JK, range-separated hybrids, point charges); harmonic frequencies and RRHO thermochemistry.
- **Relativity and solvent**: spin-free X2C-1e for all-electron bases (energy, gradient, optimisation, finite-difference
  Hessian); implicit solvent (C-PCM, IEF-PCM, COSMO) for SCF, TDDFT, MP2/CCSD on the solvated reference and
  gradients. Semi-numerical exchange (COSX) as an opt-in K builder.
- **Excited states and response**: TDA/RPA TDDFT and TDHF, CPKS products.
- **Output**: Molden and JSON files. **C interface** for C, Fortran and others (also as a shared library for Python ctypes), `find_package(dusk)` after `cmake --install`, `dusk_cli` for scripted runs, occ-style `.toml` input files (`dusk::read_occ_input`).

Energies and derivatives are checked against pyscf, ORCA and occ (`docs/crosscheck.md`).

### What is supported

Y = supported and tested, F = by finite differences of analytic gradients, - = refused (the refusal names the reason). The
cell-by-cell matrix with test names is in [docs/user-guide.md](docs/user-guide.md), section 3 ("What is supported" and
"What combines with what").

| Method | Energy | Gradient / optimisation | Hessian, frequencies | Properties |
|---|---|---|---|---|
| RHF, UHF (exact, RI-JK) | Y | Y | analytic (exact, RI-JK) | TDHF/CIS, MP2, CC densities, CPKS |
| RKS, UKS: LDA, GGA, global and range-separated hybrids | Y | Y | analytic (exact, RI-JK) | TDDFT |
| meta-GGA (tau) | Y | Y | F | TDDFT |
| VV10 functionals | Y | Y | F | TDDFT |
| laplacian meta-GGA | Y | - | - | TDDFT |
| double hybrids | Y | - | - | MP2 part only |
| COSX exchange | Y | Y (`cosx_overlap_fit = false`) | F (`cosx_overlap_fit = false`) | TDDFT |
| X2C (all-electron bases) | Y | Y (X2C term by differences) | F | MP2, CCSD, TDDFT |
| ECP | Y | Y | Y | TDDFT, MP2 |
| C-PCM, IEF-PCM, COSMO | Y | Y | F | TDDFT, MP2/CCSD without reaction-field relaxation |
| ROHF / ROKS (experimental) | Y | - | - | ROHF-MP2, CI |
| host J/K builder (`set_jk_builder`) | Y | - | - | TDDFT, MP2, CCSD |


## Platforms

| | Compiler | BLAS / LAPACK | Status |
|---|---|---|---|
| Linux x86-64 | clang 22 | Intel MKL or OpenBLAS | all tests pass |
| macOS, Apple silicon | Apple clang 21 | Accelerate | all tests pass |
| Windows x64 | clang-cl 22 | Intel MKL | all tests pass |

## Quick start

```bash
git clone --recursive https://github.com/RealUranar/DUSK.git dusk   # BITE comes along as extern/bite-src
cd dusk
tools/build.sh toolchain ~/dusk-tools             # once: compiler, CMake, MKL into ~/dusk-tools (micromamba)
tools/build.sh dusk      ~/dusk-tools -L fast     # build BITE and DUSK into build/release, run the fast tests
build/release/tour tests/ref/geom/water.xyz       # RHF, PBE, UHF, a field, MP2, CCSD(T) on water
```

Building by hand, on macOS and on Windows, and every CMake option: **[docs/building.md](docs/building.md)**.

## A first program

```cpp
#include <cstdio>
#include <dusk/scf.hpp>

int main() {
  dusk::Molecule mol = dusk::read_xyz("water.xyz");     // angstrom in the file
  dusk::Options opt;
  opt.method = "pbe";                                    // default: Hartree-Fock
  dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), opt);
  scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));   // optional: density fitting
  dusk::Result r = scf.run();
  std::printf("E = %.10f Eh, converged: %d\n", r.energy, r.converged);
}
```

```cmake
add_subdirectory(external/bite EXCLUDE_FROM_ALL)
add_subdirectory(external/dusk EXCLUDE_FROM_ALL)
add_executable(myapp main.cpp)
target_link_libraries(myapp PRIVATE dusk::dusk)
```

More: unrestricted and open-shell runs, ECPs, fields and custom energy terms, MP2 and coupled cluster, output, the C
interface: **[docs/user-guide.md](docs/user-guide.md)**.

## Example programs

Built with the library (option `DUSK_BUILD_PROGRAMS`, on by default) into the build directory:

| Program | What it does |
|---|---|
| `tour <xyz>` | the main features in one run (`examples/tour.cpp`) |
| `dusk_cli [input file] key=value ...` | any calculation of the library (SCF, DFT, D3/D4, gradient, `task=opt`/`freq`, TDDFT, MP2 to CCSD(T), DF and local correlation, densities) without C++, one JSON object out; every key in [docs/user-guide.md](docs/user-guide.md), section 13 |
| `run_scf <xyz> <basis> [uhf] [charge] [mult]` | one SCF; `DUSK_METHOD`, `DUSK_AUX`, `DUSK_THREADS`, `DUSK_GRID`, `DUSK_VERBOSITY` in the environment set the options |
| `field_scan <xyz> <basis> <Fmax> <nsteps> [molden]` | RHF in a growing electric field along z |
| `c_api_demo` | the C interface, water with a user-defined energy term |

```bash
DUSK_METHOD=b3lyp DUSK_AUX=def2-universal-jkfit build/release/run_scf tests/ref/geom/water.xyz def2-tzvp
build/release/run_scf tests/ref/geom/ch3.xyz def2-svp uhf 0 2
build/release/field_scan tests/ref/geom/water.xyz def2-svp 0.02 10 water.molden
```

Geometries for trying things out are in `tests/ref/geom/`.

## Documentation

For users:
- [docs/building.md](docs/building.md): requirements, building on each platform, CMake options, use as a subproject, tests
- [docs/user-guide.md](docs/user-guide.md): the API with examples
- [docs/conventions.md](docs/conventions.md): units, basis-function order, spin storage, every option, what is not supported
- [docs/geomopt.md](docs/geomopt.md), [docs/hessian.md](docs/hessian.md), [docs/hessian-analytic.md](docs/hessian-analytic.md), [docs/reaction-path.md](docs/reaction-path.md): optimiser, frequencies, analytic Hessian
- [docs/x2c.md](docs/x2c.md), [docs/pcm.md](docs/pcm.md), [docs/cosx.md](docs/cosx.md), [docs/double-hybrids.md](docs/double-hybrids.md): relativity, solvent, semi-numerical exchange, double hybrids
- [docs/crosscheck.md](docs/crosscheck.md): agreement with pyscf and ORCA, case by case
- [docs/performance.md](docs/performance.md): timings against occ

For developers:
- [docs/HANDOVER.md](docs/HANDOVER.md): state of the project, code layout, what is verified, open work
- [docs/TODO.md](docs/TODO.md): planned work; [docs/CHANGES.md](docs/CHANGES.md): notable changes
- [docs/literature.md](docs/literature.md): the methods and their sources

## Not supported

Cartesian basis functions, point-group symmetry beyond an exactly invariant SCF density (C++ `SCF::set_symmetry`, no
speed-up yet, [docs/symmetry.md](docs/symmetry.md)), ROHF/ROKS beyond the experimental `RestrictedOpen`, relativistic
Hamiltonians beyond ECPs and spin-free X2C-1e, solvent models beyond the electrostatic PCM family, gradients of double hybrids
and runs with a host J/K builder, analytic Hessians of meta-GGA, VV10, X2C, PCM, COSX and a uniform field, transition-state
searches. Every refusal throws with its reason; the full list is at the end of [docs/conventions.md](docs/conventions.md).

## Version numbers

`major.minor.patch`, for example 0.1.2. From the first release, 0.1.0, on:

- **Third digit (0.1.0 to 0.1.1): corrections only.** Errors, crashes, documentation. Inputs, results files and programs built on 0.1.0 go on working. A
  correction that changes numbers says so, with the size of the change, in [docs/CHANGES.md](docs/CHANGES.md).
- **Second digit (0.1.x to 0.2.0): new features**, new defaults, and every change of the interface or of an option. Recompile programs that use DUSK.
- **First digit:** 1.0.0 is the first version whose interface is meant to last.

Each release is a tag `v0.1.0` on a commit whose complete test suite has passed, with a fixed version of BITE. Work on the next features goes on in `main`; corrections
of a release go to its branch (`release-0.1`) and to `main`. `find_package(dusk 0.1)` accepts every 0.1.x and no 0.2.

## Licence

BSD 2-Clause ([LICENSE](LICENSE)), the licence of NoSpherA2. Third-party parts keep their own, among them libxc (MPL 2.0) and the D3, D4 and EEQ
parameters (Apache 2.0): [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) lists all of them. `cmake --install` puts the list and the licence texts into
`share/doc/dusk/licences`; pass them on with every program that contains DUSK.
