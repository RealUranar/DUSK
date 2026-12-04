# DUSK

DUSK (DFT and Unrestricted/restricted SCF Kernel) is a C++20 library for molecular Hartree-Fock, Kohn-Sham DFT and
small-molecule correlated calculations with Gaussian basis sets. It is meant to be embedded: a host program builds an
`SCF` object, adds its own terms to the energy if it needs to, runs it and reads the wavefunction back. Integrals
come from the integral library [BITE](https://github.com/RealUranar/BITE), functionals from
[libxc](https://libxc.gitlab.io).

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
  unrelaxed CCSD and CCSD(T) densities. Plain in-memory implementations for small molecules.
- **Output**: Molden and JSON files. **C interface** for C, Fortran and others.

Energies are checked against pyscf, ORCA and occ (`docs/crosscheck.md`).

## Platforms

| | Compiler | BLAS / LAPACK | Status |
|---|---|---|---|
| Linux x86-64 | clang 22 | Intel MKL or OpenBLAS | all tests pass |
| macOS, Apple silicon | Apple clang 21 | Accelerate | all tests pass |
| Windows x64 | clang-cl 22 | Intel MKL | all tests pass |

## Quick start

```bash
git clone https://github.com/RealUranar/DUSK.git dusk
git clone https://github.com/RealUranar/BITE.git bite
cd dusk
tools/build.sh toolchain ~/dusk-tools ../bite     # once: compiler, CMake, MKL into ~/dusk-tools (micromamba)
tools/build.sh bite      ~/dusk-tools ../bite     # build BITE and install it into extern/bite
tools/build.sh dusk      ~/dusk-tools -L fast     # build DUSK into build/release and run the fast tests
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
| `dusk_cli [input file] key=value ...` | any calculation of the library (SCF, DFT, D4, gradient, MP2 to CCSD(T), DF and local correlation, densities) without C++, one JSON object out; every key in [docs/user-guide.md](docs/user-guide.md), section 13 |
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
- [docs/crosscheck.md](docs/crosscheck.md): agreement with pyscf and ORCA, case by case
- [docs/performance.md](docs/performance.md): timings against occ

For developers:
- [docs/HANDOVER.md](docs/HANDOVER.md): state of the project, code layout, what is verified, open work
- [docs/TODO.md](docs/TODO.md): planned work; [docs/CHANGES.md](docs/CHANGES.md): notable changes
- [docs/literature.md](docs/literature.md): the methods and their sources

## Not supported

Gradients and geometry optimisation, cartesian basis functions, point-group symmetry, solvent models, relativistic
Hamiltonians beyond ECPs, double hybrids, ROHF/ROKS (experimental only), a shared-library build. The full list is
at the end of [docs/conventions.md](docs/conventions.md).

## Licence

BSD 2-Clause ([LICENSE](LICENSE)), the licence of NoSpherA2. Third-party parts keep their own: libxc, which the build
downloads, is under the MPL 2.0; the D4 and EEQ parameter tables are Apache-2.0 (`data/d4/README.md`, `data/eeq/README.md`, each with its `LICENSE`).
