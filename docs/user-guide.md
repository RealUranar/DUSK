# DUSK user guide

A walk through the C++ API with examples. Every header in `include/dusk/` documents its functions in full; this
guide shows how they fit together. Units are atomic units throughout (bohr, hartree) unless a function says
otherwise. `examples/tour.cpp` contains the main examples of this page as one program that compiles and runs:

```bash
build/tour tests/ref/geom/water.xyz
```

Conventions (basis-function order, spin storage, every option in detail) are in [conventions.md](conventions.md).

## 1. Molecule and basis

```cpp
#include <dusk/scf.hpp>

dusk::Molecule mol = dusk::read_xyz("water.xyz");               // XYZ in angstrom, stored in bohr
dusk::Molecule ion = dusk::read_xyz("water.xyz", /*charge=*/1, /*multiplicity=*/2);
bite::Basis basis  = dusk::load_basis(mol, "def2-svp");          // name or path to a Gaussian94 file
```

A `Molecule` can also be filled directly: `atoms` (each `bite::Atom` has `Z` and a position in bohr), `charge`,
`multiplicity`.

Bundled basis sets (`data/basis/`, Gaussian94 format, spherical functions): `sto-3g`, `def2-svp`, `def2-svpd`,
`def2-tzvp`, `cc-pvdz`, `cc-pvtz`, `cc-pvqz`, `cc-pv6z`; auxiliary sets `def2-universal-jkfit`, `def2-svp-rifit`,
`def2-tzvp-rifit`, `cc-pv6z-rifit`. The def2 files contain the def2 ECPs of Rb-Rn. Any other Gaussian94 file
(from the Basis Set Exchange, for example) is loaded by its path. `dusk::set_basis_directory(dir)` or the
environment variable `DUSK_BASIS_DIR` changes where names are looked up.

A program with its own basis library and input format fills a `dusk::Input` (shells as exponents and
coefficients, atoms, options) and calls `dusk::make_scf(input)`; see `include/dusk/input.hpp`.

## 2. Running an SCF

```cpp
dusk::SCF scf(mol, basis);           // RHF with default options
dusk::Result r = scf.run();

r.converged;                         // bool
r.energy;                            // total energy, hartree
r.components;                        // "nuclear", "one_electron", "coulomb", "exchange", "xc", "perturbation"
r.wfn.C[0], r.wfn.eps[0];            // MO coefficients (nbf x nmo, MOs in columns), orbital energies
r.wfn.total_density();               // AO density, alpha + beta
```

Matrices are `dusk::Matrix`: row-major, `m(i, j)`, `m.data()`, `m.rows`, `m.cols`. Spin index 0 is alpha and 1 is
beta. A restricted wavefunction stores only index 0, and `D[0]` is the **alpha** density (half of the total):
use `total_density()` when you want the total.

`run()` can be called again: it restarts from the previous orbitals and reuses integrals and grids unless an
option they depend on changed.

## 3. Options

```cpp
dusk::Options opt;
opt.method = "b3lyp";                                   // "hf" (default) or a functional
opt.reference = dusk::Reference::Unrestricted;          // Restricted (default) or Unrestricted
opt.convergence = dusk::Convergence::tight();           // or sloppy(), or set the five thresholds
opt.max_iterations = 200;
opt.threads = 8;                                        // 0 = OpenMP default
opt.verbosity = 0;                                      // 0 silent, 1 one line per iteration, 2 timings
dusk::SCF scf(mol, basis, opt);
```

Frequently used fields:

| Field | Default | What it does |
|---|---|---|
| `method` | `"hf"` | Hartree-Fock or a functional (section 4) |
| `reference` | `Restricted` | `Unrestricted` for UHF/UKS. `RestrictedOpen` is experimental, do not use it |
| `jk` | `Auto` | `Direct`, `Stored` (integrals in memory), `RI` (density fitting), `Auto` picks |
| `guess` | `SAD` | `Core`, `SAD`, `SmallBasis` (a `guess_basis` calculation projected up), `Read` |
| `convergence` | energy 1e-7, commutator 1e-6, ... | all five criteria must hold |
| `second_order` | `Auto` | trust-region second-order solver when DIIS stalls; `On`, `Off` |
| `damping`, `level_shift` | 0 | for difficult cases |
| `stability_check` | false | lowest orbital-Hessian eigenvalue after convergence; follows saddle points downhill |
| `broken_symmetry` | 0 | degrees of HOMO-LUMO mixing in the UHF guess, to reach broken-symmetry solutions |
| `grid_level` | 3 | DFT grid, 1 (coarse) .. 5 (reference) |
| `memory_mb` | 8000 | budget for stored integrals and the RI tensor |

The full list with every value's effect: `include/dusk/options.hpp` and [conventions.md](conventions.md).

## 4. Density functionals

`method` takes an alias (`lda`/`svwn`, `svwn5`, `pbe`, `blyp`, `b3lyp`, `b3lyp5`, `pbe0`, `tpss`, `scan`,
`r2scan`, `wb97x`) or libxc names, comma-separated for exchange and correlation:

```cpp
opt.method = "pbe";
opt.method = "gga_x_pbe,gga_c_pbe";        // the same
opt.method = "hyb_gga_xc_b3lyp";
```

LDA, GGA, meta-GGA, global and range-separated hybrids are supported. Not supported: double hybrids, VV10,
laplacian-dependent meta-GGAs, elements beyond Z = 86 in DFT.

## 5. Density fitting

Give an auxiliary basis and `jk = Auto` (the default) uses RI-J and RI-K:

```cpp
#include <dusk/autoaux.hpp>

scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));
scf.set_aux_basis(dusk::auto_aux(mol, scf.basis()));   // or one generated from the orbital basis (AutoAux)
```

## 6. Effective core potentials

```cpp
#include <dusk/ecp.hpp>

dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
scf.set_ecp(dusk::load_ecp(mol, "def2-svp"));   // before run(); a no-op for an all-electron basis
```

## 7. External fields and other perturbations

A perturbation adds `strength * E_p[D]` to the energy and its derivative to the Fock matrix. Built in:

```cpp
#include <dusk/perturbation.hpp>

auto f = scf.add_perturbation(dusk::electric_field(scf, {0, 0, 1}), 0.005);   // 0.005 a.u. along z
auto q = scf.add_perturbation(dusk::point_charges(scf, {{-0.8, {0, 0, 6.0}}}));  // charge, position (bohr)
auto v = scf.add_perturbation(dusk::one_electron_perturbation(V));             // E_p = Tr(D V)
scf.set_strength(f, 0.01);                                                     // change it between runs
```

Your own term, as a callback or as a class (`evaluate` gets the total AO density `D` and fills `F = dE_p/dD`):

```cpp
scf.add_perturbation(dusk::callback_perturbation([](const dusk::Matrix& D, dusk::Matrix& F) {
  F(0, 0) = D(0, 0);                     // E_p = D_00^2 / 2
  return 0.5 * D(0, 0) * D(0, 0);
}), 0.01);

struct MyTerm : dusk::Perturbation {
  double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override { /* ... */ return 0.0; }
  // optional: response() for second-order convergence, save()/restore() for internal state
};
scf.add_perturbation(std::make_shared<MyTerm>(), 1.0);
```

Continuation in one strength, each point starting from the previous orbitals, with step halving on failure:

```cpp
auto points = dusk::scan(scf, f, /*start=*/0.0, /*step=*/0.002,
                         [](const dusk::ScanPoint& p) { return p.strength < 0.02; });
for (const auto& p : points) std::printf("%8.4f %18.10f\n", p.strength, p.result.energy);
```

`examples/field_scan.cpp` is a complete program around this.

## 8. Correlated methods (MP2, CCSD, CCSD(T))

On a converged Hartree-Fock result with exact integrals (not RI), RHF or UHF:

```cpp
#include <dusk/mp2.hpp>
#include <dusk/cc.hpp>

dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
dusk::Result hf = scf.run();

dusk::MP2Result m = dusk::mp2(scf, hf, {.frozen_core = 1});
m.e_total; m.e_corr; m.D_relaxed;           // relaxed density by default (MP2Options::relaxed)

dusk::CCResult c = dusk::cc(scf, hf, {.frozen_core = 1});
c.e_ccsd; c.e_triples; c.e_total; c.D;      // CCSD, (T), CCSD(T), unrelaxed CCSD density
```

These are straightforward implementations that keep all MO integrals in memory: fine for small molecules
(CCSD up to roughly 60 basis functions), not tuned for speed. Densities are AO spin densities, both spins stored.

## 9. Output

```cpp
#include <dusk/io.hpp>

dusk::write_molden("water.molden", mol, scf.basis(), r.wfn);   // orbitals for viewers (l <= 4)
dusk::write_json("water.json", r);                              // energies, components, orbital energies
dusk::write_json("water_full.json", r, /*matrices=*/true);      // plus C, D, F
```

Progress of a run: `scf.set_iteration_callback([](const dusk::IterationInfo& it) { ... })`.

## 10. C interface

`include/dusk/dusk.h` (C99) wraps creation, options, perturbations, results and output for C, Fortran
(`iso_c_binding`) and other languages. Functions return 0 or a negative status, `dusk_run` returns 1 when not
converged, and `dusk_last_error()` gives the message. No exception crosses the boundary.

```c
#include "dusk/dusk.h"

const int Z[3] = {8, 1, 1};
const double xyz[9] = {0, 0, 0.2226, 0, 1.4276, -0.8904, 0, -1.4276, -0.8904};   /* bohr */
dusk_scf* s = dusk_create(3, Z, xyz, /*charge*/ 0, /*mult*/ 1, "def2-svp", NULL); /* aux: NULL, "auto" or a name */
dusk_options o; dusk_options_default(&o); o.method = "pbe";
dusk_set_options(s, &o);
dusk_result r; r.struct_size = sizeof r;
if (dusk_run(s, &r) < 0) fprintf(stderr, "%s\n", dusk_last_error());
printf("E = %.10f\n", r.energy);
dusk_destroy(s);
```

Matrices come out through `dusk_get_matrix` (row-major, explicit buffer lengths), the nuclear gradient of the last
run through `dusk_nuclear_gradient` (section 11). `examples/c_api_demo.c` is a
complete program. DUSK is a static library only, so languages that load shared libraries at run time (Python
ctypes) cannot use it yet.

## 11. Nuclear gradients

Analytic first derivatives of the SCF energy with respect to the atom positions:

```cpp
dusk::Options opt;
opt.method = "pbe";
opt.convergence = dusk::Convergence::tight();        // see the note on convergence below
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), opt);
dusk::Result r = scf.run();

dusk::Matrix g = scf.gradient(r);                    // natom x 3, dE/dR in hartree/bohr; force = -g
g(0, 2);                                             // dE/dz of the first atom
dusk::Matrix g0 = scf.gradient(r, /*grid_response=*/false);
```

`r` must be the result of the last `run()` of the same `SCF` object, with no option changed in between.

| Covered | Not covered: `gradient` throws |
|---|---|
| RHF, UHF | ROHF / ROKS |
| LDA, GGA, meta-GGA, global hybrids, range-separated hybrids (RKS and UKS) | perturbations with a non-zero strength (fields, point charges, your own terms) |
| exact four-index integrals (`JKMethod::Direct`, `Stored`) | a basis whose linear dependencies were projected out (`nmo < nbf`) |
| density fitting (`JKMethod::RI`, an auxiliary basis): RI-J, RI-K, short-range RI-K | density fitting with a linearly dependent auxiliary basis (directions of the fitting metric dropped) |
| effective core potentials | density-fitted exchange whose fitted tensor did not fit `Options::memory_mb` |
| | a run that did not converge; second derivatives; gradients of MP2 and coupled cluster |

An unsupported case throws (`std::invalid_argument`, `std::logic_error` when `run()` is missing or stale,
`std::runtime_error` when the SCF did not converge); it never returns an approximate gradient.

From C: `dusk_nuclear_gradient(scf, grid_response, out, nout)` after `dusk_run` writes the same numbers into
`out[3 * natom]` (`[atom][x y z]`, hartree/bohr). A case the table excludes returns `DUSK_ERR_FAILED` with the
reason in `dusk_last_error()`, a missing run `DUSK_ERR_NO_RESULT`; nothing is written then.

**Density fitting.** With an auxiliary basis (`scf.set_aux_basis(...)`, section 5) the gradient is the exact
derivative of the density-fitted energy: the three-index integrals (mu nu|P) and the metric (P|Q) are both
differentiated, so the auxiliary functions move with their atoms and nothing is neglected. It therefore agrees with
finite differences of the density-fitted energy as closely as the exact gradient does with the exact energy, and
it differs from the exact-integral gradient by the fitting error. Measured with def2-SVP and
def2-universal-jkfit (`tests/test_gradient.cpp`; water, H2S, CH3, HI with ECP), largest values in hartree/bohr:

| | against finite differences | against pyscf 2.15.1, same auxiliary basis | density-fitted minus exact gradient |
|---|---|---|---|
| RI-J (LDA, PBE, TPSS) | 5.5e-10 | 3.9e-10 | 2.4e-6 (water) to 1.2e-4 (H2S) |
| RI-JK (RHF, UHF, B3LYP) | 9.0e-10 | 5.9e-10 | 3.4e-6 (water B3LYP) to 8.0e-5 (H2S) |
| short-range RI-K (wB97X) | 3.9e-10 | 1.1e-7, see below | 3.0e-6 |

The pyscf column for DFT compares the difference between the density-fitted and the exact-integral gradient of each
program, in which the quadrature error cancels (grid level 3; 7e-9 on level 1, and 6e-8 to 8e-8 for the gradients
themselves on level 5). The short-range exchange of a range-separated hybrid is fitted with
erfc(omega r)/r in the integrals and in the metric, as in the energy. pyscf does the same for a functional with
short-range exchange only (HSE06: agreement 1.7e-9); for wB97X it fits the full-range and the long-range (erf)
exchange instead, a different approximation of the same energy, hence 1.1e-7.

HSE06 has no finite-difference figure: its energy is not smooth enough for one, with exact integrals as well. On
water the analytic gradient minus the five-point finite difference along one direction is 3.0e-6, -3.0e-6 and
9.0e-6 hartree/bohr at steps of 0.01, 0.005 and 0.0025 bohr, the pattern of noise of about 1e-8 hartree in the
energy (cause not established), while the analytic gradient agrees with pyscf's to 8e-8 on grid level 5. The
other functionals tested (LDA, PBE, B3LYP, TPSS, r2SCAN, wB97X) agree with their finite differences to 3e-9.

Density-fitted exchange keeps a three-index intermediate of nocc x nbf x naux doubles while the gradient is
computed and needs the fitted tensor of the run in memory (`gradient` throws when the tensor did not fit
`Options::memory_mb`). RI-J alone has no such limit. The three-index derivative integrals of the exchange part
are computed shell block by shell block without further screening; its speed on large molecules is not measured.

**Convergence.** The formula assumes a stationary energy, so the error of the gradient is of the order of the
orbital gradient the SCF leaves behind, not its square as for the energy. Use `Convergence::tight()` or tighter
thresholds for geometry work and finite-difference comparisons.

**DFT grid (`grid_response`).** With `grid_response = true` (the default) the quadrature is differentiated too:
the Becke weights depend on the atom positions and every grid point moves with its atom. The result is then the
exact derivative of the energy DUSK computes on that grid, on any grid level, and the gradient sums to zero over
the atoms. With `false`, weights and points are held fixed (the default of pyscf, `grid_response = False`, and of
most programs): cheaper, but the gradient carries a grid-dependent error and the forces do not sum to zero. The
Lebedev spheres keep their orientation in space, so a DFT energy and gradient are invariant under rotation of the
molecule only to the accuracy of the grid, with either setting.

**Grid error of the gradient.** Measured on water/def2-SVP (distorted geometry of `tests/test_gradient.cpp`),
largest component in hartree/bohr against pyscf 2.15.1 on an unpruned (400, 5810) grid per atom (converged to
1e-9: its two `grid_response` settings agree to that), with the grid response on both sides:

| `grid_level` | wB97X | TPSS |
|---|---|---|
| 3 | 1.2e-5 | 5.4e-6 |
| 4 | 4.1e-6 | 9.3e-7 |
| 5 | 3.0e-7 | 8.3e-8 |

Level 5 is as large as pyscf's unpruned (200, 1454) grid, and there the two programs agree to 6e-10 hartree/bohr
(energies to 3e-10 hartree) for both functionals and both `grid_response` settings, so what the table shows is the
quadrature, not the formulas; pyscf on (200, 1454) is off its own (400, 5810) result by the same 3.0e-7 and 8.3e-8.
PBE, B3LYP and LDA are an order of magnitude less sensitive (6e-8 or better at level 5 against pyscf on (150, 974)).
There is no grid finer than level 5.
