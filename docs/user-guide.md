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
| `nl_grid_level` | 0 | grid of the VV10 double integral (section 4): 0 = two levels below `grid_level`, or 1..5 |
| `memory_mb` | 8000 | budget for stored integrals and the RI tensor |

The full list with every value's effect: `include/dusk/options.hpp` and [conventions.md](conventions.md).

## 4. Density functionals

`method` takes an alias (`lda`/`svwn`, `svwn5`, `pbe`, `blyp`, `b3lyp`, `b3lyp5`, `pbe0`, `tpss`, `scan`,
`r2scan`, `wb97x`, `vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, `scan-l`, `r2scan-l`) or libxc names,
comma-separated for exchange and correlation:

```cpp
opt.method = "pbe";
opt.method = "gga_x_pbe,gga_c_pbe";        // the same
opt.method = "hyb_gga_xc_b3lyp";
opt.method = "wb97x-v";                    // = "hyb_gga_xc_wb97x_v", with VV10 non-local correlation
```

LDA, GGA, meta-GGA (also those that need the laplacian of the density), global and range-separated hybrids and
VV10 non-local correlation are supported. Refused with `std::invalid_argument` and the reason: unknown names,
Yukawa range separation, functionals for which libxc has no energy or no potential, two VV10 components in one
method, elements beyond Z = 86. Double hybrids are NOT detected: they would run without their MP2 part.

### VV10 non-local correlation

A functional whose libxc definition carries a VV10 term (`vv10` = rPW86 + PBE correlation + VV10, `lc-vv10`,
`wb97x-v`, `wb97m-v`, `b97m-v`, or any libxc name with it) gets the VV10 energy and its Fock contribution in
every SCF iteration (self-consistent, restricted and unrestricted). The parameters b and C are libxc's
(`xc_nlc_coef`), e.g. 6.0 and 0.01 for wB97X-V. The VV10 energy is part of `components["xc"]`.

The VV10 double integral runs on a second, coarser grid, because its cost grows with the square of the number
of points while the integrand is smooth:

| option | default | meaning |
|---|---|---|
| `nl_grid_level` | 0 | grid of the VV10 double integral: 0 = two levels below `grid_level` (at least 1), or 1..5 |

Water, def2-SVP, VV10 energy of one density (0.04363 Eh) on the levels 1 to 4: 6 500, 16 700, 32 100 and 67 400
points, errors 5e-7, 4e-9, 1e-9 Eh and the reference; 0.03, 0.2, 0.5 and 2.5 s per evaluation on two threads.
The default (level 1 under `grid_level` 3) is therefore converged to better than 1e-6 Eh; level 5 has no pruning
and is only meant for checks on small molecules (water: 640 000 points, minutes per evaluation).

Checked against pyscf 2.15.1 (its grids (150, 974) for XC and (75, 302) for VV10, both unpruned; DUSK
`grid_level` 5, `nl_grid_level` 3): water/def2-SVP total energies of the five aliases agree within 2.3e-8 Eh,
except B97M-V with 1.3e-7, which is pyscf's XC grid (4e-9 against its (200, 1454) grid). Ar2 at 3.76 A, def2-TZVP,
with VV10, wB97X-V and B97M-V: totals within 1.6e-7 Eh and interaction energies (-5.6e-4, -5.5e-4, -4.3e-4 Eh)
within 1.1e-7 Eh; against pyscf's (200, 1454) grid 7e-8 and 3e-8 Eh. On the defaults (`grid_level` 3, VV10 on
level 1) the water totals are within 4.2e-7 Eh and the Ar2 interaction energies within 2.5e-6 Eh of those
references (moving VV10 from level 2 to 3 changes the Ar2 interaction energy by 1e-7 Eh, the XC grid from
level 4 to 5 by 1e-6 Eh: the XC grid dominates). The numbers per grid level are in the tests "dft: VV10 ..."
and "slow-dft: VV10 ...".

### Functionals of the laplacian

Meta-GGAs that need the laplacian of the density (`scan-l`, `r2scan-l`, `mgga_x_br89`, ...) use the second
derivatives of the basis functions on the grid; nothing has to be set. They are more sensitive to the grid than
the tau-based ones: E_xc of one water density moves by 3e-6 Eh (r2SCAN-L) and 9e-5 Eh (SCAN-L) between
`grid_level` 4 and 5, against 5e-7 Eh for Becke-Roussel 89. pyscf does not run these functionals; E_xc of the
HF density of water was compared with libxc called on pyscf's (150, 974) grid: BR89 2e-8 Eh, r2SCAN-L 3e-6 Eh,
SCAN-L 1e-5 Eh (the last two limited by the grids of both programs). The second-order solver takes their
response from a finite difference of the potential, as for every meta-GGA.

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

Matrices come out through `dusk_get_matrix` (row-major, explicit buffer lengths). `examples/c_api_demo.c` is a
complete program. DUSK is a static library only, so languages that load shared libraries at run time (Python
ctypes) cannot use it yet.
