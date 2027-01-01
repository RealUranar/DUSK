# Geometry optimisation

Minimisation of the energy with respect to the nuclear positions on DUSK's analytic gradients (`SCF::gradient`), or on
any other energy-and-gradient function. Quasi-Newton (BFGS update) with rational-function (RFO) steps inside a trust
radius, in redundant internal coordinates with a Lindh model Hessian, and in Cartesian coordinates when the internals
fail or are asked for. One bond, angle, dihedral or direction can be held (`OptOptions::hold`, `hold_direction`). Relaxed scans and
transition states: [reaction-path.md](reaction-path.md).

## API

`include/dusk/opt.hpp`:

```cpp
/// When an optimisation has converged: all five criteria at once (geomeTRIC's "GAU" set is the default).
struct OptConvergence {
  double energy = 1e-6;    ///< |E_k - E_k-1|, hartree
  double grms = 3e-4;      ///< RMS over the atoms of |dE/dR_atom|, hartree/bohr
  double gmax = 4.5e-4;    ///< largest |dE/dR_atom|, hartree/bohr
  double drms = 2.2676713e-3;  ///< RMS over the atoms of |R_atom,k - R_atom,k-1|, bohr (1.2e-3 angstrom)
  double dmax = 3.4015070e-3;  ///< largest |R_atom,k - R_atom,k-1|, bohr (1.8e-3 angstrom)
  static OptConvergence normal();  ///< the default above (geomeTRIC GAU)
  static OptConvergence tight();   ///< geomeTRIC GAU_TIGHT: 1e-6, 1e-5, 1.5e-5, 4e-5 A, 6e-5 A
  static OptConvergence loose();   ///< geomeTRIC GAU_LOOSE: 1e-6, 1.7e-3, 2.5e-3, 6.7e-3 A, 1e-2 A
};

enum class OptCoordinates {
  Redundant,  ///< redundant internals (bonds, angles, dihedrals, out-of-plane); Cartesian when they fail (default)
  Cartesian   ///< Cartesian coordinates throughout (model Hessian from the internals, if they can be built)
};

struct OptOptions {
  OptConvergence convergence;
  OptCoordinates coordinates = OptCoordinates::Redundant;
  int max_steps = 100;          ///< energy+gradient evaluations, the start included
  double trust = 0.3;           ///< initial trust radius: largest step norm in the optimisation coordinates (bohr, rad)
  double trust_max = 1.0;
  double trust_min = 1e-3;      ///< below this an uphill step is taken instead of being rejected
  bool grid_response = true;    ///< SCF overloads: SCF::gradient(r, grid_response)
  int verbosity = 0;            ///< 1: one line per step on stdout
  std::function<void(const OptStep&)> on_step;  ///< called after every evaluation (progress, a trajectory file)
};

/// One evaluated geometry.
struct OptStep {
  int step = 0;                 ///< 0: the start
  Molecule molecule;            ///< positions in bohr
  double energy = 0;
  Matrix gradient;              ///< natom x 3, hartree/bohr
  double energy_change = 0;     ///< from the previous accepted geometry (0 at the start)
  double grms = 0, gmax = 0, drms = 0, dmax = 0;   ///< as OptConvergence measures them (d*: 0 at the start)
  double trust = 0;             ///< trust radius after this step
  bool cartesian = false;       ///< the step that led here was taken in Cartesian coordinates
  bool rejected = false;        ///< energy rose: the optimiser went back to the previous geometry
  int scf_iterations = 0;       ///< SCF overloads: iterations of this geometry's run()
};

struct OptResult {
  bool converged = false;
  Molecule molecule;            ///< the last accepted geometry (the minimum when converged)
  double energy = 0;
  Matrix gradient;
  std::vector<OptStep> trajectory;   ///< every evaluation, rejected ones included
  int evaluations = 0;               ///< = trajectory.size()
  bool cartesian = false;            ///< some step was taken in Cartesian coordinates (fallback or requested)
  std::string message;               ///< why it stopped: "converged", "max_steps", ...
  std::optional<Result> scf;         ///< SCF overloads: the SCF result of the final geometry (orbitals for a restart)
};

/// What the optimiser minimises: energy and gradient (natom x 3, hartree/bohr) at a geometry.
struct EnergyGradient {
  double energy = 0;
  Matrix gradient;
  int scf_iterations = 0;       ///< reported in OptStep, optional
};
using EnergyGradientFunction = std::function<EnergyGradient(const Molecule&)>;
/// Builds the SCF of a geometry: basis on the atoms, auxiliary basis, ECP, perturbations, options.
using SCFFactory = std::function<SCF(const Molecule&)>;

/// Any energy: an SCF with dispersion added, a solvent model, a model potential. Exceptions of `f` propagate.
OptResult optimize(const Molecule& start, const EnergyGradientFunction& f, const OptOptions& oo = {});
/// One SCF object per geometry from `make`, run() warm-started from the previous geometry's orbitals (Loewdin-
/// orthonormalised in the new overlap metric, SCF::set_guess), then SCF::gradient(r, oo.grid_response).
/// `add` (optional) is added to the SCF energy and gradient: a dispersion correction (d3_dispersion).
OptResult optimize_scf(const Molecule& start, const SCFFactory& make, const OptOptions& oo = {},
                       const EnergyGradientFunction& add = {});
/// The same with load_basis(mol, basis) and, for a basis that has them, load_ecp(mol, basis) (as dusk_cli's ecp=auto).
OptResult optimize(const Molecule& start, const std::string& basis, const Options& o, const OptOptions& oo = {});
/// The same with make_scf(in) at every geometry (in.positions replaced; in.start, if set, starts the first run).
OptResult optimize(const Input& in, const OptOptions& oo = {});
```

Deviation from the backlog signature `optimize(const Input&, const Options&, const OptOptions&)`: `Input` already holds
an `Options` (`Input::options`); a second one would have to override it, so the `Input` overload takes none.

### What throws

- Whatever the energy function throws, unchanged: `SCF::gradient` for a method without gradients (ROHF, COSX with
  the overlap fit, a `set_jk_builder` run, an unconverged SCF, ...). The step it happened at is lost; `on_step`
  has seen every step before it.
- `std::invalid_argument`: no atoms; a gradient that is not natom x 3 or not finite; an energy that is not finite;
  options out of range (`max_steps < 1`, `trust <= 0`, `trust_min > trust_max`, a negative criterion);
  `optimize(Input)` with model terms (`Input::perturbations`: a term holds data of one geometry).

## Algorithm

1. **Coordinates.** Bonds between atoms closer than 1.3 x (sum of covalent radii, Pyykko-Atsumi as in `dusk::eeq`);
   fragments are joined by their shortest inter-fragment distance (as many times as needed); angles between every
   pair of bonds at an atom (below 175 degrees); proper dihedrals about every bond (both outer angles below 175 degrees);
   an out-of-plane coordinate (improper dihedral) at every atom with exactly three bonded neighbours. Wilson B matrix
   analytic. Generalised inverse of G = B B^T (eigenvalues below 1e-8 dropped). The set must span 3N-6 (3N-5 for a
   linear molecule) internal degrees of freedom; if not, or for one or two atoms, Cartesian coordinates are used.
2. **Model Hessian.** Lindh, Bernhardsson, Karlstrom, Malmqvist, Chem. Phys. Lett. 241, 423 (1995): force constants
   k_r = 0.45 rho_ij, k_phi = 0.15 rho_ij rho_jk, k_tau = 0.005 rho_ij rho_jk rho_kl with rho_ij = exp(alpha_ij
   (r_ref,ij^2 - r_ij^2)) and the row-dependent alpha, r_ref of the paper (rows beyond the third use the third),
   assigned to the redundant internals (diagonal); out-of-plane coordinates as dihedrals. In Cartesian coordinates
   H_x = B^T H_q B (plus 1e-4 on the diagonal) from the internals when they can be built, else 0.5 x unit matrix.
3. **Step.** Internal gradient g_q = G^- B g_x. The redundant directions are projected out (P = G G^-;
   H~ = P H P + 1000 (1 - P), Peng et al. J. Comput. Chem. 17, 49 (1996)). RFO step from the augmented Hessian; if
   longer than the trust radius, the step on the trust sphere that minimises the quadratic model (level shift found
   by bisection). Back-transformation to Cartesians iteratively (x += B^T G^- (q_target - q(x)), dihedral differences
   wrapped into (-pi, pi]) to 1e-10 or 50 iterations; if it diverges, the iterate closest to the target is kept; if
   that is still off by more than half the step, the optimiser switches to Cartesian coordinates for the rest of the run.
4. **Hessian update.** BFGS in the optimisation coordinates, skipped when s^T y <= 0 (keeps H positive definite).
5. **Trust radius.** ratio = actual / predicted energy change: < 0.25: trust = |step| / 4 (not below trust_min);
   > 0.75 with a step of at least 0.9 trust: trust = min(2 trust, trust_max). An energy rise larger than half the
   predicted decrease (dE > 0, ratio < -0.5) with trust above trust_min rejects the step: back to the previous geometry
   and its gradient, trust = |step| / 4, new step. Below trust_min rises are accepted (the energy's own noise).
6. **Invariance checks.** The internals cannot follow overall translations and rotations. If the part of the gradient that belongs to them
   (an external field, point charges) is above 1e-4 Eh/bohr at any atom, the optimiser switches to Cartesian coordinates. Until 2026-12-30 the
   net force and torque themselves were compared with 1e-4: the torque that a DFT grid leaves grows with the molecule, and glycine trimer,
   sucrose and larger molecules went to Cartesian coordinates and needed twice the steps (glycine trimer PBE/def2-SVP 62 instead of 30).
   An angle of the set that opens beyond 175 degrees rebuilds the internals (model Hessian again), or switches to
   Cartesian coordinates when the new set does not span the molecule.
7. **Convergence.** After every accepted step, all five criteria of `OptConvergence` (measured per atom as geomeTRIC
   does). At the start, the gradient criteria alone (a geometry that already is a minimum stops after one evaluation).
   Differences to geomeTRIC: a criterion is met at equality (`<=`, geomeTRIC `<`), and the displacement is the plain
   Cartesian difference of the two geometries, where geomeTRIC first aligns them (Kabsch). An internal step has no
   overall rotation to first order, so both agree there; in Cartesian coordinates with an external field the
   unaligned displacement is the larger, i.e. the stricter criterion.
8. **SCF restart.** The previous geometry's orbitals, Loewdin-orthonormalised in the new overlap (C (C^T S C)^-1/2),
   go to `set_guess`; the SCF options are the caller's (use `Convergence::tight()`: the gradient is exact to the
   orbital gradient left by the SCF).

Not done (by design or for later): more than one constraint, linear-bend coordinates (a linear chain
takes the Cartesian path), a Hessian guess from a frequency calculation, GDIIS, line searches. Alanine in the test set
of the backlog was left out: `tests/ref/geom/alanine.xyz` is the zwitterion, which has no gas-phase minimum (a proton
moves to the carboxylate), so it is no test of the optimiser.

## UFF: a force field for rough structures

`include/dusk/uff.hpp`: the Universal Force Field of Rappe, Casewit, Colwell, Goddard and Skiff, J. Am. Chem. Soc. 114, 10024 (1992),
H to Lr, as an `EnergyGradientFunction`: bond stretch, angle bend, torsion, inversion, van der Waals, no charges. It cleans up a drawn
molecule before a quantum-chemical optimisation; its energies compare geometries of one molecule with one bond list, nothing else.

```cpp
dusk::OptResult r = dusk::optimize_uff(mol, dusk::parse_bonds("1-2:1, 2-3:1.5"));   // atoms from 1; or dusk::guess_bonds(mol)
```

`optimize_uff` calls `optimize` with other options (`uff_options()`): Cartesian coordinates (the redundant internals cost about 1 s per
step for 92 atoms, 0.02 s here), the exact Hessian by differences, with the absolute values of its eigenvalues, anew every 5
evaluations, a trust radius that grows with the square root of the number of atoms, and the criteria 1e-5 Eh, 5e-4 and 1e-3 Eh/bohr. It
moves every coordinate of the start by up to 0.01 bohr, since a flat drawing of a tetrahedral atom has no force out of its plane.

**Atom types** come from the elements and the bonds: C, N and O by their pi bonds (`_R`: aromatic, conjugated, or an N or O with a lone pair
next to a pi bond), S and P by the number of neighbours and the sum of the bond orders, Ti, Fe, Mo, W and Re `3` or `6` below and above
4.5 neighbours; every other element has one type in the table. **Corrections to the printed formulas:** the electronegativity term
shortens a bond (eq 2 prints a plus); the bend of a linear centre is K (1 + cos theta) (eq 10 with n = 1 has its maximum at 180 degrees).

**Beyond the paper**, for the shapes that drawings have:

- Inversion terms also for sp2 N and O (6 kcal/mol), as in RDKit; the paper gives them for C only.
- Three-membered rings: the natural angles at an sp2 atom are 60 and 150 degrees, as in RDKit. With 120 cyclopropene loses its shape.
- A metal with four neighbours is planar or tetrahedral, a centre with five a square pyramid or a trigonal bipyramid, as in the start; a
  metal with two is linear; above six there is no bend, the van der Waals terms of the neighbours place them.
- No bend or torsion over the bond of a metal to an olefin or a ring that it holds side-on: Fe-C in ferrocene is 2.05 angstrom.
- For clashes the bend with n = 3 and 4 goes on rising below its maximum at 60 and 45 degrees, and the van der Waals term goes on as a
  straight line below half its distance. No sensible structure is there.

**Against RDKit 2026.09.3** (`tests/test_uff.cpp`, `tools/gen_uff_refs.py`): with the same bonds, every term agrees to 1e-5 kcal/mol in 23
molecules. Known differences:

- O_R (110 degrees), S_R (92.2) and N_2 (111.2) bend about their natural angle (eq 11); RDKit bends every sp2 atom about 120. Acetic acid,
  phenol, anisole, furan, thiophene, imines. C-S-C in thiophene is 88 degrees here, 97 there (experiment 92).
- The inversion constant 50 kcal/mol is for a C with a multiple bond to O; RDKit has it for a C next to any sp2 O (phenol).
- Allene and ketene have C_2 and O_2; RDKit counts their crossed double bonds as conjugated (C_R, O_R).
- The threefold torsion of propene is for an sp2 atom next to the sp2 centre; RDKit has it for one next to the sp3 centre too.
- Rh6+3 has the paper's Z = 3.508 (3.5 in RDKit).

UFF itself knows no torsion about an sp atom (allene turns freely), and makes amides with C-N of order 1 too long: give 1.41, the paper's
order, or let `guess_bonds` find 1.5.

**Time** (FLOWOFFICE, 8 threads, three runs each on a machine with other jobs; start: every coordinate off by 0.2 angstrom at random):

| molecule | atoms | evaluations | time |
|---|---|---|---|
| methanesulfonanilide | 20 | 27 | 0.05-0.18 s |
| ibuprofen | 33 | 20 | 0.05-0.07 s |
| a tetrapeptide | 53 | 35 | 0.26-0.29 s |
| cholesterol skeleton | 74 | 25 | 0.36-0.43 s |
| n-C30H62 | 92 | 25 | 0.55-0.71 s |
| paclitaxel | 113 | 41 | 1.3-1.8 s |

An evaluation of 100 atoms takes 0.2 ms; the steps of the optimiser (two eigenvalue problems of 3N) are nearly all of it.

## Command line

`task=opt method=uff [bonds="1-2:1, 2-3:1.5"]` optimises with UFF and writes the JSON without any SCF; `basis` is not needed, and keys
that need a wavefunction are refused. Without `bonds` they are guessed from the distances.


`dusk_cli task=opt` optimises, then runs everything else asked for (properties, `post`, `td`, `gradient`) at the final
geometry. Keys: `opt_coordinates` (`redundant` | `cartesian`), `opt_convergence` (`normal` | `tight` | `loose`),
`opt_energy`, `opt_grms`, `opt_gmax`, `opt_drms`, `opt_dmax` (atomic units: hartree, hartree/bohr, bohr), `opt_max_steps`,
`opt_trust`, `opt_xyz` (final geometry, XYZ in angstrom), `opt_trajectory` (every evaluation, multi-frame XYZ). With
`dispersion=d3bj|d3zero|d4` the D3 or D4 energy and gradient are part of the optimised energy;
double hybrids are refused with `task=opt`. JSON: `"optimization": {"converged", "message", "evaluations",
"rejected_steps", "cartesian", "energy", "energies", "grms", "gmax", "final_geometry" (angstrom)}`. Exit code 1 when the
optimisation did not converge. The occ input reader still refuses `driver = "opt"` (its message names
`dusk::optimize(read_occ_input(...))`): occ's `opt_*` keys have other units and meanings in different occ versions, so
they stay ignored with a note.

## Tests (`tests/test_opt.cpp`, suite `opt`)

References: pyscf 2.15.1 + geomeTRIC 1.1.1 (`tools/gen_opt_refs.py`, `tests/ref/opt_pyscf.inc`), same starting
geometries, def2-SVP read from DUSK's own `data/basis`, DFT on DUSK's grid (level 3, `dusk_grid` of
`tools/gen_pyscf_gradient_refs.py`) with pyscf's grid response, so both programs minimise the same energy. The reference
minimum comes from very tight geomeTRIC criteria (1e-9 Eh, 1e-6 / 1.5e-6 Eh/bohr, 1e-5 / 1.5e-5 angstrom), the step
count from geomeTRIC's defaults. DUSK runs with the default `OptConvergence` and `Convergence::tight()` SCFs. Checks:
converged, |E - E_min| < 1e-6 Eh, RMSD after superposition below a per-case bound (2e-3 bohr water, 1e-3 ethanol,
5e-3 hydrogen peroxide and ethanol PBE, 1e-2 butane), at most 2-3 evaluations more than geomeTRIC, no Cartesian
fallback, and every warm-started SCF needs fewer iterations than the cold first one.

| molecule, method | evaluations DUSK / geomeTRIC | E(DUSK) - E_min | RMSD to the reference minimum |
|---|---|---|---|
| water HF | 6 / 5 | 3.0e-10 Eh | 1.3e-5 bohr |
| water PBE | 5 / 4 | 4.5e-8 Eh | 4.1e-4 bohr |
| ethanol HF | 8 / 8 | 5.4e-9 Eh | 8.4e-5 bohr |
| hydrogen peroxide HF (soft torsion) | 6 / 8 | 3.7e-8 Eh | 1.2e-3 bohr |
| ethanol PBE (slow) | 7 / 9 | 9.1e-8 Eh (2.0e-6 against pyscf's orientation) | 1.3e-3 bohr |
| ethanol PBE, tight criteria (slow) | 10 / - | -2.3e-9 Eh | 8.1e-5 bohr |
| n-butane HF, gauche (slow) | 9 / 10 | 9.9e-9 Eh | 8.3e-4 bohr |

E_min of a DFT case is DUSK's energy of the reference structure superimposed onto DUSK's final one: a DFT grid is
not invariant to rotations of the molecule, and the same structure in pyscf's orientation differs by up to 2e-6 Eh
(ethanol PBE, grid level 3). For HF it is pyscf's energy.

Other cases: Wilson B matrix against central differences (ethanol, hydrogen peroxide, formaldehyde with its
out-of-plane coordinate, distorted ammonia; 1e-8) and its rank 3N-6; a Lennard-Jones tetramer from a distorted
start to the regular tetrahedron in internal and Cartesian coordinates (energy -6 epsilon to 1e-9 relative, distances
to 1e-4), the same with a tether on one atom (net force: switches to Cartesian), a start at the minimum (one
evaluation), a diatomic, `max_steps`; refused options and functions; Cartesian water/HF; `optimize(Input)` from an occ
input and `optimize_scf` give the same steps; ROHF throws from the optimiser (X2C optimises since 2026-12-19: test_x2c "x2c: optimisation reaches pyscf's minimum (HBr HF/def2-SVP)"). Fast part of the suite: ~3 s on 8
threads; "slow-opt: ethanol PBE and n-butane HF/def2-SVP reach pyscf's minimum" ~15 s.
