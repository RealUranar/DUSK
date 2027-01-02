# Semi-numerical exchange (COSX / sgX)

Status: energy (HF, global and range-separated hybrids, RHF/UHF) since 2026-12-18. Analytic gradient (and so
geometry optimisation) since 2026-12-19 without the overlap fit only (`cosx_overlap_fit = false`; with the fit, the
default, `SCF::gradient` throws), section "Gradient". Frequencies by central differences of that gradient (`hessian_fd`,
`dusk_cli task=freq`) since 2026-12-19, also without the fit only, section "Frequencies"; no analytic Hessian.

## What it computes

K of a symmetric density D with one AO-pair distribution on a grid and the other analytic:

    K~_{uv} = sum_g X_gu sum_t A_g[v][t] F_gt,   F = W X P D,   K = (K~ + K~^T) / 2

X_gu = chi_u(r_g) on grid points r_g with weights w_g (W = diag w), A_g[v][t] = (v t | 1/|r - r_g|) (the operator of
`omega` as everywhere in bite: 0 = 1/r, > 0 erf, < 0 erfc), contracted by `bite::contract_point_potential` with a
`bite::PointPotentialPlan` built once per builder. P is the overlap fit (Izsak and Neese 2011, ORCA's and pyscf's
default): P = S_n^-1 S with S_n = X^T W X the overlap on the grid; P = 1 without it. This is pyscf's
`sgx_jk.get_jk_favorj` (non-P-junction path, `optk = False`) term for term, so with pyscf's grid the two agree to the
integral screening.

A non-symmetric density (`JKBuilder::build_nonsymmetric`, response and TDDFT) gets K[D] = (K~[D] + K~[D^T]^T) / 2,
which reduces to the symmetric formula for D = D^T and keeps K[D]^T = K[D^T] as the exact exchange does.

Response products (the Hessian-vector products of `FockModel::response` and `response_products`: second-order SCF,
stability, TDDFT, Z-vector) use K without the overlap fit (P = 1) through `JKBuilder::set_response_mode`. The fitted K is
not self-adjoint as a map of D: sum D1 . K[D2] - sum D2 . K[D1] is about 5e-4 of the value (water, pyscf's grid), the size
of the COSX error, while P = 1 is exactly self-adjoint (X W X on both sides). With the fitted K the TDDFT Davidson, which
assumes symmetric A and A +- B, did not converge in 100 iterations (water def2-SVP, HF and B3LYP, TDA and RPA); with P = 1
it takes as many iterations as with exact K. Fock builds and the exact step change of the line search keep the fit.

J is not semi-numerical: RI-J when an auxiliary basis was set (`SCF::set_aux_basis`), else the four-index J that
`JKMethod::Auto` would pick without one (Stored if it fits `memory_mb`, else Direct; spill as there). 
A range-separated hybrid has one builder for both ranges, of the operator `full / r + sr erfc(omega r)/r` (`KOperator`: wB97X
1 and -0.842, HSE06 0 and 0.25), and with it everything a global hybrid has: coarse grid, stored potentials, single precision, the one
K on the final grid. It works because erf(omega r)/r with a Gaussian charge of exponent p is 1/r with one of exponent p omega^2 / (p + omega^2)
(`bite::ExecOptions::full_part`, `omega_part`). Only with `hessian_threshold` above `integral_threshold` or an auxiliary basis of the
response are there two builders, 1/r and erfc (omega != 0), the second without J and without a coarse grid.
Shortcut: RI-J is DUSK's RIBuilder asked for J only, so it still sets up the three-index tensor B that RI-K would use
(memory and set-up time of RI-JK; a J-only fit would need only (mn|P) contractions).

## API

`include/dusk/options.hpp`:

    enum class JKMethod { Direct, Stored, RI, Auto, COSX };   // COSX appended: the values of the others stay
    struct Options {
      ...
      int cosx_grid_level = 1;        // grid of the K build: DUSK's DFT grid of this level (1..5), independent of grid_level
      bool cosx_overlap_fit = true;   // P = S_n^-1 S (see above); false: P = 1
      bool cosx_grid_schedule = true; // SCF iterations on a coarse grid first (see "Grid schedule")
    };

All three are part of the model key (changing them rebuilds the J/K builders). The C API takes `DUSK_JK_COSX`, `cosx_grid_level` and `cosx_overlap_fit`; `cosx_grid_schedule` is C++-only (the C API keeps its
default, on; no `dusk_options` field, to leave the struct layout alone). `dusk_cli` key `jk=cosx`, `cosx_grid_level=`, `cosx_overlap_fit=`,
`cosx_schedule=`.

`src/cosx/cosx.hpp` (internal):

    namespace dusk {
    class CosxBuilder final : public JKBuilder {
     public:
      // points: 3 per point (bohr), weights: one per point. j: the J builder (null: a build asking for J throws).
      CosxBuilder(const bite::Basis& basis, std::vector<double> points, std::vector<double> weights, const Options& opt,
                  double omega, std::unique_ptr<JKBuilder> j);
      void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
      void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
      std::size_t npoints() const;
      // the grid schedule: K of build() from the coarse builder while set_low_precision(true) holds
      void set_coarse(std::unique_ptr<CosxBuilder> coarse);
      bool set_low_precision(bool on) override;
      void set_k_threshold(double t);    // screening of the contraction (default Options::integral_threshold)
      bool fitted() const;               // overlap fit in use
      const double* fit_eigen() const;   // smallest, largest eigenvalue of the grid overlap relative to S
    };
    // The grid of Options::cosx_grid_level (dft::make_grid, points pruned), K screening 10 x integral_threshold, the J
    // builder described above (none for omega != 0) and, with cosx_grid_schedule and omega == 0, the coarse builder.
    std::unique_ptr<JKBuilder> make_cosx(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux,
                                         const Options& opt, double omega);
    }

`make_jk` (src/integrals/jk.hpp) gets a last parameter `const Molecule* mol = nullptr`; `JKMethod::COSX` with a
molecule goes to `make_cosx`. Callers without a molecule (the exact builders of SAD, MP2 response, which ask for
exact integrals) get the four-index builder `Auto` would give without an auxiliary basis. `FockModel` passes the
molecule, so the SCF, its second-order steps, stability analysis and the response/TDDFT products all use COSX K.

Refusals: `SCF::set_jk_builder` with `jk = COSX` (std::invalid_argument at run(), as for RI: the host's builder
would replace COSX); `SCF::gradient` with `jk = COSX` and the overlap fit on (std::invalid_argument, "... set
cosx_overlap_fit = false"); `hessian_fd` and `hessian_analytic` with `jk = COSX`; the correlated
methods that refuse an RI reference (mp2, cc, df_correlation, local_correlation) refuse a COSX reference the same way
(their exact integrals do not match a COSX Fock operator).

With a symmetry (`SCF::set_symmetry`) both grids hold the points of the symmetry-unique atoms only (docs/symmetry.md,
"Reduced quadratures"); the grid schedule and the stored potentials below work on them.

## Grid schedule (2026-12-19)

Gradients use the points of the final builder (`CosxBuilder::gradient` of the `cosx_grid_level` grid), never the
coarse one, so they belong to the converged energy. An overlap fit that the final grid cannot carry
(ill-conditioned or singular grid overlap) is dropped with a printed warning; the coarse grid then drops the schedule or the fit likewise.

ORCA's idea: the early SCF iterations do not need the final grid. With `cosx_grid_schedule` (default on) and a cold
start (no start orbitals), the SCF takes K from a coarse grid through `JKBuilder::set_low_precision` (the hint the RI
builder uses for single-precision K): the guess Fock matrix, the step length of the first iteration and the DIIS
iterations until the commutator falls below 5e-5, or below 1e-4 once it stays above 0.4 of the last one, or has stopped falling below 1e-2
(or the run leaves DIIS for SOSCF / second order).

Then K is built once in full on the final grid, K_f[D_f], and the stored DIIS matrices are shifted by the difference of
the two grids. Later changes come from the coarse grid at the final screening threshold (since 2026-12-29):

    K = K_f[D_f] + K_c[D - D_f],   E_x takes its first-order part in D - D_f from K_f

so what is left of the coarse grid in the energy is of second order in a density change of about 1e-4. HF def2-SVP against
full rebuilds on the final grid: glycine trimer 3e-8, sucrose 9e-8, 100 atoms 4e-8, 476 atoms 1.6e-6 Eh. With
`convergence.commutator` below 1e-6, and in second-order steps, everything after the switch is on the final grid. A coarse iteration
before the switch is never the converged one (as a single-precision one). At the switch the search for the lowest energy
(the energy-rise checks of the DIIS ladder) restarts, the periodic full rebuilds count from it, and the coarse Fock
matrices leave the DIIS subspace if the first final-grid iteration did not lower the commutator by a fifth (water
aug-cc-pVTZ: kept, they held it at 3e-4 for three iterations; alanine def2-SVP: dropped, one iteration more).

Coarse grid: level `cosx_grid_level - 1`; at level 1 level 1's angular rules and pruning with 20 radial points per atom
(level 1: 30 H-He, 40 Li-Ne), 57 % of the points; K screening 300 x `integral_threshold` there, with the
largest |chi| of every point moved from X into the weights, so that the bound is that of K's elements (since 2027-01-01). Its own overlap fit;
shares the point-potential plan. With `grid_pruning = Light` both grids are others, with fewer points and a smaller error (docs/performance-xc.md,
"Light grids"). If its fit fails the conditioning check, no schedule (verbosity 1 says so).

Potentials kept between builds (since 2026-12-30): the coarse grid's A_g[v][t] depend on the geometry only, so they are
stored and the later coarse builds read them instead of computing them (`bite::PointPotentialStore`; ORCA's `Conv`, which
ORCA does not have for COSX). The first build, with the guess density, only sets the scale of F; the second one stores the
pairs that matter up to 1.5 times that scale. 16-bit integers with one scale per function pair and 8 points: the operator
is slightly different (1.6e-5 of an element at most) but the same in every iteration, and K_f[D_f] corrects it like the rest of the
coarse grid. The store gets what `memory_mb` leaves after everything else (verbosity 2: "for the COSX potentials"); what does
not fit is computed as before, the pairs with the fewest functions being kept first. None when less than a quarter would
fit, when the plan does not hold
all pairs, or for a run that never uses the coarse grid.

Why 1e-4: the first final-grid iteration starts at a commutator of 4e-5 (sucrose, alanine def2-SVP) to 3e-4 (water
aug-cc-pVTZ) whatever came before; the coarse iterations below that buy nothing. The final grid then needs 4-5
iterations, so the schedule costs about one iteration more than a run on the final grid alone (sucrose 11 instead of
10, alanine 12 instead of 11, water aug-cc-pVTZ 11 instead of 8). Not covered: warm starts (`SCF::set_guess`,
geometry steps) start on the final grid; a separate short-range builder (omega != 0) stays on the final grid.

Point pruning and K screening (`make_cosx`): grid points with |w_g| max_u chi_u(r_g)^2 below 100 x
`integral_threshold` are dropped (sucrose level 1: 8 %, energy 6e-10 Eh), and the contraction screens at 10 x
`integral_threshold` (sucrose: 9e-9 Eh, 11 % less time). Both are level 1's values: a grid of level L divides them by
its size relative to level 1 (2.5, 5, 10, 100 for levels 2-5; water 2.6, 4.9, 10.3, 98), because their error is a
sum over the points. Unscaled, water def2-SVP HF at level 5 was 3.9e-9 Eh off instead of 1.0e-10 (test "slow-cosx:
error against exact K shrinks with the grid ..."); scaled -9.9e-11, levels 1-4 within 7e-11 of the unpruned,
unscreened energy. `CosxBuilder` itself keeps `integral_threshold` (the pyscf comparison builds it directly).

Overlap fit conditioning: P = S_n^-1 S amplifies a density component by up to 1 / lambda_min, lambda the eigenvalues
of Y^T S_n Y with Y^T S Y = 1 (1 for an exact quadrature). The constructor throws std::runtime_error below 1e-2 (before:
only an exactly zero LU pivot, so a grid with fewer points than functions passed with a meaningless P). Measured
lambda_min: 0.99 water and alanine def2-SVP level 1, 0.98 water aug-cc-pVTZ level 1, 0.89 its coarse grid.

## Gradient (2026-12-19)

Without the overlap fit (P = 1) the exchange energy is a quadratic form on the grid,

    T = sum_s Tr(D_s K[D_s]) = sum_s sum_g w_g L_g^T A_g L_g,   L = X D_s (row g: sum_u chi_u(r_g) D_uv)

and K[D] is its exact half-derivative in D (self-adjoint), so the SCF energy is stationary in the orbitals and the
usual gradient (Hellmann-Feynman, Pulay via the energy-weighted density) holds with dT/dR at fixed D. Four parts
(`CosxBuilder::gradient`, src/cosx/cosx.cpp), per batch of points and density:

1. the AO centres in A_g: `bite::contract_point_potential_gradient` with left = f w L, right = L (its basis part), on a
   `PointPotentialPlan` with derivative data built per gradient call (within `memory_mb / 4`);
2. the AO values in L: 2 sum_g sum_u dX_gu (W H D)_gu with H = A L (`contract_point_potential`, screened as the energy),
   dX_gu/dR = -grad chi_u(r_g) on the atom of u (`bite::ao_values` deriv 1);
3. grid response, points: every point moves with its atom (dft::Grid::atom): +grad chi_u(r_g) of part 2 and bite's
   point part of 1 go to the point's atom;
4. grid response, weights: sum_g dw_g/dR L_g^T A_g L_g by `dft::becke_weight_gradient` on the grid of make_cosx,
   rebuilt at gradient time (pruned points enter with 0; `set_grid_origin` keeps the kept indices).

`SCF::gradient(r, grid_response)` adds f = -ax/4 (restricted, total density) or -ax/2 per spin, and for a range-separated hybrid
contracts once with 1/r and once with erfc. J is differentiated as the COSX builder
computed it: RI-J (with an auxiliary basis) or four-index. `grid_response = false` gives parts 1 and 2 only: the
derivative of the energy with the COSX points and weights frozen in space (and the XC grid's likewise). A builder of
given points (no `set_grid_origin`) has no grid response (std::logic_error).

Not done (stage 2): the overlap fit. With P = S_n^-1 S the energy Tr(D K~[P D]) is not the one the Fock matrix
K[D] = sym(K~[P D]) minimises (the fitted K is not self-adjoint, see above), so its gradient needs a Z-vector solve for
that mismatch plus dP/dR (S_n and S derivatives); pyscf's sgx gradient warns that it neglects that term. Refused
rather than approximated. The point pruning (`kPrune`) and the K screening (`kKScreen`) of make_cosx, both divided by the
level's size, are decided anew at every geometry; the gradient differentiates the energy with the kept points held fixed (the
screening enters only its value contraction H = A L, the derivative contraction is unscreened), so a point or term
crossing its threshold is a small step in the energy that the gradient does not see (measured below, "Review"). Finite
differences of these gradients: section "Frequencies".

Checks (tests/test_cosx_gradient.cpp): the exchange term at a fixed density against five-point differences, frozen
and moving grid (water, CH3 UHF); the SCF gradient against five-point differences (h = 5e-3 bohr) of DUSK's own COSX
energy (default grid settings, schedule on, pruning on) for water HF and B3LYP, CH3 UHF (fast) and HI with its ECP HF
and B3LYP, CH3 UKS-B3LYP, water wB97X and RI-J + COSX (slow); optimisation of water HF against exact K.
Measured 2026-12-19 (def2-SVP, level 1, schedule on, four-index J unless noted; "FD" = five-point difference along one
random direction, h = 5e-3 bohr; config A):

| system | analytic - FD (Eh/bohr) | max abs(g(COSX) - g(exact K)) | E(COSX) - E(exact K) | grid response: max change |
|---|---|---|---|---|
| exchange term at fixed D, water / CH3, frozen and moving grid (h = 1e-3) | <= 3e-11 | | | |
| water HF / B3LYP | -3.9e-9 / -4.0e-10 | 1.4e-4 / 2.8e-5 | -1.2e-6 / -2.0e-7 | 1.1e-4 / 1.4e-5 |
| CH3 UHF / UKS-B3LYP | 1.5e-9 / 2.5e-10 | 6.7e-5 / 1.3e-5 | 7.5e-6 / 8.2e-7 | 2.1e-4 / 3.9e-5 |
| HI (ECP) HF / B3LYP | -8.7e-10 / 2.2e-10 | 1.2e-4 / 2.4e-5 | -3.1e-5 / -6.3e-6 | 1.5e-4 / 2.8e-5 |
| water wB97X | -9.5e-10 | 3.3e-5 | -1.5e-5 | 5.5e-5 |
| water HF, RI-J + COSX (vs RI-JK) | -3.9e-9 | 1.3e-4 | -8.6e-5 | 1.1e-4 |
| alanine HF / B3LYP (16 threads, not a test) | 1.3e-9 / -2.4e-11 | 1.6e-3 / 3.1e-4 | -4.1e-5 / -1.1e-5 | |
| sucrose HF (not a test) | | 2.5e-3 | 9.2e-4 | |

The analytic gradient is the derivative of the COSX energy (1e-9 and below, the FD noise); the sum over atoms is
1e-14 (translational invariance with grid response). Its distance to the exact-K gradient is the COSX error of the
grid, which without the overlap fit is larger than the fitted energies of the "Accuracy" numbers (sucrose HF: 9e-4 Eh
without, 1.2e-4 with the fit). By grid level (alanine, max / rms abs(g(COSX) - g(exact K)), grid response
on; off in brackets): HF level 1 1.6e-3 / 4.4e-4 (5.7e-4 / 1.8e-4), level 2 2.2e-4 / 8.6e-5 (3.3e-4 / 9.1e-5), level 3
8.2e-5 / 2.7e-5 (6.3e-5 / 1.6e-5); B3LYP 3.1e-4 / 8.5e-5 (1.6e-4 / 4.6e-5), 4.5e-5 / 1.7e-5 (6.8e-5 / 3.0e-5), 1.6e-5 /
5.5e-6 (6.0e-5 / 2.5e-5). The error falls with the grid as the energy's does; on level 1 the grid response is the
larger part of it (as for coarse DFT grids), but only with it is the gradient the derivative of the energy the
optimiser sees. Optimisation (water HF): the COSX minimum lies 3.9e-6 Eh below
the exact-K one, distances within 7e-4 bohr, 5 evaluations as with exact K.

Review (2026-12-19, dusk_cli of the branch, config A, 16 threads, five-point differences of the user's energy along one
random direction, HF def2-SVP, schedule on):

- Default `integral_threshold` (1e-12; the tests use 1e-14): water level 1 analytic - FD -8.9e-9 / 7e-11 (h = 5e-3 /
  1e-3), alanine level 1 4.7e-9 / 4.0e-9 (5e-3 / 2e-3), alanine B3LYP -3.2e-8 (5e-3); water level 3 4e-9; water level 2 -7.6e-8,
  2.5e-7, 9.6e-8 at h = 5e-3, 1e-2, 2e-3 (no trend with h: steps of about 1e-10 Eh from the pruning / screening
  thresholds crossing), 1.4e-9 at 1e-14. So the threshold steps are invisible at the tests' threshold and stay below
  3e-7 Eh/bohr at the default, three orders below the COSX error and the optimiser's criteria.
- Thread determinism (alanine level 1 gradient): three runs at 16 threads bit-identical; 8 against 16 threads 5.4e-15.
- Is 1.6e-3 Eh/bohr the expected level-1 error? Yes, it is the grid's quadrature error, not a defect: the gradient
  matches the COSX energy to 5e-9 while that energy is 4.1e-5 Eh off exact K (no fit; the fit's level-1 error is
  1.2e-4 Eh for sucrose), and the error falls with the level as above. But at level 1 it exceeds the optimiser's
  default criteria (gmax 4.5e-4, grms 3e-4 Eh/bohr), and that matters. Alanine HF def2-SVP `task=opt` from
  bench/geom/alanine.xyz: exact K (`jk=direct`) 36 evaluations; COSX level 1 93 evaluations and a different structure
  (interatomic distances up to 0.96 angstrom away, rms 0.28; energy 2.5e-4 Eh above the exact-K minimum); COSX level 2
  86 evaluations, distances within 7.9e-3 angstrom (rms 2.3e-3), energy 6.3e-5 Eh below. More evaluations than exact K
  at both levels (the gridless HF surface against a grid's), but only level 2 reaches the same minimum.

Recommendation: for gradients and optimisations use `cosx_grid_level = 2` or higher (and `cosx_overlap_fit = false`).
The level is not raised automatically: the gradient must stay the derivative of the energy the run reports, and a
silent switch would change that energy; the level-1 default is kept for energies (the "Accuracy" numbers). A warning in
`optimize` / `dusk_cli task=opt` for COSX at level 1 is a possible follow-up (done 2026-12-19, Y7: `dusk_cli` task=opt and
task=freq print it on stderr, `optimize_scf` and `hessian_fd_scf` on stdout at verbosity >= 1).

Cost (sucrose def2-SVP HF, 45 atoms, 16 threads, shared node, one run each): RI-J + COSX SCF 52.3 s (12 iterations),
gradient 45.0 s; RI-JK 8.7 s / 4.8 s; four-index 79.7 s / 22.2 s; four-index J + COSX 125.8 s / 65.2 s. The COSX
gradient costs about two four-index gradients. Where the time goes (sucrose HF, 89898 points, another node: gradient 33.6 s,
one K build 5.4 s): bite's `contract_point_potential_gradient` 26.4 s (79 %), the value contraction H = A L 6.5 s, AO
values, dgemms, Becke weights and the plan below 0.6 s together. The derivative call evaluates every shell pair at
every point (it has no |left| |right| screening, unlike the value contraction).

BITE request 3 under "Cost and memory" asks for that screening.

## Frequencies (2026-12-19)

`hessian_fd` / `hessian_fd_scf` / `dusk_cli task=freq` (freq_method=fd, the default) take `jk = COSX` with
`cosx_overlap_fit = false`: central differences of the analytic gradient above, as for any other method (docs/hessian.md).
Refused, before any SCF or displacement: the overlap fit (no gradient; "hessian_fd: COSX with the overlap fit ... set
cosx_overlap_fit = false", `dusk_cli`: "task=freq with jk=cosx needs cosx_overlap_fit=false") and the analytic Hessian
(`hessian_analytic`: "no analytic Hessian (use hessian_fd ...)", `dusk_cli freq_method=analytic` likewise). At
`cosx_grid_level = 1` a warning (as for task=opt); level 2 or higher is the recommendation.

The grid during the differences: every COSX point is attached to its atom (dft::Grid::atom) and moves rigidly with it,
the Becke weights follow the geometry, and the gradient carries both responses (parts 3 and 4 above), so each displaced
gradient is the exact derivative of the COSX energy at that geometry and the differences are those of one smooth
function, apart from the point pruning and K screening decided anew per geometry. Measured: that decision is invisible
(the Hessian with `integral_threshold` 1e-14 equals the one with 1e-12 to the printed digits, water and NH3 level 2),
the asymmetry and the translational sum at step 1e-3 equal exact K's (water 1.4e-7 / 2.0e-7, NH3 2.9e-7 / 2.8e-7
Eh/bohr^2, the SCF convergence floor). Without the grid response (`grid_response = false`, points frozen in space for
each gradient) the differences are not those of one energy: asymmetry 1.3e-5 / 1.8e-5, translational sum 2.1e-5 /
3.1e-5 (100x), frequencies within 0.1 cm^-1 of the response-on ones at level 2. Keep it on (the default).

Measured (dusk_cli of the branch, config A, 16 threads on a shared GPU node, B3LYP def2-SVP, four-index J, convergence as
`task=freq` sets it, default `integral_threshold` 1e-12; geometry: the exact-K B3LYP minimum (`task=opt`, tight), the same
for every row; "vs FD" = against exact-K central differences of the same step 1e-3, which share the XC grid's
analytic-vs-FD gap (exact-K FD - analytic: water 0.13, NH3 0.07, alanine 11.3 cm^-1 on its -23 cm^-1 torsion, 1.3 above 300 cm^-1)):

| system, COSX level | max abs(nu(COSX) - nu(exact K, analytic)) | vs FD, max abs dnu / max abs dH (Eh/bohr^2) | asymmetry | time FD / exact-K FD / exact-K analytic |
|---|---|---|---|---|
| water, 1 | 0.47 cm^-1 | 0.48 / 5.0e-4 | 1.4e-7 | 3.7 / 1.4 / 0.17 s |
| water, 2 | 0.09 | 0.12 / 9.6e-5 | 1.4e-7 | 6.3 s |
| water, 3 | 0.14 | 0.013 / 3.2e-6 | 8.2e-7 | 8.8 s |
| NH3, 1 | 0.92 | 0.85 / 8.1e-4 | 2.9e-7 | 5.3 / 2.5 / 0.37 s |
| NH3, 2 | 0.09 | 0.09 / 8.9e-5 | 2.9e-7 | 10.7 s |
| NH3, 3 | 0.09 | 0.012 / 7.8e-6 | 2.9e-7 | 15.9 s |
| alanine, 2 | 15.1 (torsion; 1.5 above 300 cm^-1) | 3.8 / 4.8e-4 (2.8 on the next mode, 1.5 above 300 cm^-1) | 3.0e-7 | 1456 / 361 / 48 s |
| alanine, 3 | 12.8 (torsion; 1.7 above 300 cm^-1) | 1.5 / 1.3e-4 (0.6, 0.37 above 300 cm^-1) | 3.1e-7 | 2545 s |
| CH3 UHF (HF, test geometry), 2 / 3 | | 3.8 / 2.3e-4; 0.04 / 7.3e-6 | 1.5e-7 | (test "slow-cosx: finite-difference frequencies ...") |

Alanine: the exact-K minimum is a flat one (lowest mode -23 cm^-1 analytic, the default `task=opt` criteria); the
COSX error concentrates on the two lowest modes, where a small force constant turns 1e-4 Eh/bohr^2 into cm^-1, and is
below the XC grid's own analytic-vs-FD gap (11.3 cm^-1 there) at both levels. Level 2 is enough for frequencies (the
backlog's fallback "require level 3" is not needed); level 3 cuts the COSX part by about 4.

Step study (water and NH3, levels 2 and 3, steps 1e-3, 2e-3, 5e-3, 1e-2 bohr): every frequency within 0.25 cm^-1 of the
analytic exact-K one at every step (largest 0.24, water level 2 at 1e-2); the asymmetry grows with the step as for exact
K (1e-3: 1.4e-7 .. 8.2e-7, 5e-3: 3.3e-6 .. 5.8e-6, 1e-2: 1.3e-5 .. 2.3e-5), no grid noise at small steps (the
review's threshold steps of 1e-10 Eh in the energy are below the gradient noise here). The default step 1e-3 is right for
COSX as for exact K. Level 2 against 3: the COSX part of the Hessian error falls from about 1e-4 to 5e-6 Eh/bohr^2, below
the XC grid's analytic-vs-FD gap at level 3. Alanine: step 1e-3 only.

Cost: an FD Hessian costs 6N + 1 COSX SCF + gradient evaluations: alanine (79) 1456 s at level 2 and 2545 s at level 3
against 361 s for exact-K differences and 48 s for the exact-K analytic Hessian (4x / 7x the exact-K FD, 30x / 53x the
analytic Hessian; single runs, 16 threads, shared node); water 6.3 / 8.8 s against 1.4 / 0.17 s. Use it where exact K or RI-K are not an
option, as for the energy. For molecules of this size COSX frequencies are slower than exact-K differences and
much slower than the analytic Hessian, not faster: for frequencies use the analytic (non-COSX) Hessian (`jk = direct`,
`stored` or `ri`, `freq_method = analytic`) and take COSX only when exact K and RI-K are impossible. `dusk_cli` never
switches to COSX for `task=freq`; it is used only when the user sets `jk=cosx`.

Tests: "cosx: finite-difference frequencies (fit off) agree with exact exchange within the COSX error" (water HF level 2
against the exact-K analytic Hessian; asymmetry, translational sum), "slow-cosx: finite-difference frequencies, water
B3LYP and CH3 UHF at levels 2 and 3, step study", "cosx: refusals: gradient and finite-difference Hessian with the
overlap fit (default), analytic Hessian", test_cli "cli: jk=cosx task=freq without the overlap fit gives
dusk::hessian_fd's frequencies; cosx_grid=1 warns" and the refusal case "cli: jk=cosx refuses gradient, task=opt and
task=freq with the overlap fit, and freq_method=analytic ...".

## Cost and memory

Per build and density: AO values on the grid (X, recomputed each build), F = W X P D and K~ = X^T G as dgemms
(2 npts nbf^2 each), and the contraction G = A F (bite, screened by |A| |F| against 10 x `integral_threshold` / grid size relative to level 1, about
npts x significant pairs). Points go in batches of at most `memory_mb / 8 / (3 nbf 8 bytes)` (X, F, G). The plan's pair
data are capped at `memory_mb / 4` (bite rebuilds the rest per call, results identical).

Measured before the grid schedule (user guide section 5): SLOWER than RI-JK at def2-SVP / sucrose size: sucrose
def2-SVP HF, 16 threads, RI-J + COSX 93.9 s, RI-JK 10.3 s, integral-direct 91.3 s; 94 % of the COSX time is inside
bite's `contract_point_potential`. Use it where RI-K or four-index K are not an option, not for speed.

With the grid schedule, pruning and K screening (2026-12-19, `ab.sh` n = 5, RI-J + COSX HF def2-SVP, 16 threads, shared
node; time new/old, 95 % interval): sucrose 0.601 [0.589, 0.614] (53.6 -> 32.2 s on that node), alanine 0.691
[0.679, 0.704] (2.69 -> 1.86 s), water 0.877 [0.831, 0.927]; largest energy change 2.5e-8 Eh (sucrose). Four-index J,
single runs: sucrose 139 -> 106 s, alanine HF 3.0 -> 2.3 s, B3LYP 4.8 -> 3.4 s. E(COSX) - E(exact K) before / after:
alanine HF 8.567e-5 / 8.567e-5, B3LYP 1.6969e-5 / 1.6971e-5, water HF -1.306e-6 / -1.311e-6, sucrose HF 1.1819e-4 /
1.1822e-4 Eh. The reviewer's estimate (2.5x from the schedule) assumed one final build on the final grid; converging on
it instead takes 4-5 final-grid iterations (see "Grid schedule"), which keeps the energy that of the final grid.

Per build (sucrose def2-SVP HF, level 1, 97837 points, 16 threads, one run traced, 2026-12-19): a full build 7-8 s,
an incremental one (change of the density, max |dD| 1e-2 .. 6e-6) still 7.1 .. 4.1 s, i.e. bite's screening by |F|
leaves a floor of about half a full build; a coarse-grid build 3-4.8 s (1.8-3.3 s at its looser screening).

BITE requests (written here only, bite is not changed by DUSK):
1. Several densities per contraction: `contract_point_potential` with nd F matrices (G_s = A F_s), A evaluated once per
   pair and point block. UHF (2), `build_nonsymmetric` (2 per density) and batched response products now pay for A
   nd times.
2. Block screening: the floor above suggests the per-(pair, point) bound evaluation dominates small-|F| builds; a bound
   per point block (bounding sphere of the block, max |F| over it) could skip a pair for the whole block.
3. Screening for `contract_point_potential_gradient` (2026-12-19, U8): skip (pair, point) when a bound of the pair's
   derivative envelope times max |left| max |right| over the pair's functions is below the threshold, as the value
   contraction does with |A| |F|. Today it evaluates every pair at every point: 79 % of the COSX gradient (sucrose
   def2-SVP HF: 26.4 of 33.6 s, five times a K build).

## Tests

tests/test_cosx_gradient.cpp: "cosx: exchange gradient at a fixed density against finite differences ...", "cosx:
gradient against finite differences (water HF and B3LYP, CH3 UHF)", "cosx: refusals: gradient and finite-difference Hessian with the
overlap fit ...", "cosx: opt reaches the exact-K minimum ...", "cosx: finite-difference frequencies (fit off) ..." (fast),
"slow-cosx: gradient against finite differences (HI with ECP ...)", "slow-cosx: finite-difference frequencies ..." (slow).
"cosx: HF and B3LYP energies against pyscf sgx on its grid ...", "cosx: builder is linear ...", "cosx: range-separated
exchange ...", "cosx: response products are self-adjoint; TDDFT ...", "cosx: grid schedule ends on the final grid ...", "cosx: overlap fit
refuses an ill-conditioned grid overlap ..." (fast, `ctest -R cosx`); "slow-cosx: error against
exact K shrinks with the grid ...", "slow-cosx: TDDFT ... B3LYP" (`ctest -L slow`). tests/test_cosx.cpp; references by tools/gen_cosx_refs.py.
