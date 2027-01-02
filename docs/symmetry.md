# Point-group and site symmetry in the SCF

Status: **in development** on branch `symmetry-scf`. Nothing here is in `main` yet. The table under "Stages" says what works.

Molecules on special positions of a crystal have a site symmetry that is known exactly from the space group. This work
lets the SCF use it: the density obeys the symmetry exactly, and only the symmetry-unique part of the integrals and of the
grids is computed. Every finite point group is allowed, with axes in any orientation. Without symmetry DUSK behaves as before.

## Stages

| Stage | Content | State |
|---|---|---|
| 0 | Operations, atom and shell maps, rotation matrices, detection | done (branch) |
| 1 | Symmetrised Fock matrix, invariant density | done (branch) |
| 2 | XC, VV10 and COSX on the grids of the unique atoms | done (branch) |
| 3 | RI-J and RI-K with unique auxiliary shells | done (branch) |
| 4 | Second-order SCF on the reduced builders | done (branch) |
| 5 | Direct and stored exact J/K with unique shell quartets (needs BITE) | done (branch); BITE part: draft RealUranar/BITE#56 |
| 6 | interfaces: `find_symmetry`, `dusk_cli symmetry=auto`, C API, python ctypes (user guide) | done (branch) |

Not planned here: periodic boundary conditions, irrep labels, occupations per irrep, and savings in gradients, Hessians,
TDDFT and the correlated methods. Those keep using the full builders and grids.

## Using it

```cpp
#include "dusk/symmetry.hpp"

dusk::Molecule mol = dusk::read_xyz("nh3.xyz");
auto ops = dusk::detect_symmetry(mol);                 // or the site symmetry from the space group
dusk::symmetrise(mol, ops);                            // moves the atoms: BEFORE the basis is made
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
scf.set_symmetry(ops);
dusk::Result r = scf.run();
if (r.symmetry_broken) { /* a spin density is not invariant: r is the solution without symmetry */ }
if (r.lowest_hessian_eigenvalue < -1e-4) { /* a saddle point: run again with options().stability_check = true */ }
int order = r.symmetry_order;                          // operations in use; 1: none
```

**Open shells and transition-metal molecules, closed-shell ones too: set `Options::stability_check`.** A symmetric
solution can be a saddle point of the energy. A run without symmetry often leaves it by rounding; a symmetric one cannot.
Closed-shell example: TiO singlet ends 9.6e-3 Eh too high with symmetry, and a restricted DIIS run gives no message.

The Fock matrices of the SCF are averaged over the group, and `SCF::gradient` of such a run is projected (the gradients
of the user's perturbations are added unprojected). `ri_single_precision` with the reduced RI builders is about 4 times less accurate in J than without symmetry (benzene
def2-SVP: 2e-6 against 6e-7 Eh; the single-precision one-centre rows of equal atoms round the same way). Not fixed.
Interfaces: `dusk_cli symmetry=auto`, `dusk_find_symmetry` and
`dusk_set_symmetry` in C, the python wrappers (user guide, "Point-group symmetry").
With an implicit solvent the surface points are only approximately symmetric and their Fock term is averaged with the
rest: the energy stays (5e-10 Eh, benzene and NH3 in water), but the density is stationary in the symmetric space only,
and gradient and dipole differ from the run without symmetry by about 1e-5 atomic units.
Ignored with `set_jk_builder`, `Options::broken_symmetry` and `Reference::RestrictedOpen`.

A factory of `optimize_scf` or `hessian_fd_scf` must return an SCF with exactly the atoms it was given (1e-8 bohr, else
`std::invalid_argument`): no `detect_symmetry` with its default tolerance and no `symmetrise` inside it. The optimiser keeps
the symmetry only as far as its internal coordinates do: the single out-of-plane coordinate of a three-coordinate atom (NH3)
breaks a threefold axis in the first step, so detect the group again at every geometry.

**Start density.** A guess from `set_guess` or an earlier run: asymmetry up to 1e-10 taken as it is; up to 1e-6 averaged,
the warm start stays; up to 1e-3 averaged, DIIS (with `SecondOrder::On` second order) from it; beyond that the symmetry
is dropped. A SAD or small-basis guess is averaged up to 1e-2.

## Conventions

An operation maps a point r to W r + t (bohr, Cartesian axes of the molecule). W is orthogonal, proper or improper.
For a crystal with the cell vectors as columns of A and a fractional operation (R, s): W = A R A^-1, t = A s, with the
lattice shift that maps the molecule onto itself included in s.

The operation acts on a function as (g f)(r) = f(g^-1 r), and on the basis as g chi_m = sum_n chi_n T(g)_nm. T(g) is a
permutation of shells times one block per shell, D_l(W). D_l(W) belongs to real solid harmonics in the order of BITE
(m = -l..l; p is y, z, x) and is orthogonal. An invariant density D and an invariant operator F satisfy

    D = T D T^T        F = T^T F T

T is orthogonal, so for a whole group both statements are the same projection. Cartesian basis sets are not supported:
their blocks are not orthogonal.

## Method

The skeleton method [1-4] with the full group G of order h. Let X be a sum of contributions that the group permutes. Compute
one representative of every orbit, multiplied by the size of the orbit, and average the result:

    X = (1/h) sum_g T(g)^T X_skeleton T(g)

This needs an invariant density **for each spin**. It needs no irreducible representations and no character tables. DUSK
does not block-diagonalise the Fock matrix: diagonalisation is 1-2 % of the time of a sucrose SCF.

**XC.** The orbits are the atoms. Only the atomic grids of the unique atoms are used, with the weights multiplied by the
orbit size; the Becke partition still sees all atoms. This is the group average of the quadrature. The Lebedev rules need
not be invariant under the site symmetry of an atom. The energy differs from that of the full grid, whose atomic grids all
have the same orientation, by an amount of the size of the grid error.

**VV10.** Only the outer sum over points is reduced; the inner sum runs over all points.

**COSX.** As XC, for the numerical overlap (before the fit is solved) and for K.

**RI-J and RI-K.** With the symmetric root of the metric, B^Q = sum_P (mn|P) (V^-1/2)_PQ, the fitted index Q transforms like
the auxiliary shells, because V^-1/2 commutes with the group. The orbits are the auxiliary shells: one shell of every orbit is
kept, its columns multiplied by the square root of the orbit size. The usual formulas then give skeletons of J and K.
**This is wrong with the Cholesky root**, which DUSK uses without symmetry: L^-1 does not commute with the group.
"RI from the unique auxiliary shells" below.

**Exact J and K.** The orbits are the canonical shell quartets (petite list) [1, 2, 4].

The saving is the ratio of all atoms, shells or quartets to the unique ones. It is at most h, and smaller when atoms lie on
symmetry elements: benzene has h = 24, but 12 atoms in 2 orbits, a factor of 6.

## RI from the unique auxiliary shells (stage 3)

U: the auxiliary shells of the unique atoms; m_P: the number of atoms in the orbit of P's atom. For an invariant density
every auxiliary shell of an orbit contributes the same matrix up to the operation that maps it, so the sum over all P is
the sum over U with the weight m_P, and the group average that `FockModel::build` does anyway gives the whole matrix.

**J without K** (pure functionals, COSX's J). Only (mn|P), P in U, are computed and stored. gamma_P = sum D (mn|P) for P in
U; the images follow by rotation, gamma_(gP) = D_l(g) gamma_P; c = V^-1 gamma with the whole metric and the usual
factorisation; J~ = sum_{P in U} m_P (mn|P) c_P. **c is averaged over the group before its unique part is taken**: the
rounding noise of c along near-null directions of the metric is damped only in a sum over all shells, and the plain
unique part of c gave J errors of up to 5e-7 (benzene def2-SVP; with the average about 1e-12). In single precision J
takes the tensor of the next paragraph instead: the metric's inverse amplifies the rounding of raw integrals stored as
float (H2O: 9e-6).

**With K.** B_U = (mn|P) X[:, U] sqrt(m_Q), computed from the integrals over all P, a batch of shell pairs at a time.
K~ = sum_{Q in U} B_Q D B_Q and J~ = sum_{Q in U} B_Q (B_Q . D). X is a root, X X^T = V^-1, that commutes with the group.
Every such root is exact, but they differ in the rounding noise of J: J~ = (mn|P) c~_P with c~ = X P X^T gamma, P the
projector on U times m. The average over the group turns c~ into c = V^-1 gamma, but the noise of (mn|P) is not invariant
and meets all of c~. With the symmetric root V^(-1/2) c~ - c lies along the near-null directions of the metric: |c~| is 5e2
(benzene) to 2e3 times |c| (coronene), and J was wrong by up to 3e-9 (coronene) and 2e-7 Eh (C60). K has no such sum: 4e-11
and 8e-10 Eh. So where the whole builder takes Cholesky, X is block triangular: V (averaged) with the shells orbit by orbit,
compact ones first, = L L^T, X = L^-T Q, applied as the triangular solve and then Q[:, U]; Q^T holds the orthogonal polar
factors of the diagonal blocks of L, one block per orbit of shells. |c~| is then 12 to 15 |c|. The order matters: in the order
of the basis set coronene was wrong by 9e-9 Eh, diffuse shells first by 3e-8. Where the whole builder drops eigenvalues, X is
V^(-1/2) from the eigenvectors, averaged over the group; as many are dropped as there, a set of equal ones (within 4e-15 of
the largest, the noise of the solver) as a whole. That path keeps the noise of V^(-1/2): J energies up to 2e-8 Eh off for benzene
with an even-tempered auxiliary basis (condition 8e11 and more). The metric is never reduced or cut in a reduced space
(Carranza and Koester [10]: up to 1.1e-3 Eh).

**What uses which.** A symmetric Fock build (and second-order step) takes the reduced builder; everything else (response
products, stability analysis, Hessians, TDDFT, a density that is not invariant) the whole one, made on first use. The
gradient recomputes the whole tensor in batches and is that of the whole builder. **The reduced builder is not used**, and
the whole one is, when its columns are more than 0.7 of the auxiliary functions, when its tensor does not fit the J/K
share of `memory_mb` (there is no integral-direct reduced RI), or when equivalent atoms carry different auxiliary shells.
Reduced and whole builders that do not fit the share together replace each other (the next build of the other kind is a
full one, and computes the integrals again). With a functional they always do, because the XC object has the rest of
`memory_mb`. COSX holds one RI-J tensor: once the whole one exists, the reduced COSX uses it too. `verbosity` 2 names the builder and its MB. Occupied-orbital K
(`ri_occ_k_from`) is not used with a reduced builder.

Against the whole builder, both averaged (tests): J and K 1e-10 or better (ill-conditioned metric with 8 dropped
directions: 2e-10), SCF energies 6e-10 Eh, gradients 6e-12 Eh/bohr, the same iteration counts.

**J of a whole builder that is not in core** (from PR 52 by Florian Kleemiss). The orbits are the orbital shell pairs.
D on one pair per orbit times the orbit size (zero on the others) is contracted to gamma, gamma is averaged over the group
with the map of the auxiliary basis, c = V^-1 gamma with the usual factorisation, and J is computed for the same pairs
only (BITE's `pair_mask`) and multiplied by their orbit sizes: a skeleton, which the average of the Fock matrix completes.
This works with the Cholesky factor, because the whole metric is solved and only vectors and matrices are averaged. Used
only in builds and second-order steps of invariant densities, also by COSX's RI-J. A change between it and the J of all
pairs forces a full build. K of the direct builder is computed as before. As above, the atoms have to sit on their images:
J of one pair stands for all of its orbit.

## Exact J and K from the unique shell quartets (stage 5)

BITE's `build_jk` and `StoredJK` take the shell permutations of the group (`ShellSymmetry`), compute one shell quartet of
every orbit and return skeletons. `FockModel` averages F over the group anyway, so there is nothing else to do. A builder
of this kind takes invariant densities only, `build_nonsymmetric` throws.

**What uses it.** The same builds and second-order steps as the reduced RI builders: those of invariant densities.
Everything else takes the whole builder. COSX without an auxiliary basis takes its J from the reduced builder (one J
tensor at a time, as RI-J: once the whole one exists, the reduced COSX uses it). **No reduced builder** with a host J/K
callback, `Options::eri_file`, integrals on disk, or a group of order 1.

**Stored or integral-direct** is decided with the size of the reduced tensor, which may fit `memory_mb` when the whole one
does not. `jk = Direct` stays direct, `Stored` and `Auto` are stored while the reduced tensor fits. If it does not fit and
`spill` is not `Never`, the whole builder (on disk) is taken. In a symmetric run the whole stored or spilled builder is
made on first use only; the plan reserves what it would take. Reduced and whole tensors that do not fit the J/K share
together (with a functional: what the XC object's plan leaves) replace each other, and the integrals are computed again.
With a functional they always replace each other, because the XC object has the rest of `memory_mb`: a run that needs
both kinds in turn (stability check, gradient) pays for it. One measurement, a stored run with a functional and a stability check:
about 17 % slower than with the whole builder alone (n = 3 pairs, loaded machine, no interval).

A range-separated hybrid holds two stored tensors (full and short-range). Both are reduced or neither: if only one of the
reduced tensors fits, the whole builders are taken. The XC object, made after the first J/K builder, gets only what the
reduced tensors leave of `memory_mb`.

A degenerate open shell (benzene cation, CH4 cation) has several SCF solutions; runs with reduced and with whole builders
may end in different ones, also in a saddle point if the stability check is off. That is the SCF, not the integrals.

**The density is averaged before it goes into a skeleton.** A skeleton is right for an invariant density only, and its
error is linear in what is not invariant. The density of an averaged F is invariant to 1e-11 only (rounding, more with
small overlap eigenvalues), which gave 5e-9 Eh for benzene def2-TZVP and 2e-8 Eh for def2-SVPD 300 A from the origin.
`FockModel::build` therefore averages D over the group for the reduced builders, the reduced grids and the energy
(with that: 1.2e-11 Eh or better in 13 such cases; test "slow-symmetry: exact builders with a diffuse basis far from
the origin"). `FockModel::response` still passes a step whose asymmetry is below the limit as it is: that changes
steps, not the converged energy.

Against the whole builders, both averaged (tests): J and K 1.2e-11 or better, SCF energies 8e-11 Eh, gradients 2e-12 Eh/bohr,
the same iteration counts. Stored bytes, def2-SVP: H2O 0.69, NH3 0.46, C2H4 0.37, CO2 0.58, benzene and SF6 0.12 of the
whole tensor. The finite group of a linear molecule repeats every shell permutation equally often, which BITE accepts.

## Reduced quadratures (stage 2)

h is the order of the group, U the unique atoms, m_A the size of the orbit of A. For an invariant density the group average
of the quadrature over all atoms' grids, each rotated by every operation, equals the quadrature over the points of U with
the weights m_A w. The energy and the electron number come out complete; the matrix from these points is a skeleton,
(1/h) sum_g T^T V T of it is the matrix of the averaged quadrature. The Becke partition runs over all atoms, and
`make_grid` drops points by the weight before the factor m_A. The test builds the averaged quadrature explicitly (all
images g r of the points, weight m_A w / h) and evaluates it with the ordinary code.

**XC.** E_xc, the electrons and the skeleton Vxc from the reduced grid.

**VV10.** A reduced outer loop over the plain whole inner grid would not do: energy and potential would not belong
together. With w including m_A,

    E_nl = sum_{i in U} w_i rho_i beta + 1/2 sum_{i,j in U} sum_g (w_i w_j / h) rho_i rho_j Phi(|r_i - g r_j|)

|r_i - g r_j| = |g^-1 r_i - r_j|, so the double sum is symmetric in i and j, and the potential, dE/dw and the derivative
with respect to the unique points keep their form with the inner sum over all images (rho and |grad rho| of an image are
those of its point). The gradient follows from the latter and the projection. The pair cost is h / r^2 of the whole grid's,
r = points of the whole grid / points of U; where r^2 <= h (NH3, CH4, CH3I, SF6) VV10 keeps the whole grid, whose matrix is
averaged with the rest.

**COSX.** Both grids (fine and coarse) of the unique atoms. The grid overlap S_n is averaged over the group before the
overlap fit is solved and its conditioning checked; K~ is a skeleton. J stays in full.

**What uses which.** A Fock build takes the reduced XC and COSX objects when every spin density is invariant to 1e-6, a
response product when in addition `symmetric_response` is on, with dD averaged where it is not invariant to 1e-6 of its largest element (the
second-order steps and the first step's length). Everything else takes the objects of the whole grid, made on first use:
response products, stability analysis (its line search included), the eigenvalue check after a cold second-order run,
Hessians, TDDFT, properties. The reduced objects are made at the first build or response that uses them and kept until
such a build of another group; the J builder and the point-potential plans of COSX outlive them. `SCF::gradient` of a symmetric run differentiates the reduced quadratures of that run and
projects. Only one XC object holds an AO cache at a time; J builder and point-potential plan are shared.

The energy differs from that of a run without symmetry by a grid error, because the lab grid's atomic grids all have one
orientation while the reduced quadrature stands for grids that follow the symmetry. Error against grid 5 / COSX grid 5 at the
default grids, root mean square (largest) over 16 random orientations of the molecule, in 1e-6 Eh, def2-SVP:

| | PBE, plain | PBE, reduced | HF COSX, plain | HF COSX, reduced |
|---|---|---|---|---|
| NH3 | 0.5 (1.1) | 0.6 (1.2) | 19 (33) | 21 (43) |
| CH4 | 0.4 (0.8) | 0.4 (0.8) | 98 (221) | 124 (247) |
| CH3I | 1.5 (3.0) | 1.5 (3.0) | 28 (58) | 49 (92) |
| benzene | 3.5 (8.7) | 5.1 (10) | 91 (262) | 131 (232) |
| SF6 | 56 (146) | 57 (151) | 789 (1680) | 778 (1390) |

The reduced quadrature samples fewer orientations of the atomic grids, so its error scatters 1.0 to 1.7 times as much; no bias
is visible in the means. On the finest grids the two agree to 1e-6 Eh (tests).

**Large orbits take finer grids.** The 1.0 to 1.7 above holds for orbits of up to 6 atoms. One atom's grid stands for the
m equal atoms of its orbit, so its error adds up m times: with the default levels C60 (m = 60) was off by up to 0.9 mEh
(PBE) and 4.9 mEh (HF COSX) in def2-SVP, 2.5 and 10 times the rms of the whole grid. With m the largest orbit, the reduced
objects use

| m | XC grid level | COSX grid level (final; the coarse grid stays one below) |
|---|---|---|
| below 10 | as set | as set |
| 10 to 24 | one higher | one higher |
| above 24 | one higher | two higher |

but never a level at which the unique atoms have more points than all atoms have at the level set (level 5 is not pruned
and has about ten times the points of level 4: ferrocene, 3 unique of 21 atoms, stays at 4, where 5 had 1.5 times the
points of its whole grid; B12H12, 2 of 24, goes to 5). Whole-grid objects and the automatic VV10 level are not changed. Verbosity 1 prints the raised level.
C60 after the rule, def2-SVP, fixed density, 8 random orientations, error against the reduced grid of level 5, rms (max)
in 1e-6 Eh:

| C60 | whole grid, as set | reduced, as set | reduced, raised |
|---|---|---|---|
| PBE (XC level 3 -> 4) | 153 (296) | 388 (797) | 169 (254) |
| HF COSX (level 1 -> 3) | 249 (384) | 2400 (4890) | 150 (265) |

## When the symmetry does not hold

- The SCF never moves atoms. An operation that misses an atom by more than 1e-10 bohr is refused: symmetrise the
  coordinates first. (At 1e-8 bohr the overlap and core Hamiltonian miss their limits, 1e-10 and 1e-8.)
- An external term (point charges, field, XCW) removes an operation if it changes the term's Fock matrix by more than 1e-8
  of the largest element (1e-12 for a matrix that is zero to rounding), or |strength| times the change exceeds 1e-8. So every added term counts, at strength 0 and in
  any unit: otherwise the points E(+F), E(0), E(-F) of a scan have
  different groups and quadratures (CH4 HF COSX: polarisability -10 or 67 instead of 12.62 a.u.). Finite differences
  between separate SCF objects, one of them without the term, need the common subgroup set in both. This is tested at the
  guess density, and at convergence again with |strength| times the change (a term may depend on the density); a failure
  there ends the symmetry for good. A next run on the same object starts from that density and keeps the operations that
  survive, so it can have a larger group than the first: run the first point of such a scan twice.
- A group of order 1 is no symmetry: such a run is the run without one.
- A spin density that is not invariant (partly filled degenerate level, antiferromagnetic state) ends the use of symmetry in
  that run with a warning. In the first DIIS iterations of a cold start (3; restricted runs up to 10 while the commutator
  is above 1e-2) it is averaged instead; an iteration with an averaged density is never accepted as converged. At a drop
  under DIIS or second order the next orbitals are those of the plain Fock matrix of the averaged density.
- If such a run converges to a density within 1e-3 of invariance after all (the asymmetry was passing), the symmetry is
  set again, once, and the run goes on from the natural orbitals of the averaged density.
- A symmetry-constrained solution can lie above a broken-symmetry one [7]; the stability analysis therefore searches the
  full space. With a symmetry set, the eigenvalue checks start from 6 vectors, unrestricted runs are checked after DIIS
  and SOSCF too (restricted ones only after second order), and a negative eigenvalue gives a warning. With `stability_check` the run
  follows an instability; a lower point that is not invariant ends the symmetry. The products of
  these checks are not carried to the next run, and a run with other operations than the one before starts without the
  stored preconditioner vectors (the trust radius stays).
- Trial densities of response calculations are in general not invariant. Such code always gets the full builders.

## Together with the other SCF features

| Feature | With a symmetry |
|---|---|
| Quasi-Newton steps from the model Hessian (`SecondOrder::Auto`), the model as preconditioner of the second-order steps | used. The model's J is in single precision, so its solution kappa leaves the invariant rotations by their rounding; C_v kappa C_o^T is averaged over the group (`Trah::model_solve`). Without that the energies were off by up to 1.4e-8 Eh (benzene HF, RI), because an energy from skeletons is linear in the asymmetry of D. The steps stay within the symmetry: unlike those of a run without one they do not leave a symmetric saddle point |
| J and K of a damped density, and of the first step, from the last ones | used, when both come from the same builder; not for a density that was averaged in the first iterations (it is no mix of the orbitals and the last density) |
| COSX: K of the final grid once, later changes from the coarse grid, stored potentials of the coarse grid | used, on the grids of the unique atoms. K of the final grid is a skeleton: its difference to the coarse one is averaged before it is added to F and to the stored Fock matrices. The memory for the potentials goes to the reduced builder; a whole builder made later has none |
| `ri_rsh_one_tensor` | the whole tensor, F averaged. **No reduced tensor**: K's factor X U (U triangular) does not commute with the group. J that is not in core comes from one shell pair per orbit as elsewhere |
| `ri_mixed_precision`, also in Hessian products | used |
| VV10: pairs once for both points, single precision between far tiles | not when the inner points are images: each pair once per outer point, in double. The potential is kept for small density changes as without a symmetry |
| `xc_coarse_level`, `xc_grid_final` | ignored, as before |
| `ri_occ_k_from` | not with a reduced RI builder, as before |
| `set_fock_projector` | used: the average first (it completes the skeletons), then the projection. A projection that does not commute with the group makes the densities asymmetric, and the symmetry ends with the usual warning |
| `FockModel::occupied_response` (Z-vector) | with whole builders and grids after the run, like all response products |

## Cost and use

HF with exact J/K, whole SCF runs, def2-SVP, both runs with symmetry, 8 threads, n = 7 interleaved pairs, 95 %
intervals (win-clang-release, one sitting, unloaded machine):

| molecule (group order), nbf | stored tensor, whole / reduced, MB | HF Direct, whole / reduced, s | ratio | HF Stored, whole / reduced, s | ratio |
|---|---|---|---|---|---|
| benzene (24), 114 | 164 / 20 | 0.427 / 0.079 | 0.19 +- 0.02 | 0.103 / 0.028 | 0.27 +- 0.02 |
| anti-hexane (4), 154 | 417 / 143 | 1.62 / 0.62 | 0.39 +- 0.03 | 0.330 / 0.137 | 0.42 +- 0.02 |
| adamantane (24), 220 | 2116 / 158 | 8.67 / 0.72 | 0.083 +- 0.004 | 1.46 / 0.186 | 0.127 +- 0.008 |

Without a symmetry nothing changed: alanine against `main`, HF Direct 1.01 +- 0.04, Stored 1.00 +- 0.04 (same sitting).

Before stage 3 a symmetric RI run was slower than the run without symmetry, by the three group averages per iteration
that a small saving does not pay back: benzene HF RI def2-SVP, 4 threads, time with over time without symmetry
1.07 (95 % interval 1.04 to 1.11, n = 40 interleaved pairs; a second sitting 1.06 [1.04, 1.09]).
Stage 3 against the whole RI builders, both runs with symmetry (def2-TZVP, def2-universal-jkfit, 8 threads, win-clang-release,
one sitting, n = 7 interleaved pairs, 95 % intervals). The builders compared are the only difference.

| molecule (group order), nbf, N_U of naux | HF RI, whole / reduced, s | ratio | PBE RI, whole / reduced, s | ratio |
|---|---|---|---|---|
| benzene (24), 222, 93 of 558 | 0.555 / 0.359 | 0.65 +- 0.05 | 0.560 / 0.473 | 0.84 +- 0.03 |
| anti-hexane (4), 270, 297 of 702 | 1.04 / 0.84 | 0.81 +- 0.03 | 1.52 / 1.40 | 0.92 +- 0.02 |
| adamantane (24), 406, 186 of 1038 | 4.14 / 1.94 | 0.47 +- 0.03 | 3.94 / 3.38 | 0.86 +- 0.02 |

Times are whole SCF runs. No case was slower, so there is no further condition for switching it off. The averaged metric
and its eigen-decomposition cost 0.034 / 0.072 / 0.082 s against 0.006 / 0.008 / 0.020 s for metric and Cholesky factor,
once per builder. Planned memory of the in-core builder, buffers included: 375 to 287, 454 to 350 and 941 to 406 MB.
These times and sizes were measured before the root of the metric was changed (twice, last on 2026-12-31) and
are not yet measured again. The HF energies of the two then differed by 1.4e-9 (benzene) and 5e-10 Eh (adamantane); with
the present root HF RI with and without symmetry differ by 5e-11 Eh or less (benzene, hexane, adamantane, PPh4+,
Cr(CO)6 def2-TZVP), 4e-10 (coronene, four orientations) and 2.5e-9 (C60, four orientations, over which the run without symmetry
itself varies by 2.8e-9).

Whole-grid objects made after a symmetric run (response, Hessian) exist beside the reduced ones and add up to about 80 MB
(measured, C6H14 UKS TPSS), inside the overhead rule of the user guide ("Memory of the SCF").

How often symmetry helps, r = atoms / unique atoms. Test geometries:

| atoms | geometries | with a symmetry | with r >= 1.5 |
|---|---|---|---|
| 1-9 | 147 | 142 | 95 |
| 10-29 | 26 | 16 | 15 |
| 30 and more | 16 | 2 | 2 |

CIFs in the test sets: 71 unique, 44 with site information, 5 with atoms on special positions (Au2Br2, grown water,
mohrs_salt twice, UF6).

## References

Bibliographic data checked against Crossref. Except [10], read in full, the full texts have not been read yet; the
equations above were derived independently and are checked by the tests.

1. M. Dupuis, H. F. King, Int. J. Quantum Chem. 11, 613 (1977), doi:10.1002/qua.560110408
2. P. D. Dacre, Chem. Phys. Lett. 7, 47 (1970), doi:10.1016/0009-2614(70)80244-5
3. M. Elder, Int. J. Quantum Chem. 7, 75 (1973), doi:10.1002/qua.560070109
4. M. Häser, J. Chem. Phys. 95, 8259 (1991), doi:10.1063/1.461305
5. M. Dupuis, H. F. King, J. Chem. Phys. 68, 3998 (1978), doi:10.1063/1.436313 (gradients)
6. T. Takada, M. Dupuis, H. F. King, J. Chem. Phys. 75, 332 (1981), doi:10.1063/1.441785 (second derivatives)
7. P. Lykos, G. W. Pratt, Rev. Mod. Phys. 35, 496 (1963), doi:10.1103/RevModPhys.35.496
8. P. M. W. Gill, B. G. Johnson, J. A. Pople, Chem. Phys. Lett. 209, 506 (1993), doi:10.1016/0009-2614(93)80125-9 (grid orientation)
9. J. Ivanic, K. Ruedenberg, J. Phys. Chem. 100, 6342 (1996), doi:10.1021/jp953350u, and J. Phys. Chem. A 102, 9099 (1998)
10. S. Carranza, A. M. Köster, Theor. Chem. Acc. 140, 32 (2021), doi:10.1007/s00214-021-02729-w (symmetry-adapted density fitting)
11. R. Orlando et al., J. Chem. Phys. 141, 104108 (2014), doi:10.1063/1.4895113 (symmetry in the periodic code CRYSTAL)
