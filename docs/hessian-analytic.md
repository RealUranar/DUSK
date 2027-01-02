# Analytic SCF Hessian (design note, S10 / F7; unrestricted U9, memory U11)

Status line at the end of this file says which stages are implemented. Code: `src/hessian/analytic.cpp`,
interface in `include/dusk/hessian.hpp`. The result is the `HessianResult` of the finite-difference Hessian
(`docs/hessian.md`), so `frequencies()` and `thermo()` work unchanged.

## Interface

```cpp
struct HessianAnalyticOptions {
  double cphf_tolerance = 1e-9;   // largest element of the CPHF residual (hartree), all 3N right-hand sides
  int cphf_max_iterations = 60;
  int verbosity = 0;              // 1: one line per CPHF iteration, the timings and (Linux) resident memory of the parts
  int cphf_batch = 0;             // right-hand sides per response call; 0: as many as fit 1/4 of Options::memory_mb
  bool cphf_block = true;         // all right-hand sides in one subspace; false: a conjugate gradient iteration for each
};
// r: the Result of scf's last run() (the checks of SCF::gradient). RHF / RKS and UHF / UKS (not ROHF).
HessianResult hessian_analytic(SCF& scf, const Result& r, const HessianAnalyticOptions& o = {});
// SCF(m, load_basis(m, basis), o) [+ load_ecp], run(), then the above
HessianResult hessian_analytic(const Molecule& m, const std::string& basis, const Options& o,
                               const HessianAnalyticOptions& ho = {});
```

`HessianResult`: `hessian` symmetrised, `asymmetry` = largest |H_ij - H_ji| / 2 before that (here only the
errors of the response products show in it, not the convergence of the SCF or the CPHF), `cphf_residual` = the largest residual of the
CPHF over all right-hand sides (block solver: the true one; conjugate gradients: from the sum of their products, whose errors it does not see), `gradient` = `SCF::gradient(r, grid_response)` for DFT (as the
Hessian) and `SCF::gradient(r)` for HF, `evaluations` = 1, `scf` = r.

## Formulas (closed shell; P = 2 C_o C_o^T the total density, W = 2 C_o eps_o C_o^T; x, y = two of the 3N coordinates)

The layout of pyscf `hessian.rhf` (partial Hessian at fixed density + skeleton derivative Fock matrices + CPHF):

    H_xy = E_nn^xy + Tr(P h^xy) + 1/2 Tr(P G^xy[P]) - Tr(W S^xy) [+ E_xc^xy at fixed P]      (1) fixed-density part
         + Tr(P^y F^x) - Tr(W^y S^x)                                                         (2) response part

* h = T + V_nuc (+ U_ecp), G[P] = J[P] - ax/2 K[P] (+ range-separated part), `^x` on an integral matrix = total
  derivative of the integrals with respect to the coordinate (all centres on the atom move), densities fixed.
* F^x = h^x + G^x[P] (+ V_xc^x at fixed P): the skeleton derivative Fock matrix, one per coordinate.
* P^y, W^y from the first-order orbitals C^y = C U^y:
  - occupied-occupied: U^y_ji = -1/2 S^y_ji (S^y in the MO basis),
  - virtual-occupied: the CPHF equations
    (eps_a - eps_i) U_ai + [C_v^T R[dP_vo(U)] C_o]_ai = -(F^y_ai - eps_i S^y_ai + [C_v^T R[dP_oo] C_o]_ai),
    dP_vo(U) = 2 (C_v U C_o^T + C_o U^T C_v^T), dP_oo = -1/2 P S^y P, R[dP] = J[dP] - ax/2 K[dP] (+ f_xc dP),
  - eps^y_ij = F^y_ij + R[dP^y]_ij - 1/2 (eps_i + eps_j) S^y_ij.
* In the MO basis (p: all MOs, i, j: occupied), with F^x, S^x transformed to nmo x nocc blocks:
  (2) = 4 sum_pi F^x_pi U^y_pi - 4 sum_pi S^x_pi U^y_pi eps_i - 2 sum_ij S^x_ij eps^y_ij.
* Residual term: 2 occ sum_s sum_ai U^x_ai g^y_ai is added to (2), g^y = -(residual of U^y) from the U^y and R[dP_vo(U^y)] in use. (2) is
  linear in the error of U^y, with just this term as the first order (R is symmetric), so the error left is 2 occ g^x A^-1 g^y, A the
  orbital Hessian. This holds for both solvers, also with screened products or a full space, as long as R[dP_vo(U^y)] is the response
  of the final U^y. It costs no product.
* The sum (1) + (2) is symmetrised and the asymmetry before that reported. It shows only the errors of the response products (coarse
  integral or XC screening). With the residual term what is left of the CPHF error is symmetric, and the error of an unconverged SCF does
  not show in it either. For the CPHF look at `cphf_residual`.

**Unrestricted (U9).** pyscf `hessian.uhf` / `uks`: per spin s the pseudo-canonical orbitals C_s (occupation 1),
P_s = C_os C_os^T, P = P_a + P_b, W = sum_s C_os eps_os C_os^T. The fixed-density part has 1/2 Tr(P J^xy[P]) -
ax/2 sum_s Tr(P_s K^xy[P_s]) (coulomb_4c_hessian terms (P, P) with cj = 1/2 and (P_s, P_s) with ck = -ax/2), the
skeleton Fock matrices are per spin F_s^x = h^x + J^x[P] - ax K^x[P_s] (+ V_xc,s^x), and the CPHF unknowns U_s of both
spins form one system: (eps_a - eps_i) U_s,ai + [C_vs^T R_s[dP] C_os]_ai = -(F^y_s,ai - eps_i S^y_s,ai +
[C_vs^T R_s[dP_oo] C_os]_ai) with dP_t = C_vt U_t C_ot^T + transpose, dP_oo,t = -C_ot S^y_t,oo C_ot^T and
R_s[dP] = J[dP_a + dP_b] - ax K[dP_s] (+ f_xc,st dP_t), the operator symmetric positive definite in the plain dot
product over both spins (a stable reference). The response part is
(2) = sum_s [2 sum_pi F^x_s,pi U^y_s,pi - 2 sum_pi S^x_s,pi U^y_s,pi eps_i - sum_ij S^x_s,ij eps^y_s,ij]
(the closed-shell 4, 4, 2 are twice that). Density fitting: E_K = -ax/2 sum_s sum_ij q(b_s^ij), the K parts per spin
with the formulas below, the J parts with r_J summed over both spins.

## Block solver

`src/hessian/cphf_block.cpp`, the default (`cphf_block`); the conjugate gradients of the next section are the fallback. The right-hand sides are similar, so conjugate gradients for each of them compute much the same
products again and again. Here all trial vectors go into one subspace, and every right-hand side is solved in the whole space.

With s = (eps_a - eps_i)^(1/2) the equations read (1 + s^-1 K s^-1)(s U) = s^-1 b, K U = C_v^T R[dP_vo(U)] C_o. Per round:

1. The scaled residuals of the open right-hand sides (at first b) are projected against the space V and orthonormalised by a
   Cholesky decomposition with pivoting. Directions that would change no residual by more than a tenth of `cphf_tolerance` are left
   out, so dependent or zero right-hand sides cost no products.
2. One response product per new direction, computed with the size that the direction has in the residuals.
3. V^T A V y = V^T b for all right-hand sides, and the residuals b - A V y. The projected matrix is solved as it is. It is
   symmetric only up to the errors of the products; if it is made symmetric, the residual can stall. A Cholesky
   decomposition of its symmetric part shows whether the orbital Hessian is positive definite.

A right-hand side is closed at half of `cphf_tolerance`. **At the end the response of all solutions is computed once more**, which gives
the true residuals and the response matrices that the Hessian needs. Right-hand sides above `cphf_tolerance` go on from there with a
new space, at most three times.

The residual is orthogonal to the space only with exact products and while nothing has been set aside. The accuracy of the Hessian does
not rest on it: the residual term of the response part makes the error quadratic in the residual in every case.

**Fallback.** If the solver stops, the conjugate gradients solve everything from the start, and `verbosity = 1` prints one line with the
reason: not positive definite, a value that is not finite, no convergence in `cphf_max_iterations` rounds, no progress in 12 rounds,
a true residual that does not fall below the tolerance, or too little memory. `HessianResult::cphf_block` tells which solver gave the result,
`cphf_iterations` counts its rounds or iterations.

**With the XC response from occupied-orbital factors** (section "XC response of the CPHF"). The products leave out what that
section describes; the check at the end leaves out nothing. Right-hand sides above the tolerance go on with eps / 100 and then with
nothing left out; `HessianResult::cphf_restarts` counts these passes. After a fallback the conjugate gradients start with the
usual eps and keep their own unscreened restart.

**Memory.** A direction takes two vectors of nvo = sum_s nocc nvirt doubles. The solver may use what the conjugate gradients take in any case
(U, residual, direction and two response matrices per right-hand side), plus what `memory_mb` leaves beside the SCF object and the trials,
at least 1/8 of `memory_mb`; the batches of trials then get 1/8 instead of 1/4. When the space is full, the solution so far is
set aside and only the last step of every open right-hand side stays in it. This costs more products but keeps at least the convergence of
conjugate gradients. Below 3 vectors per right-hand side the solver is not used.

## CPHF solver

All 3N right-hand sides at once, preconditioned conjugate gradients on the symmetric positive definite operator
L U = (eps_a - eps_i) U + C_v^T R[dP_vo(U)] C_o with the preconditioner 1 / (eps_a - eps_i), one
`response_products(scf, r, trials, ResponseSpin::Singlet)` call per iteration and batch (trial t = C_v U_t C_o^T +
transpose = dP/2, the response header's convention; R = J - K + fxc of its result; unrestricted: ResponseSpin::Unrestricted,
the two spin matrices of a right-hand side together, scaled by one factor). The trials are scaled to max|X| = 1 (the
J/K builders screen with an absolute threshold) and go in batches of `cphf_batch`, by default as many as fit 1/4 of
`memory_mb` at 10 nbf^2 doubles per trial and spin (U11). A right-hand side leaves the iteration when its
residual is below `cphf_tolerance`. The three translations are linear combinations of the others and are solved like
every other (no special case). DUSK's response layer does the J/K with the builder of the SCF (exact, RI) and the XC
kernel, so the CPHF matrix is consistent with the energy that is differentiated. Throws std::runtime_error when
`cphf_max_iterations` is reached (an unstable or nearly unstable reference).


### Grid of the response

Nearly all the time of a GGA Hessian goes into the exchange-correlation kernel of these equations. `HessianAnalyticOptions::cphf_grid_level` takes it from a coarser grid; everything
else stays on the grid of the SCF. def2-SVP, 14 atoms, grid level 3, 16 threads (Threadripper PRO), single runs; largest change of a frequency against the full
calculation (tolerance 1e-9, same grid):

| | full | grid 2, 1e-6 | grid 1, 1e-6 | grid 1, 1e-4 |
|---|---|---|---|---|
| Claisen transition state, PBE | 14.8 s | 5.9 s, 0.005 cm^-1 | 2.8 s, 0.09 cm^-1 | 2.1 s, 0.3 cm^-1 |
| hexatriene, PBE | 12.6 s | 5.2 s, 0.02 cm^-1 | 2.5 s, 0.02 cm^-1 | 1.9 s, 1.0 cm^-1 |
| Claisen transition state, B3LYP | 27.6 s | 16.9 s, 0.008 cm^-1 | 13.4 s, 0.09 cm^-1 | 11.2 s, 0.6 cm^-1 |
| hexatriene, B3LYP | 22.8 s | 13.7 s, 0.02 cm^-1 | 11.2 s, 0.03 cm^-1 | 9.1 s, 2.7 cm^-1 |

The zero-point energy moves by less than 0.001 kcal/mol at 1e-6. Reaction paths use grid 1 with 1e-6 for the frequencies they show and 1e-4 for their own steps. The default is
the full calculation.

## Exchange response of the CPHF

A trial is X = C_o Y^T + Y C_o^T and only K[X] C_o is needed of its exchange (`response_products_occ`, `JKBuilder::response_exchange_occ`).
With RI-K and B in core the half-transformed integrals B C_o are made once per call for all trials, and per trial only B Y (nocc
columns). Through the density X a trial needs a diagonalisation and 2 nocc columns. Range-separated hybrids do the same with the short-range
builder; open shells take the columns of both spins together. Builders without this route (exact integrals, B not in core)
get the densities, as before. B C_o (nbf nocc naux doubles) is counted in the memory plan of the Hessian; where it would leave less than half
of `memory_mb`, the densities are used. The result differs from that route by rounding. The buffers that the
screened RI-K of the last Fock build (long molecules) keeps are freed first.

With B in core in double precision the loops are those of `bite::RiExchange::exchange_response`: each row of B is gathered once for several
trials, and K[X] C_o is formed without K (6 nbf nocc instead of 2 nbf^2 operations per occupied orbital and auxiliary function). With more than about
nbf / 3 occupied orbitals (minimal basis sets) BITE forms K, which is then cheaper. It works in the
memory of the builder's own K buffers, so nothing is reserved for it.

## Serial work around the products

Matrices of nbf^2 or more elements are not copied or filled with zeros on one thread where that can be avoided (`mo_response`, `add_ri_parts`,
`src/scf/response.cpp`): the products move their J and K matrices, the tensors that are written in full are not cleared first (`Buffer`),
and the loops over the elements of a trial run on all threads (`Options::threads`). The results are the same bit for bit for auxiliary bases ordered atom by atom
(all of DUSK's own ways to a basis); with another shell order they are equal to rounding.

## Integral derivatives and the BITE functions used

| term | BITE function | remark |
|---|---|---|
| Tr(P T^xy), Tr(P V^xy), Tr(W S^xy) | `kinetic_hessian`, `nuclear_hessian`, `overlap_hessian` (hessians.hpp) | contracted 3N x 3N |
| Tr(P U_ecp^xy) | `ecp_hessian` (ecp.hpp) | |
| 1/2 Tr(P G^xy[P]) exact | `coulomb_4c_hessian`, one term Da = Db = P, cj = 1/2, ck = -ax/4; second call with omega for short-range K | |
| S^x, T^x per atom | `overlap_deriv`, `kinetic_deriv` (ip1 form), rows of the atom + transpose | 3 n^2 each |
| V^x per atom (functions and the nucleus) | `nuclear_deriv_atoms` (hessians.hpp) | batched over atoms |
| point charges: Tr(P V_q^xy), V_q^x | `nuclear_hessian`, `nuclear_deriv_atoms` with every charge on atom -1 (fixed) | Y8, `Perturbation::nuclear_hessian` |
| U_ecp^x per atom | `ecp_deriv_atoms` (ecp.hpp) | |
| G^x[P] exact | `DerivEngine::coulomb(a, b, c, d)` (derivatives.hpp), own quartet loop | see below |
| RI-J: c gamma^xy, c M^xy c | `coulomb_3c_hessian`, `coulomb_2c_hessian` | |
| RI: (mn\|P)^x, (P\|Q)^x | `coulomb_3c_deriv_orb`, `coulomb_3c_deriv_aux`, `coulomb_2c_deriv` (dense ip1 tensors) | 3 n^2 naux doubles each |
| XC: AO values with 2nd / 3rd derivatives | `ao_values` order 2 (LDA), 3 (GGA, meta-GGA) | stage 3, 9 |

**G^x[P] with exact integrals.** BITE has no driver for derivative J/K matrices (`coulomb_4c_deriv` is the dense
3 n^4 tensor: 4.8 GB at 119 functions). `analytic.cpp` therefore loops over the unique shell quartets itself
(a >= b, c >= d, ab >= cd), takes the twelve derivative blocks [centre][xyz] of `DerivEngine::coulomb`, adds the
blocks of centres on the same atom and digests each into the J- and K-type matrices of that atom's three coordinates
(the eight images of the quartet). Screening: a quartet is skipped when max(Qd_ab Q_cd, Q_ab Qd_cd) max|P|
< `Options::integral_threshold` (rigorous element bounds, `coulomb_3c_deriv_bounds` gives the pair factors Q, Qd).
Memory: 3N n^2 doubles per thread (the thread count is reduced to fit 3/4 of `Options::memory_mb`).
Check built into the tests: 1/2 Tr(P G^x[P]) + ... reproduces `SCF::gradient`.

**Density fitting (stage 2).** The fitted energy is differentiated exactly (the auxiliary basis moves, M^-1 is
differentiated as -M^-1 M^x M^-1; a linearly dependent auxiliary basis is refused as by the gradient). With
b^ij_P = (ij|P), c^ij = M^-1 b^ij, r^ij,x = b^ij,x - M^x c^ij and the quadratic form q(b) = b M^-1 b
(E_J = 1/2 q(gamma), gamma = 2 sum_i b^ii; E_K = -ax sum_ij q(b^ij)):

    q^xy = 2 c b^xy - c M^xy c + 2 r^y M^-1 r^x                                     (fixed orbitals)
    J^x_pj = b^pj,x c + b^pj M^-1 r^x_J,   K^x_pj = 2 sum_i (b^pi,x c^ij + c^pi r^ij,x)   (skeleton Fock, MO basis)

The second-derivative terms `2 c b^xy - c M^xy c` come from `coulomb_3c_hessian(D, c)` and `coulomb_2c_hessian(c, c)`;
for exchange the weight is not a product D x c. From four occupied orbitals on, the weights of all pairs (and both spins)
are summed into Gamma[m][n][P] = -ax occ sum_ij C(m, i) C(n, j) c^ij[P] and G[P][Q] = ax occ/2 sum_ij c^ij[P] c^ij[Q] for one
call each of `coulomb_3c_hessian_general` and `coulomb_2c_hessian_general` (Gamma, nbf^2 naux doubles, is freed before the
larger ip1 tensors exist); below that, one call per occupied pair i >= j with D^ij = C_i C_j^T and c^ij
(src/hessian/ri_exchange.hpp). The first-derivative three-index integrals come from the dense
ip1 tensors, half-transformed once. When the dense tensors do not fit `memory_mb`, the same sums run in batches (next paragraph).

**Density fitting in batches.** The dense tensors need 8 (6 n^2 naux + 6 n nocc naux + 3 nocc^2 naux + 3 naux^2) bytes, and with
exact exchange 8 x 3N nocc^2 naux more for r^ij,x of all coordinates (counted only then). When that exceeds the budget
("Memory" in the status of stage 5), the same sums run in batches (src/hessian/ri_batched.cpp), else nothing changes:

* every term except the cross terms `r^y M^-1 r^x` is a sum over the auxiliary index P of the integrals, so the integrals
  are computed for blocks of auxiliary shells (`coulomb_3c_deriv_orb` / `_aux` with a basis of these shells, all atoms at once) and
  their arrays shrink by block / naux;
* the cross terms couple all P but are a sum over occupied pairs: r^ij,x is kept for i >= j only (r^ij = r^ji) and for as many pairs
  as fit; each further batch of pairs is one more pass over the integrals, transformed to occupied orbitals only;
* c^pi comes from B half-transformed with the occupied orbitals (`RIBuilder::fitted_pairs(C, Co)`), not from all n^2 pairs.

What stays is c^pi (n nocc naux doubles per spin, twice for one spin while it is made); the message of the refusal gives the
smallest size that works. The sizes leave about 20 MB per thread for the work buffers of the BLAS. `verbosity` 1 prints the sizes
and the number of passes. Sucrose def2-SVP (45 atoms, 16 threads), density-fitted part: HF 70 s at `memory_mb` 30000 (one pass,
peak 23.1 GB) and 130 s at 8000 (four passes, 6.6 GB) of about 1000 s in all; Hessians 1.1e-14 hartree/bohr^2 apart.

**Range-separated hybrids with RI-K (V8).** The SCF fits ax K(1/r) with the Coulomb fitter of its RI builder and
bx K(erfc(omega r)/r) with a second builder whose fitter uses erfc(omega r)/r in the three-index integrals AND in the
metric (`bite::FitOptions::exec.omega = -omega`; FockModel's `jk_short`). The fitted short-range energy is the same
quadratic form with b, M and their derivatives of the erfc operator, so the Hessian is the exchange half of the code
above a second time (`add_ri_parts` with `with_j = false`, the short-range builder's fitter, factor bx): BITE's
`coulomb_3c_hessian`, `coulomb_2c_hessian`, `coulomb_3c_deriv_orb / _aux` and `coulomb_2c_deriv` take the operator
from `ExecOptions::omega` (taken from the fitter's options). The exact-integral short-range calls (`coulomb_4c_hessian`
and the derivative K with omega) are skipped then; the CPHF products already use the short-range builder
(`response_products`). A short-range metric with dropped directions (the fitter's eigen path) is refused as for the
Coulomb metric, naming the erfc metric. That branch is defensive and unreachable: any aux basis whose erfc metric drops directions already drops them in the Coulomb metric, which is checked first (test "hessian: analytic Hessian refusals", wB97X case, hits the Coulomb message); with def2-universal-jkfit on the test molecules the erfc metric is factorised
by Cholesky (nothing dropped). pyscf fits wB97X differently (hyb K + (alpha - hyb) K(erf), the long-range part in the
erf metric): the references make pyscf fit DUSK's form (`dusk_rsh` in tools/gen_hessian_refs.py).

**XC (stage 3).** As pyscf `hessian.rks` without grid response (weights and points fixed): `dft::XC::hessian` adds
E_xc^xy at fixed P and V_xc^x at fixed P; the kernel in the CPKS comes through `response_products`. With phi^x =
-d_x phi for a function on the displaced atom, rho^x = -2 sum_{mu on A} d_x phi_mu (P phi)_mu (grad rho^x with one AO
derivative more, sigma^x = 2 grad rho . grad rho^x) and f the energy density of libxc (unpolarised):

    E_xc^xy = sum_p w [ f_rr rho^x rho^y + f_rs (rho^x sigma^y + sigma^x rho^y) + f_ss sigma^x sigma^y
                        + 2 f_s grad rho^x . grad rho^y + f_r rho^xy + 2 f_s grad rho . grad rho^xy ]
    V_xc^x  = sum_p w [ (f_rr rho^x + f_rs sigma^x) phi phi + (2 (f_rs rho^x + f_ss sigma^x) grad rho + 2 f_s grad rho^x) . grad(phi phi)
                        + f_r (phi phi)^x + 2 f_s grad rho . grad (phi phi)^x ]

rho^xy has a part with both derivatives on one function (second AO derivatives, third for its gradient) and a pair
part 2 sum_{mu on A, nu on B} P d_x phi_mu d_y phi_nu, which is contracted per grid block with nine nb x nb matrix
products. Cost per block: 3 x (atoms in the block) Vxc-like products for V_xc^x. Per thread 3N + 3 matrices of nbf^2
doubles. Meta-GGAs of tau (V9; TPSS, r2SCAN, M06-L, ...): tau = 1/2 sum P grad phi . grad phi joins rho and sigma in
the kernel, and with S_x = (d_xx phi, d_xy phi, d_xz phi)

    tau^x   = -sum_c sum_{mu on A} d_cx phi_mu (d_c phi P)_mu
    tau^xy  = sum_c [ sum_{mu on A} d_cxy phi_mu (d_c phi P)_mu (A = B) + sum_{mu on A, nu on B} P d_cx phi_mu d_cy phi_nu ]
    E_xc^xy += sum_p w [ f_rt (rho^x tau^y + tau^x rho^y) + f_st (sigma^x tau^y + tau^x sigma^y) + f_tt tau^x tau^y + f_t tau^xy ]
    V_xc^x  += sum_p w [ f_rt tau^x phi phi + 2 f_st tau^x grad rho . grad(phi phi)
                         + 1/2 (f_rt rho^x + f_st sigma^x + f_tt tau^x) grad phi . grad phi + 1/2 f_t (grad phi . grad phi)^x ]

The AO derivatives are those GGA already needs (third order); per block 3 + 9 more products with 3 np rows (the
gradient part of V^x and the pair part of tau^xy). VV10 stays refused.

**Grid response.** A tight function of atom A moves against A's own grid points when these are held fixed, and the quadrature error of its
second derivative is large. 64 molecules from H to Bi (PBE0/def2-TZVP, grid level 3) against differences of gradients: the largest error
of a frequency per molecule was 86 cm^-1 on average; 1007 in Br2 (673i instead of 334), 727 in As4, 271 in ZnCl2, 100 in TlCl3, 22 in
PtCl4 2-, up to 4 in organic molecules. So the points and weights move with the atoms now (`HessianAnalyticOptions::grid_response`, on):
E_xc^xy and V_xc^x come from `XC::hessian_displaced` as for the meta-GGAs of the laplacian, here with two points at +-4e-5 bohr (the
five-point formula at 1e-4 gives the same to 1e-4 cm^-1 and takes twice as long), every coordinate a task of its own.

| cm^-1, largest difference to differences of gradients | grid fixed | grid response |
| --- | --- | --- |
| Br2 PBE/def2-TZVP | 1128 | 0.004 |
| CH2 triplet TPSS/def2-SVP | 6.6 | 0.001 |
| alanine PBE / B3LYP, def2-SVP | 2.65 / 2.94 | 0.002 / 0.008 |
| benzene PBE0/def2-SVP | 0.34 | 0.002 |

Cost, alanine PBE/def2-SVP, 8 threads, one run each: XC part 17 s instead of 1 s, the whole Hessian 39 s, by differences 62 s.
Tried and dropped: H_AA = -sum_{B != A} H_AB on the fixed grid. It costs nothing and repairs Br2 (333.7), but CH2 got worse (6.6 to 23).
`grid_response = false` gives pyscf's Hessian.

Laplacian meta-GGAs (AG1, SCAN-L, r2SCAN-L, BR89, RKS and UKS), semi-numerical (not analytic): E_xc^xy and V_xc^x at fixed density need d^2/dR dR'
of lap phi, i.e. fourth AO derivatives, which BITE does not evaluate (it stops at the third, which the analytic
gradient uses). `dft::XC::hessian()` / `hessian_unrestricted()` hand them to `XC::hessian_displaced(..., grid_response
= true)`: for each atom B and direction y an XC object is built for the molecule with B moved by +-h, +-2h (h = 1e-4
bohr; its shells and its grid points move, Becke weights recomputed) and E_xc^{Ax,By} = d/dh XC::gradient(.., true)_Ax,
V_xc^{By} = d/dh Vxc by five-point differences (H symmetrised). The rest of the Hessian is unchanged: the CPHF kernel
is XC::response's central difference of Vxc on the reference grid, as for the solver. This Hessian therefore contains
the grid response (weights and points), the others do not; the fixed-grid variant (grid_response false, the same
differences with only the shells moving) agrees with the analytic formulas above to 4.8e-9 (PBE, TPSS, water
def2-SVP, step 1e-5) but for r2SCAN-L gave translation sums of 1.3 Eh/bohr^2 and a bend 34 cm^-1 above differences of
the SCF gradients (water def2-SVP grid 3), which the grid response removes (0.009 cm^-1, translation sums 6e-10).
Unrestricted (U9): `dft::XC::hessian_unrestricted`,
the same terms per spin with libxc's polarised second derivatives (u, v over rho_a, rho_b, s_aa, s_ab, s_bb:
sum_uv f_uv u^x v^y, the gradient terms 2 f_saa gr_a^x . gr_a^y + f_sab (gr_a^x . gr_b^y + gr_b^x . gr_a^y) +
2 f_sbb gr_b^x . gr_b^y, and per spin f_rs rho_s^xy + g_s . grad rho_s^xy with g_s = 2 f_sss grad rho_s + f_sab grad rho_t,
the gradient weight of V_s); per thread 2 x 3N + 6 matrices of nbf^2 doubles. Meta-GGA there: u, v also over tau_a,
tau_b (libxc's v2rhotau, v2sigmatau, v2tau2), the tau terms per spin with P_s as above.

**Point charges (Y8).** A perturbation enters through `Perturbation::nuclear_hessian(D, H, hx)`: its second derivative
at fixed density (added to stage (1), times its strength) and the derivative dF/dR of its Fock contribution (added to
h^x, so the coupled-perturbed right-hand sides and the response part see it). That is all a term linear in D needs: the
SCF's Fock matrix, hence W, the pseudo-canonical orbitals and the CPHF denominators, already carries strength * F.
`point_charges` implements it with the charges held fixed in space (`charge_atom` = -1 for every charge in BITE's
`nuclear_hessian` and `nuclear_deriv_atoms`: only the function centres move) plus the nucleus-charge pairs
Z_a q_k (3 d d^T / r^5 - 1 / r^3) on the diagonal atom blocks. There are no derivatives with respect to the charge
positions (the Hessian is over the 3N nuclear coordinates; `SCF::source_gradient` gives the first derivative), and the
Hessian is not translationally invariant (the charges do not move with the molecule). `electric_field` returns false
(its second derivative needs d^2<mu|r|nu>/dR dR, which BITE has not; request 4 below), as do one-electron, callback and
constraint terms: refused. RHF / UHF / RKS / UKS, exact and RI alike (the terms are one-electron). Memory: H is asked for
with the one-electron second derivatives (hx empty) and hx only where the derivative Fock matrices are built (H empty),
so no 3N nbf^2 array is held through the two-electron stage; `point_charges` forms dV/dR in at most 8 batches of atoms.

## XC response of the CPHF

A trial is dD = Co Y^T + Y Co^T (Y = C_v U; for the fixed part Y = -1/2 C_o S^y_oo), and only V Co is needed of its XC
response V. `dft::XC::response_occ` therefore works with nbf x nocc matrices and takes all trials through each grid block
together (`HessianAnalyticOptions::cphf_xc_occupied`, default true; false: one `XC::response` with the nbf x nbf matrix per trial, as
before). Per block, with psi_c = phi_c Co (value and gradient, once per block for all trials) and eta_c = phi_c Y:

    drho = 2 fac psi_0 . eta_0,   d grad rho = 2 fac (psi_c . eta_0 + (psi_0 Y^T) . phi_c),   dtau = fac sum_c psi_c . eta_c
    V Co = phi_0^T w (dv_rho psi_0 + sum_c dg_c psi_c) + sum_c phi_c^T w (dg_c psi_0 + dv_tau / 2 psi_c)

Products per block and trial (np points, nb functions): 2, 4, 8 x np nb nocc for LDA, GGA, meta-GGA against 2, 2, 8 x np nb^2.

**Screening.** A function g is left out of the grid blocks that together hold less than eps / c_g of its norm on the grid (root of
sum_p w_p (phi^2 + |grad phi|^2); LDA without the gradient). c_g = sqrt((S^-1)_gg) is the largest coefficient of g in a
normalised orbital. The norm is summed over the points and blocks, so a finer grid or a more diffuse function does not loosen
the criterion; a limit on each point's value does (benzene def2-SVPD PBE: error 1.9e-9 on grid 3, 2.6e-8 on grid 5; with
the norm 8e-12 on both). eps = min(1e-3, min(`cphf_tolerance`, 1e-9) / (largest MO element of the trials)): a loose
`cphf_tolerance` does not loosen it, and the small directions of the later iterations take less work. Without the limit of 1e-3 the last
directions can lose so much of the operator that it is no longer positive definite (W(CO)6 PBE/def2-TZVP: eps 0.84).

**Check.** None of this is a strict bound (the kernel grows without limit where the density vanishes), and the residual of the CG
recursion does not see the error. So at the end the XC response to the whole first-order density is formed once more with
nothing left out, in one pass for all right-hand sides. The difference to the sum of the iterations corrects the residual and the
response that enters the Hessian. Right-hand sides whose residual then exceeds `cphf_tolerance` go on from it with eps / 100,
are checked again, and if need be go on with nothing left out. `verbosity=1` prints the checked residual and each restart;
`HessianResult::cphf_restarts` counts them. J and K are the same as without all this. `HessianAnalyticOptions::cphf_xc_screening` (a factor
on eps, default 1) changes the speed only
(tests with 1e3 and 1e4: the check restarts the iterations, the Hessian within 1e-9).

**Breakdown.** Where the CG meets a direction of negative curvature or reaches `cphf_max_iterations` and anything was left out, all
right-hand sides are solved again from the start with nothing left out, with the full number of iterations, and one line says so. A
failure of that solution is one that `cphf_xc_occupied = false` has too (tests with a factor of 1e5 and 1e9 on eps).

**Small molecules.** Up to 3e9 for 3N x nspin x (sum over the blocks of np nb^2), about ozone in def2-TZVP on grid 3, `XC::response` with the
full density changes is used throughout: setting the blocks up and the check would cost more than the factors and the screening save.

**Coarser kernel.** With `cphf_grid_level` the factors, the screening and the check at the end all use that grid.

**When it is used.** A pass over the grid sets every block up, about the work of 1.5 trials. Where the estimated operations (functions
kept, occupied orbitals, trials) do not favour it, `XC::response` does the call: fewer than 8 right-hand sides, or many occupied
orbitals for a small basis. The factors are smaller than the J/K trials, so the XC part has larger batches of its own in the same memory
(10 nbf nspin / (2 nocc) times as many): a small `memory_mb` or `cphf_batch` does not slow it down.

Memory: 3N nbf x nocc matrices per spin (the XC part of the response) and one number per function and block are kept during the CPHF. The
buffers of one pass over the grid hold at most 1/16 of `memory_mb`, 1 GB at most (at least one group of up to 16 trials with one
block per thread). The XC part is bit-identical for every thread count, buffer size and AO cache setting.

## Refused (std::invalid_argument, before any work)

Everything `SCF::gradient` refuses (ROHF, COSX with the overlap fit, host J/K, nmo < nbf, unconverged, wrong Result, double hybrids)
and COSX without it (use `hessian_fd`, docs/cosx.md "Frequencies"), and in addition: X2C (its gradient term is a finite difference, docs/x2c.md); perturbations other than `point_charges` (`electric_field`, one-electron, callback, constraint: `Perturbation::nuclear_hessian` false) with a non-zero strength and `Options::solvent`, fractional
occupation, VV10 functionals, a short-range (erfc) fitting metric with dropped directions, and what a
stage listed as missing in the status line below would need.

## Requests to BITE (not edited here)

1. `coulomb_4c_deriv_jk`: derivative J/K matrices contracted with a density, per listed atom and direction
   (out[k][x][mu][nu] = sum_ls P_ls d(mu nu|la si)/dR_{atoms[k],x} and the K analogue), with the screening and the
   pair views of `coulomb_4c_gradient`. Today DUSK loops over `DerivEngine::coulomb(a, b, c, d)` blocks itself.
2. `coulomb_3c_hessian` / `coulomb_2c_hessian` with general weights (Gamma[mu][nu][P] as a callback or tensor per shell
   triple; G[P][Q] as a matrix). Done: `coulomb_3c_hessian_general` / `coulomb_2c_hessian_general`, used for the RI-K
   second-derivative term.
3. Per-atom contracted three-index first derivatives (d(mn|P)/dR_A contracted with a density over mn, or with
   coefficient vectors over P), the 3c analogue of `nuclear_deriv_atoms`, instead of the dense 3 n^2 naux tensors.
4. `multipole_hessian` (sum_mn D_mn d^2<mu|r - O|nu>/dR dR, 3N x 3N per component) and a per-atom
   `multipole_deriv_atoms`: with them the uniform field (`electric_field`) would have its analytic Hessian like the
   point charges (Y8). Until then it is refused (hessian_fd differentiates its gradient).

## Tests (suite `hessian`)

* "hessian: analytic RHF Hessian against pyscf (water, NH3, CO2; exact and RI)": references
  `tests/ref/hessian_pyscf.inc` (exact rows existing; RI rows added by `tools/gen_hessian_refs.py`, pyscf `df.hessian`
  with `auxbasis_response = 2`), tolerance 1e-7; the default and the tight convergence.
* "hessian: analytic and finite-difference Hessians agree (with ECP: HI)": F6's Hessian within its step-study error
  (water HF exact and RI-JK, HI with def2-ECP).
* "hessian: analytic RKS PBE Hessian against pyscf" (grid fixed in both; PBE at grid levels 3 and 5, LDA, B3LYP), 1e-6.
* "slow-hessian: analytic RKS Hessians against pyscf (NH3 PBE, water PBE with RI-J, water wB97X)", 1e-6.
* "slow-hessian: analytic (fixed grid) and finite-difference (grid response) PBE0 Hessians, grid levels 3 and 5".
* "hessian: analytic Hessian, what is refused and the options".
* "hessian: analytic Hessian with point charges against finite differences (RHF water, UHF CH2 triplet); fields
  refused", 2e-6 against 3-point differences (Y8; measured 4.1e-7 / 5.2e-7), the field refused, strength 0 accepted.
* "hessian: analytic Hessian with a point charge 0.5 Angstrom from an atom (water RHF; exact and RI-JK) against 5-point
  differences", 5e-7 (Y8 review; measured 2.6e-7 at h = 1e-3, the charges change H by 0.58).
* "slow-hessian: analytic Hessians in 2-20 point charges against 5-point differences of DUSK's gradients (water, NH3:
  RHF, PBE; CH2 triplet UKS PBE; grid 5; step study)": 1e-7 at the better step, 3e-7 at both (Y8, table in Status).
* "cli: freq_method=analytic gives dusk::hessian_analytic's frequencies (HF; PBE with D3)" (suite `cli`).
* "hessian: analytic UHF Hessian against pyscf (NH2, CH2 triplet, CH3, allyl; exact and RI)", 1e-7 (U9).
* "hessian: unrestricted analytic Hessian of a closed shell equals the restricted one (HF, PBE, B3LYP, wB97X, TPSS; RI; ECP)",
  1e-8, measured <= 7.6e-13 (U9).
* "slow-hessian: analytic UKS PBE Hessians at grid level 5 against pyscf and finite differences (CH2 triplet, NH2)",
  1e-6 against pyscf, 5e-6 / 0.1 cm^-1 against finite differences with grid response (U9).
* "hessian: analytic UKS Hessian against pyscf (PBE: CH2 triplet, NH2; B3LYP: CH2 triplet)", 1e-6 (U9; pyscf on
  DUSK's grid of level 3 with its points of weight < 1e-15 removed, as DUSK drops them).
* "hessian: analytic and finite-difference UHF Hessians agree (CH2 triplet; exact and RI)", 2e-6 (U9).
* "hessian: XC response of the CPHF from occupied-orbital factors against the full density changes (diffuse basis, fine grid,
  small batches, fallback)", 1e-10 (measured <= 1.5e-11), 1e-9 after a screening 1e3 and 1e4 times too loose, 1e-12 after a breakdown; "dft: XC response of many
  trials in occupied-orbital form equals the response of their density changes" (suite `dft`; eps 0 to 1e-12 relative,
  bit-identical between 1 and 4 threads and for any buffer size).
* "hessian: block solver of the CPHF on model matrices (...)": dependent and zero right-hand sides, a full space, products with errors,
  and every kind of breakdown.
* "hessian: the block solver of the CPHF and conjugate gradients per right-hand side give the same Hessian" (water B3LYP, CH2 triplet
  UKS PBE, acetylene HF and TPSS), 2e-9 against a tolerance of 1e-12.
* "hessian: the error of the analytic Hessian is of second order in the residual of the CPHF, with either solver" (CH2 triplet HF, PBE), 1e-6 at a
  tolerance of 1e-4.
* "hessian: analytic Hessian with a conjugate gradient iteration per right-hand side (cphf_block = false) against pyscf", 1e-7 (HF), 1e-6 (B3LYP).
* "slow-hessian: a radical with a nearly singular orbital Hessian and the screened XC response of the CPHF" (C5H5 TPSS), 1e-9.
* "hessian: analytic CPHF in batches (memory_mb) gives the unbatched Hessian; refusals name the Hessian", 1e-12 (U11).
* tests/test_ri_hessian_batches.cpp: "hessian: density-fitted derivative terms in batches equal the plain sums (1/r and erfc; one and
  two spins)", 1e-11; "hessian: sizes of the density-fitting batches keep the budget"; "hessian: RI Hessians at a small memory_mb
  (batches) equal those with the dense tensors; too small is refused", 1e-8.
* "hessian: analytic RI-JK Hessian of range-separated hybrids against pyscf (wB97X, CAM-B3LYP; restricted,
  unrestricted)", 1e-7 (V8; pyscf `df.hessian` with DUSK's short-range fit, grid level 3 without pyscf's points of
  weight < 1e-15).
* "hessian: analytic Hessian of a range-separated hybrid with RI-K against finite differences (restricted,
  unrestricted)", 2e-6 on H_RI - H_exact (V8; the grid-response error cancels in that difference).
* "slow-hessian: RI-K range-separated Hessians against 5-point differences of DUSK's gradients (water, CH2 triplet;
  step study; grid 3 and 5)" (V8 review): independent of pyscf. 1e-6 (grid 3) / 2e-8 (grid 5) on H_RI - H_exact
  against (4 H(h) - H(2h)) / 3 for h = 5e-4, 1e-3, 2e-3; the whole RI Hessian 3e-3 / 3e-5 (fixed-grid error).
* "hessian: analytic meta-GGA Hessian against pyscf (TPSS, r2SCAN)" (water, grid 3) and "hessian: analytic UKS
  meta-GGA Hessian against pyscf (CH2 triplet: TPSS, r2SCAN)" (grid 3), 1e-7 (V9).
* "slow-hessian: analytic meta-GGA Hessians against pyscf at grid level 5 (TPSS, r2SCAN, M06-L; water, NH3, CH2
  triplet) and finite differences", 1e-7 against pyscf; against 5-point differences with grid response 2e-4 (TPSS) /
  5e-3 (r2SCAN) and 0.5 cm^-1 (V9).
* "slow-hessian: analytic RI-JK Hessian of a range-separated meta-GGA hybrid against pyscf (M11; restricted,
  unrestricted)", 1e-7 (V9).
* "hessian: analytic Hessian of laplacian meta-GGAs against differences of DUSK's gradients (water BR89 and r2SCAN-L,
  CH2 triplet UKS r2SCAN-L; grid 3)", 2e-5 and 0.05 cm^-1 (measured <= 4.8e-6, 0.012 cm^-1), translation sums 5e-6;
  "slow-hessian: analytic Hessians of laplacian meta-GGAs against 5-point differences of DUSK's gradients (...; grids
  4 and 5, Core pruning)" (AG1). test_dft "XC second derivatives by displaced shells equal the analytic ones ...".

## Status

* Stage 1 (done): RHF, exact four-index integrals, ECPs. def2-SVP against pyscf `hessian.rhf`: water 1.1e-9, NH3
  5.7e-10, CO2 1.4e-9 hartree/bohr^2 (very tight SCF; 1.9e-9 with `Convergence::tight()`, 3.1e-7 with the default
  convergence); against the finite-difference Hessian water 4.0e-7, HI (def2-ECP) 1.7e-7; 12 CPHF iterations.
* Stage 2 (done): RHF with RI-JK (def2-universal-jkfit) against pyscf `df.hessian` (auxbasis_response = 2): water
  1.1e-9, NH3 5.8e-10, CO2 1.3e-8; water against the finite-difference Hessian 4.0e-7. Range-separated
  exchange with RI-K: stage 8. (An earlier RI-J + exact-K fallback of the builder was removed in integration,
  db026db: with RI the exchange is always fitted.)
* Stage 3 (done): RKS with LDA and GGA functionals and hybrids, `dft::XC::hessian` (src/dft/xc.cpp), grid fixed.
  Against pyscf `hessian.rks` on DUSK's grid (def2-SVP): grid level 3 water LDA 6.2e-10, PBE 8.9e-10, B3LYP 7.9e-10,
  wB97X (exact integrals) 3.8e-9; grid level 5 water PBE 5.3e-7, NH3 PBE 2.3e-7, water PBE with RI-J 5.3e-7 (at
  level 5 the energies of the two programs already differ by 2-3e-10, at level 3 by < 1e-12). Cause (review,
  2026-12-19): the reference grid, not the Hessian. DUSK drops grid points of Becke weight < 1e-15, the pyscf mirror
  of its grid (`dusk_grid` of tools/gen_pyscf_gradient_refs.py) keeps them: water level 5 has 16658 such points
  (level 3: 306), all near the nuclei, where the second derivatives of the tight functions are largest. With them
  removed from pyscf's grid (same SCF and Hessian otherwise) water level 5 agrees to 1.6e-9 (energy 6e-14), NH3
  level 5 to 2.3e-10, water level 3 to 7.4e-10. The test references were left as generated (the grid-5 tolerance
  1e-6 covers the difference).
  Against DUSK's finite-difference Hessian with grid response, water PBE0: 2.9e-4 / 0.09 cm^-1 at level 3, 5.4e-7 /
  0.003 cm^-1 at level 5 (the fixed-grid error; most of it is in the translations and rotations).
* Stage 4 (done): `dusk_cli freq_method=analytic` (`task=freq`, `opt+freq`; D3 by differences of its gradient).
  Timing, alanine def2-SVP (13 atoms, 119 functions; 16 threads of a cluster node, clang + MKL build; wall time of the
  Hessian without the reference SCF, `frequencies.seconds` of the JSON; one run each):

  | method | analytic | finite differences (79 gradients) | ratio | largest frequency difference |
  |---|---|---|---|---|
  | HF, exact integrals | 11.1 s (17 CPHF iterations) | 64.0 s | 5.8 | 0.002 cm^-1 |
  | PBE, grid level 3 | 22.7 s (14) | 132.3 s | 5.8 | 2.6 cm^-1 (fixed grid against grid response) |
  | B3LYP, grid level 3 | 23.0 s (15) | not run | | |
  | HF, RI-JK (def2-universal-jkfit) | 18.8 s (17) | 25.4 s | 1.4 | 0.002 cm^-1 |

  The RI Hessian spends 13.3 s of its 18.8 s in the density-fitted second-derivative and first-derivative parts
  (dense three-index derivative tensors, one `coulomb_3c_hessian` call per occupied pair for the exchange) and 5.4 s
  in the coupled-perturbed equations: requests 2 and 3 of "Requests to BITE" are what would change that.

* Stage 5 (done, U11): memory. Before, `memory_mb` bounded each large work array on its own (3/4 of `memory_mb` each,
  on top of the SCF object), BITE's `coulomb_4c_hessian` ran with its default 4 GiB cap on the pair views, and the 3N
  CPHF trials went through the response products all at once (the exact builders hold nthreads x 2 nbf^2 doubles per
  trial) - alanine def2-TZVP HF (228 functions, 16 threads) reached 2.0 GB of peak resident memory at `memory_mb` 1000
  and 1.4 GB at 300. Now: what the SCF object keeps (FockModel's plan for the J/K builders and SCF matrices, the XC
  object's AO cache and buffers) is taken off `memory_mb`, and 3/4 of the rest - at least 3/4 of a quarter of
  `memory_mb` - bounds the thread counts of the derivative Fock and XC accumulators, the pair views of
  `coulomb_4c_hessian` (`ExecOptions::buffer_bytes`) and the dense RI tensors; the CPHF right-hand sides go in batches
  whose trial matrices fit 1/4 of `memory_mb` (10 nbf^2 doubles per trial and spin; `cphf_batch` overrides); free heap
  pages are returned (`malloc_trim`) after every part and every CPHF batch. Alanine def2-TZVP, 16 threads, peak
  resident memory (`getrusage` of the whole `dusk_cli task=freq freq_method=analytic` process, SCF included), before
  -> after:

  | method | `memory_mb` | peak before (MB) | peak after (MB) | wall before / after (s) | max frequency difference (cm^-1) |
  |---|---|---|---|---|---|
  | HF | 300 | 1403 | 662 / 699 (two runs) | 330 / 296 | 7.9e-11 |
  | HF | 1000 | 2108 | 1423 | 236 / 238 | 1.5e-11 |
  | HF | 4000 | 3618 | 3450 | 158 / 166 | 0 |
  | PBE | 300 | 1470 | 978 | 198 / 280 | 1.5e-9 |
  | PBE | 1000 | 2142 | 1615 | 169 / 194 | 9.2e-10 |
  | PBE | 4000 | - | 4257 | - / 150 | - |

  HF meets `memory_mb` + 0.5 GB at all three sizes. PBE did not at 300 and 1000 (by 0.18 and 0.12 GB). U9 review:
  `hessian_analytic` now frees the XC object's AO cache while it runs (`dft::XC::suspend_ao_cache`; the response
  products evaluate the AO values per call, the next SCF call fills the cache again) when what the SCF keeps, cache
  included, leaves less than 1/4 of `memory_mb`; the work budget is then computed without the cache. Same runs, 16
  threads, one run each: PBE at 1000 frees 128 MB, peak 1309 MB (was 1615; meets `memory_mb` + 0.5 GB), 151 s Hessian;
  at 4000 it frees 736 MB, peak 3524 MB (was 4257), 121 s (was 145); frequencies bit-identical to the runs before. At
  300 the cache is empty (the SCF's plan leaves the XC object nothing beyond its accumulation buffers) and the peak
  stays 950 MB, 0.14 GB above `memory_mb` + 0.5 GB. That is not the AO cache: the RKS SCF object holds 662 MB resident
  when the Hessian starts (HF 273 MB; both stream their spilled integrals through a 225 MB buffer; the SCF's estimate counts
  0.11 GB beyond that buffer, so about 0.3 GB of the RKS object is counted nowhere), and BITE's
  `coulomb_4c_hessian` adds about 0.28 GB beyond its 64 MB `buffer_bytes` on 16 threads (per-thread quartet scratch,
  not bounded by `ExecOptions`). Bounding those needs an inventory of the RKS SCF object and a per-thread bound in
  BITE (not done). The price of the bound is time where the budget is small: PBE at 300 runs
  its derivative Fock and XC accumulators on fewer threads (+41 % wall); at 1000 and 4000 the cost is 1-15 %.

  The batched Hessian equals the unbatched one to rounding: water HF / PBE def2-SVP with batches of 1 and 4 of 9:
  2.9e-16 / 8.5e-15 hartree/bohr^2 (test); alanine HF at `memory_mb` 300 (3 batches of 18) against the unbatched run
  before: frequencies 7.9e-11 cm^-1 apart. What is left above `memory_mb`: the SCF's own J/K builder during the
  response builds (the spilled-integral stream buffer and bite::build_jk's accumulation buffers, each up to 3/4 of
  `memory_mb`) - the CPHF part is where the peak is.
* Stage 6 (done, U9): UHF, exact integrals and RI-JK. Against pyscf `hessian.uhf` / `df.hessian.uhf`
  (auxbasis_response = 2), def2-SVP at pyscf's minima: NH2 4.6e-10, CH2 triplet 2.4e-10, CH3 3.3e-10, allyl 8.5e-10
  (exact); NH2 4.6e-10, CH2 2.4e-10, allyl 1.0e-9 (RI); 13-18 CPHF iterations. CH2 triplet against DUSK's finite
  differences 5.2e-7 (exact and RI). A closed shell computed unrestricted equals the restricted Hessian to <= 7.6e-13
  (HF, PBE, B3LYP, wB97X with exact integrals, RI-JK, HI with the def2 ECP). NO (doublet) was planned and dropped:
  pyscf's UHF did not converge along geomeTRIC's path. Timing, alanine cation (doublet) UHF/def2-SVP, 16 threads, one
  run each: 42.8 s (28 CPHF iterations) against 136.9 s for the 79 gradients of `hessian_fd` (3.2x), RI-JK 55.3 s
  against 69.0 s (1.25x); frequencies within 0.004 cm^-1.
* Stage 7 (done, U9): UKS, LDA / GGA / global and range-separated hybrids (exact integrals for the latter), grid held
  fixed. Against pyscf `hessian.uks` on DUSK's grid of level 3 (pyscf's points of weight < 1e-15 removed): CH2
  triplet PBE 7.0e-10, B3LYP 3.8e-10, NH2 PBE 3.6e-10; at level 5 against the S6 rows (those points kept) 8.9e-8 /
  2.3e-7 and against DUSK's finite differences with grid response 6.6e-7 / 5.4e-7 (0.002 cm^-1).
* U9 review (open-shell edge cases, def2-TZVP, `dusk_cli freq_method=analytic` against pyscf 2.15.1 `hessian.uhf`
  and DUSK's finite differences): O2 triplet UHF (<S^2> 2.046) 3.1e-9 / 1.7e-6, CN doublet UHF (<S^2> 1.160) 1.1e-8 /
  3.7e-6, broken-symmetry H2 at 2.0 A (`broken_symmetry` 45, <S^2> 0.904) 8.7e-10 / 2.2e-9; UKS (grid 5, against
  finite differences with grid response) CH2 triplet B3LYP 7.1e-7, O2 triplet PBE 4.2e-6. CH3 UHF/def2-SVP at its
  minimum: translational sum rule 7e-11 (FD 7e-8), rotations 2.4e-6 in both (the residual gradient), frequencies
  within 0.002 cm^-1 and G within 1.3e-8 Eh of `hessian_fd`. With UHF, meta-GGA, VV10, C-PCM, COSX, RI short-range
  exchange, ROHF and a reference without beta electrons are refused (exit code 2 in `dusk_cli`).
* Stage 8 (done, V8): range-separated hybrids with RI-JK, RKS and UKS (see "Range-separated hybrids with RI-K").
  def2-SVP, def2-universal-jkfit, grid level 3, against pyscf 2.15.1 `df.hessian` (auxbasis_response = 2, made to
  fit the short-range exchange as DUSK, `dusk_rsh`; pyscf's points of weight < 1e-15 removed): water wB97X 3.7e-10,
  NH3 wB97X 5.5e-10, water CAM-B3LYP 2.3e-9, CH2 triplet UKS wB97X 2.1e-10, CAM-B3LYP 2.8e-9 hartree/bohr^2 (11-12
  CPHF iterations; energies within 1e-8, test). Against DUSK's finite differences (grid response): the fixed-grid
  error at level 3 is 5.2e-4 (water) / 9.1e-4 (CH2), so the test compares H_RI - H_exact (max 8.2e-5 / 2.2e-4), which
  holds all of the fitted short-range exchange and in which that error cancels: 9.6e-8 / 1.5e-7. Closed-shell water
  unrestricted = restricted to 1.5e-12. The erfc metric of def2-universal-jkfit took the Cholesky path on these
  molecules (nothing dropped; the code refuses otherwise). Timing, alanine def2-SVP wB97X RI-JK, grid level 3, 16
  threads, `dusk_cli task=freq` `frequencies.seconds`, one run each (two for the RKS analytic: 54.6 s while the
  same build tree was being rebuilt - that process ended with SIGBUS after writing its output, its executable having
  been replaced - and 40.5 s):

  | case | analytic | finite differences (79 gradients) | ratio | largest frequency difference |
  |---|---|---|---|---|
  | RKS | 40.5 s (17 CPHF iterations) | 109.7 s | 2.7 | 8.9 cm^-1 |
  | UKS, cation doublet | 156.3 s (27) | 274.0 s | 1.75 | 9.7 cm^-1 |

  The frequency differences are the fixed grid of level 3 against grid response, in the lowest modes (the input
  geometry is not a wB97X minimum: 2 and 3 imaginary modes in both). Of the RKS 40.5 s (first run's split), the
  Coulomb-metric J/K part took 13.9 s, the erfc K part 15.4 s (the per-occupied-pair `coulomb_3c_hessian` calls and
  the dense derivative tensors a second time; BITE requests 2 and 3 above), the CPHF 23.9 s (UKS: 30.6, 38.0, 84.8 s).

  Review (independent checks; the pyscf references come from a generator altered to fit as DUSK). `dusk_rsh` swaps
  what `rsh_and_hybrid_coeff` returns, (omega, alpha, hyb) -> (-omega, hyb, alpha), so pyscf's exchange
  hyb' K + (alpha' - hyb') K(omega') becomes alpha K + (hyb - alpha) K(-omega) = ax K + bx K(erfc): in pyscf a negative
  omega is the erfc operator, and `df.DF.range_coulomb` sets it on mol AND auxmol, so the short-range exchange is
  fitted with erfc in the three-index integrals and the metric - DUSK's fit (its energies agree to 1e-8). Only the
  choice of approximation is shared; the derivative code is pyscf's. Without pyscf: five-point differences of DUSK's
  own RI gradients (grid response) against the analytic Hessian, test "slow-hessian: RI-K range-separated Hessians
  against 5-point differences ...": H_RI - H_exact agrees to 9.6e-8 (water) / 1.5e-7 (CH2 triplet UKS) at grid 3 and
  2.7e-9 / 1.8e-9 at grid 5, the same for h = 5e-4, 1e-3 and 2e-3 (and the 3-point values): what is left is grid
  error that does not cancel, not truncation. The whole RI Hessian against the differences: 5.2e-4 / 9.1e-4 at grid
  3, 9.9e-6 / 2.8e-6 at grid 5 (PBE0 water 5.4e-7 at grid 5: wB97X is the more grid-sensitive functional). The
  exact-integral wB97X Hessian is checked against pyscf's non-DF `hessian.rks` (unmodified) in "slow-hessian:
  analytic RKS Hessians against pyscf" (3.8e-9).
  Alanine frequencies, analytic (fixed grid) against `hessian_fd` (grid response), largest difference (cm^-1), at a
  geometry optimised with wB97X/RI-JK at grid 3 (`opt_convergence=tight`, converged; the grid-4, PBE and UKS
  optimisations stopped at 100 steps with grms 1-2e-4):

  | case | grid 3 | grid 4 | grid 5 |
  |---|---|---|---|
  | RKS wB97X RI-JK, same geometry | 4.8 (lowest mode 59.6 / 54.8) | 5.7 (48.6 / 54.2) | 0.14 (53.9 / 53.8) |
  | RKS wB97X exact integrals, own grid's geometry | 4.8 | 8.2 | |
  | RKS wB97X RI-JK, own grid's geometry | 4.8 | 8.2 | |
  | UKS cation wB97X RI-JK / exact, own grid's geometry | 9.4 / 9.4 | 9.6 / 9.6 | |
  | RKS PBE (exact), own grid's geometry | 3.2 | 3.7 | |

  RI-JK and exact integrals give the same gap to 0.01 cm^-1, and the RI - exact shift of every frequency is the same
  analytic and by differences (largest RKS 0.661, UKS 0.637 cm^-1, both ways, grids 3 and 4): the gap is not in the fitted exchange. It is the fixed grid:
  the differences (grid response) hardly move with the grid (lowest mode 54.8, 54.2, 53.8), the analytic Hessian
  does (59.6, 48.6, 53.9), and at grid 5 the two agree to 0.14 cm^-1. Grid 4 is no better than grid 3 for the low
  modes, for PBE too (3.2 -> 3.7 cm^-1): analytic frequencies want grid 5 (or `freq_method=fd`).
* Stage 9 (done, Y8): point charges (`point_charges`, held fixed; "Point charges (Y8)" above). pyscf 2.15.1 has no
  QM/MM Hessian (`qmmm.itrf` stops at gradients), so the reference is DUSK's own gradient with the charges
  (`SCF::gradient`, Q7; grid response), differenced. def2-SVP, charges of |q| 0.3-0.45 at 5.5-6.5 bohr from the
  origin; five-point (4 H(h) - H(2h)) / 3 at h = 1e-3 / 2e-3 bohr, max |H_analytic - H_5point| (PBE grid 5: of the
  charges' part dH = H(q) - H(no charges), in which the fixed-grid error cancels):

  | case | charges | change of H by the charges | h = 1e-3 | h = 2e-3 | 3-point h = 1e-3 |
  |---|---|---|---|---|---|
  | water RHF | 2 | 3.3e-3 | 7.8e-8 | 4.8e-8 | 4.0e-7 |
  | NH3 RHF | 20 | 8.0e-3 | 1.7e-7 | 4.0e-8 | 5.2e-7 |
  | water PBE | 20 | 4.5e-3 | 5.6e-8 | 4.9e-8 | |
  | NH3 PBE | 2 | 1.0e-2 | 3.0e-8 | 6.4e-8 | |
  | CH2 triplet UKS PBE | 8 | 5.2e-3 | 1.5e-7 | 7.2e-8 | |

  The whole PBE Hessians are 3.6e-7 - 5.0e-7 from the differences at grid 5, the fixed-grid error the Hessian has
  without charges. 3-point differences at h = 1e-3 (fast test, water RHF and CH2 triplet UHF at strength 0.5 in 3
  charges): 4.1e-7 / 5.2e-7, as without charges. Cost: the two BITE calls are one-electron (as for the nuclei).

* Stage 10 (done, V9): meta-GGAs of tau, RKS and UKS, exact integrals and RI-JK (also the range-separated M11), grid
  held fixed (formulas in "XC"). Against pyscf 2.15.1 `hessian.rks` / `uks` / `df.hessian` (MGGA terms, no grid
  response) on DUSK's grid of level 5 without pyscf's points of weight < 1e-15 (tools/gen_hessian_refs.py), max |H -
  H_pyscf| in hartree/bohr^2:

  | | TPSS | r2SCAN | M06-L | M11 (RI-JK) |
  |---|---|---|---|---|
  | water | 1.9e-9 | 9.4e-10 | 6.2e-10 | 2.6e-9 |
  | NH3 | 1.7e-9 | 7.7e-10 | | |
  | CH2 triplet (UKS) | 8.6e-10 | 2.6e-10 | 3.0e-10 | 3.7e-9 |

  Grid level 3 (the fast tests): water TPSS 2.6e-10, r2SCAN 3.1e-10, CH2 triplet TPSS 5.0e-11, r2SCAN 3.2e-10. Independent of pyscf, five-point differences (4 H(h) - H(2h)) / 3,
  h = 1e-3, of DUSK's gradients with grid response at level 5: the 3- and 5-point Hessians agree to 2e-7 (the step
  error is gone) and differ from the analytic one by the fixed-grid error, the size of the analytic Hessian's
  translational residual: TPSS 2.7e-5 (water) / 7.0e-5 (CH2), r2SCAN 2.7e-3 / 1.5e-3 hartree/bohr^2 (r2SCAN is
  grid-sensitive, C4); frequencies 0.009 / 0.014 and 0.05 / 0.28 cm^-1.
  Review (element level, independent of the references): pyscf's MGGA Hessian has every term - central differences
  of pyscf's analytic gradients on the grid frozen in space (tools/check_hessian_frozen_grid.py; there the gradient
  without grid response is exact, its derivative the fixed-grid Hessian) match it to 3.2e-8 (water M11 RI-JK), 3.1e-8
  (CH2 triplet UKS M11 RI-JK), 3.9e-7 (water r2SCAN, grid 3) and 1.5e-7 (CH2 triplet UKS TPSS; the carbon columns
  need h = 6.25e-5 bohr: on a frozen grid the energy ripples as a nucleus moves through its dense inner points, 3-point
  h = 1e-3 is off by 3.6e-5). At two displaced geometries per case (gradients up to 0.044 hartree/bohr) DUSK and
  pyscf agree to 6.3e-10 (water r2SCAN) and 2.8e-10 (CH2 triplet UKS r2SCAN) at grid 3, as at the minima. Memory
  (alanine cation UKS/def2-SVP, exact integrals, grid 5, 16 threads, `memory_mb` 1000, peak resident): TPSS 2156 MB,
  PBE 1832 MB; the Hessian adds 686 / 719 MB to what the SCF holds when it starts (1470 / 1113 MB), so the tau
  terms add nothing the U11 bounds miss; the difference is the meta-GGA SCF's own (its response kernel, 37 against
  24 doubles per point, and second-order steps). With RI-J both stop at `memory_mb` 1000 on the dense
  density-fitting tensors (641 MB), as for GGAs.
  Cost: alanine/def2-SVP TPSS with RI-J at grid 5 (16 threads, one node): RKS 496 s against 1452 s for `hessian_fd`
  (frequencies within 0.17 cm^-1, G within 1.2e-6 Eh; the geometry is not a TPSS minimum, 3 imaginary modes), of
  which XC second derivatives 22 s and the CPHF 424 s (14 iterations x 39 trials, one meta-GGA kernel pass over the
  grid per trial; keeping the AO cache, `memory_mb` 24000, does not shorten it: the per-trial density and potential
  products dominate, not the AO values). UKS cation 1147 s (21 iterations) against 2916 s, frequencies within 0.36 cm^-1. The CPHF since takes
  the trials' orbital factors ("XC response of the CPHF"; these times are from before).

  **Why grid 4 is no better than grid 3 (stage 8's open question).** `make_grid` prunes the angular grid at levels
  1-4 by radial region (src/dft/grid.cpp): inside 0.17 / 0.5 Bragg radii (Li-Ne; 0.25 / 0.5 for H) every level uses
  the 50- and 110-point Lebedev rules; only the outer regions get more points with the level, and level 5 is not
  pruned (1454 points everywhere). The fixed-grid Hessian misses the weight and point motion, an error dominated by
  the steep density near the nuclei, where levels 3 and 4 are the same grid. Measured with pruning switched off by a
  temporary switch (not committed), CH2 triplet TPSS/STO-3G, largest |nu_analytic - nu_fd| in cm^-1: pruned 16.4
  (level 3), 17.2 (level 4), 0.002 (level 5); unpruned 0.62 (3), 0.56 (4). For PBE the same molecule gives 0.016 at
  level 4 (meta-GGAs feel the near-nucleus grid much more through tau). A finer inner angular rule at levels 3-4
  would make analytic frequencies usable there, but changes every grid-level 3-4 energy (all references): not done
  here, listed as a follow-up.
  **Follow-up W2 (2026-12-20): `Options::grid_pruning`** (`On` default, `Core` = the two inner regions on the third
  region's rule, `Off`). It removes most of the CH2 triplet TPSS gap (def2-SVP, levels 2 / 3 / 4: 10.6 / 14.5 / 10.4
  cm^-1 On, 2.4 / 2.7 / 1.6 Core, 1.8 / 3.2 / 2.4 Off) but none of alanine's at its own minimum (PBE 7.1 / 16.5 / 0.66
  with all three; TPSS 44.8 / 12.0 / 2.1 On, 44.0 / 11.2 / 3.2 Core), which falls with the level instead; Core costs 1.05-1.6x the analytic Hessian.
  The default stays On (energies unchanged); user-guide section 3 "Angular pruning and frequencies" has the table.

Not done (what remains): ROHF / ROKS; VV10 functionals; closed formulas for the laplacian meta-GGAs (AG1 takes differences of
analytic first derivatives, which need no fourth AO derivatives from BITE); grid response of the
Kohn-Sham Hessian (weight derivatives); COSX; solvent and uniform-field terms (BITE request 4); derivatives with respect
to the point-charge positions;
an RI path that scales to large molecules (batches, but no use of sparsity); analytic D3 second derivatives.
