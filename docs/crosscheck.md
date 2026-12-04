# DUSK against pyscf and ORCA (2026-11-29)

53 cases, each run by DUSK (Windows, grid level 5, tight convergence), pyscf 2.15.1 and ORCA 6.1.1 (both on the AKL
cluster). The reference values are in `tests/ref/pyscf_orca.json`, written by `tools/gen_pyscf_orca_refs.py`; the test
"reference: pyscf and ORCA ..." (and "slow-reference: ...", alanine) in `tests/test_reference.cpp` asserts them on every
run. One run per program and case: these are deterministic differences between programs, not measurements with a
spread, so no interval is given.

What makes the programs comparable: the same coordinates in bohr, DUSK's own basis files in pyscf (ORCA: its built-in
sets of the same name), the libxc functional names of `src/dft/xc.cpp` in pyscf, the same fitting basis
(def2-universal-jkfit) for RI. Besides the energy the test compares, against pyscf, the nuclear, one-electron and
Coulomb energies, the dipole moment, the HOMO and LUMO energies and <S^2>.

Tolerances were fixed before the numbers were seen: 1e-7 Eh without a grid, 5e-6 Eh against pyscf with a grid, 2e-5 Eh
against ORCA with a grid.

## Result

| group | max abs(DUSK - pyscf) / Eh (cases) | max abs(DUSK - ORCA) / Eh (cases) | max dipole difference to pyscf / a.u. (cases) |
|---|---|---|---|
| HF, exact integrals (RHF, UHF, ROHF) | 6.5e-13 (11) | 4.0e-10 (11) | 1.1e-07 (11) |
| HF, RI-JK | 1.8e-11 (4) | 4.3e-10 (4) | 1.1e-07 (4) |
| DFT, exact J and K | 1.2e-07 (17) | 4.7e-06 (16) | 2.3e-06 (17) |
| DFT, RI-J / RI-JK | 4.4e-07 (8) | 1.3e-06 (7) | 3.2e-07 (8) |
| ECP (HI, AgH, CH3I), HF and DFT | 5.2e-08 (5) | 3.8e-07 (5) | - |
| electric field, point charges | 1.1e-09 (7) | - | 1.6e-07 (6) |

(SCAN and ORCA's RI-JK of wB97X are not in these maxima: see below.)

- Hartree-Fock agrees with pyscf to 1e-12 Eh for small molecules and 2e-11 Eh for alanine with RI, with ORCA to
  5e-10 Eh (ORCA prints 12 decimals; AgH with an ECP 5e-9). That holds for RHF, UHF, ROHF, exact integrals and RI-JK,
  ECPs, a homogeneous field and point charges.
- DFT agrees with pyscf to 5e-7 Eh or better in every asserted case (LDA, GGA and hybrids 1e-9 to 5e-8,
  TPSS and r2SCAN 4e-9 to 7e-8, wB97X 1e-7 exact and 4e-7 with RI), with ORCA to 5e-6 Eh.

## What the comparison found

1. **SCAN is not converged with the grid in any of the three programs** (water, def2-SVP). pyscf: -76.3273895 on
   (150, 974), -76.3273508 on (250, 1202), -76.3273498 on (400, 1454). ORCA with AngularGrid 7 and IntAcc 8:
   -76.3273610. DUSK: -76.3273734 on grid level 4, -76.3273727 on level 5. DUSK's two finest grids agree to 7e-7 Eh
   and so do pyscf's, but the two programs are 2.3e-5 Eh apart and ORCA lies between them. There is no reference at
   5e-6 Eh, so the test reports the SCAN case and does not assert it. Settled by a denser radial grid
   (`Options::grid_radial_points`, section "Grid convergence" below): DUSK's level 5 is the unconverged value, 200 to
   300 radial points reach pyscf's -76.3273498 to 1e-7 Eh. r2SCAN does not have the problem
   (3e-8 Eh from pyscf, 1.5e-7 Eh from ORCA).
2. **ORCA's PBE is not libxc's PBE**: ORCA uses mu = 0.21952 and beta = 0.066725 (its output prints them), libxc
   0.2195149727645171 and 0.06672455060314922. On water that is 1.4e-5 Eh, on alanine 6.5e-5 Eh. With libxc's
   constants set in ORCA (`%method XMuePBE ... CBetaPBE ... end`) ORCA agrees with pyscf to 2e-8 Eh and with DUSK to
   2e-8 Eh. A finer grid in ORCA with its own constants moves the energy by 7e-8 Eh only: the grid is not the cause.
   The reference file uses libxc's constants for PBE and PBE0.
3. **ORCA's DefGrid3 is too coarse for r2SCAN**: 2.8e-5 Eh on water; with AngularGrid 7 and IntAcc 8 it is 1.5e-7 Eh.
   All ORCA DFT references use that finer grid.
4. **ORCA's keyword `VWN3` is libxc's `lda_c_vwn_rpa`**, not `lda_c_vwn_3`: with `lda_x,lda_c_vwn_rpa` DUSK and ORCA
   agree to 2e-8 Eh; DUSK's alias `lda` (Slater + `lda_c_vwn_3`, as in occ) is 0.195 Eh away from it and has no ORCA
   keyword. `lda` is compared with pyscf only.
5. **ORCA's RI-JK for wB97X differs by 3.3e-5 Eh** (3.6e-5 with DefGrid3) from DUSK and from pyscf, which agree to 4e-7 Eh; without RI ORCA
   agrees to 5e-6 Eh. The cause is not established (a different fit of the long-range exchange is the obvious
   candidate). Reported by the test, not asserted.

Not compared: forces and anything DUSK does not have; ECP dipoles (the test's dipole uses the full nuclear charges);
ROHF orbital energies (they depend on the canonicalisation); lanthanides; molecules above 13 atoms.

## All cases

"(reported)": not asserted, see above. An empty ORCA cell: no ORCA run (field and point-charge cases, `lda`).

| case | DUSK - pyscf / Eh | DUSK - ORCA / Eh | dipole difference to pyscf / a.u. | DUSK iterations |
|---|---|---|---|---|
| water_svp_hf | -8.52651e-14 | -9.0651e-11 | 8.56772e-09 | 11 |
| water_tzvp_hf | 3.41061e-13 | -1.13573e-10 | 3.09166e-08 | 11 |
| water_ccpvtz_hf | -2.98428e-13 | -1.08869e-10 | 2.31943e-09 | 12 |
| ch3f_svp_hf | -6.53699e-13 | -1.88976e-10 | 3.79582e-09 | 11 |
| ethane_svp_hf | -2.55795e-13 | -1.35017e-10 | 3.0087e-14 | 9 |
| ch3_svp_uhf | -9.9476e-14 | -5.65592e-11 | 3.53953e-13 | 12 |
| ch3_svp_rohf | 9.9476e-14 | -5.97495e-11 | 5.10786e-13 | 9 |
| nh3cat_tzvp_uhf | 2.13163e-13 | -7.46141e-11 | 2.55842e-15 | 12 |
| o2_svp_uhf | -1.7053e-13 | -1.68285e-10 | 4.9738e-14 | 11 |
| o2_svp_rohf | -2.27374e-13 | -1.71184e-10 | 1.21503e-12 | 9 |
| water_svp_hf_ri | 1.98952e-13 | -9.68754e-11 | 8.63439e-09 | 11 |
| ethane_svp_hf_ri | -4.26326e-14 | -1.22327e-10 | 6.11511e-13 | 9 |
| ch3_svp_uhf_ri | 3.55271e-13 | -5.80869e-11 | 3.78225e-13 | 12 |
| water_svp_lda | 1.89604e-09 |  | 2.22309e-08 | 9 |
| water_svp_svwn5 | 1.89591e-09 | -2.16804e-08 | 2.22341e-08 | 9 |
| water_svp_pbe | 9.57215e-10 | 1.74521e-08 | 2.90202e-08 | 9 |
| water_svp_blyp | -1.7023e-09 | 1.81227e-08 | 2.29615e-09 | 9 |
| water_svp_b3lyp | -1.04906e-09 | 1.10246e-08 | 3.79356e-08 | 9 |
| water_svp_b3lyp5 | -1.05554e-09 | 1.10336e-08 | 3.8292e-08 | 9 |
| water_svp_pbe0 | 1.57782e-09 | 1.10394e-08 | 2.09489e-08 | 9 |
| water_svp_tpss | 2.31242e-08 | -8.46556e-07 | 1.36041e-09 | 9 |
| water_svp_scan | -2.29323e-05 (reported) | -1.17685e-05 (reported) |  | 9 |
| water_svp_r2scan | -3.06644e-08 | -1.4798e-07 | 3.19069e-07 | 9 |
| water_svp_wb97x | 1.23865e-07 | -4.6667e-06 | 3.7396e-07 | 10 |
| water_svp_vwnrpa | 1.92541e-09 | -2.1731e-08 | 2.44901e-08 | 9 |
| ch3f_tzvp_pbe | -6.41498e-09 | 2.2245e-08 | 1.73682e-07 | 10 |
| ch3_svp_pbe_uks | 8.95511e-10 | -4.91622e-09 | 6.82974e-10 | 9 |
| ch3_svp_b3lyp_uks | -9.55112e-11 | -3.16076e-09 | 1.81389e-10 | 9 |
| ch3_svp_r2scan_uks | 6.74073e-08 | 5.79473e-07 | 2.2627e-06 | 10 |
| nh3cat_svp_pbe0_uks | -1.29283e-09 | -1.13035e-08 | 1.78878e-09 | 9 |
| o2_svp_pbe_uks | 2.27961e-08 | -2.20942e-08 | 9.23468e-10 | 9 |
| water_svp_pbe_ri | 9.57115e-10 | 1.74438e-08 | 2.93005e-08 | 9 |
| water_svp_b3lyp_ri | -1.04907e-09 | 1.1016e-08 | 3.78744e-08 | 9 |
| water_svp_wb97x_ri | 4.40661e-07 | 3.25181e-05 (reported) | 1.44003e-07 | 10 |
| water_svp_r2scan_ri | -3.06673e-08 | -1.47987e-07 | 3.18994e-07 | 9 |
| ch3_svp_b3lyp_uks_ri | -9.53833e-11 | -3.1639e-09 | 1.81091e-10 | 9 |
| ethane_svp_tpss_ri | -4.1e-09 | -1.32498e-06 | 6.63469e-13 | 9 |
| hi_svp_hf | -9.09495e-13 | -5.08749e-11 |  | 10 |
| hi_svp_pbe | -5.16689e-08 | -3.7732e-07 |  | 9 |
| hi_svp_b3lyp_ri | -4.52558e-08 | -2.91732e-07 |  | 9 |
| agh_svp_hf | -7.38964e-13 | 4.53099e-09 |  | 12 |
| ch3i_svp_hf_ri | -2.50111e-12 | -3.19233e-10 |  | 12 |
| water_svp_hf_field | -4.26326e-14 |  | 4.37233e-08 | 12 |
| water_svp_pbe_field | 1.03937e-09 |  | 6.95114e-08 | 9 |
| water_svp_hf_ri_field | 3.41061e-13 |  | 4.37718e-08 | 12 |
| hi_svp_hf_field | -5.68434e-13 |  |  | 12 |
| ch3_svp_uhf_field | 2.84217e-14 |  | 1.55215e-08 | 13 |
| water_svp_hf_charges | 4.26326e-14 |  | 1.45359e-08 | 12 |
| water_svp_b3lyp_charges | -1.05582e-09 |  | 1.62637e-07 | 9 |
| alanine_svp_hf | -4.54747e-13 | -4.0211e-10 | 1.14529e-07 | 16 |
| alanine_svp_hf_ri | 1.82467e-11 | -4.3002e-10 | 1.14612e-07 | 16 |
| alanine_svp_pbe_ri | -6.24243e-09 | 3.80968e-07 | 2.82851e-07 | 19 |
| alanine_svp_b3lyp_ri | -5.3247e-08 | 4.19876e-07 | 1.99004e-07 | 17 |


## Grid convergence for heavy elements and SCAN (#16, #15)

2026-12-01, DUSK on BITE e74ca0e, 2 threads, Linux/WSL, tight convergence, def2-SVP, restricted closed-shell cases. The
radial count, the Lebedev order and the weight cutoff were varied with temporary switches that are not in the code.
All-electron heavy elements in data/basis stop at Kr (def2 sets use ECPs from Rb on), so Kr, HBr (Br, Z = 35) and ZnH2
stand for "heavy"; Hg and Rh were not run. Kr is spherical: it tests the radial grid only, HBr and ZnH2 the angular
grid as well. Energies in Eh, E_n = grid level n.

**M1, PBE, level 3 and 4 against level 5** (E5 with the old cutoff; the old-cutoff error of 3e-7 sits in E5, see M2):

| case | E5 | E3 - E5 | E4 - E5 | N - N0 at level 3 |
|---|---|---|---|---|
| H2O | -76.2720340487 | -1.45e-7 | -1.21e-7 | 5e-8 |
| HCl | -460.4609509812 | -6e-10 | +2.0e-8 | -2e-8 |
| H2S | -399.0830909857 | -8.2e-7 | +8.3e-8 | 1.3e-6 |
| Kr | -2753.0177961014 | -3.8e-7 | -3.2e-7 | -2e-10 |
| HBr | -2574.0529594950 | -3.1e-7 | -3.1e-7 | -1e-8 |
| ZnH2 | -1780.0136548698 | -3.3e-7 | -3.1e-7 | -2e-7 |

Per heavy atom the heavy cases (3e-7 to 4e-7) are no worse than H2S (8e-7) and well below 1e-5. The "clearly worse"
rule (more than 5 times the light value and above 1e-5) is not met: the three element classes stay as they are.

**M2, level 5, weight cutoff** (as it was: wt < 1e-15; off; divided by max(1, Z^3)):

| case | N - N0 old | N - N0 off | E old - E off | E z3 - E off | points old / off / z3 |
|---|---|---|---|---|---|
| Kr | -1.4e-8 | 1e-13 | +3.2e-7 | 0 (1e-13) | 284684 / 290800 / 289340 |
| HBr | -1.3e-8 | -7e-12 | +2.9e-7 | 0 | 497234 / 508900 / 502062 |
| ZnH2 | -8e-9 | 6e-11 | +1.5e-7 | 0 | 707672 / 727000 / 712650 |
| H2O | -1e-10 | -5e-11 | +2e-10 | n/a | 636894 / 654300 / - |

The old cutoff raises E by 1.5e-7 to 3.2e-7 Eh for the heavy cases (above the 1e-7 rule); the electron count is off by
1e-8 only. Dividing by Z^3 reproduces "off" to 1e-13 Eh and adds 0.5 to 1.5 % points for Kr to ZnH2. **Applied in
make_grid for Z > 18 only** (src/dft/grid.cpp); H-Ar keep the flat 1e-15, so their grids are those of main (the
sucrose point count pin in the `dft` test holds). Final code re-measured, PBE/def2-SVP level 5: Kr -2753.0177964259,
HBr -2574.0529597843, ZnH2 -1780.0136550240, equal to "off" to the last printed digit (HBr's H keeps 1e-15 and
that costs less than 1e-10 Eh); H2O -76.2720340487, HCl -460.4609509812, H2S -399.0830909857, point counts 636894 /
497175 / 708604, the same as on main. Hg at 4e-6 Eh as estimated in the issue was not run.

**M3, water SCAN/def2-SVP, level 5 angular rule (1454, unpruned), radial points per atom** (level 5 uses 150):

| radial | 150 (level 5) | 200 | 300 | 400 | 600 | 800 |
|---|---|---|---|---|---|---|
| E | -76.3273727418 | -76.3273506476 | -76.3273496451 | -76.3273499475 | -76.3273499545 | -76.3273499522 |

Angular, 400 radial points: 194 pts -76.3273276069, 302 -76.3273572003, 434 -76.3273518781, 1454 -76.3273499475.
r2SCAN control (150 / 400 / 800 radial): -76.3173382999 / -76.3173383036 / -76.3173383014.

SCAN converges to -76.32734995 (stable to 3e-9 from 400 points on). That is pyscf's finest grid (-76.3273498, 1.5e-7
Eh) and not DUSK level 5 (-76.3273727): level 5's 150 radial points are 2.3e-5 Eh from the converged value; ORCA's
-76.3273610 is the one in between and is 1.1e-5 from it. 200 radial points are enough for 7e-7 Eh. The earlier "levels
4 and 5 agree to 7e-7" only showed that the angular part is converged. r2SCAN does not care (4e-9 between 150 and 400).
The defaults stay as they are; `Options::grid_radial_points` (0 = from the level) requests more radial points, e.g.
200 to 300 for SCAN. The reference test's SCAN case stays reported, not asserted.

## Convergence robustness, issue 18 (2026-12-01, Linux, 2 threads)

**UHF saddle point (stretched water, O-H 2.0 A, 104.5 degrees, def2-SVP).** `Options::stability_check` does handle it.
All runs with `Convergence::tight()`:

| run | E / Eh | <S^2> | iterations | follows | lowest Hessian eigenvalue |
|---|---|---|---|---|---|
| DIIS (`second_order` Off), no check | -75.4994591425 | 0 | 15 | 0 | not computed |
| second order On, no check | -75.4994591425 | 0 | 6 | 0 | -0.6103 (the saddle of the issue) |
| Off / Auto / On, `stability_check` | -75.7208332340 | 1.834667 | 36 / 21 / 11 | 1 | +0.0208 |
| pyscf 2.15.1, UHF, `mf.stability()` followed until stable | -75.7208332340 | 1.834667 | | 1 | |

DUSK minus pyscf: below 1e-10 Eh for both the saddle (-75.4994591425) and the minimum. One follow is enough; the limit
of two follows per run (N2 at 2.2 A, `docs/HANDOVER.md` item 11) is not reached. The test "solver: stability analysis
takes UHF water at 2 A from the saddle to pyscf's minimum ..." pins the energy to 1e-7 Eh, <S^2>, one follow and a
positive eigenvalue, for DIIS and second order. The default (`stability_check` off) still stops on the saddle; that is
documented behaviour, the eigenvalue is reported only after a second-order run.

**Near-linear dependence (two H atoms 0.05 A apart).** With the standard sets it is not a convergence problem: H2 at
0.05 A in def2-SVP / def2-TZVP (smallest overlap eigenvalue 2e-4 / 1e-4), He2 in def2-SVP / TZVP (7e-4 / 1.5e-5),
cc-pVQZ (1.0e-7) and cc-pV6Z (2.6e-8) converge in 5 to 8 iterations to tight criteria, DIIS and second order, for
thresholds 1e-5 to 1e-11. DUSK - pyscf (same canonical threshold) for H2/cc-pVQZ: -3e-10 Eh. Dropped functions at
`linear_dependence` = 1e-7 (default): none for cc-pVQZ, 1 of 182 for cc-pV6Z; the energy depends on the threshold by
3e-7 Eh there (7.7496351 at 1e-5, 7.7496348 at 1e-7 and below).

The failing case is the test basis of `tests/test_hard.cpp` (primitives s, p, d, f, g with exponents 0.01 to 0.3 on both
centres; 92 functions, smallest eigenvalue 1.4e-11; the test only requires "no crash"):

| `linear_dependence` | functions kept | tight criteria, DIIS | default criteria, DIIS / second order |
|---|---|---|---|
| 1e-5 | 77 | converged, 12 it | converged 8 it / not in 100 |
| 1e-7 (default) | 90 | not in 100 it | converged 13-49 it / not in 100 |
| 1e-9, 1e-11 | 90, 92 | not in 100 it | not tried |

The energy is flat to 1e-8 Eh and the commutator is 1e-7 to 1e-8 when the run stops, but the density-change measures
(AO basis) are 4e-4 (rms) and 1e-2 (max): the retained directions with eigenvalues between 1e-7 and 1e-5 amplify
rounding noise by 1/sqrt(s) = 300 to 3000 in the AO density. So the energy and the commutator would be converged;
the two density criteria cannot be met, and the tight energy criterion (1e-9) is below the 2e-9 jitter. pyscf
(`_eigh_with_canonical_orth`, conv_tol 1e-9) has the same ill-conditioning: at 1e-5 it does not converge in 100 cycles,
at 1e-7 it takes 63; its energy there is 8.5214195767 against DUSK's 8.521418832 to 8.521418872 (7e-7 Eh apart, so
the energy of this case is only good to about 1e-6 Eh at that threshold).

Not changed: a higher default threshold (1e-5 fixes this case) moves the energy of cc-pV6Z by 3e-7 Eh and the diffuse
cases of `tests/test_hard.cpp`; judging the density change in the orthonormal basis (X^-1 dD X^-T) would remove the
AO-basis amplification but alters the iteration count of every run, so it needs its own measurement across the
suites. Practical advice: with a basis this dependent raise `linear_dependence` to 1e-5 or 1e-6.

## Linear-response products, issue #40 (2026-12-04)

`dusk::response_products` (include/dusk/response.hpp) against pyscf 2.15.1, `tests/test_response.cpp`, references
`tests/ref/response_pyscf.json` / `.inc` from `tools/gen_response_refs.py` (cluster head node). Water and the methyl
radical (UKS), def2-SVP; DUSK grid level 5, pyscf (150, 974) unpruned. Only invariant quantities are compared (no AO
order or MO phase enters). Tolerances fixed before the numbers were seen.

**J and K of a non-symmetric density** (X = S^-1 T S^-1 V S^-1, traces with Y = T S^-1 V; no SCF, no grid), relative
to pyscf's `get_jk(hermi=0)`, tolerance 1e-10 (RI 1e-9):

| builder | J | K | antisymmetric part of K (relative to the K trace) |
|---|---|---|---|
| Direct | 4.0e-15 | 1.8e-16 | 1.1e-17 |
| Stored | 4.0e-15 | 0 | 1.4e-17 |
| RI (def2-universal-jkfit) | 2.5e-15 | 1.1e-15 | 3.1e-18 |
| wB97X exchange (ax K + bx K_erfc vs pyscf hyb K + (alpha - hyb) K_lr) | | 1.2e-15 | |

The antisymmetric part is 0.24 % of the K trace of this X.

**TDA and RPA excitation energies** from the full A + B and A - B matrices built with one product per occupied-virtual
pair, against the full diagonalisation of pyscf's matrices (`tdscf` `get_ab`; pyscf's own Davidson agrees with it to
3e-13 Eh). Largest difference over the lowest 6 roots (8 for the methyl radical), Eh; tolerance 1e-7 (HF), 1e-5
(LDA, GGA, hybrids, RI), 3e-5 (meta-GGA):

| case | singlet TDA | singlet RPA | triplet TDA | triplet RPA |
|---|---|---|---|---|
| water HF | 2.8e-9 | 2.8e-9 | 2.3e-9 | 2.2e-9 |
| water SVWN5 | 8.4e-9 | 8.6e-9 | 9.5e-9 | 9.6e-9 |
| water PBE | 5.8e-9 | 5.8e-9 | 7.0e-9 | 7.1e-9 |
| water B3LYP | 4.4e-9 | 4.6e-9 | 5.3e-9 | 5.3e-9 |
| water CAM-B3LYP | 1.3e-9 | 1.3e-9 | 1.5e-9 | 1.5e-9 |
| water wB97X | 8.7e-8 | 7.6e-8 | 2.0e-7 | 2.5e-7 |
| water TPSS | 2.9e-8 | 2.9e-8 | 3.6e-8 | 4.2e-8 |
| water r2SCAN | 8.1e-7 | 7.8e-7 | 3.2e-6 | 4.0e-6 |
| water B3LYP, RI-JK | 4.4e-9 | 4.5e-9 | 5.3e-9 | 5.2e-9 |
| methyl UHF | 7.1e-10 | 7.2e-10 | | |
| methyl UKS PBE | 1.9e-8 | 1.9e-8 | | |
| methyl UKS B3LYP | 1.4e-8 | 1.4e-8 | | |
| methyl UKS wB97X | 2.5e-7 | 2.7e-7 | | |
| methyl UKS TPSS | 5.1e-7 | 5.6e-7 | | |

(UKS: the unrestricted spectrum, in the singlet columns.) The asymmetry of the assembled A + B and A - B, a measure
of the finite-difference meta-GGA kernel, is 4e-10 (TPSS) and 4e-9 (r2SCAN) of the largest element, 1e-16 for the
analytic kernels. wB97X is grid-limited: pyscf's own lowest six singlet TDA energies move by 9.0e-8 Eh from (150, 974) to
(250, 1454) (B3LYP: 8.9e-10), the size of the DUSK - pyscf difference. r2SCAN's larger difference is the grid: its energy is the least grid-converged functional of this
table ("What the comparison found" above).

Found on the way: **pyscf's `get_ab` takes exact four-index integrals even for a density-fitted `mf`** (6e-6 in a
column of A for B3LYP / def2-universal-jkfit, against its own `gen_response`, which is density-fitted and is what its
Davidson solver uses). The first version of the RI reference was therefore a mix (DF ground state, exact response)
and differed from DUSK by 1.3e-5 Eh; the generator now builds the RI A and B from `gen_response` (checked against
`get_ab` to 1e-9 on the exact HF and B3LYP cases), and the difference is 4e-9 Eh.

Independent of pyscf: the products equal the central difference (h = 1e-4) of DUSK's own Fock matrix to 1.3e-9
relative (HF, PBE, B3LYP, wB97X, TPSS; singlet, triplet, unrestricted on the methyl radical); Singlet / Triplet agree
with `Unrestricted` on (X, X) / (X, -X) to 1e-10 (meta-GGA 1e-7, tolerances); the meta-GGA step error, estimated
against twice the step, is 1.3e-9 (TPSS) and 1.4e-9 (r2SCAN) of the product.
