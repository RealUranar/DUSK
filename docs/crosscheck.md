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
   (3e-8 Eh from pyscf, 1.5e-7 Eh from ORCA). 2026-12-04 (section "SCAN on converged grids" below): pyscf's
   (400, 1454) was itself 1.4e-7 Eh above its (1000, 1454) value; on (1000, 1454) and (600, 5810) pyscf and DUSK with 400 radial points
   agree to 1e-8 and 5e-8 Eh; the libxc versions (6.2.2 / 7.1.2) agree. Now asserted with 400 radial points.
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

## Grid for heavy elements, rows 5 and 6 (2026-12-04, HANDOVER open work 12)

Windows, DUSK on BITE f3438fc, PBE, tight convergence, restricted closed shells. All-electron cases beyond Kr use
pyscf's dyall-v2z (uncontracted, used non-relativistically: grid tests only) for the heavy atom and def2-SVP for H, C,
O, Cl; ECP cases def2-SVP with its ECP. Basis file, geometries and pyscf references: `tools/heavy_grid_refs.py`
(pyscf runs in `/home/lukas/agent-work/dusk/2026-12-04_heavy-grid/` on the head node). The variations (radial count,
angular order, pruning, weight cutoff) were temporary switches, not in the code. Energies in Eh.

**Correctness first.** DUSK on grid level 5 with 400 radial points against pyscf 2.15.1 on (400, 1454), no pruning,
`small_rho_cutoff` 0, weight cutoff 1e-300: water 2.7e-9, CO 3.6e-9; all-electron Hg 0, Pd 0, AgH 1.5e-10, HI 7e-11,
HgH2 1e-10, CH3I 2.7e-10 (Hg: -18412.7182176697), Fe(CO)5 1.8e-8 (pyscf's grid electron count is 3.5e-8 above 96
there); ECP AgH 0, HI -1.5e-9, HgH2 0, CH3I 1.7e-9. Heavy all-electron DFT
is right to 3e-10 Eh (Fe(CO)5 2e-8) once both grids are converged. Note for pyscf users: pyscf's `grids.cutoff` defaults to a flat
1e-15 as DUSK's did (W1 below: 1e-6 to 1e-5 Eh for heavy all-electron atoms in DUSK; not measured in pyscf).

**R1, radial error of a spherical atom, E(n radial points) - E(converged)** (the angular rule integrates a closed-shell
atom exactly, so this is the radial error alone; converged = 600 points, level 5, no weight cutoff where it mattered):

| atom (Z) | 50 | 70 | 90 | 110 | 130 | 150 |
|---|---|---|---|---|---|---|
| Ne (10) | +4.8e-8 | -5e-10 | 0 | 0 | 0 | 0 |
| Mg (12) | +4.7e-8 | +1.5e-8 | -2e-10 | 0 | | |
| Ar (18) | -4.1e-6 | -3.5e-9 | +5e-10 | 0 | 0 | 0 |
| Ca (20) | -2.9e-5 | -2e-10 | -1.5e-9 | 0 | | |
| Zn (30) | +2.1e-5 | -6.9e-7 | +3.1e-8 | +3e-10 | 0 | 0 |
| Kr (36) | +1.5e-5 | +2.1e-6 | -5.7e-8 | -2e-9 | 0 | 0 |
| Sr (38) | +6.6e-4 | -1.1e-5 | +2.4e-7 | -4e-10 | 0 | 0 |
| Pd (46) | | -1.0e-5 | -4.1e-7 | +2.7e-9 | -1.1e-8 | -3.2e-9 |
| Cd (48) | -2.4e-4 | -9.0e-6 | -2.8e-7 | +6.8e-8 | -3e-10 | 0 |
| Xe (54) | -2.9e-4 | +1.6e-5 | +2.7e-7 | +1.5e-7 | -4.9e-8 | -2.0e-8 |
| Ba (56) | +5.7e-4 | +2.6e-5 | -9.5e-6 | -8.7e-7 | +1e-9 | -6e-9 |
| Yb (70) | -2.8e-4 | -8.3e-5 | +6.3e-6 | +2.6e-7 | -1.0e-7 | 0 |
| Hg (80) | +1.1e-3 | -1.6e-5 | +3.7e-6 | +3.3e-7 | -2.0e-7 | -1.6e-9 |
| Rn (86) | -2.5e-4 | +8.0e-5 | +7.9e-7 | +4.7e-7 | -2.8e-7 | -8.5e-9 |

All rows from Na on had 50 / 70 / 90 / 130 / 200 radial points on levels 1 to 5. For comparison, the whole-grid error
per atom of the light molecules (E_n - E_ref divided by the atom count, worst of water and CO) is 4.4e-5 / 2.6e-6 /
3.4e-7 / 1.3e-7 on levels 1 to 4. K-Kr stays inside that (2.9e-5 / 2.1e-6 / 5.7e-8 / 0); Rb-Xe did not (6.6e-4 at
level 1, 1.6e-5 at level 2, 4.1e-7 at level 3) and Cs-Rn was far off (1.1e-3, 8.3e-5, 9.5e-6, 2.8e-7 on levels 1 to
4). **Changed:** `make_grid` has six rows; Rb-Xe get 70 / 90 / 110 / 130 / 200 radial points, Cs-Rn 90 / 110 / 130 /
150 / 200 (H-Kr unchanged). Worst atom of the table per level after the change: Rb-Xe 1.6e-5 / 4.1e-7 / 1.5e-7 /
4.9e-8, Cs-Rn 9.5e-6 / 8.7e-7 / 2.8e-7 / 8.5e-9, each below the light per-atom value of its level. Level 5 (200
points) was already within 3e-9 for every atom of the table. The extra cost is in the radial count of these atoms only
(1.15 to 1.8 times their radial points on levels 1 to 4; Rb-Xe level 4 unchanged). Mura-Knowles errors change sign from count to count, so the table
was chosen from the measured counts only; one or two elements per block were measured, not every element.

Molecules, all-electron (E_n - E_ref, ref = level 5 with 400 radial points or level 5 without weight cutoff), old ->
new table:

| case | level 1 | level 2 | level 3 | level 4 |
|---|---|---|---|---|
| HgH2 | +1.05e-3 -> -7.3e-5 | -1.7e-5 -> -4.4e-6 | +3.1e-6 -> -8.4e-7 | -1.9e-7 -> +1.1e-8 |
| AgH | | | -7.0e-7 -> -2.6e-7 | -1.4e-9 (same) |
| HI | | | +4e-11 -> -9.7e-8 | -3.9e-8 (same) |
| CH3I | | | +1.43e-6 -> +1.30e-6 | +2.9e-7 (same) |
| HgH2, ECP | | | -6.2e-7 -> -6.7e-7 | +1.7e-8 -> +1.5e-8 |

**A1, angular error: not specific to heavy atoms, not changed.** Molecules whose level 3 and 4 errors are angular
(the same with 200 radial points and the same unpruned):

| case | level 3 | level 4 | heavy atom one Lebedev step up (L3 / L4) | all atoms one step up (L3 / L4) |
|---|---|---|---|---|
| Fe(CO)5 | -1.4e-6 | -5.6e-6 | -5.4e-7 / -1.6e-6 | -5.6e-6 / +3e-9 |
| [PdCl4]2- | -3.1e-5 | -7.5e-6 | -5.7e-5 / -1.2e-6 | |
| [PdCl4]2-, ECP | -3.2e-5 | -7.3e-6 | -5.8e-5 / -1.7e-6 | -8.2e-6 / +3.3e-7 |
| [PtCl4]2- | -2.8e-5 | -8.1e-6 | -5.1e-5 / -3.7e-6 | |
| CCl4 (no heavy atom) | +3.9e-5 | +1.2e-5 | | +1.1e-5 / - |
| Cl2 | +1.1e-6 | -1.6e-6 | | |

CCl4, made of C and Cl only, has the same 1e-5 Eh per molecule on levels 3 and 4 as the Pd and Pt complexes, ECP or
all-electron alike: the angular error of levels 3 and 4 is that of compact molecules with Na-Ar and heavier atoms
(the largest rules of levels 3 and 4 have 302 and 434 points), not of the heavy core. One more Lebedev step for the heavy atom alone helps on
level 4 (four of four cases) and makes level 3 worse in three of four (it removes a cancellation with the Cl and C
errors). So no row-dependent angular order was added. Open: a per-row angular order from Na on (levels 3 and 4), which
would also move the Na-Ar results; the Lebedev ladder has nothing between 434 and 1454 points.

**W1, weight cutoff, level 5** (E with the cutoff - E without any): flat 1e-15 costs Hg +9.0e-6, HgH2 +9.0e-6, AgH
+1.0e-6, Pd +9.5e-7 (the 4e-6 Eh estimated for Hg in HANDOVER item 12 is 9e-6 measured); the Z^3 cutoff of #16 leaves
at most 1e-10 for all of them. For Na-Ar the flat cutoff still cost: Ar +1.8e-8 (+8.8e-8 with 600 radial points),
CCl4 +5.7e-8, [PdCl4]2- (ECP) +5.8e-8 (+2.4e-7 with 400 radial points), [PtCl4]2- +5.8e-8; Ne at 600 points +7.8e-9.
**Changed:** the Z^3 division now starts after Ne (Z > 10, was Z > 18); [PtCl4]2- with it is 2e-10 from no cutoff.
H-Ne keep the flat 1e-15. Electron count and E_xc of the converged level-5 PBE density, the grid rebuilt with each
cutoff (temporary switch, 2026-12-04 review): Hg flat N - 80 = -1.7e-7, E_xc +8.97e-6 Eh; with Z^3 N - 80 = -2.2e-12
(no cutoff -2.4e-12) and E_xc equal to no cutoff to 1e-15 Eh. Pd flat N - 46 = -3.1e-8, E_xc +9.5e-7; Z^3 3e-13 and
equal to no cutoff. One atom on level 5 has 284684 points with the flat cutoff, 290800 with none and 288668 (Ar),
289340 (Kr), 289346 (Xe, Hg) with Z^3 (test "dft: weight cutoff is divided by Z^3 beyond Ne only"). pyscf's grid
electron count for Hg with no cutoff is 80 + 4e-14.

**Effect on the existing tests.** Every DFT SCF of the test suite (all suites but cc and mpn, fast and slow, 520 SCF
runs) logged with the old and the new grid (temporary log, not in the code): the 462 runs of molecules made of H-Ne only
are bit-identical; of the 58 others 30 moved. HI with ECP: +4.7e-7 Eh on level 3 (seven runs, e.g. -298.2789989845 ->
-298.2789985137) and +2.2e-7 on level 2 (five runs); I2 with ECP level 3 -595.3876388398 -> -595.3876383863 (+4.5e-7);
Ar and Ar2 (VV10, wB97X-V, B97M-V) on level 5 -1.6e-8 to -5.5e-8 (e.g. B97M-V Ar2 -1054.7959011263 -> -1054.7959011810),
on level 4 below 1.3e-9; H2S PBE level 5 -1.1e-8 (-399.0832484863 -> -399.0832484975). Unchanged: every level 4 and 5
iodine and Yb case, H2S on levels 2 and 3 (to 1e-10). All 287 test cases pass with both grids (17433 assertions), the
fast set on the final build 269 of 269, so every moved energy stays within its unchanged tolerance.

## SCAN on converged grids (2026-12-04, HANDOVER open work 10)

Water/def2-SVP (`tests/ref/geom/water.xyz`), SCAN = `mgga_x_scan,mgga_c_scan`, tight convergence, Eh:

| program, grid | E |
|---|---|
| DUSK level 4 / 5 (150 radial points) | -76.3273734041 / -76.3273727418 |
| DUSK level 5, 400 / 1000 radial points | -76.3273499475 / -76.3273499505 |
| pyscf level 9 (pruned) | -76.3273501371 |
| pyscf (400, 1454) / (600, 1454) / (1000, 1454) | -76.3273498095 / -76.3273499539 / -76.3273499574 |
| pyscf (600, 5810) | -76.3273498941 |
| ORCA 6.1.1, AngularGrid 7, IntAcc 8 (2026-11-29) | -76.3273610 |

The converged value is -76.32734990 +- 1e-7 (radial converged to 4e-9 from 600 points in pyscf and from 400 in DUSK;
1454 -> 5810 angular moves pyscf by 6e-8). DUSK with 400 radial points is 1e-8 from pyscf (1000, 1454) and 5e-8 from
pyscf (600, 5810). So no program is wrong, each grid has too few radial points for SCAN: DUSK's level 5 is 2.3e-5 Eh
below the converged value, ORCA's fine grid 1.1e-5 Eh below, pyscf's (400, 1454) (the "pyscf finest grid" of
2026-11-29) 1.4e-7 Eh above its (1000, 1454) value. The cause is SCAN itself: its switching function of
alpha = (tau - tau_W) / tau_unif is infinitely differentiable but non-analytic at alpha = 1 and changes steeply near
it (Bartok and Yates, J. Chem. Phys. 150, 161101 (2019), the reason for rSCAN), so the integrand has radial
structure that 150 points do not resolve; r2SCAN regularises it and converges by 150 points (4e-9).

Checked and ruled out: the libxc version. DUSK builds libxc 6.2.2, pyscf 2.15.1 has 7.1.2; SCAN (x + c) evaluated by
both on 400 points (rho 1e-14 to 1e3, s 0.05 to 3, alpha 0.1 to 2.1) differs by at most 1.3e-9 relative in e_xc, all
of it at rho < 1e-10, |delta(rho e_xc)| <= 1.8e-12. DUSK's libxc 6.2.2 uses dens_threshold 1e-15 for both SCAN parts (tau and sigma
thresholds 1e-20); the point comparison covers 7.1.2's thresholds down to rho = 1e-14, and pyscf's `small_rho_cutoff`
was 0 in every run.

The test "slow-reference: SCAN water/def2-SVP with 400 radial points against pyscf's converged grid" asserts DUSK
against pyscf (600, 5810) to 5e-7 Eh (set before that pyscf value was computed); the level 5 case of
`pyscf_orca.json` stays reported only. Defaults unchanged: use `grid_radial_points` 300 to 400 for SCAN.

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
suites. Practical advice: with a basis this dependent raise `linear_dependence` to 1e-5 or 1e-6. (Superseded by the
update below: the orthonormal measure is in, and 1e-6 alone did not help this basis under the AO measure.)

### Update 2026-12-04 (Windows, clang-cl, MKL, HANDOVER open work 6)

**Near-linear dependence.** The orthonormal-basis density change (X^T S dD S X) is now used, but only when the smallest
kept eigenvalue is below 1e-6 (`Result::near_linear_dependence`), so the iteration count of every other run is
unchanged (bound raised to 1e-4 on 2026-12-05, see "Amended" below). The two-centre s-g basis, `Convergence::tight()` unless noted (before the change, measured the same day:
core guess / Auto at 1e-7 and 1e-10 tight, and at 1e-7 with the default criteria, did not converge in 100 iterations,
the density change stuck at 3e-4 rms, 8e-3 max; with the change the test fails the same way when the AO measure is
forced back):

| threshold | guess, solver | iterations, E / Eh |
|---|---|---|
| 1e-7 (90 of 92 kept, s_kept 1.5e-7) | core, Auto (DIIS) | 8, 8.5214188759 |
| 1e-7 | SAD, Auto (DIIS) | 8, 8.5214188946 |
| 1e-11 (all 92 kept, s_kept 1.4e-11) | core / SAD, Auto | 8 / 8, 8.5214188856 / 8.5214188996 |
| 1e-7 | core, `second_order` On | 9, 8.5214188549 |
| 1e-7 / 1e-11 | SAD / core, On | not in 100 (commutator 2e-7 to 4e-7 against 1e-7) |
| 1e-7, 1e-11 | SAD and core, On, default criteria | 4 to 5 |

The energies of one threshold scatter by 4e-8 Eh between guesses and solvers: that is the rounding noise of a full Fock
build with an AO density whose elements are of order 1/s_kept (dE jumps of 1e-8 to 6e-8 Eh at every full rebuild, the
commutator 1e-7 to 4e-7, under `integral_threshold` 1e-14 and 1e-20 alike, with and without incremental builds). DIIS
converges between full rebuilds; the second-order solver builds in full every step and cannot pass the tight
commutator 1e-7 from every start. Not fixed: that floor (it would need the Fock build in the orthonormal basis or
extended precision). pyscf's 8.5214195767 at 1e-7 (above) is 7e-7 Eh from these, beyond DUSK's own scatter; not
pursued, the case is a stress test with no physical reference.

*Amended 2026-12-05 (review).* (1) The switch to the orthonormal measure was tied to the warning flag (s_kept < 1e-6),
so threshold 1e-6 on this basis (84 of 92 kept, s_kept 1.447e-6) still failed: core and SAD guess, tight, 100
iterations, energy, commutator and gradient converged, RMS density change stuck at 8e-6, largest at 2.6e-4. The measure
now switches at s_kept < 1e-4, independently of the warning (`Result::near_linear_dependence` still means s_kept < 1e-6).
The test loops over 1e-7, 1e-6 and 1e-11 now: 8 iterations each, at 1e-6 8.5548775051 (core) and 8.5548775092 (SAD).
(2) The 5e-8 Eh above is DUSK's own scatter, not its accuracy. pyscf 2.15.1, same basis and canonical threshold
(`tools/gen_lindep_refs.py dup`: DIIS, then newton), against DUSK:

| threshold | nmo, s_kept | pyscf (newton) E / Eh, final gradient | DUSK E / Eh (core / SAD) | DUSK - pyscf / Eh |
|---|---|---|---|---|
| 1e-5 | 77, 1.5e-5 | 8.5841598494, 1.4e-8 | 8.5841598494 (core, 8 iterations) | -3.9e-12 |
| 1e-6 | 84, 1.4e-6 | 8.5548779645, 1.0e-7 | 8.5548775051 / 8.5548775092 | -4.6e-7 |
| 1e-7 | 90, 1.5e-7 | 8.5214199663, 7.5e-7 | 8.5214188759 / 8.5214188946 | -1.1e-6 |

pyscf's DIIS converges at none of the three (conv_tol 1e-12) and its newton only at 1e-5 (gradient 1.4e-8, conv_tol_grad
1e-8 not met); its energies scatter by 2e-7 between runs at 1e-7 (the review's 8.5214198969 to 8.5214201440). DUSK is
lower at 1e-6 and 1e-7, but which of the two is nearer the exact minimum in that space is not decided: two programs
agree only to about 1e-6 Eh at s_kept = 1.5e-7, 5e-7 at 1.4e-6, and to 4e-12 at 1.5e-5. The 1e-5 value is the
independent check in the test (`tests/ref/lindep_dup_pyscf.inc`, tolerance 1e-8 Eh, set before the run).

Diffuse sets of ordinary molecules against pyscf with the same canonical orthogonalisation (`tests/test_lindep.cpp`,
`tools/gen_lindep_refs.py`; pyscf `remove_linear_dep_(threshold, lindep=1)`, conv_tol 1e-12; tolerance 1e-8 Eh set
before the numbers were seen):

| case | nbf | smallest eigenvalue | threshold | nmo | DUSK - pyscf / Eh | iterations |
|---|---|---|---|---|---|---|
| ethylene def2-QZVPPD | 258 | 2.3e-7 | 1e-7 | 258 | 2.7e-11 | 10 |
| ethylene def2-QZVPPD | 258 | 2.3e-7 | 1e-6 | 257 | 7.7e-12 | 10 |
| benzene aug-cc-pVTZ | 414 | 3.4e-7 | 1e-7 | 414 | 2.1e-11 | 10 |
| benzene aug-cc-pVTZ | 414 | 3.4e-7 | 1e-6 | 412 | -3.7e-11 | 11 |
| benzene def2-QZVPPD | 576 | 1.9e-9 | 1e-7 | 574 | -1.6e-11 | 10 |

Ethylene converged before the change as well (at 1e-7: 11 iterations with the AO measure, same energy to 2e-12 Eh;
benzene was not run with the old measure). The failure needs kept eigenvalues whose directions carry noise the
occupied orbitals do not damp, as in the s-g test basis. Benzene runs with `JKMethod::Direct` (Auto would store and
spill 30 GB to the working directory); the three take about 5 min on 32 threads, hence the slow label.
The basis files are converted from pyscf's library (Gaussian94 format, general contractions split into one shell per
coefficient column: the same function space; the literature references and pyscf's Apache-2.0 attribution are in their
headers), and both programs read these files, so they see the same overlap spectrum. Since 2026-12-05 every case runs
with `JKMethod::Direct`: Auto stored 4.4 GB in memory for ethylene, too much for the 7 GB CI runners.

**UHF instability following.** `stability_check` (at most two follows per run) against pyscf's `mf.stability()` loop
(`tools/pyscf_stability_refs.py`, 8 starts each), `Convergence::tight()`, def2-SVP:

| case | pyscf lowest | DUSK Off / Auto / On (follows) | DUSK - pyscf / Eh |
|---|---|---|---|
| water, O-H 2.0 A | -75.7208332340 | 1 / 1 / 1 | < 1e-10 (test since 2026-12-01) |
| N2 at 2.2 A | -108.6643743014 | Off: 2 follows, then a third saddle (-0.49) reported, -108.4645005764; a second `run()` -108.5453106422 (a pyscf minimum, +0.119 Eh); Auto: 1, lowest | Auto -5e-11 |
| O2 singlet (Ms = 0), 1.208 A | -149.4637690877 (<S^2> 1.01523) | 2 / 1 / 1 | -1.2e-11 for all three |

O2 was the bug: DIIS from the closed-shell saddle (-149.4049443674, lowest eigenvalue -0.223) followed once to
-149.4616539674 (<S^2> 1.01872), a second saddle (pyscf: unstable), where the analysis converged on the zero mode of the
rotation about the bond (Ritz value -3.7e-7, residual 5.4e-4 under the old acceptance 1e-3) and called it a minimum.
With the residual 1e-5 the same Davidson goes on to -0.0729, follows by 0.4 (-149.4630683218) and ends on pyscf's
minimum. Ten start vectors at the old residual found it as well; the residual was taken because it does not depend on
how many symmetry-related modes there are. Costs: 13 to 16 response builds per analysis instead of 7 to 12 on O2
(water RHF at its minimum: 12). At minima the cost rises too; the review counted response builds of this branch
against main 4ccd8a4: water 8 to 12, alanine 25 to 30, CH3 9 to 19. The N2 DIIS path is unchanged by this (the follow limit, `docs/conventions.md`).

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

## Correctness sweep of 2026-12-04 (`bench/results/2026-12-04_sweep/`)

Six areas, run through the new command-line driver `dusk_cli` against pyscf 2.15.1 and ORCA 6.1.1, each with a tolerance
table written before any number was computed, every miss re-checked by two independent agents. About 880 external
comparisons (HF 67 cases / 1198 values, DFT 168, correlated 342, densities 134, gradients 192, fields/charges/stability/D4
and the rest 125); the driver's own check (`tools/check_dusk_cli.py`) adds 783.

One DUSK bug: AutoAux gave a higher auxiliary angular momentum than the paper, ORCA and pyscf (H2O cc-pVDZ: a g shell on
O, DF-CCSD 8.5e-5 Eh off); fixed the same day (`src/integrals/autoaux.cpp`, test "jk: AutoAux against pyscf, shell by
shell"). Everything else agreed within its tolerance or was traced to the other side:
- XeF2 def2-TZVP: pyscf 2.15.1 is 1.6e-6 Eh off DUSK and ORCA (which agree to 2.4e-8). pyscf's analytic ECP integrals
  (libcint ECPscalar) are inaccurate in the F-F block; an independent quadrature of the Xe ECP matrix reproduces DUSK.
- HSE06 analytic gradient vs finite differences (1.4e-5 Eh/bohr at grid 5): libxc's wPBEh exchange energy has about 130
  small jumps at reduced gradients s = 0.007..0.02, so the energy is not smooth there; DUSK's gradient equals pyscf's to
  1.1e-8, and pyscf's own finite difference shows the same offset.
- DFT torque at grid levels 1-2 (up to 9e-5 Eh): the energy on a fixed-orientation Lebedev grid is not rotationally
  invariant; the gradient matches the rotational derivative of DUSK's grid energy.
- SCAN at the default grid level 3 is 4.4e-4 Eh from its converged value on water (grid assessment, not a bug; see the
  grid section above for the radial counts SCAN needs).
Typical agreement: HF/ECP energies 1e-11 to 3e-9 Eh, RI 3e-9 (same fitting basis), DFT at converged grids 2.5e-8
(SCAN/HSE06/LC-wPBE up to 6.6e-7), MP2/CCSD/(T)/DF variants 1e-10, MP3/MP4 vs ORCA 2e-8, dipoles and Mulliken charges
of SCF and correlated densities 1e-9, analytic gradients vs pyscf 3.4e-9 Eh/bohr, the disk/streamed post-HF paths at
memory_mb 200 and 50 equal to in-memory to 1e-10. Not covered (no driver key or no reference): Cartesian basis
functions, D3 (did not exist), ROHF-based correlation, gradients with fields or point charges, local-correlation
densities, EEQ charges directly.
## Excited states, issue #41 (2026-12-04)

`dusk::tddft` (include/dusk/tddft.hpp) against pyscf 2.15.1 `tdscf`, `tests/test_tddft.cpp`, references
`tests/ref/tddft_pyscf.json` / `.inc` from `tools/gen_tddft_refs.py` (cluster head node; molecules, grid and SCF
settings of `gen_response_refs.py`: water and the methyl radical, def2-SVP, DUSK grid level 5, pyscf (150, 974)
unpruned). pyscf side: full diagonalisation of `get_ab` (checked against pyscf's Davidson and
`oscillator_strength(gauge="length")` on non-degenerate roots). Oscillator strengths are compared as sums over
degenerate groups (|dw| < 1e-6 Eh; the methyl radical has them). Tolerances fixed before the numbers were seen:
energies 1e-7 Eh, strengths 1e-6, Davidson vs dense 1e-8 Eh, tr(P S) 1e-10, relaxed dipole 1e-5 au.

| case (lowest 6 roots, methyl 8) | TDA singlet | TDA triplet | RPA singlet | RPA triplet | largest df |
|---|---|---|---|---|---|
| water HF (CIS, TDHF; dense) | 2.8e-9 | 2.3e-9 | 2.8e-9 | 2.2e-9 | 4.7e-9 |
| water PBE (Davidson) | 5.8e-9 | 7.0e-9 | 5.8e-9 | 7.1e-9 | 4.4e-9 |
| water B3LYP (Davidson) | 4.4e-9 | 5.3e-9 | 4.6e-9 | 5.3e-9 | 6.9e-9 |
| methyl UHF (Davidson) | 7.1e-10 | | 7.2e-10 | | 4.8e-10 |
| methyl UKS PBE (Davidson) | 1.9e-8 | | 1.9e-8 | | 3.4e-8 |
| water TPSS (Davidson) | 2.9e-8 | 3.6e-8 | 2.9e-8 | 4.2e-8 | 2.6e-8 |
| water wB97X (Davidson; not tested) | 8.7e-8 | 2.0e-7 | 7.6e-8 | 2.5e-7 | 4.3e-7 |
| water r2SCAN (Davidson; not tested) | 8.1e-7 | 3.2e-6 | 7.8e-7 | 4.0e-6 | 8.0e-7 |

TPSS, wB97X and r2SCAN were added after the review of 2026-12-05. wB97X and r2SCAN exceed the 1e-7 Eh tolerance by the
same amounts as their response products (issue #40 table above: grid-limited), so they are in the reference file but
not in the test.

These equal the differences of the dense matrices built from the products (issue #40 section above): the solver adds
nothing measurable. Davidson against dense on the same SCF (HF, PBE, UKS PBE; TDA and RPA, singlet and triplet):
energies within 2.0e-13 Eh, strengths within 3.5e-9; Davidson takes 36 to 188 products where dense takes 95 to 440.

**Relaxed difference density** against the Richardson-extrapolated central difference (h = 1e-3, 5e-4 au) of the
excitation energy in a field F_z: sum_s tr(P_s z) = dw/dF_z (water; water cation for the unrestricted cases).

| case | relaxed | unrelaxed | finite field | relaxed - FD |
|---|---|---|---|---|
| CIS root 1 | -1.11116 | -1.39224 | -1.11116 | 1.7e-9 |
| TDHF singlet root 2 | -0.943025 | -1.16817 | -0.943025 | 2.9e-10 |
| TDHF triplet root 1 | -1.08408 | -1.32323 | -1.08408 | 2.1e-9 |
| PBE RPA singlet root 1 | -1.08197 | -1.41366 | -1.08197 | 9.7e-9 |
| PBE TDA triplet root 1 | -1.05559 | -1.36320 | -1.05559 | 8.9e-9 |
| B3LYP RPA singlet root 1 | -1.07644 | -1.41366 | -1.07644 | 1.2e-9 |
| cation UHF TDA root 1 | -0.183198 | -0.239783 | -0.183198 | 2.6e-9 |
| cation UKS PBE RPA root 2 | 0.203873 | 0.320692 | 0.203873 | 3.9e-9 |
| TPSS TDA singlet root 1 | -1.07955 | -1.41439 | -1.07955 | 5.6e-9 |
| r2SCAN RPA singlet root 1 | -1.16379 | -1.37362 | -1.16379 | 5.6e-7 |
| wB97X RPA singlet root 1 (slow) | -1.10199 | -1.39666 | -1.10199 | 5.0e-10 |
| cation UKS B3LYP RPA root 1 (slow) | -0.179822 | -0.241049 | -0.179822 | 1.3e-8 |

Meta-GGA (review of 2026-12-05): with the relaxed products at the default kernel step 1e-4 / max|dD| the r2SCAN dipole
was 3.1e-5 au off (TPSS 3e-7). A scan of the steps (dusk_cli, water def2-SVP, grid 3, TDA root 1, against a
Richardson field derivative from F = 5e-4, 2.5e-4) showed the error in the first-order kernel, not in the third
derivative: kernel step 3e-4 / 1e-4 / 3e-5 / 1e-5 / 1e-6 gave 2.8e-4 / 3.1e-5 / 3e-6 / 7.7e-7 / 4.4e-7 au (O(h^2) down
to a floor), while the third-derivative step 1e-4 to 3e-4 (with or without Richardson) moved the dipole by < 1e-6 au.
The relaxed products now use 1e-5; w moves by 2e-9 Eh. Remaining r2SCAN difference: 4e-7 au (TDA restricted, RPA
unrestricted alike), not investigated further.

`z_vector` alone: the static polarisability d<z>/dF from the Z-vector equals the finite field of the SCF dipole within
1.5e-8 (HF), 2.9e-8 (B3LYP) and 1.4e-8 au (UKS PBE).

**Against NoSpherA2's `ref_water_relaxed.txt`** (issue #41 acceptance; NoSpherA2 commit d16ca416,
`tests/tddft_occ/tddft_relaxed_reference.py`, rerun on the cluster as `tools/gen_tddft_relaxed_refs.py`: it reproduced
the file to 2e-10, `tests/ref/tddft_relaxed_pyscf.inc`): pyscf five-point finite field of w (h = 1e-3 au, DFT grid
level 9) for the first singlet of water, against DUSK's relaxed difference dipole on grid level 5. Tolerances fixed
before the numbers were seen: HF w 1.8e-7 Eh, dipoles 1e-6 au; DFT w 1e-6 Eh, dipoles 1e-5 au.

| case | \|dw\| (Eh) | relaxed - FD (au) | unrelaxed - pyscf (au) |
|---|---|---|---|
| HF TDA (CIS) | 2.2e-9 | 1.6e-8 | 6.4e-9 |
| HF RPA (TDHF) | 2.2e-9 | 1.6e-8 | 6.4e-9 |
| PBE TDA | 1.4e-9 | 1.6e-8 | 7.0e-10 |
| PBE RPA | 1.4e-9 | 1.6e-8 | 7.1e-10 |
| PBE0 TDA | 1.8e-8 | 2.4e-7 | 1.1e-8 |
| PBE0 RPA | 1.8e-8 | 2.4e-7 | 1.1e-8 |

The PBE0 rows are an order of magnitude further off than PBE in both w and the dipole, still 40 times inside the
tolerance; not investigated (the grids differ: pyscf level 9 is pruned, DUSK level 5 is not; DUSK's own finite-field
check of B3LYP above agrees to 1.2e-9, so the relaxed density itself is not the suspect).

Not compared: the CAM-B3LYP / wB97X / TPSS / r2SCAN TDDFT cases of NoSpherA2's `tests/tddft_occ` (their energies
against pyscf on DUSK's own grid pair are in the first table of this section).

## Gradients with a field and point charges (2026-12-04, HANDOVER open work 8)

pyscf 2.15.1 on the head node (`tools/gen_pyscf_external_gradient_refs.py`, rows in
`tests/ref/pyscf_external_gradients.inc`): point charges with `qmmm.mm_charge` (nuclear gradient from qmmm's gradient
class, charge gradient `grad_hcore_mm + grad_nuc_mm`), the field as hcore + F . r and energy_nuc - F . sum Z R, its
gradient through `get_hcore` (bra derivative of the dipole integrals: `int1e_irp[c][b]` transposed, the layout found
and re-checked against central differences of `int1e_r` to 4e-9) and `grad_nuc`. Each pyscf row agrees with pyscf's
own five-point finite differences to 1.5e-10 Eh/bohr. DUSK against them (def2-SVP, Eh/bohr; tolerance 1e-7 fixed
before the runs):

| case | atoms | charges | DUSK vs its finite differences (atoms / charges) |
|---|---|---|---|
| water RHF, field | 3.8e-10 | - | 6.4e-11 |
| water RHF, 3 charges | 3.6e-10 | 2.3e-11 | 1.6e-10 / 7.6e-12 |
| CH3 UHF, field + charges | 1.8e-10 | 1.2e-11 | 6.2e-12 / 2.1e-11 |
| HI RHF with ECP, field + charges | 1.6e-10 | 2.9e-11 | 2.8e-10 / 7.7e-11 |
| water PBE / B3LYP grid 1, RI-JK RHF, CH3 RI-J UKS PBE, HI PBE ECP (field + charges) | no pyscf run | | <= 3.9e-10 / <= 3.9e-10 |

## MP2 on an ROHF reference (2026-12-05)

The 2026-12-04 sweep found `mp2` refusing ROHF. Which definition the reference programs use, read from their source and
output: pyscf 2.15.1 `mp.MP2` on an ROHF object dispatches to `pyscf.mp.romp2.ROMP2` (DF: `dfromp2.DFROMP2`), the
semicanonical ROHF-MP2 of Knowles et al. (CPL 186, 130 (1991)) with the singles term; ORCA 6.1.1 `! ROHF MP2` prints
"RO-MP2: semicanonical orbital energies" and "ROMP2-ALPHA / -BETA SINGLES", the same definition (equal numbers below).
(pyscf's `mp.UMP2` on an ROHF object takes another route, conversion to UHF; not used.) DUSK implements this definition (`src/post/rohf_semicanonical.hpp`, user guide "MP2 on an ROHF reference").

References: `tools/gen_rohf_mp2_refs.py` -> `tests/ref/rohf_mp2.txt` (def2-SVP; frozen core 0 and the chemical core;
DF with DUSK's `def2-svp-rifit.gbs` in pyscf, ORCA's def2-SVP/C). Tolerance 1e-9 Eh, fixed before the comparison.
DUSK minus reference, total energies in Eh (test "mp2: ROHF reference ...", n = 8 rows x 2 methods x 2 programs):

| case | frozen core | MP2 - pyscf | MP2 - ORCA | DF-MP2 - pyscf | RI-MP2 - ORCA | singles (Eh) |
|---|---|---|---|---|---|---|
| CH3 | 0 / 1 | -2.5e-12 / -1.9e-12 | -9.6e-11 / -9.6e-11 | -2.2e-12 / -2.8e-12 | -9.6e-11 / -9.7e-11 | -0.0023735 |
| NH2 | 0 / 1 | +1.1e-12 / +1.4e-12 | -9.2e-11 / -9.1e-11 | +7.1e-13 / +1.5e-12 | -9.1e-11 / -9.1e-11 | -0.0027417 |
| OH | 0 / 1 | +8.4e-13 / +1.2e-12 | -8.8e-11 / -9.0e-11 | +1.0e-12 / +9.5e-13 | -8.8e-11 / -8.9e-11 | -0.0027623 |
| O2 triplet | 0 / 2 | +1.1e-13 / +5.4e-13 | -1.4e-10 / -1.4e-10 | +0.0 / +5.7e-14 | -1.4e-10 / -1.3e-10 | -0.0122408 |

The ORCA offset of about -1e-10 is already in the ROHF energies (ORCA's are 5e-11 to 1.7e-10 above pyscf's and DUSK's).
ORCA's def2-SVP/C gives the same fitted energies as DUSK's file (DF - conventional equal to 1e-12). Two traps on the ORCA
side: under VeryTightSCF its ROHF orbitals are loose enough to move ROHF-MP2 by 5e-9 to 1.6e-8 Eh (CH3, NH2, O2), so the
references use ExtremeSCF; and its default guess stops OH on a higher ROHF solution (-75.3205918, 6.05e-4 Eh above,
singles -0.0248 Eh), so OH starts from ORCA's UHF orbitals. O2 is the ROHF solution all three programs reach from their
default guess (a saddle point of the ROHF energy, see the solver tests); DUSK's stability analysis would go on to a
lower one. A closed shell on the ROHF path gives RHF-MP2 (water, 9.9e-14 Eh). Not covered: densities (refused).
