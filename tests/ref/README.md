# occ reference energies

Produced by `python -I tools\gen_occ_refs.py` (107 cases: 27 HF in `occ_hf.json`, 80 DFT in `occ_dft.json`).
occ = `v0.7.5-186-g61ce962d3` (git describe of `C:\Users\Lukas\source\repos\NoSpherA2_TEST\occ`), compiled into NoSpherA2.
Per case: `NoSpherA2.exe -occ case.toml` (cwd = `build\refs\cases\<id>`, `OCC_DATA_PATH=...\occ\share`, 8 threads, 2 cases at once, 600 s limit).
Every number is copied from occ's log (`NoSpherA2_OCC.log`) of a run that printed "SCF energy converged". Geometries: `geom\*.xyz`
(angstrom, are the reference; alanine = verbatim `tests\alanine_occ\alanine.xyz`, identical to `alanine_integrated_occ\alanine.xyz`).

## Settings and what could NOT be set (read this)
* **Spherical (pure) functions**: `spherical = true` in every TOML (occ's default is cartesian!). Logs say "Loaded basis set: spherical".
* **Integral screening**: `integral_precision = 1e-14`.
* **SCF convergence is NOT settable from the TOML**: fixed |dE|/E_elec < 1e-6 and max|FDS-SDF| < 1e-5 (ADIIS->CDIIS, max 100 it).
  Tighter thresholds would need a rebuild. Residual error was checked by re-running 7 cases with `soscf = true` (other SCF path):
  energies agree to 5e-11 .. 1.6e-9 Eh. So treat energies as good to ~2e-9 Eh, not 1e-10. Last-iteration dE and commutator are stored in `settings.last_iteration`.
* **Exact (4-centre) integrals cannot be requested from the TOML.** occ's default policy density-fits J (and K for hybrids) with
  def2-universal-jkfit. Exact-integral HF is obtained through NoSpherA2's MP2 path (`method="mp2"`, forces
  policy none; `ccsd_backend="none"` makes the MP2 step fail right after the SCF; the run is killed once the SCF is logged
  because NoSpherA2 hangs in `exit()`). The log of each such case says "Two-electron integrals: exact (4-center)" (`settings.two_electron`).
  `df_basis` null = exact. DF HF (water, ethane, alanine / def2-svp) has an explicit `df-basis`; DF changes water by 5.6e-5 Eh.
* **DFT cannot be run with exact J**: all 80 DFT entries use DF-J with `def2-universal-jkfit`, hybrids (b3lyp, pbe0, wb97x) also DF-K
  (`df_basis` filled accordingly). A code with exact integrals will differ by ~1e-4 Eh; compare with DF on, same fit basis.
* No separate Coulomb/exchange terms are printed: components are `nuclear.repulsion`, `electronic.kinetic`, `electronic.nuclear`,
  `electronic.1e`, `electronic.2e` (J+K combined), `electronic.dft_xc` (DFT), `electronic`.
* `reference` is rhf/uhf (HF), rks/uks (DFT). Radicals (ch3, nh3_cation) are unrestricted (`unrestricted = true`).

## Functionals (libxc 6.2.2 ids, from occ `dft_methods.json`)
lda = `lda_x` + `lda_c_vwn_3` (VWN **III**, libxc "VWN3"; not VWN5, not VWN-RPA). pbe, blyp = gga_x_pbe/b88 + gga_c_pbe/lyp.
b3lyp = `hyb_gga_xc_b3lyp`, which in libxc uses **VWN-RPA (VWN1RPA)** for the local part (checked in libxc `hyb_gga_xc_b3lyp.c`; `b3lyp5` would be VWN5).
pbe0 = 0.75 gga_x_pbe + 0.25 HF + gga_c_pbe; tpss = mgga_x/c_tpss; r2scan = mgga_x/c_r2scan; wb97x = `hyb_gga_xc_wb97x`.

## Grids (`grid`: default / fine)
Not settable: radial scheme LMG (exponent based, point count not printed), NWChem angular pruning, Becke partitioning with Treutler-Alrichs adjustment.
| | angular min..max | radial precision | reduced H/He grid | water total points |
|---|---|---|---|---|
| default | 110..302 | 1e-12 | yes | 30172 |
| fine | 590..974 | 1e-14 | no | 92936 |
Default-minus-fine (def2-svp/tzvp): |dE| < 0.002 mEh for LDA/GGA, up to 0.03 mEh wb97x, 0.08 mEh r2scan (ethane). Per-case `grid_points_total` is in the JSON.

## Basis sets
occ: `...\occ\share\basis\<name>.json` (BSE JSON); repo: `data\basis\<name>.gbs`. Compared for H, C, N, O, F by
`python -I tools\gen_occ_refs.py --basis-compare`: every contracted function is expanded (SP split, zero coefficients dropped),
normalised to unit norm with normalised primitives (so scale factors do not count), sign fixed, then matched per (Z, l) by primitive count and exponents.
Largest relative differences (exponent / unit-norm coefficient):

| basis | functions | exponents | coefficients |
|---|---|---|---|
| sto-3g | 13 | 0 | 0 |
| def2-svp | 27 | 0 | 4.9e-10 (abs 5.6e-12) |
| def2-tzvp | 48 | 2.1e-11 | 2.1e-8 (abs 1.3e-11; rounding of tiny coefficients) |
| cc-pvtz | 46 | 0 | 0 |
| def2-universal-jkfit | 106 | 0 | 0 |

No structural mismatch (function counts and primitives agree): the sets are numerically the same.

## ECP cases (`python -I tools\gen_occ_refs.py --ecp` -> `occ_ecp.json`, `--ecp-narrow` -> `occ_ecp_narrow.json`)
14 cases, def2-svp (orbital basis and def2 ECP from occ's JSON, converted by `tools\convert_occ_basis.py`): RHF of HI, AgH, RbH, AuH (ncore 60),
I2 (two ECP centres) and CH3I, each density-fitted (def2-universal-jkfit, J and K) and exact four-centre (the MP2-path trick works with ECPs:
occ applies them in that SCF), plus PBE and B3LYP of HI on the "fine" grid (DF-J / DF-JK). Geometries `geom\{hi,agh,rbh,auh,i2,ch3i}.xyz`.
* occ's log line `electronic.ecp` is Tr(D_alpha U), half of the ECP energy; `electronic.1e` contains the full one.
* **I2 (2.666 A) is not comparable as run.** occ's RHF converges to the second closed-shell stationary state (-593.0950 Eh), dusk to the ground state
  (-593.3162 Eh, from SAD and from a core guess). occ's own SOSCF run does not converge and hovers at -593.0953. dusk reaches occ's state from the ground-state
  orbitals with HOMO-2 and LUMO swapped (`run_i2_state` in the test) and then agrees to -1.5e-7 Eh (RI and exact). The occ I2 energies in `occ_ecp.json` are
  that excited state; the test checks that dusk's ground state lies more than 0.2 Eh below it.
* `occ_ecp_narrow.json` (not all asserted): I atom UHF, AgI, HI + H2 (10 A), 2 x HI (10 A; bite::ecp throws there), I2 PBE, and the I2 curve at 2.3, 2.9, 3.2,
  3.6, 4.5 A (occ's RHF is in the excited state for r >= 2.666 A; bite throws at 2.9, 3.2 and 4.5 A; 2.3 A agrees to -5.8e-8).

## pyscf and ORCA (`pyscf_orca.json`, 53 cases, 2026-11-29)
Written by `tools/gen_pyscf_orca_refs.py` on Linux (its docstring says what makes the programs comparable); pyscf 2.15.1, ORCA 6.1.1.
One flat JSON object per case; a program that failed leaves `<program>_error` and no energy; nothing is edited by hand.
pyscf: DUSK's own `data/basis/*.gbs`, libxc names, grid (150, 974) unpruned ((400, 1454) for SCAN), conv_tol 1e-11.
ORCA: VeryTightSCF, DefGrid3 with AngularGrid 7 and IntAcc 8, libxc's constants for PBE and PBE0 (ORCA's own are rounded).
A case with `pyscf_note` or `orca_note` is reported by the test, not asserted (SCAN; ORCA's RI-JK of wB97X). Results: `docs/crosscheck.md`.

## CCSD(T) density (`cc_t_density.inc`, 6 cases, 2026-12-01)
Written by `tools/gen_cc_t_refs.py` (pyscf 2.15.1; its docstring gives the definition of the density) BEFORE the DUSK code existed; included
as C++ initialisers by `tests/test_cc_t_density.cpp`. Tolerances fixed with the file: energies 1e-7 Eh, dipole 1e-6 a.u., natural occupation
numbers and MO-basis density elements 1e-6, electron count 1e-9, symmetry 1e-12, finite-difference derivative of the energy 1e-6 a.u.
pyscf's RHF program (`ccsd_t_lambda_slow`, `ccsd_t_rdm_slow`) and UHF program (`uccsd_t_lambda`, `uccsd_t_rdm`) agree with each other
on water to 3.4e-11 (density elements and (T) energy).
The finite-difference derivative is that of the energy for a one-electron operator added after the SCF with the orbitals kept
(`CCOptions::frozen_orbital_perturbation`): the unrelaxed density has no orbital response, so a field through the SCF is not its derivative.
Regenerated 2026-12-03 (issue #46) with `for_grad=True` (the orbital-invariant (T): occupied-occupied and virtual-virtual (T) blocks) and
a 7th case, water cc-pVDZ all electrons at NoSpherA2's geometry (`geom/water_orca.xyz`); same tolerances; RHF vs UHF program 3.5e-11
(def2-SVP) and 1.7e-11 (cc-pVDZ). `cc_t_orca_autoci.inc`: the spin-summed natural occupations of ORCA 6.1 AUTOCI-CCSD(T)'s unrelaxed
density for that case (NoSpherA2 `tests/ccsd_water/water_ccsdt_autoci.json`, extracted by `tools/check_cc_t_invariance.py`), tolerance
1e-5 fixed before the run (pyscf `for_grad=True` vs ORCA 5.8e-7, `for_grad=False` vs ORCA 1.05e-4).

## AutoAux (`autoaux_pyscf.txt`, 61 element/basis pairs, 2026-12-04)
`tools/gen_autoaux_refs.py` (pyscf 2.15.1, cluster env `~/source/dusk-pyscf/env`): `pyscf.df.autoaux._auto_aux_element` on DUSK's
own `data/basis` blocks of H B C N O F Na Si Cl K Ca Ti Fe Cu Zn Br Rb Sr Ag I Cs Ba Au in def2-SVP and def2-TZVP, and of those up to
Br (no K) in cc-pVDZ; one line per shell (basis, Z, l, exponent). For the def2 ECP elements (Z > 36) pyscf is called with a stand-in Z
of the same l_val and l_inc, l_val from the valence outside the ECP as the paper prescribes (pyscf ignores ECPs). Test
"jk: AutoAux against pyscf, shell by shell ...": same shells per l, exponents to 1e-10 relative (fixed before the run; DUSK
matches to 0). ORCA 6.1.1 (`--orca`, AuxC basis printed by `PrintBasis`, def2 ECPs from the keyword) has the same shells per l as
pyscf for 17 cases (def2-SVP: H O Cl K Ca Fe Br Rb Sr Ag I Cs Ba Au; cc-pVDZ: O Ca Cu), exponents to 1.8e-9 (ORCA prints 10 decimals).
## Linear-response products (`response_pyscf.json` -> `response_pyscf.inc`, 2026-12-04, issue #40)

`tools/gen_response_refs.py` with pyscf 2.15.1 on the cluster head node (4 threads), then `--inc` locally. Water and the
methyl radical, def2-SVP, grid (150, 974) unpruned: traces of J/K of a non-symmetric density (exact, density-fitted,
wB97X exchange) and the lowest TDA/RPA excitation energies of the full A, B matrices (HF, SVWN5, PBE, B3LYP, CAM-B3LYP,
wB97X, TPSS, r2SCAN, B3LYP RI-JK; UKS methyl: HF, PBE, B3LYP, wB97X, TPSS). The RI case is built from `gen_response`
(pyscf's `get_ab` uses exact integrals for a density-fitted mf). Results: `docs/crosscheck.md`.
## Double hybrids (`dh_refs.inc`, 14 cases, 2026-12-04)

`tools/gen_dh_refs.py` (docstring: what makes the programs comparable) with pyscf 2.15.1 and ORCA 6.1.1 on the cluster
head node, 4 threads, one run (`/home/lukas/agent-work/dusk/2026-12-04_double-hybrid/run`). Water and CH3 (UKS), def2-SVP,
the eight double hybrids of `src/dft/xc.cpp`, exact and RI (def2-svp-rifit / def2-SVP/C) MP2 parts. pyscf: SCF part and
unscaled MP2 parts on (400, 1454) unpruned; ORCA: SCF part, scaled MP2 part, D4, total on its own grid. Included as C++
initialisers by `tests/test_dh.cpp`; tolerances and results in `docs/double-hybrids.md`. `dh_p86vwn.inc` (4 DSD cases,
2026-12-05, `gen_dh_refs.py --p86vwn`, pyscf only, `/home/lukas/agent-work/dusk/2026-12-04_double-hybrid/p86vwn`): the
same pyscf runs with ORCA's P86 (`gga_c_p86vwn`) in place of `gga_c_p86`, compared with the ORCA columns of
`dh_refs.inc`.
## CASCI / full CI (`ci_pyscf.inc`, 7 cases, 2026-12-04, issue #42)
Written by `tools/gen_ci_refs.py` (pyscf 2.15.1 `mcscf.CASCI` with `fci.direct_spin1`; its docstring gives the definition, the
orbital-phase rule and what is stored); included as C++ initialisers by `tests/test_ci.cpp`. Tolerances fixed before the first
comparison (issue #42): energies 1e-9 Eh; RDM elements, `<S^2>` and natural occupations 1e-8; densities and pair densities at points
1e-8 relative to max(1, |value|); sum rules 1e-9; single-determinant cumulant 1e-12. Spaces up to 4000 determinants are diagonalised
exactly in the generator and the RDMs are those of the exact eigenvectors: pyscf's Davidson vectors (conv_tol 1e-14,
conv_tol_residual 1e-10) were up to 7.8e-9 off in dm2 (CH2) and DUSK differed from them by 2.5e-8 in the MO-basis RDMs of
water/sto-3g full CI, from the exact ones by 6.6e-10. Larger spaces (LiH 29241, water CAS(8,12) 245025 determinants): pyscf's Davidson
with two extra roots, invariants only (energies, `<S^2>`, occupations, point values). The orbital check |phi_t(R0)| applies only to
cases with unique orbitals (LiH has degenerate pi orbitals). Sto-3g "SP" shells are split into s and p shells for pyscf.
## ROHF-MP2 (`rohf_mp2.txt`, 8 rows, 2026-12-05)
`tools/gen_rohf_mp2_refs.py` with pyscf 2.15.1 (`romp2.ROMP2`, `dfromp2.DFROMP2` with `data/basis/def2-svp-rifit.gbs`) and
ORCA 6.1.1 (`! ROHF MP2` / `RI-MP2 def2-SVP/C`, ExtremeSCF; OH started from its UHF orbitals, the default guess stops
6.05e-4 Eh higher) on the cluster head node: CH3, NH2, OH, O2 triplet, def2-SVP, frozen core 0 and the chemical core.
pyscf and ORCA agree within 1.4e-10 Eh; under VeryTightSCF ORCA was 5e-9 to 1.6e-8 Eh off (loose ROHF orbitals).
Read by `tests/test_mp2.cpp` and `tools/check_dusk_cli.py`. Results: `docs/crosscheck.md`.
