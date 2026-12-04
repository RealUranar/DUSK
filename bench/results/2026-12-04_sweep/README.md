# Correctness sweep of 2026-12-04

DUSK main 9c28911 plus the command-line driver `dusk_cli` (branch merged the same day), run on Windows; references
pyscf 2.15.1 and ORCA 6.1.1 on the cluster head node, dftd4 where available. One agent per area chose the cases and
wrote its tolerance table (`<area>/tolerances.md`) before computing anything; every value outside its tolerance was
re-checked by two further agents (one trying to remove it by aligning the setups, one deciding with a third
independent method). Per-case tables: `<area>/results.md`; scripts next to them (paths inside refer to
`D:\dusk_sweep\<area>` and `/home/lukas/agent-work/dusk/2026-12-04_sweep_<area>/`, where the raw outputs stay).

## hf: 67 comparisons

The DUSK HF energies are right. Only XeF2 vs pyscf is left unexplained, and ORCA agrees with DUSK on it.

Scope: 67 cases checked against pyscf 2.15.1, 30 of them also against ORCA 6.1.1. That gives 1198 counted comparisons. There were 13 extra probe cases. All references are spherical and were converged tightly.

Largest differences among the comparisons that passed:
- Energies, exact J/K, no ECP (39 cases): 2.5e-9 Eh; most are below 1e-11.
- ECP cases other than XeF2 (HI, AgH, I2, RbH; 13 cases): 3e-11 Eh.
- RI with def2-universal-jkfit on both sides (9 cases): 2.7e-9 Eh. The RI error E(RI)-E(exact) agrees to 5e-11.
- Energies vs ORCA (28): 2.4e-8 Eh.
- Against pyscf: occupied orbital energies and LUMO 3e-7 Eh, dipoles 1.2e-7 au, Mulliken charges 2.5e-7, UHF <S^2> 7e-8. ROHF/RHF <S^2> equal the exact S(S+1) to 2e-14.
- nbf and nmo match exactly.
- The default convergence=normal is within 2.4e-8 Eh and 8.6e-6 au of tight pyscf.

The first pass had 104 comparisons outside tolerance. All but the XeF2 rows turned out to be setup mismatches, each checked by a follow-up run with the same tolerances:
1. Nuclear repulsion (18 rows): DUSK uses the CODATA-2018 bohr, which is 3e-11 relative from pyscf's (8e-9 Eh on alanine). With the geometry given in bohr using pyscf's constant, they agree to 1e-11.
2. Smallest overlap eigenvalue in cc-pVXZ cases (17 rows): DUSK's cc-pVDZ/TZ files use a different but equivalent contraction form. pyscf with DUSK's own file reproduces DUSK's eigenvalue (2.6e-10 relative) and energy (2e-10).
3. STO-3G (3 rows): DUSK's sto-3g file differs from pyscf's in the last digits (2.4e-8 Eh). pyscf with DUSK's file agrees to 4e-12.
4. One- and two-electron energy parts off by 1.6 to 2.1e-7 (8 rows): the tight preset stops at a commutator of 1e-8. With both sides converged to about 1e-11 they agree to 1e-9.
5. Stretched N2 (RHF and UHF singlet) and O2 ROHF (10 rows): both programs converge to the same saddle point from their default guess. With stability_check=true DUSK reaches pyscf's lowest solutions to 2e-12 Eh.
6. Linear-dependence runs (14 rows): pyscf's remove_linear_dep_ run did not converge, so that reference was wrong. My own canonical-orthogonalisation SCF on pyscf integrals agrees with DUSK to 7e-11 Eh, and orbitals, dipole and Mulliken also pass.
7. ORCA ROHF for NO and HI+ (5 rows): ORCA stopped on a higher solution. DUSK and pyscf agree on the lower one.

**Not covered:** - Cartesian basis functions (for example 6D 6-31G*): DUSK builds spherical functions only. 6-31G* was compared in spherical form on both sides.
- 6-31G*, def2-QZVP and aug-cc-pVDZ are not shipped with DUSK. I wrote them to .gbs files from pyscf's data (gbs_gen/), so for those bases the basis data is shared and only the integrals and SCF were checked independently.
- DUSK's ECP data was compared with pyscf's for Xe, I, Ag and Rb only (identical). Other heavy elements were not checked.
- ROHF orbital energies were not compared, because how ROHF orbitals are canonicalised differs between programs.
- ORCA dipoles of charged molecules were not compared (ORCA uses the centre of mass as origin).
- DUSK-vs-DUSK checks (direct vs stored J/K) were not counted as verification. Explicit direct runs were compared with pyscf instead (alanine, benzene, HI, O2 UHF, CH3 ROHF), and all pass.
- Only def2-universal-jkfit was tested for RI; autoaux and other aux sets were not.
- Not covered because of the driver: reading orbitals from a guess file, restarts, and the rarer SCF solver options.
- Behaviour note, not an error: on stretched N2, broken_symmetry=45 ends on a higher stable UHF minimum (-108.6596885 Eh). pyscf's stability analysis of DUSK's molden orbitals confirms that minimum. The default guess plus stability_check=true reaches the lowest solution (-108.7694057).
- pyscf UHF for NO did not reach conv_tol_grad 1e-9, but its energy equals DUSK's and ORCA's within tolerance.
- Scripts and outputs: local in D:\\dusk_sweep\\hf (runs/, runs_extra/, runs_probe/, ref/, rows.json, results.md, compare.py); references on the cluster in /home/lukas/agent-work/dusk/2026-12-04_sweep_hf (pyscf/, orca/, extra/).

**Discrepancy XEF2-ECP-1** (e_xef2_def2-tzvp (XeF2 linear, Xe-F 1.977 A, RHF, def2-TZVP + def2 ECP on Xe); total SCF energy (also one-electron component 9.7e-6, two-electron 8.0e-6, HOMO 1.6e-6, LUMO 1.35e-6, Mulliken 1.3e-6)): DUSK-pyscf +1.65e-6 Eh (outside); DUSK-ORCA +2.4e-8 Eh (inside); pyscf-ORCA -1.62e-6 Eh, tolerance 1e-7 Eh vs pyscf for ECP cases; 1e-6 Eh vs ORCA.

- setup alignment: real DUSK bug = no. This is not a DUSK bug. pyscf's own ECP integrals are inaccurate here, and once that error is removed pyscf gives DUSK's energy to all 10 decimals. I built the Xe ECP matrix independently by brute-force quadrature around the Xe centre: a radial grid times a Lebedev angular grid, the local term on that grid, and the semilocal l = 0, 1, 2 projectors through spherical-harmonic projections. The ECP parameters came from pyscf's own mol._ecp and the AO values from pyscf's own basis, so the basis, the ECP and the spherical setting are the same as in the reference run by construction. This independent matrix matches pyscf's ECPscalar to 1e-10 in every block except one: the block between the two F atoms on opposite sides of Xe, where pyscf is off by up to 3.0e-5. That fits what the probes showed: both F atoms are needed, and the size falls with the Xe-F distance. When I put the independent ECP matrix into pyscf's hcore, pyscf converges to -527.0724388454 Eh, which is DUSK's value exactly. ORCA differs from it by 2.4e-8. So the setups are aligned, and the remaining DUSK-pyscf gap is a quadrature error in pyscf's ECP integral code for the three-centre terms with both basis functions far from the ECP centre. The def2-SVP gaps the probes found (2.7e-9 Eh in the energy, 5e-7 in the energy parts and Mulliken charges) are most likely the same error in pyscf's ECP block, but I did not run that case. For the sweep, pyscf is not a trustworthy reference for multi-centre ECP terms; ORCA, or this brute-force ECP matrix, should be used instead.

- independent reproduction: real DUSK bug = no. DUSK is right and pyscf 2.15.1 is wrong. pyscf's analytic Xe ECP integrals (libcint ECPscalar) are off only in the block between the two F atoms (F1-F2). I checked this with a third method that shares no code with any of the three programs: direct numerical quadrature of the ECP matrix on a grid centred on Xe. The grid uses composite Gauss-Legendre points in r and in cos(theta), both clustered at the F positions and the F direction, and a trapezoid rule in phi. It applies the local part U_L plus the projectors sum_lm |lm> dU_l <lm| (l = 0 to 2) using pyscf's own def2 ECP coefficients. The only pyscf code used is eval_gto for the basis functions.

The quadrature matches pyscf to 1e-12 in every block except F1-F2 (Xe-Xe, Xe-F, and F-F on the same atom), so the grid is validated against pyscf's correct blocks. In F1-F2 the quadrature differs from pyscf by up to 3.0e-5. This term has the two basis functions on opposite sides of the ECP centre, which matches the probes in the report. A denser grid (36x24 instead of 24x16 points per interval) gives identical numbers.

Using pyscf's converged density, the first-order energy change Tr(D (Vquad - Vpyscf)) is +1.6494e-6 Eh, and all of it comes from the F1-F2 blocks. A full pyscf RHF with the quadrature ECP matrix in place of the analytic one gives -527.0724388453 Eh. DUSK gives -527.0724388454 (1e-10 apart) and ORCA -527.0724388696 (2.4e-8 apart, inside its 1e-6 tolerance). The 1.65e-6 Eh is therefore an error in pyscf's reference value, not in DUSK.

Recommendation: drop the pyscf reference for the ECP energy of this case, or use the quadrature value or ORCA. The def2-SVP part-energy and Mulliken differences of 5e-7 most likely have the same cause, but I did not check them. Not checked: which projector l causes it inside libcint. Only the d projector is still sizeable at the F distance (dU_2(R_F) = 1.9e-5, the others about 1e-33), so it is the likely one.

## dft: 168 comparisons

167 of 168 comparisons pass. The one that does not is the SCAN default-grid error, which is a grid assessment and not a correctness check.

Converged grids (DUSK grid=5 radial_points=300 nl_grid=3; pyscf 2.15.1 with (300,1454) unpruned and its own def2-svp):
- HF setup checks (3): within 1.5e-11 Eh.
- Water RKS energies (24 functionals): max 6.6e-7 Eh (SCAN). Without SCAN the max is 1.5e-7 (HSE06, LC-wPBE); all others are within 2.5e-8.
- Water HOMO eigenvalues: max 2.9e-7.
- OH UKS (19 functionals): energies within 4.0e-7, <S^2> within 6.5e-7 (both maxima are SCAN; all others are within 3e-8).
- Alanine RKS (8 functionals): energies within 2.5e-8, dipole components within 6.8e-7 au.

ORCA 6.1.1 named-functional checks (DefGrid3 + AngularGrid 7 + IntAcc 8, NoRI NoCOSX), 18 water and 5 alanine: max 4.7e-6 Eh (wB97X), so the definitions behind the names agree:
- B3LYP = VWN_RPA = ORCA B3LYP/G; B3LYP5 = VWN5 = ORCA B3LYP
- PBE0, TPSSh, M06-2X, CAM-B3LYP, wB97X, wB97X-V and wB97M-V agree as well
- svwn = lda_c_vwn_3, checked open-shell on OH, where it differs from VWN5

D4 energies against ORCA's D4 (10 cases): within 5e-10 Eh.

Default grid (grid=3) error against converged pyscf: water within 3.1e-6 Eh for all functionals except SCAN; alanine within 3.0e-6.

**Not covered:** - D3 dispersion: DUSK has none (dispersion=none|d4).
- dftd4-python is not installed in the pyscf env, so D4 was checked against ORCA 6.1.1's built-in D4 only. Downloading or installing it was not done.
- ORCA's BP86 cannot be matched in the driver. It uses a PW92 local part that has no libxc id: it differs from libxc gga_c_p86 by 1.6e-3 Eh and from gga_c_p86vwn by 2.8e-3 Eh. BP86 was therefore checked against pyscf only, in both libxc variants (both pass, within 1.6e-8).
- HSE06, LC-wPBE and SCAN had no ORCA comparison (no matching ORCA name was used).
- Functionals of the Laplacian (SCAN-L, r2SCAN-L): pyscf cannot run them.
- Gradients, RI-J/K for DFT and ROKS are outside this area.
- No independent check of libxc's own parameters. pyscf uses libxc 7.1.2 and DUSK uses 6.2.2, so agreement verifies how DUSK uses libxc (exact-exchange fractions, omega, VV10 b/C, tau, spin) and the alias mapping, not libxc itself. ORCA independently confirms the named definitions to 5e-6.
- Problems on the reference side during the run, all fixed and none of them a DUSK problem:
  - The head node's /tmp filled up, and later the /home quota ("Disk quota exceeded"), probably from other users. One pyscf case and the 5 alanine ORCA cases were rerun with TMPDIR set to the work dir.
  - ORCA's default PBE constants are rounded. The PBE, PBE0 and revPBE runs used the libxc values (XMuePBE/CBetaPBE).
  - pyscf oh_r2scan missed conv_tol_grad 1e-7 and was rerun at 3e-7; the energy changed by less than 1e-9.

**Discrepancy D1** (water_scan_g3 (water, def2-SVP, RKS SCAN, DUSK default grid=3); total energy at DUSK's default grid vs converged reference (grid assessment row, not a correctness check)): -4.37e-4 Eh, tolerance 5e-5 Eh (default-grid assessment, water).

- setup alignment: real DUSK bug = no. The discrepancy goes away once both programs use the same grid, so it is not a DUSK bug. I rebuilt DUSK's grid from src/dft/grid.cpp make_grid inside pyscf 2.15.1 (same functional, basis, geometry and convergence settings as the reference script). The grid uses:
- Mura-Knowles midpoint radial rule with alpha 5 (7 for s-block atoms).
- 75 radial points for O and 60 for H at level 3.
- Lebedev ladder 50/110/194/302 with DUSK's own NWChem-region pruning.
- Becke partitioning with the Treutler-Ahlrichs adjustment on Bragg radii.

With that grid, pyscf reproduces DUSK at every grid setting in the report to within 7e-10 Eh. The -4.4e-4 Eh is therefore the integration error of DUSK's level-3 grid for SCAN, a functional known to be very sensitive to the grid. It is not an error in DUSK's functional, potential or SCF.

The 2.2e-5 Eh left at level 5 also follows from the grid definition: level 5 has only 150 radial points for O. With 200 or 300 radial points the result converges to the reference.

For context, pyscf's own default grids do worse for SCAN on this molecule. Level 3 is 8.4e-4 Eh too high and level 4 is 1.5e-4 Eh too high, against DUSK's -4.4e-4 at level 3. DUSK's default is no coarser than common practice.

What remains is a choice about defaults, not a bug. A denser radial grid for SCAN-family functionals, or a note in the user guide, would fix the 0.27 kcal/mol.

- independent reproduction: real DUSK bug = no. DUSK computes SCAN correctly. The -4.4e-4 Eh error is how coarse radial grids behave with SCAN, not a fault in DUSK. Check used: pyscf on exactly DUSK's grid (Mura-Knowles, scale 5.0, midpoint radial; 1454-point Lebedev, unpruned; Becke partition with Treutler-Ahlrichs adjustment and Bragg radii, the same as in src/dft/grid.cpp make_grid). On that grid, pyscf and DUSK (grid=5 radial_points=N) agree to 3e-10 Eh at N=75 and at N=150. So DUSK's SCAN functional, its grid build and its quadrature are right. At 75 radial points the error relative to the converged grid is about the same as at grid 3 (-76.32778 against -76.32779): most of the grid-3 error comes from the radial count of 75 for O, not from the angular pruning. SCAN is known to be badly behaved on radial grids, and other programs show the same thing. pyscf's own default grid (level 3, Treutler, NWChem pruning) is off by +8.4e-4 Eh, twice DUSK's error and of opposite sign. pyscf Mura-Knowles (scale 5.2) with 75/60 radial and 302 angular is off by +1.7e-4. Every one of these grids gives r2SCAN and PBE within 4e-6 Eh. Recommendation, no code change needed: say in docs/user-guide.md that SCAN (unlike r2SCAN) needs grid=5 radial_points>=200, or use r2SCAN. Raising the default radial count for meta-GGAs is a design choice, not a correctness fix.

## post: 342 comparisons

40 DUSK cases (18 conventional MP2+CCSD(T) RHF/UHF, 8 MP2/MP3/MP4(SDQ)/MP4 RHF/UHF, 7 DF-MP2/DF-CCSD(T) RHF/UHF, 7 local lmp2/lccsd(t)) on H2O, NH3, HF, N2, CH2O, CH3F, CH3, OH, O2 triplet in def2-SVP/TZVP and cc-pVDZ/TZ, frozen core 0 and k. All programs used DUSK's own .gbs basis files (pyscf through its Gaussian94 parser, ORCA through NewGTO blocks), and the frozen-core counts were checked in ORCA's output. 342 comparisons with an external reference; 335 pass, and the 7 failures are all case D4 (autoaux). Largest |DUSK - ref| over all five memory levels, per group: vs pyscf: E_HF 1.7e-11, MP2 1.2e-10, CCSD 1.2e-10, (T) 9.8e-12, DF-MP2 1.4e-10, DF-CCSD 1.3e-11, DF-(T) 6.4e-12, local at lno=0 7.8e-11, E2 inside mp3/mp4 8.2e-11 (all tol 1e-8). vs ORCA 6.1.1 AutoCI: E_HF 1.5e-10, MP3 E3 3.1e-9, E4(SDQ) 3.1e-9, MP4 E4(T)/E_corr/E_total 6.8e-9, MP2 9.1e-9 (ORCA's MP2 is itself 9e-9 from pyscf's; tol 1e-8). naux matches exactly for the def2-*-rifit cases. LNO-truncated local runs (lno 1e-6/1e-7) are within 2.3e-4 Eh of canonical (tol 1e-3). Memory: every case was rerun at memory_mb 200/50/5/0.5 (160 checks). The largest difference in any energy field against memory_mb 8000 is 4e-13 Eh. At memory_mb=0.5, verbosity=1 reruns show MO blocks on disk for conventional MP2/CC/MPn and SCF integrals spilled to disk. Internal sum checks (e_total = e_hf + parts) all pass, with no missing results.

**Not covered:** ROHF-based MP2/correlation: the driver refuses it ('mp2: restricted open-shell references are not supported'). The df-* and l* methods have no memory-limited correlation path that memory_mb could exercise: at low memory_mb only the SCF integrals spill to disk. MPn at memory_mb=0.5 prints 'run over the limit (out-of-core not yet)' for part of its MO integrals, so its MO blocks are only partly on disk. Densities and dipoles of the post-HF methods were not compared (the area is energies). DUSK's AutoAux for K/Ca/Cs/Ba was not run. Single geometries only: no ECP elements and no charged molecules. ORCA's own RI-MP2 energy with AutoAux was not obtained because the MPI startup failed; its AuxC basis printout was used. MP3/MP4 were checked against ORCA only, since pyscf lacks them; E2 was also checked against pyscf.

**Discrepancy D4-autoaux** (D4: H2O RHF cc-pVDZ, frozen core 1, post=df-mp2,df-ccsd(t), corr_aux=autoaux; naux and DF-MP2 / DF-CCSD / DF-(T) correlation energies): naux +9 (one extra g shell on O); DF-MP2 +7.4e-6, DF-CCSD +8.5e-5, (T) +1.2e-6 Eh. Root cause: src/integrals/autoaux.cpp line 49 computes l_max_aux = min(max(2 l_occ, l_occ + l_max + l_inc), 2 l_max), while pyscf and ORCA use min(max(2 l_val, l_max + l_inc), 2 l_max). Confirmed with pyscf: its AutoAux plus a g shell of exponent 2.37 on O (from DUSK's formula) gives naux 160 and DUSK's three energies within 2e-11 (ref/autoaux_g.py). So the DF correlation code is right; the generated aux basis is not ORCA's AutoAux. The same function has a second difference that this sweep did not exercise: l_occ = 1 only for Z <= 18 (pyscf Z <= 20; 54 vs 56 for l_val 2), so K, Ca, Cs and Ba get different aux sets. This also affects aux_basis=autoaux in the SCF., tolerance 1e-7 Eh with naux exact (fixed beforehand).

- setup alignment: real DUSK bug = yes. The mismatch does not go away when the two setups are aligned, so it is a real bug. The DF correlation code is correct. The bug is in how DUSK builds the AutoAux basis: its rule for the highest angular momentum differs from the published AutoAux, from ORCA's implementation and from pyscf's. All other inputs were already identical: the same cc-pVDZ file (DUSK's data/basis/cc-pvdz.gbs), frozen core 1, a tight SCF, and the same E_HF and orbital basis. Only the generated aux set differs.

- **Cutoff for the highest aux shell.** DUSK computes laux = min(max(2*locc, locc+lmax+linc), 2*lmax). The published method (Stoychev, Auer, Neese 2017, which DUSK's own header cites), pyscf 2.15.1 (df/autoaux.py line 92) and ORCA 6.1.1 all use min(max(2*l_val, lmax+l_inc), 2*lmax). For O in cc-pVDZ (locc 1, lmax 2, linc 1) the references give f as the highest shell; DUSK gives g.
- **That one shell explains the energies.** Adding that single g shell (exponent 2.37) to pyscf's AutoAux reproduces DUSK's naux of 160 and all three DUSK correlation energies to within 2e-11 Eh.
- **Second fault, same function.** DUSK sets locc = 1 only up to Z 18 and locc = 2 up to Z 54. pyscf uses 20 and 56, which matches the actual valence shells: K and Ca have no occupied d, Cs and Ba no occupied f. So K, Ca, Cs and Ba get too high an l_val, and with it different aux sets.

Effect: any run with aux_basis=autoaux (RI-J/K in the SCF) or corr_aux=autoaux (df-* and l* methods) uses a larger basis than ORCA's AutoAux for every first- and second-row atom with lmax >= 2. On H2O cc-pVDZ that shifts DF-CCSD by 8.5e-5 Eh, and comparisons against ORCA or pyscf AutoAux numbers will not match. No DUSK test checks naux or the generated shells against a reference, which is why this was never caught.

- independent reproduction: real DUSK bug = yes. The report is right. DUSK's AutoAux rule for the highest auxiliary angular momentum does not match the published method that its own header cites.

I checked the original paper, Stoychev, Auer, Neese, JCTC 13, 554 (2017), page 3, which is in Zotero (key AHAE2WVM). It does not depend on pyscf or ORCA. The paper defines l_max,aux = max(2 l_val, l_max + l_inc), with l_inc = 1 up to Ar and 2 after that. DUSK adds an extra l_occ term: max(2 l_occ, l_occ + l_max + l_inc). The paper's formula has no l_val in the second argument.

For O with cc-pVDZ (l_val = 1, l_max = 2, l_inc = 1):
- Paper: max(2, 3) = 3, so up to f. This matches the 14s11p10d2f from pyscf and ORCA.
- DUSK: max(2, 4) = 4, capped at 2 l_max = 4, so a g shell. That is the extra 9 functions (naux 160 against 151).

For H both formulas give d, so H is unaffected, as the report says. The same over-count of one angular momentum hits every element where l_occ + l_max + l_inc is larger than both 2 l_val and l_max + l_inc and below the 2 l_max cap. That is most first- and second-row atoms with basis sets that have d or higher functions.

The report also showed that DUSK's DF code reproduces pyscf to 2e-11 when both use the same aux set with the extra g shell. So the DF correlation code is correct. The energy differences (DF-MP2 7e-6, DF-CCSD 8.5e-5, (T) 1.2e-6 Eh) come only from the aux basis that DUSK generates. Because the bigger set is if anything more accurate, the numbers are not wrong as DF energies. But they are not "AutoAux" as DUSK claims, and the same applies to aux_basis=autoaux in the SCF.

Two further departures from the paper's rule were not exercised by this sweep:
1. DUSK sets l_occ from Z alone: Z <= 18 gives 1, Z <= 54 gives 2. By the paper's definition (highest occupied shell), K and Ca have l_val = 1, but DUSK gives 2. Cs and Ba (6s) have l_val = 2, but DUSK gives 3.
2. The paper says to leave out electrons inside an ECP when finding l_val. Its example is Au with a 60-electron ECP, which has l_val = 2. DUSK uses the bare Z, so it gives l_val = 3 for all Z > 54, including elements with ECPs.

Fix: in src/integrals/autoaux.cpp line 49, use laux = min(max(2*locc, lmax + linc), 2*lmax). Set l_occ per element from its electron configuration, with K and Ca at 1 and Cs and Ba at 2, and count only electrons outside the ECP core. Update the comment in include/dusk/autoaux.hpp line 23, which documents the wrong formula.

Not checked: whether the 2 l_max cap and the l_inc boundary appear later in the paper (I read pages 2 and 3 only). Both DUSK and the references apply the cap, so it does not affect this case. tests/test_jk.cpp:202 (the AutoAux test against def2-universal-jkfit) may change slightly once the rule is fixed.

## densities: 134 comparisons

134 comparisons against pyscf or ORCA, all within tolerance. Each comparison is one dipole vector or one set of Mulliken charges, scored by the largest component difference. 102 are against pyscf 2.15.1 and 32 against ORCA 6.1.1. The cases cover 21 DUSK runs on 5 systems: asymmetric rotated H2O (RHF, def2-SVP), NH2 doublet (UHF and ROHF), H2O+ (UHF, charged), OH- (def2-SVPD, charged) and CH3F (cc-pVDZ, frozen core 2).
Largest difference to pyscf in each group:
- HF/ROHF/UHF SCF: dipole 4.7e-10, Mulliken 7.6e-10 (tolerance 1e-6).
- DFT (B3LYP, PBE, UKS PBE0) at DUSK grid 5 vs pyscf (150,974): 2.3e-8 (tolerance 2e-5).
- Unrelaxed densities: MP2 7.5e-10, CCSD 7.8e-11, CCSD(T) 4.6e-10 (tolerance 1e-6). The CCSD(T) result holds for both (T) definitions: the default (pyscf for_grad=True) and triples_invariant=false (pyscf for_grad=False). The two definitions differ from each other by 1.7e-4 a.u., so the check tells them apart.
- Relaxed densities vs pyscf finite differences of the energy, with r_k or the Mulliken operator (P_A S + S P_A)/2 put into the SCF Hamiltonian: MP2 3.4e-8, CCSD 5.2e-10, CCSD(T) 6.0e-9 (tolerance 2e-6). This covers RHF and UHF, frozen core 0/1/2, and the charged systems.
Largest difference to ORCA (independent program, its built-in def2-SVP basis):
- MP2 relaxed and unrelaxed: 7.2e-9.
- AutoCI unrelaxed MP3, MP4(SDQ), MP4 (RHF with frozen core 0/1, UHF): 7.0e-9.
- AutoCI CCSD and CCSD(T) unrelaxed (RHF, and UHF with frozen core 1): 6.2e-7. ORCA's AutoCI coupled-cluster runs are converged less tightly (energies 2e-8 Eh away).
DUSK's own check, relaxed dipole against the finite difference of its energy in a field (11 cases: HF, MP2, CCSD, CCSD(T); RHF/UHF; charged OH-): at most 1.5e-8. This is DUSK against DUSK and does not count as verification.
36 energy setup checks against pyscf, all at most 4.3e-9 Eh.
On the reference side, ORCA's first pass with its default convergence was off by 1.3e-5 a.u. for the relaxed MP2 dipole: its Z-vector tolerance defaults to 3e-5. It was also off by 7.4e-6 for the NH2 UHF SCF dipole: VeryTightSCF stopped at a max density change of 2.8e-6. I reran ORCA with Z_Tol 1e-10 and tight %scf settings and the differences dropped to 2e-9 to 7e-9. The tolerances were not changed. The first pass is kept as orca_ref_defaultconv.json on the cluster. No DUSK value needed any explanation.

**Not covered:** - The unrelaxed density as a derivative at fixed orbitals: the CLI has no frozen_orbital_perturbation key. The unrelaxed densities were checked only against pyscf and ORCA densities.
- Local-correlation densities (lmp2/lccsd/lccsd(t), unrelaxed closed shell): there is no independent reference.
- ROHF post-HF densities: the library refuses them.
- Relaxed MP3/MP4 densities: not offered.
- Relaxed CCSD/CCSD(T) against ORCA: no ORCA run. They were checked against pyscf energy finite differences only.
- Densities or properties with ECPs, with field= or point charges in the density itself (field= was used only for DUSK's energy finite differences), or with RI/DF.
- Full density matrices from density_file: only dipole, Mulliken charges and Tr(DS) from the JSON were compared.
- DUSK's own field finite-difference check was not run for CH3F, H2O+ or the frozen-core-1 water case. Those relaxed densities were verified against pyscf only.
- ORCA was used only for the neutral def2-SVP cases. The charged cases and cc-pVDZ were checked against pyscf only.
- DFT dipoles were checked against pyscf densities only, with no finite-field check.
- Molecules are small (24 to 43 basis functions); larger systems were not tested.

## gradients: 43 comparisons

192 comparisons over 43 cases. 184 pass, 5 fail and 3 are reported without a tolerance (translational sums with grid_response=false). Of the 5 failures, 1 is a setup effect on the sweep's side and 4 remain (see discrepancies). Max abs deviations: (1) Against pyscf 2.15.1, analytic gradients with matching settings. HF exact, RI-JK and ECP (RHF and UHF; water, NH3, CH2, NO, CH3, HI, AgH, CH3I, alanine; def2-SVP, def2-TZVP, cc-pVDZ): gradient 3.4e-9 Eh/bohr (tolerance 1e-7), energy 1.5e-11 Eh (n=15). DFT: LDA, PBE, B3LYP, PBE0, TPSS, r2SCAN, wB97X, CAM-B3LYP, HSE06; RKS and UKS; exact, RI-J and RI-JK; with ECP; alanine B3LYP and PBE/RI. DUSK used grid level 5 and pyscf an unpruned (300,1454) grid ((200,1454) for alanine), with grid_response=true on both sides: gradient 1.9e-7 (no_uks_wb97x), energy 4.2e-7 (HSE06), n=25. Three of the 25 have grid_response=false on both sides: gradient 9.6e-10. DUSK's default grid_response=true includes the Becke-weight derivatives and moving points. (2) Against central finite differences of the DUSK energy (Richardson of h=1e-3 and 5e-4 bohr): max 1.7e-8 over 20 cases, excluding the 2 failures. This includes grid levels 1 and 2 with grid response (5.5e-9), which shows the analytic gradient is the exact derivative of the grid energy. Alanine HF missed at 6.9e-7, caused by energy jumps of about 5e-10 Eh from integral screening at the default integral_threshold=1e-12. With integral_threshold=1e-14 all 6 coordinates pass (at most 1.5e-8), and the analytic gradient matches pyscf to 3.9e-10. This is a setup effect, not a gradient error. (3) Translational sum: 7.6e-14 for HF and up to 1.5e-12 for DFT with grid response (n=40). With grid_response=false: 3.2e-8 to 1.8e-7, reported only. (4) Torque: HF 4.6e-10 (n=15); DFT at level 5 9.6e-7 (tolerance 1e-5). (5) Rotated geometry, rotated back: HF 3.7e-10 (n=3), B3LYP 5.0e-9. (6) Refusals: a gradient with a field, point charges, ROHF, wB97X-V or an unconverged SCF exits 2 with an error and writes no gradient. A field of exactly zero is refused too, which is stricter than the docs. (7) Setup checks: the NO UHF reference reached DUSK's lower solution only after pyscf followed its stability analysis (energy then agrees to 1e-12). No case needed a looser tolerance.

**Not covered:** Gradients with an electric field or point charges: DUSK has no gradient for perturbations. The sweep checked only that the driver refuses them (exit 2), and it also refuses a zero field. ROHF/ROKS, VV10 and laplacian functionals, MP2/CC gradients: refused or not implemented; only the ROHF and wB97X-V refusals were checked. Not tested: SCAN (only TPSS and r2SCAN for meta-GGA), the refusals for a linearly dependent basis (nmo<nbf), a linearly dependent aux basis and RI-K over memory_mb, and RI-K for range-separated hybrids open-shell (only closed-shell water wB97X/RI). Also not tested: a gradient from an input in units=angstrom (all inputs were bohr; that case was dropped), and comparison with ORCA. The grids are not identical in DUSK and pyscf, so DFT agreement is between two converged-grid results (at most 1.9e-7), not bit-level. FD and rotation checks are DUSK against DUSK: they show internal consistency only; correctness rests on the pyscf column. With integral_threshold=1e-12 (default), the alanine energy is smooth only to about 5e-10 Eh. pyscf was not run for grid levels 1 and 2 (FD only).

**Discrepancy G1** (water_hse06_svp (RKS, hyb_gga_xc_hse06, def2-SVP, grid 5, grid_response=true, exact J/K); analytic gradient minus Richardson finite difference of the energy, largest component (O z)): 1.37e-5 Eh/bohr (plain central differences: 4.5e-6 at h=1e-3, 1.1e-5 at h=5e-4), tolerance 1e-7 Eh/bohr.

- setup alignment: real DUSK bug = no. This is not a DUSK bug. The gap between the analytic gradient and the finite difference comes from libxc's wPBEh exchange (the HSE06 exchange). Its energy has a kink near s = 1, so the energy is not smooth, and libxc's potential does not match the derivative of that energy. Both DUSK and pyscf use libxc, so both see it. DUSK's analytic gradient agrees with pyscf's to 1.1e-8, and pyscf's own finite difference shows the same offset (3.6e-6). The size of the gap depends on the grid (DUSK grid 5: 1.4e-5, grid 3: 8.7e-6, pyscf (300,1454): 3.6e-6), which fits grid points landing on either side of the kink. I did not try to make the two grids identical, because the kink is in the functional itself, not in the setup. The control functional HJS-PBE passes in both programs (2e-10 in DUSK, -3e-10 in pyscf). The semi-local gga_x_wpbeh,gga_c_pbe alone reproduces the gap in DUSK. Raising integral_threshold to 1e-14 or using jk=stored changes nothing, so integral screening is ruled out. Caveat: DUSK is built with libxc 6.2.2 and pyscf uses libxc 7.1.2. I ran the pointwise test only on 7.1.2. The same behaviour of the semi-local wPBEh part in DUSK suggests 6.2.2 has the same problem, but this was not checked pointwise. Recommendation: no change to DUSK. The finite-difference check should leave HSE06 / wPBEh out or give it a looser tolerance, as docs/user-guide.md section 12 already does.

- independent reproduction: real DUSK bug = no. This is not a DUSK bug. The report is right: the mismatch comes from the HSE06 energy in libxc, which has small jumps. DUSK's gradient is not the problem.

I checked this independently of both SCF codes. I evaluated the energy density e = rho*exc of libxc 7.1.2 (through pyscf's eval_xc, no molecule involved) along the reduced gradient s at fixed rho, with 300001 points for s from 0.001 to 3. hyb_gga_xc_hse06 has about 130 small jumps in e itself, not only in its derivative. They all sit at small s, between 0.007 and 0.02, which is where the density gradient is small, near nuclei and bond midpoints. Each jump is about 5e-7 of e. Examples:
- rho = 0.01: a jump of -7.2e-10 on e = -1.70e-3 at s = 0.0078.
- rho = 0.3: a jump of -6.7e-8 on e = -0.134 at the same s.

Away from these points the curve is smooth: a typical second difference is about 1e-14 at rho = 0.01 and 1e-12 at rho = 0.3. Near s = 0.0085, vsigma differs from a finite difference of e by a relative 5e4, so the jumps are in the energy.

The control hyb_gga_xc_hjs_pbe has a single kink of relative size 1e-8. That is about 50 times smaller and it is isolated, which fits its finite-difference check passing at 2e-10.

When the molecule moves by a step h of 1e-3 to 5e-4 bohr, some grid points cross these jumps. That puts noise of roughly 1e-8 Eh into the energy, which becomes about 1e-5 Eh/bohr in a central difference. This matches the reported 1.37e-5 and its dependence on h. pyscf showing 3.6e-6 on its own grid fits the same picture.

The analytic gradient agrees with pyscf to 1.1e-8. It is the derivative of the smooth formula, so it is the reliable number here. The finite difference is not.

Not done: no ORCA run, and DUSK's own libxc version was not confirmed to be 7.1.2. A small side observation: gga_x_wpbeh called with omega=0.11 also showed one kink at s = 1.0. It may be an edge effect of the sweep and was not followed up.

**Discrepancy G2** (water_pbe_g1 (PBE grid level 1), water_tpss_g2 (TPSS grid level 2), ch3_uks_b3lyp_g1 (UKS B3LYP grid level 1); all grid_response=true; torque, max abs component of sum_A R_A x g_A): 8.9e-5, 3.8e-5, 3.7e-5 Eh, tolerance 1e-5 Eh (DFT torque).

- setup alignment: real DUSK bug = no. This is not a DUSK bug. The reference value of 0 assumes the energy does not change when the whole molecule is rotated. That holds for HF, but not for a DFT energy on a quadrature grid whose angular spheres stay fixed in space. Once both sides describe the same quantity, the mismatch goes away: the correct reference for the torque is the rotational derivative of DUSK's own grid energy, dE/dtheta, and DUSK matches it to 3 to 4 significant figures. The torque also shrinks as the grid gets finer, by about a factor of 5000 from grid level 1 to level 5 for water/PBE. So the gradient is the exact derivative of an energy that depends on orientation only through the grid. The 1e-5 Eh tolerance only fits fine grids; levels 1 and 2 should either be held to a looser tolerance or have their torque compared against dE/dtheta. I did not rerun water_tpss_g2: same grid and same mechanism, and its torque of 3.8e-5 is in the same range.

- independent reproduction: real DUSK bug = no. This is not a DUSK bug. The torque check found nothing wrong with the gradient: it is the exact derivative of DUSK's DFT energy, and that energy really does depend on the molecule's orientation, because the Lebedev spheres keep a fixed orientation in space. At coarse grids (levels 1 and 2) that dependence is 1e-6 to 1e-5 Eh. The flag came only from the 1e-5 Eh torque tolerance, which was set with level 5 in mind (largest level-5 torque 9.6e-7). Fix the sweep, not DUSK: make the DFT torque tolerance depend on the grid level, or apply the check only at level 4 or 5.

Two independent checks:
(1) Finite difference under rigid rotation. I rotated the molecule about the origin by +-2e-3 rad about each of x, y and z and took dE/dtheta by central difference. It matches the analytic torque sum_A R_A x g_A to 8e-9 to 1.6e-8 in all three cases, which is O(d^2) truncation, against torques of 3.7e-5 to 8.9e-5. So the energy itself changes under rotation, and the gradient reports that change correctly.
(2) Analytic limit from the grid's symmetry. A Lebedev grid has octahedral symmetry, so a 90 deg rotation about z maps the grid onto itself. The energy should then not change, and it does not (1e-12 to 1e-13 Eh). A 0.65 rad rotation about x, which is not a symmetry of the grid, changes the energy by -4.3e-6 (water PBE g1), +6.8e-7 (water TPSS g2) and +1.5e-5 Eh (CH3 UKS B3LYP g1).
Together these show that the orientation dependence comes from the grid, at the size expected for coarse grids. The translational sums stay at 6e-15 to 1.5e-14, so the grid-response terms are consistent.

No third program (pyscf or ORCA) was run; the finite-difference check and the 90 deg symmetry check settle the question without one.

## special: 125 comparisons

All 125 comparisons are inside their tolerances. The tolerances were fixed before any number was computed. Reference is pyscf 2.15.1, given DUSK's own .gbs basis and its own ECP parsed from the .gbs file, except for D4, where the reference is ORCA 6.1.1 (DFTD4 V3.4.0). Largest |difference| per group:
- External fields (water dimer HF/PBE/B3LYP with second order on, CH3 UHF, HI with ECP): energy 7.9e-10 Eh, dipole 9.7e-8 au, <S^2> 3.3e-10.
- Point charges (HF, PBE, UHF, HI with ECP, a charge file plus an inline charge in bohr units): energy 1.0e-9 Eh, dipole 3.0e-8 au, <S^2> 1.8e-9.
- Stability: lowest orbital-Hessian eigenvalue against 4*lambda_min(A+B) (restricted) or 2*lambda_min(A+B) (unrestricted) from pyscf get_ab, 5 cases including RKS PBE and BS-UHF H2: 5.0e-8. Broken-symmetry UHF H2 at 2.0 A, by stability following and by broken_symmetry=45: energy 9.6e-10 Eh, <S^2> 1.0e-8.
- Second order on, off and SOSCF against pyscf (water B3LYP, CH3, NO UHF): energy 1.1e-9 Eh, <S^2> 1.1e-7. DUSK-to-DUSK spread at most 4.5e-13; this is consistency only and does not count as verification.
- Spin contamination (UHF NH2/CN/O2, UKS CN/O2, ROHF CH3/O2): energy 2.3e-8 Eh, <S^2> 4.7e-8 (ROHF exact).
- ECP (HI, AgH, AuH PBE, I atom UHF, CH3I): energy 1.5e-10 Eh, gradient 1.2e-9 Eh/bohr, dipole 4e-8.
- Linear dependence (def2-SVPD, thresholds 1e-7, 1e-2, 3e-3): number of MOs kept matches exactly; smallest kept S eigenvalue 1e-15; energy 1.2e-12 Eh.
- D4 against ORCA, 10 cases (PBE, B3LYP, PBE0, TPSS, r2SCAN, HF; NH4+ with charge +1; I-containing molecules; gly15): 4.9e-13 Eh. This also checks the EEQ charges indirectly.
- CE polarisation (separate program linking dusk.lib; water dimer and water + Na+ ion): E_pol 6.5e-12 Eh, molecular field 3e-11 au.
- examples/field_scan.exe (scan with the dusk::scan API, F_z 0 to 0.02): 3.8e-11 Eh.
- C API (c_api_demo): energy 2.4e-13, dE/dz(O) 1.0e-7 (printed to 8 decimals, normal convergence), callback-perturbed energy 3.5e-11, E_p 1.1e-11. c_tour PBE at default grid 3: 1.4e-7 Eh.
- gly15 (108 atoms, def2-SVP, def2-universal-jkfit on both sides): RI-JK HF 9.9e-10 Eh, RI-J PBE 6.2e-7 Eh (tolerance 2e-5).
- CLI with gradient=true plus a field exits 2 with the documented error.

Three problems were on the reference side and were fixed there (details in results.md):
1. pyscf's UHF stability Davidson missed the symmetry-breaking mode of H2. Fixed by starting from a HOMO/LUMO-mixed guess and checking the full A+B matrix.
2. pyscf's DIIS stalls when basis functions are projected out by canonical orthogonalisation. Fixed by level shift with DIIS off.
3. The first pyscf gly15 run filled the head node's /tmp root partition to 91 % with a 26 GB DF tensor. I removed the orphaned file left by the killed run, and the reruns used a work-directory TMPDIR.

**Not covered:** Not covered, or covered only indirectly:
- EEQ charges were not compared directly: there is no dftd4-python on the cluster, and ORCA does not print the charges. They are checked only through the D4 energies, including the charged NH4+ case, and by the repo's own dftd4-python test.
- ROHF stability and second-order ROHF: marked HIGHLY EXPERIMENTAL in trah.hpp, not run.
- Guess::Read, restarts, and the step halving of scan() on failure: every scan step converged, so halving never triggered.
- hessian_df, check_hessian, confirm_convergence, and rescues/damping/level_shift solver paths.
- Gradients with fields or point charges: DUSK throws by design, and the CLI error was checked.
- Field and point charges combined in one run.
- The C API functions dusk_add_electric_field, dusk_add_point_charges, dusk_add_one_electron and dusk_set_guess_from: only c_api_demo (run, gradient, callback) and c_tour were exercised, but the same C++ paths are covered through the CLI.
- CE in the CLI: not available there; checked through a separate program built against dusk.lib, D:\dusk_sweep\special\ce\ce_check.cpp.
- Lowest Hessian eigenvalue at a saddle point: DUSK reports it only at the final point.
- Larger systems were limited to gly15.

