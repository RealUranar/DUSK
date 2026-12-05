# Double hybrids (2026-12-04)

Usage: [user-guide.md](user-guide.md), section 4, "Double hybrids". Code: `dh_table` in `src/dft/xc.cpp` (SCF part),
`double_hybrid` in `src/post/mp2.cpp` (MP2 part), tests in `tests/test_dh.cpp`, references from `tools/gen_dh_refs.py`.

    E = E_SCF + c_os E_MP2(opposite spin) + c_ss E_MP2(same spin) [+ E_D4]
    E_SCF = ax E_x(HF) + sum_k w_k E_k(semi-local, libxc) + J + one-electron + nuclear, converged self-consistently

The MP2 energies use the converged KS orbitals and eigenvalues, without a singles term (as ORCA, pyscf, psi4); frozen
core by default the chemical core (H-He 0, Li-Ne 1, Na-Ar 5 orbitals per atom; heavier atoms need `frozen_core`).

## Parameters and sources

libxc (6.2.2 here, 7.1.2 in pyscf 2.15.1) has no double hybrids, so each one is built from libxc components with
weights (and, for PWPB95, libxc external parameters). Every set was checked against ORCA 6.1.1's printout (ScalHFX,
ScalDFX, ScalDFC, "Perturbative correction", "Scaling for aa/bb / ab pairs") and, where it has the functional, psi4's
`dh_functionals.py` (master, 2026-12-05).

| method | ax | semi-local exchange | semi-local correlation | c_os | c_ss | source |
|---|---|---|---|---|---|---|
| `b2plyp` | 0.53 | 0.47 B88 | 0.73 LYP | 0.27 | 0.27 | Grimme, J. Chem. Phys. 124, 034108 (2006) |
| `b2gp-plyp` | 0.65 | 0.35 B88 | 0.64 LYP | 0.36 | 0.36 | Karton et al., J. Phys. Chem. A 112, 12868 (2008) |
| `mpw2plyp` | 0.55 | 0.45 mPW91 | 0.75 LYP | 0.25 | 0.25 | Schwabe, Grimme, Phys. Chem. Chem. Phys. 8, 4398 (2006) |
| `dsd-pbep86` | 0.72 | 0.28 PBE | 0.44 P86 (PZ81) | 0.51 | 0.36 | Kozuch, Martin, J. Comput. Chem. 34, 2327 (2013), the set fitted without dispersion |
| `revdsd-pbep86-d4` | 0.69 | 0.31 PBE | 0.4224 P86 (PZ81) | 0.5935 | 0.0566 | Santra, Sylvetsky, Martin, J. Phys. Chem. A 123, 5129 (2019); PZ81 row of Table 1 of arXiv:2211.03105; D4 s6 0.5917, s8 0, a1 0.371, a2 4.201, s9 1 |
| `pwpb95` | 0.50 | 0.50 mPW91 (bt 0.00444, alpha 0.32620/X2S^2, expo 3.7868) | 0.731 B95 (css 0.03241, copp 0.00250) | 0.269 | 0 | Goerigk, Grimme, J. Chem. Theory Comput. 7, 291 (2011) |
| `pbe0-dh` | 0.5 | 0.5 PBE | 0.875 PBE | 0.125 | 0.125 | Bremond, Adamo, J. Chem. Phys. 135, 024106 (2011) |
| `pbe-qidh` | 3^(-1/3) = 0.693361 | 1 - ax PBE | 2/3 PBE | 1/3 | 1/3 | Bremond, Sancho-Garcia, Perez-Jimenez, Adamo, J. Chem. Phys. 141, 031101 (2014) |

libxc ids: B88 `gga_x_b88`, LYP `gga_c_lyp`, mPW91 `gga_x_mpw91` (Adamo-Barone, libxc's defaults 0.00426 / 100 / 3.72
except in PWPB95), PBE `gga_x_pbe` / `gga_c_pbe`, P86 `gga_c_p86` (on PZ81 local correlation), B95 `mgga_c_bc95`. The
PWPB95 parameters are those psi4 sets on the same libxc functionals (libxc's PW6B95 uses the same form with 0.00538,
1.7382/X2S^2, 3.8901, 0.03668, 0.00262). The papers themselves were not at hand: the numbers are the ones the papers
are cited for by ORCA and psi4, which agree with each other and with the energies below. Other double hybrids
(XYG3, DSD-BLYP, the D3BJ-fitted DSD sets, PTPSS, ...) are refused by name.

Two places where DUSK and ORCA define a functional differently (both measured, water def2-SVP):

1. **P86.** ORCA's P86 is the P86 gradient correction on VWN5 local correlation (libxc `gga_c_p86vwn`): pyscf with
   `0.72*HF + 0.28*GGA_X_PBE, 0.44*GGA_C_P86VWN` on (150, 974) gives -76.11622547571 Eh, ORCA's DSD-PBEP86 SCF part is
   -76.11622547462; with `GGA_C_P86` (PZ81) pyscf gives -76.11429074651, 1.93e-3 Eh away. This is kept in the repository:
   `tools/gen_dh_refs.py --p86vwn` runs the DSD cases in pyscf with `gga_c_p86vwn` and dh_table's weights
   (`tests/ref/dh_p86vwn.inc`), and the fast test "dh: the DSD parameters of dh_table give ORCA's DSD energies ..."
   asserts ORCA's SCF part (2e-5 Eh) and, scaled by dh_table's c_os and c_ss, ORCA's MP2 part (1e-6 Eh). ORCA's
   parameters were entered independently, so this ties ax, the P86 weight and the scalings of `dsd-pbep86` and
   `revdsd-pbep86-d4` to them (results below). The parametrisations used
   PZ81-P86 (Gaussian, Q-Chem; arXiv:2211.03105 discusses this and gives a separately fitted VWN5 set for revDSD), and
   so do psi4 and DUSK. ORCA's DSD-PBEP86 and revDSD-PBEP86-D4/2021 are therefore not DUSK's: 1.9e-3 / 1.4e-3 Eh
   (water / CH3), reported in the test, not asserted.
2. **PBE-QIDH.** ORCA uses 0.69 / 0.31 / 0.67 / 0.33 (rounded); DUSK the defining ax = 3^(-1/3), c = 1/3. The ORCA
   reference is run with `ScalHFX`, `ScalDFX`, `ScalDFC`, `ScalLDAC`, `ScalMP2C` set to the exact values.

Also: ORCA's PBE constants are rounded (mu 0.21952, beta 0.066725); the ORCA references set libxc's (`XMuePBE`,
`CBetaPBE`), as `tools/gen_pyscf_orca_refs.py` does.

## Verification

Water and the methyl radical (UKS), def2-SVP; MP2 part exact or with def2-svp-rifit (= def2-SVP/C). DUSK on grid level 5
with 400 radial points, `Convergence::tight()`; pyscf 2.15.1 on (400, 1454) unpruned (`grids.cutoff = 1e-300`, both
grids converged, which is what "matched" means here: the grids are not point-for-point the same, but both are converged
far below the tolerance, as docs/crosscheck.md found for this pair of settings);
ORCA 6.1.1 with DefGrid3, AngularGrid 7, IntAcc 8, NoRI NoCOSX for the SCF part. Tolerances fixed before the references
were computed: pyscf SCF part 1e-6 Eh, unscaled MP2 parts 1e-8 Eh; ORCA total 2e-5 Eh, scaled MP2 part 1e-6 Eh, D4
1e-7 Eh. Test "slow-dh: double hybrids against pyscf (matched grids) and ORCA 6.1.1" (14 cases, 1.5-2.5 min), DUSK minus
reference, Eh (Windows, 2026-12-05):

| case | pyscf SCF part | pyscf MP2 os | pyscf MP2 ss | ORCA total | ORCA MP2 part | ORCA D4 |
|---|---|---|---|---|---|---|
| water B2PLYP | 1.3e-9 | 2.0e-11 | 9.8e-13 | 5.3e-9 | -3.5e-9 | |
| water B2GP-PLYP | 9.5e-10 | 1.8e-10 | 7.2e-11 | -2.8e-9 | -9.3e-9 | |
| water mPW2PLYP | 1.2e-9 | 2.6e-11 | 2.4e-12 | 4.0e-9 | -2.4e-10 | |
| water DSD-PBEP86 | 1.3e-8 | 1.8e-10 | 8.5e-11 | (1.93e-3, P86) | (-8.0e-6) | |
| water revDSD-PBEP86-D4 | 9.5e-9 | 2.3e-10 | 8.7e-11 | (1.85e-3, P86) | (-7.7e-6) | -7.0e-8 |
| water PWPB95 | 1.4e-9 | -2.1e-9 | -1.4e-9 | -1.2e-8 | -5.2e-9 | |
| water PBE0-DH | 1.4e-9 | -2.4e-9 | -1.5e-9 | 6.7e-9 | -4.7e-10 | |
| water PBE-QIDH | 8.6e-10 | 1.6e-10 | 6.1e-11 | -2.6e-10 | -3.1e-9 | |
| water B2PLYP, RI | 1.3e-9 | 2.0e-11 | 8.7e-13 | 5.3e-9 | -3.9e-9 | |
| water DSD-PBEP86, RI | 1.3e-8 | 1.8e-10 | 8.5e-11 | (1.93e-3, P86) | (-8.0e-6) | |
| CH3 B2PLYP | 3.8e-10 | -2.7e-11 | 2.8e-11 | 2.4e-10 | 2.5e-9 | |
| CH3 DSD-PBEP86 | -8.1e-9 | 1.0e-10 | 3.8e-11 | (1.36e-3, P86) | (-1.8e-5) | |
| CH3 PWPB95 | 4.1e-10 | 8.8e-11 | 1.7e-10 | -5.2e-9 | 7.4e-10 | |
| CH3 B2PLYP, RI | 3.8e-10 | -2.7e-11 | 2.8e-11 | 2.4e-10 | 1.6e-9 | |

All asserted differences pass; the largest against pyscf are 1.3e-8 Eh (SCF part, DSD-PBEP86) and 2.4e-9 Eh (MP2
parts), against ORCA on its own grid 1.2e-8 Eh (total) and 9.3e-9 Eh (MP2 part). Values in brackets: ORCA's DSD
functionals use another P86 (see above), reported only. The D4 of revDSD-PBEP86-D4 is 7e-8 Eh from ORCA's
(-1.64258e-4 Eh): DUSK's D4 agrees with dftd4-python to 5e-15 Eh (`tests/ref/d4_ref.json`), so this is ORCA's D4
implementation, within the fixed 1e-7.

Fast tests ("dh: ..."): the parameter table (exact-exchange sum rule ax + w_x = 1 for all), the total as the sum of its
parts, the MP2 part = `mp2(..., {.relaxed = false})` on the KS reference (and its energies-only path the same numbers), RI MP2 part within 1e-4 Eh of the exact one,
the D4 of revDSD-PBEP86-D4 = `d4_dispersion` with its parameters, an RI-JK SCF part, and the refusals (gradient,
response products, relaxed MP2 density, CCSD on a DH reference, `double_hybrid` on B3LYP, bad frozen core, XYG3,
revDSD without its D4, DSD-BLYP, B2K-PLYP, PTPSS). `tools/check_dusk_cli.py ... M` runs the pyscf cases through
`dusk_cli` (section M: the same tolerances, and `energy` = `double_hybrid.e_total`; `post`, `density`, `gradient` and
D4 on revDSD or, without `d4_functional`, on DSD-PBEP86 refused; `method=b2gp-plyp dispersion=d4` finds `b2gpplyp`):
20 runs, 63 checks, none failed (2026-12-05).

ORCA's own DSD energies with ORCA's P86 (fast test "dh: the DSD parameters of dh_table give ORCA's DSD energies ...",
pyscf with `gga_c_p86vwn` and dh_table's weights minus ORCA, Eh; fixed tolerances 2e-5 and 1e-6 as for the other ORCA
rows): water DSD-PBEP86 SCF part 3.4e-10, MP2 part 4.8e-9; water revDSD-PBEP86-D4 1.7e-9, 3.6e-9; water DSD-PBEP86 RI
4.3e-10, 4.7e-9; CH3 DSD-PBEP86 -1.0e-10, 3.5e-10. So the 2e-3 Eh above is the P86 alone, and ax, the P86 weight,
c_os and c_ss of both DSD rows equal ORCA's.

## Not done (shortcuts in the code)

- Gradients, relaxed densities and response properties of double hybrids: refused (`SCF::gradient`,
  `response_products`, `mp2(..., {.relaxed = true})`); they need the MP2 Z-vector on the KS reference with the XC kernel.
- Automatic frozen core beyond Ar (ORCA's table for K-Rn and ECP cores): `frozen_core` must be given.
- The MP2 part is DUSK's plain O(N^5) MP2 (energies only: no amplitudes or density kept, `MP2Options::density = false`;
  the MO integral blocks in memory or on disk) or the RI-MP2 of `df_correlation`: fine for small molecules, no
  batching for large ones.
