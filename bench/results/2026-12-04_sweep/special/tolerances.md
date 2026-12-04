# Tolerances of the "special" correctness sweep (fixed 2026-12-04, BEFORE any number was computed)

DUSK = `dusk_cli.exe` of worktree wf_e1fcca6e-9da-1 (dd44b93) unless a row says otherwise.
DUSK runs: convergence=tight, integral_threshold=1e-14, grid=5 for DFT (unless the row tests a default).
pyscf 2.15.1: DUSK's own data/basis/*.gbs, conv_tol 1e-12, direct_scf_tol 1e-14, DFT grid (150, 974) unpruned,
small_rho_cutoff 0, libxc names of DUSK's aliases. ORCA 6.1.1 only for D4.
A comparison passes when |DUSK - reference| <= tolerance. Nothing here is changed after numbers are seen.

| Quantity | Tolerance | Why |
|---|---|---|
| HF / UHF / ROHF energy, exact integrals, no ECP, no grid | 1e-8 Eh | same model, same basis, same integrals; both converged far below this |
| same, with an external field or point charges | 1e-8 Eh | the field / charge terms are one-electron integrals, exact on both sides |
| HF energy with an ECP | 1e-7 Eh | ECP integrals are evaluated by different (partly numerical) schemes in the two codes |
| DFT energy, DUSK grid 5 vs pyscf (150, 974) | 5e-6 Eh | grids differ; same value as docs/crosscheck.md for small molecules |
| DFT energy, DUSK default grid 3 (C API c_tour) vs pyscf (150, 974) | 1e-5 Eh | default grid, coarser |
| dipole component, HF (no grid) | 1e-6 au | density converged to ~1e-8; dipole is first order in the density |
| dipole component, DFT (grid) | 1e-5 au | grid noise in the density |
| <S^2> UHF | 1e-6 | first order in the orbitals, converged tightly |
| <S^2> UKS (grid) | 1e-5 | grid noise in the orbitals |
| <S^2> ROHF | 1e-8 | exact S(S+1) by construction |
| lowest orbital-Hessian eigenvalue (stability) vs 4 lambda_min(A+B) restricted / 2 lambda_min(A+B) unrestricted from pyscf get_ab (DUSK's convention, src/scf/trah.hpp: Hessian of E(kappa), factor 4 restricted, 2 per spin unrestricted) | 1e-4 Eh | DUSK's Davidson stops at residual 1e-3 (eigenvalue error ~ r^2/gap) |
| broken-symmetry UHF energy (stability following / broken_symmetry) vs pyscf UHF after its stability loop | 1e-8 Eh | same stationary point if both find it; a different solution is a discrepancy to explain |
| second-order (TRAH) or SOSCF energy vs pyscf | same as the method's energy row | solver must not change the converged solution |
| field scan points (examples/field_scan.exe, default options: convergence normal, threshold 1e-12) | 1e-7 Eh | default (normal) convergence |
| C API demo (default options): RHF energy, callback-perturbed energy | 1e-7 Eh | default (normal) convergence |
| C API demo: dE/dz(O) printed to 8 decimals, default convergence | 1e-5 Eh/bohr | gradient error is first order in the residual orbital gradient of a normal-convergence run |
| C API demo: perturbation term E_p | 1e-8 Eh | quadratic in D00 |
| nuclear gradient, HF with ECP, tight convergence | 1e-6 Eh/bohr (max abs component) | ECP derivative integrals differ in scheme; tight convergence |
| smallest kept overlap eigenvalue | 1e-10 relative | same overlap matrix, diagonalised |
| number of MOs kept (canonical orthogonalisation at the same threshold) | exact | |
| energy with projected linear dependencies (same threshold both sides) | 1e-8 Eh | same reduced space |
| D4 dispersion energy vs ORCA 6.1.1 D4 | 1e-7 Eh | same model and parameters; ORCA's print precision and possible parameter-version drift |
| CE polarisation energy (DUSK formula with DUSK's alpha table) vs pyscf fields of the monomer RHF densities | 1e-8 Eh | fields are one-electron properties; tight convergence |
| electric field at a point from a monomer density | 1e-7 au | same |
| gly15 RHF, RI-JK def2-universal-jkfit on both sides | 1e-6 Eh | same fitted model; 1000 basis functions, screening differences |
| gly15 PBE, RI-J def2-universal-jkfit both sides, DUSK grid 5 vs pyscf (150, 974) | 2e-5 Eh | grid error is extensive (108 atoms) |
| CLI error behaviour (gradient with a field) | must exit 2 with an error, no numbers | documented: gradient throws with a non-zero perturbation |

DUSK-vs-DUSK consistency (second order on vs off, file vs inline point charges) is reported in results.md but does not
count as a verification; each of those runs is also compared with pyscf on its own.
