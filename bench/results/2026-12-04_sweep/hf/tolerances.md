# HF correctness sweep: tolerances (fixed 2026-12-04, before any number was computed)

DUSK = `dusk_cli.exe` of worktree wf_e1fcca6e-9da-1 (dd44b93), `convergence=tight`, 8 threads.
References: pyscf 2.15.1 (conv_tol 1e-12, conv_tol_grad 1e-9, built-in basis and ECP data, spherical functions)
and ORCA 6.1.1 (VeryTightSCF, NoRI or RIJK def2/JK). Basis sets not shipped with DUSK (6-31G*, def2-QZVP,
aug-cc-pVDZ) are written to Gaussian-94 files from pyscf's data, so for those the basis data is shared by both
sides (the integrals and the SCF are not). Every basis is spherical on both sides.

| quantity | reference | tolerance | why |
|---|---|---|---|
| total energy, exact J/K (stored, direct, auto) | pyscf | 1e-8 Eh (abs) | same model, same basis data, analytic integrals, both converged to <1e-11 Eh |
| total energy, ECP elements | pyscf, ORCA | 1e-7 Eh vs pyscf | ECP integrals use quadrature in libcint (and possibly in BITE) |
| total energy, RI (def2-universal-jkfit on both sides, J and K fitted, Coulomb metric) | pyscf density_fit | 1e-7 Eh | same model; fitting adds conditioning noise |
| RI fitting error E(RI)-E(exact) of DUSK vs that of pyscf | pyscf | 1e-7 Eh | follows from the line above |
| total energy | ORCA | 1e-6 Eh | independent code with its own integral cutoffs and ECP integration, printed to 1e-12 |
| energy components: nuclear repulsion | pyscf | 1e-9 Eh | geometry and bohr constant only |
| energy components: one-electron, two-electron (coulomb+exchange) | pyscf | 1e-7 Eh | first order in the density error, larger than the energy error |
| occupied orbital energies (max over all occupied, per spin) and LUMO, RHF/UHF | pyscf | 1e-6 Eh | linear in the density error |
| HOMO, LUMO, RHF/UHF | ORCA | 1e-5 Eh | ORCA prints 6 decimals in Eh |
| ROHF orbital energies | none | not compared | canonicalisation of ROHF orbitals is convention dependent |
| <S^2>, UHF | pyscf | 1e-6 | function of the converged orbitals |
| <S^2>, UHF | ORCA | 1e-4 | printed precision |
| <S^2>, RHF/ROHF | exact S(S+1) and pyscf | 1e-10 | exact by construction |
| dipole components (au, about the coordinate origin, nuclear charges Z - ECP core) | pyscf | 1e-6 au | density-linear property |
| dipole components, neutral molecules only (ORCA's origin is the centre of mass) | ORCA | 1e-4 au | printed precision (5 decimals) |
| Mulliken charges (max abs over atoms) | pyscf | 1e-6 e | density-linear property, same basis |
| Mulliken charges (max abs over atoms) | ORCA | 1e-5 e | printed precision (6 decimals) |
| smallest overlap eigenvalue | pyscf | 1e-8 relative | overlap integrals only |
| nbf, nmo (after linear-dependence removal with the same threshold) | pyscf | exact | |
| broken-symmetry / UHF stability: energy of the lowest UHF solution each program finds | pyscf (stability-followed) | 1e-8 Eh if same solution; otherwise report which is lower | |
| DUSK at default `convergence=normal` vs pyscf tight | pyscf | 1e-6 Eh energy, 1e-4 au dipole | checks the default preset, not the model |
| basis data: pyscf built-in basis vs pyscf with DUSK's .gbs file (diagnostic, not DUSK code) | pyscf | 1e-8 Eh | a difference means a different basis-set version in DUSK's data files |

Rules: these values are not changed after numbers are seen. A value outside is a discrepancy; a setup mismatch on
my side (basis file, convergence, different SCF solution, linear dependence threshold) is ruled out before it is
reported. DUSK vs DUSK comparisons (direct vs stored) are listed but do not count as verification.
