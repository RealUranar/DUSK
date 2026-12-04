# DFT energy sweep: tolerances (written 2026-12-04 before any number was computed; not to be changed afterwards)

DUSK: `dusk_cli.exe` of worktree wf_e1fcca6e-9da-1 (dd44b93), libxc 6.2.2 (FetchContent in CMakeLists.txt).
References: pyscf 2.15.1 (libxc 7.x, its own build) and ORCA 6.1.1 on the AKL007 head node.
Basis def2-SVP everywhere (DUSK data/basis/def2-svp.gbs, pyscf's internal def2-svp, ORCA's def2-SVP).
Geometries: water (bench/geom/water.xyz), OH radical (O-H 0.97 A, doublet), alanine (tests/ref/geom/alanine.xyz).

Converged grids: DUSK `grid=5 radial_points=300` (1454 Lebedev, unpruned, Mura-Knowles radial, Becke partition),
VV10 on `nl_grid=3`. pyscf `atom_grid=(300,1454)`, `prune=None`, VV10 `nlcgrids=(75,302)`. SCF converged tightly
on both sides (DUSK `convergence=tight`, pyscf conv_tol 1e-11, conv_tol_grad 1e-7).

| quantity | tolerance | why |
|---|---|---|
| HF total energy (one per molecule) | 1e-8 Eh | same model, basis and geometry: a setup check (basis file, geometry, units, spherical functions) |
| DFT total energy, converged grids, DUSK vs pyscf (RKS and UKS) | 1e-6 Eh | same functional (same libxc ids), same integrals; both grids converged; the residue is quadrature and SCF convergence |
| <S^2> (UKS) | 1e-6 | same converged determinant |
| HOMO orbital energy (water) | 1e-6 Eh | same converged orbitals; eigenvalues are first order in the density error |
| dipole components (alanine), au | 1e-5 | first-order property of the density, converged grids |
| DFT total energy vs ORCA, named functionals (ORCA DefGrid3, no RI, no COSX) | 5e-5 Eh | ORCA's own grids are not converged to 1e-6; this tests the functional definitions behind the names (VWN variant, exchange fraction, omega, VV10 b and C), whose errors are 1e-4 Eh and larger |
| D4 dispersion energy vs ORCA's D4 | 1e-7 Eh | same model and published parameters (bj-eeq-atm); ORCA prints 1e-10 |
| default grid (`grid=3`) DUSK vs converged pyscf, water | 5e-5 Eh | not a correctness check: an assessment of the default grid's error (0.03 kcal/mol per small molecule) |
| default grid (`grid=3`) DUSK vs converged pyscf, alanine | 1e-4 Eh | same, 13 atoms |

A value outside its tolerance is a discrepancy. Before it is reported, a setup mismatch on the sweep's side is ruled
out (basis, grid, functional string, convergence, different SCF solution, libxc version 6.2.2 vs 7.x).
DUSK vs DUSK comparisons (alias vs libxc string, grid level vs grid level) are listed for information only and are
not counted as verification.
