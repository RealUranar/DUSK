# Tolerances of the nuclear-gradient sweep (written 2026-12-04, before any number was computed)

Fixed before the first DUSK or pyscf run; not changed after seeing numbers. A value outside its tolerance is
reported as a discrepancy (after ruling out a setup mismatch on the sweep's side).

Settings that make the two programs comparable (both sides):
* geometries in bohr (`units=bohr`; pyscf `unit="Bohr"`), the same numbers in both inputs;
* orbital and fitting basis: DUSK's `data/basis/*.gbs`, read into pyscf by the parser of `tools/gen_pyscf_orca_refs.py`;
  def2 ECPs: DUSK `ecp=auto` (from the .gbs), pyscf its built-in `def2-svp` ECP;
* SCF: DUSK `convergence=tight` with `conv_energy=1e-11 conv_commutator=1e-9 conv_gradient=1e-8
  conv_density_rms=1e-10 conv_density_max=1e-9`; pyscf `conv_tol=1e-12, conv_tol_grad=1e-9, direct_scf_tol=1e-14`;
* DFT: DUSK grid level 5 (unpruned, its finest), `grid_response=true` unless the case says otherwise;
  pyscf unpruned (300, 1454) per atom ((200, 1454) for alanine), `small_rho_cutoff=0`, `grid_response=True` to match
  (`False` where DUSK has `grid_response=false`). The grids are NOT identical (DUSK: Mura-Knowles radial x Lebedev,
  Becke partition); the comparison is between two converged-grid results;
* functionals: the libxc names of DUSK's aliases (`src/dft/xc.cpp`), given to pyscf as the same libxc strings;
* RI: `aux_basis=def2-universal-jkfit` in DUSK, the same .gbs as pyscf `density_fit(auxbasis=...)`.

| quantity | tolerance | why |
|---|---|---|
| HF energy vs pyscf, exact integrals (with or without ECP) | 1e-8 Eh | same model and integrals; SCF converged far below |
| HF energy vs pyscf, RI-JK, same aux basis | 1e-7 Eh | same fitted model; fitting implemented independently |
| DFT energy vs pyscf (exact or RI-J/RI-JK) | 1e-6 Eh | different converged grids (DUSK level 5 vs pyscf (300,1454)) |
| wB97X/CAM/HSE energy vs pyscf with RI | 1e-5 Eh | pyscf fits full- and long-range K separately, DUSK fits short-range K with the erfc metric: a different approximation of the same energy |
| HF gradient vs pyscf, exact or RI (same aux), with or without ECP (max abs component) | 1e-7 Eh/bohr | same model; error of the order of the remaining orbital gradient (commutator 1e-9) and of integral screening |
| DFT gradient vs pyscf, every functional family, exact or RI (max abs component) | 1e-6 Eh/bohr | grid error at converged grids (docs: level 5 within 3e-7 of a (400,5810) grid for wB97X, 8e-8 for TPSS) |
| DFT gradient vs pyscf, grid_response=false on both sides | 1e-6 Eh/bohr | same reason |
| DUSK analytic vs DUSK central finite difference, Richardson of h = 1e-3 and 5e-4 bohr (max abs component), HF and DFT with grid_response=true on any grid level | 1e-7 Eh/bohr | the analytic gradient is the exact derivative of the energy DUSK computes; Richardson leaves O(h^4) ~ 1e-12; energy noise 1e-12 Eh / 1e-3 bohr ~ 1e-9; 1e-7 leaves room for SCF convergence |
| translational invariance: max over x,y,z of abs(sum over atoms), HF, and DFT with grid_response=true | 1e-8 Eh/bohr | zero for any density matrix (each derivative integral and the moving grid are translation invariant); only integral and quadrature round-off remain |
| translational sum, DFT with grid_response=false | reported, no tolerance | not zero by construction (fixed weights) |
| rotational invariance, torque max abs component of sum_A R_A x g_A, HF (with or without ECP, RI) | 1e-7 Eh | zero for a stationary rotation-invariant energy; gradient error ~1e-8 times R up to ~10 bohr |
| torque, DFT | 1e-5 Eh | Lebedev spheres keep their orientation in space: rotation invariance only to grid accuracy (docs section 12) |
| rotated molecule: gradient of the rotated geometry rotated back vs unrotated gradient (max abs component), HF | 1e-7 Eh/bohr | same as HF vs pyscf |
| rotated molecule, DFT (grid level 5) | 1e-6 Eh/bohr | grid orientation, as for DFT vs pyscf |
| driver refuses an unsupported gradient (field, point charges, ROHF, VV10, not converged) | must exit 2 with an error, no gradient | docs section 12: never returns an approximate gradient |

Not compared by design: plain central differences at a single step (printed for information only); DUSK vs DUSK
comparisons (finite differences, rotation, translation) verify internal consistency, not correctness of the model;
the correctness of the model is the pyscf column.
