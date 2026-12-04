# Tolerances of the densities/properties sweep (written 2026-12-04 before any number was computed; not changed afterwards)

Quantities: dipole moment (a.u., nuclear + electronic, about the coordinate origin; each comparison is the largest
absolute difference over x, y, z) and Mulliken charges (e, each comparison is the largest absolute difference over
the atoms). Energies are compared only as a setup check (same SCF solution, same frozen core, same model).

All DUSK runs: `convergence` thresholds conv_energy=1e-11, conv_commutator=1e-9, conv_gradient=1e-8,
conv_density_rms=1e-10, conv_density_max=1e-9; cc_conv_energy=1e-12, cc_conv_residual=1e-11; exact J/K
(no aux basis); DFT grid=5. pyscf: conv_tol 1e-12, conv_tol_grad 1e-9, CC conv_tol 1e-12 / conv_tol_normt 1e-10,
Lambda tol 1e-11; DFT grid (150, 974) unpruned. Basis: DUSK's own data/basis/*.gbs read by pyscf (identical numbers);
ORCA: its built-in def2-SVP (only def2-SVP cases go to ORCA).

| quantity | reference | tolerance | why |
|---|---|---|---|
| SCF energy, post-HF correlation energy (setup check) | pyscf, same model | 1e-8 Eh | same model and integrals, both converged far below |
| HF / ROHF / UHF SCF dipole | pyscf `make_rdm1` | 1e-6 a.u. | same model and integrals; first order in the residual density error (commutator 1e-9) |
| HF SCF Mulliken | pyscf | 1e-6 e | as above |
| DFT SCF dipole | pyscf (150,974) vs DUSK grid 5 | 2e-5 a.u. | different quadratures: density error of a converged grid ~1e-6, dipole is r-weighted |
| DFT SCF Mulliken | pyscf | 2e-5 e | as above |
| unrelaxed MP2 / CCSD / CCSD(T) dipole | pyscf `make_rdm1(ao_repr=True)`; (T): `ccsd_t_rdm_slow` / `uccsd_t_rdm` `_gamma1_intermediates(for_grad=True)` (invariant (T)) or `for_grad=False` (DUSK triples_invariant=false) | 1e-6 a.u. | same model and integrals; amplitudes and Lambda converged to <=1e-10 |
| unrelaxed MP2 / CCSD / CCSD(T) Mulliken | pyscf | 1e-6 e | as above |
| relaxed MP2 / CCSD / CCSD(T) dipole | pyscf energy finite difference, operator r_k (origin 0) in the SCF hcore, full SCF + post-HF re-run, steps 2e-3 and 1e-3, Richardson | 2e-6 a.u. | FD noise: energy noise ~1e-11 / h=1e-3 times Richardson factor ~1.7, plus CC energy linear in amplitude error (normt 1e-10) |
| relaxed MP2 / CCSD / CCSD(T) Mulliken | pyscf energy finite difference with operator M_A = (P_A S + S P_A)/2 in the SCF hcore (dE/dlambda = Tr(D M_A) = Mulliken population of atom A), same steps | 2e-6 e | as above |
| relaxed MP2 dipole / Mulliken | ORCA 6.1.1 `%mp2 density relaxed` (dipole as printed; Mulliken from its density via orca_2json) | 2e-6 | independent program, same basis, ORCA prints 9 decimals; VeryTightSCF |
| unrelaxed MP3 / MP4(SDQ) / MP4 dipole / Mulliken | ORCA 6.1.1 AutoCI `%autoci density unrelaxed` (DUSK's definition by design) | 2e-6 | as above (DUSK user guide claims 8e-7 for water/OH) |
| unrelaxed CCSD(T) dipole / Mulliken | ORCA 6.1.1 AUTOCI-CCSD(T) unrelaxed | 2e-6 | third program for the invariant (T) density |
| relaxed dipole vs DUSK's own field finite difference (internal) | DUSK energies with `field=`, central differences at h=2e-3 and 1e-3 a.u., Richardson; mu = -dE/dF | 2e-6 a.u. (Richardson value); raw central differences listed, not asserted | consistency only, DUSK vs DUSK: not counted as verification |

A difference above its tolerance is a discrepancy. A reference that fails is reported as a failure, not dropped.
