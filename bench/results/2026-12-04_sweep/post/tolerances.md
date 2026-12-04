# Tolerances of the correlated-energy sweep (written 2026-12-04 before any reference or DUSK number was computed)

DUSK: `dusk_cli` of worktree wf_e1fcca6e-9da-1 (dd44b93), Windows release build. References: pyscf 2.15.1 and ORCA 6.1.1
on the AKL007 head node. Every program uses DUSK's own basis files (`data/basis/*.gbs`: pyscf through its Gaussian94
parser, ORCA through `%basis NewGTO` blocks written from the same file), spherical functions, the same geometry
(angstrom, converted with the same factor), and the same frozen-core count (lowest k spatial orbitals per spin;
ORCA: checked from its output). SCF converged tightly on all sides (DUSK: `convergence=tight conv_energy=1e-11
conv_commutator=1e-9`; pyscf: conv_tol 1e-12, conv_tol_grad 1e-8; ORCA: VeryTightSCF with TolE 1e-11, TolRMSP 1e-10,
TolMaxP 1e-9). CC equations: DUSK defaults (energy 1e-11, residual 1e-10); pyscf conv_tol 1e-12, conv_tol_normt 1e-10.

| Quantity | Reference | Tolerance | Why |
|---|---|---|---|
| E_HF (RHF, UHF) | pyscf | 1e-8 Eh | same model, same basis file, exact integrals, both SCFs converged far below this |
| E_HF | ORCA | 1e-8 Eh | same as above; ORCA integral thresholds of VeryTightSCF are 1e-12 |
| MP2 E_corr, E_ss, E_os (RHF, UHF, frozen core 0/k) | pyscf | 1e-8 Eh | same model and integrals, non-iterative |
| MP3 E3, MP4 E4(SDQ), E4(T), E_corr (RHF, UHF) | ORCA AutoCI | 1e-8 Eh | same model and basis, non-iterative; ORCA's SCF converged as above |
| E2 inside mp3/mp4 | pyscf MP2 | 1e-8 Eh | same quantity as MP2 |
| CCSD E_corr (RHF, UHF) | pyscf | 1e-8 Eh | same model; both sides converge the residual to 1e-10, the energy error is quadratic in it |
| (T) E_triples (RHF, UHF) | pyscf | 1e-8 Eh | same model, amplitudes converged as above |
| DF-MP2, DF-CCSD, DF-(T) with a def2-*-RIFIT file | pyscf (dfmp2 / dfump2 / dfccsd / dfuccsd, Coulomb metric, same aux file) | 1e-8 Eh | identical fitting functions and metric; only rounding and convergence remain |
| naux | pyscf | exact | same aux file must give the same count |
| DF-MP2 / DF-CCSD(T) with corr_aux=autoaux | pyscf with `pyscf.df.autoaux` | 1e-7 Eh, naux exact | both claim to implement AutoAux (Stoychev 2017); if naux differs the generators differ and the energy comparison is void (reported as a definition difference, not as a pass) |
| lmp2 / lccsd / lccsd(t) at lno_threshold=0 (exact integrals or with corr_aux) | pyscf canonical (or DF canonical with the same aux) | 1e-8 Eh | documented to reproduce the canonical result exactly |
| lmp2 / lccsd / lccsd(t) e_mp2_full | pyscf canonical MP2 (or DF-MP2) | 1e-8 Eh | is the canonical MP2 used for the correction |
| lmp2 e_mp2, lccsd e_ccsd_corrected, lccsd(t) e_triples at lno_threshold 1e-6 / 1e-7 | pyscf canonical | 1e-3 Eh | LNO truncation error (user guide: CH3 at lno 1e-5 is 0.3 mEh off); this is only a sanity check of the canonical limit, not a verification of the digits |
| every energy field at memory_mb = 200, 50, 5, 0.5 | the same DUSK run at the default memory_mb (8000) | 1e-10 Eh | same numbers, only the storage route (in memory / streamed / on disk) changes; DUSK-vs-DUSK, so it counts as a consistency check, not as verification; each low-memory run is also compared with the external reference at the tolerances above |

A value outside its tolerance is a discrepancy. These tolerances are not changed after the numbers are seen.
