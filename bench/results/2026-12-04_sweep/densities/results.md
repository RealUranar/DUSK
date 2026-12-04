# Densities and properties sweep: DUSK vs pyscf 2.15.1 / ORCA 6.1.1 (2026-12-04)

DUSK: dusk_cli of worktree wf_e1fcca6e-9da-1. Tolerances: tolerances.md (fixed before the runs).

* verification comparisons (against pyscf or ORCA): 134, outside tolerance: 0
* DUSK-internal field finite differences (not verification): 11, outside: 0
* setup checks (energies vs pyscf, 1e-8 Eh): 36, outside: 0

Vectors: the difference is the largest absolute component difference (dipole a.u., Mulliken e).

## Notes

* Density definitions. pyscf: SCF `make_rdm1`; MP2/CCSD unrelaxed `make_rdm1(ao_repr=True)`; CCSD(T) unrelaxed `ccsd_t_lambda_slow` / `uccsd_t_lambda` + `_gamma1_intermediates(for_grad=True)` (orbital-invariant (T), DUSK default) or `for_grad=False` (DUSK `triples_invariant=false`, case h2o_cct_canon); relaxed = energy derivative with the operator (r_k about the origin, or the Mulliken operator (P_A S + S P_A)/2) in the SCF hcore, full SCF + MP2/CCSD/CCSD(T) re-run, steps 1e-3/2e-3, Richardson. ORCA: `%mp2 density relaxed` (pmp2re / pmp2ur) and AutoCI `density unrelaxed` (autocipur).
* The two (T) definitions differ by 1.7e-4 a.u. in the unrelaxed dipole of h2o (both matched pyscf to <1e-9), so the comparison distinguishes them; the relaxed dipoles of the two agree to 2e-11, as the user guide says.
* Reference-side setup corrections (made after the first ORCA pass, tolerances unchanged): ORCA's default Z-vector tolerance (3e-5) moved its relaxed MP2 dipole by 1.3e-5 a.u., and its default VeryTightSCF stopped the NH2 UHF SCF at a max density change of 2.8e-6 (SCF dipole off by 7.4e-6). Rerun with `%method Z_Tol 1e-10` and `%scf ConvCheckMode 0, TolE 1e-12, TolRMSP 1e-10, TolMaxP 1e-9, TolErr 1e-9, TolG 1e-8`: then 2e-9 to 7e-9. The first pass is kept on the cluster (orca_ref_defaultconv.json). ORCA AutoCI CCSD/CCSD(T) are converged less tightly (energies 2e-8 Eh from DUSK and pyscf, densities up to 6e-7); pyscf agrees with DUSK to 1e-10 there.
* ORCA dipoles are neutral molecules only (ORCA's origin is not the coordinate origin); charged cases (h2op, ohm) are checked against pyscf only, with the dipole about the origin.

## Verification against pyscf / ORCA

| case | quantity | DUSK | reference | difference | tolerance | pass | reference source |
|---|---|---|---|---|---|---|---|
| h2o_hf (rhf hf/def2-svp) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_hf (rhf hf/def2-svp) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_b3lyp (rhf b3lyp/def2-svp) | SCF dipole | [-0.46302189, -0.02748149, 0.63294801] | [-0.46302189, -0.02748150, 0.63294801] | 1.85e-09 | 2e-05 | yes | pyscf make_rdm1 |
| h2o_b3lyp (rhf b3lyp/def2-svp) | SCF Mulliken | [-0.29483084, 0.14495215, 0.14987869] | [-0.29483084, 0.14495215, 0.14987869] | 8.82e-10 | 2e-05 | yes | pyscf make_rdm1 |
| h2o_pbe (rhf pbe/def2-svp) | SCF dipole | [-0.45215145, -0.02669964, 0.61797979] | [-0.45215145, -0.02669963, 0.61797979] | 3.20e-09 | 2e-05 | yes | pyscf make_rdm1 |
| h2o_pbe (rhf pbe/def2-svp) | SCF Mulliken | [-0.28212552, 0.13859103, 0.14353448] | [-0.28212552, 0.13859103, 0.14353448] | 1.31e-09 | 2e-05 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | mp2 unrelaxed dipole | [-0.49378076, -0.03019384, 0.67569844] | [-0.49378076, -0.03019384, 0.67569843] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | mp2 unrelaxed Mulliken | [-0.34964817, 0.17177473, 0.17787344] | [-0.34964817, 0.17177473, 0.17787344] | 1.77e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | mp2 relaxed dipole | [-0.47820682, -0.02905904, 0.65424206] | [-0.47820681, -0.02905904, 0.65424205] | 3.79e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | mp2 relaxed Mulliken | [-0.33108513, 0.16276497, 0.16832016] | [-0.33108514, 0.16276498, 0.16832016] | 4.04e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd unrelaxed dipole | [-0.47363156, -0.02824918, 0.64756078] | [-0.47363156, -0.02824918, 0.64756078] | 6.71e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd unrelaxed Mulliken | [-0.31779437, 0.15626822, 0.16152615] | [-0.31779437, 0.15626822, 0.16152615] | 3.00e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd relaxed dipole | [-0.47477746, -0.02834389, 0.64914839] | [-0.47477746, -0.02834389, 0.64914839] | 5.22e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd relaxed Mulliken | [-0.31870842, 0.15670137, 0.16200706] | [-0.31870842, 0.15670137, 0.16200706] | 3.37e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd(t) unrelaxed dipole | [-0.47154183, -0.02802243, 0.64462266] | [-0.47154183, -0.02802243, 0.64462267] | 8.13e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd(t) unrelaxed Mulliken | [-0.31505842, 0.15491266, 0.16014576] | [-0.31505842, 0.15491266, 0.16014576] | 2.55e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd(t) relaxed dipole | [-0.47148838, -0.02802060, 0.64455067] | [-0.47148838, -0.02802060, 0.64455067] | 2.49e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd(t) relaxed Mulliken | [-0.31511738, 0.15494112, 0.16017625] | [-0.31511738, 0.15494112, 0.16017625] | 1.65e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | mp2 unrelaxed dipole | [-0.49379517, -0.03019422, 0.67571776] | [-0.49379517, -0.03019422, 0.67571776] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | mp2 unrelaxed Mulliken | [-0.34965322, 0.17177748, 0.17787574] | [-0.34965322, 0.17177748, 0.17787574] | 1.77e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | mp2 relaxed dipole | [-0.47798745, -0.02903666, 0.65393476] | [-0.47798745, -0.02903666, 0.65393475] | 3.77e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | mp2 relaxed Mulliken | [-0.33093939, 0.16269651, 0.16824288] | [-0.33093939, 0.16269651, 0.16824288] | 4.01e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | ccsd(t) unrelaxed dipole | [-0.47133542, -0.02800190, 0.64433394] | [-0.47133542, -0.02800190, 0.64433394] | 8.56e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | ccsd(t) unrelaxed Mulliken | [-0.31494870, 0.15486197, 0.16008673] | [-0.31494870, 0.15486197, 0.16008673] | 2.35e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | ccsd(t) relaxed dipole | [-0.47127798, -0.02800063, 0.64425711] | [-0.47127798, -0.02800063, 0.64425711] | 2.30e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | ccsd(t) relaxed Mulliken | [-0.31500389, 0.15488848, 0.16011541] | [-0.31500389, 0.15488848, 0.16011541] | 1.13e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | ccsd(t) unrelaxed dipole | [-0.47141704, -0.02801348, 0.64445086] | [-0.47141704, -0.02801348, 0.64445086] | 8.12e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=False |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | ccsd(t) unrelaxed Mulliken | [-0.31496036, 0.15486528, 0.16009508] | [-0.31496036, 0.15486528, 0.16009508] | 2.55e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=False |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | ccsd(t) relaxed dipole | [-0.47148838, -0.02802060, 0.64455067] | [-0.47148838, -0.02802060, 0.64455067] | 2.28e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | ccsd(t) relaxed Mulliken | [-0.31511738, 0.15494112, 0.16017625] | [-0.31511738, 0.15494112, 0.16017625] | 2.68e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_mpn_fc0 (rhf hf/def2-svp, fc=0) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_mpn_fc0 (rhf hf/def2-svp, fc=0) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_mpn_fc1 (rhf hf/def2-svp, fc=1) | SCF dipole | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902008, -0.03076116, 0.68306387] | 3.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2o_mpn_fc1 (rhf hf/def2-svp, fc=1) | SCF Mulliken | [-0.35366045, 0.17368669, 0.17997376] | [-0.35366045, 0.17368669, 0.17997376] | 1.79e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_uhf (uhf hf/def2-svp) | SCF dipole | [0.61752185, 0.47786987, -0.20810701] | [0.61752185, 0.47786987, -0.20810701] | 1.35e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_uhf (uhf hf/def2-svp) | SCF Mulliken | [-0.22088710, 0.10961891, 0.11126819] | [-0.22088710, 0.10961891, 0.11126819] | 1.72e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_rohf (rohf hf/def2-svp) | SCF dipole | [0.61880517, 0.47888365, -0.20849557] | [0.61880517, 0.47888365, -0.20849557] | 4.73e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_rohf (rohf hf/def2-svp) | SCF Mulliken | [-0.22528382, 0.11180539, 0.11347843] | [-0.22528382, 0.11180539, 0.11347843] | 1.41e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_pbe0 (uhf pbe0/def2-svp) | SCF dipole | [0.58413706, 0.45199313, -0.19694520] | [0.58413706, 0.45199313, -0.19694520] | 3.40e-09 | 2e-05 | yes | pyscf make_rdm1 |
| nh2_pbe0 (uhf pbe0/def2-svp) | SCF Mulliken | [-0.21200402, 0.10527575, 0.10672827] | [-0.21200402, 0.10527575, 0.10672827] | 1.49e-09 | 2e-05 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | SCF dipole | [0.61752185, 0.47786987, -0.20810701] | [0.61752185, 0.47786987, -0.20810701] | 1.35e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | SCF Mulliken | [-0.22088710, 0.10961891, 0.11126819] | [-0.22088710, 0.10961891, 0.11126819] | 1.72e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | mp2 unrelaxed dipole | [0.61281980, 0.47417761, -0.20663621] | [0.61281980, 0.47417761, -0.20663621] | 1.32e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | mp2 unrelaxed Mulliken | [-0.21970153, 0.10906579, 0.11063574] | [-0.21970153, 0.10906579, 0.11063574] | 1.68e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | mp2 relaxed dipole | [0.59693155, 0.46192631, -0.20118868] | [0.59693155, 0.46192632, -0.20118869] | 1.34e-08 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | mp2 relaxed Mulliken | [-0.21373943, 0.10611771, 0.10762173] | [-0.21373943, 0.10611770, 0.10762172] | 9.35e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd unrelaxed dipole | [0.58640966, 0.45361008, -0.19801205] | [0.58640966, 0.45361008, -0.19801205] | 7.76e-11 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd unrelaxed Mulliken | [-0.19918497, 0.09893767, 0.10024730] | [-0.19918497, 0.09893767, 0.10024730] | 4.98e-11 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd relaxed dipole | [0.58622832, 0.45346442, -0.19796224] | [0.58622832, 0.45346442, -0.19796224] | 1.74e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd relaxed Mulliken | [-0.19799719, 0.09834406, 0.09965313] | [-0.19799719, 0.09834406, 0.09965313] | 1.09e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd(t) unrelaxed dipole | [0.58205795, 0.45019896, -0.19663800] | [0.58205795, 0.45019896, -0.19663800] | 1.61e-10 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd(t) unrelaxed Mulliken | [-0.19514896, 0.09693511, 0.09821385] | [-0.19514896, 0.09693511, 0.09821385] | 5.32e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd(t) relaxed dipole | [0.58202891, 0.45017621, -0.19662880] | [0.58202891, 0.45017621, -0.19662880] | 3.30e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd(t) relaxed Mulliken | [-0.19526683, 0.09699464, 0.09827219] | [-0.19526683, 0.09699464, 0.09827219] | 1.43e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | SCF dipole | [0.61752185, 0.47786987, -0.20810701] | [0.61752185, 0.47786987, -0.20810701] | 1.35e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | SCF Mulliken | [-0.22088710, 0.10961891, 0.11126819] | [-0.22088710, 0.10961891, 0.11126819] | 1.72e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 unrelaxed dipole | [0.61279554, 0.47415897, -0.20662773] | [0.61279554, 0.47415897, -0.20662773] | 1.32e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 unrelaxed Mulliken | [-0.21970654, 0.10906826, 0.11063828] | [-0.21970654, 0.10906826, 0.11063828] | 1.68e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 relaxed dipole | [0.59735343, 0.46225782, -0.20132016] | [0.59735343, 0.46225784, -0.20132017] | 1.34e-08 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 relaxed Mulliken | [-0.21410176, 0.10629611, 0.10780564] | [-0.21410176, 0.10629610, 0.10780564] | 9.36e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| nh2_mpn_fc0 (uhf hf/def2-svp, fc=0) | SCF dipole | [0.61752185, 0.47786987, -0.20810701] | [0.61752185, 0.47786987, -0.20810701] | 1.35e-10 | 1e-06 | yes | pyscf make_rdm1 |
| nh2_mpn_fc0 (uhf hf/def2-svp, fc=0) | SCF Mulliken | [-0.22088710, 0.10961891, 0.11126819] | [-0.22088710, 0.10961891, 0.11126819] | 1.72e-10 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_uhf (uhf hf/def2-svp) | SCF dipole | [-0.44867245, -0.20022655, 1.32726977] | [-0.44867245, -0.20022655, 1.32726977] | 5.86e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_uhf (uhf hf/def2-svp) | SCF Mulliken | [0.37074848, 0.30854658, 0.32070494] | [0.37074848, 0.30854658, 0.32070494] | 4.94e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | SCF dipole | [-0.44867245, -0.20022655, 1.32726977] | [-0.44867245, -0.20022655, 1.32726977] | 5.86e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | SCF Mulliken | [0.37074848, 0.30854658, 0.32070494] | [0.37074848, 0.30854658, 0.32070494] | 4.94e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 unrelaxed dipole | [-0.44463812, -0.19978354, 1.32159343] | [-0.44463812, -0.19978354, 1.32159343] | 5.68e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 unrelaxed Mulliken | [0.37462394, 0.30669689, 0.31867916] | [0.37462394, 0.30669689, 0.31867916] | 5.13e-11 | 1e-06 | yes | pyscf make_rdm1 |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 relaxed dipole | [-0.43313162, -0.19848475, 1.30537569] | [-0.43313162, -0.19848475, 1.30537569] | 1.92e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 relaxed Mulliken | [0.38536531, 0.30178520, 0.31284949] | [0.38536532, 0.30178519, 0.31284948] | 1.06e-08 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ohm_hf (rhf hf/def2-svpd) | SCF dipole | [-0.41962474, 0.57433603, 0.13834539] | [-0.41962474, 0.57433603, 0.13834539] | 3.09e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_hf (rhf hf/def2-svpd) | SCF Mulliken | [-1.04273229, 0.04273229] | [-1.04273229, 0.04273229] | 2.30e-11 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | SCF dipole | [-0.41962474, 0.57433603, 0.13834539] | [-0.41962474, 0.57433603, 0.13834539] | 3.09e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | SCF Mulliken | [-1.04273229, 0.04273229] | [-1.04273229, 0.04273229] | 2.28e-11 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | mp2 unrelaxed dipole | [-0.42854368, 0.56244410, 0.11852552] | [-0.42854368, 0.56244410, 0.11852552] | 2.98e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | mp2 unrelaxed Mulliken | [-1.03912860, 0.03912860] | [-1.03912860, 0.03912860] | 3.36e-11 | 1e-06 | yes | pyscf make_rdm1 |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | mp2 relaxed dipole | [-0.43963517, 0.54765545, 0.09387777] | [-0.43963514, 0.54765549, 0.09387780] | 3.37e-08 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | mp2 relaxed Mulliken | [-1.01993547, 0.01993547] | [-1.01993544, 0.01993544] | 2.57e-08 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | ccsd(t) unrelaxed dipole | [-0.44131849, 0.54541102, 0.09013705] | [-0.44131849, 0.54541102, 0.09013705] | 3.49e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | ccsd(t) unrelaxed Mulliken | [-1.00471841, 0.00471841] | [-1.00471841, 0.00471841] | 5.99e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | ccsd(t) relaxed dipole | [-0.44175210, 0.54483288, 0.08917348] | [-0.44175209, 0.54483288, 0.08917349] | 6.01e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | ccsd(t) relaxed Mulliken | [-1.00467924, 0.00467924] | [-1.00467924, 0.00467924] | 1.35e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ch3f_hf (rhf hf/cc-pvdz) | SCF dipole | [0.00000000, -0.00000000, -0.83109968] | [0.00000000, -0.00000000, -0.83109968] | 3.20e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_hf (rhf hf/cc-pvdz) | SCF Mulliken | [0.26088274, -0.35596830, 0.03169519, 0.03169519, 0.03169519] | [0.26088273, -0.35596830, 0.03169519, 0.03169519, 0.03169519] | 7.52e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_b3lyp (rhf b3lyp/cc-pvdz) | SCF dipole | [-0.00000000, 0.00000000, -0.68005038] | [0.00000001, -0.00000000, -0.68005039] | 1.23e-08 | 2e-05 | yes | pyscf make_rdm1 |
| ch3f_b3lyp (rhf b3lyp/cc-pvdz) | SCF Mulliken | [0.19645884, -0.25811456, 0.02055191, 0.02055191, 0.02055191] | [0.19645882, -0.25811456, 0.02055193, 0.02055191, 0.02055191] | 2.33e-08 | 2e-05 | yes | pyscf make_rdm1 |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | SCF dipole | [0.00000000, -0.00000000, -0.83109968] | [0.00000000, -0.00000000, -0.83109968] | 3.24e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | SCF Mulliken | [0.26088274, -0.35596830, 0.03169519, 0.03169519, 0.03169519] | [0.26088273, -0.35596830, 0.03169519, 0.03169519, 0.03169519] | 7.58e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | mp2 unrelaxed dipole | [0.00000000, -0.00000000, -0.80815904] | [0.00000000, -0.00000000, -0.80815904] | 3.18e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | mp2 unrelaxed Mulliken | [0.24417303, -0.34443307, 0.03342001, 0.03342001, 0.03342001] | [0.24417303, -0.34443307, 0.03342001, 0.03342001, 0.03342001] | 7.52e-10 | 1e-06 | yes | pyscf make_rdm1 |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | mp2 relaxed dipole | [0.00000000, -0.00000000, -0.70853975] | [0.00000000, 0.00000000, -0.70853975] | 2.69e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | mp2 relaxed Mulliken | [0.18333982, -0.28229076, 0.03298364, 0.03298364, 0.03298364] | [0.18333982, -0.28229076, 0.03298365, 0.03298365, 0.03298365] | 3.33e-09 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | ccsd(t) unrelaxed dipole | [0.00000000, -0.00000000, -0.70337441] | [0.00000000, 0.00000000, -0.70337441] | 2.60e-11 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | ccsd(t) unrelaxed Mulliken | [0.20013093, -0.28289102, 0.02758669, 0.02758669, 0.02758669] | [0.20013093, -0.28289102, 0.02758670, 0.02758670, 0.02758670] | 4.62e-10 | 1e-06 | yes | pyscf make_rdm1 (T) for_grad=True |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | ccsd(t) relaxed dipole | [0.00000000, -0.00000000, -0.70342208] | [0.00000000, 0.00000000, -0.70342208] | 9.11e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | ccsd(t) relaxed Mulliken | [0.19857522, -0.28256990, 0.02799823, 0.02799823, 0.02799823] | [0.19857522, -0.28256990, 0.02799822, 0.02799822, 0.02799822] | 4.65e-10 | 2e-06 | yes | pyscf energy FD (Richardson) |
| h2o_cc_fc0 vs ORCA h2o_mp2rel_fc0 | mp2 relaxed dipole | [-0.47820682, -0.02905904, 0.65424206] | [-0.47820683, -0.02905904, 0.65424206] | 6.87e-09 | 2e-06 | yes | ORCA MP2 'Relaxed density' |
| h2o_cc_fc0 vs ORCA h2o_mp2rel_fc0 | mp2 relaxed Mulliken | [-0.33108513, 0.16276497, 0.16832016] | [-0.33108513, 0.16276498, 0.16832016] | 2.24e-09 | 2e-06 | yes | ORCA orca_2json pmp2re |
| h2o_cc_fc0 vs ORCA h2o_mp2rel_fc0 | mp2 unrelaxed dipole | [-0.49378076, -0.03019384, 0.67569844] | [-0.49378076, -0.03019384, 0.67569844] | 6.47e-09 | 2e-06 | yes | ORCA MP2 'Unrelaxed density' |
| h2o_cc_fc0 vs ORCA h2o_mp2rel_fc0 | mp2 unrelaxed Mulliken | [-0.34964817, 0.17177473, 0.17787344] | [-0.34964817, 0.17177473, 0.17787343] | 2.36e-09 | 2e-06 | yes | ORCA orca_2json pmp2ur |
| h2o_cc_fc1 vs ORCA h2o_mp2rel_fc1 | mp2 relaxed dipole | [-0.47798745, -0.02903666, 0.65393476] | [-0.47798746, -0.02903666, 0.65393476] | 7.15e-09 | 2e-06 | yes | ORCA MP2 'Relaxed density' |
| h2o_cc_fc1 vs ORCA h2o_mp2rel_fc1 | mp2 relaxed Mulliken | [-0.33093939, 0.16269651, 0.16824288] | [-0.33093938, 0.16269651, 0.16824287] | 2.24e-09 | 2e-06 | yes | ORCA orca_2json pmp2re |
| h2o_cc_fc1 vs ORCA h2o_mp2rel_fc1 | mp2 unrelaxed dipole | [-0.49379517, -0.03019422, 0.67571776] | [-0.49379517, -0.03019422, 0.67571776] | 7.01e-09 | 2e-06 | yes | ORCA MP2 'Unrelaxed density' |
| h2o_cc_fc1 vs ORCA h2o_mp2rel_fc1 | mp2 unrelaxed Mulliken | [-0.34965322, 0.17177748, 0.17787574] | [-0.34965321, 0.17177748, 0.17787573] | 2.36e-09 | 2e-06 | yes | ORCA orca_2json pmp2ur |
| h2o_mpn_fc0 vs ORCA h2o_mp3_fc0 | mp3 unrelaxed dipole | [-0.49317493, -0.03010377, 0.67482736] | [-0.49317494, -0.03010377, 0.67482736] | 6.95e-09 | 2e-06 | yes | ORCA AUTOCI-MP3 'AUTOCI' |
| h2o_mpn_fc0 vs ORCA h2o_mp3_fc0 | mp3 unrelaxed Mulliken | [-0.34789774, 0.17091792, 0.17697982] | [-0.34789774, 0.17091792, 0.17697982] | 2.37e-09 | 2e-06 | yes | ORCA orca_2json autocipur |
| h2o_mpn_fc0 vs ORCA h2o_mp4sdq_fc0 | mp4sdq unrelaxed dipole | [-0.49230900, -0.03000755, 0.67360809] | [-0.49230901, -0.03000755, 0.67360809] | 6.23e-09 | 2e-06 | yes | ORCA AUTOCI-MP4(SDQ) 'AUTOCI' |
| h2o_mpn_fc0 vs ORCA h2o_mp4sdq_fc0 | mp4sdq unrelaxed Mulliken | [-0.34704802, 0.17050504, 0.17654297] | [-0.34704802, 0.17050504, 0.17654297] | 2.36e-09 | 2e-06 | yes | ORCA orca_2json autocipur |
| h2o_mpn_fc0 vs ORCA h2o_mp4_fc0 | mp4 unrelaxed dipole | [-0.49116354, -0.02989072, 0.67200351] | [-0.49116354, -0.02989072, 0.67200351] | 6.96e-09 | 2e-06 | yes | ORCA AUTOCI-MP4 'AUTOCI' |
| h2o_mpn_fc0 vs ORCA h2o_mp4_fc0 | mp4 unrelaxed Mulliken | [-0.34576627, 0.16987940, 0.17588687] | [-0.34576627, 0.16987940, 0.17588687] | 2.35e-09 | 2e-06 | yes | ORCA orca_2json autocipur |
| h2o_mpn_fc1 vs ORCA h2o_mp3_fc1 | mp3 unrelaxed dipole | [-0.49318599, -0.03010386, 0.67484202] | [-0.49318599, -0.03010386, 0.67484202] | 6.91e-09 | 2e-06 | yes | ORCA AUTOCI-MP3 'AUTOCI' |
| h2o_mpn_fc1 vs ORCA h2o_mp3_fc1 | mp3 unrelaxed Mulliken | [-0.34790290, 0.17092072, 0.17698218] | [-0.34790290, 0.17092072, 0.17698217] | 2.37e-09 | 2e-06 | yes | ORCA orca_2json autocipur |
| h2o_cc_fc0 vs ORCA h2o_ccsd_fc0 | ccsd unrelaxed dipole | [-0.47363156, -0.02824918, 0.64756078] | [-0.47363154, -0.02824911, 0.64756070] | 7.55e-08 | 2e-06 | yes | ORCA AUTOCI-CCSD 'AUTOCI' |
| h2o_cc_fc0 vs ORCA h2o_ccsd_fc0 | ccsd unrelaxed Mulliken | [-0.31779437, 0.15626822, 0.16152615] | [-0.31779499, 0.15626854, 0.16152645] | 6.21e-07 | 2e-06 | yes | ORCA orca_2json autocipur |
| h2o_cc_fc0 vs ORCA h2o_ccsdt_fc0 | ccsd(t) unrelaxed dipole | [-0.47154183, -0.02802243, 0.64462266] | [-0.47154218, -0.02802233, 0.64462305] | 3.85e-07 | 2e-06 | yes | ORCA AUTOCI-CCSD(T) 'AUTOCI' |
| h2o_cc_fc0 vs ORCA h2o_ccsdt_fc0 | ccsd(t) unrelaxed Mulliken | [-0.31505842, 0.15491266, 0.16014576] | [-0.31505799, 0.15491249, 0.16014550] | 4.23e-07 | 2e-06 | yes | ORCA orca_2json autocipur |
| nh2_cc_fc1 vs ORCA nh2_mp2rel_fc1 | mp2 relaxed dipole | [0.59693155, 0.46192631, -0.20118868] | [0.59693155, 0.46192631, -0.20118868] | 2.41e-09 | 2e-06 | yes | ORCA MP2 'Relaxed density' |
| nh2_cc_fc1 vs ORCA nh2_mp2rel_fc1 | mp2 relaxed Mulliken | [-0.21373943, 0.10611771, 0.10762173] | [-0.21373943, 0.10611771, 0.10762173] | 4.63e-10 | 2e-06 | yes | ORCA orca_2json pmp2re |
| nh2_cc_fc1 vs ORCA nh2_mp2rel_fc1 | mp2 unrelaxed dipole | [0.61281980, 0.47417761, -0.20663621] | [0.61281981, 0.47417760, -0.20663621] | 2.76e-09 | 2e-06 | yes | ORCA MP2 'Unrelaxed density' |
| nh2_cc_fc1 vs ORCA nh2_mp2rel_fc1 | mp2 unrelaxed Mulliken | [-0.21970153, 0.10906579, 0.11063574] | [-0.21970153, 0.10906579, 0.11063574] | 4.47e-10 | 2e-06 | yes | ORCA orca_2json pmp2ur |
| nh2_mpn_fc0 vs ORCA nh2_mp3_fc0 | mp3 unrelaxed dipole | [0.61096921, 0.47272272, -0.20606100] | [0.61096921, 0.47272272, -0.20606099] | 2.26e-09 | 2e-06 | yes | ORCA AUTOCI-MP3 'AUTOCI' |
| nh2_mpn_fc0 vs ORCA nh2_mp3_fc0 | mp3 unrelaxed Mulliken | [-0.21804861, 0.10825294, 0.10979567] | [-0.21804861, 0.10825294, 0.10979567] | 4.44e-10 | 2e-06 | yes | ORCA orca_2json autocipur |
| nh2_mpn_fc0 vs ORCA nh2_mp4sdq_fc0 | mp4sdq unrelaxed dipole | [0.61010644, 0.47204640, -0.20578863] | [0.61010644, 0.47204640, -0.20578863] | 2.48e-09 | 2e-06 | yes | ORCA AUTOCI-MP4(SDQ) 'AUTOCI' |
| nh2_mpn_fc0 vs ORCA nh2_mp4sdq_fc0 | mp4sdq unrelaxed Mulliken | [-0.21737958, 0.10792167, 0.10945791] | [-0.21737958, 0.10792167, 0.10945791] | 4.43e-10 | 2e-06 | yes | ORCA orca_2json autocipur |
| nh2_mpn_fc0 vs ORCA nh2_mp4_fc0 | mp4 unrelaxed dipole | [0.60920954, 0.47134459, -0.20550283] | [0.60920954, 0.47134459, -0.20550283] | 2.90e-09 | 2e-06 | yes | ORCA AUTOCI-MP4 'AUTOCI' |
| nh2_mpn_fc0 vs ORCA nh2_mp4_fc0 | mp4 unrelaxed Mulliken | [-0.21678267, 0.10762662, 0.10915605] | [-0.21678267, 0.10762662, 0.10915605] | 4.44e-10 | 2e-06 | yes | ORCA orca_2json autocipur |
| nh2_cc_fc1 vs ORCA nh2_ccsdt_fc1 | ccsd(t) unrelaxed dipole | [0.58205795, 0.45019896, -0.19663800] | [0.58205819, 0.45019916, -0.19663804] | 2.41e-07 | 2e-06 | yes | ORCA AUTOCI-CCSD(T) 'AUTOCI' |
| nh2_cc_fc1 vs ORCA nh2_ccsdt_fc1 | ccsd(t) unrelaxed Mulliken | [-0.19514896, 0.09693511, 0.09821385] | [-0.19514897, 0.09693511, 0.09821386] | 1.28e-08 | 2e-06 | yes | ORCA orca_2json autocipur |

## DUSK-internal: relaxed dipole vs field finite difference

| case | quantity | DUSK | reference | difference | tolerance | pass | reference source |
|---|---|---|---|---|---|---|---|
| h2o_hf (rhf) | HF SCF dipole vs -dE/dF Richardson | [-0.49902008, -0.03076116, 0.68306387] | [-0.49902007, -0.03076116, 0.68306387] | 5.09e-09 | 2e-06 | yes | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | mp2 relaxed dipole vs -dE/dF Richardson | [-0.47820682, -0.02905904, 0.65424206] | [-0.47820681, -0.02905904, 0.65424206] | 5.45e-09 | 2e-06 | yes | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd relaxed dipole vs -dE/dF Richardson | [-0.47477746, -0.02834389, 0.64914839] | [-0.47477745, -0.02834389, 0.64914840] | 5.27e-09 | 2e-06 | yes | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd(t) relaxed dipole vs -dE/dF Richardson | [-0.47148838, -0.02802060, 0.64455067] | [-0.47148837, -0.02802060, 0.64455067] | 5.28e-09 | 2e-06 | yes | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | mp2 relaxed dipole vs -dE/dF Richardson | [0.59693155, 0.46192631, -0.20118868] | [0.59693154, 0.46192630, -0.20118869] | 1.47e-08 | 2e-06 | yes | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd relaxed dipole vs -dE/dF Richardson | [0.58622832, 0.45346442, -0.19796224] | [0.58622831, 0.45346442, -0.19796226] | 1.27e-08 | 2e-06 | yes | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd(t) relaxed dipole vs -dE/dF Richardson | [0.58202891, 0.45017621, -0.19662880] | [0.58202890, 0.45017620, -0.19662881] | 1.31e-08 | 2e-06 | yes | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | HF SCF dipole vs -dE/dF Richardson | [0.61752185, 0.47786987, -0.20810701] | [0.61752185, 0.47786987, -0.20810701] | 1.24e-09 | 2e-06 | yes | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | mp2 relaxed dipole vs -dE/dF Richardson | [-0.43963517, 0.54765545, 0.09387777] | [-0.43963516, 0.54765545, 0.09387777] | 7.08e-09 | 2e-06 | yes | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | ccsd(t) relaxed dipole vs -dE/dF Richardson | [-0.44175210, 0.54483288, 0.08917348] | [-0.44175209, 0.54483288, 0.08917349] | 9.11e-09 | 2e-06 | yes | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | HF SCF dipole vs -dE/dF Richardson | [-0.41962474, 0.57433603, 0.13834539] | [-0.41962473, 0.57433603, 0.13834539] | 4.84e-09 | 2e-06 | yes | DUSK field= |

## Setup checks (energies)

| case | quantity | DUSK | reference | difference | tolerance | pass | reference source |
|---|---|---|---|---|---|---|---|
| h2o_hf (rhf hf/def2-svp) | E_SCF | -75.9603802835 | -75.9603802835 | 6.47e-12 | 1e-08 | yes | pyscf |
| h2o_b3lyp (rhf b3lyp/def2-svp) | E_SCF | -76.3582055600 | -76.3582055598 | 2.24e-10 | 1e-08 | yes | pyscf |
| h2o_pbe (rhf pbe/def2-svp) | E_SCF | -76.2722791318 | -76.2722791335 | 1.64e-09 | 1e-08 | yes | pyscf |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | E_SCF | -75.9603802835 | -75.9603802835 | 6.47e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | mp2 E_total | -76.1645281627 | -76.1645281627 | 7.28e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd E_total | -76.1738769849 | -76.1738769849 | 2.66e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc0 (rhf hf/def2-svp, fc=0) | ccsd(t) E_total | -76.1769218730 | -76.1769218730 | 2.60e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | E_SCF | -75.9603802835 | -75.9603802835 | 6.41e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | mp2 E_total | -76.1620862796 | -76.1620862796 | 7.30e-12 | 1e-08 | yes | pyscf |
| h2o_cc_fc1 (rhf hf/def2-svp, fc=1) | ccsd(t) E_total | -76.1747115071 | -76.1747115071 | 2.64e-12 | 1e-08 | yes | pyscf |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | E_SCF | -75.9603802835 | -75.9603802835 | 6.47e-12 | 1e-08 | yes | pyscf |
| h2o_cct_canon (rhf hf/def2-svp, fc=0) | ccsd(t) E_total | -76.1769218730 | -76.1769218730 | 2.60e-12 | 1e-08 | yes | pyscf |
| h2o_mpn_fc0 (rhf hf/def2-svp, fc=0) | E_SCF | -75.9603802835 | -75.9603802835 | 6.49e-12 | 1e-08 | yes | pyscf |
| h2o_mpn_fc1 (rhf hf/def2-svp, fc=1) | E_SCF | -75.9603802835 | -75.9603802835 | 6.41e-12 | 1e-08 | yes | pyscf |
| nh2_uhf (uhf hf/def2-svp) | E_SCF | -55.5173323131 | -55.5173323131 | 6.68e-13 | 1e-08 | yes | pyscf |
| nh2_rohf (rohf hf/def2-svp) | E_SCF | -55.5131166671 | -55.5131166671 | 8.46e-12 | 1e-08 | yes | pyscf |
| nh2_pbe0 (uhf pbe0/def2-svp) | E_SCF | -55.7640372902 | -55.7640372945 | 4.33e-09 | 1e-08 | yes | pyscf |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | E_SCF | -55.5173323131 | -55.5173323131 | 6.68e-13 | 1e-08 | yes | pyscf |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | mp2 E_total | -55.6609521962 | -55.6609521962 | 1.42e-11 | 1e-08 | yes | pyscf |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd E_total | -55.6798989708 | -55.6798989708 | 2.96e-12 | 1e-08 | yes | pyscf |
| nh2_cc_fc1 (uhf hf/def2-svp, fc=1) | ccsd(t) E_total | -55.6825820632 | -55.6825820632 | 3.33e-12 | 1e-08 | yes | pyscf |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | E_SCF | -55.5173323131 | -55.5173323131 | 6.25e-13 | 1e-08 | yes | pyscf |
| nh2_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 E_total | -55.6634622807 | -55.6634622807 | 1.43e-11 | 1e-08 | yes | pyscf |
| nh2_mpn_fc0 (uhf hf/def2-svp, fc=0) | E_SCF | -55.5173323131 | -55.5173323131 | 6.25e-13 | 1e-08 | yes | pyscf |
| h2op_uhf (uhf hf/def2-svp) | E_SCF | -75.5626623448 | -75.5626623448 | 8.53e-14 | 1e-08 | yes | pyscf |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | E_SCF | -75.5626623448 | -75.5626623448 | 5.68e-14 | 1e-08 | yes | pyscf |
| h2op_mp2_fc0 (uhf hf/def2-svp, fc=0) | mp2 E_total | -75.7158027001 | -75.7158027001 | 1.26e-11 | 1e-08 | yes | pyscf |
| ohm_hf (rhf hf/def2-svpd) | E_SCF | -75.3282789073 | -75.3282789073 | 3.96e-12 | 1e-08 | yes | pyscf |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | E_SCF | -75.3282789073 | -75.3282789073 | 4.09e-12 | 1e-08 | yes | pyscf |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | mp2 E_total | -75.5670950352 | -75.5670950352 | 1.15e-11 | 1e-08 | yes | pyscf |
| ohm_cc_fc0 (rhf hf/def2-svpd, fc=0) | ccsd(t) E_total | -75.5738245182 | -75.5738245182 | 7.43e-12 | 1e-08 | yes | pyscf |
| ch3f_hf (rhf hf/cc-pvdz) | E_SCF | -139.0449313471 | -139.0449313472 | 2.08e-11 | 1e-08 | yes | pyscf |
| ch3f_b3lyp (rhf b3lyp/cc-pvdz) | E_SCF | -139.7411473193 | -139.7411473229 | 3.62e-09 | 1e-08 | yes | pyscf |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | E_SCF | -139.0449313471 | -139.0449313472 | 2.06e-11 | 1e-08 | yes | pyscf |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | mp2 E_total | -139.3785695833 | -139.3785695833 | 2.58e-11 | 1e-08 | yes | pyscf |
| ch3f_cc_fc2 (rhf hf/cc-pvdz, fc=2) | ccsd(t) E_total | -139.4067515946 | -139.4067515946 | 2.66e-11 | 1e-08 | yes | pyscf |

## Information only (not asserted)

| case | quantity | DUSK | reference | difference | tolerance | pass | reference source |
|---|---|---|---|---|---|---|---|
| h2o_cc_fc0 vs ORCA h2o_mp2rel_fc0 | mp2 E_total (ORCA built-in def2-SVP) | -76.1645281627 | -76.1645281626 | 1.28e-10 | - | - | ORCA |
| h2o_cc_fc1 vs ORCA h2o_mp2rel_fc1 | mp2 E_total (ORCA built-in def2-SVP) | -76.1620862796 | -76.1620862795 | 1.30e-10 | - | - | ORCA |
| h2o_mpn_fc0 vs ORCA h2o_mp3_fc0 | mp3 E_total (ORCA built-in def2-SVP) | -76.1711923464 | -76.1711923463 | 1.19e-10 | - | - | ORCA |
| h2o_mpn_fc0 vs ORCA h2o_mp4sdq_fc0 | mp4sdq E_total (ORCA built-in def2-SVP) | -76.1735602028 | -76.1735602027 | 1.20e-10 | - | - | ORCA |
| h2o_mpn_fc0 vs ORCA h2o_mp4_fc0 | mp4 E_total (ORCA built-in def2-SVP) | -76.1765599273 | -76.1765599272 | 1.25e-10 | - | - | ORCA |
| h2o_mpn_fc1 vs ORCA h2o_mp3_fc1 | mp3 E_total (ORCA built-in def2-SVP) | -76.1689713606 | -76.1689713605 | 1.21e-10 | - | - | ORCA |
| h2o_cc_fc0 vs ORCA h2o_ccsd_fc0 | ccsd E_total (ORCA built-in def2-SVP) | -76.1738769849 | -76.1738770039 | 1.89e-08 | - | - | ORCA |
| h2o_cc_fc0 vs ORCA h2o_ccsdt_fc0 | ccsd(t) E_total (ORCA built-in def2-SVP) | -76.1769218730 | -76.1769218926 | 1.96e-08 | - | - | ORCA |
| nh2_cc_fc1 vs ORCA nh2_mp2rel_fc1 | mp2 E_total (ORCA built-in def2-SVP) | -55.6609521962 | -55.6609521961 | 1.07e-10 | - | - | ORCA |
| nh2_mpn_fc0 vs ORCA nh2_mp3_fc0 | mp3 E_total (ORCA built-in def2-SVP) | -55.6791897167 | -55.6791897166 | 8.97e-11 | - | - | ORCA |
| nh2_mpn_fc0 vs ORCA nh2_mp4sdq_fc0 | mp4sdq E_total (ORCA built-in def2-SVP) | -55.6813610532 | -55.6813610531 | 8.66e-11 | - | - | ORCA |
| nh2_mpn_fc0 vs ORCA nh2_mp4_fc0 | mp4 E_total (ORCA built-in def2-SVP) | -55.6835876221 | -55.6835876220 | 8.86e-11 | - | - | ORCA |
| nh2_cc_fc1 vs ORCA nh2_ccsdt_fc1 | ccsd(t) E_total (ORCA built-in def2-SVP) | -55.6825820632 | -55.6825820913 | 2.81e-08 | - | - | ORCA |
| h2o_hf (rhf) | scf dipole vs -dE/dF central h=0.001 | [-0.49902008, -0.03076116, 0.68306387] | [-0.49901875, -0.03076084, 0.68306228] | 1.59e-06 | - | - | DUSK field= |
| h2o_hf (rhf) | scf dipole vs -dE/dF central h=0.002 | [-0.49902008, -0.03076116, 0.68306387] | [-0.49901476, -0.03075989, 0.68305751] | 6.36e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | mp2 dipole vs -dE/dF central h=0.001 | [-0.47820682, -0.02905904, 0.65424206] | [-0.47820525, -0.02905874, 0.65424015] | 1.90e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | mp2 dipole vs -dE/dF central h=0.002 | [-0.47820682, -0.02905904, 0.65424206] | [-0.47820056, -0.02905784, 0.65423443] | 7.63e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd dipole vs -dE/dF central h=0.001 | [-0.47477746, -0.02834389, 0.64914839] | [-0.47477592, -0.02834358, 0.64914653] | 1.86e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd dipole vs -dE/dF central h=0.002 | [-0.47477746, -0.02834389, 0.64914839] | [-0.47477132, -0.02834266, 0.64914092] | 7.47e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd(t) dipole vs -dE/dF central h=0.001 | [-0.47148838, -0.02802060, 0.64455067] | [-0.47148681, -0.02802029, 0.64454876] | 1.91e-06 | - | - | DUSK field= |
| h2o_cc_fc0 (rhf, fc=0) | ccsd(t) dipole vs -dE/dF central h=0.002 | [-0.47148838, -0.02802060, 0.64455067] | [-0.47148211, -0.02801935, 0.64454302] | 7.65e-06 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | mp2 dipole vs -dE/dF central h=0.001 | [0.59693155, 0.46192631, -0.20118868] | [0.59692895, 0.46192310, -0.20118506] | 3.62e-06 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | mp2 dipole vs -dE/dF central h=0.002 | [0.59693155, 0.46192631, -0.20118868] | [0.59692116, 0.46191349, -0.20117415] | 1.45e-05 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd dipole vs -dE/dF central h=0.001 | [0.58622832, 0.45346442, -0.19796224] | [0.58622575, 0.45346123, -0.19795859] | 3.65e-06 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd dipole vs -dE/dF central h=0.002 | [0.58622832, 0.45346442, -0.19796224] | [0.58621806, 0.45345168, -0.19794759] | 1.46e-05 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd(t) dipole vs -dE/dF central h=0.001 | [0.58202891, 0.45017621, -0.19662880] | [0.58202629, 0.45017297, -0.19662508] | 3.72e-06 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | ccsd(t) dipole vs -dE/dF central h=0.002 | [0.58202891, 0.45017621, -0.19662880] | [0.58201845, 0.45016328, -0.19661390] | 1.49e-05 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | scf dipole vs -dE/dF central h=0.001 | [0.61752185, 0.47786987, -0.20810701] | [0.61751958, 0.47786683, -0.20810353] | 3.48e-06 | - | - | DUSK field= |
| nh2_cc_fc1 (uhf, fc=1) | scf dipole vs -dE/dF central h=0.002 | [0.61752185, 0.47786987, -0.20810701] | [0.61751277, 0.47785771, -0.20809308] | 1.39e-05 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | mp2 dipole vs -dE/dF central h=0.001 | [-0.43963517, 0.54765545, 0.09387777] | [-0.43964146, 0.54764756, 0.09386803] | 9.74e-06 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | mp2 dipole vs -dE/dF central h=0.002 | [-0.43963517, 0.54765545, 0.09387777] | [-0.43966037, 0.54762387, 0.09383880] | 3.90e-05 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | ccsd(t) dipole vs -dE/dF central h=0.001 | [-0.44175210, 0.54483288, 0.08917348] | [-0.44175966, 0.54482345, 0.08916219] | 1.13e-05 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | ccsd(t) dipole vs -dE/dF central h=0.002 | [-0.44175210, 0.54483288, 0.08917348] | [-0.44178236, 0.54479514, 0.08912829] | 4.52e-05 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | scf dipole vs -dE/dF central h=0.001 | [-0.41962474, 0.57433603, 0.13834539] | [-0.41962622, 0.57433389, 0.13834079] | 4.60e-06 | - | - | DUSK field= |
| ohm_cc_fc0 (rhf, fc=0) | scf dipole vs -dE/dF central h=0.002 | [-0.41962474, 0.57433603, 0.13834539] | [-0.41963067, 0.57432750, 0.13832696] | 1.84e-05 | - | - | DUSK field= |
