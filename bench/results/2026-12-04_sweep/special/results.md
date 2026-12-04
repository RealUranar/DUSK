# Special sweep: DUSK vs references

125 comparisons, 125 pass, 0 outside tolerance. Tolerances: tolerances.md (fixed before the runs).
References: pyscf 2.15.1 (ref/<id>.json, ref/extras.json), ORCA 6.1.1 for D4. DUSK: runs/<id>.json, runs/examples.txt, ce/ce_out.txt.

| case | quantity | DUSK | reference | difference | tolerance | pass |
|---|---|---|---|---|---|---|
| fld_wd_hf | energy | -151.9359803 | -151.9359803 | 8.24e-13 | 1e-08 | yes |
| fld_wd_hf | dipole x | 1.163970077 | 1.163970079 | -1.44e-09 | 1e-06 | yes |
| fld_wd_hf | dipole y | -0.03566939461 | -0.03566939602 | 1.41e-09 | 1e-06 | yes |
| fld_wd_hf | dipole z | 0.07485767183 | 0.07485767033 | 1.50e-09 | 1e-06 | yes |
| fld_wd_pbe | energy | -152.5630507 | -152.5630507 | -7.92e-10 | 5e-06 | yes |
| fld_wd_pbe | dipole x | 1.166594887 | 1.166594938 | -5.15e-08 | 1e-05 | yes |
| fld_wd_pbe | dipole y | -0.04688117195 | -0.04688121476 | 4.28e-08 | 1e-05 | yes |
| fld_wd_pbe | dipole z | 0.07976274585 | 0.07976284248 | -9.66e-08 | 1e-05 | yes |
| fld_ch3_uhf | energy | -39.53343185 | -39.53343185 | 8.53e-14 | 1e-08 | yes |
| fld_ch3_uhf | dipole x | 0.05798123215 | 0.05798123937 | -7.21e-09 | 1e-06 | yes |
| fld_ch3_uhf | dipole y | -1.33226763e-15 | -4.433953205e-15 | 3.10e-15 | 1e-06 | yes |
| fld_ch3_uhf | dipole z | 0.06623502804 | 0.06623503113 | -3.08e-09 | 1e-06 | yes |
| fld_ch3_uhf | <S^2> | 0.7610753698 | 0.7610753694 | 3.30e-10 | 1e-06 | yes |
| fld_hi_hf | energy | -297.2355304 | -297.2355304 | -1.08e-12 | 1e-07 | yes |
| fld_hi_hf | dipole x | -6.444127134e-15 | -1.489979995e-14 | 8.46e-15 | 1e-06 | yes |
| fld_hi_hf | dipole y | -5.636152476e-15 | -2.311785219e-15 | -3.32e-15 | 1e-06 | yes |
| fld_hi_hf | dipole z | 0.5357179302 | 0.535717903 | 2.71e-08 | 1e-06 | yes |
| fld_wd_b3lyp_so | energy | -152.7341977 | -152.7341977 | -6.83e-10 | 5e-06 | yes |
| fld_grad_err | exit 2 + error, no numbers | rc=2 | rc=2 |  | exact | yes |
| pc_w_hf | energy | -75.94136058 | -75.94136058 | 1.56e-13 | 1e-08 | yes |
| pc_w_hf | dipole x | -0.04148156263 | -0.04148156501 | 2.38e-09 | 1e-06 | yes |
| pc_w_hf | dipole y | -0.01972955016 | -0.01972954847 | -1.69e-09 | 1e-06 | yes |
| pc_w_hf | dipole z | -0.6989294848 | -0.6989295152 | 3.04e-08 | 1e-06 | yes |
| pc_w_pbe | energy | -76.25684959 | -76.25684959 | 1.04e-09 | 5e-06 | yes |
| pc_w_pbe | dipole x | -0.02826757678 | -0.02826757585 | -9.32e-10 | 1e-05 | yes |
| pc_w_pbe | dipole y | 0.01129310185 | 0.01129308841 | 1.34e-08 | 1e-05 | yes |
| pc_w_pbe | dipole z | -0.6294724723 | -0.6294724993 | 2.70e-08 | 1e-05 | yes |
| pc_ch3_uhf | energy | -39.54372836 | -39.54372836 | 1.78e-13 | 1e-08 | yes |
| pc_ch3_uhf | <S^2> | 0.7603374435 | 0.7603374452 | -1.76e-09 | 1e-06 | yes |
| pc_hi_hf | energy | -297.2335406 | -297.2335406 | -5.12e-13 | 1e-07 | yes |
| pc_w_bohr_file | energy | -75.94401609 | -75.94401609 | -3.55e-13 | 1e-08 | yes |
| st_w_hf | energy | -75.96096983 | -75.96096983 | -8.53e-14 | 1e-08 | yes |
| st_w_hf | lowest Hessian eigenvalue | 1.408670176 | 1.40867014 | 3.64e-08 | 0.0001 | yes |
| st_w_pbe | energy | -76.27203405 | -76.27203405 | 9.57e-10 | 5e-06 | yes |
| st_w_pbe | lowest Hessian eigenvalue | 1.112979881 | 1.112979905 | -2.37e-08 | 0.0001 | yes |
| st_ch3_uhf | energy | -39.53295545 | -39.53295545 | -3.55e-14 | 1e-08 | yes |
| st_ch3_uhf | <S^2> | 0.7610849821 | 0.7610849827 | -6.89e-10 | 1e-06 | yes |
| st_ch3_uhf | lowest Hessian eigenvalue | 0.5635693835 | 0.5635693332 | 5.03e-08 | 0.0001 | yes |
| st_h2_rhf | energy | -0.9217342059 | -0.9217342059 | 8.77e-15 | 1e-08 | yes |
| st_h2_rhf | lowest Hessian eigenvalue | 1.555903446 | 1.555903433 | 1.28e-08 | 0.0001 | yes |
| st_h2_bs | energy | -1.00277346 | -1.00277346 | 1.78e-15 | 1e-08 | yes |
| st_h2_bs | <S^2> | 0.9043737691 | 0.904373761 | 8.08e-09 | 1e-06 | yes |
| st_h2_bs | lowest Hessian eigenvalue | 0.6100428311 | 0.6100427871 | 4.40e-08 | 0.0001 | yes |
| st_h2_mix | energy | -1.00277346 | -1.00277346 | 1.78e-15 | 1e-08 | yes |
| st_h2_mix | <S^2> | 0.9043737713 | 0.904373761 | 1.03e-08 | 1e-06 | yes |
| so_w_b3lyp_on | energy | -76.3581603 | -76.3581603 | -1.05e-09 | 5e-06 | yes |
| so_w_b3lyp_off | energy | -76.3581603 | -76.3581603 | -1.05e-09 | 5e-06 | yes |
| so_w_b3lyp_soscf | energy | -76.3581603 | -76.3581603 | -1.05e-09 | 5e-06 | yes |
| so_ch3_on | energy | -39.53295545 | -39.53295545 | 7.11e-15 | 1e-08 | yes |
| so_ch3_on | <S^2> | 0.7610849846 | 0.7610849827 | 1.84e-09 | 1e-06 | yes |
| so_ch3_off | energy | -39.53295545 | -39.53295545 | -4.97e-14 | 1e-08 | yes |
| so_ch3_off | <S^2> | 0.7610849821 | 0.7610849827 | -6.89e-10 | 1e-06 | yes |
| so_no_on | energy | -129.1406949 | -129.1406949 | -4.55e-13 | 1e-08 | yes |
| so_no_on | <S^2> | 0.8068975176 | 0.8068974263 | 9.13e-08 | 1e-06 | yes |
| so_no_off | energy | -129.1406949 | -129.1406949 | -3.13e-13 | 1e-08 | yes |
| so_no_off | <S^2> | 0.8068975325 | 0.806897426 | 1.07e-07 | 1e-06 | yes |
| sp_nh2_uhf | energy | -55.51745696 | -55.51745696 | 6.39e-14 | 1e-08 | yes |
| sp_nh2_uhf | <S^2> | 0.7577950482 | 0.757795048 | 1.57e-10 | 1e-06 | yes |
| sp_cn_uhf | energy | -92.12879658 | -92.12879658 | -7.11e-14 | 1e-08 | yes |
| sp_cn_uhf | <S^2> | 1.177101817 | 1.17710177 | 4.69e-08 | 1e-06 | yes |
| sp_o2_uhf | energy | -149.4902992 | -149.4902992 | 0.00e+00 | 1e-08 | yes |
| sp_o2_uhf | <S^2> | 2.033870167 | 2.033870167 | -2.65e-10 | 1e-06 | yes |
| sp_cn_uks | energy | -92.5345707 | -92.53457069 | -8.32e-09 | 5e-06 | yes |
| sp_cn_uks | <S^2> | 0.7553746844 | 0.7553746873 | -2.91e-09 | 1e-05 | yes |
| sp_o2_uks | energy | -150.065735 | -150.065735 | 2.28e-08 | 5e-06 | yes |
| sp_o2_uks | <S^2> | 2.003106318 | 2.003106317 | 1.32e-09 | 1e-05 | yes |
| sp_ch3_rohf | energy | -39.52887826 | -39.52887826 | 4.97e-14 | 1e-08 | yes |
| sp_ch3_rohf | <S^2> | 0.75 | 0.75 | 4.44e-16 | 1e-08 | yes |
| sp_o2_rohf | energy | -149.47033 | -149.47033 | -4.55e-13 | 1e-08 | yes |
| sp_o2_rohf | <S^2> | 2 | 2 | -8.88e-15 | 1e-08 | yes |
| ecp_hi_hf | energy | -297.2315317 | -297.2315317 | -9.66e-13 | 1e-07 | yes |
| ecp_hi_hf | dipole x | 1.436198107e-15 | -1.338356469e-14 | 1.48e-14 | 1e-06 | yes |
| ecp_hi_hf | dipole y | -2.152796753e-15 | 1.852005525e-16 | -2.34e-15 | 1e-06 | yes |
| ecp_hi_hf | dipole z | 0.2630829137 | 0.2630828735 | 4.02e-08 | 1e-06 | yes |
| ecp_hi_hf | gradient (max |diff|, component 2) | -0.003043301514 | -0.003043300282 | -1.23e-09 | 1e-06 | yes |
| ecp_agh_hf | energy | -146.6243426 | -146.6243426 | -3.98e-13 | 1e-07 | yes |
| ecp_agh_hf | gradient (max |diff|, component 5) | -0.01805674441 | -0.01805674342 | -9.91e-10 | 1e-06 | yes |
| ecp_auh_pbe | energy | -136.3540932 | -136.3540932 | -1.47e-10 | 5e-06 | yes |
| ecp_i_uhf | energy | -296.6496065 | -296.6496065 | -1.02e-12 | 1e-07 | yes |
| ecp_i_uhf | <S^2> | 0.7557751251 | 0.7557751251 | 6.33e-11 | 1e-06 | yes |
| ecp_ch3i_hf | energy | -336.23291 | -336.23291 | 7.96e-13 | 1e-07 | yes |
| ecp_ch3i_hf | gradient (max |diff|, component 5) | -0.005313668465 | -0.005313667392 | -1.07e-09 | 1e-06 | yes |
| ld_w_svpd | energy | -75.97418245 | -75.97418245 | 4.12e-13 | 1e-08 | yes |
| ld_w_svpd | nmo | 39 | 39 | 0 | exact | yes |
| ld_w_svpd | smallest kept S eigenvalue | 0.005123907183 | 0.005123907183 | -1.87e-16 | 1e-10 rel | yes |
| ld_w_svpd_1e2 | energy | -75.97360437 | -75.97360437 | 0.00e+00 | 1e-08 | yes |
| ld_w_svpd_1e2 | nmo | 37 | 37 | 0 | exact | yes |
| ld_w_svpd_1e2 | smallest kept S eigenvalue | 0.02368909717 | 0.02368909717 | 9.65e-16 | 1e-10 rel | yes |
| ld_wd_svpd_3e3 | energy | -151.9543929 | -151.9543929 | 1.17e-12 | 1e-08 | yes |
| ld_wd_svpd_3e3 | nmo | 76 | 76 | 0 | exact | yes |
| ld_wd_svpd_3e3 | smallest kept S eigenvalue | 0.004445414782 | 0.004445414782 | -3.95e-16 | 1e-10 rel | yes |
| g15_hf_ri | energy | -3175.81541 | -3175.81541 | -9.88e-10 | 1e-06 | yes |
| g15_pbe_ri | energy | -3190.663268 | -3190.663268 | 6.17e-07 | 2e-05 | yes |
| d4_w_pbe | D4 energy | -0.000195420324 | -0.000195420324 | 4.18e-14 | 1e-07 | yes |
| d4_ala_b3lyp | D4 energy | -0.01475047139 | -0.01475047139 | -3.76e-13 | 1e-07 | yes |
| d4_suc_pbe0 | D4 energy | -0.04906417382 | -0.04906417382 | 9.28e-14 | 1e-07 | yes |
| d4_nh4p_pbe | D4 energy | -0.0003924497111 | -0.000392449711 | -8.27e-14 | 1e-07 | yes |
| d4_ch3i_pbe | D4 energy | -0.002363401385 | -0.002363401385 | -4.53e-13 | 1e-07 | yes |
| d4_ala_tpss | D4 energy | -0.0125926865 | -0.0125926865 | 6.44e-14 | 1e-07 | yes |
| d4_ala_r2scan | D4 energy | -0.002394602525 | -0.002394602525 | -7.32e-14 | 1e-07 | yes |
| d4_wd_hf | D4 energy | -0.003722418531 | -0.003722418531 | -9.98e-14 | 1e-07 | yes |
| d4_hi_pbe | D4 energy | -0.0003202462505 | -0.000320246251 | 4.78e-13 | 1e-07 | yes |
| d4_g15_pbe | D4 energy | -0.1140395835 | -0.1140395835 | -4.94e-13 | 1e-07 | yes |
| field_scan.exe water | E at F_z=0.000 | -75.96096983 | -75.96096983 | -5.54e-13 | 1e-07 | yes |
| field_scan.exe water | E at F_z=0.005 | -75.95682462 | -75.95682462 | 3.82e-11 | 1e-07 | yes |
| field_scan.exe water | E at F_z=0.010 | -75.95280573 | -75.95280573 | 2.64e-11 | 1e-07 | yes |
| field_scan.exe water | E at F_z=0.015 | -75.9489146 | -75.9489146 | -3.34e-11 | 1e-07 | yes |
| field_scan.exe water | E at F_z=0.020 | -75.94515274 | -75.94515274 | -3.43e-11 | 1e-07 | yes |
| c_api_demo.exe | RHF energy | -75.96096983 | -75.96096983 | 2.42e-13 | 1e-07 | yes |
| c_api_demo.exe | dE/dz(O) | 0.01901797 | 0.01901807077 | -1.01e-07 | 1e-05 | yes |
| c_api_demo.exe | energy with callback | -75.93818634 | -75.93818634 | 3.51e-11 | 1e-07 | yes |
| c_api_demo.exe | callback term E_p | 0.0227723682 | 0.02277236821 | -1.12e-11 | 1e-08 | yes |
| c_tour.exe (PBE, grid 3) | energy | -76.27203519 | -76.27203504 | -1.44e-07 | 1e-05 | yes |
| ce_check wd | E_pol energy | -0.00268805189 | -0.002688051895 | 5.29e-12 | 1e-08 | yes |
| ce_check wd | E_pol energy_a | -0.001930244128 | -0.001930244126 | -1.22e-12 | 1e-08 | yes |
| ce_check wd | E_pol energy_b | -0.0007578077622 | -0.0007578077687 | 6.51e-12 | 1e-08 | yes |
| ce_check wd | field of A at (0,0,5) x | -0.003578101695 | -0.003578101704 | 9.54e-12 | 1e-07 | yes |
| ce_check wd | field of A at (0,0,5) y | -0.003053722266 | -0.003053722263 | -3.11e-12 | 1e-07 | yes |
| ce_check wd | field of A at (0,0,5) z | 0.001659368363 | 0.001659368384 | -2.06e-11 | 1e-07 | yes |
| ce_check wna | E_pol energy | -0.01021985326 | -0.01021985326 | -4.26e-13 | 1e-08 | yes |
| ce_check wna | E_pol energy_a | -0.01010148376 | -0.01010148376 | 1.47e-13 | 1e-08 | yes |
| ce_check wna | E_pol energy_b | -0.0001183695033 | -0.0001183695027 | -5.73e-13 | 1e-08 | yes |
| ce_check wna | field of A at (0,0,5) x | -7.048294038e-18 | -0 | -7.05e-18 | 1e-07 | yes |
| ce_check wna | field of A at (0,0,5) y | 1.561251128e-17 | 3.700743415e-14 | -3.70e-14 | 1e-07 | yes |
| ce_check wna | field of A at (0,0,5) z | -0.01339101251 | -0.01339101247 | -3.05e-11 | 1e-07 | yes |

## DUSK-vs-DUSK consistency (reported only; not a verification)

| run A | run B | E_A - E_B |
|---|---|---|
| so_w_b3lyp_on | so_w_b3lyp_off | -2.56e-13 |
| so_w_b3lyp_soscf | so_w_b3lyp_off | -4.55e-13 |
| so_ch3_on | so_ch3_off | 8.53e-14 |
| so_no_on | so_no_off | -1.42e-13 |
| st_h2_bs | st_h2_mix | 0.00e+00 |

## Setup problems found and fixed on the reference side (not DUSK)

* st_h2_bs / st_h2_mix: pyscf's `UHF.stability()` from the closed-shell UHF of H2 (2.0 A) reported "stable" (uhf_internal
  lowest eig 0.778) although the full A+B matrix (`tdscf.uhf.get_ab`) has a negative eigenvalue (-0.459 in DUSK's
  convention): its Davidson keeps the alpha = beta symmetry of the start. The reference now starts from RHF orbitals with
  the alpha HOMO/LUMO mixed by 45 degrees and checks the Hessian at the end (positive, 0.610, equal to DUSK's). debug_bs.py.
* ld_w_svpd_1e2 / ld_wd_svpd_3e3: pyscf's DIIS stalls at |g| ~ 1e-3 when overlap eigenvalues are projected out by
  canonical orthogonalisation (thresholds 1e-2, 3e-3); with DIIS off and level shift 0.5 it converges to DUSK's energy
  (1e-13). debug_ld.py.
* The first pyscf gly15 run wrote its 26 GB DF tensor to the head node's /tmp (root partition, 91 % full); the restarted
  runs use TMPDIR in the work directory. The orphaned file of the killed run was removed.

## How to reproduce

Windows: `python cases.py` (inputs), `python run_dusk.py` (all DUSK runs, cwd runs/), `ce\build.cmd` then
`ce\ce_check.exe ..\geom\water_dimer.xyz ..\geom\water.xyz > ce_out.txt` (DUSK_BASIS_DIR=D:\Claude_SCF\data\basis),
`python compare.py`. One case: `cd runs; dusk_cli.exe <id>.inp out=<id>.json`.
Cluster (/home/lukas/agent-work/dusk/2026-12-04_sweep_special): `bash launch_refs.sh "--only <id>" log.txt` (pyscf;
`--extras` for the C API, scan and CE references), `python -I ref_orca_d4.py . $(which orca) [ids]` after
`module load orca/6.1.1-avx2`.
