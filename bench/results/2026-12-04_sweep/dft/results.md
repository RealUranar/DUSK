# DFT energy sweep: DUSK vs pyscf 2.15.1 / ORCA 6.1.1

168 comparisons, 167 pass, 1 outside tolerance or missing. Tolerances: tolerances.md (fixed before the runs).
Default-grid rows are a grid-error assessment (DUSK grid=3 vs pyscf converged grid), not a correctness check.

| case | quantity | DUSK | reference | difference | tolerance | ref | pass |
|---|---|---|---|---|---|---|---|
| water_hf | E_total | -75.9609698336 | -75.9609698336 | 1.052e-12 | 1e-08 | pyscf | pass |
| water_hf | eps_HOMO | -0.4981931745 | -0.4981931780 | 3.514e-09 | 1e-06 | pyscf | pass |
| oh_hf | E_total | -75.3251000880 | -75.3251000880 | 6.963e-13 | 1e-08 | pyscf | pass |
| oh_hf | <S^2> | 0.7548136476 | 0.7548136452 | 2.442e-09 | 1e-06 | pyscf | pass |
| alanine_hf | E_total | -321.5668844174 | -321.5668844174 | 1.472e-11 | 1e-08 | pyscf | pass |
| alanine_hf | dipole max abs dev. (au) | 1.145e-07 | 0.0000000000 | 1.145e-07 | 1e-05 | pyscf | pass |
| water_svwn | E_total | -75.7951962768 | -75.7951962782 | 1.450e-09 | 1e-06 | pyscf | pass |
| water_svwn | eps_HOMO | -0.2319487484 | -0.2319487319 | -1.654e-08 | 1e-06 | pyscf | pass |
| water_svwn5 | E_total | -75.7951962768 | -75.7951962782 | 1.449e-09 | 1e-06 | pyscf | pass |
| water_svwn5 | eps_HOMO | -0.2319487484 | -0.2319487319 | -1.654e-08 | 1e-06 | pyscf | pass |
| water_svwn_rpa | E_total | -75.9906694709 | -75.9906694723 | 1.456e-09 | 1e-06 | pyscf | pass |
| water_svwn_rpa | eps_HOMO | -0.2503970106 | -0.2503969913 | -1.929e-08 | 1e-06 | pyscf | pass |
| water_pbe | E_total | -76.2720340475 | -76.2720340490 | 1.456e-09 | 1e-06 | pyscf | pass |
| water_pbe | eps_HOMO | -0.2285690114 | -0.2285689988 | -1.258e-08 | 1e-06 | pyscf | pass |
| water_blyp | E_total | -76.3365351286 | -76.3365351300 | 1.440e-09 | 1e-06 | pyscf | pass |
| water_blyp | eps_HOMO | -0.2243479513 | -0.2243479527 | 1.368e-09 | 1e-06 | pyscf | pass |
| water_bp86 | E_total | -76.3585320864 | -76.3585321017 | 1.528e-08 | 1e-06 | pyscf | pass |
| water_bp86 | eps_HOMO | -0.2336485785 | -0.2336485608 | -1.776e-08 | 1e-06 | pyscf | pass |
| water_bp86vwn | E_total | -76.3629286159 | -76.3629286174 | 1.457e-09 | 1e-06 | pyscf | pass |
| water_bp86vwn | eps_HOMO | -0.2337740766 | -0.2337740555 | -2.107e-08 | 1e-06 | pyscf | pass |
| water_revpbe | E_total | -76.3327562772 | -76.3327562787 | 1.457e-09 | 1e-06 | pyscf | pass |
| water_revpbe | eps_HOMO | -0.2278214689 | -0.2278214426 | -2.635e-08 | 1e-06 | pyscf | pass |
| water_tpss | E_total | -76.3600656131 | -76.3600656146 | 1.477e-09 | 1e-06 | pyscf | pass |
| water_tpss | eps_HOMO | -0.2355444843 | -0.2355444663 | -1.797e-08 | 1e-06 | pyscf | pass |
| water_scan | E_total | -76.3273496451 | -76.3273503077 | 6.626e-07 | 1e-06 | pyscf | pass |
| water_scan | eps_HOMO | -0.2492198426 | -0.2492195575 | -2.851e-07 | 1e-06 | pyscf | pass |
| water_r2scan | E_total | -76.3173383045 | -76.3173383065 | 1.979e-09 | 1e-06 | pyscf | pass |
| water_r2scan | eps_HOMO | -0.2493332840 | -0.2493332942 | 1.015e-08 | 1e-06 | pyscf | pass |
| water_m06l | E_total | -76.3499459665 | -76.3499459694 | 2.899e-09 | 1e-06 | pyscf | pass |
| water_m06l | eps_HOMO | -0.2513616980 | -0.2513616836 | -1.436e-08 | 1e-06 | pyscf | pass |
| water_b97mv | E_total | -76.3299903656 | -76.3299903630 | -2.587e-09 | 1e-06 | pyscf | pass |
| water_b97mv | eps_HOMO | -0.2565043184 | -0.2565043026 | -1.583e-08 | 1e-06 | pyscf | pass |
| water_b3lyp | E_total | -76.3581603017 | -76.3581603029 | 1.161e-09 | 1e-06 | pyscf | pass |
| water_b3lyp | eps_HOMO | -0.2920051679 | -0.2920051750 | 7.053e-09 | 1e-06 | pyscf | pass |
| water_b3lyp5 | E_total | -76.3210113563 | -76.3210113574 | 1.159e-09 | 1e-06 | pyscf | pass |
| water_b3lyp5 | eps_HOMO | -0.2884934288 | -0.2884934358 | 7.041e-09 | 1e-06 | pyscf | pass |
| water_pbe0 | E_total | -76.2762830512 | -76.2762830523 | 1.102e-09 | 1e-06 | pyscf | pass |
| water_pbe0 | eps_HOMO | -0.3055004765 | -0.3055004875 | 1.099e-08 | 1e-06 | pyscf | pass |
| water_tpssh | E_total | -76.3531385270 | -76.3531385284 | 1.333e-09 | 1e-06 | pyscf | pass |
| water_tpssh | eps_HOMO | -0.2656385483 | -0.2656385352 | -1.315e-08 | 1e-06 | pyscf | pass |
| water_m062x | E_total | -76.3231679359 | -76.3231679373 | 1.433e-09 | 1e-06 | pyscf | pass |
| water_m062x | eps_HOMO | -0.3768412538 | -0.3768411835 | -7.029e-08 | 1e-06 | pyscf | pass |
| water_wb97x | E_total | -76.3377011843 | -76.3377011854 | 1.191e-09 | 1e-06 | pyscf | pass |
| water_wb97x | eps_HOMO | -0.4024706223 | -0.4024706178 | -4.512e-09 | 1e-06 | pyscf | pass |
| water_wb97xv | E_total | -76.3289843680 | -76.3289843644 | -3.628e-09 | 1e-06 | pyscf | pass |
| water_wb97xv | eps_HOMO | -0.4021771107 | -0.4021770954 | -1.524e-08 | 1e-06 | pyscf | pass |
| water_wb97mv | E_total | -76.3254790465 | -76.3254790401 | -6.430e-09 | 1e-06 | pyscf | pass |
| water_wb97mv | eps_HOMO | -0.3994692215 | -0.3994692030 | -1.849e-08 | 1e-06 | pyscf | pass |
| water_camb3lyp | E_total | -76.3297702261 | -76.3297702272 | 1.148e-09 | 1e-06 | pyscf | pass |
| water_camb3lyp | eps_HOMO | -0.3616489667 | -0.3616489673 | 6.526e-10 | 1e-06 | pyscf | pass |
| water_hse06 | E_total | -76.2826459840 | -76.2826458344 | -1.496e-07 | 1e-06 | pyscf | pass |
| water_hse06 | eps_HOMO | -0.2900185227 | -0.2900185382 | 1.553e-08 | 1e-06 | pyscf | pass |
| water_lcwpbe | E_total | -76.3187343354 | -76.3187342080 | -1.274e-07 | 1e-06 | pyscf | pass |
| water_lcwpbe | eps_HOMO | -0.4155067486 | -0.4155067512 | 2.610e-09 | 1e-06 | pyscf | pass |
| oh_svwn | E_total | -75.0970942228 | -75.0970942243 | 1.476e-09 | 1e-06 | pyscf | pass |
| oh_svwn | <S^2> | 0.7514769860 | 0.7514769860 | 2.234e-11 | 1e-06 | pyscf | pass |
| oh_svwn_rpa | E_total | -75.2726835716 | -75.2726835731 | 1.465e-09 | 1e-06 | pyscf | pass |
| oh_svwn_rpa | <S^2> | 0.7513523756 | 0.7513523753 | 3.126e-10 | 1e-06 | pyscf | pass |
| oh_svwn5 | E_total | -75.0971509548 | -75.0971509563 | 1.458e-09 | 1e-06 | pyscf | pass |
| oh_svwn5 | <S^2> | 0.7514832543 | 0.7514832543 | 3.785e-12 | 1e-06 | pyscf | pass |
| oh_pbe | E_total | -75.5811926337 | -75.5811926352 | 1.442e-09 | 1e-06 | pyscf | pass |
| oh_pbe | <S^2> | 0.7515442505 | 0.7515442502 | 3.627e-10 | 1e-06 | pyscf | pass |
| oh_blyp | E_total | -75.6508724161 | -75.6508724176 | 1.460e-09 | 1e-06 | pyscf | pass |
| oh_blyp | <S^2> | 0.7515055113 | 0.7515055110 | 2.550e-10 | 1e-06 | pyscf | pass |
| oh_revpbe | E_total | -75.6426655420 | -75.6426655433 | 1.363e-09 | 1e-06 | pyscf | pass |
| oh_revpbe | <S^2> | 0.7516466311 | 0.7516466311 | 1.308e-11 | 1e-06 | pyscf | pass |
| oh_tpss | E_total | -75.6727537590 | -75.6727537596 | 6.271e-10 | 1e-06 | pyscf | pass |
| oh_tpss | <S^2> | 0.7518457574 | 0.7518457577 | -3.091e-10 | 1e-06 | pyscf | pass |
| oh_scan | E_total | -75.6409257021 | -75.6409260992 | 3.971e-07 | 1e-06 | pyscf | pass |
| oh_scan | <S^2> | 0.7526460397 | 0.7526466870 | -6.473e-07 | 1e-06 | pyscf | pass |
| oh_r2scan | E_total | -75.6297006606 | -75.6297006463 | -1.426e-08 | 1e-06 | pyscf | pass |
| oh_r2scan | <S^2> | 0.7525997373 | 0.7525997188 | 1.844e-08 | 1e-06 | pyscf | pass |
| oh_m06l | E_total | -75.6593253594 | -75.6593253877 | 2.829e-08 | 1e-06 | pyscf | pass |
| oh_m06l | <S^2> | 0.7530981382 | 0.7530981484 | -1.021e-08 | 1e-06 | pyscf | pass |
| oh_b3lyp | E_total | -75.6673259432 | -75.6673259443 | 1.109e-09 | 1e-06 | pyscf | pass |
| oh_b3lyp | <S^2> | 0.7517992024 | 0.7517992021 | 3.096e-10 | 1e-06 | pyscf | pass |
| oh_pbe0 | E_total | -75.5876514259 | -75.5876514270 | 1.153e-09 | 1e-06 | pyscf | pass |
| oh_pbe0 | <S^2> | 0.7519790838 | 0.7519790840 | -2.144e-10 | 1e-06 | pyscf | pass |
| oh_m062x | E_total | -75.6332151853 | -75.6332151603 | -2.503e-08 | 1e-06 | pyscf | pass |
| oh_m062x | <S^2> | 0.7520036011 | 0.7520035983 | 2.838e-09 | 1e-06 | pyscf | pass |
| oh_wb97x | E_total | -75.6463133039 | -75.6463133050 | 1.082e-09 | 1e-06 | pyscf | pass |
| oh_wb97x | <S^2> | 0.7521926586 | 0.7521926587 | -1.635e-10 | 1e-06 | pyscf | pass |
| oh_wb97xv | E_total | -75.6385659972 | -75.6385660007 | 3.516e-09 | 1e-06 | pyscf | pass |
| oh_wb97xv | <S^2> | 0.7517676048 | 0.7517676054 | -5.631e-10 | 1e-06 | pyscf | pass |
| oh_wb97mv | E_total | -75.6387149755 | -75.6387149796 | 4.060e-09 | 1e-06 | pyscf | pass |
| oh_wb97mv | <S^2> | 0.7519616400 | 0.7519616405 | -4.492e-10 | 1e-06 | pyscf | pass |
| oh_camb3lyp | E_total | -75.6408809868 | -75.6408809881 | 1.212e-09 | 1e-06 | pyscf | pass |
| oh_camb3lyp | <S^2> | 0.7517966893 | 0.7517966898 | -4.877e-10 | 1e-06 | pyscf | pass |
| oh_hse06 | E_total | -75.5946826645 | -75.5946826577 | -6.791e-09 | 1e-06 | pyscf | pass |
| oh_hse06 | <S^2> | 0.7519749209 | 0.7519749217 | -7.938e-10 | 1e-06 | pyscf | pass |
| oh_lcwpbe | E_total | -75.6244125095 | -75.6244124839 | -2.559e-08 | 1e-06 | pyscf | pass |
| oh_lcwpbe | <S^2> | 0.7516232432 | 0.7516232443 | -1.101e-09 | 1e-06 | pyscf | pass |
| alanine_pbe | E_total | -323.0827640645 | -323.0827640695 | 5.051e-09 | 1e-06 | pyscf | pass |
| alanine_pbe | dipole max abs dev. (au) | 1.502e-07 | 0.0000000000 | 1.502e-07 | 1e-05 | pyscf | pass |
| alanine_b3lyp | E_total | -323.4541381405 | -323.4541381445 | 4.015e-09 | 1e-06 | pyscf | pass |
| alanine_b3lyp | dipole max abs dev. (au) | 1.316e-07 | 0.0000000000 | 1.316e-07 | 1e-05 | pyscf | pass |
| alanine_pbe0 | E_total | -323.0965848959 | -323.0965848997 | 3.814e-09 | 1e-06 | pyscf | pass |
| alanine_pbe0 | dipole max abs dev. (au) | 5.388e-08 | 0.0000000000 | 5.388e-08 | 1e-05 | pyscf | pass |
| alanine_tpss | E_total | -323.5008266923 | -323.5008266975 | 5.119e-09 | 1e-06 | pyscf | pass |
| alanine_tpss | dipole max abs dev. (au) | 7.610e-08 | 0.0000000000 | 7.610e-08 | 1e-05 | pyscf | pass |
| alanine_r2scan | E_total | -323.2803182460 | -323.2803182460 | 1.842e-11 | 1e-06 | pyscf | pass |
| alanine_r2scan | dipole max abs dev. (au) | 3.204e-07 | 0.0000000000 | 3.204e-07 | 1e-05 | pyscf | pass |
| alanine_wb97xv | E_total | -323.3545700779 | -323.3545701027 | 2.488e-08 | 1e-06 | pyscf | pass |
| alanine_wb97xv | dipole max abs dev. (au) | 6.793e-07 | 0.0000000000 | 6.793e-07 | 1e-05 | pyscf | pass |
| alanine_camb3lyp | E_total | -323.3106194228 | -323.3106194268 | 3.978e-09 | 1e-06 | pyscf | pass |
| alanine_camb3lyp | dipole max abs dev. (au) | 1.566e-07 | 0.0000000000 | 1.566e-07 | 1e-05 | pyscf | pass |
| alanine_m062x | E_total | -323.3057067482 | -323.3057067532 | 4.997e-09 | 1e-06 | pyscf | pass |
| alanine_m062x | dipole max abs dev. (au) | 1.580e-07 | 0.0000000000 | 1.580e-07 | 1e-05 | pyscf | pass |
| water_svwn_g3 | E_total default grid | -75.7951965144 | -75.7951962782 | -2.362e-07 | 5e-05 | pyscf conv. grid | pass |
| water_svwn5_g3 | E_total default grid | -75.7951965144 | -75.7951962782 | -2.362e-07 | 5e-05 | pyscf conv. grid | pass |
| water_svwn_rpa_g3 | E_total default grid | -75.9906697106 | -75.9906694723 | -2.383e-07 | 5e-05 | pyscf conv. grid | pass |
| water_pbe_g3 | E_total default grid | -76.2720341934 | -76.2720340490 | -1.444e-07 | 5e-05 | pyscf conv. grid | pass |
| water_blyp_g3 | E_total default grid | -76.3365353002 | -76.3365351300 | -1.701e-07 | 5e-05 | pyscf conv. grid | pass |
| water_bp86_g3 | E_total default grid | -76.3585326703 | -76.3585321017 | -5.686e-07 | 5e-05 | pyscf conv. grid | pass |
| water_bp86vwn_g3 | E_total default grid | -76.3629287583 | -76.3629286174 | -1.409e-07 | 5e-05 | pyscf conv. grid | pass |
| water_revpbe_g3 | E_total default grid | -76.3327563933 | -76.3327562787 | -1.146e-07 | 5e-05 | pyscf conv. grid | pass |
| water_tpss_g3 | E_total default grid | -76.3600654487 | -76.3600656146 | 1.659e-07 | 5e-05 | pyscf conv. grid | pass |
| water_scan_g3 | E_total default grid | -76.3277872939 | -76.3273503077 | -4.370e-04 | 5e-05 | pyscf conv. grid | FAIL |
| water_r2scan_g3 | E_total default grid | -76.3173381089 | -76.3173383065 | 1.976e-07 | 5e-05 | pyscf conv. grid | pass |
| water_m06l_g3 | E_total default grid | -76.3499479577 | -76.3499459694 | -1.988e-06 | 5e-05 | pyscf conv. grid | pass |
| water_b97mv_g3 | E_total default grid | -76.3299898224 | -76.3299903630 | 5.406e-07 | 5e-05 | pyscf conv. grid | pass |
| water_b3lyp_g3 | E_total default grid | -76.3581604479 | -76.3581603029 | -1.451e-07 | 5e-05 | pyscf conv. grid | pass |
| water_b3lyp5_g3 | E_total default grid | -76.3210115021 | -76.3210113574 | -1.447e-07 | 5e-05 | pyscf conv. grid | pass |
| water_pbe0_g3 | E_total default grid | -76.2762831580 | -76.2762830523 | -1.057e-07 | 5e-05 | pyscf conv. grid | pass |
| water_tpssh_g3 | E_total default grid | -76.3531383815 | -76.3531385284 | 1.469e-07 | 5e-05 | pyscf conv. grid | pass |
| water_m062x_g3 | E_total default grid | -76.3231655685 | -76.3231679373 | 2.369e-06 | 5e-05 | pyscf conv. grid | pass |
| water_wb97x_g3 | E_total default grid | -76.3377017832 | -76.3377011854 | -5.977e-07 | 5e-05 | pyscf conv. grid | pass |
| water_wb97xv_g3 | E_total default grid | -76.3289839953 | -76.3289843644 | 3.690e-07 | 5e-05 | pyscf conv. grid | pass |
| water_wb97mv_g3 | E_total default grid | -76.3254789668 | -76.3254790401 | 7.332e-08 | 5e-05 | pyscf conv. grid | pass |
| water_camb3lyp_g3 | E_total default grid | -76.3297703758 | -76.3297702272 | -1.486e-07 | 5e-05 | pyscf conv. grid | pass |
| water_hse06_g3 | E_total default grid | -76.2826487240 | -76.2826458344 | -2.890e-06 | 5e-05 | pyscf conv. grid | pass |
| water_lcwpbe_g3 | E_total default grid | -76.3187373249 | -76.3187342080 | -3.117e-06 | 5e-05 | pyscf conv. grid | pass |
| alanine_pbe_g3 | E_total default grid | -323.0827628232 | -323.0827640695 | 1.246e-06 | 1e-04 | pyscf conv. grid | pass |
| alanine_b3lyp_g3 | E_total default grid | -323.4541363695 | -323.4541381445 | 1.775e-06 | 1e-04 | pyscf conv. grid | pass |
| alanine_wb97xv_g3 | E_total default grid | -323.3545671195 | -323.3545701027 | 2.983e-06 | 1e-04 | pyscf conv. grid | pass |
| water_svwn5 (ORCA LDA) | E_total | -75.7951962768 | -75.7951962562 | -2.052e-08 | 5e-05 | ORCA | pass |
| water_svwn_rpa (ORCA VWN3) | E_total | -75.9906694709 | -75.9906694503 | -2.057e-08 | 5e-05 | ORCA | pass |
| water_pbe (ORCA PBE) | E_total | -76.2720340475 | -76.2720340661 | 1.862e-08 | 5e-05 | ORCA | pass |
| water_blyp (ORCA BLYP) | E_total | -76.3365351286 | -76.3365351479 | 1.927e-08 | 5e-05 | ORCA | pass |
| water_revpbe (ORCA revPBE) | E_total | -76.3327562772 | -76.3327562980 | 2.081e-08 | 5e-05 | ORCA | pass |
| water_tpss (ORCA TPSS) | E_total | -76.3600656131 | -76.3600647677 | -8.454e-07 | 5e-05 | ORCA | pass |
| water_r2scan (ORCA r2SCAN) | E_total | -76.3173383045 | -76.3173381519 | -1.526e-07 | 5e-05 | ORCA | pass |
| water_m06l (ORCA M06L) | E_total | -76.3499459665 | -76.3499456716 | -2.948e-07 | 5e-05 | ORCA | pass |
| water_b97mv (ORCA B97M-V) | E_total | -76.3299903656 | -76.3299907032 | 3.377e-07 | 5e-05 | ORCA | pass |
| water_b3lyp (ORCA B3LYP/G) | E_total | -76.3581603017 | -76.3581603137 | 1.195e-08 | 5e-05 | ORCA | pass |
| water_b3lyp5 (ORCA B3LYP) | E_total | -76.3210113563 | -76.3210113682 | 1.196e-08 | 5e-05 | ORCA | pass |
| water_pbe0 (ORCA PBE0) | E_total | -76.2762830512 | -76.2762830631 | 1.192e-08 | 5e-05 | ORCA | pass |
| water_tpssh (ORCA TPSSh) | E_total | -76.3531385270 | -76.3531376772 | -8.498e-07 | 5e-05 | ORCA | pass |
| water_m062x (ORCA M062X) | E_total | -76.3231679359 | -76.3231690544 | 1.119e-06 | 5e-05 | ORCA | pass |
| water_wb97x (ORCA wB97X) | E_total | -76.3377011843 | -76.3376965185 | -4.666e-06 | 5e-05 | ORCA | pass |
| water_wb97xv (ORCA wB97X-V) | E_total | -76.3289843680 | -76.3289809935 | -3.374e-06 | 5e-05 | ORCA | pass |
| water_wb97mv (ORCA wB97M-V) | E_total | -76.3254790465 | -76.3254792503 | 2.038e-07 | 5e-05 | ORCA | pass |
| water_camb3lyp (ORCA CAM-B3LYP) | E_total | -76.3297702261 | -76.3297702343 | 8.253e-09 | 5e-05 | ORCA | pass |
| water_pbe_d4 (ORCA PBE) | D4 energy | -1.954e-04 | -1.954e-04 | -3.240e-10 | 1e-07 | ORCA | pass |
| water_b3lyp_d4 (ORCA B3LYP/G) | D4 energy | -3.097e-04 | -3.097e-04 | -3.629e-11 | 1e-07 | ORCA | pass |
| water_pbe0_d4 (ORCA PBE0) | D4 energy | -1.564e-04 | -1.564e-04 | 2.319e-10 | 1e-07 | ORCA | pass |
| water_tpss_d4 (ORCA TPSS) | D4 energy | -2.666e-04 | -2.666e-04 | -4.882e-10 | 1e-07 | ORCA | pass |
| water_r2scan_d4 (ORCA r2SCAN) | D4 energy | -4.677e-05 | -4.677e-05 | 4.338e-10 | 1e-07 | ORCA | pass |
| alanine_pbe_d4 (ORCA PBE) | D4 energy | -0.0092937160 | -0.0092937160 | 3.354e-11 | 1e-07 | ORCA | pass |
| alanine_pbe_d4 (ORCA PBE) | E_total (no disp.) | -323.0827640645 | -323.0827644494 | 3.849e-07 | 5e-05 | ORCA | pass |
| alanine_b3lyp_d4 (ORCA B3LYP/G) | D4 energy | -0.0147504714 | -0.0147504710 | -3.884e-10 | 1e-07 | ORCA | pass |
| alanine_b3lyp_d4 (ORCA B3LYP/G) | E_total (no disp.) | -323.4541381405 | -323.4541385639 | 4.234e-07 | 5e-05 | ORCA | pass |
| alanine_pbe0_d4 (ORCA PBE0) | D4 energy | -0.0077703648 | -0.0077703650 | 1.740e-10 | 1e-07 | ORCA | pass |
| alanine_pbe0_d4 (ORCA PBE0) | E_total (no disp.) | -323.0965848959 | -323.0965851252 | 2.293e-07 | 5e-05 | ORCA | pass |
| alanine_tpss_d4 (ORCA TPSS) | D4 energy | -0.0125926865 | -0.0125926860 | -4.979e-10 | 1e-07 | ORCA | pass |
| alanine_tpss_d4 (ORCA TPSS) | E_total (no disp.) | -323.5008266923 | -323.5008228727 | -3.820e-06 | 5e-05 | ORCA | pass |
| alanine_r2scan_d4 (ORCA r2SCAN) | D4 energy | -0.0023946025 | -0.0023946030 | 4.749e-10 | 1e-07 | ORCA | pass |
| alanine_r2scan_d4 (ORCA r2SCAN) | E_total (no disp.) | -323.2803182460 | -323.2803151246 | -3.121e-06 | 5e-05 | ORCA | pass |

## Notes

* Setup: DUSK grid=5 radial_points=300 nl_grid=3, convergence=tight (inputs/*.inp, out/*.json); pyscf (300,1454) unpruned, VV10 (75,302), pyscf's own def2-svp (not DUSK's .gbs), geometry in bohr with DUSK's constant (ref/pyscf_*.json); ORCA DefGrid3 + AngularGrid 7 + IntAcc 8, NoRI NoCOSX, SCNL for VV10, libxc's PBE mu/beta for PBE/PBE0/revPBE (ref/orca_*.json). Cluster scripts and raw outputs: /home/lukas/agent-work/dusk/2026-12-04_sweep_dft/.
* Setup mismatches ruled out on the reference side: ORCA's BP86 has a PW92 local part (no libxc id; differs from libxc gga_c_p86 by 1.6e-3 and gga_c_p86vwn by 2.8e-3 Eh), so BP86 is checked against pyscf only, in both libxc variants; ORCA's default PBE constants are rounded (1.4e-5 Eh on water, 6.6e-5 on alanine), fixed with XMuePBE/CBetaPBE; pyscf oh_r2scan did not reach conv_tol_grad 1e-7 (energy already within 6e-10 of DUSK), rerun with 3e-7; the head node's /tmp and the /home quota filled during the run, the affected pyscf/ORCA cases were rerun.
* Definitions: DUSK `svwn`/`lda` = lda_x + lda_c_vwn_3 (Gaussian's SVWN; identical to VWN5 closed-shell, differs open-shell: checked on OH), `svwn5` = VWN5, `b3lyp` = VWN_RPA (= ORCA B3LYP/G), `b3lyp5` = VWN5 (= ORCA B3LYP), `pbe0` = PBEh. Range-separation parameters as libxc 7.1.2 reads them are in the table below; DUSK's libxc is 6.2.2, and the energies agree to <=1.5e-7 Eh, so no parameter changed between the versions for these functionals.
* SCAN grid (DUSK vs pyscf converged, water): grid 3 -4.4e-4, grid 3 + radial 200 -8.5e-6, grid 4 -2.3e-5, grid 5 -2.2e-5, grid 5 + radial 200 -3.4e-7, grid 5 + radial 300 +6.6e-7 Eh (scan_grid/*.json). The radial grid is the error; the known 2.3e-5 is DUSK's level-5 radial grid (150 points), not a definition difference.
* D3: DUSK has no D3 (dispersion=none|d4). dftd4-python is not installed in the pyscf env; D4 was checked against ORCA's D4.

## Functional parameters as pyscf/libxc 7 reads them (information)

| case | xc | omega, alpha (full HF), beta-part | VV10 |
|---|---|---|---|
| water_svwn | LDA_X,LDA_C_VWN_3 | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_svwn5 | LDA_X,LDA_C_VWN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_svwn_rpa | LDA_X,LDA_C_VWN_RPA | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_pbe | GGA_X_PBE,GGA_C_PBE | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_blyp | GGA_X_B88,GGA_C_LYP | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_bp86 | GGA_X_B88,GGA_C_P86 | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_bp86vwn | GGA_X_B88,GGA_C_P86VWN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_revpbe | GGA_X_PBE_R,GGA_C_PBE | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_tpss | MGGA_X_TPSS,MGGA_C_TPSS | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_scan | MGGA_X_SCAN,MGGA_C_SCAN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_r2scan | MGGA_X_R2SCAN,MGGA_C_R2SCAN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_m06l | MGGA_X_M06_L,MGGA_C_M06_L | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| water_b97mv | MGGA_XC_B97M_V | omega 0.000, alpha 0.000, hyb 0.000 | nlc True |
| water_b3lyp | HYB_GGA_XC_B3LYP | omega 0.000, alpha 0.200, hyb 0.200 | nlc False |
| water_b3lyp5 | HYB_GGA_XC_B3LYP5 | omega 0.000, alpha 0.200, hyb 0.200 | nlc False |
| water_pbe0 | HYB_GGA_XC_PBEH | omega 0.000, alpha 0.250, hyb 0.250 | nlc False |
| water_tpssh | HYB_MGGA_XC_TPSSH | omega 0.000, alpha 0.100, hyb 0.100 | nlc False |
| water_m062x | HYB_MGGA_X_M06_2X,MGGA_C_M06_2X | omega 0.000, alpha 0.540, hyb 0.540 | nlc False |
| water_wb97x | HYB_GGA_XC_WB97X | omega 0.300, alpha 1.000, hyb 0.158 | nlc False |
| water_wb97xv | HYB_GGA_XC_WB97X_V | omega 0.300, alpha 1.000, hyb 0.167 | nlc True |
| water_wb97mv | HYB_MGGA_XC_WB97M_V | omega 0.300, alpha 1.000, hyb 0.150 | nlc True |
| water_camb3lyp | HYB_GGA_XC_CAM_B3LYP | omega 0.330, alpha 0.650, hyb 0.190 | nlc False |
| water_hse06 | HYB_GGA_XC_HSE06 | omega 0.110, alpha 0.000, hyb 0.250 | nlc False |
| water_lcwpbe | HYB_GGA_XC_LC_WPBE | omega 0.400, alpha 1.000, hyb 0.000 | nlc False |
| oh_svwn | LDA_X,LDA_C_VWN_3 | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_svwn_rpa | LDA_X,LDA_C_VWN_RPA | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_svwn5 | LDA_X,LDA_C_VWN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_pbe | GGA_X_PBE,GGA_C_PBE | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_blyp | GGA_X_B88,GGA_C_LYP | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_revpbe | GGA_X_PBE_R,GGA_C_PBE | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_tpss | MGGA_X_TPSS,MGGA_C_TPSS | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_scan | MGGA_X_SCAN,MGGA_C_SCAN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_r2scan | MGGA_X_R2SCAN,MGGA_C_R2SCAN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_m06l | MGGA_X_M06_L,MGGA_C_M06_L | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| oh_b3lyp | HYB_GGA_XC_B3LYP | omega 0.000, alpha 0.200, hyb 0.200 | nlc False |
| oh_pbe0 | HYB_GGA_XC_PBEH | omega 0.000, alpha 0.250, hyb 0.250 | nlc False |
| oh_m062x | HYB_MGGA_X_M06_2X,MGGA_C_M06_2X | omega 0.000, alpha 0.540, hyb 0.540 | nlc False |
| oh_wb97x | HYB_GGA_XC_WB97X | omega 0.300, alpha 1.000, hyb 0.158 | nlc False |
| oh_wb97xv | HYB_GGA_XC_WB97X_V | omega 0.300, alpha 1.000, hyb 0.167 | nlc True |
| oh_wb97mv | HYB_MGGA_XC_WB97M_V | omega 0.300, alpha 1.000, hyb 0.150 | nlc True |
| oh_camb3lyp | HYB_GGA_XC_CAM_B3LYP | omega 0.330, alpha 0.650, hyb 0.190 | nlc False |
| oh_hse06 | HYB_GGA_XC_HSE06 | omega 0.110, alpha 0.000, hyb 0.250 | nlc False |
| oh_lcwpbe | HYB_GGA_XC_LC_WPBE | omega 0.400, alpha 1.000, hyb 0.000 | nlc False |
| alanine_pbe | GGA_X_PBE,GGA_C_PBE | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| alanine_b3lyp | HYB_GGA_XC_B3LYP | omega 0.000, alpha 0.200, hyb 0.200 | nlc False |
| alanine_pbe0 | HYB_GGA_XC_PBEH | omega 0.000, alpha 0.250, hyb 0.250 | nlc False |
| alanine_tpss | MGGA_X_TPSS,MGGA_C_TPSS | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| alanine_r2scan | MGGA_X_R2SCAN,MGGA_C_R2SCAN | omega 0.000, alpha 0.000, hyb 0.000 | nlc False |
| alanine_wb97xv | HYB_GGA_XC_WB97X_V | omega 0.300, alpha 1.000, hyb 0.167 | nlc True |
| alanine_camb3lyp | HYB_GGA_XC_CAM_B3LYP | omega 0.330, alpha 0.650, hyb 0.190 | nlc False |
| alanine_m062x | HYB_MGGA_X_M06_2X,MGGA_C_M06_2X | omega 0.000, alpha 0.540, hyb 0.540 | nlc False |
