# DUSK per-phase SCF time, main c86917d, BITE 78931c4, node AKL010

Phase = exclusive seconds (t_*), % of wall_run. Inclusive/cpu entries listed separately. n=3 per case (interleaved).

## 1 sucrose SVP HF direct t23: wall_run mean 36.94 s (min 36.80, max 37.07), iterations 10,10,10, nbf 432, naux 0, npts 0, converged 1,1,1
  t_jk_build                  36.415 s   98.6 %
  t_fock_diag                  0.292 s    0.8 %
  i_guess                      1.184 s    3.2 %  [inclusive]
  i_jk_build                  36.415 s   98.6 %  [inclusive]
  t_untimed                    0.100 s
## 2 sucrose SVP HF RI t23: wall_run mean 5.95 s (min 5.91, max 6.02), iterations 10,10,10, nbf 432, naux 2143, npts 0, converged 1,1,1
  t_guess                      0.036 s    0.6 %
  t_ri_fitter                  0.059 s    1.0 %
  t_ri_btensor                 0.949 s   15.9 %
  t_ri_j                       0.305 s    5.1 %
  t_ri_k                       0.118 s    2.0 %
  t_ri_k_factor                0.040 s    0.7 %
  t_ri_k_dgemm                 3.178 s   53.4 %
  t_ri_k_dsyrk                 0.781 s   13.1 %
  t_fock_diag                  0.286 s    4.8 %
  t_commutator                 0.040 s    0.7 %
  t_diis                       0.058 s    1.0 %
  i_guess                      0.858 s   14.4 %  [inclusive]
  i_jk_setup                   1.008 s   16.9 %  [inclusive]
  i_jk_build                   4.431 s   74.4 %  [inclusive]
  i_ri_k                       4.120 s   69.2 %  [inclusive]
  t_untimed                    0.099 s
## 3 sucrose SVP HF stored t23: wall_run mean 10.33 s (min 10.29, max 10.36), iterations 10,10,10, nbf 432, naux 0, npts 0, converged 1,1,1
  t_stored_eri_setup           4.102 s   39.7 %
  t_jk_build                   5.733 s   55.5 %
  t_fock_diag                  0.271 s    2.6 %
  t_diis                       0.056 s    0.5 %
  i_guess                      0.269 s    2.6 %  [inclusive]
  i_jk_setup                   4.102 s   39.7 %  [inclusive]
  i_jk_build                   5.733 s   55.5 %  [inclusive]
  t_untimed                    0.099 s
## 4a alanine TZVP r2SCAN RI t23: wall_run mean 37.89 s (min 37.69, max 38.01), iterations 9,9,9, nbf 228, naux 582, npts 135583, converged 1,1,1
  t_ri_j                       0.341 s    0.9 %
  t_xc_blocks                 34.225 s   90.3 %
  t_second_order               2.918 s    7.7 %
  i_guess                      0.300 s    0.8 %  [inclusive]
  i_jk_build                   0.353 s    0.9 %  [inclusive]
  i_xc                         1.557 s    4.1 %  [inclusive]
  i_xc_response               32.797 s   86.5 %  [inclusive]
  i_second_order              35.732 s   94.3 %  [inclusive]
  c_ao_values                  1.231 s    3.2 %  [cpu-s summed over threads]
  c_density                  305.604 s  806.5 %  [cpu-s summed over threads]
  c_libxc                     32.204 s   85.0 %  [cpu-s summed over threads]
  c_vxc_assembly             352.987 s  931.5 %  [cpu-s summed over threads]
  t_untimed                    0.041 s
## 4b alanine TZVP PBE RI t23: wall_run mean 1.43 s (min 1.41, max 1.45), iterations 17,17,17, nbf 228, naux 582, npts 135583, converged 1,1,1
  t_guess                      0.073 s    5.1 %
  t_ri_fitter                  0.008 s    0.5 %
  t_ri_btensor                 0.066 s    4.6 %
  t_grid_build                 0.044 s    3.1 %
  t_ri_j                       0.053 s    3.7 %
  t_xc_blocks                  0.951 s   66.5 %
  t_fock_diag                  0.116 s    8.1 %
  t_commutator                 0.018 s    1.3 %
  t_diis                       0.045 s    3.2 %
  i_guess                      0.187 s   13.1 %  [inclusive]
  i_jk_setup                   0.074 s    5.2 %  [inclusive]
  i_xc_setup                   0.049 s    3.4 %  [inclusive]
  i_jk_build                   0.055 s    3.8 %  [inclusive]
  i_xc                         0.887 s   62.1 %  [inclusive]
  i_xc_response                0.068 s    4.7 %  [inclusive]
  c_ao_values                  1.099 s   76.9 %  [cpu-s summed over threads]
  c_density                    8.806 s  616.1 %  [cpu-s summed over threads]
  c_libxc                      1.316 s   92.1 %  [cpu-s summed over threads]
  c_vxc_assembly               6.174 s  432.0 %  [cpu-s summed over threads]
  t_untimed                    0.045 s
## 4c sucrose TZVP r2SCAN RI t23: wall_run mean 48.77 s (min 48.74, max 48.81), iterations 12,12,12, nbf 845, naux 2143, npts 453746, converged 1,1,1
  t_ri_btensor                 3.218 s    6.6 %
  t_grid_build                 0.345 s    0.7 %
  t_ri_j                       1.297 s    2.7 %
  t_xc_blocks                 40.868 s   83.8 %
  t_fock_diag                  1.826 s    3.7 %
  t_diis                       0.315 s    0.6 %
  i_guess                      3.447 s    7.1 %  [inclusive]
  i_jk_setup                   3.276 s    6.7 %  [inclusive]
  i_xc_setup                   0.366 s    0.8 %  [inclusive]
  i_jk_build                   1.321 s    2.7 %  [inclusive]
  i_xc                        35.517 s   72.8 %  [inclusive]
  i_xc_response                5.399 s   11.1 %  [inclusive]
  c_ao_values                  6.822 s   14.0 %  [cpu-s summed over threads]
  c_density                  269.286 s  552.1 %  [cpu-s summed over threads]
  c_libxc                      6.201 s   12.7 %  [cpu-s summed over threads]
  c_vxc_assembly             319.749 s  655.6 %  [cpu-s summed over threads]
  t_untimed                    0.449 s
## 5a sucrose SVP HF direct t1: wall_run mean 516.85 s (min 516.47, max 517.37), iterations 10,10,10, nbf 432, naux 0, npts 0, converged 1,1,1
  t_jk_build                 516.350 s   99.9 %
  i_guess                      7.389 s    1.4 %  [inclusive]
  i_jk_build                 516.350 s   99.9 %  [inclusive]
  t_untimed                    0.090 s
## 5b sucrose SVP HF direct t8: wall_run mean 73.86 s (min 73.73, max 74.06), iterations 10,10,10, nbf 432, naux 0, npts 0, converged 1,1,1
  t_jk_build                  73.467 s   99.5 %
  i_guess                      1.156 s    1.6 %  [inclusive]
  i_jk_build                  73.467 s   99.5 %  [inclusive]
  t_untimed                    0.084 s
