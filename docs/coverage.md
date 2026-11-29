# Test coverage (llvm-cov, source-based; `tools\coverage.ps1`)

Whole test suite, fast and slow labels, one Windows run. A line counts as reached when any test executes it;
that says nothing about whether its result is checked. Templates and inline functions count once per file.

Total: 3673/3839 lines = 95.7 %.

| file | lines reached | % | functions reached | branch sides taken |
|---|---|---|---|---|
| `include/dusk/input.hpp` | 1/1 | 100.0 | 1/1 | 4/4 |
| `include/dusk/matrix.hpp` | 7/7 | 100.0 | 7/7 | 0/0 |
| `include/dusk/options.hpp` | 3/3 | 100.0 | 3/3 | 0/0 |
| `include/dusk/perturbation.hpp` | 9/9 | 100.0 | 6/6 | 0/0 |
| `include/dusk/scf.hpp` | 1/1 | 100.0 | 1/1 | 2/2 |
| `src/capi/capi.cpp` | 320/338 | 94.7 | 71/77 | 104/144 |
| `src/core/blas.hpp` | 52/53 | 98.1 | 6/7 | 22/26 |
| `src/core/linalg.cpp` | 53/55 | 96.4 | 9/9 | 29/40 |
| `src/core/linalg.hpp` | 13/13 | 100.0 | 3/3 | 6/6 |
| `src/core/molecule.cpp` | 91/91 | 100.0 | 13/13 | 32/42 |
| `src/core/omp_exceptions.hpp` | 15/15 | 100.0 | 5/6 | 5/6 |
| `src/core/timer.hpp` | 43/49 | 87.8 | 10/12 | 15/16 |
| `src/dft/grid.cpp` | 169/170 | 99.4 | 13/13 | 121/126 |
| `src/dft/grid.hpp` | 2/2 | 100.0 | 2/2 | 0/0 |
| `src/dft/xc.cpp` | 421/425 | 99.1 | 32/32 | 311/328 |
| `src/guess/sad.cpp` | 171/171 | 100.0 | 6/6 | 114/134 |
| `src/guess/small_basis.cpp` | 34/34 | 100.0 | 1/1 | 17/20 |
| `src/integrals/autoaux.cpp` | 68/68 | 100.0 | 3/3 | 42/48 |
| `src/integrals/jk.cpp` | 50/50 | 100.0 | 7/7 | 30/32 |
| `src/integrals/jk.hpp` | 2/6 | 33.3 | 2/3 | 0/0 |
| `src/integrals/jk_builders.hpp` | 3/4 | 75.0 | 3/4 | 3/4 |
| `src/integrals/ri_jk.cpp` | 279/310 | 90.0 | 29/35 | 145/164 |
| `src/integrals/stored_jk.cpp` | 51/51 | 100.0 | 11/11 | 28/30 |
| `src/io/input.cpp` | 80/80 | 100.0 | 6/6 | 56/60 |
| `src/io/io.cpp` | 101/103 | 98.1 | 21/21 | 76/90 |
| `src/scf/diis.hpp` | 101/101 | 100.0 | 11/11 | 66/68 |
| `src/scf/fock.cpp` | 132/132 | 100.0 | 7/7 | 101/102 |
| `src/scf/perturbation.cpp` | 38/38 | 100.0 | 8/8 | 14/14 |
| `src/scf/rohf.cpp` | 79/79 | 100.0 | 9/9 | 56/58 |
| `src/scf/scan.cpp` | 56/56 | 100.0 | 4/4 | 31/36 |
| `src/scf/scf.cpp` | 673/754 | 89.3 | 47/49 | 579/734 |
| `src/scf/soscf.cpp` | 56/62 | 90.3 | 3/3 | 35/44 |
| `src/scf/soscf.hpp` | 1/2 | 50.0 | 1/2 | 0/0 |
| `src/scf/trah.cpp` | 496/504 | 98.4 | 31/31 | 341/382 |
| `src/scf/trah.hpp` | 2/2 | 100.0 | 2/2 | 0/0 |

## Lines no test reaches


### `src/capi/capi.cpp` (18 lines not reached)

- 46-47: `return fail(DUSK_ERR_FAILED, "unknown exception");`
- 70-71: `F1 = dusk::Matrix(D.rows, D.cols);`
- 134-134: `bad("dusk_shells: nshell must be > 0 and no array may be NULL");`
- 322-322: `default: bad("unknown quantity");`
- 336-348: `double strength) {`

### `src/core/blas.hpp` (1 lines not reached)

- 13-13: `inline void set_num_threads(int n) { mkl_set_num_threads(n); }`

### `src/core/linalg.cpp` (2 lines not reached)

- 50-50: `throw std::runtime_error("dsyevd failed");`
- 77-77: `throw std::runtime_error("dgelss failed");`

### `src/core/timer.hpp` (6 lines not reached)

- 44-49: `double incl(const char* name) const {  // inclusive seconds`

### `src/dft/grid.cpp` (1 lines not reached)

- 197-197: `throw std::invalid_argument("lebedev: no rule with " + std::to_string(n) + " points");`

### `src/dft/xc.cpp` (4 lines not reached)

- 47-47: `return -1;`
- 439-441: `dV.assign(ns, Matrix(D[0].rows, D[0].cols));`

### `src/integrals/jk.hpp` (4 lines not reached)

- 28-31: `std::vector<Matrix>* K) {`

### `src/integrals/jk_builders.hpp` (1 lines not reached)

- 67-67: `std::size_t kept_pairs() const { return kept_; }`

### `src/integrals/ri_jk.cpp` (31 lines not reached)

- 130-147: `void coulomb_rows(const float* B, std::size_t nrow, std::size_t naux, const double* d, double* gamma, double* `
- 171-180: `B32_.resize(rows * na);`
- 191-191: `return 0.0;`
- 220-220: `else coulomb_rows(B32_.data(), b.nrow, na, d.data(), gamma.data(), j.data(), team(threads_));`
- 271-271: `else half_transform(B32_.data(), na, batches_[0].rows, qb, q, W.data(), rtot, rtot, z_.data(), nt, work_);`

### `src/io/io.cpp` (2 lines not reached)

- 45-45: `throw std::invalid_argument("write_molden: needs a spherical basis with Normalization::Unit");`
- 79-79: `throw std::invalid_argument("write_molden: shells must be ordered by atom");`

### `src/scf/scf.cpp` (81 lines not reached)

- 124-128: `void print_timers(const TimerTable& t) {`
- 177-177: `throw std::invalid_argument("charge and multiplicity do not fit the number of electrons");`
- 259-262: `const Matrix SD = la::gemm(S, false, D[s], false);`
- 296-296: `else diagonalise(s, F[s], 0.0);`
- 323-323: `if (opt.verbosity >= 1) std::printf("     SAD: atom %d (Z = %d) did not converge, core-Hamiltonian density for`
- 537-541: `if (it >= opt.max_iterations) break;`
- 549-551: `model.exact_terms = true;`
- 557-558: `std::printf("     stability: lowest orbital Hessian eigenvalue %.3e (residual %.1e, %d response builds): %s\n"`
- 560-560: `if (opt.verbosity >= 1) std::printf("     saddle point found twice already in this run: not followed again\n")`
- 582-583: `model.restore_terms();`
- 587-587: `std::printf("     saddle point: on from the orbitals %.1f along its eigenvector, %.3e Eh lower\n", s_best, E -`
- 592-596: `semicanonical();`
- 636-643: `else if (++stalled >= kStallHandoffs) {`
- 663-677: `soscf_on = false;`
- 702-718: `++r.rescues;`
- 733-735: `std::printf("     %s: %s steps from the natural orbitals of the %s density\n",`
- 833-839: `const struct { const char* what; double target, current; } rows[] = {`
- 878-878: `SCF& SCF::operator=(SCF&&) noexcept = default;`

### `src/scf/soscf.cpp` (6 lines not reached)

- 35-36: `C = C_;`
- 69-71: `for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] = -g[k] / h[k];`
- 74-74: `for (double& k : kappa) k *= kTrustFirst / kn;`

### `src/scf/soscf.hpp` (1 lines not reached)

- 25-25: `double last_gradient() const { return gnorm_; }`

### `src/scf/trah.cpp` (8 lines not reached)

- 46-46: `return clamp(rejected ? 0.5 * std::min(trust, taken) : trust);`
- 118-118: `throw std::runtime_error("TRAH: Cayley transform failed");`
- 455-460: `kappa = precondition(g, 0);`

## Reached lines with a branch side never taken (line numbers)

- `src/capi/capi.cpp`: 69, 92, 107, 130, 133, 139, 140, 167, 205, 265, 293, 295, 296, 297, 306, 325, 352, 354, 362, 403, 412
- `src/core/blas.hpp`: 60, 65, 82, 92
- `src/core/linalg.cpp`: 18, 26, 29, 37, 39, 49, 59, 60, 76
- `src/core/molecule.cpp`: 44, 56, 78
- `src/core/omp_exceptions.hpp`: 23
- `src/core/timer.hpp`: 29
- `src/dft/grid.cpp`: 153, 189, 201, 216
- `src/dft/xc.cpp`: 43, 45, 73, 79, 80, 81, 83, 136, 142, 359, 426, 431, 438, 497
- `src/guess/sad.cpp`: 19, 46, 51, 54, 58, 117, 131, 148, 158, 176, 199, 201
- `src/guess/small_basis.cpp`: 20, 34, 35
- `src/integrals/autoaux.cpp`: 47, 48, 61, 81
- `src/integrals/jk.cpp`: 70, 74
- `src/integrals/jk_builders.hpp`: 62
- `src/integrals/ri_jk.cpp`: 55, 164, 167, 189, 190, 219, 230, 270, 321, 373, 380
- `src/integrals/stored_jk.cpp`: 69
- `src/io/input.cpp`: 38, 52, 58, 93
- `src/io/io.cpp`: 44, 48, 66, 78, 102, 107, 109, 116, 117, 120, 130
- `src/scf/diis.hpp`: 43, 110
- `src/scf/fock.cpp`: 42
- `src/scf/rohf.cpp`: 35
- `src/scf/scan.cpp`: 31, 32, 33, 51, 70
- `src/scf/scf.cpp`: 50, 71, 104, 105, 107, 108, 109, 162, 164, 176, 225, 226, 245, 246, 258, 295, 304, 309, 310, 312, 314, 322, 341, 350, 385, 401, 435, 445, 474, 509, 532, 533, 536, 547, 556, 559, 568, 576, 581, 586, 591, 611, 635, 644, 656, 679, 689, 701, 721, 722, 727, 732, 750, 756, 764, 768, 777, 786, 819, 832, 840, 845, 856, 859, 892, 894, 897
- `src/scf/soscf.cpp`: 30, 45, 51, 68, 73
- `src/scf/trah.cpp`: 45, 50, 60, 117, 138, 139, 190, 305, 341, 382, 391, 395, 401, 421, 437, 438, 448, 450, 463, 465, 489, 498, 505, 532, 541, 563, 575, 580, 582
