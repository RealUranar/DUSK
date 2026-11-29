# Test coverage (llvm-cov, source-based; `tools\coverage.ps1`)

Whole test suite, fast and slow labels, one Windows run. A line counts as reached when any test executes it;
that says nothing about whether its result is checked. Templates and inline functions count once per file.

Total: 3819/3839 lines = 99.5 %.

| file | lines reached | % | functions reached | branch sides taken |
|---|---|---|---|---|
| `include/dusk/input.hpp` | 1/1 | 100.0 | 1/1 | 4/4 |
| `include/dusk/matrix.hpp` | 7/7 | 100.0 | 7/7 | 0/0 |
| `include/dusk/options.hpp` | 3/3 | 100.0 | 3/3 | 0/0 |
| `include/dusk/perturbation.hpp` | 9/9 | 100.0 | 6/6 | 0/0 |
| `include/dusk/scf.hpp` | 1/1 | 100.0 | 1/1 | 2/2 |
| `src/capi/capi.cpp` | 338/338 | 100.0 | 77/77 | 143/144 |
| `src/core/blas.hpp` | 53/53 | 100.0 | 7/7 | 22/26 |
| `src/core/linalg.cpp` | 54/55 | 98.2 | 9/9 | 30/40 |
| `src/core/linalg.hpp` | 13/13 | 100.0 | 3/3 | 6/6 |
| `src/core/molecule.cpp` | 91/91 | 100.0 | 13/13 | 32/42 |
| `src/core/omp_exceptions.hpp` | 15/15 | 100.0 | 6/6 | 5/6 |
| `src/core/timer.hpp` | 49/49 | 100.0 | 12/12 | 19/20 |
| `src/dft/grid.cpp` | 170/170 | 100.0 | 13/13 | 122/126 |
| `src/dft/grid.hpp` | 2/2 | 100.0 | 2/2 | 0/0 |
| `src/dft/xc.cpp` | 424/425 | 99.8 | 32/32 | 314/328 |
| `src/guess/sad.cpp` | 171/171 | 100.0 | 6/6 | 114/134 |
| `src/guess/small_basis.cpp` | 34/34 | 100.0 | 1/1 | 17/20 |
| `src/integrals/autoaux.cpp` | 68/68 | 100.0 | 3/3 | 42/48 |
| `src/integrals/jk.cpp` | 50/50 | 100.0 | 7/7 | 30/32 |
| `src/integrals/jk.hpp` | 2/6 | 33.3 | 2/3 | 0/0 |
| `src/integrals/jk_builders.hpp` | 4/4 | 100.0 | 4/4 | 4/4 |
| `src/integrals/ri_jk.cpp` | 310/310 | 100.0 | 35/35 | 163/164 |
| `src/integrals/stored_jk.cpp` | 51/51 | 100.0 | 11/11 | 28/30 |
| `src/io/input.cpp` | 80/80 | 100.0 | 6/6 | 56/60 |
| `src/io/io.cpp` | 103/103 | 100.0 | 21/21 | 82/90 |
| `src/scf/diis.hpp` | 101/101 | 100.0 | 11/11 | 66/68 |
| `src/scf/fock.cpp` | 132/132 | 100.0 | 7/7 | 101/102 |
| `src/scf/perturbation.cpp` | 38/38 | 100.0 | 8/8 | 14/14 |
| `src/scf/rohf.cpp` | 79/79 | 100.0 | 9/9 | 56/58 |
| `src/scf/scan.cpp` | 56/56 | 100.0 | 4/4 | 31/36 |
| `src/scf/scf.cpp` | 752/754 | 99.7 | 49/49 | 667/734 |
| `src/scf/soscf.cpp` | 59/62 | 95.2 | 3/3 | 41/44 |
| `src/scf/soscf.hpp` | 1/2 | 50.0 | 1/2 | 0/0 |
| `src/scf/trah.cpp` | 496/504 | 98.4 | 31/31 | 341/382 |
| `src/scf/trah.hpp` | 2/2 | 100.0 | 2/2 | 0/0 |

## Lines no test reaches


### `src/core/linalg.cpp` (1 lines not reached)

- 50-50: `throw std::runtime_error("dsyevd failed");`

### `src/dft/xc.cpp` (1 lines not reached)

- 47-47: `return -1;`

### `src/integrals/jk.hpp` (4 lines not reached)

- 28-31: `std::vector<Matrix>* K) {`

### `src/scf/scf.cpp` (2 lines not reached)

- 296-296: `else diagonalise(s, F[s], 0.0);`
- 323-323: `if (opt.verbosity >= 1) std::printf("     SAD: atom %d (Z = %d) did not converge, core-Hamiltonian density for`

### `src/scf/soscf.cpp` (3 lines not reached)

- 69-71: `for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] = -g[k] / h[k];`

### `src/scf/soscf.hpp` (1 lines not reached)

- 25-25: `double last_gradient() const { return gnorm_; }`

### `src/scf/trah.cpp` (8 lines not reached)

- 46-46: `return clamp(rejected ? 0.5 * std::min(trust, taken) : trust);`
- 118-118: `throw std::runtime_error("TRAH: Cayley transform failed");`
- 455-460: `kappa = precondition(g, 0);`

## Reached lines with a branch side never taken (line numbers)

- `src/capi/capi.cpp`: 265
- `src/core/blas.hpp`: 60, 65, 82, 92
- `src/core/linalg.cpp`: 18, 26, 29, 37, 39, 49, 59, 60
- `src/core/molecule.cpp`: 44, 56, 78
- `src/core/omp_exceptions.hpp`: 23
- `src/core/timer.hpp`: 29
- `src/dft/grid.cpp`: 153, 201, 216
- `src/dft/xc.cpp`: 43, 45, 73, 79, 80, 81, 83, 136, 142, 359, 431, 497
- `src/guess/sad.cpp`: 19, 46, 51, 54, 58, 117, 131, 148, 158, 176, 199, 201
- `src/guess/small_basis.cpp`: 20, 34, 35
- `src/integrals/autoaux.cpp`: 47, 48, 61, 81
- `src/integrals/jk.cpp`: 70, 74
- `src/integrals/ri_jk.cpp`: 55
- `src/integrals/stored_jk.cpp`: 69
- `src/io/input.cpp`: 38, 52, 58, 93
- `src/io/io.cpp`: 66, 78, 102, 109, 116, 117, 120, 130
- `src/scf/diis.hpp`: 43, 110
- `src/scf/fock.cpp`: 42
- `src/scf/rohf.cpp`: 35
- `src/scf/scan.cpp`: 31, 32, 33, 51, 70
- `src/scf/scf.cpp`: 50, 71, 104, 105, 107, 108, 109, 127, 162, 164, 176, 225, 226, 245, 246, 295, 304, 309, 310, 312, 314, 322, 341, 350, 385, 401, 435, 445, 474, 532, 538, 547, 558, 560, 583, 611, 635, 667, 672, 689, 706, 707, 734, 750, 756, 777, 845, 856, 892, 894, 897
- `src/scf/soscf.cpp`: 68
- `src/scf/trah.cpp`: 45, 50, 60, 117, 138, 139, 190, 305, 341, 382, 391, 395, 401, 421, 437, 438, 448, 450, 463, 465, 489, 498, 505, 532, 541, 563, 575, 580, 582
