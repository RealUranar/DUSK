#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <numbers>
#include <string>
#include <vector>

#include <gtoint/gtoint.hpp>
#include <mkl_lapacke.h>
#include <omp.h>
#ifdef MOLSCF_WITH_LIBXC
#include <xc.h>
#endif

TEST_CASE("water STO-3G overlap and MKL dsyev") {
  const auto set = gtoint::load_gaussian94(std::string(MOLSCF_BASIS_DIR) + "/sto-3g.gbs");
  const double f = gtoint::bohr_per_angstrom;
  const std::vector<gtoint::Atom> water = {{8, {0.0, 0.0, 0.1173 * f}},
                                           {1, {0.0, 0.7572 * f, -0.4692 * f}},
                                           {1, {0.0, -0.7572 * f, -0.4692 * f}}};
  const auto basis = gtoint::make_basis(water, set, gtoint::Angular::Spherical, gtoint::Normalization::Unit);
  const std::size_t n = basis.nbf();
  REQUIRE(n == 7);

  std::vector<double> S = gtoint::overlap(basis);
  for (std::size_t i = 0; i < n; ++i) {
    CHECK(std::abs(S[i * n + i] - 1.0) < 1e-12);
    for (std::size_t j = 0; j < i; ++j) CHECK(std::abs(S[i * n + j] - S[j * n + i]) < 1e-12);
  }

  std::vector<double> w(n);
  const lapack_int info = LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'N', 'U', (lapack_int)n, S.data(), (lapack_int)n, w.data());
  REQUIRE(info == 0);
  for (double e : w) CHECK(e > 0.0);
}

TEST_CASE("OpenMP runtime") {
  int nthreads = 0;
#pragma omp parallel
  {
#pragma omp single
    nthreads = omp_get_num_threads();
  }
  CHECK(nthreads > 1);
  CHECK(omp_get_max_threads() > 1);
}

#ifdef MOLSCF_WITH_LIBXC
TEST_CASE("libxc LDA exchange at rho = 1") {
  xc_func_type func;
  REQUIRE(xc_func_init(&func, XC_LDA_X, XC_UNPOLARIZED) == 0);
  const double rho = 1.0;
  double exc = 0.0;
  xc_lda_exc(&func, 1, &rho, &exc);
  xc_func_end(&func);
  const double ref = -0.75 * std::cbrt(3.0 / std::numbers::pi);
  CHECK(std::abs(exc - ref) < 1e-12);
}
#endif
