#include <filesystem>
#include <fstream>

#include "doctest.h"

#include <gtoint/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "scf/diis.hpp"

using namespace molscf;

TEST_CASE("unit: orthogonaliser, full and near-dependent basis") {
  const auto mol = testing_molscf::water();
  SCF scf(mol, load_basis(mol, "def2-svp"));
  const Matrix& S = scf.overlap();
  Matrix X = la::orthogonalizer(S, 1e-7);
  CHECK(X.cols == S.rows);
  auto check_identity = [](const Matrix& X, const Matrix& S) {
    const Matrix M = la::gemm(la::gemm(X, true, S, false), false, X, false);
    double err = 0;
    for (std::size_t i = 0; i < M.rows; ++i)
      for (std::size_t j = 0; j < M.cols; ++j) err = std::max(err, std::abs(M(i, j) - (i == j)));
    return err;
  };
  CHECK(check_identity(X, S) < 1e-10);

  // two s functions with exponents 1e-5 apart: one overlap eigenvalue ~ 1e-11
  gtoint::Shell a, b, c;
  a.exponents = {1.0}, b.exponents = {1.00001}, c.exponents = {0.3};
  a.coefficients = b.coefficients = c.coefficients = {1.0};
  const gtoint::Basis basis({a, b, c}, gtoint::Angular::Spherical);
  Matrix S3(3, 3);
  S3.a = gtoint::overlap(basis);
  const Matrix X3 = la::orthogonalizer(S3, 1e-7);
  CHECK(X3.cols == 2);
  CHECK(check_identity(X3, S3) < 1e-10);
}

TEST_CASE("unit: DIIS on a quadratic model") {
  // minimise 1/2 x^T A x - b x by the damped fixed-point step x <- x - 0.2 (A x - b); error = gradient
  const double A[3][3] = {{4, 1, 0}, {1, 3, 0.5}, {0, 0.5, 2}}, b[3] = {1, 2, 3};
  auto grad = [&](const std::vector<double>& x) {
    std::vector<double> g(3);
    for (int i = 0; i < 3; ++i) g[i] = -b[i] + A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return g;
  };
  std::vector<double> x = {0, 0, 0};
  Diis diis(8);
  int plain = 0;
  {
    std::vector<double> y = x;
    while (plain < 1000) {
      const auto g = grad(y);
      if (std::abs(g[0]) + std::abs(g[1]) + std::abs(g[2]) < 1e-10) break;
      for (int i = 0; i < 3; ++i) y[i] -= 0.2 * g[i];
      ++plain;
    }
  }
  int n = 0;
  for (; n < 50; ++n) {
    const auto g = grad(x);
    if (std::abs(g[0]) + std::abs(g[1]) + std::abs(g[2]) < 1e-10) break;
    diis.push(x, g);
    x = diis.extrapolate();
    const auto ge = grad(x);
    for (int i = 0; i < 3; ++i) x[i] -= 0.2 * ge[i];
  }
  CHECK(n <= 8);
  CHECK(n < plain);
}

TEST_CASE("unit: read_xyz errors") {
  const auto dir = std::filesystem::temp_directory_path();
  auto write = [&](const char* name, const char* text) {
    const auto p = dir / name;
    std::ofstream(p) << text;
    return p;
  };
  const auto good = write("molscf_good.xyz", "2\nc\nH 0 0 0\nH 0 0 0.74\n");
  const auto m = read_xyz(good);
  CHECK(m.atoms.size() == 2);
  CHECK(m.nelectrons() == 2);
  CHECK(m.atoms[1].position[2] == doctest::Approx(0.74 * gtoint::bohr_per_angstrom));
  CHECK_THROWS_AS(read_xyz(dir / "molscf_does_not_exist.xyz"), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("molscf_b1.xyz", "two\nc\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("molscf_b2.xyz", "3\nc\nH 0 0 0\nH 0 0 1\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("molscf_b3.xyz", "1\nc\nH 0 zero 0\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("molscf_b4.xyz", "1\nc\nXx 0 0 0\n")), std::runtime_error);
  try {
    read_xyz(write("molscf_b5.xyz", "2\nc\nH 0 0 0\nH 0 0\n"));
    FAIL("expected an exception");
  } catch (const std::runtime_error& e) {
    CHECK(std::string(e.what()).find(":4:") != std::string::npos);
  }
}
