#include <cmath>
#include <limits>
#include <thread>
#include <atomic>
#include <stdexcept>
#include <string>
#include <filesystem>
#include <fstream>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "core/blas.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "scf/diis.hpp"

using namespace dusk;

TEST_CASE("unit: an exception inside an OpenMP loop reaches the caller") {
  // review-round2 item 9: before, a throwing iteration (bad_alloc of a buffer) terminated the process
  auto loop = [](int bad) {
    OmpExceptions ex;
    std::atomic<int> done{0};
#pragma omp parallel num_threads(4)
    {
#pragma omp for schedule(dynamic, 1)
      for (int i = 0; i < 1000; ++i) ex.run([&] {
        if (i == bad) throw std::runtime_error("iteration " + std::to_string(i));
        ++done;
      });
#pragma omp barrier
    }
    ex.rethrow();
    return done.load();
  };
  CHECK(loop(-1) == 1000);
  CHECK_THROWS_WITH_AS(loop(537), "iteration 537", std::runtime_error);
  CHECK_THROWS_AS(loop(0), std::runtime_error);
}

// the guarded regions of the library, through SCF::run: a fault injected into one iteration of each region must reach the caller
TEST_CASE("unit: an exception in a library OpenMP region reaches SCF::run, 1 and 2 threads") {
  const Molecule mol = testing_dusk::water();
  const bite::Basis basis = load_basis(mol, "sto-3g"), aux = load_basis(mol, "def2-universal-jkfit");
  struct Site {
    int id;
    const char* what;
    bool dft;
  };
  for (const Site s : {Site{1, "RI-K half transform", false}, Site{2, "XC block loop", true}, Site{3, "Becke grid weights", true}}) {
    for (const int threads : {1, 2}) {
      Options o = testing_dusk::tight();
      o.threads = threads;
      o.jk = JKMethod::RI;
      if (s.dft) o.method = "pbe", o.grid_level = 1;
      auto run = [&] {
        SCF scf(mol, basis, o);
        scf.set_aux_basis(aux);
        return scf.run();
      };
      CAPTURE(s.what);
      CAPTURE(threads);
      omp_fault_site = s.id;
      CHECK_THROWS_WITH_AS(run(), "injected OpenMP fault", std::runtime_error);
      omp_fault_site = 0;
      CHECK(run().converged);  // the seam is off again and nothing is left in a bad state
    }
  }
  omp_fault_site = 0;
}

TEST_CASE("unit: set_basis_directory while another thread loads bases") {
  // review-round2 item 16: the directory was an unguarded static path
  const auto dir = std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis";
  const Molecule mol = testing_dusk::water();
  std::atomic<bool> stop{false};
  std::thread writer([&] {
    while (!stop) set_basis_directory(dir);
  });
  bool ok = true;
  for (int k = 0; k < 50 && ok; ++k) ok = load_basis(mol, "sto-3g").nbf() == 7;
  stop = true;
  writer.join();
  CHECK(ok);
}

TEST_CASE("unit: orthogonaliser, full and near-dependent basis") {
  const auto mol = testing_dusk::water();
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
  bite::Shell a, b, c;
  a.exponents = {1.0}, b.exponents = {1.00001}, c.exponents = {0.3};
  a.coefficients = b.coefficients = c.coefficients = {1.0};
  const bite::Basis basis({a, b, c}, bite::Angular::Spherical);
  Matrix S3(3, 3);
  S3.a = bite::overlap(basis);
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
  const auto good = write("dusk_good.xyz", "2\nc\nH 0 0 0\nH 0 0 0.74\n");
  const auto m = read_xyz(good);
  CHECK(m.atoms.size() == 2);
  CHECK(m.nelectrons() == 2);
  CHECK(m.atoms[1].position[2] == doctest::Approx(0.74 * bite::bohr_per_angstrom));
  CHECK_THROWS_AS(read_xyz(dir / "dusk_does_not_exist.xyz"), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("dusk_b1.xyz", "two\nc\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("dusk_b2.xyz", "3\nc\nH 0 0 0\nH 0 0 1\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("dusk_b3.xyz", "1\nc\nH 0 zero 0\n")), std::runtime_error);
  CHECK_THROWS_AS(read_xyz(write("dusk_b4.xyz", "1\nc\nXx 0 0 0\n")), std::runtime_error);
  try {
    read_xyz(write("dusk_b5.xyz", "2\nc\nH 0 0 0\nH 0 0\n"));
    FAIL("expected an exception");
  } catch (const std::runtime_error& e) {
    CHECK(std::string(e.what()).find(":4:") != std::string::npos);
  }
}

TEST_CASE("unit: TimerTable inclusive and exclusive seconds, CPU entries, unknown name") {
  TimerTable t;
  CHECK(t.incl("none") == 0.0);
  CHECK(t.wall("none") == 0.0);
  t.add_cpu("a", 0.5);
  t.add_cpu("a", 0.25);
  CHECK(t.incl("a") == 0.75);
  CHECK(t.wall("a") == 0.75);
  CHECK(t.entry("a").calls == 2);
  CHECK(t.entry("a").cpu);
  {  // nested Timers: the outer inclusive time contains the inner one, the exclusive times add up to the outer inclusive
    TimerScope scope(t);
    Timer outer("outer");
    {
      Timer inner("inner");
      volatile double x = 0;
      for (int i = 0; i < 200000; ++i) x = x + std::sqrt((double)i);
    }
  }
  CHECK(t.incl("inner") > 0.0);
  CHECK(t.incl("outer") >= t.incl("inner"));
  CHECK(std::abs(t.wall("outer") + t.wall("inner") - t.incl("outer")) < 1e-9);
  t.clear();
  CHECK(t.incl("a") == 0.0);
  CHECK(t.entries().empty());
}

TEST_CASE("unit: blas::set_num_threads leaves the gemm result unchanged") {
  const std::size_t n = 40;
  Matrix A(n, n), B(n, n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) A(i, j) = std::sin(0.3 * i + j), B(i, j) = std::cos(0.7 * i - 0.1 * j);
  const Matrix ref = la::gemm(A, false, B, false);
  for (int nt : {1, 2, 1}) {
    blas::set_num_threads(nt);
    const Matrix C = la::gemm(A, false, B, false);
    double d = 0;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) {
        double s = 0;
        for (std::size_t k = 0; k < n; ++k) s += A(i, k) * B(k, j);
        d = std::max(d, std::abs(C(i, j) - s));
        CHECK(std::abs(C(i, j) - ref(i, j)) < 1e-12);
      }
    CHECK(d < 1e-12);
  }
}

TEST_CASE("unit: lstsq with a NaN in the matrix fails (MKL: dgelss rejects it) and a finite system solves") {
  Matrix B(3, 2);
  B(0, 0) = std::nan("");
  B(1, 1) = 1;
  B(2, 0) = 1;
#if defined(DUSK_BLAS_MKL)
  CHECK_THROWS_WITH_AS(la::lstsq(B, {1, 2, 3}), "dgelss failed", std::runtime_error);
#else
  const auto bad = la::lstsq(B, {1, 2, 3});  // other LAPACKs may return without an error: then the result is not finite
  CHECK((!std::isfinite(bad[0]) || !std::isfinite(bad[1])));
#endif
  B(0, 0) = 1;  // finite: the exact least-squares solution of [1 0; 0 1; 1 0] x = (1, 2, 1) is (1, 2)
  const auto x = la::lstsq(B, {1, 2, 1});
  CHECK(std::abs(x[0] - 1) < 1e-12);
  CHECK(std::abs(x[1] - 2) < 1e-12);
}

TEST_CASE("unit: eigh with a NaN or Inf in the matrix throws, a finite matrix solves") {
  Matrix A(3, 3);
  A(0, 0) = 2;
  A(1, 1) = 3;
  A(2, 2) = 5;
  std::vector<double> w;
  A(0, 1) = A(1, 0) = std::nan("");
  CHECK_THROWS_AS(la::eigh(A, w), std::runtime_error);
  A(0, 1) = A(1, 0) = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(la::eigh(A, w), std::runtime_error);
  A(0, 1) = A(1, 0) = 0;
  la::eigh(A, w);
  REQUIRE(w.size() == 3);
  CHECK(std::abs(w[0] - 2) < 1e-12);
  CHECK(std::abs(w[1] - 3) < 1e-12);
  CHECK(std::abs(w[2] - 5) < 1e-12);
}
