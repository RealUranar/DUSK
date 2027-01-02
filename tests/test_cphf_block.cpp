// The block solver of the coupled-perturbed equations (src/hessian/cphf_block.hpp): on model matrices, and in hessian_analytic
// against the conjugate gradients per right-hand side.
#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/hessian.hpp"
#include "hessian/cphf_block.hpp"

namespace {

double max_diff(const dusk::Matrix& a, const dusk::Matrix& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.a.size(); ++i) m = std::max(m, std::abs(a.a[i] - b.a[i]));
  return m;
}

}  // namespace

TEST_CASE("hessian: block solver of the CPHF on model matrices (dependent and zero right-hand sides, full space, errors of the products, breakdowns)") {
  // (gap + K) x = b with a dense symmetric K; the right-hand sides differ in size by 1e6, one is zero, one a copy, one a sum of others
  const std::size_t n = 400, nrhs = 12;
  std::mt19937 gen(7);
  std::normal_distribution<double> g;
  std::vector<double> gap(n), b(nrhs * n);
  for (std::size_t i = 0; i < n; ++i) gap[i] = 0.2 + 30.0 * std::pow(static_cast<double>(i) / n, 3);
  dusk::Matrix R(n, 40);
  for (double& v : R.a) v = 0.03 * g(gen);
  const dusk::Matrix K0 = dusk::la::gemm(R, false, R, true);
  for (std::size_t k = 0; k < nrhs; ++k)
    for (std::size_t i = 0; i < n; ++i) b[k * n + i] = std::pow(10.0, -static_cast<double>(k % 7)) * g(gen);
  std::fill(&b[3 * n], &b[4 * n], 0.0);
  for (std::size_t i = 0; i < n; ++i) b[5 * n + i] = b[4 * n + i], b[8 * n + i] = b[1 * n + i] - 2 * b[2 * n + i] + b[7 * n + i];

  double factor = 1, error = 0, floor = 0;  // K = factor K0; relative error of the products of pass 0; error of the residuals
  bool nan = false;
  const auto times = [&](const double* u, double* to) {
    for (std::size_t i = 0; i < n; ++i) {
      double v = 0;
      for (std::size_t j = 0; j < n; ++j) v += factor * K0(i, j) * u[j];
      to[i] = v;
    }
  };
  const auto residual = [&](std::size_t k, const double* x) {  // exact
    std::vector<double> r(n);
    times(x, r.data());
    for (std::size_t i = 0; i < n; ++i) r[i] = b[k * n + i] - gap[i] * x[i] - r[i];
    return r;
  };
  dusk::BlockCphfProblem p;
  p.n = n, p.nrhs = nrhs, p.gap = gap;
  std::size_t applied = 0;
  p.apply = [&](std::size_t count, double* u, int pass) {
    applied += count;
    std::vector<double> t(n);
    for (std::size_t q = 0; q < count; ++q) {
      times(u + q * n, t.data());
      for (std::size_t i = 0; i < n; ++i) u[q * n + i] = nan ? std::nan("") : t[i] * (1 + (pass == 0 ? error * std::sin(1.0 * i) : 0.0));
    }
  };
  p.residual = [&](std::span<const std::size_t> columns, const double* x, double* r) {
    floor = -floor;  // not the same error twice
    for (std::size_t q = 0; q < columns.size(); ++q) {
      const std::vector<double> t = residual(columns[q], x + q * n);
      for (std::size_t i = 0; i < n; ++i) r[q * n + i] = t[i] + floor;
    }
  };
  dusk::BlockCphfOptions o;
  o.max_vectors = 1000;
  const auto worst = [&](const dusk::BlockCphfResult& s) {
    double m = 0;
    for (std::size_t k = 0; k < nrhs; ++k)
      for (double v : residual(k, &s.x[k * n])) m = std::max(m, std::abs(v));
    return m;
  };
  dusk::BlockCphfResult s = dusk::solve_cphf_block(p, b, o);
  REQUIRE(s.converged);
  CHECK(worst(s) < o.tolerance);
  CHECK(s.collapses == 0);
  CHECK(s.checks == 1);
  CHECK(s.products == applied + nrhs);
  for (std::size_t i = 0; i < n; ++i) CHECK(s.x[3 * n + i] == 0.0);
  const int rounds = s.iterations;
  const std::size_t products = applied;
  for (const std::size_t most : {std::size_t{60}, 3 * nrhs}) {  // the space is full: as good, at the price of more products
    applied = 0, o.max_vectors = most;
    s = dusk::solve_cphf_block(p, b, o);
    REQUIRE(s.converged);
    MESSAGE("space of " << most << ": " << s.collapses << " collapses, " << s.iterations << " rounds (" << rounds << "), " << applied << " products ("
                        << products << ")");
    CHECK(s.collapses > 0);
    CHECK(worst(s) < o.tolerance);
  }
  o.max_vectors = 1000;
  for (const double e : {1e-6, 1e-3}) {  // products with errors: found by the check, which goes on until the residual is right
    error = e;
    s = dusk::solve_cphf_block(p, b, o);
    REQUIRE(s.converged);
    CHECK(s.checks > 1);
    CHECK(worst(s) < o.tolerance);
  }
  error = 0;
  std::vector<double> none(nrhs * n, 0.0);
  applied = 0;
  s = dusk::solve_cphf_block(p, none, o);
  CHECK(s.converged);
  CHECK(applied == 0);
  CHECK(s.x == none);
  // breakdowns: reported, not thrown
  const auto fails = [&](const char* why) {
    s = dusk::solve_cphf_block(p, b, o);
    CAPTURE(s.reason);
    CHECK(!s.converged);
    CHECK(s.x.empty());
    CHECK(s.reason.find(why) != std::string::npos);
  };
  o.max_iterations = 2, fails("no convergence in 2 rounds"), o.max_iterations = 60;
  floor = 1e-7, fails("the true residual stays at"), floor = 0;
  nan = true, fails("not finite"), nan = false;
  factor = -3, fails("not positive definite"), factor = 1;
}

TEST_CASE("hessian: the block solver of the CPHF and conjugate gradients per right-hand side give the same Hessian") {
  const dusk::Molecule ch2 = testing_dusk::make_mol({{6, {0, 0, 0}}, {1, {0, 0.9917, 0.3981}}, {1, {0, -0.9917, 0.3981}}}, 0, 3);
  const dusk::Molecule c2h2 = testing_dusk::make_mol({{6, {0, 0, 0.6013}}, {6, {0, 0, -0.6013}}, {1, {0, 0, 1.6644}}, {1, {0, 0, -1.6644}}});
  struct Case {
    const char* name;
    dusk::Molecule m;
    const char *method, *basis;
    bool ri;
  };
  for (const Case& c : {Case{"water", testing_dusk::water(), "b3lyp", "def2-svpd", true}, Case{"CH2 triplet", ch2, "pbe", "def2-svp", true},
                        Case{"acetylene", c2h2, "hf", "def2-svp", false}, Case{"acetylene", c2h2, "tpss", "def2-svp", true}}) {
    dusk::Options o = testing_dusk::tight(c.m.multiplicity > 1);
    o.method = c.method, o.grid_level = 2;
    dusk::SCF scf(c.m, dusk::load_basis(c.m, c.basis), o);
    if (c.ri) scf.set_aux_basis(dusk::load_basis(c.m, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    dusk::HessianAnalyticOptions ho;
    const dusk::HessianResult block = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_block = false;
    const dusk::HessianResult single = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_tolerance = 1e-12;
    const dusk::HessianResult ref = dusk::hessian_analytic(scf, r, ho);
    MESSAGE(std::string(c.name) << " " << std::string(c.method) << ": max |dH| against tolerance 1e-12: block " << max_diff(block.hessian, ref.hessian) << " ("
                                << block.cphf_iterations << " rounds), single " << max_diff(single.hessian, ref.hessian) << " (" << single.cphf_iterations
                                << " iterations)");
    CHECK(block.cphf_block);
    CHECK(!single.cphf_block);
    for (const dusk::HessianResult* h : {&block, &single}) CHECK((h->cphf_residual > 0 && h->cphf_residual < 1e-9));
    CHECK(max_diff(block.hessian, ref.hessian) < 2e-9);
    CHECK(block.cphf_iterations <= single.cphf_iterations);
  }
  // integrals screened so coarsely that the true residual need not reach the tolerance: solved, or the fallback with its very result
  dusk::Options loose = testing_dusk::tight();
  loose.jk = dusk::JKMethod::Direct, loose.integral_threshold = 1e-8;
  dusk::SCF scf(c2h2, dusk::load_basis(c2h2, "def2-svp"), loose);
  const dusk::Result r = scf.run();
  dusk::HessianAnalyticOptions with, without;
  without.cphf_block = false;
  const dusk::HessianResult a = dusk::hessian_analytic(scf, r, with), b = dusk::hessian_analytic(scf, r, without);
  CHECK(max_diff(a.hessian, b.hessian) < 1e-7);
  if (!a.cphf_block) CHECK(a.hessian.a == b.hessian.a);
  // no convergence with either solver: the error is that of the conjugate gradients
  dusk::HessianAnalyticOptions ho;
  ho.cphf_max_iterations = 3;
  CHECK_THROWS_WITH_AS(dusk::hessian_analytic(testing_dusk::water(), "def2-svp", testing_dusk::tight(), ho),
                       doctest::Contains("did not converge in 3 iterations"), std::runtime_error);
}

TEST_CASE("hessian: the error of the analytic Hessian is of second order in the residual of the CPHF, with either solver") {
  const dusk::Molecule ch2 = testing_dusk::make_mol({{6, {0, 0, 0}}, {1, {0, 0.9917, 0.3981}}, {1, {0, -0.9917, 0.3981}}}, 0, 3);
  for (const char* method : {"hf", "pbe"}) {
    const bool hf = std::string(method) == "hf";
    dusk::Options o = testing_dusk::tight(true);
    o.method = method, o.grid_level = 2;
    dusk::SCF scf(ch2, dusk::load_basis(ch2, "def2-svp"), o);
    if (!hf) scf.set_aux_basis(dusk::load_basis(ch2, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    dusk::HessianAnalyticOptions ho;
    ho.cphf_tolerance = 1e-12;
    const dusk::HessianResult ref = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_tolerance = 1e-4;
    for (const bool block : {true, false}) {
      ho.cphf_block = block;
      const double d = max_diff(dusk::hessian_analytic(scf, r, ho).hessian, ref.hessian);
      MESSAGE("CH2 triplet " << std::string(method) << ", tolerance 1e-4, " << std::string(block ? "block solver" : "conjugate gradients") << ": max |dH| = " << d);
      CHECK(d < 1e-6);
    }
  }
}

TEST_CASE("slow-hessian: a radical with a nearly singular orbital Hessian and the screened XC response of the CPHF") {
  // Planar cyclopentadienyl: a soft mode amplifies what the screened products leave out. Without the term of the residual in
  // the response part the block solver is off by 5e-8.
  std::vector<std::pair<int, std::array<double, 3>>> at;
  for (int k = 0; k < 10; ++k) {
    const double f = 2 * 3.14159265358979323846 * (k % 5) / 5, d = k < 5 ? 1.204 : 2.1328;
    at.push_back({k < 5 ? 6 : 1, {d * std::cos(f), d * std::sin(f), 0}});
  }
  const dusk::Molecule cp = testing_dusk::make_mol(at, 0, 2);
  dusk::Options o = testing_dusk::tight(true);
  o.method = "tpss", o.grid_level = 3;
  dusk::SCF scf(cp, dusk::load_basis(cp, "def2-svp"), o);
  scf.set_aux_basis(dusk::load_basis(cp, "def2-universal-jkfit"));
  const dusk::Result r = scf.run();
  dusk::HessianAnalyticOptions ho;
  const dusk::HessianResult block = dusk::hessian_analytic(scf, r, ho);
  ho.cphf_block = false;
  const dusk::HessianResult single = dusk::hessian_analytic(scf, r, ho);
  ho.cphf_xc_occupied = false, ho.cphf_tolerance = 1e-12;
  const dusk::HessianResult ref = dusk::hessian_analytic(scf, r, ho);
  MESSAGE("C5H5 TPSS: max |dH| block solver " << max_diff(block.hessian, ref.hessian) << ", conjugate gradients " << max_diff(single.hessian, ref.hessian));
  CHECK(block.cphf_block);
  CHECK(max_diff(block.hessian, ref.hessian) < 1e-9);
  CHECK(max_diff(single.hessian, ref.hessian) < 1e-9);
}
