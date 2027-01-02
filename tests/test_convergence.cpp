// Convergence machinery: ADIIS/CDIIS, dynamic damping, the second-order (TRAH) solver and the small-basis guess.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#if defined(_WIN32)
#include <io.h>  // dup, dup2, close (POSIX names, _CRT_NONSTDC_NO_DEPRECATE in tests/CMakeLists.txt)
#include <stdlib.h>
static int setenv(const char* n, const char* v, int) { return _putenv_s(n, v); }
static int unsetenv(const char* n) { return _putenv_s(n, ""); }
#else
#include <unistd.h>
#endif
#include <limits>
#include <numbers>
#include <random>
#include <sstream>
#include <string>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include <dusk/io.hpp>
#include "core/linalg.hpp"
#include "guess/sad.hpp"
#include "scf/fock.hpp"
#include "scf/trah.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// Counts what the SCF asks of a perturbation; with zero energy it changes nothing and counts the Fock builds:
// evaluate once per build of a density, response once per build of a trial density change
struct Counter : Perturbation {
  int evals = 0, responses = 0, saves = 0, restores = 0, responses_at_eval = 0;
  bool open = false, paired = true;
  double evaluate(const Matrix&, Matrix&) override { return ++evals, responses_at_eval = responses, 0.0; }
  // builds of the run, without those of the Hessian check that follows the last evaluation
  int builds() const { return evals + responses_at_eval; }
  int check_builds() const { return responses - responses_at_eval; }
  bool response(const Matrix&, const Matrix&, Matrix&) override { return ++responses, true; }
  void save() override { ++saves, open = true; }
  void restore() override {
    if (!open) paired = false;
    ++restores, open = false;
  }
};

// E_p = (Tr(D M) - t)^2 with its analytic response F1 = 2 Tr(dD M) M
struct SquareDeviation : Counter {
  Matrix M;
  double t;
  SquareDeviation(Matrix m, double target) : M(std::move(m)), t(target) {}
  double evaluate(const Matrix& D, Matrix& F) override {
    Counter::evaluate(D, F);
    const double d = la::dot(D, M) - t;
    F = M;
    for (double& v : F.a) v *= 2 * d;
    return d * d;
  }
  bool response(const Matrix& D, const Matrix& dD, Matrix& F1) override {
    Counter::response(D, dD, F1);
    F1 = M;
    const double x = 2 * la::dot(dD, M);
    for (double& v : F1.a) v *= x;
    return true;
  }
};

Matrix dipole_z(const bite::Basis& basis) {
  const std::size_t n = basis.nbf();
  Matrix V(n, n);
  const auto mu = bite::multipole(basis, {0, 0, 0}, 1);
  std::copy(mu.begin() + 2 * n * n, mu.begin() + 3 * n * n, V.a.begin());
  return V;
}

Matrix occupied(const Matrix& C, int k) {
  Matrix Co(C.rows, k);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (int j = 0; j < k; ++j) Co(i, j) = C(i, j);
  return la::gemm(Co, false, Co, true);
}

// |H v - FD| / |FD|: H v of the second-order solver against the central difference of the orbital gradient along
// C exp(+-h v), at the non-stationary orbitals of the second DIIS iteration, v random
double hessian_fd_error(const Molecule& mol, const char* basis_name, Options o, std::vector<Term> terms = {}) {
  const auto basis = load_basis(mol, basis_name);
  o.second_order = SecondOrder::Off;
  o.max_iterations = 2;
  SCF scf(mol, basis, o);
  const Result r0 = scf.run();
  const bool uhf = o.reference == Reference::Unrestricted;
  const int ns = uhf ? 2 : 1;
  std::vector<int> nocc = {r0.wfn.nalpha};
  if (uhf) nocc.push_back(r0.wfn.nbeta);
  FockModel model(mol, basis, nullptr, o, scf.core_hamiltonian(), terms, uhf);
  Trah trah(model, nocc, 1e-5);
  auto at = [&](const std::vector<Matrix>& C, std::vector<Matrix>& D, std::vector<Matrix>& F) {
    D.resize(ns);
    for (int s = 0; s < ns; ++s) D[s] = occupied(C[s], nocc[s]);
    model.build(D, true, F);
  };
  std::vector<Matrix> C(r0.wfn.C.begin(), r0.wfn.C.begin() + ns), D, F;
  at(C, D, F);
  trah.set_reference(C, D, F);
  const std::size_t nrot = trah.gradient(C, F).size();
  std::mt19937 rng(11);
  std::normal_distribution<double> gauss;
  std::vector<double> v(nrot);
  double nv = 0;
  for (double& x : v) x = gauss(rng), nv += x * x;
  for (double& x : v) x /= std::sqrt(nv);
  const std::vector<double> Hv = trah.hessian_vector(v);
  const double h = 1e-4;
  std::vector<double> g[2];
  for (int k = 0; k < 2; ++k) {
    std::vector<double> hv = v;
    for (double& x : hv) x *= k ? -h : h;
    std::vector<Matrix> Dk, Fk;
    const auto Ck = trah.rotate(C, hv);
    at(Ck, Dk, Fk);
    g[k] = trah.gradient(Ck, Fk);
  }
  double num = 0, den = 0;
  for (std::size_t i = 0; i < nrot; ++i) {
    const double fd = (g[0][i] - g[1][i]) / (2 * h);
    num += (Hv[i] - fd) * (Hv[i] - fd), den += fd * fd;
  }
  return std::sqrt(num / den);
}

// The model Hessian (TwoElectron::Model) at converged orbitals: symmetric. Returns x H x / 2 - g x with the exact H for the x of
// the model's solve and of the diagonal: the lower, the closer to the Newton step
std::pair<double, double> model_quality(const Molecule& mol, Options o) {
  const auto basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  o.jk = JKMethod::RI, o.verbosity = 0;
  SCF scf(mol, basis, o);
  scf.set_aux_basis(aux);
  const Result r = scf.run();
  const int ns = o.reference == Reference::Unrestricted ? 2 : 1;
  std::vector<int> nocc = {r.wfn.nalpha};
  if (ns == 2) nocc.push_back(r.wfn.nbeta);
  const std::vector<Term> none;
  FockModel model(mol, basis, &aux, o, scf.core_hamiltonian(), none, ns == 2);
  REQUIRE(model.has_model());
  Trah trah(model, nocc, 1e-5);
  const std::vector<Matrix> C(r.wfn.C.begin(), r.wfn.C.begin() + ns), D(r.wfn.D.begin(), r.wfn.D.begin() + ns), F(r.wfn.F.begin(), r.wfn.F.begin() + ns);
  trah.set_reference(C, D, F);
  std::vector<double> h, v = trah.gradient(C, F, &h);
  const std::vector<double> g = trah.gradient(C, std::vector<Matrix>(ns, dipole_z(basis)));  // the response to a field
  std::mt19937 rng(5);
  std::normal_distribution<double> gauss;
  for (double& x : v) x = gauss(rng);
  const std::vector<double> Hg = trah.hessian_vector(g, Trah::TwoElectron::Model), Hv = trah.hessian_vector(v, Trah::TwoElectron::Model);
  double a = 0, b = 0, norm = 0;
  for (std::size_t i = 0; i < g.size(); ++i) a += v[i] * Hg[i], b += g[i] * Hv[i], norm += g[i] * g[i];
  CHECK(std::abs(a - b) < 1e-4 * norm);  // single-precision tensors
  std::vector<double> x[2] = {trah.model_solve(g), g};
  for (std::size_t i = 0; i < g.size(); ++i) x[1][i] /= h[i];
  double q[2] = {0, 0};
  for (int k = 0; k < 2; ++k) {
    const std::vector<double> Hx = trah.hessian_vector(x[k]);
    for (std::size_t i = 0; i < g.size(); ++i) q[k] += x[k][i] * (0.5 * Hx[i] - g[i]);
  }
  return {q[0], q[1]};
}

Molecule benzene() {
  const double R = 1.397, RH = 2.481, pi = std::numbers::pi;
  std::vector<std::pair<int, std::array<double, 3>>> a;
  for (int k = 0; k < 6; ++k) a.push_back({6, {R * std::cos(pi * k / 3), R * std::sin(pi * k / 3), 0}});
  for (int k = 0; k < 6; ++k) a.push_back({1, {RH * std::cos(pi * k / 3), RH * std::sin(pi * k / 3), 0}});
  return make_mol(a);
}

// The preconditioner's memory of Trah: Gram-Schmidt one vector at a time, newest first, two passes, a vector that keeps
// less than half its norm dropped. Returns the numbers of the vectors kept.
std::vector<std::size_t> gram_schmidt(std::vector<std::vector<double>>& Q, std::vector<std::vector<double>>& W) {
  auto dot = [](const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
  };
  std::vector<std::size_t> kept;
  std::vector<std::vector<double>> P, X;
  for (std::size_t k = 0; k < Q.size() && P.size() < 40; ++k) {
    std::vector<double> b = Q[k], w = W[k];
    const double n0 = std::sqrt(dot(b, b));
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t l = 0; l < P.size(); ++l) {
        const double c = dot(P[l], b);
        for (std::size_t i = 0; i < b.size(); ++i) b[i] -= c * P[l][i], w[i] -= c * X[l][i];
      }
    const double nb = std::sqrt(dot(b, b));
    if (!(nb > 0.5 * n0) || nb < 1e-12) continue;
    for (std::size_t i = 0; i < b.size(); ++i) b[i] /= nb, w[i] /= nb;
    kept.push_back(k), P.push_back(b), X.push_back(w);
  }
  Q = P, W = X;
  return kept;
}

struct Run {
  Result r;
  int builds, rejected, check;
};
Run run_counted(const Molecule& mol, const bite::Basis& basis, const Options& o) {
  SCF scf(mol, basis, o);
  auto c = std::make_shared<Counter>();
  scf.add_perturbation(c, 1.0);
  Result r = scf.run();
  return {std::move(r), c->builds(), c->restores, c->check_builds()};
}

std::string fmt(double x) {
  char b[32];
  std::snprintf(b, sizeof b, "%.3e", x);
  return b;
}

Molecule stretched_water() {
  const double r = 2.0, a = 104.5 / 2 * 3.14159265358979323846 / 180;
  return make_mol({{8, {0, 0, 0}}, {1, {0, r * std::sin(a), -r * std::cos(a)}}, {1, {0, -r * std::sin(a), -r * std::cos(a)}}});
}

}  // namespace

TEST_CASE("convergence: the vectors TRAH remembers are orthonormalised together as one by one") {
  const Molecule mol = benzene();
  const auto basis = load_basis(mol, "def2-svp");
  std::vector<Trah::Memory> serial;
  for (int threads : {1, 3}) {
    Options o = tight();
    o.threads = threads;
    SCF scf(mol, basis, o);
    const std::vector<Term> none;
    FockModel model(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false);
    const Matrix S = scf.overlap(), X = la::orthogonalizer(S, 1e-8);
    std::vector<double> eps;
    std::vector<Matrix> C(1), D, F{scf.core_hamiltonian()};
    la::solve_fock(F[0], X, eps, C[0]);
    const int nocc = 21;
    D.push_back(occupied(C[0], nocc));
    const std::size_t n = nocc * (C[0].cols - nocc);
    for (int kind = 0; kind < 5; ++kind) {
      CAPTURE(kind);
      std::mt19937 rng(kind + 1);
      std::normal_distribution<double> gauss;
      std::vector<std::vector<double>> Q(60, std::vector<double>(n)), W;
      for (std::size_t k = 0; k < Q.size(); ++k) {
        for (double& x : Q[k]) x = gauss(rng);
        if (kind > 0 && k >= 8 && k % 2)  // nearly dependent on two before, by 1e-3 ... 1e-15
          for (std::size_t i = 0; i < n; ++i) Q[k][i] = Q[k - 3][i] - 0.7 * Q[k - 7][i] + std::pow(10.0, -3.0 * kind) * Q[k][i];
        if (kind == 2)  // all with a large common part, and of very different lengths
          for (std::size_t i = 0; i < n; ++i) Q[k][i] = (Q[k][i] + 0.9 * Q[0][i]) * std::pow(10.0, (int)(k % 7) - 3);
        if (kind == 3 && k == 20) std::fill(Q[k].begin(), Q[k].end(), 0.0);
      }
      for (const auto& q : Q) {
        W.push_back(q);
        for (std::size_t i = 0; i < n; ++i) W.back()[i] = (1.0 + i % 10) * q[(i + 1) % n];
      }
      Trah trah(model, {nocc}, 1e-5, &S);
      trah.recall({Q, W, C});  // the same orbitals: kept as they are up to rounding, then orthonormalised
      trah.set_reference(C, D, F);
      const Trah::Memory m = trah.memory();
      const auto kept = gram_schmidt(Q, W);
      REQUIRE(m.Q.size() == kept.size());
      REQUIRE(m.W.size() == kept.size());
      double orth = 0, dq = 0, dw = 0;
      for (std::size_t k = 0; k < m.Q.size(); ++k) {
        for (std::size_t l = 0; l <= k; ++l) {
          double s = 0;
          for (std::size_t i = 0; i < n; ++i) s += m.Q[k][i] * m.Q[l][i];
          orth = std::max(orth, std::abs(s - (k == l)));
        }
        for (std::size_t i = 0; i < n; ++i) dq = std::max(dq, std::abs(m.Q[k][i] - Q[k][i])), dw = std::max(dw, std::abs(m.W[k][i] - W[k][i]));
      }
      MESSAGE("set ", kind, ", ", threads, " threads: kept ", m.Q.size(), ", orthonormal to ", orth, ", against one by one ", dq, " and ", dw);
      CHECK(orth < 1e-13);
      CHECK(dq < 1e-11);
      CHECK(dw < 1e-10);
      if (threads == 1) serial.push_back(m);
      else CHECK((m.Q == serial[kind].Q && m.W == serial[kind].W));  // the same bits
    }
  }
}

TEST_CASE("convergence: Hessian-vector product against finite differences of the orbital gradient") {
  const Molecule w = water();
  struct Case {
    const char* name;
    Molecule mol;
    Options o;
  };
  auto ks = [](const char* m, bool uhf = false) {
    Options o = tight(uhf);
    o.method = m;
    return o;
  };
  const std::vector<Case> cases = {{"RHF water", w, tight()},       {"UHF methyl", methyl(), tight(true)},
                                   {"RKS LDA water", w, ks("lda")}, {"RKS PBE water", w, ks("pbe")},
                                   {"RKS B3LYP water", w, ks("b3lyp")}, {"RKS r2SCAN water", w, ks("r2scan")},
                                   {"RKS wB97X water", w, ks("wb97x")}, {"UKS PBE methyl", methyl(), ks("pbe", true)},
                                   {"UKS B3LYP methyl", methyl(), ks("b3lyp", true)}};
  for (const auto& c : cases) {
    const double err = hessian_fd_error(c.mol, "def2-svp", c.o);
    MESSAGE(std::string(c.name), "/def2-SVP: |Hv - FD| / |FD| = ", err);
    CAPTURE(std::string(c.name));
    CHECK(err <= 1e-5);
  }
}

// Issue #17: the meta-GGA response (a central difference of Vxc along the density change, src/dft/xc.cpp) had only been
// checked for r2SCAN, restricted. Same finite-difference check of H v for other tau-dependent functionals, restricted and
// unrestricted, and the second-order solver that uses the response must end at the DIIS energy.
namespace {
void meta_gga_response(const std::vector<std::pair<const char*, bool>>& cases, const std::vector<std::pair<const char*, bool>>& solver) {
  for (const auto& [method, uhf] : cases) {
    Options o = tight(uhf);
    o.method = method;
    const double err = hessian_fd_error(uhf ? methyl() : water(), "def2-svp", o);
    MESSAGE(std::string(uhf ? "UKS methyl " : "RKS water "), std::string(method), "/def2-SVP: |Hv - FD| / |FD| = ", err);
    CAPTURE(std::string(method));
    CAPTURE(uhf);
    CHECK(err <= 1e-5);
  }
  for (const auto& [method, uhf] : solver) {
    const Molecule mol = uhf ? methyl() : water();
    const auto basis = load_basis(mol, "def2-svp");
    Options diis = tight(uhf);
    diis.method = method;
    Options so = diis;
    diis.second_order = SecondOrder::Off;
    so.second_order = SecondOrder::On;
    const Result a = SCF(mol, basis, diis).run(), b = SCF(mol, basis, so).run();
    MESSAGE(std::string(uhf ? "UKS methyl " : "RKS water "), std::string(method), ": second order - DIIS = ", b.energy - a.energy, " (",
            b.iterations, " iterations, ", b.response_builds, " response builds), lowest Hessian eigenvalue ", b.lowest_hessian_eigenvalue);
    CAPTURE(std::string(method));
    CAPTURE(uhf);
    CHECK(a.converged);
    CHECK(b.converged);
    CHECK(b.response_builds > 0);
    CHECK(std::abs(a.energy - b.energy) < 1e-8);
    CHECK(b.lowest_hessian_eigenvalue > 0);
  }
}
}  // namespace

TEST_CASE("convergence: meta-GGA response other than r2SCAN: TPSS, restricted and unrestricted, against finite differences") {
  meta_gga_response({{"tpss", false}, {"tpss", true}}, {{"tpss", false}});
}
TEST_CASE("slow-convergence: meta-GGA response: SCAN, M06-L, TPSSh, r2SCAN (UKS), against finite differences and the DIIS energy") {
  meta_gga_response({{"scan", false}, {"scan", true}, {"mgga_x_m06_l,mgga_c_m06_l", false}, {"mgga_x_m06_l,mgga_c_m06_l", true},
                     {"hyb_mgga_xc_tpssh", false}, {"hyb_mgga_xc_tpssh", true}, {"r2scan", true}},
                    {{"tpss", true}, {"scan", false}, {"mgga_x_m06_l,mgga_c_m06_l", false}, {"hyb_mgga_xc_tpssh", true}, {"r2scan", true}});
}

TEST_CASE("convergence: second order from the start reaches the DIIS energy") {
  struct Case {
    const char* name;
    Molecule mol;
    const char* basis;
    Options o;
  };
  Options pbe = tight(), b3 = tight();
  pbe.method = "pbe", b3.method = "b3lyp";
  const std::vector<Case> cases = {{"water RHF", water(), "def2-svp", tight()},
                                   {"methyl UHF", methyl(), "def2-svp", tight(true)},
                                   {"water PBE", water(), "def2-svp", pbe},
                                   {"water B3LYP", water(), "def2-svp", b3}};
  for (const auto& c : cases) {
    const auto basis = load_basis(c.mol, c.basis);
    Options diis = c.o, so = c.o;
    diis.second_order = SecondOrder::Off;
    so.second_order = SecondOrder::On;
    const Run a = run_counted(c.mol, basis, diis), b = run_counted(c.mol, basis, so);
    MESSAGE(std::string(c.name), ": DIIS ", a.r.energy, " (", a.r.iterations, " it, ", a.builds, " Fock builds), second order ",
            b.r.energy, " (", b.r.iterations, " it, ", b.builds, " Fock builds), lowest Hessian eigenvalue ",
            b.r.lowest_hessian_eigenvalue, " (", b.check, " more builds)");
    CAPTURE(std::string(c.name));
    CHECK(a.r.converged);
    CHECK(b.r.converged);
    CHECK(std::abs(a.r.energy - b.r.energy) < 1e-8);
    REQUIRE(!std::isnan(b.r.lowest_hessian_eigenvalue));
    CHECK(b.r.lowest_hessian_eigenvalue > 0);
    CHECK(b.r.components.count("lowest_hessian_eigenvalue") == 0);
    CHECK(b.r.hessian_eigenvalue_converged);
  }
}

TEST_CASE("convergence: hard cases with CDIIS, ADIIS+CDIIS, Auto and second order") {
  struct Case {
    const char* name;
    Molecule mol;
    const char* basis;
    bool uhf;
  };
  const std::vector<Case> cases = {
      {"stretched water RHF", stretched_water(), "def2-svp", false},
      {"stretched water UHF", stretched_water(), "def2-svp", true},
      {"O2 triplet UHF", make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3), "def2-svp", true},
      {"methyl UHF/TZVP", methyl(), "def2-tzvp", true},
      {"F- RHF/TZVP", make_mol({{9, {0, 0, 0}}}, -1, 1), "def2-tzvp", false},
      {"TiO triplet UHF", make_mol({{22, {0, 0, 0}}, {8, {0, 0, 1.620}}}, 0, 3), "def2-svp", true}};
  const char* label[4] = {"CDIIS", "ADIIS+CDIIS", "Auto", "On"};
  std::ostringstream table;
  table << "\n| case | method | converged | iterations | Fock builds | rejected steps | energy | lowest Hessian eigenvalue (check builds) |\n";
  for (const auto& c : cases) {
    const auto basis = load_basis(c.mol, c.basis);
    Run res[4] = {};
    for (int m = 0; m < 4; ++m) {
      Options o = tight(c.uhf);
      o.adiis = m > 0;
      o.second_order = m < 2 ? SecondOrder::Off : m == 2 ? SecondOrder::Auto : SecondOrder::On;
      res[m] = run_counted(c.mol, basis, o);
      const double lam = res[m].r.lowest_hessian_eigenvalue;
      char line[300];
      std::snprintf(line, sizeof line, "| %s | %s | %s | %d | %d | %d | %.10f | %s (%d) |\n", c.name, label[m],
                    res[m].r.converged ? "yes" : "no", res[m].r.iterations, res[m].builds, res[m].rejected, res[m].r.energy,
                    std::isnan(lam) ? "-" : fmt(lam).c_str(), res[m].check);
      table << line;
    }
    CAPTURE(std::string(c.name));
    CHECK(res[2].r.converged);
    CHECK(res[3].r.converged);
    CHECK(std::abs(res[2].r.energy - res[3].r.energy) < 1e-7);
    double lowest = 1e300;
    for (const auto& x : res)
      if (x.r.converged) lowest = std::min(lowest, x.r.energy);
    for (int m = 0; m < 4; ++m) {
      CAPTURE(label[m]);
      if (res[m].r.converged) CHECK(res[m].r.energy - lowest < 1e-6);
    }
  }
  MESSAGE(table.str());
}

TEST_CASE("convergence: density-dependent perturbation under second order") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Matrix M = dipole_z(basis);
  SCF ref(mol, basis, tight());
  const double x0 = la::dot(ref.run().wfn.total_density(), M), t = x0 - 1.0, strength = 10.0;

  auto p = std::make_shared<SquareDeviation>(M, t);
  const double err = hessian_fd_error(mol, "def2-svp", tight(), {{p, strength}});
  MESSAGE("RHF water + strength * (Tr(DM) - t)^2: |Hv - FD| / |FD| = ", err);
  CHECK(err <= 1e-5);

  const char* label[3] = {"CDIIS+ADIIS", "Auto", "On"};
  Result res[3];
  std::shared_ptr<SquareDeviation> pk[3];
  for (int m = 0; m < 3; ++m) {
    Options o = tight();
    o.second_order = m == 0 ? SecondOrder::Off : m == 1 ? SecondOrder::Auto : SecondOrder::On;
    SCF s(mol, basis, o);
    pk[m] = std::make_shared<SquareDeviation>(M, t);
    s.add_perturbation(pk[m], strength);
    res[m] = s.run();
    MESSAGE(std::string(label[m]), ": converged ", res[m].converged, ", E ", res[m].energy, " in ", res[m].iterations,
            " iterations, ", pk[m]->builds(), " Fock builds (+", pk[m]->check_builds(), " Hessian check); save ", pk[m]->saves, ", restore ",
            pk[m]->restores, ", Tr(DM) - t = ", la::dot(res[m].wfn.total_density(), M) - t);
  }
  const auto& pa = pk[2];
  CHECK(res[1].converged);
  CHECK(res[2].converged);
  CHECK(std::abs(res[1].energy - res[2].energy) < 1e-8);
  CHECK(pa->responses > 0);
  CHECK(pa->restores >= 1);  // at least one rejected step
  CHECK(pa->paired);         // every restore follows its own save
  CHECK(pa->saves >= pa->restores);
}

// Options::trah_refine_steps only decides how the second-order solver's preconditioner is refined (each step one
// response of the term, no J/K build): every setting reaches the same minimum, 0 asks no response of the preconditioner
TEST_CASE("convergence: trah_refine_steps changes the second-order path, not the minimum") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Matrix M = dipole_z(basis);
  SCF ref(mol, basis, tight());
  const double t = la::dot(ref.run().wfn.total_density(), M) - 1.0, strength = 10.0;
  const int steps[3] = {10, 2, 0};
  Result res[3];
  int responses[3];
  for (int k = 0; k < 3; ++k) {
    Options o = tight();
    o.second_order = SecondOrder::On;
    o.trah_refine_steps = steps[k];
    SCF s(mol, basis, o);
    auto p = std::make_shared<SquareDeviation>(M, t);
    s.add_perturbation(p, strength);
    res[k] = s.run();
    responses[k] = p->responses;
    MESSAGE("trah_refine_steps ", steps[k], ": converged ", res[k].converged, ", E ", res[k].energy, ", ", res[k].fock_builds,
            " Fock builds, ", res[k].response_builds, " response builds, ", p->responses, " term responses");
    CHECK(res[k].converged);
  }
  CHECK(std::abs(res[1].energy - res[0].energy) < 1e-8);
  CHECK(std::abs(res[2].energy - res[0].energy) < 1e-8);
  CHECK(responses[2] < responses[0]);
  Options bad = tight();
  bad.trah_refine_steps = -1;
  SCF b(mol, basis, bad);
  CHECK_THROWS_AS(b.run(), std::invalid_argument);
}

TEST_CASE("convergence: small-basis guess, Guess::Read") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  Options o[3] = {tight(), tight(), tight()};
  o[0].guess = Guess::Core, o[1].guess = Guess::SAD, o[2].guess = Guess::SmallBasis;
  Result r[3];
  for (int k = 0; k < 3; ++k) r[k] = SCF(mol, basis, o[k]).run();
  MESSAGE("water RHF/def2-SVP iterations: core ", r[0].iterations, ", SAD ", r[1].iterations, ", STO-3G guess ",
          r[2].iterations, "; small-basis - SAD energy ", r[2].energy - r[1].energy);
  CHECK(r[2].converged);
  CHECK(std::abs(r[2].energy - r[1].energy) < 1e-8);

  Options rd = tight();
  rd.guess = Guess::Read;
  SCF s(mol, basis, rd);
  CHECK_THROWS_AS(s.run(), std::invalid_argument);
  s.set_guess(r[1].wfn);
  const Result rr = s.run();
  CHECK(rr.converged);
  CHECK(rr.iterations <= 3);
}

// Alanine (a gas-phase zwitterion) PBE/def2-SVP, RI-J: at the guess-derived density the KS gap is 1.1 eV and the bare
// Roothaan step raised E by 8.6 Eh (B3LYP 4.5 Eh), which sent SecondOrder::Auto into TRAH at iteration 2 (9 iterations,
// 7 of them second order, ~80 % of the run in XC response passes). The energy and Fock matrix were consistent along
// that step (checked here); the step was too long (minimum of E at 0.07 of it). Measured 2026-11-26 with the
// optimal first step: PBE 16, B3LYP 14 DIIS iterations, iteration 2 lower than iteration 1.
TEST_CASE("convergence: alanine PBE and B3LYP with RI converge by DIIS, no rise at the first step") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "alanine.xyz");
  const auto basis = load_basis(mol, "def2-svp");
  const auto aux = load_basis(mol, "def2-universal-jkfit");
  auto opts = [](const char* m, int maxit) {
    Options o;  // default convergence and SecondOrder::Auto, as a user runs it
    o.method = m;
    o.jk = JKMethod::RI;
    o.verbosity = 0;
    o.max_iterations = maxit;
    return o;
  };
  {  // E against F by finite differences along the bare Roothaan step from the first SCF density
    const Options o = opts("pbe", 100);
    SCF scf(mol, basis, o);
    std::vector<Term> none;
    FockModel model(mol, basis, &aux, o, scf.core_hamiltonian(), none, false);
    const Matrix X = la::orthogonalizer(scf.overlap(), o.linear_dependence);
    const int no = mol.nelectrons() / 2;
    std::vector<double> eps;
    Matrix C;
    std::vector<Matrix> D{sad_density(mol, basis, o)}, F;
    for (double& v : D[0].a) v *= 0.5;
    model.build(D, true, F, nullptr, false);
    la::solve_fock(F[0], X, eps, C);
    const Matrix D1 = occupied(C, no);
    model.build({D1}, true, F);
    la::solve_fock(F[0], X, eps, C);
    Matrix step = occupied(C, no);
    la::axpy(step, -1.0, D1);
    auto E = [&](double t) {
      Matrix Dt = D1;
      la::axpy(Dt, t, step);
      std::vector<Matrix> Ft;
      return model.build({Dt}, true, Ft);
    };
    const double h = 1e-4, fd = (E(h) - E(-h)) / (2 * h), slope = 2 * la::dot(F[0], step);
    MESSAGE("alanine PBE first step: gap ", eps[no] - eps[no - 1], " Eh, dE/dt analytic ", slope, ", finite difference ", fd);
    CHECK(std::abs(fd - slope) < 1e-6 * std::abs(slope));
  }
  for (const char* m : {"pbe", "b3lyp"}) {
    Result r[3];
    for (int k = 0; k < 3; ++k) {
      SCF scf(mol, basis, opts(m, k < 2 ? k + 1 : 100));
      scf.set_aux_basis(aux);
      r[k] = scf.run();
    }
    // DIIS alone (the default) against NoSpherA2's ladder (soscf: SOSCF from a commutator of 3.3e-3)
    Options ladder = opts(m, 100);
    ladder.soscf = true;
    SCF ls(mol, basis, ladder);
    ls.set_aux_basis(aux);
    const Result l = ls.run();
    MESSAGE("alanine ", std::string(m), "/def2-SVP RI: E2 - E1 = ", r[1].energy - r[0].energy, ", ", r[2].iterations, " iterations, second order ",
            std::string(std::isnan(r[2].lowest_hessian_eigenvalue) ? "not used" : "used"), "; with SOSCF ", l.iterations);
    CAPTURE(m);
    CHECK(r[1].energy - r[0].energy < 1e-3);
    CHECK(r[2].converged);
    CHECK(l.converged);
    CHECK(r[2].iterations <= 20);
    CHECK(l.iterations <= 24);  // the ladder: PBE 23, B3LYP 19 (NoSpherA2's SOSCF, unscaled diagonal seed)
    CHECK(std::abs(r[2].energy - l.energy) < 1e-8);
    CHECK(std::isnan(r[2].lowest_hessian_eigenvalue));  // set only when TRAH ran
    CHECK(std::isnan(l.lowest_hessian_eigenvalue));
  }
}
TEST_CASE("convergence: the model Hessian of the quasi-Newton steps") {
  for (const char* method : {"b3lyp", "wb97x", "hf"}) {
    const bool uhf = std::string(method) == "hf";
    Options o;
    o.method = method;
    o.reference = uhf ? Reference::Unrestricted : Reference::Restricted;
    const auto [model, diagonal] = model_quality(uhf ? methyl() : water(), o);
    MESSAGE("second-order energy of the step: model ", model, ", diagonal ", diagonal);
    CHECK(model < diagonal);
  }
}
// #38: an energy threshold below the resolution of E. Once the density is converged |dE| scatters from rounding alone
// (alanine RHF/def2-SVP, bench_post's 1e-13: 1e-12 to 2e-11 Eh for 60 iterations, commutator 1e-13), so such a run
// converged only when dE happened to be 0.0 exactly. Water with 1e-16 (below one rounding unit of |E| = 76 Eh): before
// the fix not converged in 40 iterations.
TEST_CASE("convergence: an energy threshold below the energy's resolution is met at that resolution") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Result ref = SCF(mol, basis, tight()).run();
  Options o = tight();
  o.convergence = {1e-16, 1e-10, 1e-10, 1e-11, 1e-10};
  o.max_iterations = 40;
  const Result r = SCF(mol, basis, o).run();
  MESSAGE("water RHF/def2-SVP, energy threshold 1e-16: converged ", r.converged, " in ", r.iterations, " iterations, |dE| ",
          r.criteria.energy, ", E - E(tight) ", r.energy - ref.energy);
  CHECK(!ref.energy_resolution_limited);
  CHECK(r.converged);
  CHECK((r.energy_resolution_limited || r.criteria.energy == 0));  // |dE| can end at exactly 0, which meets any threshold
  CHECK(r.criteria.energy <= 1000 * std::numeric_limits<double>::epsilon() * std::abs(r.energy));
  CHECK(r.criteria.commutator < 1e-10);  // the other criteria stay as asked
  CHECK(r.criteria.density_rms < 1e-11);
  CHECK(std::abs(r.energy - ref.energy) < 1e-10);
}

// A term whose energy and Fock matrix scatter as a grid-evaluated one does (NoSpherA2's XCW criterion): seeded noise
// of amplitude e on E_p and f on every element of F_p, no curvature
struct Jitter : Counter {
  double e, f;
  std::mt19937 rng{11};
  Jitter(double e_, double f_) : e(e_), f(f_) {}
  double evaluate(const Matrix& D, Matrix& F) override {
    Counter::evaluate(D, F);
    std::uniform_real_distribution<double> u(-1, 1);
    F = Matrix(D.rows, D.cols);
    for (std::size_t i = 0; i < D.rows; ++i)
      for (std::size_t j = 0; j <= i; ++j) F(i, j) = F(j, i) = f * u(rng);
    return e * u(rng);
  }
  bool response(const Matrix& D, const Matrix& dD, Matrix& F1) override {
    Counter::response(D, dD, F1);
    F1 = Matrix(dD.rows, dD.cols);
    return true;
  }
};

TEST_CASE("convergence: second order stops at the noise floor of a model term") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  Options o;
  o.convergence = Convergence::nosphera2();
  o.second_order = SecondOrder::On;
  o.confirm_convergence = true;
  o.max_iterations = 40;
  const Result ref = SCF(mol, basis, o).run();
  auto run = [&](double f) {
    SCF s(mol, basis, o);
    s.add_perturbation(std::make_shared<Jitter>(3e-7, f), 1.0);
    return s.run();
  };
  const Result r = run(5e-6), far = run(1e-3);
  const Criteria& q = r.criteria;
  MESSAGE("water RHF/def2-SVP + noise 5e-6 on F: converged ", r.converged, " (noise floor ", r.noise_floor_limited, ") in ",
          r.iterations, " iterations, commutator ", q.commutator, ", gradient ", q.gradient, ", density max ", q.density_max,
          ", E - E(ref) ", r.energy - ref.energy, "; noise 1e-3: converged ", far.converged, " in ", far.iterations);
  CHECK(ref.converged);
  CHECK(!ref.noise_floor_limited);
  CHECK(r.converged);
  CHECK(r.noise_floor_limited);
  CHECK(r.iterations < o.max_iterations);
  CHECK(std::max({q.commutator / 1e-5, q.gradient / 7e-5, q.density_rms / 1e-6, q.density_max / 1e-5}) < 10);
  CHECK(std::abs(r.energy - ref.energy) < 1e-5);
  CHECK(!far.converged);  // noise far above the thresholds: second order gives up, no noise floor
  CHECK(!far.noise_floor_limited);
}

// A term without response() leaves the model Hessian wrong and second order converging linearly; without noise the
// energy only falls, so that is no noise floor however slow it is
struct NoResponse : SquareDeviation {
  using SquareDeviation::SquareDeviation;
  bool response(const Matrix&, const Matrix&, Matrix&) override { return false; }
};

TEST_CASE("convergence: a slow second-order descent without noise is no noise floor") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Matrix M = dipole_z(basis);
  Options o;
  o.convergence = Convergence::nosphera2();
  o.second_order = SecondOrder::On;
  o.confirm_convergence = true;
  o.max_iterations = 100;
  const double t = la::dot(SCF(mol, basis, tight()).run().wfn.total_density(), M) - 1.0;
  SCF s(mol, basis, o);
  s.add_perturbation(std::make_shared<NoResponse>(M, t), 1.0);
  const Result r = s.run();
  MESSAGE("water RHF/def2-SVP + (Tr(DM) - t)^2 without response: converged ", r.converged, " (noise floor ",
          r.noise_floor_limited, ") in ", r.iterations, " iterations");
  CHECK(r.converged);
  CHECK(!r.noise_floor_limited);
}

// S2- (three electrons in a degenerate pi* shell): turning the hole about the axis costs almost no energy, so the step
// that settles the density is far too long, although its predicted gain is below the noise. It was rejected without a
// smaller radius and repeated unchanged up to the iteration limit, 1.6e-4 Eh too high.
TEST_CASE("convergence: a rejected second-order step below the noise is shortened, S2- TPSS") {
  const auto mol = make_mol({{16, {0, 0, 1.02605118}}, {16, {0, 0, -1.02605118}}}, -1, 2);
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight(true);
  o.method = "tpss";
  o.grid_level = 4;
  o.convergence.energy = 1e-10, o.convergence.commutator = 1e-8, o.convergence.gradient = 1e-8;
  o.max_iterations = 100;  // 11 to 66 with the atoms moved by 1e-7 A (36 runs); without the shortening it never converged
  const Result r = SCF(mol, basis, o).run();
  MESSAGE("S2- UKS TPSS/def2-SVP: converged ", r.converged, " in ", r.iterations, " iterations, E + 796 ", r.energy + 796);
  CHECK(r.converged);
  CHECK(std::abs(r.energy + 796.2017358) < 1e-5);
}

// The open shell of CoF turns about the axis at almost no cost (curvature ~1e-6, the next 1e-2). 30 products per step
// did not resolve that direction: the gradient stayed near 1e-7 for any number of iterations.
TEST_CASE("convergence: a nearly free orbital rotation is resolved within a second-order step, CoF TPSS") {
  const auto mol = make_mol({{27, {0, 0, 0.44}}, {9, {0, 0, -1.32}}}, 0, 3);
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight(true);
  o.method = "tpss";
  o.grid_level = 4;
  o.convergence.energy = 1e-10, o.convergence.commutator = 1e-8, o.convergence.gradient = 1e-8;
  o.max_iterations = 60;
  const Result r = SCF(mol, basis, o).run();
  MESSAGE("CoF UKS TPSS/def2-SVP: converged ", r.converged, " in ", r.iterations, " iterations, E + 1482 ", r.energy + 1482);
  CHECK(r.converged);
  CHECK(std::abs(r.energy + 1482.3643568) < 1e-5);
}

// #38 as reported: bench_post's reference SCF (RHF alanine zwitterion/def2-SVP, energy 1e-13, integral threshold 1e-14)
// did not converge in 100 iterations on the cluster (23 threads); here (2 threads) it stopped at iteration 83 only on
// dE = 0.0. pyscf 2.15.1 RHF, conv_tol 1e-12, same geometry: -321.566884417453 Eh (15 cycles).
TEST_CASE("slow-convergence: alanine RHF/def2-SVP with bench_post's energy threshold 1e-13 converges, against pyscf") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "alanine.xyz");
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  const Result r = SCF(mol, basis, o).run();
  const double pyscf = -321.566884417453;
  MESSAGE("alanine RHF/def2-SVP: converged ", r.converged, " in ", r.iterations, " iterations, |dE| ", r.criteria.energy,
          " (resolution limited: ", r.energy_resolution_limited, "), E - E(pyscf) ", r.energy - pyscf);
  CHECK(r.converged);
  CHECK(r.iterations <= 40);
  CHECK(std::abs(r.energy - pyscf) < 1e-9);
}

// Issue #37: r2SCAN/def2-TZVP alanine, RI-J. The local finite-difference meta-GGA kernel gave the first step a
// curvature of -3.3 (energy along the step: +15), so the whole Roothaan step was taken, E rose by 7.1 Eh and Auto went
// to TRAH (9 iterations, 50 response builds = 100 meta-GGA XC evaluations; cluster 37.4 s against 1.4 s for PBE).
// With the secant kernel: 0.081 of the step, 14 DIIS iterations, one response build. Energy as before to 4e-11 Eh.
TEST_CASE("slow-convergence: alanine r2SCAN/def2-TZVP with RI converges by DIIS, no rise at the first step") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "alanine.xyz");
  const auto basis = load_basis(mol, "def2-tzvp");
  const auto aux = load_basis(mol, "def2-universal-jkfit");
  Options o;  // default convergence and SecondOrder::Auto, as the benchmark runs it
  o.method = "r2scan";
  o.jk = JKMethod::RI;
  o.verbosity = 0;
  std::vector<double> E;
  SCF scf(mol, basis, o);
  scf.set_aux_basis(aux);
  scf.set_iteration_callback([&](const IterationInfo& it) { E.push_back(it.energy); });
  const Result r = scf.run();
  MESSAGE("alanine r2SCAN/def2-TZVP RI: ", r.iterations, " iterations, ", r.response_builds, " response builds, E2 - E1 = ",
          E.size() > 1 ? E[1] - E[0] : 0.0);
  REQUIRE(r.converged);
  REQUIRE(E.size() > 1);
  CHECK(E[1] - E[0] < 0);
  CHECK(r.response_builds <= 1);                     // the first step's line model only, no TRAH
  CHECK(std::isnan(r.lowest_hessian_eigenvalue));  // set only when TRAH ran
  CHECK(std::abs(r.energy - -323.66406179945) < 1e-7);  // cluster benchmark (TRAH path): -323.6640617994487
}

TEST_CASE("slow-convergence: small-basis guess for alanine/def2-SVP") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "alanine.xyz");
  const auto basis = load_basis(mol, "def2-svp");
  Options o[3] = {tight(), tight(), tight()};
  o[0].guess = Guess::Core, o[1].guess = Guess::SAD, o[2].guess = Guess::SmallBasis;
  Result r[3];
  for (int k = 0; k < 3; ++k) r[k] = SCF(mol, basis, o[k]).run();
  MESSAGE("alanine RHF/def2-SVP iterations: core ", r[0].iterations, ", SAD ", r[1].iterations, ", STO-3G guess ",
          r[2].iterations, "; small-basis - SAD ", r[2].energy - r[1].energy, ", core - SAD ", r[0].energy - r[1].energy);
  CHECK(r[1].converged);
  CHECK(r[2].converged);
  CHECK(std::abs(r[2].energy - r[1].energy) < 1e-8);
}


TEST_CASE("convergence: the Hessian eigenvalue check reports an unconverged stop (flag, JSON, C API, warning)") {
  Options o = tight();
  o.second_order = SecondOrder::On;
  const auto basis = load_basis(water(), "def2-svp");
  const Result full = SCF(water(), basis, o).run();
  REQUIRE(full.converged);
  CHECK(full.hessian_eigenvalue_converged);
  // a cap of 2 products cannot reach a residual of 1e-5; the run's other results do not change
  setenv("DUSK_HESSIAN_CHECK_PRODUCTS", "2", 1);
  o.verbosity = 1;
  std::fflush(stdout);
  const auto log = temp_dir() / "dusk_w1_eigen_check.txt";
  const int saved = dup(1);
  std::freopen(log.string().c_str(), "w", stdout);
  const Result cut = SCF(water(), basis, o).run();
  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  unsetenv("DUSK_HESSIAN_CHECK_PRODUCTS");
  REQUIRE(cut.converged);
  CHECK(!cut.hessian_eigenvalue_converged);
  CHECK(!std::isnan(cut.lowest_hessian_eigenvalue));
  CHECK(cut.lowest_hessian_eigenvalue >= full.lowest_hessian_eigenvalue - 1e-9);  // a Ritz value bounds from above
  CHECK(cut.energy == full.energy);
  std::ifstream in(log);
  const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  CHECK(text.find("lowest-Hessian-eigenvalue check stopped at its 2-product cap") != std::string::npos);
  in.close();
  std::error_code ec;
  std::filesystem::remove(log, ec);  // Windows: stdout's freopen handle can still hold it; temp_dir() is per process
  const auto js = temp_dir() / "dusk_w1_eigen_check.json";
  write_json(js, cut, false);
  std::ifstream jin(js);
  const std::string j((std::istreambuf_iterator<char>(jin)), std::istreambuf_iterator<char>());
  CHECK(j.find("\"hessian_eigenvalue_converged\":false") != std::string::npos);
  jin.close();  // Windows cannot remove an open file
  std::filesystem::remove(js);
  write_json(js, full, false);
  std::ifstream jin2(js);
  const std::string j2((std::istreambuf_iterator<char>(jin2)), std::istreambuf_iterator<char>());
  CHECK(j2.find("\"hessian_eigenvalue_converged\":true") != std::string::npos);
  jin2.close();
  std::filesystem::remove(js);
}

TEST_CASE("convergence: a spin without electrons (H, H2+), quasi-Newton steps against plain DIIS") {
  for (const auto& [mol, name] : {std::pair<Molecule, const char*>{make_mol({{1, {0, 0, 0}}}, 0, 2), "H"},
                                  {make_mol({{1, {0, 0, 0}}, {1, {0, 0, 1.057}}}, 1, 2), "H2+"}})
    for (const char* method : {"hf", "b3lyp"}) {
      CAPTURE(name);
      CAPTURE(method);
      double e[2];
      for (int k = 0; k < 2; ++k) {
        Options o;
        o.method = method, o.reference = Reference::Unrestricted, o.soscf = k == 0;
        if (k) o.second_order = SecondOrder::Off;
        const Result r = SCF(mol, load_basis(mol, "def2-svp"), o).run();
        CHECK(r.converged);
        e[k] = r.energy;
      }
      CHECK(std::abs(e[0] - e[1]) < 1e-7);
    }
}
