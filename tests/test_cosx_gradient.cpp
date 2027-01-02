// COSX gradient (CosxBuilder::gradient; SCF::gradient with jk = COSX, cosx_overlap_fit = false): the exchange term at a
// fixed density against finite differences on a frozen and on a moving grid, the SCF gradient against five-point
// differences of DUSK's own COSX energy, the difference to the exact-K gradient, the optimiser; docs/cosx.md "Gradient".
#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "cosx/cosx.hpp"
#include "dft/grid.hpp"
#include "dusk/ecp.hpp"
#include "dusk/hessian.hpp"
#include "dusk/opt.hpp"
#include "integrals/jk.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// a fixed unit vector in the 3 natom coordinates (as test_gradient.cpp)
std::vector<double> direction(std::size_t n, unsigned seed) {
  std::vector<double> v(n);
  unsigned x = 12345u + 7919u * seed;
  double s = 0;
  for (double& e : v) {
    x = 1664525u * x + 1013904223u;
    e = (double)(x >> 8) / (double)(1u << 24) - 0.5;
    s += e * e;
  }
  for (double& e : v) e /= std::sqrt(s);
  return v;
}

Molecule moved(const Molecule& m, const std::vector<double>& v, double h) {
  Molecule d = m;
  for (std::size_t a = 0; a < d.atoms.size(); ++a)
    for (int c = 0; c < 3; ++c) d.atoms[a].position[c] += h * v[3 * a + c];
  return d;
}

double along(const Matrix& g, const std::vector<double>& v) {
  double s = 0;
  for (std::size_t i = 0; i < v.size(); ++i) s += g.a[i] * v[i];
  return s;
}

// five-point central difference of e(mol) along v (error h^4 E^(5) / 30)
template <class F>
double five_point(const Molecule& m, const std::vector<double>& v, double h, F&& e) {
  return (8 * (e(moved(m, v, h)) - e(moved(m, v, -h))) - (e(moved(m, v, 2 * h)) - e(moved(m, v, -2 * h)))) / (12 * h);
}

double max_abs_diff(const Matrix& a, const Matrix& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.a.size(); ++i) m = std::max(m, std::abs(a.a[i] - b.a[i]));
  return m;
}

Options cosx_options(bool uhf, const std::string& method) {
  Options o = tight(uhf);
  o.method = method;
  o.jk = JKMethod::COSX;
  o.cosx_overlap_fit = false;
  o.convergence.energy = 1e-11;
  o.convergence.commutator = 1e-8;
  return o;
}

struct System {
  const char* name;
  Molecule mol;
  bool uhf, ecp;
};

System hydrogen_iodide() {
  return {"HI", make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}}), false, true};
}

std::unique_ptr<SCF> make_scf(const System& s, const Molecule& m, const Options& o, bool ri = false) {
  auto scf = std::make_unique<SCF>(m, load_basis(m, "def2-svp"), o);
  if (s.ecp) scf->set_ecp(load_ecp(m, "def2-svp"));
  if (ri) scf->set_aux_basis(load_basis(m, "def2-universal-jkfit"));
  return scf;
}

// SCF::gradient with COSX (grid response) against the five-point difference of the COSX energy along one direction;
// the exact-K gradient and the gradient without grid response for the record. Returns |analytic - FD|.
double check_scf(const System& s, const std::string& method, bool ri = false, GridPruning pruning = GridPruning::On) {
  Options o = cosx_options(s.uhf, method);
  o.grid_pruning = pruning;
  auto scf = make_scf(s, s.mol, o, ri);
  const Result r = scf->run();
  REQUIRE(r.converged);
  const Matrix g = scf->gradient(r);
  const Matrix g0 = scf->gradient(r, false);
  const std::vector<double> v = direction(g.a.size(), 1);
  const double fd = five_point(s.mol, v, 5e-3, [&](const Molecule& m) {
    const Result rd = make_scf(s, m, o, ri)->run();
    REQUIRE(rd.converged);
    return rd.energy;
  });
  Options ox = o;
  ox.jk = ri ? JKMethod::RI : JKMethod::Direct;
  auto sx = make_scf(s, s.mol, ox, ri);
  const Result rx = sx->run();
  const Matrix gx = sx->gradient(rx);
  double sum[3] = {0, 0, 0};
  for (std::size_t a = 0; a < g.rows; ++a)
    for (int c = 0; c < 3; ++c) sum[c] += g(a, c);
  const double dev = std::abs(along(g, v) - fd);
  MESSAGE(std::string(s.name), " ", method, std::string(ri ? " RI-J" : ""), ": analytic - FD ", along(g, v) - fd, "; max |g(COSX) - g(exact K)| ",
          max_abs_diff(g, gx), " (E ", r.energy - rx.energy, "); without grid response max change ", max_abs_diff(g, g0),
          "; sum over atoms ", std::max({std::abs(sum[0]), std::abs(sum[1]), std::abs(sum[2])}));
  CHECK(dev <= 1e-6);
  // the gradient follows the exact-K one within the COSX error (energy error 1e-6 .. 1e-5 Eh at level 1)
  CHECK(max_abs_diff(g, gx) <= 5e-4);
  return dev;
}

}  // namespace

TEST_CASE("cosx: exchange gradient at a fixed density against finite differences, frozen and moving grid, water and CH3 def2-SVP") {
  for (bool open : {false, true}) {
    const Molecule mol = open ? methyl() : water();
    CAPTURE(open);
    // the densities of an exact-K SCF (any symmetric matrices would do: the density is held fixed)
    Options ox = tight(open);
    const Result rx = SCF(mol, load_basis(mol, "def2-svp"), ox).run();
    std::vector<Matrix> D(rx.wfn.D.begin(), rx.wfn.D.begin() + (open ? 2 : 1));
    Options o = ox;
    o.cosx_overlap_fit = false;
    const dft::Grid g0 = dft::make_grid(mol, 1);
    // T(R) = sum_s Tr(D_s K[D_s]) with the basis at R and the grid of R (moving) or of the reference geometry (frozen)
    auto T = [&](const Molecule& m, bool moving) {
      const bite::Basis b = load_basis(m, "def2-svp");
      const dft::Grid gm = moving ? dft::make_grid(m, 1) : g0;
      CosxBuilder cx(b, gm.xyz, gm.w, o, 0.0, nullptr);
      std::vector<Matrix> K;
      cx.build(D, nullptr, &K);
      double t = 0;
      for (std::size_t s = 0; s < D.size(); ++s)
        for (std::size_t i = 0; i < D[s].a.size(); ++i) t += D[s].a[i] * K[s].a[i];
      return t;
    };
    const bite::Basis basis = load_basis(mol, "def2-svp");
    CosxBuilder cx(basis, g0.xyz, g0.w, o, 0.0, nullptr);
    std::vector<std::size_t> all(g0.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    cx.set_grid_origin(1, 0, g0.size(), all, g0.atom);
    for (bool moving : {false, true}) {
      CAPTURE(moving);
      Matrix g(mol.atoms.size(), 3);
      cx.gradient(mol, D, 1.0, moving, g);
      const std::vector<double> v = direction(g.a.size(), 2);
      const double fd = five_point(mol, v, 1e-3, [&](const Molecule& m) { return T(m, moving); });
      MESSAGE(std::string(open ? "CH3 UHF" : "water"), std::string(moving ? " moving" : " frozen"), " grid: analytic ", along(g, v), " - FD ",
              along(g, v) - fd);
      CHECK(std::abs(along(g, v) - fd) <= 1e-8);
    }
    // a builder of given points has no grid response; a fitted builder no gradient
    CosxBuilder plain(basis, g0.xyz, g0.w, o, 0.0, nullptr);
    Matrix g(mol.atoms.size(), 3);
    CHECK_THROWS_AS(plain.gradient(mol, D, 1.0, true, g), std::logic_error);
    Options of = o;
    of.cosx_overlap_fit = true;
    CosxBuilder fitted(basis, g0.xyz, g0.w, of, 0.0, nullptr);
    CHECK_THROWS_AS(fitted.gradient(mol, D, 1.0, false, g), std::logic_error);
  }
}

TEST_CASE("cosx: gradient against finite differences (water HF and B3LYP, CH3 UHF)") {
  check_scf({"water", water(), false, false}, "hf");
  check_scf({"water", water(), false, false}, "b3lyp");
  check_scf({"CH3", methyl(), true, false}, "hf");
  check_scf({"CH3", methyl(), true, false}, "b3lyp", false, GridPruning::Light);
}

TEST_CASE("slow-cosx: gradient against finite differences (HI with ECP HF and B3LYP, CH3 UKS-B3LYP, wB97X, RI-J)") {
  check_scf(hydrogen_iodide(), "hf");
  check_scf(hydrogen_iodide(), "b3lyp");
  check_scf({"CH3", methyl(), true, false}, "b3lyp");
  check_scf({"water", water(), false, false}, "wb97x");
  check_scf({"water", water(), false, false}, "hf", true);
}

TEST_CASE("cosx: refusals: gradient and finite-difference Hessian with the overlap fit (default), analytic Hessian") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.jk = JKMethod::COSX;
  const auto message = [](auto&& call) {
    try {
      call();
    } catch (const std::invalid_argument& e) {
      return std::string(e.what());
    }
    return std::string("no exception");
  };
  SCF fit(mol, basis, o);
  const Result rf = fit.run();
  CHECK(message([&] { fit.gradient(rf); }).find("cosx_overlap_fit = false") != std::string::npos);
  int calls = 0;
  HessianOptions ho;
  ho.on_evaluation = [&](int, int) { ++calls; };
  const std::string wfd = message([&] { hessian_fd(mol, "def2-svp", o, ho); });
  CHECK(wfd.rfind("hessian_fd: COSX with the overlap fit", 0) == 0);
  CHECK(wfd.find("cosx_overlap_fit = false") != std::string::npos);
  CHECK(calls == 0);  // refused at the reference geometry, before any displacement
  o.cosx_overlap_fit = false;
  SCF nofit(mol, basis, o);
  const Result r = nofit.run();
  CHECK_NOTHROW(nofit.gradient(r));
  const std::string wan = message([&] { hessian_analytic(nofit, r); });
  CHECK(wan.find("no analytic Hessian") != std::string::npos);
  CHECK(wan.find("hessian_fd") != std::string::npos);
}

namespace {

double max_freq_diff(const Frequencies& a, const Frequencies& b) {
  REQUIRE(a.frequencies.size() == b.frequencies.size());
  double d = 0;
  for (std::size_t k = 0; k < a.frequencies.size(); ++k) d = std::max(d, std::abs(a.frequencies[k] - b.frequencies[k]));
  return d;
}

// translational sum rule: sum over atoms b of H(i, 3b + c), largest over i and c (0 for a translation-invariant energy)
double translation_sum(const Matrix& h) {
  const std::size_t n3 = h.rows;
  double m = 0;
  for (std::size_t i = 0; i < n3; ++i)
    for (std::size_t c = 0; c < 3; ++c) {
      double s = 0;
      for (std::size_t b = c; b < n3; b += 3) s += h(i, b);
      m = std::max(m, std::abs(s));
    }
  return m;
}

// as dusk_cli task=freq converges the SCFs of finite differences (docs/hessian.md step study)
Options fd_options(bool uhf, const std::string& method, int level) {
  Options o = cosx_options(uhf, method);
  o.cosx_grid_level = level;
  o.convergence.commutator = 1e-9, o.convergence.gradient = 1e-8;
  o.convergence.density_rms = 1e-10, o.convergence.density_max = 1e-9;
  return o;
}

struct FreqCheck {
  double dfreq, asym, tsum, dh;
  std::vector<double> nu;  // the COSX frequencies, cm^-1
};

// COSX frequencies by central differences of its gradient (step h) against the exact-K Hessian at the same geometry
// (analytic for restricted references, else DUSK's own differences of exact-K gradients)
FreqCheck check_freq(const char* name, const Molecule& mol, bool uhf, const std::string& method, int level, double h,
                     const HessianResult* exact = nullptr) {
  const Options o = fd_options(uhf, method, level);
  HessianOptions ho;
  ho.step = h;
  const HessianResult hc = hessian_fd(mol, "def2-svp", o, ho);
  Options ox = o;
  ox.jk = JKMethod::Direct;
  HessianResult own;
  if (!exact) own = uhf ? hessian_fd(mol, "def2-svp", ox, ho) : hessian_analytic(mol, "def2-svp", ox);
  const HessianResult& hx = exact ? *exact : own;
  const Frequencies fc = frequencies(hc.molecule, hc.hessian), fx = frequencies(hx.molecule, hx.hessian);
  const FreqCheck r{max_freq_diff(fc, fx), hc.asymmetry, translation_sum(hc.hessian), max_abs_diff(hc.hessian, hx.hessian),
                    fc.frequencies};
  MESSAGE(std::string(name), " ", method, " level ", level, " step ", h, ": max |nu(COSX) - nu(exact K)| ", r.dfreq,
          " cm^-1, max |H(COSX) - H(exact K)| ", r.dh, ", asymmetry ", r.asym, ", translational sum ", r.tsum);
  return r;
}

}  // namespace

// Tolerances were written before the measurement from the COSX gradient error at level 2 (about 1e-4 hartree/bohr, so a
// Hessian error of 1e-4 .. 1e-3 hartree/bohr^2): 10 cm^-1, asymmetry and translational sum (grid response on: the energy
// is translation invariant) 1e-5. Measured 2026-12-19 (docs/cosx.md "Frequencies"): 0.60 cm^-1, 1.4e-7, 8.1e-8; tightened
// to 2 cm^-1 and 2e-6 (the exact-K differences have the same 1e-7 asymmetry: the SCF convergence floor).
TEST_CASE("cosx: finite-difference frequencies (fit off) agree with exact exchange within the COSX error") {
  const FreqCheck r = check_freq("water", water(), false, "hf", 2, 1e-3);
  CHECK(r.dfreq <= 2);
  CHECK(r.asym <= 2e-6);
  CHECK(r.tsum <= 2e-6);
}

// B3LYP (COSX and XC grid), an unrestricted reference, levels 2 and 3 and the step study (1e-3 .. 1e-2 bohr) of the
// differences. Tolerances written first: level 2 10 cm^-1, level 3 5 cm^-1, asymmetry and translational sum 1e-5 (1e-4
// at 1e-2, whose truncation error is h^2 larger), the step study's spread 2 cm^-1; tightened after the dusk_cli
// measurement at the B3LYP minima of water and NH3 (docs/cosx.md "Frequencies": <= 0.24 cm^-1 at levels 2 and 3 at every
// step, asymmetry 3e-7 / 6e-6 / 2.3e-5 at 1e-3 / 5e-3 / 1e-2, spread 0.17 cm^-1) to 3 and 1.5 cm^-1, 2e-6 / 2e-5 / 1e-4
// and 1 cm^-1 (the B3LYP level-2 to exact-K comparison here includes the XC grid's analytic-vs-FD gap, 0.1 cm^-1).
// CH3 UHF at level 2 then measured 3.8 cm^-1 (max |dH| 2.3e-4, a COSX error as alanine's 3.8 cm^-1 on its lowest
// modes; 0.04 cm^-1 at level 3): its level-2 bound is 6 cm^-1, still below the 10 written first.
TEST_CASE("slow-cosx: finite-difference frequencies, water B3LYP and CH3 UHF at levels 2 and 3, step study") {
  const Molecule w = water();
  Options ox = fd_options(false, "b3lyp", 2);
  ox.jk = JKMethod::Direct;
  const HessianResult hx = hessian_analytic(w, "def2-svp", ox);
  std::vector<std::vector<double>> by_step;
  for (double h : {1e-3, 2e-3, 5e-3, 1e-2}) {
    CAPTURE(h);
    const FreqCheck r = check_freq("water", w, false, "b3lyp", 2, h, &hx);
    const double noise = h > 5e-3 ? 1e-4 : h > 2e-3 ? 2e-5 : 2e-6;
    CHECK(r.dfreq <= 3);
    CHECK(r.asym <= noise);
    CHECK(r.tsum <= noise);
    by_step.push_back(r.nu);
  }
  double spread = 0;
  for (const auto& nu : by_step)
    for (std::size_t k = 0; k < nu.size(); ++k) spread = std::max(spread, std::abs(nu[k] - by_step[0][k]));
  MESSAGE("water B3LYP level 2: largest frequency change over the steps 1e-3 .. 1e-2 bohr ", spread, " cm^-1");
  CHECK(spread <= 1);
  {
    const FreqCheck r = check_freq("water", w, false, "b3lyp", 3, 1e-3, &hx);
    CHECK(r.dfreq <= 1.5);
    CHECK(r.asym <= 2e-6);
  }
  for (int level : {2, 3}) {
    CAPTURE(level);
    const FreqCheck r = check_freq("CH3", methyl(), true, "hf", level, 1e-3);
    CHECK(r.dfreq <= (level == 2 ? 6 : 1.5));
    CHECK(r.asym <= 2e-6);
    CHECK(r.tsum <= 2e-6);
  }
}

TEST_CASE("cosx: opt reaches the exact-K minimum within the COSX error, water HF def2-SVP") {
  const Molecule start = water();
  Options ox = tight();
  Options o = cosx_options(false, "hf");
  o.convergence = Convergence::tight();
  const OptResult ex = optimize(start, "def2-svp", ox), cx = optimize(start, "def2-svp", o);
  REQUIRE(ex.converged);
  REQUIRE(cx.converged);
  auto dist = [](const Molecule& m, int a, int b) {
    const auto &p = m.atoms[a].position, &q = m.atoms[b].position;
    return std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
  };
  const double dr = std::max(std::abs(dist(cx.molecule, 0, 1) - dist(ex.molecule, 0, 1)),
                             std::abs(dist(cx.molecule, 1, 2) - dist(ex.molecule, 1, 2)));
  MESSAGE("COSX - exact K at the minima: E ", cx.energy - ex.energy, ", distances up to ", dr, " bohr; evaluations ",
          cx.evaluations, " (exact K ", ex.evaluations, ")");
  CHECK(std::abs(cx.energy - ex.energy) <= 1e-5);
  CHECK(dr <= 2e-3);
}
