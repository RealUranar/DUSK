// Analytic nuclear gradients (SCF::gradient): against pyscf's analytic gradients (tests/ref/pyscf_gradients.inc,
// written by tools/gen_pyscf_gradient_refs.py), against central finite differences of DUSK's own energy, and the
// translational and rotational invariance. Cases named "gradient: ..." are fast, "slow-gradient: ..." are not.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "dusk/ecp.hpp"
#include "dusk/perturbation.hpp"
#include "integrals/jk_builders.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

struct PyscfRow {
  const char* id;
  std::vector<double> g;  // [atom][xyz], hartree/bohr
};
const std::vector<PyscfRow> kPyscf = {
#include "ref/pyscf_gradients.inc"
#include "ref/pyscf_external_gradients.inc"
};

// the geometries of tools/gen_pyscf_gradient_refs.py (angstrom), distorted so that no component vanishes by symmetry
Molecule water_d() { return make_mol({{8, {0, 0, 0.117790}}, {1, {0.05, 0.755453, -0.471161}}, {1, {0, -0.80, -0.45}}}); }
Molecule h2s_d() { return make_mol({{16, {0, 0, 0.10}}, {1, {0, 0.97, -0.82}}, {1, {0.10, -0.95, -0.85}}}); }
Molecule ch3_d() {
  return make_mol({{6, {0, 0, 0.05}}, {1, {1.079, 0, 0}}, {1, {-0.5395, 0.934441, 0.10}}, {1, {-0.5395, -0.934441, -0.05}}}, 0, 2);
}
Molecule hi_d() { return make_mol({{53, {0, 0, 0}}, {1, {0.10, 0, 1.609}}}); }

// converged far below the default: the error of the gradient is first order in what the SCF leaves
Options gopt(const char* method = "hf", bool uhf = false, int grid = 3) {
  Options o = tight(uhf);
  o.method = method;
  o.grid_level = grid;
  o.convergence = {1e-10, 2e-9, 2e-8, 1e-9, 1e-8};
  return o;
}

struct Job {
  Molecule mol;
  std::string basis;
  Options opt;
  bool ecp = false;
  std::string aux;  // auxiliary basis of density fitting; empty: exact four-index integrals
  bool field = false;                      // electric_field kField about kOrigin
  std::vector<bite::PointCharge> charges;  // point_charges (bohr), added after the field
};
const char* const kAux = "def2-universal-jkfit";
// as in tools/gen_pyscf_external_gradient_refs.py
const std::array<double, 3> kField{0.01, -0.02, 0.015}, kOrigin{0.1, -0.2, 0.3};
const std::vector<bite::PointCharge> kCharges{{0.5, {3.0, 1.0, -2.0}}, {-0.7, {-2.5, 2.0, 2.5}}, {0.3, {1.0, -3.5, 1.5}}};

SCF make(const Job& j) {
  SCF scf(j.mol, load_basis(j.mol, j.basis), j.opt);
  if (j.ecp) scf.set_ecp(load_ecp(j.mol, j.basis));
  if (!j.aux.empty()) scf.set_aux_basis(load_basis(j.mol, j.aux));
  if (j.field) scf.add_perturbation(electric_field(scf, kField, kOrigin));
  if (!j.charges.empty()) scf.add_perturbation(point_charges(scf, j.charges));
  return scf;
}

double energy(const Job& j) {
  SCF scf = make(j);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return r.energy;
}

Matrix gradient(const Job& j, bool grid_response = true) {
  SCF scf = make(j);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return scf.gradient(r, grid_response);
}

// largest |sum over atoms| of a component: zero for a translationally invariant energy
double force_sum(const Matrix& g) {
  double m = 0;
  for (int c = 0; c < 3; ++c) {
    double s = 0;
    for (std::size_t a = 0; a < g.rows; ++a) s += g(a, c);
    m = std::max(m, std::abs(s));
  }
  return m;
}

// largest component of the torque sum_A R_A x g_A: zero for a rotationally invariant energy
double torque(const Molecule& m, const Matrix& g) {
  double t[3] = {0, 0, 0};
  for (std::size_t a = 0; a < g.rows; ++a) {
    const auto& p = m.atoms[a].position;
    t[0] += p[1] * g(a, 2) - p[2] * g(a, 1), t[1] += p[2] * g(a, 0) - p[0] * g(a, 2), t[2] += p[0] * g(a, 1) - p[1] * g(a, 0);
  }
  return std::max({std::abs(t[0]), std::abs(t[1]), std::abs(t[2])});
}

double max_diff(const Matrix& g, const std::vector<double>& ref) {
  REQUIRE(g.a.size() == ref.size());
  double m = 0;
  for (std::size_t i = 0; i < ref.size(); ++i) m = std::max(m, std::abs(g.a[i] - ref[i]));
  return m;
}

const std::vector<double>& pyscf(const std::string& id) {
  for (const auto& r : kPyscf)
    if (id == r.id) return r.g;
  throw std::runtime_error("no pyscf gradient for " + id);
}

// a fixed unit vector in the 3 natom coordinates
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

// dE/dh along v by the five-point central difference (error h^4 E^(5) / 30) and the analytic g . v; returns their difference
double fd_check(const std::string& what, const Job& j, const Matrix& g, unsigned seed, double h = 5e-3) {
  const std::vector<double> v = direction(g.a.size(), seed);
  double E[4];
  const double steps[4] = {h, -h, 2 * h, -2 * h};
  for (int k = 0; k < 4; ++k) {
    Job d = j;
    for (std::size_t a = 0; a < d.mol.atoms.size(); ++a)
      for (int c = 0; c < 3; ++c) d.mol.atoms[a].position[c] += steps[k] * v[3 * a + c];
    E[k] = energy(d);
  }
  const double fd = (8 * (E[0] - E[1]) - (E[2] - E[3])) / (12 * h);
  double an = 0;
  for (std::size_t i = 0; i < v.size(); ++i) an += g.a[i] * v[i];
  MESSAGE(what, ", direction ", seed, ": analytic ", an, " finite difference ", fd, " difference ", an - fd);
  return an - fd;
}

// the molecule turned by the rotation Q (about the axis (1, 2, 3) by 0.7 rad) and shifted
struct Moved {
  Molecule mol;
  double Q[3][3];
};
Moved moved(const Molecule& m) {
  Moved out{m, {}};
  const double n = std::sqrt(14.0), u[3] = {1 / n, 2 / n, 3 / n}, c = std::cos(0.7), s = std::sin(0.7);
  const double K[3][3] = {{0, -u[2], u[1]}, {u[2], 0, -u[0]}, {-u[1], u[0], 0}};
  for (int i = 0; i < 3; ++i)
    for (int k = 0; k < 3; ++k) out.Q[i][k] = (i == k ? c : 0.0) + s * K[i][k] + (1 - c) * u[i] * u[k];
  const double shift[3] = {0.3, -1.1, 0.7};
  for (auto& a : out.mol.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = shift[i] + out.Q[i][0] * p[0] + out.Q[i][1] * p[1] + out.Q[i][2] * p[2];
  }
  return out;
}
// max |g(Q R + t) - Q g(R)|
double covariance_error(const Job& j, const Matrix& g) {
  const Moved mv = moved(j.mol);
  Job jm = j;
  jm.mol = mv.mol;
  const Matrix gm = gradient(jm);
  double m = 0;
  for (std::size_t a = 0; a < g.rows; ++a)
    for (int i = 0; i < 3; ++i)
      m = std::max(m, std::abs(gm(a, i) - (mv.Q[i][0] * g(a, 0) + mv.Q[i][1] * g(a, 1) + mv.Q[i][2] * g(a, 2))));
  return m;
}

// gradient against pyscf, sum of forces and torque; returns the gradient
Matrix check_pyscf(const std::string& id, const Job& j, double tol, double tol_sum, bool grid_response = true) {
  const Matrix g = gradient(j, grid_response);
  const double dev = max_diff(g, pyscf(id)), fs = force_sum(g), tq = torque(j.mol, g);
  MESSAGE(id, ": max |DUSK - pyscf| = ", dev, " Eh/bohr, |sum of forces| = ", fs, ", torque = ", tq);
  CHECK(dev < tol);
  CHECK(fs < tol_sum);
  return g;
}

// A density-fitted gradient: against finite differences of the density-fitted energy (the decisive check, it does not
// depend on another program's fitting conventions), the sum of forces, and pyscf with the same auxiliary basis. With
// `correction` the pyscf comparison is that of (density-fitted - exact) gradients on both sides, in which the error of
// the DFT quadrature cancels. Returns max |fitted - exact| of DUSK.
struct RIDev {
  double fd = 0, pyscf = 0, sum = 0, exact = 0;
};
RIDev check_ri(const std::string& what, const std::string& id, const Job& ri, bool correction = true, bool fd = true) {
  REQUIRE(!ri.aux.empty());
  Job ex = ri;
  ex.aux.clear();
  const bool dft = ri.opt.method != "hf";
  const std::string gr = dft ? "_gr1" : "";
  const Matrix g = gradient(ri);
  RIDev d;
  d.sum = force_sum(g);
  if (fd) d.fd = std::abs(fd_check(what, ri, g, 1));
  const Matrix ge = gradient(ex);
  for (std::size_t i = 0; i < g.a.size(); ++i) d.exact = std::max(d.exact, std::abs(g.a[i] - ge.a[i]));
  if (!id.empty()) {  // an empty id: no pyscf reference
    const std::vector<double>&pr = pyscf(id + "_ri" + gr), &pe = pyscf(id + gr);
    for (std::size_t i = 0; i < g.a.size(); ++i)
      d.pyscf = std::max(d.pyscf, std::abs(correction ? (g.a[i] - ge.a[i]) - (pr[i] - pe[i]) : g.a[i] - pr[i]));
  }
  MESSAGE(what, ": |analytic - finite difference| = ", d.fd, ", max |DUSK - pyscf| ", std::string(correction ? "(fitted - exact) " : ""),
          "= ", d.pyscf, ", max |fitted - exact| = ", d.exact, " Eh/bohr, |sum of forces| = ", d.sum);
  return d;
}

}  // namespace

TEST_CASE("gradient: RI-J (water PBE) against finite differences and pyscf") {
  // grid 1 for the finite difference: with the grid response the gradient is the derivative of the energy on any grid
  const RIDev a = check_ri("water RI-J PBE/def2-SVP, grid 1", "water_svp_pbe", {water_d(), "def2-svp", gopt("pbe", false, 1), false, kAux});
  CHECK(a.fd < 5e-8);
  CHECK(a.pyscf < 2e-7);  // the cancellation of the quadrature error is less complete on grid 1 (measured 7e-9)
  CHECK(a.sum < 1e-8);
  CHECK(a.exact > 1e-7);  // the fitted gradient is not the exact one ...
  CHECK(a.exact < 1e-3);  // ... but close
}

TEST_CASE("slow-gradient: RI-J against pyscf and finite differences (LDA, TPSS, H2S, UKS, ECP, tensor not in core)") {
  struct C {
    const char *what, *id;
    Job j;
  };
  const std::vector<C> cases = {
      {"water RI-J LDA", "water_svp_lda", {water_d(), "def2-svp", gopt("lda", false, 3), false, kAux}},
      {"water RI-J PBE", "water_svp_pbe", {water_d(), "def2-svp", gopt("pbe", false, 3), false, kAux}},
      {"water RI-J TPSS", "water_svp_tpss", {water_d(), "def2-svp", gopt("tpss", false, 3), false, kAux}},
      {"H2S RI-J PBE", "h2s_svp_pbe", {h2s_d(), "def2-svp", gopt("pbe", false, 3), false, kAux}},
      {"CH3 RI-J UKS PBE", "ch3_svp_pbe_uks", {ch3_d(), "def2-svp", gopt("pbe", true, 3), false, kAux}},
      {"HI RI-J PBE with ECP", "hi_svp_pbe", {hi_d(), "def2-svp", gopt("pbe", false, 3), true, kAux}},
  };
  for (const C& c : cases) {
    const RIDev d = check_ri(std::string(c.what) + "/def2-SVP, grid 3", c.id, c.j);
    CHECK(d.fd < 5e-8);
    CHECK(d.pyscf < 2e-8);
    CHECK(d.sum < 1e-8);
    CHECK(d.exact < 1e-3);
  }
  {  // the pyscf gradient itself, on the grid level the size of pyscf's
    const Job j{water_d(), "def2-svp", gopt("pbe", false, 5), false, kAux};
    const double dev = max_diff(gradient(j), pyscf("water_svp_pbe_ri_gr1"));
    MESSAGE("water RI-J PBE/def2-SVP, grid 5: max |DUSK - pyscf| = ", dev);
    CHECK(dev < 3e-6);
  }
  {  // a memory budget the fitted tensor does not fit: J comes from the fitter, the gradient is the same
    Job j{water_d(), "def2-svp", gopt("pbe", false, 2), false, kAux};
    const Matrix g = gradient(j);
    j.opt.memory_mb = 0.2;
    const Matrix gd = gradient(j);
    const double dev = max_diff(gd, g.a);
    MESSAGE("water RI-J PBE: max |gradient, tensor not in core - in core| = ", dev);
    CHECK(dev < 1e-8);
  }
}

TEST_CASE("gradient: RI-JK (water RHF, methyl UHF) against pyscf and finite differences") {
  const Job w{water_d(), "def2-svp", gopt(), false, kAux};
  const RIDev a = check_ri("water RI-JK RHF/def2-SVP", "water_svp_hf", w, false);
  CHECK(a.fd < 5e-8);
  CHECK(a.pyscf < 5e-8);
  CHECK(a.sum < 1e-9);
  CHECK(a.exact > 1e-7);
  CHECK(a.exact < 1e-3);
  CHECK(torque(w.mol, gradient(w)) < 1e-8);
  const RIDev b = check_ri("CH3 RI-JK UHF/def2-SVP", "ch3_svp_uhf", {ch3_d(), "def2-svp", gopt("hf", true), false, kAux}, false, false);
  CHECK(b.pyscf < 5e-8);
  CHECK(b.sum < 1e-9);
}

TEST_CASE("slow-gradient: RI-JK against pyscf and finite differences (TZVP, H2S, UHF, ECP, B3LYP, UKS)") {
  struct C {
    const char *what, *id;
    Job j;
    bool correction;
    double tol;
  };
  const std::vector<C> cases = {
      {"water RI-JK RHF/def2-TZVP", "water_tzvp_hf", {water_d(), "def2-tzvp", gopt(), false, kAux}, false, 2e-8},
      {"H2S RI-JK RHF/def2-SVP", "h2s_svp_hf", {h2s_d(), "def2-svp", gopt(), false, kAux}, false, 2e-8},
      {"CH3 RI-JK UHF/def2-SVP", "ch3_svp_uhf", {ch3_d(), "def2-svp", gopt("hf", true), false, kAux}, false, 2e-8},
      {"HI RI-JK RHF/def2-SVP with ECP", "hi_svp_hf", {hi_d(), "def2-svp", gopt(), true, kAux}, false, 2e-8},
      {"water RI-JK B3LYP/def2-SVP, grid 3", "water_svp_b3lyp", {water_d(), "def2-svp", gopt("b3lyp", false, 3), false, kAux}, true, 2e-8},
      {"CH3 RI-JK UKS B3LYP/def2-SVP, grid 3", "ch3_svp_b3lyp_uks", {ch3_d(), "def2-svp", gopt("b3lyp", true, 3), false, kAux}, true, 2e-8},
  };
  for (const C& c : cases) {
    const RIDev d = check_ri(c.what, c.id, c.j, c.correction);
    CHECK(d.fd < c.tol);
    CHECK(d.pyscf < c.tol);
    CHECK(d.sum < 1e-8);
    CHECK(d.exact < 1e-3);
  }
  const Job w{water_d(), "def2-svp", gopt(), false, kAux};
  const double cov = covariance_error(w, gradient(w));
  MESSAGE("water RI-JK RHF/def2-SVP: max |g(QR + t) - Q g(R)| = ", cov);
  CHECK(cov < 1e-8);
}

TEST_CASE("slow-gradient: range-separated RI-K (wB97X, HSE06) against finite differences and pyscf") {
  // wB97X has full-range and short-range exchange. DUSK fits K(1/r) and K(erfc), pyscf K(1/r) and K(erf): two different
  // approximations of the same exchange, so the programs differ by a fitting error; the finite difference decides
  const RIDev w = check_ri("water RI-JK wB97X/def2-SVP, grid 3", "water_svp_wb97x", {water_d(), "def2-svp", gopt("wb97x", false, 3), false, kAux});
  CHECK(w.fd < 2e-8);
  CHECK(w.pyscf < 1e-5);
  CHECK(w.sum < 1e-8);
  CHECK(w.exact < 1e-3);
  const RIDev u = check_ri("CH3 RI-JK UKS wB97X/def2-SVP, grid 3", "", {ch3_d(), "def2-svp", gopt("wb97x", true, 3), false, kAux});
  CHECK(u.fd < 2e-8);
  CHECK(u.sum < 1e-8);
  CHECK(u.exact < 1e-3);
  // HSE06 has short-range exchange only: pyscf fits it with erfc(omega r)/r in integrals and metric, as DUSK does.
  // No finite-difference check: the HSE06 ENERGY is not smooth enough for one, with exact integrals already (water,
  // analytic - finite difference 3.0e-6, -3.0e-6, 9.0e-6 at steps 0.01, 0.005, 0.0025: sign changes and growth with a
  // smaller step are noise of about 1e-8 Eh in the energy, not an error of the gradient, which agrees with pyscf's)
  for (bool uks : {false, true}) {
    const std::string what = uks ? "CH3 UKS HSE06/def2-SVP" : "water HSE06/def2-SVP";
    const std::string id = uks ? "ch3_svp_hse06_uks" : "water_svp_hse06";
    const Job j{uks ? ch3_d() : water_d(), "def2-svp", gopt("hyb_gga_xc_hse06", uks, 3), false, kAux};
    const RIDev d = check_ri(what + ", grid 3, RI-JK", id, j, true, false);
    CHECK(d.pyscf < 2e-8);
    CHECK(d.sum < 1e-8);
    CHECK(d.exact < 1e-3);
    Job e5 = j, r5 = j;
    e5.aux.clear();
    e5.opt.grid_level = r5.opt.grid_level = 5;
    const double de = max_diff(gradient(e5), pyscf(id + "_gr1")), dr = max_diff(gradient(r5), pyscf(id + "_ri_gr1"));
    MESSAGE(what, ", grid 5: max |DUSK - pyscf| with exact integrals ", de, ", density-fitted ", dr);
    CHECK(de < 1e-6);
    CHECK(dr < 1e-6);
    if (!uks) {
      Job ex = j;
      ex.aux.clear();
      const Matrix ge = gradient(ex);
      const double f1 = fd_check(what + ", exact integrals, h = 0.01", ex, ge, 1, 1e-2), f2 = fd_check(what + ", exact integrals, h = 0.005", ex, ge, 1),
                   f3 = fd_check(what + ", exact integrals, h = 0.0025", ex, ge, 1, 2.5e-3);
      MESSAGE("water HSE06 with exact integrals: analytic - finite difference at h = 0.01, 0.005, 0.0025: ", f1, ", ", f2, ", ", f3);
    }
  }
}

TEST_CASE("gradient: RHF against pyscf (water, H2S with d functions, water def2-TZVP with f)") {
  const Matrix g = check_pyscf("water_svp_hf", {water_d(), "def2-svp", gopt()}, 2e-8, 1e-9);
  CHECK(torque(water_d(), g) < 1e-8);
  check_pyscf("h2s_svp_hf", {h2s_d(), "def2-svp", gopt()}, 2e-8, 1e-9);
  check_pyscf("water_tzvp_hf", {water_d(), "def2-tzvp", gopt()}, 2e-8, 1e-9);
}

TEST_CASE("gradient: RHF against finite differences of the energy, translation and rotation") {
  const Job w{water_d(), "def2-svp", gopt()};
  const Matrix g = gradient(w);
  CHECK(std::abs(fd_check("water RHF/def2-SVP", w, g, 1)) < 5e-8);
  CHECK(std::abs(fd_check("water RHF/def2-SVP", w, g, 2)) < 5e-8);
  const double cov = covariance_error(w, g);
  MESSAGE("water RHF/def2-SVP: max |g(QR + t) - Q g(R)| = ", cov);
  CHECK(cov < 1e-8);
  const Job s{h2s_d(), "def2-svp", gopt()};
  CHECK(std::abs(fd_check("H2S RHF/def2-SVP", s, gradient(s), 1)) < 5e-8);
}

TEST_CASE("gradient: UHF methyl against pyscf and finite differences") {
  const Job j{ch3_d(), "def2-svp", gopt("hf", true)};
  const Matrix g = check_pyscf("ch3_svp_uhf", j, 2e-8, 1e-9);
  CHECK(torque(j.mol, g) < 1e-8);
  CHECK(std::abs(fd_check("CH3 UHF/def2-SVP", j, g, 1)) < 5e-8);
}

TEST_CASE("gradient: ECP (HI, def2-SVP) against pyscf and finite differences") {
  const Job j{hi_d(), "def2-svp", gopt(), true};
  const Matrix g = check_pyscf("hi_svp_hf", j, 1e-7, 1e-8);
  CHECK(std::abs(fd_check("HI RHF/def2-SVP with ECP", j, g, 1)) < 1e-7);
}

TEST_CASE("gradient: DFT against finite differences with the grid response (LDA, GGA)") {
  // with the weight derivatives and moving points the gradient is the derivative of the energy on ANY grid: level 1
  for (const char* m : {"lda", "pbe"}) {
    const Job j{water_d(), "def2-svp", gopt(m, false, 1)};
    const Matrix g = gradient(j);
    CHECK(std::abs(fd_check(std::string("water ") + m + "/def2-SVP, grid 1", j, g, 1)) < 2e-7);
    const double fs = force_sum(g), fs0 = force_sum(gradient(j, false));
    MESSAGE("water ", std::string(m), " grid 1:|sum of forces| with grid response ", fs, ", without ", fs0);
    CHECK(fs < 1e-8);
  }
}

TEST_CASE("gradient: DFT against pyscf (water PBE, grid 4, with and without grid response)") {
  const Job j{water_d(), "def2-svp", gopt("pbe", false, 4)};
  check_pyscf("water_svp_pbe_gr1", j, 5e-6, 1e-8, true);
  check_pyscf("water_svp_pbe_gr0", j, 5e-6, 1e-4, false);
}

TEST_CASE("gradient: unsupported combinations throw") {
  const Molecule mol = water();
  {
    SCF scf(mol, load_basis(mol, "sto-3g"), gopt());
    Result none;
    CHECK_THROWS_AS(scf.gradient(none), std::logic_error);  // no run yet
    Result r = scf.run();
    CHECK_NOTHROW(scf.gradient(r));
    r.converged = false;
    CHECK_THROWS_AS(scf.gradient(r), std::runtime_error);
    r.converged = true;
    scf.options().grid_level = 2;  // an option the model was built for changed
    CHECK_THROWS_AS(scf.gradient(r), std::logic_error);
  }
  {  // density-fitted exchange with a memory budget the fitted tensor does not fit: no error any more (test below)
    Options o = gopt();
    o.memory_mb = 0.01;
    SCF scf(mol, load_basis(mol, "sto-3g"), o);
    scf.set_aux_basis(load_basis(mol, kAux));
    const Result r = scf.run();
    CHECK_NOTHROW(scf.gradient(r));
  }
  {  // a perturbation without a gradient (fields and point charges have one) with a strength; fine again at strength 0
    SCF scf(mol, load_basis(mol, "sto-3g"), gopt());
    Matrix V(7, 7);
    V(0, 0) = 0.01;
    const std::size_t p = scf.add_perturbation(one_electron_perturbation(V));
    const Result r = scf.run();
    CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
    scf.set_strength(p, 0.0);
    const Result r0 = scf.run();
    CHECK_NOTHROW(scf.gradient(r0));
  }
  {  // ROHF
    const Molecule m = methyl();
    Options o = gopt();
    o.reference = Reference::RestrictedOpen;
    SCF scf(m, load_basis(m, "sto-3g"), o);
    const Result r = scf.run();
    CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
    try {
      scf.gradient(r);
    } catch (const std::invalid_argument& e) {
      CHECK(std::string(e.what()).find("ROHF") != std::string::npos);
    }
  }
  {  // a host J/K builder: its integrals are not the ones the gradient differentiates
    Options o = gopt();
    o.jk = JKMethod::Direct;
    const bite::Basis basis = load_basis(mol, "sto-3g");
    std::shared_ptr<JKBuilder> jk = make_jk(basis, nullptr, o);
    SCF scf(mol, basis, o);
    scf.set_jk_builder([jk](const Matrix* D, int nd, Matrix* J, Matrix* K) {
      std::vector<Matrix> d(D, D + nd), j, k;
      jk->build(d, &j, K ? &k : nullptr);
      for (int s = 0; s < nd; ++s) {
        J[s] = j[s];
        if (K) K[s] = k[s];
      }
    });
    const Result r = scf.run();
    REQUIRE(r.converged);
    CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
  }
  for (const char* method : {"wb97x-v", "scan-l"}) {  // VV10, laplacian: terms the XC gradient does not have
    SCF scf(mol, load_basis(mol, "sto-3g"), gopt(method));
    const Result r = scf.run();
    REQUIRE(r.converged);
    CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
  }
  {  // a Result of another calculation
    SCF a(mol, load_basis(mol, "sto-3g"), gopt()), b(mol, load_basis(mol, "def2-svp"), gopt());
    const Result ra = a.run();
    b.run();
    CHECK_THROWS_AS(b.gradient(ra), std::invalid_argument);
  }
}

TEST_CASE("gradient: the run stamp accepts the last run's Result only") {
  auto refused_for_stamp = [](SCF& scf, const Result& r) {
    try {
      scf.gradient(r);
    } catch (const std::invalid_argument& e) {
      return std::string(e.what()).find("run stamp") != std::string::npos;
    }
    return false;
  };
  const Molecule m1 = water(), m2 = water_d();
  SCF a(m1, load_basis(m1, "sto-3g"), gopt()), b(m2, load_basis(m2, "sto-3g"), gopt());
  const Result r1 = a.run(), r2 = a.run();
  const Result rb = b.run();
  REQUIRE(r2.converged);
  REQUIRE(rb.converged);
  CHECK(r1.run_stamp != 0);
  CHECK(r2.run_stamp != r1.run_stamp);
  CHECK(rb.run_stamp != r2.run_stamp);
  {  // the normal path: the last Result, and a copy of it, give the gradient of that run
    const Result copy = r2;
    const Matrix g = a.gradient(r2), gc = a.gradient(copy);
    CHECK(max_diff(g, gc.a) == 0.0);
    CHECK(std::abs(g(0, 2)) > 1e-3);
  }
  // another geometry with the same basis size, electron count and reference: the dimension checks alone pass it
  REQUIRE(rb.wfn.nbf == r2.wfn.nbf);
  CHECK(refused_for_stamp(a, rb));
  CHECK(refused_for_stamp(b, r2));
  CHECK(refused_for_stamp(a, r1));  // an earlier run() of the same object
  Result handmade = r2;
  handmade.run_stamp = 0;
  CHECK(refused_for_stamp(a, handmade));
  {  // a run() that throws leaves no acceptable Result, not even the one before it
    a.options().diis_size = 0;
    CHECK_THROWS_AS(a.run(), std::invalid_argument);
    a.options().diis_size = gopt().diis_size;
    CHECK(refused_for_stamp(a, r2));
    const Result r3 = a.run();
    CHECK_NOTHROW(a.gradient(r3));
  }
  {  // a perturbation added or its strength changed after run(): the Result is no longer the energy of this object
    SCF scf(m1, load_basis(m1, "sto-3g"), gopt());
    const std::size_t p = scf.add_perturbation(electric_field(scf, {0.0, 0.0, 0.01}), 0.0);
    const Result r = scf.run();
    CHECK_NOTHROW(scf.gradient(r));
    scf.set_strength(p, 0.5);
    CHECK_THROWS_AS(scf.gradient(r), std::logic_error);
    scf.set_strength(p, 0.0);
    CHECK_NOTHROW(scf.gradient(r));
    scf.add_perturbation(electric_field(scf, {0.01, 0.0, 0.0}), 0.0);
    CHECK_THROWS_AS(scf.gradient(r), std::logic_error);
  }
  {  // SCF::source_gradient refuses the same: an earlier Result, a changed strength or term, an ECP set after run()
    SCF scf(m1, load_basis(m1, "sto-3g"), gopt());
    const std::size_t q = scf.add_perturbation(point_charges(scf, kCharges));
    const Result r0 = scf.run(), r = scf.run();
    REQUIRE(r.converged);
    CHECK_NOTHROW(scf.source_gradient(r, q));
    CHECK_THROWS_AS(scf.source_gradient(r0, q), std::invalid_argument);
    scf.set_strength(q, 0.5);
    CHECK_THROWS_AS(scf.source_gradient(r, q), std::logic_error);
    scf.set_strength(q, 1.0);
    CHECK_NOTHROW(scf.source_gradient(r, q));
    const std::size_t f = scf.add_perturbation(electric_field(scf, {0.0, 0.0, 0.01}), 0.0);
    CHECK_THROWS_AS(scf.source_gradient(r, q), std::logic_error);
    const Result r2 = scf.run();
    CHECK_NOTHROW(scf.source_gradient(r2, q));
  }
  {  // set_ecp after run() rebuilds H and z_eff (here the same ECP again): the Result no longer belongs to this object
    const Molecule hi = hi_d();
    SCF scf(hi, load_basis(hi, "def2-svp"), gopt());
    scf.set_ecp(load_ecp(hi, "def2-svp"));
    const std::size_t q = scf.add_perturbation(point_charges(scf, kCharges));
    const Result r = scf.run();
    REQUIRE(r.converged);
    CHECK_NOTHROW(scf.source_gradient(r, q));
    scf.set_ecp(load_ecp(hi, "def2-svp"));
    CHECK_THROWS_AS(scf.source_gradient(r, q), std::invalid_argument);
    CHECK_THROWS_AS(scf.gradient(r), std::logic_error);
  }
  {  // a run that did not converge has no source gradient
    SCF scf(m1, load_basis(m1, "sto-3g"), gopt());
    const std::size_t q = scf.add_perturbation(point_charges(scf, kCharges));
    scf.options().max_iterations = 1;
    const Result r = scf.run();
    REQUIRE(!r.converged);
    CHECK_THROWS_AS(scf.source_gradient(r, q), std::runtime_error);
  }
}

TEST_CASE("slow-gradient: DFT against pyscf on fine grids (LDA, PBE, B3LYP, wB97X, TPSS, H2S, UKS, ECP)") {
  struct C {
    const char* id;
    Job j;
  };
  const std::vector<C> cases = {
      {"water_svp_lda", {water_d(), "def2-svp", gopt("lda", false, 5)}},
      {"water_svp_pbe", {water_d(), "def2-svp", gopt("pbe", false, 5)}},
      {"water_svp_b3lyp", {water_d(), "def2-svp", gopt("b3lyp", false, 5)}},
      {"water_svp_wb97x", {water_d(), "def2-svp", gopt("wb97x", false, 5)}},
      {"water_svp_tpss", {water_d(), "def2-svp", gopt("tpss", false, 5)}},
      {"h2s_svp_pbe", {h2s_d(), "def2-svp", gopt("pbe", false, 5)}},
      {"ch3_svp_pbe_uks", {ch3_d(), "def2-svp", gopt("pbe", true, 5)}},
      {"ch3_svp_b3lyp_uks", {ch3_d(), "def2-svp", gopt("b3lyp", true, 5)}},
      {"hi_svp_pbe", {hi_d(), "def2-svp", gopt("pbe", false, 5), true}},
  };
  for (const C& c : cases) {
    check_pyscf(std::string(c.id) + "_gr1", c.j, 3e-6, 1e-8, true);
    check_pyscf(std::string(c.id) + "_gr0", c.j, 3e-6, 1e-4, false);
  }
}

TEST_CASE("slow-gradient: DFT against finite differences (hybrids, range separation, meta-GGA, UKS, ECP)") {
  struct C {
    const char* what;
    Job j;
  };
  const std::vector<C> cases = {
      {"water B3LYP", {water_d(), "def2-svp", gopt("b3lyp", false, 2)}},
      {"water wB97X", {water_d(), "def2-svp", gopt("wb97x", false, 2)}},
      {"water TPSS", {water_d(), "def2-svp", gopt("tpss", false, 2)}},
      {"water r2SCAN", {water_d(), "def2-svp", gopt("r2scan", false, 2)}},
      {"H2S PBE", {h2s_d(), "def2-svp", gopt("pbe", false, 2)}},
      {"CH3 UKS LDA", {ch3_d(), "def2-svp", gopt("lda", true, 2)}},
      {"CH3 UKS PBE", {ch3_d(), "def2-svp", gopt("pbe", true, 2)}},
      {"CH3 UKS B3LYP", {ch3_d(), "def2-svp", gopt("b3lyp", true, 2)}},
      {"CH3 UKS TPSS", {ch3_d(), "def2-svp", gopt("tpss", true, 2)}},
      {"HI PBE with ECP", {hi_d(), "def2-svp", gopt("pbe", false, 2), true}},
  };
  for (const C& c : cases) {
    const Matrix g = gradient(c.j);
    CHECK(std::abs(fd_check(std::string(c.what) + "/def2-SVP, grid 2", c.j, g, 1)) < 3e-7);
    const double fs = force_sum(g);
    MESSAGE(std::string(c.what), ": |sum of forces| with grid response ", fs);
    CHECK(fs < 1e-8);
  }
}

TEST_CASE("slow-gradient: DFT translational residual and rotation, with and without the grid response") {
  for (int level = 1; level <= 5; ++level) {
    const Job j{water_d(), "def2-svp", gopt("pbe", false, level)};
    const Matrix g1 = gradient(j, true), g0 = gradient(j, false);
    double d = 0;
    for (std::size_t i = 0; i < g1.a.size(); ++i) d = std::max(d, std::abs(g1.a[i] - g0.a[i]));
    const double cov = covariance_error(j, g1);
    MESSAGE("water PBE/def2-SVP grid ", level, ": |sum of forces| with grid response ", force_sum(g1), ", without ", force_sum(g0),
            "; max |difference| ", d, "; torque with ", torque(j.mol, g1), "; max |g(QR + t) - Q g(R)| ", cov);
    CHECK(force_sum(g1) < 1e-8);
    // the Lebedev spheres do not turn with the molecule: the energy is rotationally invariant to the grid error only
    CHECK(cov < (level >= 3 ? 2e-5 : 5e-4));
  }
}

TEST_CASE("slow-gradient: wB97X and TPSS against pyscf on a matched and on a converged pyscf grid") {
  // the deviations from pyscf on its (150, 974) grid (1e-6 wB97X, 4e-7 TPSS) are grid errors (docs/user-guide.md,
  // section 12): on pyscf's (200, 1454) grid, the size of DUSK's level 5, the two programs agree to 6e-10 Eh/bohr;
  // against pyscf on (400, 5810) points per atom both carry the error of that grid (3e-7 wB97X, 8e-8 TPSS)
  for (const char* m : {"wb97x", "tpss"})
    for (int level = 3; level <= 5; ++level) {
      const Job j{water_d(), "def2-svp", gopt(m, false, level)};
      SCF scf = make(j);
      const Result r = scf.run();
      REQUIRE(r.converged);
      const std::string id = std::string("water_svp_") + m + "_g400x5810_gr";
      for (int gr = 1; gr >= 0; --gr) {
        const Matrix g = scf.gradient(r, gr == 1);
        char buf[64];
        std::string row;
        for (double x : g.a) std::snprintf(buf, sizeof buf, " %.12f", x), row += buf;
        std::snprintf(buf, sizeof buf, "%.10f", r.energy);
        const double dev = max_diff(g, pyscf(id + std::to_string(gr)));
        MESSAGE(std::string(m), " grid ", level, " grid_response ", gr, ": E = ", std::string(buf), ", max |DUSK - pyscf| = ", dev,
                ", g =", row);
        if (level == 5) {
          const double same = max_diff(g, pyscf(std::string("water_svp_") + m + "_g200x1454_gr" + std::to_string(gr)));
          MESSAGE(std::string(m), " grid 5 grid_response ", gr, ": max |DUSK - pyscf (200, 1454)| = ", same);
          CHECK(same < 5e-9);
          CHECK(dev < 5e-7);
        }
      }
    }
}

TEST_CASE("slow-gradient: UHF and RHF finite differences, more directions and molecules") {
  const Job w{water_d(), "def2-tzvp", gopt()};
  CHECK(std::abs(fd_check("water RHF/def2-TZVP", w, gradient(w), 3)) < 5e-8);
  const Job c{ch3_d(), "def2-svp", gopt("hf", true)};
  const Matrix g = gradient(c);
  CHECK(std::abs(fd_check("CH3 UHF/def2-SVP", c, g, 2)) < 5e-8);
  CHECK(covariance_error(c, g) < 1e-8);
}

// RI-JK with a memory_mb the fitted tensor does not fit (water def2-SVP, 0.01 MB: one column of Z per pass). Tolerances
// fixed before the run. spill Always: B on disk, K stays RI-K (jk test "many passes stay RI"), and the gradient streams B
// (RIBuilder::fitted_pairs): equal to the in-core one within 1e-9. spill Never: K comes from the exact builder (jk test
// "more than two passes gives the exact K"), so the gradient takes the four-index exchange gradient: against the finite
// difference of that energy within 5e-8 (the RI-JK tolerance above).
TEST_CASE("gradient: RI-JK with the fitted tensor not in memory: B on disk, or the exact K, each with its own gradient") {
  const Job core{water_d(), "def2-svp", gopt(), false, kAux};
  const Matrix g0 = gradient(core);
  Job disk = core;
  disk.opt.memory_mb = 0.01;
  disk.opt.spill = Spill::Always;
  const Matrix g1 = gradient(disk);
  double dev = 0;
  for (std::size_t k = 0; k < g0.a.size(); ++k) dev = std::max(dev, std::abs(g0.a[k] - g1.a[k]));
  MESSAGE("RI-JK gradient, B in core - B on disk: ", dev);
  CHECK(dev < 1e-9);
  Job exact = disk;
  exact.opt.spill = Spill::Never;
  const Matrix g2 = gradient(exact);
  CHECK(std::abs(fd_check("RI-J + exact K (B not in memory)", exact, g2, 3)) < 5e-8);
  double dk = 0;
  for (std::size_t k = 0; k < g0.a.size(); ++k) dk = std::max(dk, std::abs(g0.a[k] - g2.a[k]));
  CHECK(dk > 1e-7);  // a different energy than RI-K: the exact-K route was really taken
}

// ---- external electric field and point charges (SCF::gradient, SCF::source_gradient) ----
// pyscf: tests/ref/pyscf_external_gradients.inc (tools/gen_pyscf_external_gradient_refs.py, qmmm.mm_charge and a field
// through hcore and the gradient hooks; each row agrees with pyscf's own finite differences to 2e-10). Tolerances fixed
// before the runs: 1e-7 Eh/bohr against pyscf and against the five-point finite differences of DUSK's energy (in the
// atoms, and in the charge positions for the charge gradient); 1e-8 for the total translational invariance
// sum_A dE/dR_A + sum_k dE/dC_k = 0, which holds for these neutral molecules with grid response (a field adds -Q F to
// the sum for a molecule of charge Q, since it acts on the molecule and not on the point charges).
namespace {

struct ExtGrad {
  Matrix g, gq;  // atoms; point charges (empty without)
};
ExtGrad ext_gradient(const Job& j) {
  SCF scf = make(j);
  const Result r = scf.run();
  REQUIRE(r.converged);
  ExtGrad e{scf.gradient(r), Matrix()};
  if (!j.charges.empty()) e.gq = scf.source_gradient(r, j.field ? 1 : 0);
  return e;
}

// dE/dh along v in the point-charge positions (atoms fixed), as fd_check; returns analytic - finite difference
double fd_charges(const std::string& what, const Job& j, const Matrix& gq, unsigned seed, double h = 5e-3) {
  const std::vector<double> v = direction(gq.a.size(), seed);
  double E[4];
  const double steps[4] = {h, -h, 2 * h, -2 * h};
  for (int k = 0; k < 4; ++k) {
    Job d = j;
    for (std::size_t q = 0; q < d.charges.size(); ++q)
      for (int c = 0; c < 3; ++c) d.charges[q].position[c] += steps[k] * v[3 * q + c];
    E[k] = energy(d);
  }
  const double fd = (8 * (E[0] - E[1]) - (E[2] - E[3])) / (12 * h);
  double an = 0;
  for (std::size_t i = 0; i < v.size(); ++i) an += gq.a[i] * v[i];
  MESSAGE(what, " (charge positions), direction ", seed, ": analytic ", an, " finite difference ", fd, " difference ", an - fd);
  return an - fd;
}

// every check of one job; id empty: no pyscf reference
void check_external(const std::string& what, const std::string& id, const Job& j) {
  const ExtGrad e = ext_gradient(j);
  CHECK(std::abs(fd_check(what, j, e.g, 1)) < 1e-7);
  double sum = 0;
  for (int c = 0; c < 3; ++c) {
    double s = 0;
    for (std::size_t a = 0; a < e.g.rows; ++a) s += e.g(a, c);
    for (std::size_t k = 0; k < e.gq.rows; ++k) s += e.gq(k, c);
    sum = std::max(sum, std::abs(s));
  }
  MESSAGE(what, ": |sum over atoms and charges| = ", sum);
  CHECK(sum < 1e-8);
  if (!j.charges.empty()) {
    REQUIRE(e.gq.rows == j.charges.size());
    CHECK(std::abs(fd_charges(what, j, e.gq, 2)) < 1e-7);
  }
  if (id.empty()) return;
  const double dev = max_diff(e.g, pyscf(id));
  MESSAGE(what, ": max |DUSK - pyscf| = ", dev, " Eh/bohr");
  CHECK(dev < 1e-7);
  if (!j.charges.empty()) {
    const double dq = max_diff(e.gq, pyscf(id + "_mm"));
    MESSAGE(what, ": point charges, max |DUSK - pyscf| = ", dq, " Eh/bohr");
    CHECK(dq < 1e-7);
  }
}

}  // namespace

TEST_CASE("gradient: electric field and point charges, water RHF, against pyscf and finite differences") {
  Job f{water_d(), "def2-svp", gopt()};
  f.field = true;
  check_external("water RHF, field", "water_svp_hf_field", f);
  Job q{water_d(), "def2-svp", gopt()};
  q.charges = kCharges;
  check_external("water RHF, point charges", "water_svp_hf_pc", q);
}

TEST_CASE("gradient: field and point charges together, CH3 UHF and HI with ECP, against pyscf and finite differences") {
  Job u{ch3_d(), "def2-svp", gopt("hf", true)};
  u.field = true, u.charges = kCharges;
  check_external("CH3 UHF, field and point charges", "ch3_svp_uhf_field_pc", u);
  Job e{hi_d(), "def2-svp", gopt(), true};
  e.field = true, e.charges = kCharges;
  check_external("HI RHF with ECP, field and point charges", "hi_svp_hf_field_pc", e);
}

TEST_CASE("gradient: perturbation strengths scale both gradients (CH3 UHF, against the pyscf rows of strength 1)") {
  // field 100 F at strength 0.01 and charges 2q at strength 0.5 are the same energy as the reference job
  Job j{ch3_d(), "def2-svp", gopt("hf", true)};
  SCF scf = make(j);
  std::array<double, 3> f100;
  for (int c = 0; c < 3; ++c) f100[c] = 100 * kField[c];
  std::vector<bite::PointCharge> q2 = kCharges;
  for (auto& q : q2) q.charge *= 2;
  scf.add_perturbation(electric_field(scf, f100, kOrigin), 0.01);
  const std::size_t iq = scf.add_perturbation(point_charges(scf, q2), 0.5);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const double dev = max_diff(scf.gradient(r), pyscf("ch3_svp_uhf_field_pc"));
  const double dq = max_diff(scf.source_gradient(r, iq), pyscf("ch3_svp_uhf_field_pc_mm"));
  MESSAGE("strengths 0.01 and 0.5: max |DUSK - pyscf| atoms ", dev, ", charges ", dq, " Eh/bohr");
  CHECK(dev < 1e-7);
  CHECK(dq < 1e-7);
}

TEST_CASE("gradient: field and point charges with DFT (grid response), water PBE, against finite differences") {
  Job d{water_d(), "def2-svp", gopt("pbe", false, 1)};
  d.field = true, d.charges = kCharges;
  check_external("water pbe grid 1, field and point charges", "", d);
}

// the terms do not depend on the XC code: the hybrid and the ECP case only add run time to the fast set
TEST_CASE("slow-gradient: field and point charges with DFT (B3LYP, PBE with ECP), against finite differences") {
  Job d{water_d(), "def2-svp", gopt("b3lyp", false, 1)};
  d.field = true, d.charges = kCharges;
  check_external("water b3lyp grid 1, field and point charges", "", d);
  Job ecp{hi_d(), "def2-svp", gopt("pbe", false, 1), true};
  ecp.field = true, ecp.charges = kCharges;
  check_external("HI PBE with ECP, field and point charges", "", ecp);
}

TEST_CASE("gradient: field and point charges with density fitting (RI-JK RHF, RI-J UKS), against finite differences") {
  Job ri{water_d(), "def2-svp", gopt(), false, kAux};  // RI-J and RI-K
  ri.field = true, ri.charges = kCharges;
  check_external("water RHF RI-JK, field and point charges", "", ri);
  Job uks{ch3_d(), "def2-svp", gopt("pbe", true, 1), false, kAux};  // RI-J, UKS
  uks.field = true, uks.charges = kCharges;
  check_external("CH3 UKS PBE RI-J, field and point charges", "", uks);
}
