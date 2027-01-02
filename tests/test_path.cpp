// Reaction paths (dusk/path.hpp): the model against the function it learned, model surfaces with known saddles, HF reactions.
#include "doctest.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <random>
#include <stdexcept>
#include <vector>

#include "common.hpp"
#include "dusk/hessian.hpp"
#include "dusk/path.hpp"
#include "dusk/scan.hpp"
#include "core/linalg.hpp"
#include "opt/internals.hpp"
#include "opt/surrogate.hpp"

namespace {

dusk::Molecule molecule(const std::vector<int>& Z, const std::vector<double>& angstrom, int charge = 0) {
  dusk::Molecule m;
  m.charge = charge;
  const double b = bite::bohr_per_angstrom;
  for (std::size_t i = 0; i < Z.size(); ++i) m.atoms.push_back({Z[i], {b * angstrom[3 * i], b * angstrom[3 * i + 1], b * angstrom[3 * i + 2]}});
  return m;
}
std::vector<double> coords(const dusk::Molecule& m) {
  std::vector<double> x;
  for (const auto& a : m.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
  return x;
}
dusk::Options tight(const char* method) {
  dusk::Options o;
  o.method = method, o.convergence = dusk::Convergence::tight();
  return o;
}
int negative(const dusk::Molecule& m, const dusk::Matrix& H) {
  int n = 0;
  for (double f : dusk::frequencies(m, H).frequencies) n += f < -50;
  return n;
}

}  // namespace

TEST_CASE("path: the model reproduces its data, its gradient is the derivative, it is invariant and knows its error") {
  // Morse bonds between all pairs of four atoms
  const std::vector<int> Z = {6, 8, 1, 1};
  const auto f = [](const std::vector<double>& x, std::vector<double>& g) {
    double E = 0;
    g.assign(x.size(), 0.0);
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < i; ++j) {
        double u[3], r = 0;
        for (int k = 0; k < 3; ++k) u[k] = x[3 * i + k] - x[3 * j + k], r += u[k] * u[k];
        r = std::sqrt(r);
        const double e = std::exp(-0.8 * (r - 2.5));
        E += 0.1 * (e * e - 2 * e);
        for (int k = 0; k < 3; ++k) {
          const double d = 0.1 * -1.6 * (e * e - e) * u[k] / r;
          g[3 * i + k] += d, g[3 * j + k] -= d;
        }
      }
    return E;
  };
  std::mt19937 rng(3);
  const auto random = [&](double w) {
    std::vector<double> x = {0, 0, 0, 0, 0, 2.3, 0, 1.8, -1.1, 0.2, -1.8, -1.1};
    for (double& v : x) v += w * (rng() / 4294967296.0 - 0.5);
    return x;
  };
  dusk::opt::Surrogate s(Z);
  std::vector<double> g;
  for (int k = 0; k < 14; ++k) {
    const auto x = random(0.8);
    const double E = f(x, g);
    s.add(x, E, g);
  }
  s.fit();
  double sd = 0, worst = 0;
  std::vector<double> gm;
  for (std::size_t k = 0; k < s.size(); ++k) {
    CHECK(std::abs(s.energy(s.point(k), &gm, &sd) - f(s.point(k), g)) < 1e-5);
    CHECK(sd < 1e-4);
    for (std::size_t i = 0; i < g.size(); ++i) CHECK(std::abs(g[i] - gm[i]) < 1e-3);
  }
  for (int k = 0; k < 20; ++k) {
    const auto x = random(0.7);
    const double E = s.energy(x, &gm, &sd);
    worst = std::max(worst, std::abs(E - f(x, g)));
    CHECK(std::abs(E - f(x, g)) < 5 * sd + 1e-5);
    for (std::size_t i = 0; i < x.size(); ++i) {
      auto p = x, m = x;
      p[i] += 1e-4, m[i] -= 1e-4;
      CHECK(std::abs((s.energy(p) - s.energy(m)) / 2e-4 - gm[i]) < 1e-6);
    }
    std::vector<double> y(x);  // turned about z and moved
    for (std::size_t i = 0; i < 4; ++i) y[3 * i] = 0.6 * x[3 * i] - 0.8 * x[3 * i + 1] + 5, y[3 * i + 1] = 0.8 * x[3 * i] + 0.6 * x[3 * i + 1];
    CHECK(std::abs(s.energy(y) - E) < 1e-10);
    CHECK(s.difference(x, y) < 1e-12);
    const auto z = dusk::opt::superimpose(x, y);
    for (std::size_t i = 0; i < x.size(); ++i) CHECK(std::abs(z[i] - x[i]) < 1e-10);
  }
  MESSAGE("model of 14 points: largest error at 20 others ", worst, " hartree");
  CHECK(worst < 5e-3);
  double far = 0;
  s.energy(random(6.0), nullptr, &far);
  CHECK(far > 10 * sd);
}

TEST_CASE("path: options and structures are checked, exceptions of the energy come through") {
  const dusk::Molecule a = molecule({7, 1, 1, 1}, {0, 0, 0.1, 0, 0.94, -0.27, 0.81, -0.47, -0.27, -0.81, -0.47, -0.27});
  dusk::Molecule b = a;
  const auto zero = [](const dusk::Molecule& m) { return dusk::EnergyGradient{0.0, dusk::Matrix(m.atoms.size(), 3)}; };
  dusk::PathOptions po;
  po.workers = 0;
  CHECK_THROWS_AS(dusk::find_path(a, b, zero, po), std::invalid_argument);
  po = {};
  po.images = 2;
  CHECK_THROWS_AS(dusk::find_path(a, b, zero, po), std::invalid_argument);
  std::swap(b.atoms[0], b.atoms[1]);
  CHECK_THROWS_AS(dusk::find_path(a, b, zero), std::invalid_argument);
  CHECK_THROWS_AS(dusk::find_path(a, a, dusk::EnergyGradientFunction()), std::invalid_argument);
  po = {};
  po.workers = 2;
  CHECK_THROWS_AS(dusk::find_path(a, a, [](const dusk::Molecule&) -> dusk::EnergyGradient { throw std::length_error("x"); }, po), std::length_error);
  const dusk::PathResult same = dusk::find_path(a, a, "sto-3g", tight("hf"));
  CHECK_FALSE(same.connected);
  CHECK(same.message == "both structures are the same minimum");
}

TEST_CASE("path: inversion of ammonia goes through the planar structure, the same with one and four workers") {
  const std::vector<int> Z = {7, 1, 1, 1};
  const dusk::Molecule a = molecule(Z, {0, 0, 0.1, 0, 0.94, -0.27, 0.81, -0.47, -0.27, -0.81, -0.47, -0.27}),
                       b = molecule(Z, {0, 0, -0.1, 0, 0.94, 0.27, 0.81, -0.47, 0.27, -0.81, -0.47, 0.27});
  double barrier[2];
  for (int k = 0; k < 2; ++k) {
    dusk::PathOptions po;
    po.workers = k ? 4 : 1;
    const dusk::PathResult r = dusk::find_path(a, b, "def2-svp", tight("hf"), po);
    MESSAGE(po.workers, " workers: ", r.evaluations, " evaluations in ", r.rounds, " rounds, barrier ", r.barrier * 627.5095, " kcal/mol; ", r.message);
    REQUIRE(r.connected);
    REQUIRE(r.route.size() == 1);
    REQUIRE(r.route[0].saddle >= 0);
    const dusk::PathSaddle& s = r.saddles[(std::size_t)r.route[0].saddle];
    CHECK(s.curvature < 0);
    const auto x = coords(s.molecule);  // planar: the volume N-H-H-H vanishes
    double v[3][3];
    for (int i = 0; i < 3; ++i)
      for (int c = 0; c < 3; ++c) v[i][c] = x[3 * i + 3 + c] - x[c];
    CHECK(std::abs(v[0][0] * (v[1][1] * v[2][2] - v[1][2] * v[2][1]) - v[0][1] * (v[1][0] * v[2][2] - v[1][2] * v[2][0]) +
                   v[0][2] * (v[1][0] * v[2][1] - v[1][1] * v[2][0])) < 0.05);
    barrier[k] = r.barrier;
    CHECK(r.images.size() > 8);
    CHECK(r.images.front().energy == doctest::Approx(r.minima[0].energy).epsilon(1e-7));
    CHECK(r.images.back().energy == doctest::Approx(r.minima[1].energy).epsilon(1e-7));
    for (std::size_t i = 1; i < r.images.size(); ++i) CHECK(r.images[i].s > r.images[i - 1].s);
  }
  CHECK(std::abs(barrier[0] - barrier[1]) < 1e-5);
}

TEST_CASE("path: HCN to HNC, a bond is broken; one imaginary frequency") {
  const std::vector<int> Z = {6, 7, 1};
  dusk::PathOptions po;
  po.workers = 4;
  std::vector<std::string> lines;
  po.log = [&](const std::string& line) { lines.push_back(line); };
  const dusk::PathResult r = dusk::find_path(molecule(Z, {0, 0, 0, 0, 0, 1.15, 0, 0.05, -1.07}), molecule(Z, {0, 0, 0, 0, 0, 1.17, 0, 0.05, 2.16}), "def2-svp", tight("hf"), po);
  CHECK(std::any_of(lines.begin(), lines.end(), [](const std::string& l) { return l.find("transition state 0, E ") != std::string::npos; }));
  CHECK(std::all_of(lines.begin(), lines.end(), [](const std::string& l) { return !l.empty() && l.back() == '\n'; }));
  MESSAGE(r.evaluations, " evaluations in ", r.rounds, " rounds, barrier ", r.barrier * 627.5095, " kcal/mol; ", r.message);
  REQUIRE(r.connected);
  REQUIRE(r.route.size() == 1);
  REQUIRE(r.route[0].saddle >= 0);
  const dusk::Molecule& ts = r.saddles[(std::size_t)r.route[0].saddle].molecule;
  CHECK(negative(ts, dusk::hessian_fd(ts, "def2-svp", tight("hf")).hessian) == 1);
  CHECK(r.barrier * 627.5095 > 40);
  CHECK(r.barrier * 627.5095 < 60);
}

TEST_CASE("scan: a bond, an angle and a dihedral take their values and move one side of the molecule") {
  // hydrogen peroxide, twisted
  const std::vector<int> Z = {1, 8, 8, 1};
  const std::vector<double> x = {1.7, 0.6, 0.3, 0, 0, 0, 0, 0, 2.7, -0.4, 1.7, 3.2};
  for (const std::vector<int>& atoms : {std::vector<int>{1, 2}, {0, 1, 2}, {0, 1, 2, 3}})
    for (const double d : {-0.4, 0.3, 1.0}) {
      const dusk::opt::Ic ic = dusk::opt::coordinate(atoms, x);
      const double v = dusk::opt::ic_value(ic, x) + d;
      const auto y = dusk::opt::with_value(ic, v, Z, x);
      CHECK(std::abs(dusk::opt::ic_difference(ic, dusk::opt::ic_value(ic, y), v)) < 1e-10);
      for (const std::vector<int>& other : {std::vector<int>{0, 1}, {2, 3}, {1, 2}, {0, 1, 2}, {1, 2, 3}, {0, 1, 2, 3}}) {
        if (other == atoms) continue;
        const dusk::opt::Ic o = dusk::opt::coordinate(other, x);
        CHECK(std::abs(dusk::opt::ic_difference(o, dusk::opt::ic_value(o, y), dusk::opt::ic_value(o, x))) < 1e-10);
      }
    }
  // a ring has no side to move: cyclopropane's carbons
  const std::vector<double> ring = {0, 1.6, 0, 1.4, -0.8, 0, -1.4, -0.8, 0};
  const dusk::opt::Ic cc = dusk::opt::coordinate({0, 1}, ring);
  CHECK(std::abs(dusk::opt::ic_value(cc, dusk::opt::with_value(cc, 3.0, {6, 6, 6}, ring)) - 3.0) < 1e-10);
  CHECK_THROWS_AS(dusk::opt::coordinate({0}, x), std::invalid_argument);
  CHECK_THROWS_AS(dusk::opt::coordinate({0, 0}, x), std::invalid_argument);
  CHECK_THROWS_AS(dusk::opt::coordinate({0, 4}, x), std::invalid_argument);
  CHECK_THROWS_AS(dusk::opt::coordinate({0, 1, 2}, {0, 0, 0, 0, 0, 2, 0, 0, 4}), std::invalid_argument);
}

TEST_CASE("scan: without relaxation one side turns as a whole, an inversion keeps its bond lengths, force is the derivative") {
  using namespace dusk;
  int calls = 0;
  const auto energy = [&](const Molecule& m) {  // springs between all atoms: any smooth function
    EnergyGradient e{0, Matrix(m.atoms.size(), 3)};
    ++calls;
    for (std::size_t i = 0; i < m.atoms.size(); ++i)
      for (std::size_t j = 0; j < i; ++j) {
        double d[3], r2 = 0;
        for (int c = 0; c < 3; ++c) d[c] = m.atoms[i].position[c] - m.atoms[j].position[c], r2 += d[c] * d[c];
        e.energy += 1 / r2;
        for (int c = 0; c < 3; ++c) e.gradient(i, c) -= 2 * d[c] / (r2 * r2), e.gradient(j, c) += 2 * d[c] / (r2 * r2);
      }
    return e;
  };
  const auto distance = [](const Molecule& m, int i, int j) {
    double r2 = 0;
    for (int c = 0; c < 3; ++c) r2 += std::pow(m.atoms[(std::size_t)i].position[c] - m.atoms[(std::size_t)j].position[c], 2);
    return std::sqrt(r2);
  };
  Molecule peroxide, ammonia;
  peroxide.atoms = {{1, {1.6, 0.6, 0.9}}, {8, {1.38, 0, -0.6}}, {8, {-1.38, 0, -0.6}}, {1, {-1.6, -1.2, 0.8}}};
  ammonia.atoms = {{7, {0, 0, 0.2}}, {1, {0, 1.776, -0.52}}, {1, {1.538, -0.888, -0.52}}, {1, {-1.538, -0.888, -0.52}}};
  const double degree = 3.14159265358979323846 / 180;
  for (const bool inversion : {false, true}) {
    const Molecule& m = inversion ? ammonia : peroxide;
    RelaxedScanOptions so;
    so.atoms = inversion ? std::vector<int>{1, 0, 2, 3} : std::vector<int>{0, 1, 2, 3};
    so.from = (inversion ? 120 : 0) * degree, so.to = (inversion ? 240 : 180) * degree, so.points = 41, so.relax = false;
    calls = 0;
    const RelaxedScan r = relaxed_scan(m, energy, so);
    REQUIRE(r.points.size() == 41);
    CHECK(calls == 41);
    CHECK(r.converged);
    const double step = r.points[1].value - r.points[0].value;
    for (std::size_t k = 0; k < r.points.size(); ++k) {
      for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < i; ++j)
          if (inversion ? j == 0 : i - j == 1) CHECK(std::abs(distance(r.points[k].molecule, (int)i, (int)j) - distance(m, (int)i, (int)j)) < 1e-8);
      if (k > 0 && k + 1 < r.points.size())
        CHECK(std::abs((r.points[k + 1].energy - r.points[k - 1].energy) / (2 * step) - r.points[k].force) < 5e-3 * (1 + std::abs(r.points[k].force)));
    }
    if (inversion) {  // planar half way
      const Molecule& p = r.points[20].molecule;
      double a[3], b[3], c[3];
      for (int q = 0; q < 3; ++q) a[q] = p.atoms[1].position[q] - p.atoms[0].position[q], b[q] = p.atoms[2].position[q] - p.atoms[0].position[q], c[q] = p.atoms[3].position[q] - p.atoms[0].position[q];
      CHECK(std::abs(a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])) < 1e-7);
    }
  }
}

TEST_CASE("scan: without relaxation two molecules move as rigid bodies (water dimer: O-O, H-O, O-H...O, H-O-H...O)") {
  using namespace dusk;
  const Molecule m = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water_dimer.xyz");
  const auto energy = [](const Molecule& a) { return EnergyGradient{0, Matrix(a.atoms.size(), 3)}; };
  const auto distance = [](const Molecule& a, int i, int j) {
    return std::hypot(a.atoms[i].position[0] - a.atoms[j].position[0], a.atoms[i].position[1] - a.atoms[j].position[1], a.atoms[i].position[2] - a.atoms[j].position[2]);
  };
  std::vector<double> x;
  for (const auto& a : m.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
  for (const std::vector<int>& atoms : {std::vector<int>{0, 3}, {2, 3}, {3, 0}, {1, 0, 3}, {0, 3, 4}, {1, 0, 3, 4}}) {
    RelaxedScanOptions so;
    so.atoms = atoms, so.relax = false, so.points = 5;
    so.from = atoms.size() == 2 ? 4.5 : 1.2, so.to = atoms.size() == 2 ? 12 : 2.4;
    const RelaxedScan r = relaxed_scan(m, energy, so);
    REQUIRE(r.points.size() == 5);
    for (const RelaxedPoint& p : r.points) {
      std::vector<double> y;
      for (const auto& a : p.molecule.atoms) y.insert(y.end(), a.position.begin(), a.position.end());
      const opt::Ic ic = opt::coordinate(atoms, x);
      CHECK(std::abs(opt::ic_difference(ic, opt::ic_value(ic, y), p.value)) < 1e-9);
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < i; ++j)
          if (i / 3 == j / 3) CHECK(std::abs(distance(p.molecule, i, j) - distance(m, i, j)) < 1e-9);
    }
  }
}

TEST_CASE("scan: the torsion of hydrogen peroxide, minimum and barriers against free minimisations; force is the derivative") {
  const std::vector<int> Z = {1, 8, 8, 1};
  const dusk::Molecule m = molecule(Z, {0.9, 0.3, 0.1, 0, 0, 0, 0, 0, 1.4, -0.2, 0.9, 1.6});
  const dusk::Options o = tight("hf");
  dusk::RelaxedScanOptions so;
  so.atoms = {0, 1, 2, 3}, so.from = 3.14159265358979 / 2, so.to = 3.14159265358979, so.points = 7;
  so.optimization.convergence = dusk::OptConvergence::tight();
  const dusk::RelaxedScan r = dusk::relaxed_scan(m, "def2-svp", o, so);
  CHECK(r.converged);
  REQUIRE(r.points.size() == 7);
  const dusk::OptResult free = dusk::optimize(m, "def2-svp", o, so.optimization);
  REQUIRE(free.converged);
  double low = 0;
  for (std::size_t k = 0; k < r.points.size(); ++k) {
    const dusk::RelaxedPoint& p = r.points[k];
    const dusk::opt::Ic ic = dusk::opt::coordinate(so.atoms, coords(p.molecule));
    CHECK(std::abs(dusk::opt::ic_difference(ic, dusk::opt::ic_value(ic, coords(p.molecule)), p.value)) < 1e-9);
    CHECK(p.energy > free.energy - 1e-8);
    low = std::min(low, p.energy);
    if (k > 0 && k + 1 < r.points.size()) {  // central difference of the relaxed energy, error of order h^2
      const double d = (r.points[k + 1].energy - r.points[k - 1].energy) / (r.points[k + 1].value - r.points[k - 1].value);
      CHECK(std::abs(d - p.force) < 4e-4);
    }
  }
  MESSAGE("lowest point ", 627.5095 * (low - free.energy), " kcal/mol above the minimum, trans barrier ", 627.5095 * (r.points.back().energy - free.energy), ", ", r.evaluations, " evaluations");
  CHECK(low - free.energy < 2e-4);
  CHECK(std::abs(r.points.back().force) < 1e-4);  // trans: symmetric
  // held at the value of the free minimum the energy is that of the minimum
  dusk::OptOptions oo = so.optimization;
  oo.hold = so.atoms;
  const dusk::OptResult h = dusk::optimize(free.molecule, "def2-svp", o, oo);
  CHECK(std::abs(h.energy - free.energy) < 1e-8);
  oo.coordinates = dusk::OptCoordinates::Cartesian;
  const dusk::OptResult c = dusk::optimize(r.points[2].molecule, "def2-svp", o, oo);
  CHECK(std::abs(c.energy - r.points[2].energy) < 1e-7);
  so.points = 1;
  CHECK_THROWS_AS(dusk::relaxed_scan(m, "sto-3g", o, so), std::invalid_argument);
}

TEST_CASE("path: relaxed images of the ammonia inversion are computed energies, no higher than the model said") {
  const std::vector<int> Z = {7, 1, 1, 1};
  dusk::PathOptions po;
  po.workers = 4, po.images = 7;
  const dusk::Molecule a = molecule(Z, {0, 0, 0.1, 0, 0.94, -0.27, 0.81, -0.47, -0.27, -0.81, -0.47, -0.27}),
                       b = molecule(Z, {0, 0, -0.1, 0, 0.94, 0.27, 0.81, -0.47, 0.27, -0.81, -0.47, 0.27});
  const dusk::PathResult model = dusk::find_path(a, b, "def2-svp", tight("hf"), po);
  po.relax_images = true;
  const dusk::PathResult r = dusk::find_path(a, b, "def2-svp", tight("hf"), po);
  REQUIRE(r.connected);
  REQUIRE(r.images.size() == model.images.size());
  for (std::size_t k = 0; k < r.images.size(); ++k) {
    CHECK(r.images[k].error == 0);
    CHECK(std::abs(r.images[k].energy - model.images[k].energy) < 2e-3);
    CHECK(r.images[k].energy < r.minima[0].energy + r.barrier + 1e-6);
  }
}

TEST_CASE("path: a run repeats bit for bit with four workers; thresholds below the noise end; the inversion of one group") {
  const std::vector<int> Z = {7, 1, 1, 1};
  const dusk::Molecule a = molecule(Z, {0, 0, 0.1, 0, 0.94, -0.27, 0.81, -0.47, -0.27, -0.81, -0.47, -0.27}),
                       b = molecule(Z, {0, 0, -0.1, 0, 0.94, 0.27, 0.81, -0.47, 0.27, -0.81, -0.47, 0.27});
  dusk::Options o = tight("hf");
  o.threads = 4;  // one for each worker: the SCF itself repeats
  dusk::PathOptions po;
  po.workers = 4, po.relax_images = true;
  const dusk::PathResult r = dusk::find_path(a, b, "sto-3g", o, po), s = dusk::find_path(a, b, "sto-3g", o, po);
  REQUIRE(r.connected);
  CHECK(r.evaluations == s.evaluations);
  CHECK(r.barrier == s.barrier);
  REQUIRE(r.images.size() == s.images.size());
  for (std::size_t k = 0; k < r.images.size(); ++k) CHECK(r.images[k].energy == s.images[k].energy);
  po.relax_images = false, po.convergence.gmax = 1e-9;
  po.convergence.grms = 1e-9;
  po.optimize_ends = false, po.max_evaluations = 150;
  const dusk::PathResult hard = dusk::find_path(r.minima[0].molecule, r.minima[1].molecule, "sto-3g", o, po);
  for (const dusk::PathSaddle& s : hard.saddles)  // on a computed Hessian the search may get there
    for (const double v : s.gradient.a) CHECK(std::abs(v) < 1e-8);
  CHECK(hard.evaluations < 150);
  // N-methylaniline-like: the amine of a molecule of 26 atoms inverts, the rest stays; the minima are not the same
  std::vector<int> big = {7, 1, 1};
  std::vector<double> x = {0, 0, 0, 1.6, 0.9, 0.7, -1.6, 0.9, 0.7}, y = {0, 0, 0, 1.6, 0.9, -0.7, -1.6, 0.9, -0.7};
  for (int k = 0; k < 23; ++k)
    for (std::vector<double>* v : {&x, &y}) {
      if (v == &x) big.push_back(6);
      v->insert(v->end(), {2.6 * (k % 5) - 5.2, -2.6 - 2.6 * (k / 5), 0.0});
    }
  const auto at = [&](const std::vector<double>& c) {
    dusk::Molecule m;
    for (std::size_t i = 0; i < big.size(); ++i) m.atoms.push_back({big[i], {c[3 * i], c[3 * i + 1], c[3 * i + 2]}});
    m.charge = 0;
    return m;
  };
  dusk::PathOptions flat;
  flat.optimize_ends = false, flat.max_evaluations = 2;
  const dusk::PathResult n = dusk::find_path(at(x), at(y), [](const dusk::Molecule& m) { return dusk::EnergyGradient{0.0, dusk::Matrix(m.atoms.size(), 3)}; }, flat);
  CHECK(n.message.find("same minimum") == std::string::npos);
}

TEST_CASE("saddle: from a guess (HNC) and from a minimum along a bond that forms (formaldehyde)") {
  const std::vector<int> Z = {6, 7, 1};
  const dusk::Options o = tight("hf");
  dusk::PathOptions po;
  po.workers = 4;
  const dusk::PathResult guess = dusk::find_saddles(molecule(Z, {0, 0, 0, 0, 0, 1.17, 0, 1.2, 0.5}), "def2-svp", o, {}, po);
  const dusk::PathResult path = dusk::find_path(molecule(Z, {0, 0, 0, 0, 0, 1.15, 0, 0.05, -1.07}), molecule(Z, {0, 0, 0, 0, 0, 1.17, 0, 0.05, 2.16}), "def2-svp", o, po);
  MESSAGE("guess: ", guess.evaluations, " evaluations, ", guess.message);
  REQUIRE(guess.connected);
  REQUIRE(path.connected);
  CHECK(std::abs(guess.saddles[0].energy - path.saddles[0].energy) < 1e-5);
  CHECK(guess.minima.size() == 2);
  dusk::SaddleStart s;
  s.minimum = true, s.along = {{1, 2}};  // O...H
  const dusk::Molecule h2co = molecule({6, 8, 1, 1}, {0, 0, 0, 0, 0, 1.2, 0, 0.93, -0.55, 0, -0.93, -0.55});
  const dusk::PathResult up = dusk::find_saddles(h2co, "def2-svp", o, s, po);
  MESSAGE("minimum: ", up.evaluations, " evaluations, ", up.saddles.size(), " saddles, barrier ", up.barrier * 627.5095, " kcal/mol, ", up.message);
  REQUIRE(up.connected);
  CHECK(up.barrier > 0);
  for (const dusk::PathSaddle& t : up.saddles) CHECK(negative(t.molecule, dusk::hessian_fd(t.molecule, "def2-svp", o).hessian) == 1);
  // softest modes of ammonia: its inversion, to the mirror image
  s.along.clear();
  const dusk::PathResult soft = dusk::find_saddles(molecule({7, 1, 1, 1}, {0, 0, 0.1, 0, 0.94, -0.27, 0.81, -0.47, -0.27, -0.81, -0.47, -0.27}), "def2-svp", o, s, po);
  MESSAGE("softest mode of ammonia: ", soft.evaluations, " evaluations, barrier ", soft.barrier * 627.5095, " kcal/mol, ", soft.message);
  REQUIRE(soft.connected);
  CHECK(soft.barrier * 627.5095 == doctest::Approx(5.863).epsilon(1e-3));
}

TEST_CASE("saddle: the reactions of formaldehyde without naming a bond; the methyl rotation of ethane is trivial") {
  const dusk::Options o = tight("hf");
  dusk::PathOptions po;
  po.workers = 4, po.explore = 1, po.max_barrier = 110 / 627.5095, po.max_evaluations = 1500;
  dusk::SaddleStart s;
  s.minimum = true, s.directions = 4;
  const dusk::PathResult r = dusk::find_saddles(molecule({6, 8, 1, 1}, {0, 0, 0, 0, 0, 1.2, 0, 0.93, -0.55, 0, -0.93, -0.55}), "def2-svp", o, s, po);
  MESSAGE("formaldehyde: ", r.evaluations, " evaluations, ", r.selection.size(), " selected, ", r.message);
  REQUIRE(r.selection.size() == 2);
  const auto barrier = [&](int k) { return 627.5095 * (r.saddles[(std::size_t)r.selection[(std::size_t)k]].energy - r.minima[0].energy); };
  CHECK(barrier(0) == doctest::Approx(100.7).epsilon(2e-3));  // to hydroxycarbene
  CHECK(barrier(1) == doctest::Approx(103.5).epsilon(2e-3));  // to H2 + CO
  CHECK(r.saddles[(std::size_t)r.selection[1]].broken.size() == 2);
  // ethane: only its methyl groups can turn
  const dusk::Molecule ethane = molecule({6, 6, 1, 1, 1, 1, 1, 1}, {0, 0, 0.765, 0, 0, -0.765, 1.02, 0, 1.16, -0.51, 0.883, 1.16, -0.51, -0.883, 1.16,
                                                                  -1.02, 0, -1.16, 0.51, 0.883, -1.16, 0.51, -0.883, -1.16});
  po.max_barrier = 20 / 627.5095, s.directions = 1;
  const dusk::PathResult none = dusk::find_saddles(ethane, "def2-svp", o, s, po);
  CHECK(none.selection.empty());
  CHECK(none.trivial > 0);
  CHECK(!none.connected);
  s.trivial = true;
  const dusk::PathResult turn = dusk::find_saddles(ethane, "def2-svp", o, s, po);
  MESSAGE("ethane: ", none.evaluations, " and ", turn.evaluations, " evaluations");
  REQUIRE(turn.selection.size() == 1);
  CHECK(627.5095 * (turn.saddles[(std::size_t)turn.selection[0]].energy - turn.minima[0].energy) == doctest::Approx(3.2).epsilon(0.1));
}

TEST_CASE("explore: two levels, routes, frequencies and files (HCN to HNC, PBE)") {
  const std::vector<int> Z = {6, 7, 1};
  const dusk::Molecule a = molecule(Z, {0, 0, 0, 0, 0, 1.15, 0, 0.05, -1.07}), b = molecule(Z, {0, 0, 0, 0, 0, 1.17, 0, 0.05, 2.16});
  dusk::Options o = tight("pbe");
  dusk::PathOptions po;
  po.workers = 2, po.frequencies = true;
  const dusk::PathResult two = dusk::find_path(a, b, "def2-svp", o, po);
  REQUIRE(two.connected);
  REQUIRE(two.routes.size() == 1);
  CHECK(two.routes[0].barrier == two.barrier);
  const dusk::PathSaddle& t = two.saddles[(std::size_t)two.route[0].saddle];
  CHECK(t.refined);
  REQUIRE(t.vibrations);
  CHECK(t.vibrations->frequencies.imaginary == 1);
  REQUIRE(two.minima[0].vibrations);
  CHECK(two.minima[0].vibrations->frequencies.imaginary == 0);
  // refined: the energy and the gradient are those of the calculation asked for, not of the search
  const auto make = [&](const dusk::Molecule& m) { return dusk::SCF(m, dusk::load_basis(m, "def2-svp"), o); };
  dusk::SCF scf = make(t.molecule);
  const dusk::Result r = scf.run();
  CHECK(std::abs(r.energy - t.energy) < 1e-8);
  CHECK(dusk::la::maxabs(scf.gradient(r)) < 4.6e-4);
  // everything at one level gives the same barrier
  po.frequencies = false;
  const dusk::PathResult one = dusk::find_path_scf(a, b, make, po);
  MESSAGE("two levels: ", two.evaluations, " evaluations, barrier ", two.barrier * 627.5095, "; one: ", one.evaluations, ", ", one.barrier * 627.5095);
  CHECK(std::abs(two.barrier - one.barrier) < 5e-5);
  const std::string j = dusk::path_json("x/stem", two, {"path", "pbe", "def2-svp", 1.0});
  for (const char* s : {"\"format\": \"dusk-path-1\"", "\"imaginary\": 1", "\"freq\": \"stem.ts0.freq.molden\"", "\"routes\": [{\"barrier\"", "\"atoms\": [\"C\", \"N\", \"H\"]"})
    CHECK_MESSAGE(j.find(s) != std::string::npos, s);
  CHECK(std::count(j.begin(), j.end(), '{') == std::count(j.begin(), j.end(), '}'));
}

TEST_CASE("explore: files of a scan") {
  dusk::RelaxedScan r;
  r.points = {{1.0, molecule({1, 1}, {0, 0, 0, 0, 0, 0.529177}), -1.1, 0.25, true, 3}, {2.0, molecule({1, 1}, {0, 0, 0, 0, 0, 1.058354}), -1.0, 0.0, false, 4}};
  const std::string stem = (std::filesystem::temp_directory_path() / "dusk_scan_test").string();
  dusk::write_scan_files(stem, r, {0, 1});
  std::ifstream f(stem + ".scan.json");
  const std::string j((std::istreambuf_iterator<char>(f)), {});
  CHECK(j.find("\"unit\": \"angstrom\"") != std::string::npos);
  CHECK(j.find("\"values\": [0.529177") != std::string::npos);
  CHECK(j.find("\"converged\": [true, false]") != std::string::npos);
  CHECK_THROWS_AS(dusk::write_scan_files("no/such/folder/x", r, {0, 1}), std::runtime_error);
}

TEST_CASE("explore: from formaldehyde alone, both reactions with frequencies") {
  dusk::PathOptions po;
  po.workers = 4, po.max_barrier = 110 / 627.5095, po.max_evaluations = 3000, po.max_minima = 40, po.frequencies = true;
  dusk::Exploration e;
  e.depth = 0, e.ways.directions = 4;
  const dusk::Options o = tight("hf");
  const dusk::PathResult r = dusk::explore_scf(molecule({6, 8, 1, 1}, {0, 0, 0, 0, 0, 1.2, 0, 0.93, -0.55, 0, -0.93, -0.55}), {},
                                               [&](const dusk::Molecule& m) { return dusk::SCF(m, dusk::load_basis(m, "def2-svp"), o); }, e, po);
  MESSAGE("formaldehyde: ", r.evaluations, " evaluations, ", r.minima.size(), " minima, ", r.selection.size(), " transition states, ", r.message);
  REQUIRE(r.selection.size() >= 2);
  CHECK(627.5095 * (r.saddles[(std::size_t)r.selection[0]].energy - r.minima[0].energy) == doctest::Approx(100.7).epsilon(2e-3));
  for (int k : r.selection) {
    REQUIRE(r.saddles[(std::size_t)k].vibrations);
    CHECK(r.saddles[(std::size_t)k].vibrations->frequencies.imaginary == 1);
  }
}

TEST_CASE("saddle: an energy that fails at some structures ends one way, any other exception the search") {
  // two valleys along the O-H distances of water; no solution for H closer than 2 bohr to the other H
  const dusk::Options o = tight("hf");
  dusk::PathOptions po;
  po.workers = 2, po.explore = 1, po.max_barrier = 0.1;
  dusk::SaddleStart s;
  s.minimum = true, s.directions = 2;
  const dusk::Molecule start = molecule({8, 1, 1}, {0, 0, 0, 0, 0.76, 0.59, 0, -0.76, 0.59});
  std::atomic<int> failures{0};
  const auto f = [&](bool other) {
    return [&, other](const dusk::Molecule& m) {
      double h = 0;
      for (int k = 0; k < 3; ++k) h += std::pow(m.atoms[1].position[k] - m.atoms[2].position[k], 2);
      if (std::sqrt(h) < 2.4) {
        ++failures;
        if (other) throw std::bad_alloc();
        throw std::runtime_error("no solution");
      }
      dusk::SCF scf(m, dusk::load_basis(m, "sto-3g"), o);
      const dusk::Result r = scf.run();
      return dusk::EnergyGradient{r.energy, scf.gradient(r), 0};
    };
  };
  CHECK_NOTHROW(dusk::find_saddles(start, f(false), s, po));
  CHECK(failures > 0);
  CHECK_THROWS_AS(dusk::find_saddles(start, f(true), s, po), std::bad_alloc);
}

TEST_CASE("saddle: from a guess along a coordinate; mirror images are products; the limit of evaluations holds in the scans") {
  const dusk::Options o = tight("hf");
  dusk::PathOptions po;
  po.workers = 4;
  // near the top of the way to hydroxycarbene
  dusk::SaddleStart s;
  s.along = {{1, 2}};
  const dusk::PathResult g = dusk::find_saddles(molecule({6, 8, 1, 1}, {0, 0, 0, 0, 0, 1.3, 0, 1.05, 0.62, 0, -0.95, -0.55}), "def2-svp", o, s, po);
  MESSAGE("guess along O...H: ", g.evaluations, " evaluations, ", g.message);
  REQUIRE(g.connected);
  CHECK(negative(g.saddles[0].molecule, dusk::hessian_fd(g.saddles[0].molecule, "def2-svp", o).hessian) == 1);
  // hydrogen peroxide: both barriers lead to the mirror image
  const dusk::Molecule h2o2 = molecule({8, 8, 1, 1}, {0, 0.7, 0, 0, -0.7, 0, 0.8, 0.87, 0.5, -0.8, -0.87, 0.5});
  s.along.clear(), s.minimum = true, s.directions = 4;
  po.explore = 1, po.max_barrier = 20 / 627.5095;
  const dusk::PathResult r = dusk::find_saddles(h2o2, "def2-svp", o, s, po);
  MESSAGE("hydrogen peroxide: ", r.evaluations, " evaluations, ", r.selection.size(), " selected, ", r.message);
  REQUIRE(r.selection.size() == 2);
  CHECK(r.trivial == 0);
  CHECK(627.5095 * (r.saddles[(std::size_t)r.selection[0]].energy - r.minima[0].energy) == doctest::Approx(0.75).epsilon(0.05));
  CHECK(r.barrier == doctest::Approx(r.saddles[(std::size_t)r.selection[0]].energy - r.minima[0].energy));
  po.max_evaluations = 40;
  CHECK(dusk::find_saddles(h2o2, "def2-svp", o, s, po).evaluations < 40 + 4 * 25);
}
