// CE-model polarisation energy (dusk/ce.hpp). Reference: tests/ref/ce_pol_ref.json from tools/gen_ce_pol_refs.py
// (pyscf; fields and energies formed by hand there).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "dusk/ce.hpp"

using namespace dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kFieldTol = 1e-6;   // field component against pyscf, a.u.
constexpr double kEnergyTol = 1e-8;  // polarisation energy against the reference script, Eh
constexpr double kFdTol = 1e-6;      // field against a central difference of the potential, a.u.
constexpr double kFarTol = 1e-10;    // field of Na+ at 40 bohr against 1/R^2
constexpr double kInvTol = 1e-9;     // translation and rotation of the pair (the SCFs are run again), Eh
constexpr double kSwapTol = 1e-15;   // A <-> B

using Vec3 = std::array<double, 3>;

// minimal JSON reader (objects, arrays, numbers, strings)
struct Json {
  double num = 0;
  std::string str;
  std::vector<Json> arr;
  std::map<std::string, Json> obj;
  const Json& operator[](const std::string& k) const { return obj.at(k); }
  const Json& operator[](std::size_t i) const { return arr.at(i); }
};
struct Parser {
  const std::string& s;
  std::size_t i = 0;
  void ws() {
    while (i < s.size() && std::isspace((unsigned char)s[i])) ++i;
  }
  Json value() {
    ws();
    Json j;
    if (s[i] == '{') {
      ++i;
      for (ws(); s[i] != '}'; ws()) {
        const std::string k = value().str;
        ws();
        ++i;  // ':'
        j.obj[k] = value();
        ws();
        if (s[i] == ',') ++i;
      }
      ++i;
    } else if (s[i] == '[') {
      ++i;
      for (ws(); s[i] != ']'; ws()) {
        j.arr.push_back(value());
        ws();
        if (s[i] == ',') ++i;
      }
      ++i;
    } else if (s[i] == '"') {
      const std::size_t e = s.find('"', i + 1);
      j.str = s.substr(i + 1, e - i - 1);
      i = e + 1;
    } else {
      std::size_t used = 0;
      j.num = std::stod(s.substr(i, 40), &used);
      i += used;
    }
    return j;
  }
};
Json reference() {
  const std::filesystem::path file = std::filesystem::path(DUSK_TEST_DIR) / "ref" / "ce_pol_ref.json";
  std::ifstream in(file);
  REQUIRE_MESSAGE(in.good(), "missing " << file.string());
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  Parser p{text};
  return p.value();
}

Molecule molecule(const Json& atoms, int charge) {  // rows Z, x, y, z in bohr
  Molecule m;
  m.charge = charge;
  for (const Json& a : atoms.arr) m.atoms.push_back({(int)a[0].num, {a[1].num, a[2].num, a[3].num}});
  return m;
}

struct Monomer {
  Molecule mol;
  bite::Basis basis;
  Matrix D;
};
Monomer solve(const Molecule& mol) {
  Options o = testing_dusk::tight();
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  bite::Basis basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return {mol, std::move(basis), r.wfn.total_density()};
}
CEPolarisation polarisation(const Monomer& a, const Monomer& b) {
  return ce_polarisation(a.mol, a.basis, a.D, b.mol, b.basis, b.D);
}

double max_field_diff(const std::vector<Vec3>& f, const Json& ref) {
  REQUIRE(f.size() == ref.arr.size());
  double d = 0;
  for (std::size_t k = 0; k < f.size(); ++k)
    for (int x = 0; x < 3; ++x) d = std::max(d, std::abs(f[k][x] - ref[k][x].num));
  return d;
}

// potential of nuclei and electrons at C, from the point-charge attraction matrix (not from the field code)
double potential(const Monomer& m, const Vec3& C) {
  double phi = 0;
  for (std::size_t a = 0; a < m.mol.atoms.size(); ++a) {
    double r2 = 0;
    for (int x = 0; x < 3; ++x) r2 += std::pow(C[x] - m.mol.atoms[a].position[x], 2);
    phi += m.mol.z_eff(a) / std::sqrt(r2);
  }
  const std::vector<double> V = bite::nuclear(m.basis, std::vector<bite::PointCharge>{{1.0, C}});  // -(mu|1/|r-C||nu)
  for (std::size_t i = 0; i < V.size(); ++i) phi += V[i] * m.D.a[i];
  return phi;
}

Molecule moved(const Molecule& mol, const double R[3][3], const Vec3& t) {
  Molecule m = mol;
  for (auto& a : m.atoms) {
    const Vec3 p = a.position;
    for (int x = 0; x < 3; ++x) a.position[x] = R[x][0] * p[0] + R[x][1] * p[1] + R[x][2] * p[2] + t[x];
  }
  return m;
}

}  // namespace

TEST_CASE("ce: polarisability table, the monatomic-ion rule and the energy formula") {
  CHECK(ce_polarisability(1) == 4.5);
  CHECK(ce_polarisability(6) == 11.67);
  CHECK(ce_polarisability(8) == 5.24);
  CHECK(ce_polarisability(17) == 14.57);
  CHECK(ce_polarisability(17, -1) == 21.2);
  CHECK(ce_polarisability(11, 1) == 0.986);
  CHECK(ce_polarisability(12, 2) == 0.482);
  CHECK_THROWS_AS(ce_polarisability(2), std::invalid_argument);      // He: not in the table
  CHECK_THROWS_AS(ce_polarisability(26), std::invalid_argument);     // Fe: not in the table
  CHECK_THROWS_AS(ce_polarisability(11, -1), std::invalid_argument); // Na-: no such ion value
  CHECK_THROWS_AS(ce_polarisability(8, -2), std::invalid_argument);

  Molecule na;
  na.atoms.push_back({11, {0, 0, 0}});
  CHECK(ce_polarisabilities(na) == std::vector<double>{162.9});
  na.charge = 1;
  CHECK(ce_polarisabilities(na) == std::vector<double>{0.986});
  Molecule hydroxide = testing_dusk::make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.97}}}, -1);
  CHECK(ce_polarisabilities(hydroxide) == std::vector<double>{5.24, 4.5});  // charged, but not monatomic: atoms

  CHECK(ce_polarisation_energy({2.0, 3.0}, {{1, 0, 0}, {0, 2, 0}}) == doctest::Approx(-7.0).epsilon(1e-15));
  CHECK(ce_polarisation_energy({}, {}) == 0.0);
  CHECK_THROWS_AS(ce_polarisation_energy({1.0}, {}), std::invalid_argument);
}

TEST_CASE("ce: field of a molecule against a finite difference of its potential, far field of an ion, bad input") {
  const Monomer w = solve(testing_dusk::water());
  const std::vector<Vec3> pts = {{3.0, 0.5, -0.4}, {-2.0, 1.0, 2.5}, {0.3, -4.0, 0.7}};
  const std::vector<Vec3> F = molecular_field(w.mol, w.basis, w.D, pts);
  const double h = 1e-3;
  double worst = 0;
  for (std::size_t k = 0; k < pts.size(); ++k)
    for (int x = 0; x < 3; ++x) {
      Vec3 p = pts[k], m = pts[k];
      p[x] += h, m[x] -= h;
      const double fd = -(potential(w, p) - potential(w, m)) / (2 * h);
      worst = std::max(worst, std::abs(F[k][x] - fd));
      CHECK(F[k][x] * fd > 0);  // the sign
    }
  MESSAGE("water RHF/def2-SVP, 3 points: max |F - (-dphi/dC by central difference)| = ", worst, " a.u.");
  CHECK(worst < kFdTol);

  CHECK(molecular_field(w.mol, w.basis, w.D, {}).empty());
  CHECK_THROWS_AS(molecular_field(w.mol, w.basis, w.D, {w.mol.atoms[1].position}), std::invalid_argument);
  CHECK_THROWS_AS(molecular_field(w.mol, w.basis, Matrix(3, 3), pts), std::invalid_argument);
  CHECK_THROWS_AS(ce_polarisation(w.mol, w.basis, w.D, w.mol, w.basis, w.D, {1.0}), std::invalid_argument);

  Molecule na;
  na.atoms.push_back({11, {0.5, -0.25, 1.0}});
  na.charge = 1;
  const Monomer ion = solve(na);
  const double R = 40.0;
  const Vec3 f = molecular_field(ion.mol, ion.basis, ion.D, {{0.5, -0.25 + R, 1.0}})[0];
  MESSAGE("Na+ at 40 bohr: F_y - 1/R^2 = ", f[1] - 1 / (R * R), ", F_x = ", f[0], ", F_z = ", f[2]);
  CHECK(std::abs(f[1] - 1 / (R * R)) < kFarTol);
  CHECK(std::abs(f[0]) < kFarTol);
  CHECK(std::abs(f[2]) < kFarTol);
}

TEST_CASE("ce: field at points against pyscf") {
  const Json ref = reference();
  const Json& fp = ref["field_points"];
  const Monomer w = solve(molecule(fp["atoms"], (int)fp["charge"].num));
  std::vector<Vec3> pts;
  for (const Json& p : fp["points"].arr) pts.push_back({p[0].num, p[1].num, p[2].num});
  const double d = max_field_diff(molecular_field(w.mol, w.basis, w.D, pts), fp["field"]);
  MESSAGE("water RHF/def2-SVP, ", pts.size(), " points: max |F(DUSK) - F(pyscf)| = ", d, " a.u.");
  CHECK(d < kFieldTol);
  // one thread gives the same field
  const double d1 = max_field_diff(molecular_field(w.mol, w.basis, w.D, pts, 1), fp["field"]);
  CHECK(d1 < kFieldTol);
}

TEST_CASE("ce: polarisation energy of four pairs against the reference script, exchange of the monomers") {
  const Json ref = reference();
  double worst_e = 0, worst_f = 0;
  for (const Json& pr : ref["pairs"].arr) {
    const Monomer a = solve(molecule(pr["a"]["atoms"], (int)pr["a"]["charge"].num));
    const Monomer b = solve(molecule(pr["b"]["atoms"], (int)pr["b"]["charge"].num));
    const CEPolarisation p = polarisation(a, b);
    for (std::size_t i = 0; i < p.alpha_a.size(); ++i) CHECK(p.alpha_a[i] == pr["a"]["alpha"][i].num);
    for (std::size_t i = 0; i < p.alpha_b.size(); ++i) CHECK(p.alpha_b[i] == pr["b"]["alpha"][i].num);
    const double df = std::max(max_field_diff(p.field_a, pr["a"]["field"]), max_field_diff(p.field_b, pr["b"]["field"]));
    const double de = p.energy - pr["e_pol"].num;
    MESSAGE(pr["id"].str, ": E_pol = ", p.energy, " Eh (A ", p.energy_a, ", B ", p.energy_b, "), DUSK - reference = ", de,
            " Eh, max field deviation ", df, " a.u.");
    CHECK(std::abs(de) < kEnergyTol);
    CHECK(std::abs(p.energy_a - pr["a"]["e_pol"].num) < kEnergyTol);
    CHECK(std::abs(p.energy_b - pr["b"]["e_pol"].num) < kEnergyTol);
    CHECK(df < kFieldTol);
    CHECK(p.energy < 0);
    worst_e = std::max(worst_e, std::abs(de));
    worst_f = std::max(worst_f, df);

    const CEPolarisation q = polarisation(b, a);
    CHECK(std::abs(q.energy - p.energy) <= kSwapTol);
    CHECK(std::abs(q.energy_a - p.energy_b) <= kSwapTol);
    CHECK(std::abs(q.energy_b - p.energy_a) <= kSwapTol);

    // own polarisabilities: twice the values give twice the energy
    std::vector<double> a2 = p.alpha_a, b2 = p.alpha_b;
    for (double& v : a2) v *= 2;
    for (double& v : b2) v *= 2;
    const CEPolarisation d = ce_polarisation(a.mol, a.basis, a.D, b.mol, b.basis, b.D, a2, b2);
    CHECK(std::abs(d.energy - 2 * p.energy) < 1e-14);
  }
  MESSAGE("largest deviations over the pairs: energy ", worst_e, " Eh, field ", worst_f, " a.u.");
}

TEST_CASE("ce: translation and rotation of the pair leave the polarisation energy unchanged") {
  const Json ref = reference();
  // rotation by 0.7 rad about (1, 2, 3)/sqrt(14) (Rodrigues), then a shift
  const double n[3] = {1 / std::sqrt(14.0), 2 / std::sqrt(14.0), 3 / std::sqrt(14.0)}, c = std::cos(0.7), s = std::sin(0.7);
  const double K[3][3] = {{0, -n[2], n[1]}, {n[2], 0, -n[0]}, {-n[1], n[0], 0}};
  double R[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) R[i][j] = (i == j ? c : 0.0) + s * K[i][j] + (1 - c) * n[i] * n[j];
  const Vec3 t = {3.5, -1.25, 7.0};
  for (std::size_t k = 0; k < 2; ++k) {  // water dimer, Na+ ... water
    const Json& pr = ref["pairs"][k];
    const Molecule a = molecule(pr["a"]["atoms"], (int)pr["a"]["charge"].num);
    const Molecule b = molecule(pr["b"]["atoms"], (int)pr["b"]["charge"].num);
    const double e0 = polarisation(solve(a), solve(b)).energy;
    const double e1 = polarisation(solve(moved(a, R, t)), solve(moved(b, R, t))).energy;
    MESSAGE(pr["id"].str, ": E_pol(moved) - E_pol = ", e1 - e0, " Eh");
    CHECK(std::abs(e1 - e0) < kInvTol);
  }
}
