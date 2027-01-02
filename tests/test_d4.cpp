#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>

#include "doctest.h"

#include "dusk/d4.hpp"

using namespace dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kEnergyTol = 1e-9;   // total D4 energy against the reference program, Eh
constexpr double kC6Tol = 1e-6;       // every pairwise C6, relative
constexpr double kInvTol = 1e-10;     // translation, rotation, atom order (energy, Eh)

// minimal JSON reader (objects, arrays, numbers, strings, booleans) for tests/ref/d4_ref.json
struct Json {
  double num = 0;
  bool flag = false;
  std::string str;
  std::vector<Json> arr;
  std::map<std::string, Json> obj;
  const Json& operator[](const std::string& k) const { return obj.at(k); }
};
struct Parser {
  const std::string& s;
  std::size_t i = 0;
  void ws() { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; }
  Json value() {
    ws();
    Json j;
    if (s[i] == '{') {
      ++i;
      for (ws(); s[i] != '}'; ws()) {
        const std::string k = value().str;
        ws(); ++i;  // ':'
        j.obj[k] = value();
        ws(); if (s[i] == ',') ++i;
      }
      ++i;
    } else if (s[i] == '[') {
      ++i;
      for (ws(); s[i] != ']'; ws()) {
        j.arr.push_back(value());
        ws(); if (s[i] == ',') ++i;
      }
      ++i;
    } else if (s[i] == '"') {
      const std::size_t e = s.find('"', i + 1);
      j.str = s.substr(i + 1, e - i - 1);
      i = e + 1;
    } else if (s.compare(i, 4, "true") == 0) {
      j.flag = true;
      i += 4;
    } else if (s.compare(i, 5, "false") == 0) {
      i += 5;
    } else {
      std::size_t used = 0;
      j.num = std::stod(s.substr(i), &used);
      i += used;
    }
    return j;
  }
};

const Json& refs() {
  static const Json ref = [] {
    std::ifstream in(std::string(DUSK_TEST_DIR) + "/ref/d4_ref.json");
    REQUIRE_MESSAGE(in.good(), "tests/ref/d4_ref.json missing");
    std::stringstream ss;
    ss << in.rdbuf();
    const std::string text = ss.str();
    Parser p{text};
    return p.value();
  }();
  return ref;
}

Molecule molecule_of(const Json& c) {
  Molecule m;
  m.charge = (int)c["charge"].num;
  for (std::size_t i = 0; i < c["Z"].arr.size(); ++i) {
    const auto& r = c["xyz_bohr"].arr[i].arr;
    m.atoms.push_back({(int)c["Z"].arr[i].num, {r[0].num, r[1].num, r[2].num}});
  }
  return m;
}

const Json& find_case(const std::string& name) {
  for (const Json& c : refs()["cases"].arr)
    if (c["name"].str == name) return c;
  FAIL("reference case missing: " << name);
  return refs();
}

double ref_energy(const Json& c, const std::string& functional, bool two_body) {
  for (const Json& r : c["runs"].arr)
    if (r["functional"].str == functional && r["two_body_only"].flag == two_body) return r["energy"].num;
  FAIL("reference run missing: " << c["name"].str << " " << functional);
  return 0;
}

D4Parameters params_for(const std::string& functional, bool two_body) {
  D4Parameters p = d4_parameters(functional);
  if (two_body) p.s9 = 0.0;
  return p;
}

double maxdiff(const std::vector<double>& a, const std::vector<double>& b) {
  double d = 0;
  for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
  return d;
}

}  // namespace

TEST_CASE("d4: energies against the reference program, 1e-9 Eh on every energy") {
  const Json& ref = refs();
  REQUIRE(ref["cases"].arr.size() >= 18);
  double worst = 0;
  int runs = 0;
  for (const Json& c : ref["cases"].arr) {
    const Molecule m = molecule_of(c);
    for (const Json& r : c["runs"].arr) {
      const bool two = r["two_body_only"].flag;
      const D4Result res = d4_dispersion(m, params_for(r["functional"].str, two));
      const double dev = std::abs(res.energy - r["energy"].num);
      worst = std::max(worst, dev);
      ++runs;
      INFO(c["name"].str << " " << r["functional"].str << (two ? " (two-body)" : "") << ": E = " << res.energy
                         << " vs " << r["energy"].num << ", dE = " << dev);
      CHECK(dev < kEnergyTol);
      CHECK(res.energy == doctest::Approx(res.e2 + res.e3).epsilon(1e-15));
      if (two) CHECK(res.e3 == 0.0);
    }
  }
  REQUIRE(runs >= 40);
  std::printf("d4: largest energy deviation from the reference over %d runs: %.3e Eh (%s)\n", runs, worst,
              ref["program"].str.c_str());
}

TEST_CASE("d4: C6 matrix, coordination numbers and charges against the reference program") {
  double worst_c6 = 0, worst_cn = 0, worst_q = 0;
  for (const Json& c : refs()["cases"].arr) {
    const Molecule m = molecule_of(c);
    const D4Result res = d4_dispersion(m, d4_parameters("pbe"));
    const std::size_t n = m.atoms.size();
    REQUIRE(res.c6.size() == n * n);
    double dc6 = 0;
    for (std::size_t k = 0; k < n * n; ++k) {
      const double ref = c["c6"].arr[k].num;
      dc6 = std::max(dc6, std::abs(res.c6[k] - ref) / std::abs(ref));
    }
    std::vector<double> cn, q;
    for (const Json& v : c["cn"].arr) cn.push_back(v.num);
    for (const Json& v : c["q"].arr) q.push_back(v.num);
    worst_c6 = std::max(worst_c6, dc6);
    worst_cn = std::max(worst_cn, maxdiff(res.cn, cn));
    worst_q = std::max(worst_q, maxdiff(res.charges, q));
    INFO(c["name"].str << ": max relative dC6 = " << dc6);
    CHECK(dc6 < kC6Tol);
    CHECK(maxdiff(res.cn, cn) < 1e-8);
    CHECK(maxdiff(res.charges, q) < 1e-6);
    CHECK(maxdiff(d4_coordination_numbers(m), cn) < 1e-8);
  }
  std::printf("d4: largest relative C6 deviation %.3e, CN %.3e, charge %.3e e\n", worst_c6, worst_cn, worst_q);
}

TEST_CASE("d4: water dimer interaction energy E(AB) - E(A) - E(B)") {
  const Json& ab = find_case("water_dimer");
  const Json& a = find_case("water_dimer_A");
  const Json& b = find_case("water_dimer_B");
  for (const char* f : {"pbe", "b3lyp"}) {
    const D4Parameters p = d4_parameters(f);
    const double e = d4_dispersion(molecule_of(ab), p).energy - d4_dispersion(molecule_of(a), p).energy -
                     d4_dispersion(molecule_of(b), p).energy;
    const double eref = ref_energy(ab, f, false) - ref_energy(a, f, false) - ref_energy(b, f, false);
    INFO(f << ": interaction " << e << " vs reference " << eref);
    CHECK(std::abs(e - eref) < 2 * kEnergyTol);
    CHECK(e < 0.0);                // dispersion attracts
    CHECK(e > -0.01);              // a few mEh at most for water dimer
    std::printf("d4: water dimer %s interaction %.12f Eh (%.4f kcal/mol), reference %.12f Eh\n", f, e, e * 627.5094740631,
                eref);
  }
}

TEST_CASE("d4: published parameters, case-insensitive names, errors") {
  const D4Parameters pbe = d4_parameters("pbe");
  CHECK(pbe.s6 == 1.0);
  CHECK(pbe.s8 == 0.95948085);
  CHECK(pbe.a1 == 0.38574991);
  CHECK(pbe.a2 == 4.80688534);
  CHECK(pbe.s9 == 1.0);
  const D4Parameters b3 = d4_parameters("B3LYP");
  CHECK(b3.s8 == 2.02929367);
  CHECK(b3.a1 == 0.40868035);
  CHECK(b3.a2 == 4.53807137);
  CHECK(d4_parameters("hf").s6 == 1.0);
  CHECK(d4_parameters("pbe0").s8 == 1.20065498);
  // "wb97x" = the 2008 functional (DUSK's xc name = libxc hyb_gga_xc_wb97x); dftd4-python calls this set "wb97x-2008"
  CHECK(d4_parameters("wb97x-2008").s8 == -0.07519516);
  CHECK(d4_parameters("wb97x-2008").a1 == 0.45094893);
  CHECK(d4_parameters("wb97x-2008").a2 == 6.78425255);
  CHECK(d4_parameters("b3lyp5").a2 == d4_parameters("b3lyp").a2);
  // the 2013 set is not in the permissive source: unavailable, must be passed explicitly
  CHECK_THROWS_AS(d4_parameters("wb97x-2013"), std::invalid_argument);
  CHECK_THROWS_AS(d4_parameters("wb97x-v"), std::invalid_argument);
  CHECK(d4_parameters("wb97x").s8 == -0.07519516);
  CHECK(d4_parameters("wb97x").a1 == 0.45094893);
  CHECK(d4_parameters("wb97x").a2 == 6.78425255);
  for (const char* f : {"tpss", "r2scan", "blyp"}) CHECK(d4_parameters(f).a1 > 0.0);
  // '-' and '_' are ignored: the double-hybrid method spellings find their sets
  CHECK(d4_parameters("pbe0-dh").s8 == d4_parameters("pbe0_dh").s8);
  CHECK(d4_parameters("B2GP-PLYP").a1 == d4_parameters("b2gpplyp").a1);
  CHECK(d4_parameters("wb97x_2008").a2 == 6.78425255);
  CHECK_THROWS_AS(d4_parameters("no-such-functional"), std::invalid_argument);

  Molecule h2;
  h2.atoms = {{1, {0, 0, 0}}, {1, {0, 0, 1.4}}};
  Molecule bad = h2;
  bad.atoms[1].Z = 104;
  CHECK_THROWS_AS(d4_dispersion(bad, pbe), std::invalid_argument);
  bad.atoms[1].Z = 0;
  CHECK_THROWS_AS(d4_coordination_numbers(bad), std::invalid_argument);
  Molecule same = h2;
  same.atoms[1].position = same.atoms[0].position;
  CHECK_THROWS_AS(d4_dispersion(same, pbe), std::invalid_argument);
  const D4Result none = d4_dispersion(Molecule{}, pbe);
  CHECK(none.energy == 0.0);
  CHECK(none.c6.empty());
  Molecule one;
  one.atoms = {{8, {0, 0, 0}}};
  one.charge = -1;
  CHECK(d4_dispersion(one, pbe).energy == 0.0);
}

TEST_CASE("d4: invariant under translation and rotation") {
  const double th = 0.7, ax[3] = {1 / std::sqrt(6.0), 2 / std::sqrt(6.0), -1 / std::sqrt(6.0)};
  double R[3][3];
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      const double K = (a == 0 && b == 1) ? -ax[2] : (a == 1 && b == 0) ? ax[2] : (a == 0 && b == 2) ? ax[1]
                     : (a == 2 && b == 0) ? -ax[1] : (a == 1 && b == 2) ? -ax[0] : (a == 2 && b == 1) ? ax[0] : 0.0;
      R[a][b] = (a == b ? std::cos(th) : 0.0) + std::sin(th) * K + (1 - std::cos(th)) * ax[a] * ax[b];
    }
  const double shift[3] = {3.1, -7.4, 12.25};
  const D4Parameters p = d4_parameters("pbe");
  for (const Json& c : refs()["cases"].arr) {
    const Molecule m = molecule_of(c);
    Molecule t = m;
    for (auto& at : t.atoms) {
      const auto q = at.position;
      for (int a = 0; a < 3; ++a) at.position[a] = R[a][0] * q[0] + R[a][1] * q[1] + R[a][2] * q[2] + shift[a];
    }
    INFO(c["name"].str);
    CHECK(std::abs(d4_dispersion(m, p).energy - d4_dispersion(t, p).energy) < kInvTol);
  }
}

TEST_CASE("d4: permuting the atoms leaves the energy and permutes C6, charges, CN") {
  const D4Parameters p = d4_parameters("b3lyp");
  for (const Json& c : refs()["cases"].arr) {
    const Molecule m = molecule_of(c);
    const std::size_t n = m.atoms.size();
    std::vector<std::size_t> perm(n);  // reversal, then a cyclic shift by 3: a fixed permutation
    for (std::size_t i = 0; i < n; ++i) perm[i] = (n - 1 - i + 3) % n;
    Molecule pm = m;
    for (std::size_t i = 0; i < n; ++i) pm.atoms[i] = m.atoms[perm[i]];
    const D4Result r0 = d4_dispersion(m, p), r1 = d4_dispersion(pm, p);
    double dev = 0;
    for (std::size_t i = 0; i < n; ++i) {
      dev = std::max({dev, std::abs(r1.cn[i] - r0.cn[perm[i]]), std::abs(r1.charges[i] - r0.charges[perm[i]])});
      for (std::size_t j = 0; j < n; ++j)
        dev = std::max(dev, std::abs(r1.c6[i * n + j] - r0.c6[perm[i] * n + perm[j]]) * 1e-3);
    }
    INFO(c["name"].str);
    CHECK(std::abs(r1.energy - r0.energy) < kInvTol);
    CHECK(dev < 1e-10);
  }
}

TEST_CASE("d4: gradient against central finite differences") {
  // every reference molecule (ions and heavy elements among them), two-body and with the three-body term
  const double h = 1e-4;
  double worst = 0;
  for (const Json& c : refs()["cases"].arr)
    for (const bool two : {true, false}) {
      const D4Parameters p = params_for("pbe", two);
      Molecule m = molecule_of(c);
      const D4Result res = d4_dispersion(m, p, m.charge, true);
      CHECK(res.energy == d4_dispersion(m, p).energy);
      REQUIRE(res.gradient.rows == m.atoms.size());
      double dev = 0, sum[3] = {};
      for (std::size_t a = 0; a < m.atoms.size(); ++a)
        for (int k = 0; k < 3; ++k) {
          const double x0 = m.atoms[a].position[k];
          const auto at = [&](double x) { return m.atoms[a].position[k] = x, d4_dispersion(m, p).energy; };
          const double fd = (8 * (at(x0 + h) - at(x0 - h)) - (at(x0 + 2 * h) - at(x0 - 2 * h))) / (12 * h);
          m.atoms[a].position[k] = x0;
          dev = std::max(dev, std::abs(fd - res.gradient(a, k)));
          sum[k] += res.gradient(a, k);
        }
      INFO(c["name"].str << (two ? " (two-body)" : "") << ": max |g - fd| = " << dev);
      CHECK(dev < 1e-9);
      for (const double s : sum) CHECK(std::abs(s) < 1e-12);
      worst = std::max(worst, dev);
    }
  MESSAGE("d4: largest deviation of a gradient from differences " << worst << " Eh/bohr");
}

TEST_CASE("d4: two atoms far apart reach the -C6/R^6 limit") {
  D4Parameters p = d4_parameters("pbe");
  p.s8 = 0.0;  // only the dipole-dipole term
  struct Pair { int za, zb; };
  for (const Pair pr : {Pair{2, 2}, Pair{6, 6}, Pair{1, 8}}) {
    Molecule m;
    m.atoms = {{pr.za, {0, 0, 0}}, {pr.zb, {0, 0, 50.0}}};
    const D4Result r = d4_dispersion(m, p);
    const double c6 = r.c6[1];
    const double limit = -c6 / std::pow(50.0, 6);
    INFO(pr.za << "-" << pr.zb << ": E = " << r.energy << ", -C6/R^6 = " << limit);
    CHECK(c6 > 0.0);
    CHECK(r.e3 == 0.0);
    // damping is (1 + (R0/R)^6)^-1 with R0 = a1 sqrt(3 r4r2 r4r2) + a2 ~ 6 bohr: a relative correction below 1e-5
    CHECK(r.energy == doctest::Approx(limit).epsilon(1e-5));
    CHECK(r.energy < 0.0);
  }
  // plausibility of the magnitude (no reference program): He-He C6 is about 1.46 Eh bohr^6
  Molecule he;
  he.atoms = {{2, {0, 0, 0}}, {2, {0, 0, 50.0}}};
  const double c6he = d4_dispersion(he, p).c6[1];
  CHECK(c6he > 1.3);
  CHECK(c6he < 1.6);
}

TEST_CASE("d4: the three-body term is switched by s9 and the charge only enters through the EEQ charges") {
  const Json& c = find_case("alanine");
  const Molecule m = molecule_of(c);
  D4Parameters p = d4_parameters("pbe");
  const D4Result full = d4_dispersion(m, p);
  p.s9 = 2.0;
  const D4Result twice = d4_dispersion(m, p);
  CHECK(twice.e2 == full.e2);
  CHECK(twice.e3 == doctest::Approx(2.0 * full.e3).epsilon(1e-14));
  CHECK(full.e3 > 0.0);  // ATM is repulsive for compact molecules
  p.s9 = 0.0;
  CHECK(d4_dispersion(m, p).energy == full.e2);

  const Molecule cat = molecule_of(find_case("nh4_cation"));
  const D4Result q1 = d4_dispersion(cat, d4_parameters("pbe"));
  const D4Result q0 = d4_dispersion(cat, d4_parameters("pbe"), 0.0);
  CHECK(std::accumulate(q1.charges.begin(), q1.charges.end(), 0.0) == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(std::accumulate(q0.charges.begin(), q0.charges.end(), 0.0) == doctest::Approx(0.0).epsilon(1e-9));
  CHECK(q1.energy != q0.energy);
}
