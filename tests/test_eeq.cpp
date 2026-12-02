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

#include "dusk/eeq.hpp"

using namespace dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kRefTol = 1e-6;     // every charge against the reference program, e
constexpr double kSumTol = 1e-12;    // sum of the charges against the requested total charge
constexpr double kInvTol = 1e-10;    // translation, rotation, atom order

// minimal JSON reader (objects, arrays, numbers, strings) for tests/ref/eeq_ref.json
struct Json {
  double num = 0;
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
    } else {
      std::size_t used = 0;
      j.num = std::stod(s.substr(i), &used);
      i += used;
    }
    return j;
  }
};

Json load_refs() {
  std::ifstream in(std::string(DUSK_TEST_DIR) + "/ref/eeq_ref.json");
  REQUIRE_MESSAGE(in.good(), "tests/ref/eeq_ref.json missing");
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  Parser p{text};
  return p.value();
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

double sum(const std::vector<double>& v) { return std::accumulate(v.begin(), v.end(), 0.0); }

double maxdiff(const std::vector<double>& a, const std::vector<double>& b) {
  double d = 0;
  for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
  return d;
}

}  // namespace

TEST_CASE("eeq: charges against the reference program, 1e-6 e on every charge") {
  const Json ref = load_refs();
  REQUIRE(ref["cases"].arr.size() >= 15);
  double worst = 0;
  for (const Json& c : ref["cases"].arr) {
    const Molecule m = molecule_of(c);
    const std::vector<double> q = eeq_charges(m);
    REQUIRE(q.size() == c["q"].arr.size());
    std::vector<double> qref;
    for (const Json& v : c["q"].arr) qref.push_back(v.num);
    const double dev = maxdiff(q, qref);
    worst = std::max(worst, dev);
    INFO(c["name"].str << ": max |dq| = " << dev);
    CHECK(dev < kRefTol);
  }
  std::printf("eeq: largest deviation from the reference over all cases: %.3e e (%s)\n", worst, ref["program"].str.c_str());
}

TEST_CASE("eeq: charges sum to the total charge, also for a non-integer one") {
  const Json ref = load_refs();
  for (const Json& c : ref["cases"].arr) {
    const Molecule m = molecule_of(c);
    INFO(c["name"].str);
    CHECK(std::abs(sum(eeq_charges(m)) - m.charge) < kSumTol);
    CHECK(std::abs(sum(eeq_charges(m, 0.37)) - 0.37) < kSumTol);
  }
}

TEST_CASE("eeq: invariant under translation and rotation") {
  const Json ref = load_refs();
  // rotation by 0.7 rad about (1,2,-1)/sqrt(6) (Rodrigues), then a shift
  const double th = 0.7, ax[3] = {1 / std::sqrt(6.0), 2 / std::sqrt(6.0), -1 / std::sqrt(6.0)};
  double R[3][3];
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      const double K = (a == 0 && b == 1) ? -ax[2] : (a == 1 && b == 0) ? ax[2] : (a == 0 && b == 2) ? ax[1]
                     : (a == 2 && b == 0) ? -ax[1] : (a == 1 && b == 2) ? -ax[0] : (a == 2 && b == 1) ? ax[0] : 0.0;
      R[a][b] = (a == b ? std::cos(th) : 0.0) + std::sin(th) * K + (1 - std::cos(th)) * ax[a] * ax[b];
    }
  const double shift[3] = {3.1, -7.4, 12.25};
  for (const Json& c : ref["cases"].arr) {
    const Molecule m = molecule_of(c);
    Molecule t = m;
    for (auto& at : t.atoms) {
      const auto p = at.position;
      for (int a = 0; a < 3; ++a) at.position[a] = R[a][0] * p[0] + R[a][1] * p[1] + R[a][2] * p[2] + shift[a];
    }
    INFO(c["name"].str);
    CHECK(maxdiff(eeq_charges(m), eeq_charges(t)) < kInvTol);
  }
}

TEST_CASE("eeq: permuting the atoms permutes the charges") {
  const Json ref = load_refs();
  for (const Json& c : ref["cases"].arr) {
    const Molecule m = molecule_of(c);
    const std::size_t n = m.atoms.size();
    std::vector<std::size_t> perm(n);  // reversal, then a cyclic shift by 3: a fixed permutation
    for (std::size_t i = 0; i < n; ++i) perm[i] = (n - 1 - i + 3) % n;
    Molecule p = m;
    for (std::size_t i = 0; i < n; ++i) p.atoms[i] = m.atoms[perm[i]];
    const auto q0 = eeq_charges(m), q1 = eeq_charges(p);
    double dev = 0;
    for (std::size_t i = 0; i < n; ++i) dev = std::max(dev, std::abs(q1[i] - q0[perm[i]]));
    INFO(c["name"].str);
    CHECK(dev < kInvTol);
  }
}

TEST_CASE("eeq: coordination numbers, an isolated atom, errors") {
  // H2 at 1.4 bohr: CN of each H is one erf counting function (rcov(H) = 0.32 A * 4/3), then the soft cap
  const double rc = 2 * 0.32 * (4.0 / 3.0) * 1.8897261246257702;
  const double count = 0.5 * (1 + std::erf(-7.5 * (1.4 - rc) / rc));
  const double capped = std::log(1 + std::exp(8.0)) - std::log(1 + std::exp(8.0 - count));
  Molecule h2;
  h2.atoms = {{1, {0, 0, 0}}, {1, {0, 0, 1.4}}};
  const auto cn = eeq_coordination_numbers(h2);
  CHECK(cn[0] == doctest::Approx(capped).epsilon(1e-13));
  CHECK(cn[1] == cn[0]);
  CHECK(count > 0.9);

  Molecule far = h2;  // beyond the 25 bohr cutoff nothing is counted
  far.atoms[1].position = {0, 0, 30.0};
  CHECK(eeq_coordination_numbers(far)[0] == 0.0);

  Molecule one;
  one.atoms = {{8, {0, 0, 0}}};
  one.charge = -1;
  CHECK(eeq_charges(one)[0] == doctest::Approx(-1.0).epsilon(1e-14));

  CHECK(eeq_charges(Molecule{}).empty());
  Molecule bad = h2;
  bad.atoms[1].Z = 104;
  CHECK_THROWS_AS(eeq_charges(bad), std::invalid_argument);
  bad.atoms[1].Z = 0;
  CHECK_THROWS_AS(eeq_coordination_numbers(bad), std::invalid_argument);
  Molecule same = h2;
  same.atoms[1].position = same.atoms[0].position;
  CHECK_THROWS_AS(eeq_charges(same), std::invalid_argument);
}
