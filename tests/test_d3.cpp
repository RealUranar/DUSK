#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include "dusk/d3.hpp"

using namespace dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kEnergyTol = 1e-10;  // energy against simple-dftd3, Eh
constexpr double kGradTol = 1e-10;    // every gradient component against simple-dftd3, Eh/bohr
constexpr double kFdTol = 1e-8;       // every gradient component against central finite differences, Eh/bohr

struct D3RefRun {
  const char* functional;
  bool zero, atm;
  double energy;
  std::vector<double> gradient;
};
struct D3RefMolecule {
  const char* name;
  std::vector<int> Z;
  std::vector<double> xyz;
  std::vector<D3RefRun> runs;
};
struct D3RefTable {
  const char* functional;
  bool zero;
  double energy;
};

#include "ref/d3_ref.inc"

Molecule molecule_of(const D3RefMolecule& c) {
  Molecule m;
  for (std::size_t i = 0; i < c.Z.size(); ++i) m.atoms.push_back({c.Z[i], {c.xyz[3 * i], c.xyz[3 * i + 1], c.xyz[3 * i + 2]}});
  return m;
}

D3Parameters params_for(const std::string& functional, bool zero, bool atm) {
  D3Parameters p = d3_parameters(functional, zero ? D3Damping::zero : D3Damping::bj);
  if (atm) p.s9 = 1.0;
  return p;
}

}  // namespace

TEST_CASE("d3: energies and gradients against simple-dftd3 (28 molecules, BJ and zero damping, with and without ATM)") {
  REQUIRE(kD3RefMolecules.size() >= 25);
  double worst_e = 0, worst_g = 0;
  for (const D3RefMolecule& c : kD3RefMolecules) {
    const Molecule m = molecule_of(c);
    for (const D3RefRun& r : c.runs) {
      const D3Result res = d3_dispersion(m, params_for(r.functional, r.zero, r.atm), true);
      INFO(c.name << " " << r.functional << (r.zero ? " zero" : " bj") << (r.atm ? "+atm" : "") << ": E = " << res.energy
                  << " ref " << r.energy);
      CHECK(std::abs(res.energy - r.energy) < kEnergyTol);
      CHECK(std::abs(res.energy - res.e2 - res.e3) < 1e-15);
      if (!r.atm) CHECK(res.e3 == 0.0);
      worst_e = std::max(worst_e, std::abs(res.energy - r.energy));
      REQUIRE(res.gradient.rows == c.Z.size());
      double dg = 0;
      for (std::size_t k = 0; k < r.gradient.size(); ++k) dg = std::max(dg, std::abs(res.gradient.a[k] - r.gradient[k]));
      INFO("max gradient deviation " << dg);
      CHECK(dg < kGradTol);
      worst_g = std::max(worst_g, dg);
    }
  }
  MESSAGE("d3 vs simple-dftd3: max |dE| = " << worst_e << " Eh, max |dg| = " << worst_g << " Eh/bohr");
}

TEST_CASE("d3: every functional of the parameter table by name, water dimer (two-body)") {
  const D3RefMolecule* dimer = nullptr;
  for (const D3RefMolecule& c : kD3RefMolecules)
    if (std::string(c.name) == "water_dimer") dimer = &c;
  REQUIRE(dimer);
  // 249 = every BJ / zero set of d3_params.cpp (241) + 5 alias/case spellings x 2 - dsdblyp and slaterdirac zero,
  // which simple-dftd3 1.7.0 does not know under any name
  REQUIRE(kD3RefTable.size() == kD3RefTableSize);
  REQUIRE(kD3RefTableSize == 249);
  const Molecule m = molecule_of(*dimer);
  double worst = 0;
  for (const D3RefTable& t : kD3RefTable) {
    const double e = d3_dispersion(m, params_for(t.functional, t.zero, false)).energy;
    INFO(t.functional << (t.zero ? " zero" : " bj") << ": E = " << e << " ref " << t.energy);
    CHECK(std::abs(e - t.energy) < kEnergyTol);
    worst = std::max(worst, std::abs(e - t.energy));
  }
  MESSAGE("d3 parameter table: max |dE| = " << worst << " Eh over " << kD3RefTable.size() << " entries");
}

TEST_CASE("d3: gradient against central finite differences") {
  const double h = 1e-4;
  for (const char* name : {"alanine", "fe_co5", "uf6", "c_h20_crowded", "iodobenzene"}) {
    const D3RefMolecule* c = nullptr;
    for (const D3RefMolecule& x : kD3RefMolecules)
      if (std::string(x.name) == name) c = &x;
    REQUIRE(c);
    for (const D3RefRun& r : c->runs) {
      const D3Parameters p = params_for(r.functional, r.zero, r.atm);
      Molecule m = molecule_of(*c);
      const Matrix g = d3_dispersion(m, p, true).gradient;
      double worst = 0;
      for (std::size_t a = 0; a < m.atoms.size(); ++a)
        for (int k = 0; k < 3; ++k) {
          const double x0 = m.atoms[a].position[k];
          m.atoms[a].position[k] = x0 + h;
          const double ep = d3_dispersion(m, p).energy;
          m.atoms[a].position[k] = x0 - h;
          const double em = d3_dispersion(m, p).energy;
          m.atoms[a].position[k] = x0;
          worst = std::max(worst, std::abs((ep - em) / (2 * h) - g(a, k)));
        }
      INFO(name << " " << r.functional << (r.zero ? " zero" : " bj") << (r.atm ? "+atm" : "") << ": max |g - fd| = " << worst);
      CHECK(worst < kFdTol);
    }
  }
}

TEST_CASE("d3: parameter lookup and errors") {
  const D3Parameters bj = d3_parameters("PBE0", D3Damping::bj);
  CHECK(bj.damping == D3Damping::bj);
  CHECK(bj.a1 == 0.4145);
  CHECK(bj.s8 == 1.2177);
  CHECK(bj.a2 == 4.8593);
  CHECK(bj.s9 == 0.0);
  const D3Parameters zero = d3_parameters("b3lyp", D3Damping::zero);
  CHECK(zero.rs6 == 1.261);
  CHECK(zero.s8 == 1.703);
  CHECK(d3_parameters("bp86", D3Damping::bj).a1 == d3_parameters("bp", D3Damping::bj).a1);
  CHECK_THROWS_AS(d3_parameters("no-such-functional", D3Damping::bj), std::invalid_argument);
  CHECK_THROWS_AS(d3_parameters("r2scan", D3Damping::zero), std::invalid_argument);  // BJ only
  const std::vector<std::string> names = d3_functionals();
  CHECK(std::find(names.begin(), names.end(), "b2plyp") != names.end());

  Molecule m;
  m.atoms.push_back({104, {0, 0, 0}});
  CHECK_THROWS_AS(d3_dispersion(m, bj), std::invalid_argument);
  m.atoms = {{1, {0, 0, 0}}, {1, {0, 0, 0}}};
  CHECK_THROWS_AS(d3_dispersion(m, bj), std::invalid_argument);
  m.atoms.clear();
  CHECK(d3_dispersion(m, bj, true).energy == 0.0);
  m.atoms = {{18, {0, 0, 0}}};
  const D3Result one = d3_dispersion(m, bj, true);
  CHECK(one.energy == 0.0);
  CHECK(one.cn[0] == 0.0);
}
