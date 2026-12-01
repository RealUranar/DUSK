// The closed-shell (spin-adapted) coupled-cluster path against the spin-orbital one it replaces for restricted
// references (issue #12). Both solve the same equations, so they must agree to the convergence of the iterations.
#include <algorithm>
#include <cmath>
#include <cstdio>

#include "doctest.h"

#include "common.hpp"
#include "dusk/cc.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kEnergyTol = 1e-10;   // CCSD correlation energy and (T), closed-shell minus spin-orbital
constexpr double kDensityTol = 1e-9;   // largest element of the density difference

struct Diff {
  double ccsd, t, density;
};

Diff compare_paths(const Molecule& mol, const char* basis_name, int nfc) {
  const auto basis = load_basis(mol, basis_name);
  Options o = tight(false);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  SCF scf(mol, basis, o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult a = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .spin_adapted = true});
  const CCResult b = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .spin_adapted = false});
  Diff d{a.e_ccsd_corr - b.e_ccsd_corr, a.e_triples - b.e_triples, 0.0};
  for (int s = 0; s < 2; ++s) {
    REQUIRE(a.D[s].size() == b.D[s].size());
    for (std::size_t i = 0; i < a.D[s].size(); ++i) d.density = std::max(d.density, std::abs(a.D[s].a[i] - b.D[s].a[i]));
  }
  std::printf("cc PRINT closed-shell vs spin-orbital, %s, %d frozen: E_CCSD,c %.12f (diff %.2e), E_(T) %.12f (diff %.2e), "
              "density max diff %.2e; iterations %d/%d (spin-orbital %d/%d)\n",
              basis_name, nfc, a.e_ccsd_corr, d.ccsd, a.e_triples, d.t, d.density, a.iterations, a.iterations_lambda, b.iterations,
              b.iterations_lambda);
  CHECK(a.e_ccsd_corr < 0);
  CHECK(a.e_triples < 0);
  CHECK(std::abs(d.ccsd) < kEnergyTol);
  CHECK(std::abs(d.t) < kEnergyTol);
  CHECK(d.density < kDensityTol);
  return d;
}

Molecule from_file(const char* name) { return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/" + name, 0, 1); }

}  // namespace

TEST_CASE("cc: closed-shell equations reproduce the spin-orbital ones, water with a frozen core") {
  compare_paths(from_file("water.xyz"), "def2-svp", 1);
}

TEST_CASE("slow-cc: closed-shell equations reproduce the spin-orbital ones, water and CH3F") {
  compare_paths(from_file("water.xyz"), "def2-svp", 0);
  compare_paths(from_file("ch3f.xyz"), "def2-svp", 0);
  compare_paths(from_file("ch3f.xyz"), "def2-svp", 2);
}

TEST_CASE("cc: spin_adapted has no effect on an unrestricted reference") {
  const Molecule mol = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2);
  const auto basis = load_basis(mol, "sto-3g");
  SCF scf(mol, basis, tight(true));
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult a = cc(scf, hf, {.spin_adapted = true, .density = false}), b = cc(scf, hf, {.spin_adapted = false, .density = false});
  CHECK(std::abs(a.e_ccsd_corr - b.e_ccsd_corr) < 1e-12);  // the same code path twice
  CHECK(std::abs(a.e_triples - b.e_triples) < 1e-12);
}
