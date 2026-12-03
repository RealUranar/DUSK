// Orbital-relaxed CCSD and CCSD(T) densities (CCOptions::relaxed_density) against the finite-field derivative of the
// total energy: a homogeneous electric field is in the Hamiltonian during the SCF, so the orbitals respond, and
// -dE/dF must equal the dipole of the relaxed density. Central differences at two step sizes and their Richardson
// extrapolation; no other program is involved. Tolerance fixed before the implementation ran: 1e-7 a.u.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"
#include "dusk/perturbation.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

constexpr double kFdTol = 1e-7;     // a.u., dipole of the relaxed density along the field against -dE/dF
constexpr double kSymmTol = 1e-12;  // density symmetry
constexpr double kTraceTol = 1e-9;  // electron count
constexpr double kSameTol = 1e-8;   // density elements that must agree (two electrons; alpha and beta of RHF)

using Field = std::array<double, 3>;  // direction of the field; its strength is the step
const Field kTilted = {0.5, 0.25, 1.0};
// OH is a 2-Pi state: a field across the bond mixes its two degenerate components (the SCF does not converge there)
const Field kAlongZ = {0, 0, 1.0};

Options conv(bool uhf) {
  Options o = tight(uhf);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

Molecule oh() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }
Molecule water_mol() { return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1); }

// mu . F, nuclei included
double dipole_along(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D, const Field& kField) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  double mu = 0;
  for (int x = 0; x < 3; ++x) {
    Matrix M(n, n);
    std::copy(m.begin() + x * n * n, m.begin() + (x + 1) * n * n, M.a.begin());
    for (int s = 0; s < 2; ++s) mu -= kField[x] * la::dot(D[s], M);
    for (const auto& a : mol.atoms) mu += kField[x] * a.Z * a.position[x];
  }
  return mu;
}

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}

void check_shape(const SCF& scf, const Wavefunction& w, const std::array<Matrix, 2>& D) {
  for (int s = 0; s < 2; ++s) {
    REQUIRE(D[s].rows == scf.overlap().rows);
    double asym = 0;
    for (std::size_t i = 0; i < D[s].rows; ++i)
      for (std::size_t j = 0; j < i; ++j) asym = std::max(asym, std::abs(D[s](i, j) - D[s](j, i)));
    CHECK(asym < kSymmTol);
    CHECK(std::abs(la::dot(D[s], scf.overlap()) - (s == 0 ? w.nalpha : w.nbeta)) < kTraceTol);
  }
  if (!w.unrestricted) CHECK(max_diff(D[0], D[1]) < kSameTol);
}

// Largest |relaxed dipole - finite field| of the checks of one process, printed with every check.
double g_worst = 0;

// CCSD (ccsd) and/or CCSD(T) (triples) relaxed density of one system against the field derivative of e_ccsd / e_total.
// `relaxation_matters`: also demand that the unrelaxed density is off by far more than the tolerance.
void field_check(const char* name, const Molecule& mol, const char* basis_name, bool uhf, int nfc, bool ccsd, bool triples,
                 bool relaxation_matters, const Field& kField = kTilted) {
  const auto basis = load_basis(mol, basis_name);
  SCF scf(mol, basis, conv(uhf));
  const std::size_t p = scf.add_perturbation(electric_field(scf, kField), 0.0);
  const Result r0 = scf.run();
  REQUIRE(r0.converged);
  const CCOptions tight_cc{.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = triples};

  // analytic: index 0 CCSD, 1 CCSD(T)
  double rel[2] = {0, 0}, unrel[2] = {0, 0};
  for (int k = 0; k < 2; ++k) {
    if (!(k == 0 ? ccsd : triples)) continue;
    CCOptions o = tight_cc;
    o.triples_density = k == 1;
    o.relaxed_density = true;
    const CCResult c = cc(scf, r0, o);
    check_shape(scf, r0.wfn, c.D_relaxed);
    rel[k] = dipole_along(mol, basis, c.D_relaxed, kField);
    unrel[k] = dipole_along(mol, basis, c.D, kField);
  }

  auto energies = [&](double f) {
    scf.set_strength(p, f);
    const Result r = scf.run();
    REQUIRE(r.converged);
    CCOptions o = tight_cc;
    o.density = false;
    const CCResult c = cc(scf, r, o);
    return std::array<double, 2>{c.e_ccsd, c.e_total};
  };
  const double h = 4e-3;
  const auto p1 = energies(h), m1 = energies(-h), p2 = energies(h / 2), m2 = energies(-h / 2);
  scf.set_strength(p, 0.0);
  for (int k = 0; k < 2; ++k) {
    if (!(k == 0 ? ccsd : triples)) continue;
    const double d1 = -(p1[k] - m1[k]) / (2 * h), d2 = -(p2[k] - m2[k]) / h, fd = (4 * d2 - d1) / 3;
    g_worst = std::max(g_worst, std::abs(rel[k] - fd));
    std::printf("cc PRINT relaxed %s %s %s %s, %d frozen: FD(h=%.0e) %.10f, FD(h/2) %.10f, Richardson %.10f\n", k == 0 ? "CCSD" : "CCSD(T)",
                name, basis_name, uhf ? "UHF" : "RHF", nfc, h, d1, d2, fd);
    std::printf("cc PRINT   relaxed density %.10f (diff %.2e, vs FD(h/2) %.2e), unrelaxed density %.10f (diff %.2e); largest diff so far %.2e\n",
                rel[k], rel[k] - fd, rel[k] - d2, unrel[k], unrel[k] - fd, g_worst);
    CHECK(std::abs(rel[k] - fd) < kFdTol);
    if (relaxation_matters) CHECK(std::abs(unrel[k] - fd) > 100 * kFdTol);
  }
  if (ccsd && triples) {
    std::printf("cc PRINT   (T) part of the relaxed dipole %.3e\n", rel[1] - rel[0]);
    if (relaxation_matters) CHECK(std::abs(rel[1] - rel[0]) > 1000 * kFdTol);  // the check sees the (T) terms
  }
}

}  // namespace

// Two electrons: CCSD is full CI, whose energy does not depend on the orbitals. The orbital response must cancel.
TEST_CASE("cc: relaxed-density HeH+ equals the unrelaxed CCSD density") {
  const Molecule mol = make_mol({{2, {0, 0, 0}}, {1, {0, 0, 0.774}}}, 1, 1);
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CCResult c = cc(scf, r, {.conv_energy = 1e-13, .conv_residual = 1e-11, .triples = false, .relaxed_density = true});
  check_shape(scf, r.wfn, c.D_relaxed);
  const double d = std::max(max_diff(c.D[0], c.D_relaxed[0]), max_diff(c.D[1], c.D_relaxed[1]));
  std::printf("cc PRINT relaxed HeH+: largest |D_relaxed - D| %.2e\n", d);
  CHECK(d < kSameTol);
}

TEST_CASE("cc: relaxed-density water RHF STO-3G is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("water", water_mol(), "sto-3g", false, 0, true, true, false);
}

TEST_CASE("cc: relaxed-density OH UHF STO-3G frozen core is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("oh", oh(), "sto-3g", true, 1, true, true, false, kAlongZ);
}

// Issue #46: the orbital-invariant (T) (default) carries occupied-occupied and virtual-virtual blocks in the unrelaxed
// density and needs no canonical-orbital conditions; the canonical formula (triples_semicanonical = false) has neither
// and fixes those rotations instead. The relaxed densities must agree: this checks the blocks against the orbital
// gradient of the (T) energy (the W terms of cc_relaxed.cpp), which is computed without them.
TEST_CASE("cc: relaxed-density triples is the same for the invariant and the canonical (T) density") {
  constexpr double kTol = 1e-8;  // fixed before the run: both are the same derivative, converged to 1e-11
  struct Case {
    const char* name;
    Molecule mol;
    bool uhf;
    int nfc;
  };
  for (const Case& cs : {Case{"water", water_mol(), false, 0}, Case{"oh", oh(), true, 1}}) {
    const auto basis = load_basis(cs.mol, "def2-svp");  // STO-3G has (almost) no off-diagonal (T) blocks by symmetry
    SCF scf(cs.mol, basis, conv(cs.uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    CCOptions o{.frozen_core = cs.nfc, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples_density = true, .relaxed_density = true};
    const CCResult inv = cc(scf, r, o);
    o.triples_semicanonical = false;
    const CCResult can = cc(scf, r, o);
    const double d_rel = std::max(max_diff(inv.D_relaxed[0], can.D_relaxed[0]), max_diff(inv.D_relaxed[1], can.D_relaxed[1]));
    const double d_unrel = std::max(max_diff(inv.D[0], can.D[0]), max_diff(inv.D[1], can.D[1]));
    std::printf("cc PRINT relaxed %s def2-SVP %d frozen: largest |D_relaxed(invariant) - D_relaxed(canonical)| %.2e, unrelaxed D differ by %.2e\n",
                cs.name, cs.nfc, d_rel, d_unrel);
    CHECK(d_rel < kTol);
    CHECK(d_unrel > 100 * kTol);  // the unrelaxed densities differ: the check compares two different routes
  }
}

TEST_CASE("cc: relaxed-density options that do not fit are refused") {
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "sto-3g");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  CHECK_THROWS_AS(cc(scf, r, {.density = false, .relaxed_density = true}), std::invalid_argument);
  const Matrix V(basis.nbf(), basis.nbf());
  CHECK_THROWS_AS(cc(scf, r, {.frozen_orbital_perturbation = &V, .relaxed_density = true}), std::invalid_argument);
  // without the option nothing is built
  CHECK(cc(scf, r, {}).D_relaxed[0].a.empty());
}

TEST_CASE("slow-cc: relaxed-density water RHF is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("water", water_mol(), "def2-svp", false, 0, true, true, true);
}

TEST_CASE("slow-cc: relaxed-density water RHF frozen core is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("water", water_mol(), "def2-svp", false, 1, true, true, true);
}

TEST_CASE("slow-cc: relaxed-density OH UHF is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("oh", oh(), "def2-svp", true, 0, true, true, true, kAlongZ);
}

TEST_CASE("slow-cc: relaxed-density OH UHF frozen core is the field derivative of the CCSD and CCSD(T) energies") {
  field_check("oh", oh(), "def2-svp", true, 1, true, true, true, kAlongZ);
}

// Planar CH3 has (near-)degenerate e' orbital pairs: the canonical-orbital response of (T) must cope with them. Its
// dipole is zero by symmetry (to the 1e-8 of the rounded geometry), so this is a weak check of the density itself.
TEST_CASE("slow-cc: relaxed-density CH3 UHF frozen core is the field derivative of the CCSD(T) energy") {
  field_check("ch3", methyl(), "def2-svp", true, 1, false, true, false);
}
