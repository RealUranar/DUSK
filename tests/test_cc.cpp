#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kEnergyTol = 1e-7;    // CCSD and (T) energies against pyscf
constexpr double kDipoleTol = 1e-5;    // CCSD density dipole against pyscf
constexpr double kFdTol = 5e-6;        // HeH+: density dipole against the finite-difference dE/dF
constexpr double kSymmTol = 1e-12;     // density symmetry
constexpr double kTraceTol = 1e-9;     // electron count
constexpr double kPathTol = 1e-8;      // RHF vs UHF energies

Options conv(bool uhf) {
  Options o = tight(uhf);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

Molecule oh() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }
Molecule water_mol() { return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1); }

std::array<double, 3> dipole(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  std::array<double, 3> mu{};
  for (int x = 0; x < 3; ++x) {
    Matrix M(n, n);
    std::copy(m.begin() + x * n * n, m.begin() + (x + 1) * n * n, M.a.begin());
    for (int s = 0; s < 2; ++s) mu[x] -= la::dot(D[s], M);
    for (const auto& a : mol.atoms) mu[x] += a.Z * a.position[x];
  }
  return mu;
}

// one SCF + CC run, kept for the several tests that look at it (stable addresses: SCF refers to the basis)
struct Run {
  Molecule mol;
  bite::Basis basis;
  SCF scf;
  Result hf;
  CCResult r;
  Run(Molecule m, bool uhf, const CCOptions& o)
      : mol(std::move(m)), basis(load_basis(mol, "def2-svp")), scf(mol, basis, conv(uhf)), hf(scf.run()) {
    REQUIRE(hf.converged);
    r = cc(scf, hf, o);
  }
};
Run& water_rhf() {
  static const std::unique_ptr<Run> r(new Run(water_mol(), false, {}));
  return *r;
}
Run& oh_uhf() {
  static const std::unique_ptr<Run> r(new Run(oh(), true, {}));
  return *r;
}

// one frozen core orbital per spin (O 1s)
Run& water_rhf_fc() {
  static const std::unique_ptr<Run> r(new Run(water_mol(), false, {.frozen_core = 1}));
  return *r;
}
Run& oh_uhf_fc() {
  static const std::unique_ptr<Run> r(new Run(oh(), true, {.frozen_core = 1}));
  return *r;
}

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}

// pyscf 2.15.1 (cc.CCSD + ccsd_t, ccsd_rdm with the Lambda equations, exact integrals, def2-SVP spherical, tightly
// converged; no frozen core, or frozen=1 with the frozen orbital filled in as doubly occupied in the density), made by
// tools/gen_cc_refs.py; the tolerances above were set before the comparison.
struct Ref {
  const char* label;
  double e_hf, e_ccsd, e_t;
  std::array<double, 3> mu;
};

void compare(const Run& run, const Ref& ref, const char* core = "no frozen core") {
  const CCResult& r = run.r;
  const auto mu = dipole(run.mol, run.basis, r.D);
  std::printf("cc PRINT %s, def2-svp, %s (%d amplitude, %d Lambda iterations)\n", ref.label, core, r.iterations, r.iterations_lambda);
  std::printf("cc PRINT   E_HF      %.10f  pyscf %.10f  diff %.2e\n", r.e_hf, ref.e_hf, r.e_hf - ref.e_hf);
  std::printf("cc PRINT   E_CCSD,c  %.10f  pyscf %.10f  diff %.2e\n", r.e_ccsd_corr, ref.e_ccsd, r.e_ccsd_corr - ref.e_ccsd);
  std::printf("cc PRINT   E_(T)     %.10f  pyscf %.10f  diff %.2e\n", r.e_triples, ref.e_t, r.e_triples - ref.e_t);
  for (int x = 0; x < 3; ++x)
    std::printf("cc PRINT   dipole[%d] %.10f  pyscf %.10f  diff %.2e\n", x, mu[x], ref.mu[x], mu[x] - ref.mu[x]);
  CHECK(std::abs(r.e_ccsd_corr - ref.e_ccsd) < kEnergyTol);
  CHECK(std::abs(r.e_triples - ref.e_t) < kEnergyTol);
  CHECK(r.e_triples < 0);
  for (int x = 0; x < 3; ++x) CHECK(std::abs(mu[x] - ref.mu[x]) < kDipoleTol);
}

}  // namespace

TEST_CASE("cc: water RHF against pyscf (CCSD, (T), density dipole)") {
  compare(water_rhf(), {"tests/ref/geom/water.xyz (RHF)", -75.9609698336, -0.2129908408, -0.0030095207, {0, 0, -0.79951681}});
}

TEST_CASE("cc: OH UHF against pyscf (CCSD, (T), density dipole)") {
  compare(oh_uhf(), {"OH, O at origin, H at (0,0,0.9697) A, doublet (UHF)", -75.3251084180, -0.1651718224, -0.0017769626, {0, 0, 0.68818437}});
}

TEST_CASE("cc: water RHF with one frozen core orbital against pyscf (CCSD, (T), density dipole)") {
  compare(water_rhf_fc(), {"tests/ref/geom/water.xyz (RHF)", -75.9609698336, -0.2107869100, -0.0029858588, {0, 0, -0.79917229}},
          "frozen_core = 1");
}

TEST_CASE("cc: OH UHF with one frozen core orbital per spin against pyscf (CCSD, (T), density dipole)") {
  compare(oh_uhf_fc(), {"OH, O at origin, H at (0,0,0.9697) A, doublet (UHF)", -75.3251084180, -0.1632829863, -0.0017542154, {0, 0, 0.68792906}},
          "frozen_core = 1");
}

TEST_CASE("cc: density is symmetric and conserves electrons") {
  for (const Run* run : {&water_rhf(), &oh_uhf(), &water_rhf_fc(), &oh_uhf_fc()}) {
    for (int s = 0; s < 2; ++s) {
      const Matrix& D = run->r.D[s];
      double asym = 0, tr = 0;
      for (std::size_t i = 0; i < D.rows; ++i)
        for (std::size_t j = 0; j < D.cols; ++j) {
          if (j < i) asym = std::max(asym, std::abs(D(i, j) - D(j, i)));
          tr += D(i, j) * run->scf.overlap()(i, j);
        }
      const int ne = s == 0 ? run->hf.wfn.nalpha : run->hf.wfn.nbeta;
      std::printf("cc PRINT density spin %d: asymmetry %.2e, trace - N = %.2e\n", s, asym, tr - ne);
      CHECK(asym < kSymmTol);
      CHECK(std::abs(tr - ne) < kTraceTol);
    }
  }
}

TEST_CASE("cc: RHF and UHF routes give the same energies for water") {
  const Run& rhf = water_rhf();
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(true));
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult u = cc(scf, hf, {.density = false});
  const double d1 = u.e_ccsd_corr - rhf.r.e_ccsd_corr, d2 = u.e_triples - rhf.r.e_triples;
  std::printf("cc PRINT water UHF route: E_CCSD,c %.10f (RHF %.10f, diff %.2e), E_(T) %.10f (RHF %.10f, diff %.2e)\n", u.e_ccsd_corr,
              rhf.r.e_ccsd_corr, d1, u.e_triples, rhf.r.e_triples, d2);
  CHECK(std::abs(d1) < kPathTol);
  CHECK(std::abs(d2) < kPathTol);
}

TEST_CASE("cc: one frozen core orbital makes the water correlation energy less negative") {
  Run& all = water_rhf();
  const CCResult fc = cc(all.scf, all.hf, {.frozen_core = 1, .triples = false, .density = false});
  std::printf("cc PRINT water frozen core: E_CCSD,c all %.10f, 1 frozen %.10f\n", all.r.e_ccsd_corr, fc.e_ccsd_corr);
  CHECK(fc.e_ccsd_corr > all.r.e_ccsd_corr);
  CHECK(fc.e_ccsd_corr < 0);
}

// HeH+ has two electrons: CCSD is full CI there, whose energy does not depend on the orbitals, so there is no orbital
// response and the unrelaxed density dipole is dE/dF (central differences, two step sizes, Richardson).
TEST_CASE("cc: HeH+ density dipole is the finite-difference derivative of the CCSD energy") {
  const Molecule mol = make_mol({{2, {0, 0, 0}}, {1, {0, 0, 0.774}}}, 1, 1);
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  const Result r0 = scf.run();
  REQUIRE(r0.converged);
  const CCResult c0 = cc(scf, r0, {.triples = false});
  const double mu = dipole(mol, basis, c0.D)[2];
  auto total = [&](double f) {
    scf.set_strength(p, f);
    const Result r = scf.run();
    REQUIRE(r.converged);
    return cc(scf, r, {.triples = false, .density = false}).e_ccsd;
  };
  auto central = [&](double h) { return -(total(h) - total(-h)) / (2 * h); };
  const double d1 = central(1e-3), d2 = central(5e-4), fd = (4 * d2 - d1) / 3;
  std::printf("cc PRINT HeH+ dipole z: density %.10f, FD(h=1e-3) %.10f, FD(5e-4) %.10f, Richardson %.10f, diff %.2e\n", mu, d1, d2, fd, mu - fd);
  CHECK(std::abs(mu - fd) < kFdTol);
}
