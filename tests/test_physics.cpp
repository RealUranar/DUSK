#include <cmath>

#include "doctest.h"

#include <gtoint/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"

using namespace molscf;
using namespace testing_molscf;

namespace {
double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}
}  // namespace

TEST_CASE("physics: water RHF, idempotency and electron count") {
  const auto mol = water();
  SCF scf(mol, load_basis(mol, "sto-3g"), tight());
  const Result r = scf.run();
  MESSAGE("water RHF/STO-3G E = ", r.energy, " in ", r.iterations, " iterations");
  REQUIRE(r.converged);
  const Matrix& S = scf.overlap();
  const Matrix& D = r.wfn.D[0];
  CHECK(max_diff(la::gemm(la::gemm(D, false, S, false), false, D, false), D) < 1e-9);
  double tr = 0;
  for (std::size_t i = 0; i < S.rows; ++i)
    for (std::size_t j = 0; j < S.cols; ++j) tr += D(i, j) * S(i, j);
  CHECK(tr == doctest::Approx(5.0).epsilon(1e-10));
  CHECK(la::dot(r.wfn.total_density(), S) == doctest::Approx(10.0).epsilon(1e-10));
}

TEST_CASE("physics: water RHF/def2-SVP energy") {
  const Result r = run(water(), "def2-svp", tight());
  MESSAGE("water RHF/def2-SVP E = ", r.energy, " in ", r.iterations, " iterations");
  CHECK(r.converged);
}

TEST_CASE("physics: rigid rotation and translation leave the energy unchanged") {
  const auto mol = water();
  const double ax[3] = {1.0 / 3, 2.0 / 3, 2.0 / 3}, th = 0.7, c = std::cos(th), s = std::sin(th);
  double R[3][3];  // Rodrigues
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const double cross = (i == j) ? 0 : ((j == (i + 1) % 3) ? -ax[3 - i - j] : ax[3 - i - j]);
      R[i][j] = c * (i == j) + (1 - c) * ax[i] * ax[j] + s * cross;
    }
  Molecule rot = mol;
  const double t[3] = {0.3, -0.2, 0.5};
  for (auto& a : rot.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = R[i][0] * p[0] + R[i][1] * p[1] + R[i][2] * p[2] + t[i];
  }
  const double e0 = run(mol, "def2-svp", tight()).energy, e1 = run(rot, "def2-svp", tight()).energy;
  MESSAGE("rotated - original = ", e1 - e0);
  CHECK(std::abs(e1 - e0) < 1e-9);
}

TEST_CASE("physics: UHF on singlet water equals RHF") {
  const Result a = run(water(), "def2-svp", tight()), b = run(water(), "def2-svp", tight(true));
  CHECK(b.converged);
  CHECK(std::abs(a.energy - b.energy) < 1e-8);
}

TEST_CASE("physics: methyl radical UHF/def2-SVP, <S^2>") {
  const auto mol = methyl();
  SCF scf(mol, load_basis(mol, "def2-svp"), tight(true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = r.wfn.nbf;
  auto occ = [&](int s, int k) {
    Matrix M(n, k);
    for (std::size_t i = 0; i < n; ++i)
      for (int j = 0; j < k; ++j) M(i, j) = r.wfn.C[s](i, j);
    return M;
  };
  const Matrix O = la::gemm(la::gemm(occ(0, r.wfn.nalpha), true, scf.overlap(), false), false, occ(1, r.wfn.nbeta), false);
  const double sz = 0.5 * (r.wfn.nalpha - r.wfn.nbeta), s2 = sz * (sz + 1) + r.wfn.nbeta - la::dot(O, O);
  MESSAGE("methyl UHF/def2-SVP E = ", r.energy, ", <S^2> = ", s2, ", ", r.iterations, " iterations");
  CHECK(s2 > 0.75);
  CHECK(s2 < 0.80);
}

TEST_CASE("physics: SAD and core guesses, incremental Fock, threads") {
  const auto mol = water();
  Options core = tight(), sad = tight();
  core.guess = Guess::Core;
  const Result rc = run(mol, "def2-svp", core), rs = run(mol, "def2-svp", sad);
  MESSAGE("iterations: core ", rc.iterations, ", SAD ", rs.iterations);
  CHECK(std::abs(rc.energy - rs.energy) < 1e-8);
  CHECK(rs.iterations <= rc.iterations);

  Options noinc = tight();
  noinc.incremental_fock = false;
  CHECK(std::abs(run(mol, "def2-svp", noinc).energy - rs.energy) < 1e-8);

  Options t1 = tight(), t8 = tight();
  t1.threads = 1, t8.threads = 8;
  CHECK(std::abs(run(mol, "def2-svp", t1).energy - run(mol, "def2-svp", t8).energy) < 1e-10);
}

TEST_CASE("physics: one-electron perturbation, finite difference equals Tr(D V)") {
  const auto mol = water();
  const auto basis = load_basis(mol, "sto-3g");
  const std::size_t n = basis.nbf();
  Matrix V(n, n);
  const auto mu = gtoint::multipole(basis, {0, 0, 0}, 1);
  std::copy(mu.begin() + 2 * n * n, mu.begin() + 3 * n * n, V.a.begin());  // z component

  SCF scf(mol, basis, tight());
  const Result r0 = scf.run();
  const double expect = la::dot(r0.wfn.total_density(), V);

  const std::size_t p = scf.add_perturbation(one_electron_perturbation(V), 0.0);
  const double h = 5e-4;
  scf.set_strength(p, h);
  const Result rp = scf.run();
  scf.set_strength(p, -h);
  const Result rm = scf.run();
  REQUIRE(rp.converged);
  REQUIRE(rm.converged);
  MESSAGE("dE/dh = ", (rp.energy - rm.energy) / (2 * h), ", Tr(DV) = ", expect, ", restart iterations ", rm.iterations);
  CHECK(std::abs((rp.energy - rm.energy) / (2 * h) - expect) < 1e-5);
  CHECK(rp.components.at("perturbation") != 0.0);
}
