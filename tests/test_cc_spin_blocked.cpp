// The spin-blocked coupled-cluster path of an unrestricted reference (src/post/cc_uhf.cpp, issue #12) against the
// spin-orbital path it replaces as the default (CCOptions::spin_adapted = false) and against pyscf. Both paths solve
// the same equations, so they must agree to the convergence of the iterations.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <string>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"
#include "core/timer.hpp"
#include "post/cc_internal.hpp"
#include "post/cc_ladder.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kPathEnergyTol = 1e-10;   // CCSD correlation energy and (T), spin-blocked minus spin-orbital
constexpr double kPathDensityTol = 1e-10;  // largest element of the AO density difference, each spin
constexpr double kRefEnergyTol = 1e-7;     // CCSD and (T) against pyscf (as in test_cc.cpp)
constexpr double kRefDipoleTol = 1e-5;     // dipole of the CCSD density against pyscf (as in test_cc.cpp)
constexpr double kTraceTol = 1e-9;         // electron count of each spin density

// pyscf 2.15.1, UCCSD + ccsd_t + solve_lambda + make_rdm1, def2-SVP spherical, exact integrals, tightly converged;
// frozen = n lowest orbitals per spin, filled in as occupied in the density. Recipe: tools/gen_cc_refs.py of issue #13.
struct Ref {
  double e_ccsd, e_t;
  std::array<double, 3> mu;
};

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

// Both paths on one UHF wavefunction; each is also compared with `ref` when there is one.
void compare_paths(const char* label, const Molecule& mol, const char* basis_name, int nfc, const Ref* ref = nullptr) {
  const auto basis = load_basis(mol, basis_name);
  Options o = tight(true);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  SCF scf(mol, basis, o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult a = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .spin_adapted = true});
  const CCResult b = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .spin_adapted = false});
  const double d_ccsd = a.e_ccsd_corr - b.e_ccsd_corr, d_t = a.e_triples - b.e_triples;
  double d_density = 0;
  for (int s = 0; s < 2; ++s) {
    REQUIRE(a.D[s].size() == b.D[s].size());
    for (std::size_t i = 0; i < a.D[s].size(); ++i) d_density = std::max(d_density, std::abs(a.D[s].a[i] - b.D[s].a[i]));
  }
  std::printf("cc PRINT spin-blocked vs spin-orbital, %s, %s, %d frozen: E_CCSD,c %.12f (diff %.2e), E_(T) %.12f (diff %.2e), "
              "density max diff %.2e; iterations %d/%d (spin-orbital %d/%d)\n",
              label, basis_name, nfc, a.e_ccsd_corr, d_ccsd, a.e_triples, d_t, d_density, a.iterations, a.iterations_lambda,
              b.iterations, b.iterations_lambda);
  CHECK(a.e_ccsd_corr < 0);
  CHECK(std::abs(d_ccsd) < kPathEnergyTol);
  CHECK(std::abs(d_t) < kPathEnergyTol);
  CHECK(d_density < kPathDensityTol);
  for (int s = 0; s < 2; ++s) {
    double tr = 0;
    for (std::size_t i = 0; i < a.D[s].size(); ++i) tr += a.D[s].a[i] * scf.overlap().a[i];
    CHECK(std::abs(tr - (s == 0 ? hf.wfn.nalpha : hf.wfn.nbeta)) < kTraceTol);
  }
  if (!ref) return;
  for (const CCResult* r : {&a, &b}) {
    const auto mu = dipole(mol, basis, r->D);
    std::printf("cc PRINT   %s against pyscf: E_CCSD,c diff %.2e, E_(T) diff %.2e, dipole diff %.2e %.2e %.2e\n",
                r == &a ? "spin-blocked" : "spin-orbital", r->e_ccsd_corr - ref->e_ccsd, r->e_triples - ref->e_t, mu[0] - ref->mu[0],
                mu[1] - ref->mu[1], mu[2] - ref->mu[2]);
    CHECK(std::abs(r->e_ccsd_corr - ref->e_ccsd) < kRefEnergyTol);
    CHECK(std::abs(r->e_triples - ref->e_t) < kRefEnergyTol);
    for (int x = 0; x < 3; ++x) CHECK(std::abs(mu[x] - ref->mu[x]) < kRefDipoleTol);
  }
}

Molecule oh() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }
Molecule from_file(const char* name, int charge, int mult) {
  return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/" + name, charge, mult);
}

const Ref kOh = {-0.1651718224, -0.0017769626, {0, 0, 0.68818437}};      // as in test_cc.cpp
const Ref kOhFc = {-0.1632829863, -0.0017542154, {0, 0, 0.68792906}};   // frozen = 1
const Ref kCh3 = {-0.1512384882, -0.0026713644, {0, 0, 0}};             // tests/ref/geom/ch3.xyz; planar, no dipole
const Ref kCh3Fc = {-0.1483916312, -0.0026290358, {0, 0, 0}};           // frozen = 1

}  // namespace

TEST_CASE("cc: spin-blocked equations reproduce the spin-orbital ones and pyscf, OH with a frozen core") {
  compare_paths("OH", oh(), "def2-svp", 1, &kOhFc);
}

// Quartet N with 1s and 2s frozen: three correlated alpha electrons and no beta one, so every block with a beta
// occupied index is empty and (T) has the all-alpha class only.
TEST_CASE("cc: spin-blocked equations with an empty beta occupied space, quartet N") {
  compare_paths("N quartet", make_mol({{7, {0, 0, 0}}}, 0, 4), "def2-svp", 2);
}

TEST_CASE("slow-cc: spin-blocked equations reproduce the spin-orbital ones and pyscf, OH, CH3 and NH3+") {
  compare_paths("OH", oh(), "def2-svp", 0, &kOh);
  compare_paths("CH3", from_file("ch3.xyz", 0, 2), "def2-svp", 0, &kCh3);
  compare_paths("CH3", from_file("ch3.xyz", 0, 2), "def2-svp", 1, &kCh3Fc);
  compare_paths("NH3+", from_file("nh3_cation.xyz", 1, 2), "def2-svp", 1);
}

// The spin-blocked path has neither triples_density nor frozen_orbital_perturbation: with spin_adapted left on, a UHF
// job with one of them must give the spin-orbital result (as the closed-shell case in test_cc_closed_shell.cpp).
TEST_CASE("cc: a UHF job with triples_density or frozen_orbital_perturbation is not run on the spin-blocked path") {
  const Molecule mol = oh();
  const auto basis = load_basis(mol, "sto-3g");
  SCF scf(mol, basis, tight(true));
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult plain = cc(scf, hf, {});
  const CCResult t = cc(scf, hf, {.triples_density = true});
  const CCResult t_so = cc(scf, hf, {.spin_adapted = false, .triples_density = true});
  double d_plain = 0, d_so = 0;  // the (T) part of the density; difference to the spin-orbital path
  for (int s = 0; s < 2; ++s)
    for (std::size_t i = 0; i < t.D[s].size(); ++i) {
      d_plain = std::max(d_plain, std::abs(t.D[s].a[i] - plain.D[s].a[i]));
      d_so = std::max(d_so, std::abs(t.D[s].a[i] - t_so.D[s].a[i]));
    }
  CHECK(d_plain > 1e-6);
  CHECK(d_so < kPathDensityTol);
  const std::size_t nbf = basis.nbf();
  Matrix V(nbf, nbf);
  for (std::size_t i = 0; i < nbf; ++i) V(i, i) = 1e-3;
  const CCResult p = cc(scf, hf, {.density = false, .frozen_orbital_perturbation = &V});
  const CCResult p_so = cc(scf, hf, {.spin_adapted = false, .density = false, .frozen_orbital_perturbation = &V});
  CHECK(std::abs(p.e_hf - plain.e_hf) > 1e-5);
  CHECK(std::abs(p.e_ccsd_corr - p_so.e_ccsd_corr) < kPathEnergyTol);
  CHECK(std::abs(p.e_triples - p_so.e_triples) < kPathEnergyTol);
  CHECK(std::abs(p.e_ccsd_corr - plain.e_ccsd_corr) > 1e-9);
}

// UHF <ab||cd> streamed from disk (Tape::stream_leaf, the six nonzero spin blocks from (ac|bd) rows): the same CCSD,
// (T) and density as with everything in memory. OH def2-SVP: memory_mb 9, the per-block route (main's needs about 14 MB)
// with (ac|bd) in memory, its ladder in one block and in several; then half of what (ac|bd) needs, but room for ovvv, vovv
// and vvvo (asserted); memory_mb 5.5: those three streamed from (ia|bc) packed in memory, nothing on disk (asserted);
// memory_mb 2: all from disk, (T) reads vovv from them. Tolerances of this file, fixed
// before the run.
TEST_CASE("cc: UHF CCSD(T) and density on the per-block route and with <ab||cd> streamed from disk equal the in-memory run") {
  const Molecule mol = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2);
  Options o = tight(true);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCOptions co{.conv_energy = 1e-13, .conv_residual = 1e-12};
  const CCResult a = cc(scf, hf, co);
  const std::size_t no[2] = {static_cast<std::size_t>(hf.wfn.nalpha), static_cast<std::size_t>(hf.wfn.nbeta)};
  const std::size_t nv[2] = {hf.wfn.nmo - no[0], hf.wfn.nmo - no[1]};
  const double vvvv = ccdetail::ccsd_uhf_vvvv_bytes(nv);
  REQUIRE(vvvv <= ccdetail::ccsd_uhf_vvvv_budget(no, nv, scf.options()));
  Options none = scf.options();
  none.memory_mb = 0;
  const double half = (vvvv / 2 - ccdetail::ccsd_uhf_vvvv_budget(no, nv, none)) / 1048576.0;
  for (const auto& [mb, pairs] : {std::pair<double, std::size_t>{9.0, 4096}, {9.0, 30}, {half, 4096}, {5.5, 4096}, {2.0, 4096}}) {
    scf.options().memory_mb = mb;
    ladder::block_pairs() = pairs;
    REQUIRE((vvvv <= ccdetail::ccsd_uhf_vvvv_budget(no, nv, scf.options())) == (mb == 9.0));
    REQUIRE(ccdetail::ccsd_uhf_ovvv_on_disk(no, nv, scf.options()) == (mb < 6));
    TimerTable tab;
    CCResult b;
    {
      TimerScope scope(tab);
      b = cc(scf, hf, co);
    }
    bool disk = false;
    for (const TimerEntry& e : tab.entries()) disk = disk || !std::strcmp(e.name, "post_mo_block_disk");
    CHECK(disk == (mb == half || mb == 2.0));
    ladder::block_pairs() = 4096;
    double dd = 0;
    for (int s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < a.D[s].a.size(); ++k) dd = std::max(dd, std::abs(a.D[s].a[k] - b.D[s].a[k]));
    MESSAGE("UHF memory_mb ", mb, ", in memory - streamed: CCSD ", a.e_ccsd_corr - b.e_ccsd_corr, ", (T) ",
            a.e_triples - b.e_triples, ", density ", dd);
    CHECK(std::abs(a.e_ccsd_corr - b.e_ccsd_corr) < kPathEnergyTol);
    CHECK(std::abs(a.e_triples - b.e_triples) < kPathEnergyTol);
    CHECK(dd < kPathDensityTol);
  }
}
