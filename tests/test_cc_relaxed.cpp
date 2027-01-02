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

#include <omp.h>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"
#include "dusk/perturbation.hpp"
#include "post/cc_internal.hpp"
#include "post/cc_relaxed.hpp"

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

// The relaxed density on the spin-orbital equations: integral blocks of (2 nmo)^4 size and their derivatives. One whose
// estimate exceeds kRelaxedOverMemory (2) times memory_mb is refused with the memory it needs before the integrals and
// the CC iterations (with max_iter = 1 the iterations would end in "did not converge"); from half the estimate on it
// runs (over memory_mb, with a note), as NoSpherA2 passes half of the available memory as memory_mb. Relaxed CCSD(T) of
// an RHF reference takes the closed-shell route since AA4: spin_adapted = false asks for the spin orbitals.
TEST_CASE("cc: relaxed density that exceeds memory_mb is refused before the CC iterations") {
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "sto-3g");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CCOptions o{.max_iter = 1, .spin_adapted = false, .triples_density = true, .relaxed_density = true};
  auto message = [&] {
    try {
      cc(scf, r, o);
    } catch (const std::runtime_error& e) {
      return std::string(e.what());
    }
    return std::string("no exception");
  };
  scf.options().memory_mb = 0.25;
  const std::string refused = message();
  INFO(refused);
  const std::string over = "it runs with memory_mb >= ", within = "within memory_mb >= ";
  const std::size_t at = refused.find(over), at2 = refused.find(within);
  REQUIRE(at != std::string::npos);
  REQUIRE(at2 != std::string::npos);
  CHECK(refused.find("orbital-relaxed density needs about ") != std::string::npos);
  const double half = std::stod(refused.substr(at + over.size())), need = std::stod(refused.substr(at2 + within.size()));
  CHECK(need >= 2);
  CHECK(need < 100);  // water STO-3G: 14 spin orbitals, the 256 MB chunk cap is not reached
  CHECK(half == std::ceil(need / ccrelax::kRelaxedOverMemory));
  const std::string ran = "cc: the CCSD amplitude equations did not converge";
  scf.options().memory_mb = need;
  CHECK(message() == ran);
  scf.options().memory_mb = half;  // over memory_mb: runs with a note
  CHECK(message() == ran);
  scf.options().memory_mb = 0.98 * (need - 1) / ccrelax::kRelaxedOverMemory;  // need is rounded up to whole MB
  CHECK(message().find("orbital-relaxed density needs about ") != std::string::npos);
}

// The closed-shell route (RHF, no (T) density) has its own estimate (ccrelax::closed_shell_relaxed_bytes) and the same
// rule: refused above kRelaxedOverMemory times memory_mb with the memory it needs, runs from half of it on.
TEST_CASE("cc: closed-shell relaxed density that exceeds memory_mb is refused before the CC iterations") {
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  scf.options().scratch_dir = temp_dir().string();  // blocks on disk at small memory_mb: not the working directory
  for (const bool triples : {false, true}) {  // relaxed CCSD(T) takes this route too since AA4, with its own estimate
    CAPTURE(triples);
    scf.options().memory_mb = 8000;
    const CCOptions o{.max_iter = 1, .triples_density = triples, .relaxed_density = true};
    auto message = [&] {
      try {
        cc(scf, r, o);
      } catch (const std::runtime_error& e) {
        return std::string(e.what());
      }
      return std::string("no exception");
    };
    scf.options().memory_mb = 0.25;
    const std::string refused = message();
    INFO(refused);
    const std::string over = "it runs with memory_mb >= ", within = "within memory_mb >= ";
    const std::size_t at = refused.find(over), at2 = refused.find(within);
    REQUIRE(at != std::string::npos);
    REQUIRE(at2 != std::string::npos);
    CHECK(refused.find("closed-shell equations") != std::string::npos);
    const double half = std::stod(refused.substr(at + over.size())), need = std::stod(refused.substr(at2 + within.size()));
    // water def2-SVP: 5 occupied, 19 virtual orbitals
    CHECK(need == std::ceil(ccrelax::closed_shell_relaxed_bytes(r.wfn.nmo, 5, 19, triples) / 1048576.0));
    CHECK(half == std::ceil(need / ccrelax::kRelaxedOverMemory));
    const std::string ran = "cc: the CCSD amplitude equations did not converge";
    scf.options().memory_mb = half;  // over memory_mb: runs with a note
    CHECK(message() == ran);
    scf.options().memory_mb = 0.98 * (need - 1) / ccrelax::kRelaxedOverMemory;
    CHECK(message().find("closed-shell equations") != std::string::npos);
  }
  CHECK(ccrelax::closed_shell_relaxed_bytes(24, 5, 19, true) > ccrelax::closed_shell_relaxed_bytes(24, 5, 19, false));
}

// AE1: the relaxed density of a UHF reference runs on the spin blocks throughout (cc_uhf.cpp: one spin-blocked reverse
// pass with the integral leaves on gives gamma and W) and has its own estimate (ccrelax::uhf_relaxed_bytes) with the same
// rule: refused above kRelaxedOverMemory times memory_mb with the memory it needs, runs from half of it on. The estimate
// is far below that of the spin-orbital route it replaces (allyl def2-SVP counts: 0.29 for CCSD, 0.40 for CCSD(T)).
TEST_CASE("cc: UHF relaxed density on the spin blocks that exceeds memory_mb is refused before the CC iterations") {
  const Molecule mol = oh();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  scf.options().scratch_dir = temp_dir().string();
  const std::size_t n = r.wfn.nmo, o[2] = {5, 4}, v[2] = {n - 5, n - 4};  // OH: 5 alpha, 4 beta electrons
  for (const bool triples : {false, true}) {
    CAPTURE(triples);
    const CCOptions o1{.max_iter = 1, .triples_density = triples, .relaxed_density = true};
    auto message = [&] {
      try {
        cc(scf, r, o1);
      } catch (const std::runtime_error& e) {
        return std::string(e.what());
      }
      return std::string("no exception");
    };
    scf.options().memory_mb = 0.25;
    const std::string refused = message();
    INFO(refused);
    const std::string over = "it runs with memory_mb >= ", within = "within memory_mb >= ";
    const std::size_t at = refused.find(over), at2 = refused.find(within);
    REQUIRE(at != std::string::npos);
    REQUIRE(at2 != std::string::npos);
    CHECK(refused.find("spin-blocked equations") != std::string::npos);
    const double half = std::stod(refused.substr(at + over.size())), need = std::stod(refused.substr(at2 + within.size()));
    CHECK(need == std::ceil(ccrelax::uhf_relaxed_bytes(n, o, v, triples, o1.triples_semicanonical) / 1048576.0));
    CHECK(half == std::ceil(need / ccrelax::kRelaxedOverMemory));
    scf.options().memory_mb = half;  // over memory_mb: runs with a note
    CHECK(message() == "cc: the CCSD amplitude equations did not converge");
    scf.options().memory_mb = 0.98 * (need - 1) / ccrelax::kRelaxedOverMemory;
    CHECK(message().find("spin-blocked equations") != std::string::npos);
  }
  // allyl def2-SVP (67 orbitals, 12 alpha and 11 beta electrons): the spin blocks against the spin-orbital route
  const std::size_t ao[2] = {12, 11}, av[2] = {55, 56};
  for (const bool triples : {false, true}) {
    const double blocked = ccrelax::uhf_relaxed_bytes(67, ao, av, triples, true);
    const double so = ccrelax::relaxed_bytes(67, true, 23, 111, 0, triples);
    std::printf("cc PRINT relaxed UHF estimate allyl def2-SVP %s: spin blocks %.0f MB, spin orbitals %.0f MB\n",
                triples ? "CCSD(T)" : "CCSD", blocked / 1048576.0, so / 1048576.0);
    CHECK(blocked < 0.5 * so);
  }
}

// AB4: with spill = Never nothing goes to disk, so the estimate also counts the packed (ac|bd) and (ia|bc); spill Auto
// is unchanged, and cc() refuses with the larger need.
TEST_CASE("cc: closed-shell relaxed density with spill = Never counts the in-memory integral blocks in its estimate") {
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (const bool triples : {false, true}) {
    CAPTURE(triples);
    const double autob = ccrelax::closed_shell_relaxed_bytes(r.wfn.nmo, 5, 19, triples);
    const double never = ccrelax::closed_shell_relaxed_bytes(r.wfn.nmo, 5, 19, triples, true);
    CHECK(autob == ccrelax::closed_shell_relaxed_bytes(r.wfn.nmo, 5, 19, triples, false));
    CHECK(never - autob == doctest::Approx(ccdetail::ccsd_ovvv_bytes(5, 19) + ccdetail::ccsd_vvvv_bytes(19)));
    scf.options().scratch_dir = temp_dir().string();
    scf.options().memory_mb = 0.25;
    for (const Spill sp : {Spill::Auto, Spill::Never}) {
      scf.options().spill = sp;
      std::string msg;
      try {
        cc(scf, r, CCOptions{.max_iter = 1, .triples_density = triples, .relaxed_density = true});
      } catch (const std::runtime_error& e) {
        msg = e.what();
      }
      const std::string within = "within memory_mb >= ";
      const std::size_t at = msg.find(within);
      REQUIRE(at != std::string::npos);
      CHECK(std::stod(msg.substr(at + within.size())) == std::ceil((sp == Spill::Never ? never : autob) / 1048576.0));
    }
  }
}

// relaxed_density builds the symmetrised two-particle derivative and <tq||rs> a few q at a time (relaxed_chunk_cap, 256
// MB); these molecules fit one chunk. One q per chunk must give the same density up to rounding (the sum over q is split
// into other gemm calls): UHF with frozen core and the (T) part, and RHF.
TEST_CASE("cc: relaxed density built one q at a time equals the one-chunk build") {
  constexpr double kTol = 1e-13;  // rounding of the split sum, densities of order 1
  struct Case {
    const char* name;
    Molecule mol;
    const char* basis;
    bool uhf;
    int nfc;
    bool triples;
  };
  for (const Case& cs : {Case{"oh", oh(), "def2-svp", true, 1, true}, Case{"water", water_mol(), "sto-3g", false, 0, false}}) {
    const auto basis = load_basis(cs.mol, cs.basis);
    SCF scf(cs.mol, basis, conv(cs.uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const CCOptions o{.frozen_core = cs.nfc, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = cs.triples,
                      .triples_density = cs.triples, .relaxed_density = true};
    const CCResult one = cc(scf, r, o);
    const double cap = ccrelax::relaxed_chunk_cap();
    ccrelax::relaxed_chunk_cap() = 1;  // one q index per chunk
    CCResult many;
    try {
      many = cc(scf, r, o);
    } catch (...) {
      ccrelax::relaxed_chunk_cap() = cap;
      throw;
    }
    ccrelax::relaxed_chunk_cap() = cap;
    const double d = std::max(max_diff(one.D_relaxed[0], many.D_relaxed[0]), max_diff(one.D_relaxed[1], many.D_relaxed[1]));
    std::printf("cc PRINT relaxed %s %s: largest |D_relaxed(one q per chunk) - D_relaxed(one chunk)| %.2e\n", cs.name, cs.basis, d);
    CHECK(d < kTol);
  }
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

// Z1: the closed-shell (spin-adapted) pass of the relaxed density gives the Lagrangian derivatives gamma = sym(dL/df) and
// W_tp = dL/dU_tp through the integrals (cc_relaxed.cpp l.10) that the spin-orbital route gives summed over the spins.
// Both solve their own amplitude and Lambda equations (conv_residual 1e-12), so they agree to that, not to rounding.
// Tolerance fixed before the run: 1e-10.
namespace {
Molecule acetaldehyde() {
  return make_mol({{6, {0.0, 0.0, 0.0}}, {8, {0.0, 1.21, 0.0}}, {1, {0.942, -0.585, 0.0}}, {6, {-1.286, -0.792, 0.0}},
                   {1, {-2.144, -0.115, 0.0}}, {1, {-1.317, -1.440, 0.880}}, {1, {-1.317, -1.440, -0.880}}});
}

// triples (AA4): the relaxed CCSD(T) density, with the orbital-invariant (T) (semicanonical) or the canonical formula
void pieces_check(const char* name, const Molecule& mol, int nfc, bool tight_memory, bool triples = false, bool semicanonical = true) {
  constexpr double kPiecesTol = 1e-10;
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  CCOptions o{.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .relaxed_density = true};
  o.triples = triples, o.triples_density = triples, o.triples_semicanonical = semicanonical;
  const char* method = triples ? (semicanonical ? "CCSD(T)" : "CCSD(T) canonical-formula") : "CCSD";
  CCOptions o_so = o;
  o_so.spin_adapted = false;  // the spin-orbital route (cc() takes the closed-shell one for RHF since Z2)
  ccrelax::Pieces so;
  ccrelax::pieces_sink() = &so;
  CCResult so_res;
  try {
    so_res = cc(scf, r, o_so);
  } catch (...) {
    ccrelax::pieces_sink() = nullptr;
    throw;
  }
  ccrelax::pieces_sink() = nullptr;
  CCResult cs_res;
  const ccrelax::Pieces cs = ccdetail::closed_shell_relaxed_pieces(scf, r, o, &cs_res);
  double wmax = 0;
  for (double x : so.W.a) wmax = std::max(wmax, std::abs(x));
  const double dg = max_diff(so.gamma, cs.gamma), dw = max_diff(so.W, cs.W);
  std::printf("cc PRINT relaxed %s pieces %s nfc %d: |gamma cs - so| %.2e, |W cs - so| %.2e (max |W| %.2e), E %.2e\n", method, name,
              nfc, dg, dw, wmax, std::abs(so_res.e_total - cs_res.e_total));
  CHECK(wmax > 1e-3);
  CHECK(dg < kPiecesTol);
  CHECK(dw < kPiecesTol);
  // Z2: cc() routes the relaxed density of an RHF reference to the closed-shell equations (Z-vector from AO J/K builds)
  const CCResult cr = cc(scf, r, o);
  check_shape(scf, r.wfn, cr.D_relaxed);
  const double dd = std::max(max_diff(cr.D_relaxed[0], so_res.D_relaxed[0]), max_diff(cr.D_relaxed[1], so_res.D_relaxed[1]));
  const double drel = std::max(max_diff(cr.D_relaxed[0], cr.D[0]), max_diff(cr.D_relaxed[1], cr.D[1]));
  std::printf("cc PRINT relaxed %s density %s nfc %d: |D_relaxed cs - so| %.2e (relaxation %.2e), |D cs - so| %.2e, E %.2e\n", method,
              name, nfc, dd, drel, std::max(max_diff(cr.D[0], so_res.D[0]), max_diff(cr.D[1], so_res.D[1])),
              std::abs(so_res.e_total - cr.e_total));
  CHECK(drel > 1e-4);  // the orbital response is there
  CHECK(dd < kPiecesTol);
  CHECK(std::abs(so_res.e_total - cr.e_total) < kPiecesTol);
  if (triples) {  // the (T) terms are in: the relaxed CCSD density differs by far more than the tolerance
    CCOptions oc = o;
    oc.triples_density = false;
    const CCResult ccsd = cc(scf, r, oc);
    const double dt = std::max(max_diff(cr.D_relaxed[0], ccsd.D_relaxed[0]), max_diff(cr.D_relaxed[1], ccsd.D_relaxed[1]));
    std::printf("cc PRINT relaxed %s %s nfc %d: |D_relaxed CCSD(T) - CCSD| %.2e\n", method, name, nfc, dt);
    CHECK(dt > 1e4 * kPiecesTol);
  }
  if (!tight_memory) return;
  // (ia|bc), (ac|bd) and (q t|r s) on disk, W one q per chunk: the same pieces to the solver's convergence
  scf.options().memory_mb = 0.05;
  scf.options().scratch_dir = temp_dir().string();  // not the working directory: tests run in parallel there
  const std::size_t no = static_cast<std::size_t>(r.wfn.nalpha - nfc), nv = r.wfn.nmo - static_cast<std::size_t>(r.wfn.nalpha);
  REQUIRE(ccdetail::ccsd_ovvv_on_disk(no, nv, scf.options()));
  const double cap = ccrelax::relaxed_chunk_cap();
  ccrelax::relaxed_chunk_cap() = 1;
  ccrelax::Pieces disk;
  try {
    disk = ccdetail::closed_shell_relaxed_pieces(scf, r, o);
  } catch (...) {
    ccrelax::relaxed_chunk_cap() = cap;
    throw;
  }
  ccrelax::relaxed_chunk_cap() = cap;
  const double dg2 = max_diff(disk.gamma, cs.gamma), dw2 = max_diff(disk.W, cs.W);
  std::printf("cc PRINT relaxed pieces %s nfc %d on disk, one q per chunk: |gamma - in memory| %.2e, |W - in memory| %.2e\n", name,
              nfc, dg2, dw2);
  CHECK(dg2 < kPiecesTol);
  CHECK(dw2 < kPiecesTol);
}
}  // namespace

// Z1 named these "(gamma, W) equal the spin-orbital ones"; since Z2 they also compare the relaxed density cc() gives.
TEST_CASE("cc: closed-shell relaxed CCSD density equals the spin-orbital route (frozen core too)") {
  pieces_check("water", water_mol(), 0, true);
  pieces_check("water", water_mol(), 1, false);
}

// The closed-shell relaxed route of cc() on one thread and on several, and at half its estimate as memory_mb (the
// CCSD part plans within memory_mb less what the relaxed pass adds, so (ac|bd), (ia|bc) and the DIIS history go to disk
// and the pass reads (ia|bc) back whole; the integral rows of W on disk): the same density. Tolerances fixed before
// the run: 1e-12 for the thread counts (the same equations, rounding only), 1e-10 for the disk run (another order of
// the sums, amplitudes converged to 1e-12 as in pieces_check).
TEST_CASE("cc: closed-shell relaxed CCSD density on one thread and with the blocks on disk equals the default run") {
  const Molecule mol = water_mol();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CCOptions o{.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-12, .relaxed_density = true};
  const CCResult ref = cc(scf, r, o);
  check_shape(scf, r.wfn, ref.D_relaxed);
  auto diff = [&](const CCResult& c) {
    return std::max({max_diff(c.D_relaxed[0], ref.D_relaxed[0]), max_diff(c.D_relaxed[1], ref.D_relaxed[1]),
                     std::abs(c.e_ccsd - ref.e_ccsd)});
  };
  const int nt = omp_get_max_threads();
  omp_set_num_threads(1);
  CCResult one;
  try {
    one = cc(scf, r, o);
  } catch (...) {
    omp_set_num_threads(nt);
    throw;
  }
  omp_set_num_threads(nt);
  // water def2-SVP, one frozen core orbital: 4 occupied, 19 virtual orbitals
  const std::size_t no = 4, nv = 19;
  const double need = ccrelax::closed_shell_relaxed_bytes(r.wfn.nmo, no, nv);
  scf.options().memory_mb = std::ceil(need / 1048576.0) / ccrelax::kRelaxedOverMemory;
  scf.options().scratch_dir = temp_dir().string();  // not the working directory: tests run in parallel there
  {  // what cc_closed_shell leaves the CCSD part (memory_mb less the relaxed pass beyond the solver's own blocks)
    const double oo = double(no * no), vv = double(nv * nv), own = 8 * (37 * oo * vv + oo * oo + 2 * oo * double(no * nv));
    Options left = scf.options();
    left.memory_mb = std::max(0.0, left.memory_mb - (need - own) / 1048576.0);
    REQUIRE(ccdetail::ccsd_ovvv_on_disk(no, nv, left));
  }
  const CCResult disk = cc(scf, r, o);
  std::printf("cc PRINT closed-shell relaxed density water nfc 1: 1 against %d threads %.2e, memory_mb %.2f (blocks on disk) %.2e\n", nt,
              diff(one), scf.options().memory_mb, diff(disk));
  CHECK(diff(one) < 1e-12);
  CHECK(diff(disk) < 1e-10);
}

TEST_CASE("slow-cc: closed-shell relaxed CCSD density equals the spin-orbital route, CH3CHO (frozen core too)") {
  pieces_check("ch3cho", acetaldehyde(), 0, false);
  pieces_check("ch3cho", acetaldehyde(), 1, false);
}

// AA4: relaxed CCSD(T) of an RHF reference on the closed-shell route ((T) derivatives with respect to the integrals
// into W, the Fock ones into gamma, canonical-formula rotations in the closed-shell Z-vector step) against the
// spin-orbital route: pieces and density. Frozen core 1 also with the blocks on disk, W one q per chunk and the
// triples recomputed (memory_mb 0.05). Tolerance as Z1/Z2: 1e-10.
TEST_CASE("cc: closed-shell relaxed CCSD(T) density equals the spin-orbital route (frozen core too)") {
  pieces_check("water", water_mol(), 0, false, true);
  pieces_check("water", water_mol(), 1, true, true);
  pieces_check("water", water_mol(), 0, false, true, false);
}

TEST_CASE("slow-cc: closed-shell relaxed CCSD(T) density equals the spin-orbital route, CH3CHO (frozen core too)") {
  pieces_check("ch3cho", acetaldehyde(), 0, false, true);
  pieces_check("ch3cho", acetaldehyde(), 1, false, true);
}

// Z2: the closed-shell relaxed CCSD density against pyscf 2.15.1's (pyscf.grad.ccsd Gradients.rdm1_relaxed, its CPHF
// refined to a residual far below 1e-10; tools/gen_cc_relaxed_refs.py -> tests/ref/cc_relaxed_density.inc). Only AO-order
// and MO-phase independent quantities: energy, dipole, Tr(D h), natural occupations and |D_MO| of the alpha density.
// Tolerance fixed before the comparison: 1e-8 (as the DF-CCSD density against pyscf).
namespace {
struct RelaxedRef {
  const char* mol;
  int nfc;
  double e_hf, e_ccsd;
  std::array<double, 3> mu;
  double tr_h;
  std::vector<double> occ, abs_mo;
};

const std::vector<RelaxedRef>& relaxed_refs() {
  static const std::vector<RelaxedRef> r = {
#include "ref/cc_relaxed_density.inc"
  };
  return r;
}

void pyscf_check(const char* name, const Molecule& mol, int nfc) {
  constexpr double kPyscfTol = 1e-8;
  const RelaxedRef* rp = nullptr;
  for (const RelaxedRef& x : relaxed_refs())
    if (std::string(name) == x.mol && nfc == x.nfc) rp = &x;
  REQUIRE(rp != nullptr);
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CCResult c = cc(scf, r, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .relaxed_density = true});
  check_shape(scf, r.wfn, c.D_relaxed);
  const std::size_t n = basis.nbf();
  const auto m = bite::multipole(basis, {0, 0, 0}, 1);
  double dmu = 0;
  for (int x = 0; x < 3; ++x) {
    Matrix M(n, n);
    std::copy(m.begin() + x * n * n, m.begin() + (x + 1) * n * n, M.a.begin());
    double mu = 0;
    for (int s = 0; s < 2; ++s) mu -= la::dot(c.D_relaxed[s], M);
    for (const auto& a : mol.atoms) mu += a.Z * a.position[x];
    dmu = std::max(dmu, std::abs(mu - rp->mu[x]));
  }
  const double trh = la::dot(c.D_relaxed[0], scf.core_hamiltonian()) + la::dot(c.D_relaxed[1], scf.core_hamiltonian());
  const Matrix SC = la::gemm(scf.overlap(), false, r.wfn.C[0], false);
  const Matrix G = la::gemm(la::gemm(SC, true, c.D_relaxed[0], false), false, SC, false);  // alpha, MO basis
  std::vector<double> occ;
  la::eigh(G, occ);
  REQUIRE(occ.size() == rp->occ.size());
  REQUIRE(G.a.size() == rp->abs_mo.size());
  double docc = 0, dmo = 0;
  for (std::size_t k = 0; k < occ.size(); ++k) docc = std::max(docc, std::abs(occ[k] - rp->occ[k]));
  for (std::size_t k = 0; k < G.a.size(); ++k) dmo = std::max(dmo, std::abs(std::abs(G.a[k]) - rp->abs_mo[k]));
  const double de = std::abs(c.e_ccsd_corr - rp->e_ccsd);
  std::printf("cc PRINT relaxed vs pyscf %s nfc %d: E_HF diff %.2e, E_CCSD diff %.2e, dipole %.2e, Tr(D h) %.2e, occupations %.2e, "
              "|D_MO| %.2e\n",
              name, nfc, std::abs(r.energy - rp->e_hf), de, dmu, std::abs(trh - rp->tr_h), docc, dmo);
  CHECK(de < kPyscfTol);
  CHECK(dmu < kPyscfTol);
  CHECK(std::abs(trh - rp->tr_h) < kPyscfTol);
  CHECK(docc < kPyscfTol);
  CHECK(dmo < kPyscfTol);
}
}  // namespace

TEST_CASE("cc: closed-shell relaxed CCSD density equals pyscf's (water, frozen core 0 and 1)") {
  pyscf_check("water", water_mol(), 0);
  pyscf_check("water", water_mol(), 1);
}

TEST_CASE("slow-cc: closed-shell relaxed CCSD density equals pyscf's, CH3CHO (frozen core 0 and 1)") {
  pyscf_check("ch3cho", acetaldehyde(), 0);
  pyscf_check("ch3cho", acetaldehyde(), 1);
}

// AC1, AE1: the relaxed density of an unrestricted reference takes CCSD, (T), Lambda and (AE1) the reverse pass of the
// Lagrangian with the integral leaves on (gamma, W) from the spin blocks (cc_uhf.cpp), no spin-orbital CCSD tensor;
// spin_adapted = false keeps the spin-orbital iterations and reverse pass (the route before AC1). Both converged to
// residuals below 1e-12: the same densities and energies. Tolerance fixed before the run: 1e-10.
namespace {
Molecule ch2_triplet() { return make_mol({{6, {0, 0, 0}}, {1, {0, 0.991, 0.421}}, {1, {0, -0.991, 0.421}}}, 0, 3); }
Molecule no2() { return make_mol({{7, {0, 0, 0}}, {8, {0, 1.100, 0.464}}, {8, {0, -1.100, 0.464}}}, 0, 2); }

void blocked_vs_spin_orbital(const char* name, const Molecule& mol, const char* basis_name, int nfc, bool triples) {
  constexpr double kRouteTol = 1e-10;
  const auto basis = load_basis(mol, basis_name);
  SCF scf(mol, basis, conv(true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  CCOptions o{.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-12, .triples = triples};
  o.relaxed_density = true;
  o.triples_density = triples;
  const CCResult a = cc(scf, r, o);
  o.spin_adapted = false;
  const CCResult b = cc(scf, r, o);
  check_shape(scf, r.wfn, a.D_relaxed);
  double dr = 0, du = 0;
  for (int s = 0; s < 2; ++s) dr = std::max(dr, max_diff(a.D_relaxed[s], b.D_relaxed[s])), du = std::max(du, max_diff(a.D[s], b.D[s]));
  const double de = std::abs(a.e_total - b.e_total);
  std::printf("cc PRINT relaxed %s %s %s nfc %d, spin blocks vs spin orbitals: |D_relaxed| %.2e, |D| %.2e, |E| %.2e\n",
              triples ? "CCSD(T)" : "CCSD", name, basis_name, nfc, dr, du, de);
  CHECK(dr < kRouteTol);
  CHECK(du < kRouteTol);
  CHECK(de < kRouteTol);
}
}  // namespace

TEST_CASE("cc: UHF relaxed CCSD density from spin-blocked amplitudes equals the spin-orbital route (frozen core too)") {
  blocked_vs_spin_orbital("ch3", methyl(), "def2-svp", 0, false);
  blocked_vs_spin_orbital("ch3", methyl(), "def2-svp", 1, false);
  blocked_vs_spin_orbital("ch2 triplet", ch2_triplet(), "def2-svp", 1, false);
}

TEST_CASE("cc: UHF relaxed CCSD(T) density from spin-blocked amplitudes equals the spin-orbital route (frozen core too)") {
  blocked_vs_spin_orbital("oh", oh(), "def2-svp", 0, true);
  blocked_vs_spin_orbital("ch2 triplet", ch2_triplet(), "def2-svp", 1, true);
}

// AE1: the spin-blocked reverse pass and add_w (threaded integral rows, dgemm) on one thread give the default run's
// relaxed CCSD(T) density (OH def2-SVP, frozen core) to rounding. Tolerance fixed before the run: 1e-12.
TEST_CASE("cc: UHF relaxed CCSD(T) density on the spin blocks on one thread equals the default run") {
  const Molecule mol = oh();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, conv(true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CCOptions o{.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-12, .triples_density = true, .relaxed_density = true};
  const CCResult ref = cc(scf, r, o);
  const int nt = omp_get_max_threads();
  omp_set_num_threads(1);
  CCResult one;
  try {
    one = cc(scf, r, o);
  } catch (...) {
    omp_set_num_threads(nt);
    throw;
  }
  omp_set_num_threads(nt);
  const double d = std::max(max_diff(one.D_relaxed[0], ref.D_relaxed[0]), max_diff(one.D_relaxed[1], ref.D_relaxed[1]));
  std::printf("cc PRINT relaxed UHF CCSD(T) oh nfc 1 spin blocks: 1 against %d threads %.2e\n", nt, d);
  CHECK(d < 1e-12);
}

TEST_CASE("slow-cc: UHF relaxed CCSD and CCSD(T) density from spin-blocked amplitudes equals the spin-orbital route, NO2") {
  blocked_vs_spin_orbital("no2", no2(), "def2-svp", 0, false);
  blocked_vs_spin_orbital("no2", no2(), "def2-svp", 1, false);
  blocked_vs_spin_orbital("no2", no2(), "def2-svp", 1, true);
}
