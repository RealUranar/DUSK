#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "dusk/cc.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/ecp.hpp"
#include "dusk/mp2.hpp"
#include "post/mo_integrals.hpp"

using namespace dusk;
using namespace testing_dusk;
namespace fs = std::filesystem;

namespace {

// tolerances, fixed before any number was seen
constexpr double kDipoleTol = 5e-6;     // relaxed-density dipole vs Richardson-extrapolated finite difference of E(F)
constexpr double kSymmTol = 1e-12;      // density symmetry
constexpr double kTraceTol = 1e-10;     // electron count of the unrelaxed density
constexpr double kOccTol = 1e-10;       // natural occupations outside [0, 1] per spin
constexpr double kPathTol = 1e-8;       // RHF vs UHF path: energies 1e-9, densities this
constexpr double kEnergyTol = 1e-9;
constexpr double kHeTol = 1e-8;         // two He atoms 50 A apart vs twice one atom
constexpr double kCoreTol = 1e-12;      // frozen-core occupation exactly 1

Options conv(bool uhf) {
  Options o = tight(uhf);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

Molecule oh() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }
Molecule from_file(const char* name, int mult = 1) {
  return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/" + name, 0, mult);
}

Matrix dipole_z_matrix(const bite::Basis& b) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  Matrix M(n, n);
  std::copy(m.begin() + 2 * n * n, m.begin() + 3 * n * n, M.a.begin());
  return M;
}

double dipole_z(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D) {
  double mu = 0;
  const Matrix Z = dipole_z_matrix(b);
  for (int s = 0; s < 2; ++s) mu -= la::dot(D[s], Z);
  for (const auto& a : mol.atoms) mu += a.Z * a.position[2];
  return mu;
}

// C^T S D S C: the density in the (orthonormal) MO basis of spin s
Matrix mo_density(const SCF& scf, const Result& r, const Matrix& D, int s) {
  const Matrix& C = r.wfn.C[r.wfn.unrestricted ? s : 0];
  const Matrix SDS = la::gemm(la::gemm(scf.overlap(), false, D, false), false, scf.overlap(), false);
  return la::gemm(la::gemm(C, true, SDS, false), false, C, false);
}

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}

double mp2_total(SCF& scf, std::size_t p, double f, int nfc, const bite::Basis* aux = nullptr) {
  scf.set_strength(p, f);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return mp2(scf, r, {.frozen_core = nfc, .relaxed = false, .aux_basis = aux}).e_total;
}

struct Dipoles {
  double relaxed, unrelaxed, fd;
};

// aux_name: RI-MP2 (MP2Options::aux_basis) for the density and every energy of the finite difference
Dipoles dipole_check(const Molecule& mol, const char* basis_name, bool uhf, int nfc, const char* aux_name = nullptr,
                     JKMethod jk = JKMethod::Auto) {
  const auto basis = load_basis(mol, basis_name);
  std::optional<bite::Basis> aux_set;
  if (aux_name != nullptr) aux_set.emplace(load_basis(mol, aux_name));
  const bite::Basis* aux = aux_set ? &*aux_set : nullptr;
  Options o = conv(uhf);
  o.jk = jk;
  SCF scf(mol, basis, o);
  if (jk == JKMethod::RI) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const MP2Result m = mp2(scf, r, {.frozen_core = nfc, .aux_basis = aux});
  Dipoles d;
  d.relaxed = dipole_z(mol, basis, m.D_relaxed);
  d.unrelaxed = dipole_z(mol, basis, m.D_unrelaxed);
  auto central = [&](double h) { return -(mp2_total(scf, p, h, nfc, aux) - mp2_total(scf, p, -h, nfc, aux)) / (2 * h); };
  const double d1 = central(1e-3), d2 = central(5e-4);
  d.fd = (4 * d2 - d1) / 3;
  std::printf("mp2 dipole check %s%s%s nfc=%d %s: relaxed %.8f unrelaxed %.8f FD(h=1e-3) %.8f FD(5e-4) %.8f Richardson %.8f "
              "relaxed - Richardson %.2e\n",
              basis_name, aux != nullptr ? " RI " : "", aux != nullptr ? aux_name : "", nfc, uhf ? "UHF" : "RHF", d.relaxed, d.unrelaxed,
              d1, d2, d.fd, d.relaxed - d.fd);
  return d;
}

void check_dipole(const Dipoles& d) {
  CHECK(std::abs(d.relaxed - d.fd) < kDipoleTol);
  // relaxation must matter, else the test would not test the Z-vector
  CHECK(std::abs(d.unrelaxed - d.fd) > 1e-4);
}

}  // namespace

TEST_CASE("mp2: relaxed density dipole is dE/dF, water RHF") { check_dipole(dipole_check(from_file("water.xyz"), "def2-svp", false, 0)); }
TEST_CASE("mp2: relaxed density dipole is dE/dF, water RHF frozen core") {
  check_dipole(dipole_check(from_file("water.xyz"), "def2-svp", false, 1));
}
TEST_CASE("mp2: relaxed density dipole is dE/dF, OH UHF") { check_dipole(dipole_check(oh(), "def2-svp", true, 0)); }
TEST_CASE("mp2: relaxed density dipole is dE/dF, OH UHF frozen core") { check_dipole(dipole_check(oh(), "def2-svp", true, 1)); }

// RI-MP2 (Z3): the relaxed density of the fitted energy; the finite differences use the same fitted energy
TEST_CASE("mp2: RI-MP2 relaxed density is the field derivative of the RI-MP2 energy (RHF, UHF, both with frozen core)") {
  check_dipole(dipole_check(from_file("water.xyz"), "def2-svp", false, 1, "def2-svp-rifit"));
  check_dipole(dipole_check(oh(), "def2-svp", true, 0, "def2-svp-rifit"));
  check_dipole(dipole_check(oh(), "def2-svp", true, 1, "def2-svp-rifit"));  // UHF frozen core: core-active rotations
  // RI-JK reference: its own J/K in the response
  check_dipole(dipole_check(from_file("water.xyz"), "def2-svp", false, 1, "def2-svp-rifit", JKMethod::RI));
  check_dipole(dipole_check(oh(), "def2-svp", true, 1, "def2-svp-rifit", JKMethod::RI));
  // COSX: the response takes the self-adjoint K without the overlap fit, not quite the derivative of the SCF's
  const Dipoles x = dipole_check(from_file("water.xyz"), "def2-svp", false, 1, "def2-svp-rifit", JKMethod::COSX);
  CHECK(std::abs(x.relaxed - x.fd) < 1e-4);
}

TEST_CASE("mp2: unrelaxed density is symmetric, conserves electrons, occupations in [0,1]") {
  struct Case { Molecule mol; bool uhf; };
  for (const auto& c : {Case{from_file("water.xyz"), false}, Case{oh(), true}}) {
    const auto basis = load_basis(c.mol, "def2-svp");
    SCF scf(c.mol, basis, conv(c.uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const MP2Result m = mp2(scf, r, {.relaxed = false});
    CHECK(m.e_corr < 0);
    CHECK(m.e_corr == doctest::Approx(m.e_same_spin + m.e_opposite_spin).epsilon(1e-14));
    double most_fractional = 0;
    for (int s = 0; s < 2; ++s) {
      const Matrix& D = m.D_unrelaxed[s];
      double asym = 0;
      for (std::size_t i = 0; i < D.rows; ++i)
        for (std::size_t j = 0; j < i; ++j) asym = std::max(asym, std::abs(D(i, j) - D(j, i)));
      CHECK(asym < kSymmTol);
      double tr = 0;
      for (std::size_t i = 0; i < D.rows; ++i)
        for (std::size_t j = 0; j < D.cols; ++j) tr += D(i, j) * scf.overlap()(i, j);
      CHECK(std::abs(tr - (s == 0 ? r.wfn.nalpha : r.wfn.nbeta)) < kTraceTol);
      std::vector<double> occ;
      la::eigh(mo_density(scf, r, D, s), occ);
      for (double o : occ) {
        CHECK(o > -kOccTol);
        CHECK(o < 1 + kOccTol);
        most_fractional = std::max(most_fractional, std::min(o, 1 - o));
      }
    }
    CHECK(most_fractional > 1e-4);  // the correlation part is not trivially zero
  }
}

TEST_CASE("mp2: RHF and UHF code paths agree for a closed shell") {
  const Molecule mol = from_file("water.xyz");
  const auto basis = load_basis(mol, "def2-svp");
  SCF rhf(mol, basis, conv(false)), uhf(mol, basis, conv(true));
  const Result rr = rhf.run(), ru = uhf.run();
  REQUIRE(rr.converged);
  REQUIRE(ru.converged);
  const MP2Result a = mp2(rhf, rr), b = mp2(uhf, ru);
  CHECK(std::abs(a.e_corr - b.e_corr) < kEnergyTol);
  CHECK(std::abs(a.e_same_spin - b.e_same_spin) < kEnergyTol);
  CHECK(std::abs(a.e_opposite_spin - b.e_opposite_spin) < kEnergyTol);
  for (int s = 0; s < 2; ++s) {
    CHECK(max_diff(a.D_unrelaxed[s], b.D_unrelaxed[s]) < kPathTol);
    CHECK(max_diff(a.D_relaxed[s], b.D_relaxed[s]) < kPathTol);
  }
  CHECK(max_diff(a.D_relaxed[0], a.D_relaxed[1]) < 1e-14);
  std::printf("mp2 RHF vs UHF water: dE %.2e, dD_unrel %.2e, dD_rel %.2e\n", std::abs(a.e_corr - b.e_corr),
              max_diff(a.D_unrelaxed[0], b.D_unrelaxed[0]), max_diff(a.D_relaxed[0], b.D_relaxed[0]));
}

TEST_CASE("mp2: two helium atoms 50 A apart give twice the atom") {
  const Molecule one = make_mol({{2, {0, 0, 0}}}), two = make_mol({{2, {0, 0, 0}}, {2, {0, 0, 50}}});
  double e[2];
  int k = 0;
  for (const Molecule* m : {&one, &two}) {
    SCF scf(*m, load_basis(*m, "def2-svp"), conv(false));
    const Result r = scf.run();
    REQUIRE(r.converged);
    e[k++] = mp2(scf, r, {.relaxed = false}).e_corr;
  }
  CHECK(e[0] < 0);
  CHECK(std::abs(e[1] - 2 * e[0]) < kHeTol);
  std::printf("mp2 He: %.10f, He2 at 50 A: %.10f, difference to twice the atom %.2e\n", e[0], e[1], e[1] - 2 * e[0]);
}

TEST_CASE("mp2: frozen core raises the energy and leaves the core occupation at 1") {
  struct Case { Molecule mol; bool uhf; };
  for (const auto& c : {Case{from_file("water.xyz"), false}, Case{oh(), true}}) {
    const auto basis = load_basis(c.mol, "def2-svp");
    SCF scf(c.mol, basis, conv(c.uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const MP2Result all = mp2(scf, r, {.relaxed = false}), fc = mp2(scf, r, {.frozen_core = 1, .relaxed = true});
    CHECK(fc.e_corr > all.e_corr + 1e-4);  // less correlation energy, and by more than noise
    CHECK(fc.e_corr < 0);
    for (const auto* D : {&fc.D_unrelaxed, &fc.D_relaxed}) {
      for (int s = 0; s < 2; ++s) {
        const Matrix M = mo_density(scf, r, (*D)[s], s);
        if (D == &fc.D_unrelaxed) {
          CHECK(std::abs(M(0, 0) - 1.0) < kCoreTol);
          for (std::size_t j = 1; j < M.cols; ++j) {
            CHECK(std::abs(M(0, j)) < kCoreTol);
            CHECK(std::abs(M(j, 0)) < kCoreTol);
          }
        }
      }
    }
    std::printf("mp2 frozen core (%s): E_corr all %.10f, 1 frozen %.10f\n", c.uhf ? "OH UHF" : "water RHF", all.e_corr, fc.e_corr);
  }
}

// pyscf 2.15.1 (mp.MP2 / UMP2 on RHF / UHF, exact integrals, conv_tol 1e-13), total energies without and with one
// frozen core orbital; run of 2026-11-30 on AKL007. The tolerance of 1e-8 Eh was set before the comparison.
TEST_CASE("mp2: total energies against pyscf") {
  struct Case { const char* label; Molecule mol; bool uhf; double pyscf[2]; };
  const Case cases[] = {
      {"tests/ref/geom/water.xyz (charge 0, singlet), RHF", from_file("water.xyz"), false, {-76.1646134815, -76.1621537164}},
      {"tests/ref/geom/ch3.xyz (charge 0, doublet), UHF", from_file("ch3.xyz", 2), true, {-39.6623023745, -39.6593031437}},
      {"OH, O at origin, H at (0,0,0.9697) A (charge 0, doublet), UHF", oh(), true, {-75.4757137461, -75.4736144598}}};
  for (const auto& c : cases) {
    const auto basis = load_basis(c.mol, "def2-svp");
    SCF scf(c.mol, basis, conv(c.uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    for (int nfc : {0, 1}) {
      const MP2Result m = mp2(scf, r, {.frozen_core = nfc, .relaxed = false});
      std::printf("mp2 PRINT %s, def2-svp, exact 4-centre integrals (threshold 1e-14), convergence 1e-13/1e-10, frozen core %d: "
                  "E_HF %.10f E_corr %.10f (SS %.10f OS %.10f) E_total %.10f\n",
                  c.label, nfc, m.e_hf, m.e_corr, m.e_same_spin, m.e_opposite_spin, m.e_total);
      INFO(c.label << ", frozen core " << nfc << ": DUSK - pyscf = " << m.e_total - c.pyscf[nfc]);
      CHECK(std::abs(m.e_total - c.pyscf[nfc]) < 1e-8);
    }
  }
}

// memory_mb too small for the AO tensor (water def2-SVP: 24^4 doubles = 2.65 MB, the AO route needs about two of them plus
// the MO blocks): CCSD's integrals come from bite::mo_eri without the AO tensor, the same energies (MP2 has its own
// smaller blocks, tested below). Tolerance fixed before the run: 1e-10.
TEST_CASE("mp2: memory_mb below the AO route takes bite's mo_eri, same CCSD, RHF and UHF") {
  constexpr double kRouteTol = 1e-10;
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? oh() : from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(uhf));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const CCOptions o{.triples = false, .density = false};
    const double e0 = cc(scf, hf, o).e_ccsd_corr;
    const std::size_t n = scf.basis().nbf();
    const double mo_bytes = (uhf ? 3.0 : 1.0) * n * n * n * n * 8;
    REQUIRE(ao_route(n, uhf ? 3 : 2, mo_bytes, scf.options()));  // default 8000 MB: the AO route above
    scf.options().memory_mb = uhf ? 5 : 4;  // MO blocks fit, AO route does not (OH: 19 functions, water: 24)
    REQUIRE_FALSE(ao_route(n, uhf ? 3 : 2, mo_bytes, scf.options()));
    REQUIRE(mo_bytes <= scf.options().memory_mb * 1048576.0);
    const double e1 = cc(scf, hf, o).e_ccsd_corr;
    MESSAGE((uhf ? "UHF" : "RHF"), " CCSD, AO route - mo_eri route: ", e0 - e1);
    CHECK(std::abs(e0 - e1) < kRouteTol);
  }
}

// V3: MOSource with its AO tensor transforms a block whose first two quarter steps hold more than the result in batches
// of the first index (each batch its rows of the result). Water def2-SVP (24 functions), C1 with 75 columns and C2..C4
// with 3 (arbitrary numbers, not orbitals): intermediates 576 times the result, so 2 batches (38 + 37 columns), against
// mo_eri's one transform of the same AO tensor. Tolerance fixed before the run: 1e-12 of the largest element.
TEST_CASE("mp2: MOSource's batched transform from its AO tensor equals the one-pass transform") {
  const Molecule mol = from_file("water.xyz");
  const bite::Basis basis = load_basis(mol, "def2-svp");
  const Options opt;
  const std::size_t nb = basis.nbf();
  auto fill = [&](std::size_t cols, double seed) {
    Matrix C(nb, cols);
    for (std::size_t r = 0; r < nb; ++r)
      for (std::size_t c = 0; c < cols; ++c) C(r, c) = std::sin(seed + 0.37 * r + 1.13 * c);
    return C;
  };
  const Matrix C1 = fill(75, 0.1), C2 = fill(3, 0.7), C3 = fill(3, 1.9), C4 = fill(3, 2.3);
  const MOSource source(basis, opt, 0.0);
  REQUIRE(source.ao_route());
  const std::vector<double> a = source(C1, C2, C3, C4), b = mo_eri(basis, opt, C1, C2, C3, C4);
  REQUIRE(a.size() == b.size());
  double dev = 0, big = 0;
  for (std::size_t k = 0; k < a.size(); ++k) dev = std::max(dev, std::abs(a[k] - b[k])), big = std::max(big, std::abs(b[k]));
  MESSAGE("batched - one pass: ", dev, " (largest element ", big, ")");
  CHECK(big > 0);
  CHECK(dev <= 1e-12 * big);
}

// MP2's integral blocks (p q | j b) on disk (MOBlock: bite::mo_eri_half to a scratch file, first index in batches): the
// same block as in memory, and the same MP2. Tolerances fixed before the run: elements 1e-12, energies and densities 1e-10.
TEST_CASE("mp2: integral blocks on disk equal the ones in memory, same MP2 energies and densities, RHF and UHF") {
  {
    const Molecule mol = from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(false));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const Matrix& C = hf.wfn.C[0];
    const std::size_t nbf = C.rows, no = static_cast<std::size_t>(hf.wfn.nalpha);
    Matrix Co(nbf, no), Cv(nbf, C.cols - no);
    for (std::size_t r = 0; r < nbf; ++r)
      for (std::size_t c = 0; c < C.cols; ++c) (c < no ? Co(r, c) : Cv(r, c - no)) = C(r, c);
    MOBlock mem(scf.basis(), scf.options(), 1e12, C, C, Co, Cv);
    MOBlock disk(scf.basis(), scf.options(), 64.0 * mem.row_size(), C, C, Co, Cv);  // a budget of a few rows
    REQUIRE_FALSE(mem.on_disk());
    REQUIRE(disk.on_disk());
    REQUIRE(disk.rows() == mem.rows());
    double dev = 0;
    std::vector<double> a(mem.rows() * mem.row_size());
    std::copy_n(mem.rows_at(0, mem.rows()), a.size(), a.begin());
    for (std::size_t p = 0; p < disk.rows(); p += 3) {
      const std::size_t np = std::min<std::size_t>(3, disk.rows() - p);
      const double* b = disk.rows_at(p, np);
      for (std::size_t x = 0; x < np * disk.row_size(); ++x) dev = std::max(dev, std::abs(b[x] - a[p * disk.row_size() + x]));
    }
    MESSAGE("MOBlock (nn|ov) water: max |disk - memory| = ", dev);
    CHECK(dev < 1e-12);
    // (vv|nn), (ov|nn): the last pair symmetric, half of it on disk; two blocks from one pass
    std::vector<MOBlock> half = MOBlock::on_disk(scf.basis(), scf.options(), 4e4, {{&Cv, &Cv}, {&Co, &Cv}}, C, C);
    for (int k = 0; k < 2; ++k) {
      MOBlock full(scf.basis(), scf.options(), 1e12, k ? Co : Cv, Cv, C, C);
      REQUIRE(half[k].on_disk());
      REQUIRE(half[k].row_size() == full.row_size());
      dev = 0;
      for (std::size_t p = 0; p < full.rows(); p += 3) {
        const std::size_t np = std::min<std::size_t>(3, full.rows() - p);
        const double *x = half[k].rows_at(p, np), *y = full.rows_at(p, np);
        for (std::size_t i = 0; i < np * full.row_size(); ++i) dev = std::max(dev, std::abs(x[i] - y[i]));
      }
      CHECK(dev < 1e-12);
    }
    // more than any disk has: refused before the integrals, not held in memory
    const Matrix huge(nbf, 5000);
    std::string what;
    try {
      MOBlock::on_disk(scf.basis(), scf.options(), 1e6, {{&huge, &huge}}, huge, huge);
    } catch (const std::runtime_error& e) {
      what = e.what();
    }
    CHECK(what.find("scratch space needed") != std::string::npos);
  }
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? oh() : from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(uhf));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const MP2Result a = mp2(scf, hf);
    scf.options().memory_mb = 0.5;  // the (nn|ov) blocks (0.44 MB water, less for OH) (as rows of j) do not fit what is left
    const MP2Result b = mp2(scf, hf);
    MESSAGE((uhf ? "UHF" : "RHF"), " MP2 e_corr, in memory - on disk: ", a.e_corr - b.e_corr);
    CHECK(std::abs(a.e_corr - b.e_corr) < 1e-10);
    for (int s = 0; s < 2; ++s) {
      CHECK(max_diff(a.D_unrelaxed[s], b.D_unrelaxed[s]) < 1e-10);
      CHECK(max_diff(a.D_relaxed[s], b.D_relaxed[s]) < 1e-10);
    }
  }
}

// MP2 makes its amplitudes per occupied j from the rows of j of one integral block at a time (MOBlock::Rows::Third) and
// never stores them whole. Checked: the row layout against the plain block (in memory and on disk); energies and the
// unrelaxed density against a reference that stores every amplitude from the full MO integrals (mo_integrals), frozen
// core 1, in memory and at a memory_mb that puts each block on disk and reads it one row at a time; the relaxed density
// and the energy-only route (density = false) in memory vs that memory_mb. Tolerances fixed before the run: block
// elements 1e-12, energies and densities 1e-10.
TEST_CASE("mp2: batched amplitudes equal stored ones at a small memory_mb") {
  constexpr double kElTol = 1e-12, kTol = 1e-10;
  {
    const Molecule mol = from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(false));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const Matrix& C = hf.wfn.C[0];
    const std::size_t nbf = C.rows, n = C.cols, no = static_cast<std::size_t>(hf.wfn.nalpha), nv = n - no;
    Matrix Co(nbf, no), Cv(nbf, nv);
    for (std::size_t r = 0; r < nbf; ++r)
      for (std::size_t c = 0; c < n; ++c) (c < no ? Co(r, c) : Cv(r, c - no)) = C(r, c);
    MOBlock plain(scf.basis(), scf.options(), 1e12, C, C, Co, Cv);
    MOBlock mem(scf.basis(), scf.options(), 1e12, C, C, Co, Cv, MOBlock::Rows::Third);
    MOBlock disk(scf.basis(), scf.options(), 64.0 * mem.row_size(), C, C, Co, Cv, MOBlock::Rows::Third);  // a few p per pass
    REQUIRE_FALSE(mem.on_disk());
    REQUIRE(disk.on_disk());
    REQUIRE(mem.rows() == no);
    REQUIRE(disk.rows() == no);
    REQUIRE(mem.row_size() == n * n * nv);
    std::vector<double> a(plain.rows() * plain.row_size());  // [p][q][j][b]
    std::copy_n(plain.rows_at(0, plain.rows()), a.size(), a.begin());
    double dev_mem = 0, dev_disk = 0;
    for (std::size_t j = 0; j < no; ++j) {
      const double* rm = mem.rows_at(j, 1);
      const double* rd = disk.rows_at(j, 1);
      for (std::size_t pq = 0; pq < n * n; ++pq)
        for (std::size_t b = 0; b < nv; ++b) {
          const double ref = a[(pq * no + j) * nv + b];
          dev_mem = std::max(dev_mem, std::abs(rm[pq * nv + b] - ref));
          dev_disk = std::max(dev_disk, std::abs(rd[pq * nv + b] - ref));
        }
    }
    MESSAGE("MOBlock rows of j, water: max |memory - plain| = ", dev_mem, ", max |disk - plain| = ", dev_disk);
    CHECK(dev_mem < kElTol);
    CHECK(dev_disk < kElTol);
  }
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? oh() : from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(uhf));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const Wavefunction& w = hf.wfn;
    constexpr int nfc = 1;
    // reference: every amplitude stored, T[s][o][i][j][a][b] with i, a of spin s and j, b of spin o
    const MOIntegrals mo = mo_integrals(scf.basis(), w, scf.options());
    const int n = static_cast<int>(w.nmo), no[2] = {w.nalpha, w.nbeta};
    auto eps = [&](int s, int p) { return w.eps[w.unrestricted ? s : 0][static_cast<std::size_t>(p)]; };
    double e_ss = 0, e_os = 0;
    std::vector<double> T[2][2];
    for (int s = 0; s < 2; ++s)
      for (int o = 0; o < 2; ++o) {
        const int ni = no[s] - nfc, nj = no[o] - nfc, va = n - no[s], vb = n - no[o];
        T[s][o].assign(static_cast<std::size_t>(ni) * nj * va * vb, 0.0);
        std::size_t x = 0;
        for (int i = nfc; i < no[s]; ++i)
          for (int j = nfc; j < no[o]; ++j)
            for (int a = no[s]; a < n; ++a)
              for (int b = no[o]; b < n; ++b, ++x) {
                const double d = eps(s, i) + eps(o, j) - eps(s, a) - eps(o, b);
                const double g = mo(s, o, i, a, j, b) - (s == o ? mo(s, s, i, b, j, a) : 0.0);
                T[s][o][x] = g / d;
                (s == o ? e_ss : e_os) += (s == o ? 0.25 : 0.5) * g * g / d;
              }
      }
    std::array<Matrix, 2> Dref;
    for (int s = 0; s < 2; ++s) {
      Matrix P(n, n);
      for (int p = 0; p < no[s]; ++p) P(p, p) = 1.0;
      for (int o = 0; o < 2; ++o) {
        const double wt = s == o ? 0.5 : 1.0;
        const int ni = no[s] - nfc, nj = no[o] - nfc, va = n - no[s], vb = n - no[o];
        auto t = [&](int i, int j, int a, int b) { return T[s][o][((static_cast<std::size_t>(i) * nj + j) * va + a) * vb + b]; };
        for (int i = 0; i < ni; ++i)
          for (int k = 0; k < ni; ++k)
            for (int j = 0; j < nj; ++j)
              for (int a = 0; a < va; ++a)
                for (int b = 0; b < vb; ++b) P(nfc + i, nfc + k) -= wt * t(i, j, a, b) * t(k, j, a, b);
        for (int a = 0; a < va; ++a)
          for (int c = 0; c < va; ++c)
            for (int i = 0; i < ni; ++i)
              for (int j = 0; j < nj; ++j)
                for (int b = 0; b < vb; ++b) P(no[s] + a, no[s] + c) += wt * t(i, j, a, b) * t(i, j, c, b);
      }
      const Matrix& C = w.C[w.unrestricted ? s : 0];
      Dref[s] = la::gemm(la::gemm(C, false, P, false), false, C, true);
    }
    const MP2Options eo{.frozen_core = nfc, .relaxed = false, .density = false};
    const MP2Result a = mp2(scf, hf, {.frozen_core = nfc});
    const MP2Result a0 = mp2(scf, hf, eo);
    scf.options().memory_mb = 0.05;  // less than the per-row working set: every block on disk, read one row at a time
    const MP2Result b = mp2(scf, hf, {.frozen_core = nfc});
    const MP2Result b0 = mp2(scf, hf, eo);
    MESSAGE((uhf ? "UHF" : "RHF"), " MP2 e_corr: stored - in memory ", e_ss + e_os - a.e_corr, ", in memory - on disk ",
            a.e_corr - b.e_corr);
    for (const MP2Result* r : {&a, &a0, &b, &b0}) {
      CHECK(std::abs(r->e_same_spin - e_ss) < kTol);
      CHECK(std::abs(r->e_opposite_spin - e_os) < kTol);
    }
    for (int s = 0; s < 2; ++s) {
      CHECK(max_diff(a.D_unrelaxed[s], Dref[s]) < kTol);
      CHECK(max_diff(b.D_unrelaxed[s], Dref[s]) < kTol);
      CHECK(max_diff(a.D_relaxed[s], b.D_relaxed[s]) < kTol);
    }
  }
}

// Scratch files of the MP2 integral blocks (MOBlock::on_disk, several blocks per pass): made in scratch_dir and nowhere
// else, removed when the blocks go, also when MP2 throws while some blocks of a group are still waiting on disk (fault
// injected into the amplitude loop of the first block of UHF MP2 with the density: its partner block is on disk then); a
// missing scratch_dir or spill = Never holds the blocks in memory with the same energy. Tolerance fixed before the run:
// 1e-10 in the energy (route differences are rounding).
TEST_CASE("mp2: scratch files only in scratch_dir and removed after the run and after an exception") {
  const fs::path dir = temp_dir() / "mp2_scratch";
  fs::create_directories(dir);
  auto files = [](const fs::path& d) {
    std::size_t k = 0;
    for (const auto& e : fs::directory_iterator(d)) k += e.path().filename().string().rfind("dusk-", 0) == 0;
    return k;
  };
  // the working directory of this process alone: two runs of the suite from one build directory share wd/mp2, and
  // the other run's spill files there would change the count below
  struct Cwd {
    fs::path old = fs::current_path();
    explicit Cwd(const fs::path& p) { fs::create_directories(p); fs::current_path(p); }
    ~Cwd() { std::error_code ec; fs::current_path(old, ec); }
  } own_cwd(temp_dir() / "mp2_cwd");
  const std::size_t cwd0 = files(fs::current_path());
  const Molecule mol = oh();
  SCF scf(mol, load_basis(mol, "def2-svp"), conv(true));
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const MP2Result ref = mp2(scf, hf);
  scf.options().memory_mb = 0.05;
  scf.options().scratch_dir = dir.string();
  {  // two blocks of one integral pass on disk in dir while they live
    const Wavefunction& w = hf.wfn;
    const Matrix& C = w.C[0];
    const std::size_t nbf = C.rows, n = C.cols, no = static_cast<std::size_t>(w.nalpha);
    Matrix Co(nbf, no), Cv(nbf, n - no);
    for (std::size_t r = 0; r < nbf; ++r)
      for (std::size_t c = 0; c < n; ++c) (c < no ? Co(r, c) : Cv(r, c - no)) = C(r, c);
    std::vector<MOBlock> v = MOBlock::on_disk(scf.basis(), scf.options(), 0.0, {{&w.C[0], &w.C[0]}, {&w.C[1], &w.C[1]}}, Co, Cv,
                                              MOBlock::Rows::Third);
    REQUIRE(v.size() == 2);
    CHECK(v[0].on_disk());
    CHECK(v[1].on_disk());
    CHECK(files(dir) == 2);
  }
  CHECK(files(dir) == 0);
  const MP2Result disk = mp2(scf, hf);
  CHECK(std::abs(disk.e_corr - ref.e_corr) < 1e-10);
  CHECK(files(dir) == 0);
  omp_fault_site = 8;
  CHECK_THROWS_WITH_AS(mp2(scf, hf), "injected OpenMP fault", std::runtime_error);
  omp_fault_site = 0;
  CHECK(files(dir) == 0);
  for (const bool never : {false, true}) {
    CAPTURE(never);
    if (never) scf.options().spill = Spill::Never;
    else scf.options().scratch_dir = (dir / "no" / "such" / "directory").string();
    MP2Result r;
    REQUIRE_NOTHROW(r = mp2(scf, hf));
    CHECK(std::abs(r.e_corr - ref.e_corr) < 1e-10);
    CHECK(max_diff(r.D_relaxed[0], ref.D_relaxed[0]) < 1e-10);
  }
  CHECK(files(dir) == 0);
  CHECK(files(fs::current_path()) == cwd0);
}

// The CPHF products come from AO J/K builds whose screening is absolute (|D| x integral bound < integral_threshold):
// the trial vectors of the late CG iterations are scaled to max 1 first, else their contributions are screened away
// and the Z-vector equations stall (found on alanine def2-SVP, frozen core 6). A coarse threshold shows it on water.
// Tolerance fixed before the run: the relaxed density within 1e-6 of the tight-threshold one (the threshold's error).
TEST_CASE("mp2: relaxed density converges with a coarse integral threshold (CPHF trial vectors scaled for J/K)") {
  const Molecule mol = from_file("water.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), conv(false));
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const MP2Result a = mp2(scf, hf);
  scf.options().integral_threshold = 1e-8;  // J/K builds of the CPHF only (the SCF is done)
  MP2Result b;
  REQUIRE_NOTHROW(b = mp2(scf, hf));
  MESSAGE("relaxed density, threshold 1e-14 - 1e-8: ", max_diff(a.D_relaxed[0], b.D_relaxed[0]));
  CHECK(max_diff(a.D_relaxed[0], b.D_relaxed[0]) < 1e-6);
}

// Semicanonical ROHF-MP2 (RMP2 of Knowles et al.; post/rohf_semicanonical.hpp) against pyscf 2.15.1 (romp2.ROMP2,
// dfromp2.DFROMP2 with data/basis/def2-svp-rifit.gbs) and ORCA 6.1.1 (ROHF MP2 / RI-MP2 def2-SVP/C, ExtremeSCF), def2-SVP,
// frozen core 0 and the chemical core: tools/gen_rohf_mp2_refs.py -> tests/ref/rohf_mp2.txt, run of 2026-12-05 on AKL007.
// Tolerance 1e-9 Eh on every energy, set before the comparison. The ROHF reference is experimental (src/scf/rohf.hpp);
// only its converged orbitals and Fock matrices are used, and agreeing here does not validate the ROHF solver.
TEST_CASE("mp2: ROHF reference (semicanonical ROHF-MP2), conventional and density-fitted, against pyscf and ORCA") {
  constexpr double kRohfTol = 1e-9;
  const std::map<std::string, Molecule> mols = {
      {"CH3", from_file("ch3.xyz", 2)},
      {"NH2", make_mol({{7, {0, 0, 0}}, {1, {0, 0.803615, 0.634655}}, {1, {0, -0.803615, 0.634655}}}, 0, 2)},
      {"OH", oh()},
      {"O2", make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3)}};
  // case|nfc|naux|pyscf: e_hf e_mp2 singles ss os e_dfmp2|ORCA: e_hf e_mp2 singles e_rimp2
  std::map<std::string, std::vector<std::vector<std::string>>> rows;
  std::ifstream in(std::string(DUSK_TEST_DIR) + "/ref/rohf_mp2.txt");
  REQUIRE(in.good());
  for (std::string line; std::getline(in, line);) {
    if (line.empty() || line[0] == '#') continue;
    std::vector<std::string> v;
    std::stringstream ss(line);
    for (std::string f; std::getline(ss, f, '|');) v.push_back(f);
    REQUIRE(v.size() == 13);
    rows[v[0]].push_back(v);
  }
  REQUIRE(rows.size() == mols.size());
  for (const auto& [label, mol] : mols) {
    Options o = conv(true);
    o.reference = Reference::RestrictedOpen;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
    for (const auto& v : rows.at(label)) {
      const int nfc = std::stoi(v[1]);
      auto d = [&](int k) { return std::stod(v[k]); };
      const MP2Result m = mp2(scf, hf, {.frozen_core = nfc, .relaxed = false});
      const DFCorrelationResult f = df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = nfc, .open_shell = true});
      std::printf("mp2 PRINT ROHF %s def2-svp frozen core %d: E_HF %.10f singles %.10f SS %.10f OS %.10f E_total %.10f "
                  "(pyscf %+.1e, ORCA %+.1e); DF %.10f (pyscf %+.1e, ORCA %+.1e)\n",
                  label.c_str(), nfc, m.e_hf, m.e_singles, m.e_same_spin, m.e_opposite_spin, m.e_total, m.e_total - d(4),
                  m.e_total - d(10), f.e_hf + f.e_mp2, f.e_hf + f.e_mp2 - d(8), f.e_hf + f.e_mp2 - d(12));
      INFO(label << ", frozen core " << nfc);
      CHECK(f.naux == std::stoi(v[2]));
      CHECK(std::abs(m.e_hf - d(3)) < kRohfTol);
      CHECK(std::abs(m.e_total - d(4)) < kRohfTol);
      CHECK(std::abs(m.e_singles - d(5)) < kRohfTol);
      CHECK(std::abs(m.e_same_spin - d(6)) < kRohfTol);
      CHECK(std::abs(m.e_opposite_spin - d(7)) < kRohfTol);
      CHECK(std::abs(f.e_hf + f.e_mp2 - d(8)) < kRohfTol);
      CHECK(std::abs(m.e_total - d(10)) < kRohfTol);
      CHECK(std::abs(f.e_hf + f.e_mp2 - d(12)) < kRohfTol);
      CHECK(m.D_unrelaxed[0].a.empty());
    }
    // energies only: no relaxed density, no fitted CCSD; the fitted path needs open_shell as for UHF
    CHECK_THROWS_AS(mp2(scf, hf), std::invalid_argument);
    CHECK_THROWS_AS(df_correlation(scf, hf, {.aux_basis = &aux, .ccsd = true, .open_shell = true}), std::invalid_argument);
    CHECK_THROWS_AS(df_correlation(scf, hf, {.aux_basis = &aux}), std::invalid_argument);
  }
}

// A closed shell on the ROHF path: the semicanonical orbitals are the canonical RHF ones and the singles vanish, so
// ROHF-MP2 is RHF-MP2. Tolerance 1e-9 Eh, set before the run.
TEST_CASE("mp2: ROHF-MP2 of a closed shell is RHF-MP2") {
  const Molecule mol = from_file("water.xyz");
  const auto basis = load_basis(mol, "def2-svp");
  SCF rhf(mol, basis, conv(false));
  const Result r = rhf.run();
  Options o = conv(false);
  o.reference = Reference::RestrictedOpen;
  SCF rohf(mol, basis, o);
  const Result ro = rohf.run();
  REQUIRE(r.converged);
  REQUIRE(ro.converged);
  const MP2Result a = mp2(rhf, r, {.frozen_core = 1, .relaxed = false}), b = mp2(rohf, ro, {.frozen_core = 1, .relaxed = false});
  MESSAGE("water ROHF-MP2 - RHF-MP2: ", b.e_total - a.e_total, ", singles ", b.e_singles);
  CHECK(std::abs(b.e_total - a.e_total) < 1e-9);
  CHECK(std::abs(b.e_singles) < 1e-9);
}

namespace {
// pyscf.data.elements.chemcore per Z, all-electron and with def2 ECPs: tools/gen_chemcore_refs.py ->
// tests/ref/chemcore_counts.inc, run of 2026-12-18 on AKL007 (pyscf 2.15.1). Integers: compared exactly.
#include "ref/chemcore_counts.inc"
}  // namespace

TEST_CASE("mp2: core_first freezes the core of each element where the lowest orbitals are not the core (ZnH2 and SiH4)") {
  // far apart, so the correlation energies must add up; frozen by energy they miss 6.4 kcal/mol (Zn 3s frozen, one Si 2p correlated)
  const std::string zn = "Zn 0 0 0\nH 0 0 1.53\nH 0 0 -1.53\n";
  const auto si = [](double z) {
    std::string s;
    const double x[5][3] = {{0, 0, 0}, {0.855, 0.855, 0.855}, {-0.855, -0.855, 0.855}, {-0.855, 0.855, -0.855}, {0.855, -0.855, -0.855}};
    for (int a = 0; a < 5; ++a) s += std::string(a ? "H " : "Si ") + std::to_string(x[a][0]) + " " + std::to_string(x[a][1]) + " " + std::to_string(x[a][2] + z) + "\n";
    return s;
  };
  const auto corr = [](int atoms, const std::string& text, Reference ref, bool sorted, bool expect) {
    const std::string file = (std::filesystem::temp_directory_path() / "dusk_core_first.xyz").string();
    std::ofstream(file) << atoms << "\n\n" << text;
    const Molecule m = read_xyz(file);
    Options o = tight();
    o.reference = ref;
    SCF scf(m, load_basis(m, "def2-svp"), o);
    Result r = scf.run();
    REQUIRE(r.converged);
    if (sorted) CHECK(core_first(scf, r.wfn) == expect);
    return mp2(scf, r, {.frozen_core = chemical_core(scf.molecule()), .relaxed = false}).e_corr;
  };
  for (const Reference ref : {Reference::Restricted, Reference::Unrestricted}) {
    const double parts = corr(3, zn, ref, true, false) + corr(5, si(0), ref, true, false);
    CHECK(std::abs(corr(8, zn + si(60), ref, true, true) - parts) < 1e-7);
    CHECK(std::abs(corr(8, zn + si(60), ref, false, false) - parts) > 1e-4);
  }
}

TEST_CASE("mp2: chemical_core counts against pyscf") {
  for (int z = 0; z <= 86; ++z) {
    CAPTURE(z);
    CHECK(chemical_core(z) == kPyChemcoreAe[z]);
    CHECK(chemical_core(z, kPyDef2EcpElectrons[z]) == kPyChemcoreDef2[z]);
    if (z == 0) continue;
    // one atom of the element with DUSK's own def2 ECP file: the same core electrons as pyscf's def2 ECP, then the
    // count from the ECP centres (molecule before set_ecp) and from Molecule::ncore (after set_ecp)
    Molecule m;
    m.atoms = {bite::Atom{z, {0.0, 0.0, 0.0}}};
    const std::vector<bite::EcpCenter> ecp = load_ecp(m, "def2-svp");
    REQUIRE(ecp.size() == (kPyDef2EcpElectrons[z] > 0 ? 1u : 0u));
    if (!ecp.empty()) CHECK(ecp[0].potential.ncore == kPyDef2EcpElectrons[z]);
    CHECK(chemical_core(m) == kPyChemcoreAe[z]);
    CHECK(chemical_core(m, ecp) == kPyChemcoreDef2[z]);
    m.ncore = {kPyDef2EcpElectrons[z]};
    CHECK(chemical_core(m) == kPyChemcoreDef2[z]);
  }
  // a molecule sums its atoms: CH3I with the def2 ECP on I = C 1 + I 18 - 14; beyond Rn the table goes on to Og
  Molecule ch3i;
  ch3i.atoms = {{6, {0, 0, 0}}, {1, {2, 0, 0}}, {1, {0, 2, 0}}, {1, {0, 0, 2}}, {53, {0, 0, -4}}};
  CHECK(chemical_core(ch3i) == 19);
  CHECK(chemical_core(ch3i, load_ecp(ch3i, "def2-svp")) == 5);
  CHECK(chemical_core(87) == 34);
  CHECK(chemical_core(104) == 50);
  CHECK(chemical_core(118) == 55);
  CHECK_THROWS_AS(chemical_core(119), std::invalid_argument);
  CHECK_THROWS_AS(chemical_core(-1), std::invalid_argument);
  CHECK_THROWS_AS(chemical_core(10, 12), std::invalid_argument);
  std::vector<bite::EcpCenter> stray(1);
  stray[0].atom = 5;
  CHECK_THROWS_AS(chemical_core(ch3i, stray), std::invalid_argument);
}

// ---- RI-MP2 (MP2Options::aux_basis, Z3) against pyscf 2.15.1's native DF-MP2 relaxed density (dfmp2_native.DFRMP2,
//      dfump2_native.DFUMP2: fitted Lagrangian, CPHF with the exact-integral orbital Hessian, the same definition), with
//      DUSK's def2-svp.gbs and def2-svp-rifit.gbs read by pyscf (tools/gen_ri_mp2_relaxed_refs.py,
//      tests/ref/ri_mp2_relaxed_pyscf.txt, AO densities in bite's function order) ----
namespace {

constexpr double kRiDensityTol = 1e-7;  // max |D - D_pyscf| over the AO elements (the item's bound), fixed before the run
constexpr double kRiDipoleTol = 1e-7;   // each dipole component, au
constexpr double kRiEnergyTol = 1e-9;   // RI-MP2 correlation energy vs pyscf (two SCFs converged to 1e-13 / 1e-10)
constexpr double kRiSameTol = 1e-10;    // vs df_correlation and the energy-only path on the same orbitals

struct RiRef {
  std::string label;
  bool uhf = false;
  int nfc = 0, nbf = 0;
  double e_hf = 0, e_corr = 0;
  std::array<double, 3> mu{};
  std::vector<Matrix> D;  // RHF: the total density; UHF: alpha, beta
};

std::vector<RiRef> ri_refs() {
  std::ifstream in(std::string(DUSK_TEST_DIR) + "/ref/ri_mp2_relaxed_pyscf.txt");
  REQUIRE(in.good());
  std::vector<RiRef> refs;
  for (std::string line; std::getline(in, line);) {
    if (line.empty() || line[0] == '#') continue;
    std::stringstream ss(line);
    std::string tag;
    RiRef c;
    int uhf = 0;
    ss >> tag >> c.label >> uhf >> c.nfc >> c.nbf >> c.e_hf >> c.e_corr >> c.mu[0] >> c.mu[1] >> c.mu[2];
    REQUIRE(tag == "case");
    c.uhf = uhf != 0;
    for (int s = 0; s < (c.uhf ? 2 : 1); ++s) {
      REQUIRE(static_cast<bool>(std::getline(in, line)));
      std::stringstream vs(line);
      Matrix M(c.nbf, c.nbf);
      for (int i = 0; i < c.nbf; ++i)
        for (int j = 0; j <= i; ++j) {
          REQUIRE(static_cast<bool>(vs >> M(i, j)));
          M(j, i) = M(i, j);
        }
      c.D.push_back(M);
    }
    refs.push_back(c);
  }
  return refs;
}

Molecule ri_molecule(const std::string& label) {
  if (label == "water") return from_file("water.xyz");
  if (label == "nh3") return from_file("nh3.xyz");
  if (label == "alanine") return from_file("alanine.xyz");
  REQUIRE(label == "nh2");  // a non-degenerate doublet (OH's pi hole could sit in either pi orbital)
  return make_mol({{7, {0, 0, 0}}, {1, {0, 0.803615, 0.634655}}, {1, {0, -0.803615, 0.634655}}}, 0, 2);
}

void ri_compare(const RiRef& c) {
  const Molecule mol = ri_molecule(c.label);
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-svp-rifit");
  REQUIRE(basis.nbf() == static_cast<std::size_t>(c.nbf));
  SCF scf(mol, basis, conv(c.uhf));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const MP2Result m = mp2(scf, r, {.frozen_core = c.nfc, .aux_basis = &aux});
  const MP2Result e = mp2(scf, r, {.frozen_core = c.nfc, .relaxed = false, .density = false, .aux_basis = &aux});
  const DFCorrelationResult x = df_correlation(scf, r, {.aux_basis = &aux, .frozen_core = c.nfc, .open_shell = c.uhf});
  double dmax = 0;
  if (c.uhf) {
    for (int s = 0; s < 2; ++s) dmax = std::max(dmax, max_diff(m.D_relaxed[s], c.D[static_cast<std::size_t>(s)]));
  } else {
    Matrix T = m.D_relaxed[0];
    la::axpy(T, 1.0, m.D_relaxed[1]);
    dmax = max_diff(T, c.D[0]);
  }
  const auto mpole = bite::multipole(basis, {0, 0, 0}, 1);
  const std::size_t nn = basis.nbf() * basis.nbf();
  double mudiff = 0;
  for (int k = 0; k < 3; ++k) {
    double mu = 0;
    for (std::size_t q = 0; q < nn; ++q) mu -= (m.D_relaxed[0].a[q] + m.D_relaxed[1].a[q]) * mpole[static_cast<std::size_t>(k) * nn + q];
    for (const auto& a : mol.atoms) mu += a.Z * a.position[k];
    mudiff = std::max(mudiff, std::abs(mu - c.mu[static_cast<std::size_t>(k)]));
  }
  MESSAGE("RI-MP2 ", c.label, (c.uhf ? " UHF" : " RHF"), " nfc ", c.nfc, ": E_hf - pyscf ", r.energy - c.e_hf, ", E_corr - pyscf ",
          m.e_corr - c.e_corr, ", - df_correlation ", m.e_corr - x.e_mp2, ", - energy-only path ", m.e_corr - e.e_corr,
          "; max |D - D_pyscf| ", dmax, ", max |mu - mu_pyscf| ", mudiff);
  CHECK(std::abs(m.e_corr - c.e_corr) < kRiEnergyTol);
  CHECK(std::abs(m.e_corr - x.e_mp2) < kRiSameTol);
  CHECK(std::abs(m.e_corr - e.e_corr) < kRiSameTol);
  CHECK(dmax < kRiDensityTol);
  CHECK(mudiff < kRiDipoleTol);
}

}  // namespace

TEST_CASE("mp2: RI-MP2 relaxed density and energy equal pyscf's DF-MP2 (water and NH3 RHF, NH2 UHF, frozen core)") {
  int n = 0;
  for (const RiRef& c : ri_refs())
    if (c.label != "alanine") ri_compare(c), ++n;
  CHECK(n == 5);
}

TEST_CASE("slow-mp2: RI-MP2 relaxed density of alanine def2-SVP (frozen core) equals pyscf's DF-MP2") {
  int n = 0;
  for (const RiRef& c : ri_refs())
    if (c.label == "alanine") ri_compare(c), ++n;
  CHECK(n == 1);
}

TEST_CASE("mp2: RI-MP2 density of six degenerate occupied orbitals (six He 50 A apart) is that of the atom, RHF and UHF") {
  // more near-degenerate orbitals than the sweep takes together (post/ri_mp2.cpp): P_ij by both of its routes
  std::vector<Matrix> D;
  for (const int atoms : {1, 6})
    for (const bool uhf : {false, true}) {
      std::vector<std::pair<int, std::array<double, 3>>> v;
      for (int k = 0; k < atoms; ++k) v.push_back({2, {0, 0, 50.0 * k}});
      const Molecule mol = make_mol(v);
      const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-svp-rifit");
      SCF scf(mol, basis, conv(uhf));
      const Result r = scf.run();
      REQUIRE(r.converged);
      const MP2Result m = mp2(scf, r, {.aux_basis = &aux});
      if (atoms == 1) {
        D.push_back(m.D_relaxed[1]);
        continue;
      }
      const Matrix& one = D[uhf];
      double d = 0;
      for (std::size_t i = 0; i < basis.nbf(); ++i)
        for (std::size_t j = 0; j < basis.nbf(); ++j)
          d = std::max(d, std::abs(m.D_relaxed[1](i, j) - (i / one.rows == j / one.rows ? one(i % one.rows, j % one.rows) : 0.0)));
      CHECK(d < 1e-8);
    }
}

TEST_CASE("mp2: single-precision RI-MP2 (Options::ri_mixed_precision) equals the double one (NH3 RHF, NH2 UHF)") {
  for (const char* label : {"nh3", "nh2"}) {
    const Molecule mol = ri_molecule(label);
    const bool uhf = label == std::string("nh2");
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-svp-rifit");
    SCF scf(mol, basis, conv(uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const MP2Result d = mp2(scf, r, {.frozen_core = 1, .aux_basis = &aux});
    scf.options().ri_mixed_precision = true;
    const MP2Result f = mp2(scf, r, {.frozen_core = 1, .aux_basis = &aux});
    CHECK(d.e_corr != f.e_corr);  // the option must do something
    CHECK(std::abs(d.e_corr - f.e_corr) < 1e-7);
    for (int s = 0; s < 2; ++s) CHECK(max_diff(d.D_relaxed[s], f.D_relaxed[s]) < 1e-6);
  }
}

TEST_CASE("mp2: RI-MP2 refuses an ROHF reference and a memory_mb far below its estimate") {
  {
    Options o = conv(true);
    o.reference = Reference::RestrictedOpen;
    const Molecule mol = oh();
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
    CHECK_THROWS_AS(mp2(scf, hf, {.relaxed = false, .density = false, .aux_basis = &aux}), std::invalid_argument);
  }
  const Molecule mol = from_file("water.xyz");
  Options o = conv(false);
  o.memory_mb = 0.25;  // the estimate for water def2-SVP is about 1 MB: more than 2 x memory_mb
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
  CHECK_THROWS_AS(mp2(scf, hf, {.aux_basis = &aux}), std::runtime_error);
}
