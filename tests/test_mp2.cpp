#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/mp2.hpp"
#include "post/mo_integrals.hpp"

using namespace dusk;
using namespace testing_dusk;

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

double mp2_total(SCF& scf, std::size_t p, double f, int nfc) {
  scf.set_strength(p, f);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return mp2(scf, r, {.frozen_core = nfc, .relaxed = false}).e_total;
}

struct Dipoles {
  double relaxed, unrelaxed, fd;
};

Dipoles dipole_check(const Molecule& mol, const char* basis_name, bool uhf, int nfc) {
  const auto basis = load_basis(mol, basis_name);
  SCF scf(mol, basis, conv(uhf));
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const MP2Result m = mp2(scf, r, {.frozen_core = nfc});
  Dipoles d;
  d.relaxed = dipole_z(mol, basis, m.D_relaxed);
  d.unrelaxed = dipole_z(mol, basis, m.D_unrelaxed);
  auto central = [&](double h) { return -(mp2_total(scf, p, h, nfc) - mp2_total(scf, p, -h, nfc)) / (2 * h); };
  const double d1 = central(1e-3), d2 = central(5e-4);
  d.fd = (4 * d2 - d1) / 3;
  std::printf("mp2 dipole check %s nfc=%d %s: relaxed %.8f unrelaxed %.8f FD(h=1e-3) %.8f FD(5e-4) %.8f Richardson %.8f\n",
              basis_name, nfc, uhf ? "UHF" : "RHF", d.relaxed, d.unrelaxed, d1, d2, d.fd);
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
  }
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? oh() : from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), conv(uhf));
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    const MP2Result a = mp2(scf, hf);
    scf.options().memory_mb = 0.5;  // the (nn|ov) blocks (0.44 MB water, less for OH) exceed what is left after the amplitudes
    const MP2Result b = mp2(scf, hf);
    MESSAGE((uhf ? "UHF" : "RHF"), " MP2 e_corr, in memory - on disk: ", a.e_corr - b.e_corr);
    CHECK(std::abs(a.e_corr - b.e_corr) < 1e-10);
    for (int s = 0; s < 2; ++s) {
      CHECK(max_diff(a.D_unrelaxed[s], b.D_unrelaxed[s]) < 1e-10);
      CHECK(max_diff(a.D_relaxed[s], b.D_relaxed[s]) < 1e-10);
    }
  }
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
