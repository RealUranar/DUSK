// Localised occupied orbitals and local (cluster-in-molecule, local natural orbital) MP2 / CCSD, issue #10 stage 1.
// Anchors: localisation is a rotation within the occupied space (density unchanged), its functional agrees with
// pyscf 2.15.1 (tools/gen_local_refs.py; the orbitals themselves are not compared); without truncation
// (lno_threshold = 0) the local energies equal the canonical MP2 and CCSD ones.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/local.hpp"
#include "dusk/mp2.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any DUSK number was seen
constexpr double kRotationTol = 1e-12;   // orthogonality of U, density and Fock trace unchanged
constexpr double kPyscfTol = 1e-6;       // localisation functional and spread sum against pyscf (different SCF codes)
constexpr double kAnchorTol = 1e-9;      // Eh, untruncated local energy minus canonical

// pyscf 2.15.1, def2-SVP RHF, valence orbitals (tools/gen_local_refs.py output, 2026-12-01): its "+stability" lines,
// the same from the canonical and the atomic start. pyscf's optimiser alone stopped at saddle points (water Boys
// 1.1795, PM 2.8655; dimer Boys 63.316 / 64.447, PM 5.8921): the first comparison failed on that, a Jacobi sweep in
// numpy started from pyscf's orbitals climbed to DUSK's values, and pyscf's own stability step reaches them too.
struct PyscfLoc {
  double boys, boys_spread, pm;
};
constexpr PyscfLoc kWater{2.5813822173, 6.7112409206, 3.0439264753};
constexpr PyscfLoc kDimer{65.7146243023, 13.5109822137, 6.0615758032};
constexpr PyscfLoc kEthane{33.4477772539, 17.3421284376, 3.6456309176};

Molecule from_file(const char* name) { return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/" + name, 0, 1); }

Options scf_options() {
  Options o = tight(false);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

double sum(const std::vector<double>& v) {
  double s = 0;
  for (double x : v) s += x;
  return s;
}

void check_localisation(SCF& scf, const Result& hf, Localization method, int nfc, const PyscfLoc& ref, const char* label) {
  const LocalizedOrbitals l = localize_occupied(scf, hf, {.method = method, .frozen_core = nfc});
  const Wavefunction& w = hf.wfn;
  const std::size_t nbf = w.nbf, nocc = static_cast<std::size_t>(w.nalpha), na = l.U.rows;
  CHECK(l.converged);
  double orth = 0;  // U^T U - 1
  for (std::size_t i = 0; i < na; ++i)
    for (std::size_t j = 0; j < na; ++j) {
      double s = 0;
      for (std::size_t k = 0; k < na; ++k) s += l.U(k, i) * l.U(k, j);
      orth = std::max(orth, std::abs(s - (i == j ? 1.0 : 0.0)));
    }
  double dd = 0;  // alpha density from the localised orbitals minus the SCF one
  for (std::size_t m = 0; m < nbf; ++m)
    for (std::size_t n = 0; n < nbf; ++n) {
      double d = 0;
      for (std::size_t i = 0; i < nocc; ++i) d += l.C(m, i) * l.C(n, i);
      dd = std::max(dd, std::abs(d - w.D[0](m, n)));
    }
  // trace of the Fock matrix over the localised active orbitals = the same trace over the canonical ones. Not the
  // sum of eps: F is built from the final density and eps from the step before, they differ at the SCF convergence
  // level (7.3e-12 Eh on ethane against BITE 78931c4), which is not what a rotation check measures.
  double trF = 0, treps = 0;
  for (std::size_t i = 0; i < na; ++i)
    for (std::size_t m = 0; m < nbf; ++m)
      for (std::size_t n = 0; n < nbf; ++n) {
        trF += l.C(m, nfc + i) * w.F[0](m, n) * l.C(n, nfc + i);
        treps += w.C[0](m, nfc + i) * w.F[0](m, n) * w.C[0](n, nfc + i);
      }
  double qmax = 0;  // Mulliken charges of each orbital sum to 1
  for (const auto& q : l.charges) qmax = std::max(qmax, std::abs(sum(q) - 1.0));
  const bool boys = method == Localization::Boys;
  const double fref = boys ? ref.boys : ref.pm;
  std::printf("local PRINT %s %s: F %.10f (canonical %.10f, pyscf %.10f, diff %.2e), spread sum %.10f, sweeps %d; "
              "|U^T U - 1| %.1e, density %.1e, Fock trace %.1e\n",
              label, boys ? "Boys" : "Pipek-Mezey", l.functional, l.functional_canonical, fref, l.functional - fref, sum(l.spread),
              l.sweeps, orth, dd, std::abs(trF - treps));
  CHECK(orth < kRotationTol);
  CHECK(dd < kRotationTol);
  // relative: a sum of nbf^2 products of size 1-20 Eh (the absolute 1e-12 first used failed at 1.0e-12 for the dimer)
  CHECK(std::abs(trF - treps) < kRotationTol * std::abs(treps));
  CHECK(qmax < kRotationTol);
  CHECK(l.functional >= l.functional_canonical);
  CHECK(std::abs(l.functional - fref) < kPyscfTol);
  if (boys) CHECK(std::abs(sum(l.spread) - ref.boys_spread) < kPyscfTol);
}

struct Canonical {
  double mp2, ccsd;
};

Canonical canonical(SCF& scf, const Result& hf, int nfc, bool with_ccsd) {
  Canonical c{};
  c.mp2 = mp2(scf, hf, {.frozen_core = nfc, .relaxed = false}).e_corr;
  if (with_ccsd)
    c.ccsd = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = false, .density = false})
                 .e_ccsd_corr;
  return c;
}

LocalCorrelationResult run_local(SCF& scf, const Result& hf, int nfc, Localization loc, double thr, bool ccsd) {
  return local_correlation(scf, hf, {.frozen_core = nfc, .localization = loc, .lno_threshold = thr, .ccsd = ccsd,
                                     .conv_residual = 1e-11, .conv_energy = 1e-13});
}

void check_anchor(SCF& scf, const Result& hf, int nfc, bool ccsd, const char* label) {
  const Canonical ref = canonical(scf, hf, nfc, ccsd);
  for (Localization loc : {Localization::PipekMezey, Localization::Boys}) {
    const LocalCorrelationResult r = run_local(scf, hf, nfc, loc, 0.0, ccsd);
    for (int n : r.n_lno) CHECK(n == r.nvir);
    std::printf("local PRINT anchor %s %s: MP2 canonical %.12f, local full %.2e, LNO sum %.2e", label,
                loc == Localization::Boys ? "Boys" : "PM", ref.mp2, r.e_mp2_full - ref.mp2, r.e_mp2 - ref.mp2);
    if (ccsd) std::printf("; CCSD canonical %.12f, LNO sum %.2e", ref.ccsd, r.e_ccsd - ref.ccsd);
    std::printf("\n");
    CHECK(std::abs(r.e_mp2_full - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
    if (ccsd) CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
  }
}

// Truncation table: recovered fraction of the canonical correlation energy against the LNO threshold. Printed, not
// asserted (no thresholds were tuned on these numbers).
void truncation_table(SCF& scf, const Result& hf, int nfc, const char* label) {
  const Canonical ref = canonical(scf, hf, nfc, true);
  for (double thr : {1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) {
    const LocalCorrelationResult r = run_local(scf, hf, nfc, Localization::PipekMezey, thr, true);
    const int nmin = *std::min_element(r.n_lno.begin(), r.n_lno.end()), nmax = *std::max_element(r.n_lno.begin(), r.n_lno.end());
    double nav = 0;
    for (int n : r.n_lno) nav += n;
    nav /= r.n_lno.size();
    std::printf("local PRINT table %s thr %.0e: LNOs per LMO %.1f (%d-%d of %d); MP2 %.4f %%; CCSD %.4f %% (err %.2e), "
                "with MP2 correction %.4f %% (err %.2e)\n",
                label, thr, nav, nmin, nmax, r.nvir, 100 * r.e_mp2 / ref.mp2, 100 * r.e_ccsd / ref.ccsd, r.e_ccsd - ref.ccsd,
                100 * r.e_ccsd_corrected / ref.ccsd, r.e_ccsd_corrected - ref.ccsd);
    CHECK(std::abs(r.e_mp2_full - ref.mp2) < kAnchorTol);
  }
}

}  // namespace

TEST_CASE("local: localisation leaves the SCF unchanged and matches pyscf, water") {
  const Molecule mol = from_file("water.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  check_localisation(scf, hf, Localization::Boys, 1, kWater, "water");
  check_localisation(scf, hf, Localization::PipekMezey, 1, kWater, "water");
}

TEST_CASE("local: localisation of the water dimer matches pyscf") {
  const Molecule mol = from_file("water_dimer.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  check_localisation(scf, hf, Localization::PipekMezey, 2, kDimer, "water dimer");
  check_localisation(scf, hf, Localization::Boys, 2, kDimer, "water dimer");
}

TEST_CASE("local: untruncated LNO-MP2 and LNO-CCSD reproduce canonical MP2 and CCSD, water") {
  const Molecule mol = from_file("water.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  check_anchor(scf, hf, 1, true, "water");
}

// Stage 2: the cluster code paths with thresholds that change nothing. domain_threshold 1e-30 takes every atom but
// runs the projection (fit, Loewdin, Fock from the AO matrix, integrals of the rebuilt basis); pair_threshold 1e-30
// keeps every pair with a nonzero pair energy.
TEST_CASE("local: cluster construction with all atoms and pairs reproduces canonical MP2 and CCSD, water") {
  const Molecule mol = from_file("water.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const Canonical ref = canonical(scf, hf, 1, true);
  for (bool ccsd : {false, true}) {
    LocalCorrelationOptions o{.frozen_core = 1, .lno_threshold = 0, .pair_threshold = 1e-30, .domain_threshold = 1e-30, .ccsd = ccsd,
                              .conv_residual = 1e-11, .conv_energy = 1e-13};
    const LocalCorrelationResult r = local_correlation(scf, hf, o);
    for (std::size_t i = 0; i < r.n_occ.size(); ++i) {
      CHECK(r.n_occ[i] == 4);
      CHECK(r.n_lno[i] == r.nvir);
      CHECK(r.n_bf[i] == 24);
      CHECK(r.n_atoms[i] == 3);
    }
    std::printf("local PRINT cluster anchor water ccsd=%d: MP2 %.2e", ccsd, r.e_mp2 - ref.mp2);
    if (ccsd) std::printf(", CCSD %.2e, corrected %.2e", r.e_ccsd - ref.ccsd, r.e_ccsd_corrected - ref.ccsd);
    std::printf("\n");
    CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
    if (ccsd) CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
    if (ccsd) CHECK(std::abs(r.e_ccsd_corrected - ref.ccsd) < kAnchorTol);
  }
  // the pair energies of the full local MP2 sum to the canonical MP2 energy
  const LocalCorrelationResult r = run_local(scf, hf, 1, Localization::PipekMezey, 1e-6, false);
  double s = 0;
  for (double e : r.pair_energies.a) s += e;
  CHECK(std::abs(s - ref.mp2) < kAnchorTol);
}

// Stage 3: (T) per cluster. Zero thresholds: the cluster (T) energies add up to the canonical (T) of dusk::cc.
TEST_CASE("local: per-cluster (T) without truncation reproduces canonical (T), water") {
  const Molecule mol = from_file("water.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult ref = cc(scf, hf, {.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = true, .density = false});
  for (double dom : {0.0, 1e-30}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 1, .lno_threshold = 0, .domain_threshold = dom, .ccsd = true, .triples = true, .conv_residual = 1e-11,
                  .conv_energy = 1e-13});
    std::printf("local PRINT (T) anchor water domain %.0e: canonical (T) %.12f, local %.2e; CCSD %.2e\n", dom, ref.e_triples,
                r.e_triples - ref.e_triples, r.e_ccsd - ref.e_ccsd_corr);
    CHECK(std::abs(r.e_triples - ref.e_triples) < kAnchorTol);
    CHECK(std::abs(r.e_ccsd - ref.e_ccsd_corr) < kAnchorTol);
  }
  CHECK_THROWS_AS(local_correlation(scf, hf, {.frozen_core = 1, .ccsd = false, .triples = true}), std::invalid_argument);
}

// (T) on the water dimer: zero-threshold anchor (asserted), then the truncation of stage 2 with (T) (printed; the
// settings were fixed before the first run).
TEST_CASE("slow-local: per-cluster (T), water dimer") {
  const Molecule mol = from_file("water_dimer.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCResult ref = cc(scf, hf, {.frozen_core = 2, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = true, .density = false});
  {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 2, .lno_threshold = 0, .ccsd = true, .triples = true, .conv_residual = 1e-11, .conv_energy = 1e-13});
    std::printf("local PRINT (T) anchor water dimer: canonical (T) %.12f, local %.2e\n", ref.e_triples, r.e_triples - ref.e_triples);
    CHECK(std::abs(r.e_triples - ref.e_triples) < kAnchorTol);
  }
  for (double lno : {1e-5, 1e-6, 1e-7}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 2, .lno_threshold = lno, .pair_threshold = 1e-5, .ccsd = true, .triples = true, .conv_residual = 1e-11,
                  .conv_energy = 1e-13});
    std::printf("local PRINT (T) water dimer lno %.0e pair 1e-5: (T) %.4f %% (err %.2e); CCSD(T) corrected %.4f %% (err %.2e)\n", lno,
                100 * r.e_triples / ref.e_triples, r.e_triples - ref.e_triples,
                100 * (r.e_ccsd_corrected + r.e_triples) / (ref.e_ccsd_corr + ref.e_triples),
                r.e_ccsd_corrected + r.e_triples - ref.e_ccsd_corr - ref.e_triples);
  }
}

// Stage 4: density fitting. First the canonical fitted energies against pyscf 2.15.1 with the same auxiliary basis file
// (tools/gen_df_refs.py -> tests/ref/df_corr_pyscf.txt), then the local ones against them at zero thresholds.
namespace {
struct PyscfDF {
  int naux;
  double e_hf, dfmp2, dfccsd, dft, mp2, ccsd;
};
// pyscf 2.15.1 (tools/gen_df_refs.py -> tests/ref/df_corr_pyscf.txt, 2026-12-01): naux, E_HF, DF-MP2, DF-CCSD, DF-(T),
// exact MP2, exact CCSD (correlation energies; def2-SVP, aux data/basis/def2-svp-rifit.gbs)
constexpr PyscfDF kDFWater{76, -75.960969833602, -0.201099986076, -0.210858717429, -0.002988762050, -0.201183882774, -0.210786910000};
constexpr PyscfDF kDFDimer{152, -151.931125123030, -0.404834493146, -0.423553350941, -0.006307270249, -0.404986638277, -0.423398893180};

constexpr double kPyscfDFTol = 1e-8;  // Eh, fitted correlation energies DUSK - pyscf (tolerance fixed before the run)

void check_df(const char* xyz, int nfc, const PyscfDF& ref, bool local_too, const char* label) {
  const Molecule mol = from_file(xyz);
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
  const DFCorrelationResult d = df_correlation(
      scf, hf, {.aux_basis = &aux, .frozen_core = nfc, .ccsd = true, .triples = true, .conv_energy = 1e-13, .conv_residual = 1e-11});
  std::printf("local PRINT df %s: naux %d (pyscf %d); E_HF %.2e; DF-MP2 %.14f (pyscf %.2e, minus exact MP2 %.2e); DF-CCSD %.2e; "
              "DF-(T) %.2e (DUSK - pyscf)\n",
              label, d.naux, ref.naux, hf.energy - ref.e_hf, d.e_mp2, d.e_mp2 - ref.dfmp2, d.e_mp2 - ref.mp2, d.e_ccsd - ref.dfccsd,
              d.e_triples - ref.dft);
  CHECK(d.naux == ref.naux);
  CHECK(std::abs(d.e_mp2 - ref.dfmp2) < kPyscfDFTol);
  CHECK(std::abs(d.e_ccsd - ref.dfccsd) < kPyscfDFTol);
  CHECK(std::abs(d.e_triples - ref.dft) < kPyscfDFTol);
  if (!local_too) return;
  for (double dom : {0.0, 1e-30}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = nfc, .lno_threshold = 0, .domain_threshold = dom, .ccsd = true, .triples = true, .aux_basis = &aux,
                  .conv_residual = 1e-11, .conv_energy = 1e-13});
    std::printf("local PRINT df anchor %s domain %.0e: MP2 full %.2e, MP2 %.2e, CCSD %.2e, (T) %.2e (local - canonical fitted)\n", label,
                dom, r.e_mp2_full - d.e_mp2, r.e_mp2 - d.e_mp2, r.e_ccsd - d.e_ccsd, r.e_triples - d.e_triples);
    for (int n : r.n_aux) CHECK(n == d.naux);
    CHECK(std::abs(r.e_mp2_full - d.e_mp2) < kAnchorTol);
    CHECK(std::abs(r.e_mp2 - d.e_mp2) < kAnchorTol);
    CHECK(std::abs(r.e_ccsd - d.e_ccsd) < kAnchorTol);
    CHECK(std::abs(r.e_triples - d.e_triples) < kAnchorTol);
  }
}
}  // namespace

TEST_CASE("local: density-fitted MP2 / CCSD / (T) match pyscf and the local ones reproduce them, water") {
  check_df("water.xyz", 1, kDFWater, true, "water");
}

TEST_CASE("slow-local: density-fitted correlation, water dimer") {
  check_df("water_dimer.xyz", 2, kDFDimer, true, "water dimer");
}

TEST_CASE("local: unsupported references are refused") {
  SCF scf(methyl(), load_basis(methyl(), "sto-3g"), tight(true));  // UHF doublet
  const Result r = scf.run();
  REQUIRE(r.converged);
  CHECK_THROWS_AS(localize_occupied(scf, r), std::invalid_argument);
  CHECK_THROWS_AS(local_correlation(scf, r), std::invalid_argument);
  const Molecule mol = from_file("water.xyz");
  SCF dft(mol, load_basis(mol, "sto-3g"), [] {
    Options o = tight(false);
    o.method = "pbe";
    return o;
  }());
  const Result k = dft.run();
  REQUIRE(k.converged);
  CHECK_NOTHROW(localize_occupied(dft, k));  // localisation works for any closed-shell determinant
  CHECK_THROWS_AS(local_correlation(dft, k), std::invalid_argument);
}

// Stage 5a: unrelaxed one-particle densities. Without truncation the summed cluster shares equal the canonical
// unrelaxed MP2 density of dusk::mp2 and the CCSD density of dusk::cc, elementwise; electron count and dipole.
namespace {
constexpr double kDensityTol = 1e-9;  // largest AO density element, local minus canonical (fixed before the run)
constexpr double kDipoleTol = 1e-8;   // au, dipole of those densities
constexpr double kCountTol = 1e-10;   // electrons, tr(D S) minus N

std::array<double, 3> dipole_of(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D) {
  const std::size_t n = b.nbf();
  const auto mm = bite::multipole(b, {0, 0, 0}, 1);
  std::array<double, 3> mu{};
  for (int x = 0; x < 3; ++x) {
    Matrix M(n, n);
    std::copy(mm.begin() + x * n * n, mm.begin() + (x + 1) * n * n, M.a.begin());
    for (int s = 0; s < 2; ++s) mu[x] -= la::dot(D[s], M);
    for (const auto& a : mol.atoms) mu[x] += a.Z * a.position[x];
  }
  return mu;
}
double max_dev(const std::array<Matrix, 2>& A, const std::array<Matrix, 2>& B) {
  double m = 0;
  for (int s = 0; s < 2; ++s)
    for (std::size_t k = 0; k < A[s].a.size(); ++k) m = std::max(m, std::abs(A[s].a[k] - B[s].a[k]));
  return m;
}
double dipole_dev(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return std::max({std::abs(a[0] - b[0]), std::abs(a[1] - b[1]), std::abs(a[2] - b[2])});
}
double electrons(const std::array<Matrix, 2>& D, const Matrix& S) { return la::dot(D[0], S) + la::dot(D[1], S); }
// largest |difference| of the alpha densities in the canonical MO basis (C^T S dD S C), per block: occupied-occupied,
// occupied-virtual, virtual-virtual
std::array<double, 3> mo_block_dev(const Matrix& A, const Matrix& B, const Matrix& S, const Matrix& C, std::size_t nocc) {
  Matrix d = A;
  la::axpy(d, -1.0, B);
  const Matrix SC = la::gemm(S, false, C, false);
  const Matrix g = la::gemm(SC, true, la::gemm(d, false, SC, false), false);
  std::array<double, 3> m{};
  for (std::size_t p = 0; p < g.rows; ++p)
    for (std::size_t q = 0; q < g.cols; ++q) {
      const int blk = (p < nocc) + (q < nocc);  // 2 oo, 1 ov, 0 vv
      double& x = m[blk == 2 ? 0 : blk == 1 ? 1 : 2];
      x = std::max(x, std::abs(g(p, q)));
    }
  return m;
}
}  // namespace

TEST_CASE("local: unrelaxed local MP2 and CCSD densities without truncation equal the canonical ones, water") {
  const Molecule mol = from_file("water.xyz");
  const bite::Basis basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const MP2Result m = mp2(scf, hf, {.frozen_core = 1, .relaxed = false});
  const CCResult c = cc(scf, hf, {.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = false, .density = true});
  const auto mu_mp2 = dipole_of(mol, basis, m.D_unrelaxed), mu_cc = dipole_of(mol, basis, c.D);
  const Matrix& S = scf.overlap();
  for (double dom : {0.0, 1e-30}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 1, .lno_threshold = 0, .domain_threshold = dom, .ccsd = true, .density = true, .density_singles_correction = true,
                  .conv_residual = 1e-11, .conv_energy = 1e-13});
    const double dm = max_dev(r.D_mp2, m.D_unrelaxed), dc = max_dev(r.D_ccsd, c.D), dcc = max_dev(r.D_ccsd_corrected, c.D);
    const double mum = dipole_dev(dipole_of(mol, basis, r.D_mp2), mu_mp2), muc = dipole_dev(dipole_of(mol, basis, r.D_ccsd), mu_cc);
    const double mucc = dipole_dev(dipole_of(mol, basis, r.D_ccsd_corrected), mu_cc);
    const double nm = electrons(r.D_mp2, S) - 10, nc = electrons(r.D_ccsd, S) - 10, ncc = electrons(r.D_ccsd_corrected, S) - 10;
    std::printf("local PRINT density anchor water domain %.0e: MP2 max element %.2e, dipole %.2e, electrons %.2e; CCSD max element %.2e, "
                "dipole %.2e, electrons %.2e; singles-corrected CCSD %.2e, %.2e, %.2e (canonical dipole z MP2 %.8f, CCSD %.8f)\n",
                dom, dm, mum, nm, dc, muc, nc, dcc, mucc, ncc, mu_mp2[2], mu_cc[2]);
    CHECK(dm < kDensityTol);
    CHECK(dc < kDensityTol);
    CHECK(dcc < kDensityTol);
    CHECK(mum < kDipoleTol);
    CHECK(muc < kDipoleTol);
    CHECK(mucc < kDipoleTol);
    CHECK(std::abs(nm) < kCountTol);
    CHECK(std::abs(nc) < kCountTol);
    CHECK(std::abs(ncc) < kCountTol);
  }
  // truncated (printed; the electron count is exact by construction: every cluster share is traceless)
  for (double lno : {1e-4, 1e-5}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 1, .lno_threshold = lno, .ccsd = true, .density = true, .density_singles_correction = true,
                  .conv_residual = 1e-11, .conv_energy = 1e-13});
    const double nm = electrons(r.D_mp2, S) - 10, nc = electrons(r.D_ccsd, S) - 10, ncc = electrons(r.D_ccsd_corrected, S) - 10;
    std::printf("local PRINT density water lno %.0e: MP2 max element %.2e, dipole z err %.2e; CCSD max element %.2e, dipole z err %.2e; "
                "singles-corrected CCSD %.2e, %.2e; electrons %.1e / %.1e / %.1e\n",
                lno, max_dev(r.D_mp2, m.D_unrelaxed), dipole_of(mol, basis, r.D_mp2)[2] - mu_mp2[2], max_dev(r.D_ccsd, c.D),
                dipole_of(mol, basis, r.D_ccsd)[2] - mu_cc[2], max_dev(r.D_ccsd_corrected, c.D),
                dipole_of(mol, basis, r.D_ccsd_corrected)[2] - mu_cc[2], nm, nc, ncc);
    CHECK(std::abs(nm) < kCountTol);
    CHECK(std::abs(nc) < kCountTol);
    CHECK(std::abs(ncc) < kCountTol);
  }
  const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
  CHECK_THROWS_AS(local_correlation(scf, hf, {.frozen_core = 1, .aux_basis = &aux, .density = true}), std::invalid_argument);
}

// Stage 5b: open shell (UHF). Per-spin localisation leaves each spin density unchanged; without truncation the local
// spin-orbital MP2 / CCSD / (T) energies equal the canonical UHF ones of dusk::mp2 / dusk::cc (OH, def2-SVP, one
// frozen core orbital per spin); and the refused combinations (truncation: the slow CH3 case).
namespace {
Molecule hydroxyl() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }

struct CanonicalUHF {
  double mp2, ccsd, t;
};
CanonicalUHF canonical_uhf(SCF& scf, const Result& hf, int nfc) {
  CanonicalUHF c{};
  c.mp2 = mp2(scf, hf, {.frozen_core = nfc, .relaxed = false}).e_corr;
  const CCResult r = cc(scf, hf, {.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = true, .density = false});
  c.ccsd = r.e_ccsd_corr, c.t = r.e_triples;
  return c;
}
LocalCorrelationOptions uhf_options(int nfc, double lno, Localization loc = Localization::PipekMezey) {
  return {.frozen_core = nfc, .localization = loc, .lno_threshold = lno, .ccsd = true, .triples = true, .open_shell = true,
          .conv_residual = 1e-11, .conv_energy = 1e-13};
}
void print_uhf(const char* label, const LocalCorrelationResult& r, const CanonicalUHF& ref) {
  double nl = 0, no = 0;
  for (std::size_t i = 0; i < r.n_lno.size(); ++i) nl += r.n_lno[i], no += r.n_occ[i];
  std::printf("local PRINT open shell %s: %zu clusters, occ %.1f, LNOs %.1f of %d; MP2 full %.2e, MP2 %.2e, CCSD %.2e, CCSD+MP2corr %.2e, "
              "(T) %.2e, CCSD(T)+MP2corr %.2e Eh (local - canonical; canonical CCSD %.10f, (T) %.10f)\n",
              label, r.n_lno.size(), no / r.n_lno.size(), nl / r.n_lno.size(), r.nvir, r.e_mp2_full - ref.mp2, r.e_mp2 - ref.mp2,
              r.e_ccsd - ref.ccsd, r.e_ccsd_corrected - ref.ccsd, r.e_triples - ref.t, r.e_ccsd_corrected + r.e_triples - ref.ccsd - ref.t,
              ref.ccsd, ref.t);
}
}  // namespace

TEST_CASE("local: open-shell local MP2 / CCSD / (T) without truncation reproduce canonical UHF, OH") {
  const Molecule mol = hydroxyl();
  SCF scf(mol, load_basis(mol, "def2-svp"), [] {
    Options o = scf_options();
    o.reference = Reference::Unrestricted;
    return o;
  }());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const Wavefunction& w = hf.wfn;
  for (int s = 0; s < 2; ++s) {  // per-spin localisation: a rotation within the occupied orbitals of that spin
    const LocalizedOrbitals l = localize_occupied(scf, hf, {.frozen_core = 1, .spin = s});
    const int nocc = s == 0 ? w.nalpha : w.nbeta;
    double dd = 0;
    for (std::size_t m = 0; m < w.nbf; ++m)
      for (std::size_t n = 0; n < w.nbf; ++n) {
        double d = 0;
        for (int i = 0; i < nocc; ++i) d += l.C(m, i) * l.C(n, i);
        dd = std::max(dd, std::abs(d - w.D[s](m, n)));
      }
    std::printf("local PRINT OH spin %d: Pipek-Mezey F %.10f (canonical %.10f), density %.1e\n", s, l.functional, l.functional_canonical, dd);
    CHECK(l.converged);
    CHECK(dd < kRotationTol);
    CHECK(l.functional >= l.functional_canonical);
  }
  const CanonicalUHF ref = canonical_uhf(scf, hf, 1);
  // Pipek-Mezey here (Foster-Boys on OH is checked against pyscf in its own case below; the Boys anchor of the
  // correlation energies is CH3, slow case)
  {
    const LocalCorrelationResult r = local_correlation(scf, hf, uhf_options(1, 0.0));
    print_uhf("OH PM lno 0", r, ref);
    REQUIRE(r.lmo_spin.size() == 7);
    CHECK(r.lmo_spin[3] == 0);
    CHECK(r.lmo_spin[4] == 1);
    double pairs = 0;
    for (double e : r.pair_energies.a) pairs += e;
    CHECK(std::abs(pairs - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_mp2_full - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
    CHECK(std::abs(r.e_triples - ref.t) < kAnchorTol);
  }
  // refused: UHF without open_shell (as before), open shell with domains or density, per-spin localisation of RHF
  CHECK_THROWS_AS(local_correlation(scf, hf, {.frozen_core = 1}), std::invalid_argument);
  LocalCorrelationOptions o = uhf_options(1, 0.0);
  o.domain_threshold = 1e-3;
  CHECK_THROWS_AS(local_correlation(scf, hf, o), std::invalid_argument);
  o = uhf_options(1, 0.0);
  o.density = true;
  CHECK_THROWS_AS(local_correlation(scf, hf, o), std::invalid_argument);
  CHECK_THROWS_AS(localize_occupied(scf, hf, {.frozen_core = 1, .spin = 2}), std::invalid_argument);
  const Molecule wmol = from_file("water.xyz");
  SCF rhf(wmol, load_basis(wmol, "sto-3g"), scf_options());
  const Result rr = rhf.run();
  REQUIRE(rr.converged);
  CHECK_THROWS_AS(localize_occupied(rhf, rr, {.spin = 0}), std::invalid_argument);
}

// Per-spin localisation of the OH UHF orbitals (def2-SVP, one frozen core orbital per spin) against pyscf 2.15.1
// (tools/gen_local_uhf_refs.py, 2026-12-02, its "+stability" lines, the same from the canonical and the atomic start;
// from the canonical start alone pyscf stops at alpha / beta Boys F 0.1155 / 0.1371). Foster-Boys on alpha used to
// throw "did not converge": the Jacobi sweeps stalled at a saddle point (orbital Hessian eigenvalue +8.5e-5), see
// localize.cpp; the second-order step leaves it.
namespace {
constexpr PyscfLoc kOHAlpha{1.9475172913, 6.2573048266, 3.5439295333};
constexpr PyscfLoc kOHBeta{1.9686021311, 4.6566298419, 2.5340528047};
}  // namespace

TEST_CASE("local: per-spin Foster-Boys and Pipek-Mezey of OH match pyscf") {
  const Molecule mol = hydroxyl();
  SCF scf(mol, load_basis(mol, "def2-svp"), [] {
    Options o = scf_options();
    o.reference = Reference::Unrestricted;
    return o;
  }());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  for (int s = 0; s < 2; ++s)
    for (Localization method : {Localization::Boys, Localization::PipekMezey}) {
      const PyscfLoc& ref = s == 0 ? kOHAlpha : kOHBeta;
      const bool boys = method == Localization::Boys;
      const LocalizedOrbitals l = localize_occupied(scf, hf, {.method = method, .frozen_core = 1, .spin = s});
      const double fref = boys ? ref.boys : ref.pm;
      std::printf("local PRINT OH spin %d %s: F %.10f (pyscf %.10f, diff %.2e), spread sum %.10f, sweeps %d\n", s, boys ? "Boys" : "Pipek-Mezey",
                  l.functional, fref, l.functional - fref, sum(l.spread), l.sweeps);
      CHECK(l.converged);
      CHECK(l.functional >= l.functional_canonical);
      CHECK(std::abs(l.functional - fref) < kPyscfTol);
      if (boys) CHECK(std::abs(sum(l.spread) - ref.boys_spread) < kPyscfTol);
    }
}

// Stage 5c: density fitting for the open-shell path. The canonical fitted UHF energies of df_correlation against pyscf
// 2.15.1 with the same auxiliary basis file (tools/gen_df_uhf_refs.py -> tests/ref/df_uhf_pyscf.txt), then the local ones
// against them at zero thresholds (asserted) and, for CH3 (slow), one truncated setting (printed).
namespace {
// pyscf 2.15.1 (tools/gen_df_uhf_refs.py, 2026-12-01): naux, E_HF, DF-UMP2, DF-UCCSD, DF-(T), exact UMP2 (correlation
// energies; def2-SVP UHF doublets, one frozen core orbital per spin, aux data/basis/def2-svp-rifit.gbs)
constexpr PyscfDF kDFOH{62, -75.325108417978, -0.148428251266, -0.163329169243, -0.001755068748, -0.148506041791, -0.163282986299};
constexpr PyscfDF kDFCH3{90, -39.532955446929, -0.126267066139, -0.148409486530, -0.002632590871, -0.126347696796, -0.148391631226};

void check_df_uhf(const Molecule& mol, const PyscfDF& ref, const char* label, bool truncated) {
  SCF scf(mol, load_basis(mol, "def2-svp"), [] {
    Options o = scf_options();
    o.reference = Reference::Unrestricted;
    return o;
  }());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const bite::Basis aux = load_basis(mol, "def2-svp-rifit");
  const DFCorrelationResult d = df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1, .ccsd = true, .triples = true,
                                                         .conv_energy = 1e-13, .conv_residual = 1e-11, .open_shell = true});
  std::printf("local PRINT df uhf %s: naux %d (pyscf %d); E_HF %.2e; DF-UMP2 %.14f (pyscf %.2e, minus exact UMP2 %.2e); DF-UCCSD %.2e; "
              "DF-(T) %.2e (DUSK - pyscf)\n",
              label, d.naux, ref.naux, hf.energy - ref.e_hf, d.e_mp2, d.e_mp2 - ref.dfmp2, d.e_mp2 - ref.mp2, d.e_ccsd - ref.dfccsd,
              d.e_triples - ref.dft);
  CHECK(d.naux == ref.naux);
  CHECK(std::abs(d.e_mp2 - ref.dfmp2) < kPyscfDFTol);
  CHECK(std::abs(d.e_ccsd - ref.dfccsd) < kPyscfDFTol);
  CHECK(std::abs(d.e_triples - ref.dft) < kPyscfDFTol);
  CHECK_THROWS_AS(df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1}), std::invalid_argument);  // UHF needs open_shell
  for (double lno : {0.0, 1e-5}) {
    if (lno > 0 && !truncated) continue;
    LocalCorrelationOptions o = uhf_options(1, lno);
    o.aux_basis = &aux;
    const LocalCorrelationResult r = local_correlation(scf, hf, o);
    std::printf("local PRINT df uhf %s lno %.0e: LNOs %.1f of %d; MP2 full %.2e, MP2 %.2e, CCSD %.2e, CCSD+MP2corr %.2e, (T) %.2e, "
                "CCSD(T)+MP2corr %.2e Eh (local - canonical fitted)\n",
                label, lno, [&] {
                  double s = 0;
                  for (int x : r.n_lno) s += x;
                  return s / r.n_lno.size();
                }(),
                r.nvir, r.e_mp2_full - d.e_mp2, r.e_mp2 - d.e_mp2, r.e_ccsd - d.e_ccsd, r.e_ccsd_corrected - d.e_ccsd, r.e_triples - d.e_triples,
                r.e_ccsd_corrected + r.e_triples - d.e_ccsd - d.e_triples);
    for (int x : r.n_aux) CHECK(x == d.naux);
    CHECK(std::abs(r.e_mp2_full - d.e_mp2) < kAnchorTol);
    if (lno == 0) {
      CHECK(std::abs(r.e_mp2 - d.e_mp2) < kAnchorTol);
      CHECK(std::abs(r.e_ccsd - d.e_ccsd) < kAnchorTol);
      CHECK(std::abs(r.e_triples - d.e_triples) < kAnchorTol);
    }
  }
}
}  // namespace

TEST_CASE("local: density-fitted open-shell correlation matches pyscf and the local one reproduces it, OH") {
  check_df_uhf(hydroxyl(), kDFOH, "OH", false);
}

TEST_CASE("slow-local: density-fitted open-shell correlation, CH3") { check_df_uhf(methyl(), kDFCH3, "CH3", true); }

// Stage 5b, truncation: CH3 (UHF doublet, def2-SVP, one frozen core orbital per spin), LNO thresholds fixed before the
// first run; errors against canonical UHF MP2 / CCSD / (T) printed, the zero-threshold anchor asserted.
TEST_CASE("slow-local: open-shell truncation, CH3") {
  const Molecule mol = methyl();
  SCF scf(mol, load_basis(mol, "def2-svp"), [] {
    Options o = scf_options();
    o.reference = Reference::Unrestricted;
    return o;
  }());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CanonicalUHF ref = canonical_uhf(scf, hf, 1);
  for (double lno : {0.0, 1e-4, 1e-5, 1e-6, 1e-7}) {
    const LocalCorrelationResult r = local_correlation(scf, hf, uhf_options(1, lno));
    char label[64];
    std::snprintf(label, sizeof label, "CH3 PM lno %.0e", lno);
    print_uhf(label, r, ref);
    CHECK(std::abs(r.e_mp2_full - ref.mp2) < kAnchorTol);
    if (lno == 0) {
      CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
      CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
      CHECK(std::abs(r.e_triples - ref.t) < kAnchorTol);
    }
  }
  LocalCorrelationOptions o = uhf_options(1, 1e-6);
  o.pair_threshold = 1e-5;
  print_uhf("CH3 PM lno 1e-6 pair 1e-5", local_correlation(scf, hf, o), ref);
  {
    const LocalCorrelationResult r = local_correlation(scf, hf, uhf_options(1, 0.0, Localization::Boys));
    print_uhf("CH3 Boys lno 0", r, ref);
    CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
    CHECK(std::abs(r.e_triples - ref.t) < kAnchorTol);
  }
}

// Stage 5a on the water dimer: anchor through both cluster paths (asserted), then truncated settings (printed; fixed
// before the first run).
TEST_CASE("slow-local: unrelaxed local densities, water dimer") {
  const Molecule mol = from_file("water_dimer.xyz");
  const bite::Basis basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const MP2Result m = mp2(scf, hf, {.frozen_core = 2, .relaxed = false});
  const CCResult c = cc(scf, hf, {.frozen_core = 2, .conv_energy = 1e-13, .conv_residual = 1e-11, .triples = false, .density = true});
  const auto mu_mp2 = dipole_of(mol, basis, m.D_unrelaxed), mu_cc = dipole_of(mol, basis, c.D);
  const Matrix& S = scf.overlap();
  struct Setting {
    double lno, pair, domain;
  };
  for (const Setting s : {Setting{0, 0, 0}, Setting{0, 1e-30, 1e-30}, Setting{1e-6, 0, 0}, Setting{1e-6, 1e-5, 0}, Setting{1e-6, 1e-5, 1e-3},
                          Setting{1e-5, 1e-4, 1e-2}, Setting{1e-7, 0, 0}}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 2, .lno_threshold = s.lno, .pair_threshold = s.pair, .domain_threshold = s.domain, .ccsd = true,
                  .density = true, .density_singles_correction = true, .conv_residual = 1e-11, .conv_energy = 1e-13});
    const double dm = max_dev(r.D_mp2, m.D_unrelaxed), dc = max_dev(r.D_ccsd, c.D), dcc = max_dev(r.D_ccsd_corrected, c.D);
    const auto mm = dipole_of(mol, basis, r.D_mp2), mc = dipole_of(mol, basis, r.D_ccsd), mcc = dipole_of(mol, basis, r.D_ccsd_corrected);
    const double nm = electrons(r.D_mp2, S) - 20, nc = electrons(r.D_ccsd, S) - 20, ncc = electrons(r.D_ccsd_corrected, S) - 20;
    std::printf("local PRINT density water dimer lno %.0e pair %.0e domain %.0e: MP2 max element %.2e, dipole max err %.2e; CCSD max element "
                "%.2e, dipole max err %.2e; singles-corrected CCSD %.2e, %.2e (canonical CCSD dipole %.6f %.6f %.6f); electrons %.1e / %.1e / "
                "%.1e\n",
                s.lno, s.pair, s.domain, dm, dipole_dev(mm, mu_mp2), dc, dipole_dev(mc, mu_cc), dcc, dipole_dev(mcc, mu_cc), mu_cc[0], mu_cc[1],
                mu_cc[2], nm, nc, ncc);
    const auto bm = mo_block_dev(r.D_mp2[0], m.D_unrelaxed[0], S, hf.wfn.C[0], 10);
    const auto bc = mo_block_dev(r.D_ccsd[0], c.D[0], S, hf.wfn.C[0], 10);
    const auto bcc = mo_block_dev(r.D_ccsd_corrected[0], c.D[0], S, hf.wfn.C[0], 10);
    std::printf("local PRINT   alpha density error in canonical MOs (oo / ov / vv): MP2 %.2e %.2e %.2e; CCSD %.2e %.2e %.2e; corrected %.2e %.2e "
                "%.2e\n",
                bm[0], bm[1], bm[2], bc[0], bc[1], bc[2], bcc[0], bcc[1], bcc[2]);
    CHECK(std::abs(nm) < kCountTol);
    CHECK(std::abs(nc) < kCountTol);
    CHECK(std::abs(ncc) < kCountTol);
    if (s.lno == 0) {
      CHECK(dm < kDensityTol);
      CHECK(dc < kDensityTol);
      CHECK(dcc < kDensityTol);
      CHECK(dipole_dev(mm, mu_mp2) < kDipoleTol);
      CHECK(dipole_dev(mc, mu_cc) < kDipoleTol);
      CHECK(dipole_dev(mcc, mu_cc) < kDipoleTol);
    }
    // Pinned (2026-12-02, bounds = measured value + about 10 %): the truncation error of the CCSD density sits in its ov
    // block (t1 / Lambda1 terms) and falls with the threshold, dipole 1.13e-3 (lno 1e-6) and 1.55e-4 au (1e-7); the
    // experimental singles correction measured 2.76e-4 and 4.19e-5 au there.
    if (s.lno == 1e-6 && s.pair == 0) {
      CHECK(dipole_dev(mc, mu_cc) < 1.25e-3);
      CHECK(dipole_dev(mcc, mu_cc) < 3.0e-4);
    }
    if (s.lno == 1e-7) {
      CHECK(dipole_dev(mc, mu_cc) < 1.7e-4);
      CHECK(dipole_dev(mcc, mu_cc) < 4.6e-5);
    }
  }
}

TEST_CASE("slow-local: localisation of ethane matches pyscf") {
  const Molecule mol = from_file("ethane.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  check_localisation(scf, hf, Localization::PipekMezey, 2, kEthane, "ethane");
  check_localisation(scf, hf, Localization::Boys, 2, kEthane, "ethane");
}

// Stage 2 on the water dimer: zero thresholds through the cluster paths (asserted), then strong pairs and domains
// (printed; nothing tuned on them). The settings of the table were fixed before the first run.
TEST_CASE("slow-local: strong pairs and atomic domains, water dimer") {
  const Molecule mol = from_file("water_dimer.xyz");
  SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const Canonical ref = canonical(scf, hf, 2, true);
  {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 2, .lno_threshold = 0, .pair_threshold = 1e-30, .domain_threshold = 1e-30, .ccsd = true,
                  .conv_residual = 1e-11, .conv_energy = 1e-13});
    std::printf("local PRINT cluster anchor water dimer: MP2 %.2e, CCSD %.2e\n", r.e_mp2 - ref.mp2, r.e_ccsd - ref.ccsd);
    CHECK(std::abs(r.e_mp2 - ref.mp2) < kAnchorTol);
    CHECK(std::abs(r.e_ccsd - ref.ccsd) < kAnchorTol);
  }
  struct Setting {
    double lno, pair, domain;
  };
  for (const Setting s : {Setting{1e-6, 1e-4, 0}, Setting{1e-6, 1e-5, 0}, Setting{1e-6, 0, 1e-2}, Setting{1e-6, 0, 1e-3},
                          Setting{1e-6, 0, 1e-4}, Setting{1e-6, 1e-5, 1e-3}}) {
    const LocalCorrelationResult r = local_correlation(
        scf, hf, {.frozen_core = 2, .lno_threshold = s.lno, .pair_threshold = s.pair, .domain_threshold = s.domain, .ccsd = true,
                  .conv_residual = 1e-11, .conv_energy = 1e-13});
    double occ = 0, bf = 0;
    for (std::size_t i = 0; i < r.n_occ.size(); ++i) occ += r.n_occ[i], bf += r.n_bf[i];
    std::printf("local PRINT stage2 water dimer lno %.0e pair %.0e domain %.0e: occ %.1f bf %.1f; MP2 %.4f %%; CCSD %.4f %%, "
                "corrected %.4f %% (err %.2e)\n",
                s.lno, s.pair, s.domain, occ / r.n_occ.size(), bf / r.n_occ.size(), 100 * r.e_mp2 / ref.mp2, 100 * r.e_ccsd / ref.ccsd,
                100 * r.e_ccsd_corrected / ref.ccsd, r.e_ccsd_corrected - ref.ccsd);
    CHECK(std::abs(r.e_mp2_full - ref.mp2) < kAnchorTol);
  }
}

TEST_CASE("slow-local: untruncated anchors and LNO truncation, water dimer and water") {
  {
    const Molecule mol = from_file("water_dimer.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    check_anchor(scf, hf, 2, true, "water dimer");
    truncation_table(scf, hf, 2, "water dimer");
  }
  {
    const Molecule mol = from_file("water.xyz");
    SCF scf(mol, load_basis(mol, "def2-svp"), scf_options());
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    truncation_table(scf, hf, 1, "water");
  }
}
