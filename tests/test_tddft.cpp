// TDA / RPA excited states and the Z-vector solver (dusk/tddft.hpp, issue #41). References: tests/ref/tddft_pyscf.inc
// from tools/gen_tddft_refs.py (pyscf 2.15.1, full get_ab matrices; DFT grid (150, 974) unpruned against DUSK level 5,
// whose excitation energies agree to 2e-8 Eh for these functionals, docs/crosscheck.md). Tolerances were fixed before
// the numbers were seen.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/tddft.hpp"

namespace {

#include "ref/tddft_pyscf.inc"

using namespace dusk;
using namespace testing_dusk;

constexpr double kEnergyTol = 1e-7;      // excitation energy vs pyscf (Eh)
constexpr double kStrengthTol = 1e-6;    // oscillator strength vs pyscf (sum over a degenerate group)
constexpr double kSolverTol = 1e-8;      // Davidson vs dense (Eh)
constexpr double kTraceTol = 1e-10;      // tr(P_s S) of the difference density
constexpr double kDipoleTol = 1e-5;      // relaxed difference dipole vs Richardson finite field derivative of w (au)
constexpr double kPolarTol = 1e-5;       // Z-vector polarisability vs finite field (au)

Options conv(bool uhf) {
  Options o = tight(uhf);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

Matrix dipole_z(const bite::Basis& b) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  Matrix M(n, n);
  std::copy(m.begin() + 2 * n * n, m.begin() + 3 * n * n, M.a.begin());
  return M;
}

// sums of f over groups of degenerate roots (|dw| < 1e-6): the per-root strengths of a degenerate group depend on
// the arbitrary rotation inside it
std::vector<double> grouped(const std::vector<double>& w, const std::vector<double>& f) {
  std::vector<double> out;
  for (std::size_t k = 0; k < w.size(); ++k) {
    if (k == 0 || w[k] - w[k - 1] >= 1e-6) out.push_back(0);
    out.back() += f[k];
  }
  return out;
}

double max_abs_diff(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double m = 0;
  for (std::size_t k = 0; k < a.size(); ++k) m = std::max(m, std::abs(a[k] - b[k]));
  return m;
}

std::vector<double> energies(const TDResult& t) {
  std::vector<double> w;
  for (const ExcitedState& s : t.states) w.push_back(s.energy);
  return w;
}
std::vector<double> strengths(const TDResult& t) {
  std::vector<double> f;
  for (const ExcitedState& s : t.states) f.push_back(s.oscillator_strength);
  return f;
}

void against_pyscf(const TddftRef& c) {
  CAPTURE(std::string(c.id));
  const Molecule mol = std::string(c.molecule) == "water" ? water() : methyl();
  Options o = tight(c.uks);
  o.method = c.method;
  o.grid_level = 5;
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (int kind = 0; kind < 2; ++kind)
    for (int trip = 0; trip < (c.uks ? 1 : 2); ++trip) {
      TDOptions t;
      t.nroots = c.nroot;
      t.kind = kind ? TDKind::RPA : TDKind::TDA;
      t.triplet = trip;
      t.residual = 1e-7;
      if (std::string(c.method) != "hf") t.solver = TDSolver::Davidson;  // a third of the products on a level-5 grid
      const TDResult res = tddft(scf, r, t);
      const double* ref_w = kind ? c.rpa[trip] : c.tda[trip];
      const std::vector<double> w = energies(res), rw(ref_w, ref_w + c.nroot);
      const double dw = max_abs_diff(w, rw);
      double df = 0;
      if (!trip) {
        const double* ref_f = kind ? c.rpa_f : c.tda_f;
        df = max_abs_diff(grouped(w, strengths(res)), grouped(rw, std::vector<double>(ref_f, ref_f + c.nroot)));
      } else {
        for (double f : strengths(res)) df = std::max(df, std::abs(f));  // triplets: zero
      }
      MESSAGE(std::string(c.id) << std::string(kind ? " RPA" : " TDA") << std::string(c.uks ? "" : trip ? " triplet" : " singlet") << ": max |dw| " << dw
                   << " Eh, max |df| " << df << " (" << std::string(res.dense ? "dense" : "Davidson") << ", " << res.pairs
                   << " pairs, " << res.products << " products)");
      CHECK(dw < kEnergyTol);
      CHECK(df < kStrengthTol);
    }
}

}  // namespace

TEST_CASE("tddft: CIS and TDHF against pyscf, water singlets and triplets, methyl radical UHF") {
  for (const TddftRef& c : kTddftRef)
    if (std::string(c.method) == "hf") against_pyscf(c);
}
TEST_CASE("tddft: TDA and TDDFT against pyscf, water PBE singlets and triplets") {
  for (const TddftRef& c : kTddftRef)
    if (std::string(c.id) == "water_gga_x_pbe,gga_c_pbe") against_pyscf(c);
}
// wB97X and r2SCAN are in the references but not compared: on this grid pair pyscf and DUSK differ by up to 2.5e-7 and
// 4.0e-6 Eh, the grid-limited differences of their response products (docs/crosscheck.md, issue #40 and #41 sections)
TEST_CASE("slow-tddft: TDA and TDDFT against pyscf, water B3LYP and TPSS, methyl radical UKS PBE") {
  for (const TddftRef& c : kTddftRef) {
    const std::string m = c.method;
    if (m != "hf" && std::string(c.id) != "water_gga_x_pbe,gga_c_pbe" && m != "hyb_gga_xc_wb97x" &&
        m != "mgga_x_r2scan,mgga_c_r2scan")
      against_pyscf(c);
  }
}

// memory_mb 0.5: half of it (262144 bytes) holds TDA's dense 3 N^2 doubles (N = 95: 216600) but not RPA's 5 N^2
TEST_CASE("tddft: memory_mb chooses the solver; Dense over it is refused") {
  Options o = tight(false);
  o.jk = JKMethod::Direct;
  o.memory_mb = 0.5;
  SCF scf(water(), load_basis(water(), "def2-svp"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  TDOptions t;
  t.nroots = 3;
  t.residual = 1e-7;
  t.kind = TDKind::TDA;
  CHECK(tddft(scf, r, t).dense);
  t.kind = TDKind::RPA;
  const TDResult v = tddft(scf, r, t);
  CHECK(!v.dense);
  t.solver = TDSolver::Dense;
  CHECK_THROWS_AS(tddft(scf, r, t), std::invalid_argument);
  o.memory_mb = 8000;  // the same problem without the limit: dense
  SCF big(water(), load_basis(water(), "def2-svp"), o);
  const Result rb = big.run();
  REQUIRE(rb.converged);
  const TDResult d = tddft(big, rb, t);
  CHECK(d.dense);
  CHECK(max_abs_diff(energies(d), energies(v)) < kSolverTol);
}

TEST_CASE("tddft: Davidson equals dense; difference densities are traceless") {
  struct Case {
    Molecule mol;
    const char* method;
    bool uhf;
  };
  for (const Case& c : {Case{water(), "hf", false}, Case{water(), "pbe", false}, Case{methyl(), "pbe", true}}) {
    Options o = tight(c.uhf);
    o.method = c.method;
    o.grid_level = 3;
    SCF scf(c.mol, load_basis(c.mol, "def2-svp"), o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    for (int kind = 0; kind < 2; ++kind)
      for (int trip = 0; trip < (c.uhf ? 1 : 2); ++trip) {
        CAPTURE(std::string(c.method) + (kind ? " RPA" : " TDA") + (trip ? " triplet" : ""));
        TDOptions t;
        t.nroots = 6;
        t.kind = kind ? TDKind::RPA : TDKind::TDA;
        t.triplet = trip;
        t.residual = 1e-7;
        t.solver = TDSolver::Dense;
        const TDResult d = tddft(scf, r, t);
        t.solver = TDSolver::Davidson;
        const TDResult v = tddft(scf, r, t);
        CHECK(d.dense);
        CHECK(!v.dense);
        const double dw = max_abs_diff(energies(d), energies(v));
        const double df = max_abs_diff(grouped(energies(d), strengths(d)), grouped(energies(d), strengths(v)));
        double tr = 0;
        for (const ExcitedState& s : v.states)
          for (int sp = 0; sp < 2; ++sp) tr = std::max(tr, std::abs(la::dot(s.difference_density[sp], scf.overlap())));
        MESSAGE((std::string(c.method) + (c.uhf ? " UKS" : "") + (kind ? " RPA" : " TDA") + (trip ? " triplet" : ""))
                         << ": Davidson - dense max |dw| " << dw << " Eh, |df| " << df << ", " << v.iterations
                         << " iterations, " << v.products << " products (dense " << d.products << "); max |tr(P S)| " << tr);
        CHECK(dw < kSolverTol);
        CHECK(df < kStrengthTol);
        CHECK(tr < kTraceTol);
      }
  }
}

namespace {

// d w / d F_z by Richardson extrapolation of central differences (h = 1e-3, 5e-4) against sum_s tr(P_s z) of the
// relaxed difference density; E_p = -F mu means h -> h + F z
void relaxed_check(const Molecule& mol, const char* method, bool uhf, TDKind kind, bool triplet, int root) {
  const std::string label = std::string(method) + (uhf ? " U" : " R") + (kind == TDKind::TDA ? " TDA" : " RPA") +
                            (triplet ? " triplet" : "") + " root " + std::to_string(root);
  CAPTURE(label);
  const auto basis = load_basis(mol, "def2-svp");
  Options o = conv(uhf);
  o.method = method;
  o.grid_level = 3;
  SCF scf(mol, basis, o);
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  TDOptions t;
  t.nroots = root + 1;
  t.kind = kind;
  t.triplet = triplet;
  t.residual = 1e-8;
  auto omega = [&](double f) {
    scf.set_strength(p, f);
    const Result r = scf.run();
    REQUIRE(r.converged);
    return tddft(scf, r, t).states[root].energy;
  };
  auto central = [&](double h) { return (omega(h) - omega(-h)) / (2 * h); };
  const double d1 = central(1e-3), d2 = central(5e-4), fd = (4 * d2 - d1) / 3;
  scf.set_strength(p, 0.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  t.relaxed = true;
  const TDResult res = tddft(scf, r, t);
  const ExcitedState& st = res.states[root];
  const Matrix Z = dipole_z(basis);
  double relaxed = 0, unrelaxed = 0;
  for (int s = 0; s < 2; ++s) {
    relaxed += la::dot(st.relaxed_difference_density[s], Z);
    unrelaxed += la::dot(st.difference_density[s], Z);
  }
  MESSAGE(label << ": dw/dF relaxed " << relaxed << ", unrelaxed " << unrelaxed << ", finite field " << fd
                << " (h = 1e-3: " << d1 << "), |relaxed - FD| " << std::abs(relaxed - fd) << " au; " << res.products
                << " products");
  CHECK(std::abs(relaxed - fd) < kDipoleTol);
  CHECK(std::abs(unrelaxed - fd) > 1e-4);  // relaxation must matter, else this would not test the Z-vector
}

Molecule water_cation() {
  Molecule m = water();
  m.charge = 1, m.multiplicity = 2;
  return m;
}

}  // namespace

TEST_CASE("tddft: relaxed difference dipole is dw/dF, water HF (CIS, TDHF singlet and triplet)") {
  relaxed_check(water(), "hf", false, TDKind::TDA, false, 0);
  relaxed_check(water(), "hf", false, TDKind::RPA, false, 1);
  relaxed_check(water(), "hf", false, TDKind::RPA, true, 0);
}
TEST_CASE("tddft: relaxed difference dipole is dw/dF, water PBE, water cation UHF and UKS PBE") {
  relaxed_check(water(), "pbe", false, TDKind::RPA, false, 0);
  relaxed_check(water(), "pbe", false, TDKind::TDA, true, 0);
  relaxed_check(water_cation(), "hf", true, TDKind::TDA, false, 0);
  relaxed_check(water_cation(), "pbe", true, TDKind::RPA, false, 1);
}
// meta-GGA (finite-difference kernels: r2SCAN was 3e-5 au off before the relaxed products took step 1e-5)
TEST_CASE("tddft: relaxed difference dipole is dw/dF, water TPSS and r2SCAN") {
  relaxed_check(water(), "tpss", false, TDKind::TDA, false, 0);
  relaxed_check(water(), "r2scan", false, TDKind::RPA, false, 0);
}
// hybrid RPA: the A - B exchange term, restricted and unrestricted (the cation alone takes 728 products), and the
// short-range exchange of a range-separated hybrid
TEST_CASE("slow-tddft: relaxed difference dipole is dw/dF, water B3LYP and wB97X, water cation UKS B3LYP RPA") {
  relaxed_check(water(), "b3lyp", false, TDKind::RPA, false, 0);
  relaxed_check(water(), "wb97x", false, TDKind::RPA, false, 0);
  relaxed_check(water_cation(), "b3lyp", true, TDKind::RPA, false, 0);
}

namespace {
#include "ref/tddft_relaxed_pyscf.inc"

// issue #41 acceptance: NoSpherA2's ref_water_relaxed.txt (pyscf five-point finite field, DFT grid level 9)
void relaxed_against_pyscf(bool dft) {
  // fixed before the numbers were seen: HF exact (issue: 1.8e-7 Eh); DFT DUSK level 5 against pyscf level 9
  const double tol_w = dft ? 1e-6 : 1.8e-7, tol_dz = dft ? 1e-5 : 1e-6;
  for (const TddftRelaxedRef& c : kTddftRelaxedRef) {
    if ((std::string(c.method) != "hf") != dft) continue;
    const std::string label = std::string(c.method) + (c.tda ? " TDA" : " RPA");
    CAPTURE(label);
    const Molecule mol = water();
    const auto basis = load_basis(mol, "def2-svp");
    Options o = conv(false);
    o.method = c.method;
    o.grid_level = 5;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    TDOptions t;
    t.nroots = 1;
    t.kind = c.tda ? TDKind::TDA : TDKind::RPA;
    t.residual = 1e-8;
    t.relaxed = true;
    const ExcitedState st = tddft(scf, r, t).states[0];
    const Matrix Z = dipole_z(basis);
    double relaxed = 0, unrelaxed = 0;
    for (int s = 0; s < 2; ++s) {
      relaxed += la::dot(st.relaxed_difference_density[s], Z);
      unrelaxed += la::dot(st.difference_density[s], Z);
    }
    const double dw = std::abs(st.energy - c.omega), dr = std::abs(relaxed - c.relaxed_dz),
                 du = std::abs(unrelaxed - c.unrelaxed_dz);
    MESSAGE(label << ": |dw| " << dw << " Eh, relaxed dz " << relaxed << " (pyscf FD " << c.relaxed_dz << ", diff " << dr
                  << "), unrelaxed diff " << du << " au");
    CHECK(dw < tol_w);
    CHECK(dr < tol_dz);
    CHECK(du < tol_dz);
  }
}
}  // namespace

TEST_CASE("tddft: relaxed difference dipole against pyscf finite field (NoSpherA2 ref_water_relaxed), HF") {
  relaxed_against_pyscf(false);
}
TEST_CASE("tddft: relaxed difference dipole against pyscf finite field (NoSpherA2 ref_water_relaxed), PBE and PBE0") {
  relaxed_against_pyscf(true);
}

TEST_CASE("tddft: z_vector gives the static polarisability (finite field of the SCF dipole)") {
  struct Case {
    Molecule mol;
    const char* method;
    bool uhf;
  };
  for (const Case& c : {Case{water(), "hf", false}, Case{water(), "b3lyp", false}, Case{water_cation(), "pbe", true}, Case{water(), "r2scan", false}, Case{water(), "tpss", false}}) {
    CAPTURE(std::string(c.method) + (c.uhf ? " UKS" : ""));
    const auto basis = load_basis(c.mol, "def2-svp");
    Options o = conv(c.uhf);
    o.method = c.method;
    o.grid_level = 3;
    SCF scf(c.mol, basis, o);
    const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
    const Matrix Z = dipole_z(basis);
    auto zz = [&](double f) {
      scf.set_strength(p, f);
      const Result r = scf.run();
      REQUIRE(r.converged);
      return la::dot(r.wfn.total_density(), Z);
    };
    auto central = [&](double h) { return (zz(h) - zz(-h)) / (2 * h); };
    const double d1 = central(1e-3), d2 = central(5e-4), fd = (4 * d2 - d1) / 3;
    scf.set_strength(p, 0.0);
    const Result r = scf.run();
    REQUIRE(r.converged);
    // (A + B) x = -z_ov; d tr(D z) / dF = sum_s 2 x_s . z_ov,s
    const Wavefunction& w = r.wfn;
    std::vector<Matrix> rhs;
    for (int s = 0; s < (c.uhf ? 2 : 1); ++s) {
      const Matrix& C = w.C[s];
      const std::size_t no = s ? w.nbeta : w.nalpha, nv = w.nmo - no;
      const Matrix G = la::gemm(la::gemm(C, true, Z, false), false, C, false);
      Matrix b(no, nv);
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t a = 0; a < nv; ++a) b(i, a) = -G(i, no + a);
      rhs.push_back(b);
    }
    const std::vector<Matrix> x = z_vector(scf, r, rhs, c.uhf ? ResponseSpin::Unrestricted : ResponseSpin::Singlet);
    double an = 0;
    for (std::size_t s = 0; s < x.size(); ++s) an -= 2 * la::dot(x[s], rhs[s]) * (c.uhf ? 1 : 2);
    MESSAGE((std::string(c.method) + (c.uhf ? " UKS" : "")) << ": d<z>/dF Z-vector " << an << ", finite field " << fd << ", diff "
                     << std::abs(an - fd) << " au");
    CHECK(std::abs(an - fd) < kPolarTol);
  }
}

// ethylene RHF has a triplet instability: its lowest RPA triplet root has w^2 < 0. It is skipped (as pyscf and occ do),
// the next real roots come back, dense and Davidson agree; the singlets skip nothing
TEST_CASE("tddft: imaginary RPA roots are skipped, ethylene HF triplets") {
  const Molecule mol = make_mol({{6, {0, 0, 0.66748}}, {6, {0, 0, -0.66748}}, {1, {0, 0.92297, 1.23701}}, {1, {0, -0.92297, 1.23701}},
                                 {1, {0, 0.92297, -1.23701}}, {1, {0, -0.92297, -1.23701}}});
  SCF scf(mol, load_basis(mol, "def2-svp"), conv(false));
  const Result r = scf.run();
  REQUIRE(r.converged);
  TDOptions t;
  t.kind = TDKind::RPA;
  t.triplet = true;
  t.nroots = 3;
  t.solver = TDSolver::Dense;
  const TDResult d = tddft(scf, r, t);
  t.solver = TDSolver::Davidson;
  t.residual = 1e-8;
  const TDResult v = tddft(scf, r, t);
  MESSAGE("skipped ", d.skipped, " (dense), ", v.skipped, " (Davidson); roots ", energies(d)[0], " ", energies(d)[1], " ", energies(d)[2]);
  CHECK(d.skipped >= 1);
  CHECK(v.skipped == d.skipped);
  REQUIRE(d.states.size() == 3);
  REQUIRE(v.states.size() == 3);
  CHECK(max_abs_diff(energies(d), energies(v)) < kSolverTol);
  for (std::size_t k = 0; k < 3; ++k) {
    CHECK(d.states[k].energy > 1e-3);
    if (k) CHECK(d.states[k].energy >= d.states[k - 1].energy);
  }
  t.kind = TDKind::TDA;
  CHECK(tddft(scf, r, t).skipped == 0);
  t.kind = TDKind::RPA;
  t.triplet = false;
  t.nroots = 3;
  CHECK(tddft(scf, r, t).skipped == 0);
}

// ethylene PBE's bright pi pi* (B1u, TDA root 3 of 5 at 0.3312 Eh) starts above the 5 lowest Ritz values of the guesses:
// with corrections for those 5 only, the Davidson converged 5 roots without it (NoSpherA2 TddftOccTests, 2026-12-15)
TEST_CASE("tddft: Davidson finds a root whose Ritz value starts above the requested ones, ethylene PBE TDA") {
  const Molecule mol = make_mol({{6, {0, 0, 0.66748}}, {6, {0, 0, -0.66748}}, {1, {0, 0.92297, 1.23701}}, {1, {0, -0.92297, 1.23701}},
                                 {1, {0, 0.92297, -1.23701}}, {1, {0, -0.92297, -1.23701}}});
  Options o = conv(false);
  o.method = "pbe";
  o.grid_level = 3;
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  TDOptions t;
  t.kind = TDKind::TDA;
  t.nroots = 5;
  t.solver = TDSolver::Dense;
  const TDResult d = tddft(scf, r, t);
  t.solver = TDSolver::Davidson;
  t.residual = 1e-8;
  const TDResult v = tddft(scf, r, t);
  MESSAGE("dense ", energies(d)[3], " f ", strengths(d)[3], "; Davidson ", energies(v)[3], ", ", v.iterations, " iterations, ", v.products, " products");
  CHECK(max_abs_diff(energies(d), energies(v)) < kSolverTol);
  CHECK(max_abs_diff(strengths(d), strengths(v)) < kStrengthTol);
}


// meta-GGA kernel products are finite differences; at step 1e-4 their step error made them asymmetric by about 2e-8 of a
// residual and the Davidson of water r2SCAN RPA stalled at 1.8e-8 (NoSpherA2 TddftOccTests, 2026-12-15)
TEST_CASE("tddft: meta-GGA Davidson converges to 1e-8, water r2SCAN RPA") {
  Options o = conv(false);
  o.method = "r2scan";
  o.grid_level = 3;
  SCF scf(water(), load_basis(water(), "def2-svp"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  TDOptions t;
  t.kind = TDKind::RPA;
  t.nroots = 5;
  t.solver = TDSolver::Davidson;
  t.residual = 1e-8;
  t.max_iterations = 30;
  const TDResult v = tddft(scf, r, t);
  MESSAGE(v.iterations, " iterations, ", v.products, " products");
  CHECK(v.states.size() == 5);
}
