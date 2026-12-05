// Solver features ported from NoSpherA2's SCF_solver: stability analysis and instability following, the confirmation
// iteration, SOSCF, the rescue, the stabilisers' switch-off, the broken-symmetry guess, <S^2>, NoSpherA2's convergence
// measures, the Hessian check, the commutator-drop full rebuild and the exact-evaluation hint for perturbations.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/dusk.h"

using namespace dusk;
using namespace testing_dusk;

namespace {

Molecule stretched_h2() { return make_mol({{1, {0, 0, 0}}, {1, {0, 0, 2.5}}}); }

Molecule stretched_water() {
  const double r = 2.0, a = 104.5 / 2 * 3.14159265358979323846 / 180;
  return make_mol({{8, {0, 0, 0}}, {1, {0, r * std::sin(a), -r * std::cos(a)}}, {1, {0, -r * std::sin(a), -r * std::cos(a)}}});
}

// records the exact_evaluation flag of every evaluate(); zero energy, so the run is the unperturbed one
struct Exactness : Perturbation {
  std::vector<bool> flags;
  bool next = true;
  void exact_evaluation(bool exact) override { next = exact; }
  double evaluate(const Matrix&, Matrix&) override { return flags.push_back(next), 0.0; }
};

// largest off-diagonal element of C^T F C and largest |diagonal - eps|
void canonical_error(const Wavefunction& w, int s, double& off, double& diag) {
  const Matrix M = la::gemm(la::gemm(w.C[s], true, w.F[s], false), false, w.C[s], false);
  off = diag = 0;
  for (std::size_t i = 0; i < M.rows; ++i)
    for (std::size_t j = 0; j < M.cols; ++j)
      if (i == j) diag = std::max(diag, std::abs(M(i, i) - w.eps[s][i]));
      else off = std::max(off, std::abs(M(i, j)));
}

std::string fmt(double x) {
  char b[32];
  std::snprintf(b, sizeof b, "%.3e", x);
  return b;
}

std::string fix10(double x) {  // energies in messages: doctest prints a double with 6 digits
  char b[40];
  std::snprintf(b, sizeof b, "%.10f", x);
  return b;
}

}  // namespace

TEST_CASE("solver: stability analysis on a minimum, also after a DIIS-only run") {
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
    Options o = tight();
    o.second_order = so;
    const Result a = run(water(), "def2-svp", o);
    o.stability_check = true;
    const Result b = run(water(), "def2-svp", o);
    REQUIRE(a.converged);
    REQUIRE(b.converged);
    CHECK(b.energy == doctest::Approx(a.energy).epsilon(1e-12));
    REQUIRE(!std::isnan(b.lowest_hessian_eigenvalue));
    CHECK(b.lowest_hessian_eigenvalue > 0);
    CHECK(b.stability_follows == 0);
    if (so == SecondOrder::Off) CHECK(b.response_builds > a.response_builds);  // Auto: run a may have had its own check
    MESSAGE("water RHF, second order ", std::string(so == SecondOrder::Off ? "Off" : "Auto"), ": lowest Hessian eigenvalue ",
            b.lowest_hessian_eigenvalue, ", ", b.response_builds - a.response_builds, " response builds");
  }
}

TEST_CASE("solver: stability analysis follows the spin-symmetric UHF saddle of stretched H2 and water downhill") {
  struct Case {
    const char* name;
    Molecule mol;
  };
  for (const Case& c : {Case{"H2 at 2.5 A", stretched_h2()}, Case{"water at 2 A", stretched_water()}}) {
    Options o = tight(true);
    const Result sym = run(c.mol, "def2-svp", o);  // alpha = beta from the SAD guess: the spin-symmetric solution
    o.stability_check = true;
    const Result b = run(c.mol, "def2-svp", o);
    CAPTURE(std::string(c.name));
    MESSAGE(std::string(c.name), ": symmetric ", sym.energy, " <S^2> ", sym.s_squared, ", after the stability analysis ", b.energy,
            " <S^2> ", b.s_squared, ", ", b.stability_follows, " follows, lowest eigenvalue ", b.lowest_hessian_eigenvalue);
    REQUIRE(sym.converged);
    REQUIRE(b.converged);
    CHECK(std::abs(sym.s_squared) < 1e-8);
    CHECK(b.stability_follows >= 1);
    CHECK(b.energy < sym.energy - 1e-3);
    CHECK(b.s_squared > 0.1);
    if (b.stability_follows < 2) CHECK(b.lowest_hessian_eigenvalue > -1e-4);
  }
}

TEST_CASE("solver: broken-symmetry guess reaches the solution the stability analysis finds") {
  const Molecule h2 = stretched_h2();
  Options o = tight(true);
  o.broken_symmetry = 45;
  const Result bs = run(h2, "def2-svp", o);
  o.broken_symmetry = 0;
  o.stability_check = true;
  const Result st = run(h2, "def2-svp", o);
  REQUIRE(bs.converged);
  REQUIRE(st.converged);
  MESSAGE("H2 at 2.5 A: broken symmetry ", bs.energy, " <S^2> ", bs.s_squared, ", stability ", st.energy);
  CHECK(std::abs(bs.energy - st.energy) < 1e-7);
  CHECK(bs.s_squared > 0.5);
  // RHF ignores it (no spin blocks to break)
  Options r = tight();
  r.broken_symmetry = 45;
  CHECK(run(h2, "def2-svp", r).s_squared == 0.0);
}

TEST_CASE("solver: confirmation iteration returns canonical orbitals and costs one iteration") {
  for (bool uhf : {false, true}) {
    for (SecondOrder so : {SecondOrder::Off, SecondOrder::On}) {
      const Molecule mol = uhf ? methyl() : water();
      Options o = tight(uhf);
      o.second_order = so;
      const Result a = run(mol, "def2-svp", o);
      o.confirm_convergence = true;
      const Result b = run(mol, "def2-svp", o);
      CAPTURE(uhf);
      CAPTURE(so == SecondOrder::On);
      REQUIRE(a.converged);
      REQUIRE(b.converged);
      CHECK(std::abs(a.energy - b.energy) < 1e-9);
      CHECK(b.iterations == a.iterations + 1);
      for (int s = 0; s < (uhf ? 2 : 1); ++s) {
        double off, diag;
        canonical_error(b.wfn, s, off, diag);
        CHECK(off < 1e-9);
        CHECK(diag < 1e-9);
      }
      CHECK(b.criteria.energy < o.convergence.energy);
      CHECK(b.criteria.density_max < o.convergence.density_max);
    }
  }
}

TEST_CASE("solver: SOSCF between DIIS and second order reaches the DIIS energy") {
  struct Case {
    const char* name;
    Molecule mol;
    bool uhf;
  };
  const std::vector<Case> cases = {{"water RHF", water(), false},
                                   {"methyl UHF", methyl(), true},
                                   {"O2 triplet UHF", make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3), true},
                                   {"stretched water RHF", stretched_water(), false}};
  for (const auto& c : cases) {
    Options o = tight(c.uhf);
    const Result ref = run(c.mol, "def2-svp", o);
    o.soscf = true;
    for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
      o.second_order = so;
      const Result r = run(c.mol, "def2-svp", o);
      CAPTURE(std::string(c.name));
      CAPTURE(so == SecondOrder::Auto);
      MESSAGE(std::string(c.name), std::string(so == SecondOrder::Auto ? " Auto" : " Off"), ": SOSCF ", r.iterations, " iterations (", r.fock_builds,
              " Fock builds) against ", ref.iterations, " (", ref.fock_builds, ")");
      REQUIRE(ref.converged);
      CHECK(r.converged);
      if (r.converged) CHECK(std::abs(r.energy - ref.energy) < 1e-7);
    }
  }
}

TEST_CASE("solver: level shift and damping switched off below their commutator thresholds") {
  Options o;  // the default thresholds: a damping held at 0.5 converges only linearly
  o.verbosity = 0;
  o.max_iterations = 300;
  o.second_order = SecondOrder::Off;
  o.level_shift = 0.5;
  o.damping = 0.5;
  o.damping_eases = false;  // the switch-off alone
  const Result held = run(water(), "def2-svp", o);
  o.level_shift_off = 1e-2;
  o.damping_off = 1e-2;
  const Result off = run(water(), "def2-svp", o);
  REQUIRE(held.converged);
  REQUIRE(off.converged);
  CHECK(std::abs(held.energy - off.energy) < 1e-6);
  CHECK(off.iterations < held.iterations);
  MESSAGE("water RHF, shift 0.5 and damping 0.5: held ", held.iterations, " iterations, off below 1e-2 ", off.iterations);
}

TEST_CASE("solver: a fixed damping eased as NoSpherA2 does") {
  // NoSpherA2's `slow_conv` (damping 0.8 until the DIIS error is below 1e-5): held it costs DUSK far more iterations than
  // NoSpherA2 needs (P1/sto-3g, lambda 0: 45 against 25); eased by a quarter per tenfold fall of |dE| it does not
  int bound = 30;  // the level shift from the orbitals, not from the damped density: water 26 (37 from D), stretched 44 (66)
  for (const Molecule& mol : {water(), stretched_water()}) {
    Options o = tight();
    o.second_order = SecondOrder::Off;
    o.damping = 0.8, o.damping_off = 1e-5;
    o.max_iterations = 300;
    o.soscf = false;  // damping acts on DIIS steps only: the comparison without SOSCF taking over
    CHECK(o.damping_eases);  // the default, as in NoSpherA2
    const Result eased = run(mol, "def2-svp", o);
    o.damping_eases = false;
    const Result held = run(mol, "def2-svp", o);
    REQUIRE(held.converged);
    REQUIRE(eased.converged);
    CHECK(std::abs(held.energy - eased.energy) < 1e-7);
    CHECK(eased.iterations < held.iterations);
    // NoSpherA2's slow_conv in full: also a level shift of 1 Eh until 1e-5
    o.damping_eases = true;
    o.level_shift = 1.0, o.level_shift_off = 1e-5;
    const Result slow = run(mol, "def2-svp", o);
    REQUIRE(slow.converged);
    CHECK(std::abs(slow.energy - eased.energy) < 1e-7);
    CHECK(slow.iterations <= bound);
    bound = 50;
    MESSAGE("damping 0.8: held ", held.iterations, " iterations, eased ", eased.iterations, "; with a level shift of 1 Eh ",
            slow.iterations);
  }
}

TEST_CASE("solver: NoSpherA2 convergence measures and preset, criteria and <S^2> in the result") {
  Options o;
  o.verbosity = 0;
  o.convergence = Convergence::nosphera2();
  const Result r = run(water(), "def2-svp", o);
  REQUIRE(r.converged);
  CHECK(o.convergence.gradient_norm);
  CHECK(o.convergence.commutator_ao);
  CHECK(r.criteria.energy < 1e-6);
  CHECK(r.criteria.commutator < 1e-5);
  CHECK(r.criteria.gradient < 7e-5);
  CHECK(r.criteria.density_rms < 1e-6);
  CHECK(r.criteria.density_max < 1e-5);
  CHECK(std::abs(r.energy - run(water(), "def2-svp", tight()).energy) < 1e-6);
  CHECK(r.s_squared == 0.0);
  const Result m = run(methyl(), "def2-svp", tight(true));
  REQUIRE(m.converged);
  CHECK(m.s_squared > 0.75);
  CHECK(m.s_squared < 0.80);
  MESSAGE("methyl UHF/def2-SVP <S^2> = ", m.s_squared);
}

TEST_CASE("solver: Hessian check, full rebuild on a commutator drop, rescues on an easy run") {
  Options o = tight();
  o.check_hessian = true;
  const Result h = run(water(), "def2-svp", o);
  REQUIRE(h.converged);
  REQUIRE(!std::isnan(h.hessian_check));
  CHECK(h.hessian_check < 1e-5);
  MESSAGE("water RHF Hessian check: ", h.hessian_check);

  const Result ref = run(water(), "def2-svp", tight());
  Options d = tight();
  d.full_rebuild_drop = 10;
  d.rescues = 3;
  const Result r = run(water(), "def2-svp", d);
  REQUIRE(r.converged);
  CHECK(std::abs(r.energy - ref.energy) < 1e-9);
  CHECK(r.rescues == 0);
}

TEST_CASE("solver: perturbations are told when an evaluation must be exact") {
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::On}) {
    Options o = tight();
    o.second_order = so;
    o.confirm_convergence = true;
    SCF scf(water(), load_basis(water(), "def2-svp"), o);
    auto p = std::make_shared<Exactness>();
    scf.add_perturbation(p, 1.0);
    REQUIRE(scf.run().converged);
    REQUIRE(p->flags.size() >= 2);
    CAPTURE(so == SecondOrder::On);
    CHECK(p->flags.back());  // the confirmation iteration
    for (std::size_t k = 0; k + 1 < p->flags.size(); ++k) CHECK(p->flags[k] == (so == SecondOrder::On));
  }
}

TEST_CASE("solver: invalid options are rejected") {
  auto bad = [](auto set) {
    Options o = tight();
    set(o);
    SCF scf(water(), load_basis(water(), "sto-3g"), o);
    CHECK_THROWS_AS(scf.run(), std::invalid_argument);
  };
  bad([](Options& o) { o.soscf_start = 0; });
  bad([](Options& o) { o.second_order_start = -1; });
  bad([](Options& o) { o.rescues = -1; });
  bad([](Options& o) { o.level_shift_off = -1; });
  bad([](Options& o) { o.damping_off = -1; });
  bad([](Options& o) { o.full_rebuild_drop = 0.5; });
  bad([](Options& o) { o.broken_symmetry = std::nan(""); });
}

TEST_CASE("solver: C interface carries the new options and results") {
  dusk_options d;
  dusk_options_default(&d);
  const Options ref;
  CHECK(d.stability_check == (int)ref.stability_check);
  CHECK(d.confirm_convergence == (int)ref.confirm_convergence);
  CHECK(d.soscf_start == ref.soscf_start);
  CHECK(d.rescues == ref.rescues);
  CHECK(d.full_rebuild_drop == ref.full_rebuild_drop);
  const Molecule mol = stretched_h2();
  std::vector<int> Z;
  std::vector<double> xyz;
  for (const auto& a : mol.atoms) Z.push_back(a.Z), xyz.insert(xyz.end(), a.position.begin(), a.position.end());
  dusk_scf* h = dusk_create(Z.size(), Z.data(), xyz.data(), 0, 1, "def2-svp", nullptr);
  REQUIRE(h);
  d.reference = DUSK_UNRESTRICTED;
  d.verbosity = 0;
  d.stability_check = 1;
  d.confirm_convergence = 1;
  REQUIRE(dusk_set_options(h, &d) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h, &r) == 0);
  CHECK(r.stability_follows >= 1);
  CHECK(r.s_squared > 0.5);
  CHECK(r.crit_energy < d.conv_energy);
  CHECK(std::isnan(r.hessian_check));
  dusk_destroy(h);
}

// ROHF: WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET; read the warning at the top of src/scf/rohf.hpp. These cases only
// check the implementation against itself and against the conditions an ROHF solution must meet; nothing here
// validates it against another program.
namespace {
// the ROHF stationarity conditions in the returned orbitals: F_minority(o,c), F_majority(v,o) and (F_a + F_b)(v,c)
double rohf_residual(const Result& r) {
  const Wavefunction& w = r.wfn;
  const Matrix Ma = la::gemm(la::gemm(w.C[0], true, w.F[0], false), false, w.C[0], false);
  const Matrix Mb = la::gemm(la::gemm(w.C[0], true, w.F[1], false), false, w.C[0], false);
  const std::size_t nc = w.nbeta, nM = w.nalpha, m = w.nmo;
  double x = 0;
  for (std::size_t i = 0; i < nM; ++i)
    for (std::size_t a = i < nc ? nc : nM; a < m; ++a) {
      const double v = i < nc && a < nM ? Mb(a, i) : i >= nc ? Ma(a, i) : Ma(a, i) + Mb(a, i);
      x = std::max(x, std::abs(v));
    }
  return x;
}
}  // namespace

TEST_CASE("solver: ROHF (experimental) is RHF for a closed shell, stationary and spin-pure for open shells") {
  Options cs = tight();
  const double e_rhf = run(water(), "def2-svp", cs).energy;
  cs.reference = Reference::RestrictedOpen;
  const Result w = run(water(), "def2-svp", cs);
  REQUIRE(w.converged);
  CHECK(std::abs(w.energy - e_rhf) < 1e-9);
  struct Case {
    const char* name;
    Molecule mol;
  };
  for (const Case& c : {Case{"methyl", methyl()}, Case{"O2 triplet", make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3)}}) {
    CAPTURE(std::string(c.name));
    const Result u = run(c.mol, "def2-svp", tight(true));
    Options o = tight(true);
    o.reference = Reference::RestrictedOpen;
    Result r[3];
    const char* label[3] = {"DIIS", "second order", "SOSCF + stability + confirmation"};
    for (int k = 0; k < 3; ++k) {
      Options ok = o;
      ok.second_order = k == 0 ? SecondOrder::Off : k == 1 ? SecondOrder::On : SecondOrder::Auto;
      if (k == 2) ok.soscf = ok.stability_check = ok.confirm_convergence = true;
      r[k] = run(c.mol, "def2-svp", ok);
      CAPTURE(std::string(label[k]));
      REQUIRE(r[k].converged);
      CHECK(r[k].wfn.restricted_open);
      double dc = 0;
      for (std::size_t i = 0; i < r[k].wfn.C[0].a.size(); ++i) dc = std::max(dc, std::abs(r[k].wfn.C[0].a[i] - r[k].wfn.C[1].a[i]));
      CHECK(dc == 0.0);
      const double sz = 0.5 * (r[k].wfn.nalpha - r[k].wfn.nbeta);
      CHECK(std::abs(r[k].s_squared - sz * (sz + 1)) < 1e-10);
      CHECK(rohf_residual(r[k]) < 1e-5);
      // the stability analysis may leave an ROHF saddle point (O2: DIIS and second order both stop on one)
      if (k < 2) CHECK(std::abs(r[k].energy - r[0].energy) < 1e-8);
      else CHECK(r[k].energy < r[0].energy + 1e-8);
      char e[32];
      std::snprintf(e, sizeof e, "%.10f", r[k].energy);
      MESSAGE(std::string(c.name), " ROHF/def2-SVP, ", std::string(label[k]), ": ", std::string(e), " (", r[k].iterations,
              " iterations), UHF ", u.energy, ", stationarity residual ", rohf_residual(r[k]), ", lowest eigenvalue ",
              r[k].lowest_hessian_eigenvalue);
    }
    CHECK(r[0].energy > u.energy);
    CHECK(r[0].energy - u.energy < 0.05);
    if (!std::isnan(r[2].lowest_hessian_eigenvalue)) CHECK(r[2].lowest_hessian_eigenvalue > -1e-4);
  }
}

TEST_CASE("solver: ROHF (experimental) Hessian-vector product against finite differences") {
  for (const char* method : {"hf", "pbe"}) {
    Options o = tight(true);
    o.reference = Reference::RestrictedOpen;
    o.method = method;
    o.check_hessian = true;
    const Result r = run(methyl(), "def2-svp", o);
    CAPTURE(std::string(method));
    REQUIRE(r.converged);
    REQUIRE(!std::isnan(r.hessian_check));
    CHECK(r.hessian_check < 1e-5);
    MESSAGE("methyl RO", std::string(method), "/def2-SVP Hessian check: ", r.hessian_check);
  }
}

// References: ORCA 6.1.0, def2-SVP, exact integrals, VeryTightSCF, the same coordinates in bohr (tools/orca_solver_refs.py
// -> tests/ref/orca_solver.json). ROHF: WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET (src/scf/rohf.hpp); agreeing with
// ORCA here does not lift that warning.
TEST_CASE("solver: ROHF and the stability analysis against ORCA 6.1.0") {
  const Molecule o2 = make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3);
  Options ro = tight(true);
  ro.reference = Reference::RestrictedOpen;

  // ROHF methyl: a minimum, ORCA's energy
  Options so = ro;
  so.stability_check = true;
  const Result me = run(methyl(), "def2-svp", so);
  REQUIRE(me.converged);
  CHECK(std::abs(me.energy - -39.528878261728) < 1e-7);
  CHECK(me.stability_follows == 0);
  CHECK(me.lowest_hessian_eigenvalue > 0);

  // ROHF O2: ORCA's solution is a saddle point of the ROHF energy (Hessian eigenvalue -0.0263 measured). The reference
  // check is there: DIIS and second order without the stability analysis must stop at ORCA's point. The stability
  // analysis then goes on downhill to the true ROHF minimum, which ORCA does not find (it has no ROHF stability analysis):
  // that run is only checked for doing so, not against a reference
  for (SecondOrder m : {SecondOrder::Off, SecondOrder::On}) {
    Options o = ro;
    o.second_order = m;
    const Result r = run(o2, "def2-svp", o);
    CAPTURE(m == SecondOrder::On);
    REQUIRE(r.converged);
    CHECK(std::abs(r.energy - -149.470329982438) < 1e-7);
    if (m == SecondOrder::On) CHECK(r.lowest_hessian_eigenvalue == doctest::Approx(-0.0263).epsilon(0.02));
  }
  const Result os = run(o2, "def2-svp", so);
  REQUIRE(os.converged);
  CHECK(os.stability_follows >= 1);
  CHECK(os.energy < -149.470329982438 - 1e-4);  // measured: -149.470593945, 2.64e-4 Eh below ORCA's saddle point
  CHECK(os.lowest_hessian_eigenvalue > -1e-4);
  CHECK(std::abs(os.s_squared - 2.0) < 1e-10);

  // UHF O2: no instability, ORCA's energy and <S^2>
  Options uo = tight(true);
  uo.stability_check = true;
  const Result ou = run(o2, "def2-svp", uo);
  REQUIRE(ou.converged);
  CHECK(std::abs(ou.energy - -149.490299174379) < 1e-7);
  CHECK(std::abs(ou.s_squared - 2.03387) < 1e-5);
  CHECK(ou.stability_follows == 0);

  // UHF singlets from the spin-symmetric start: the stability analysis lands where ORCA's STABRestartUHFifUnstable does
  struct Case {
    const char* name;
    Molecule mol;
    double e_orca, s2_orca, e_symmetric;
  };
  const double r = 2.0, a = 104.5 / 2 * 3.14159265358979323846 / 180;
  const std::vector<Case> cases = {
      {"H2 at 2.5 A", make_mol({{1, {0, 0, 0}}, {1, {0, 0, 2.5}}}), -0.999362218364, 0.977701, -0.865262},
      {"water at 2 A", make_mol({{8, {0, 0, 0}}, {1, {0, r * std::sin(a), -r * std::cos(a)}}, {1, {0, -r * std::sin(a), -r * std::cos(a)}}}),
       -75.720833233913, 1.834666, -75.4994591425}};
  for (const Case& c : cases) {
    CAPTURE(std::string(c.name));
    const Result sym = run(c.mol, "def2-svp", tight(true));
    const Result st = run(c.mol, "def2-svp", uo);
    REQUIRE(sym.converged);
    REQUIRE(st.converged);
    CHECK(std::abs(sym.energy - c.e_symmetric) < 1e-5);
    CHECK(std::abs(st.energy - c.e_orca) < 1e-7);
    CHECK(std::abs(st.s_squared - c.s2_orca) < 1e-5);
    CHECK(st.stability_follows == 1);
    CHECK(st.lowest_hessian_eigenvalue > 0);
  }
}

TEST_CASE("slow-solver: hard cases with NoSpherA2's solver configuration against DUSK's default (report table)") {
  struct Case {
    const char* name;
    Molecule mol;
    const char* basis;
    bool uhf;
  };
  const std::vector<Case> cases = {
      {"stretched water RHF", stretched_water(), "def2-svp", false},
      {"stretched water UHF", stretched_water(), "def2-svp", true},
      {"O2 triplet UHF", make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3), "def2-svp", true},
      {"methyl UHF/TZVP", methyl(), "def2-tzvp", true},
      {"F- RHF/TZVP", make_mol({{9, {0, 0, 0}}}, -1, 1), "def2-tzvp", false},
      {"TiO triplet UHF", make_mol({{22, {0, 0, 0}}, {8, {0, 0, 1.620}}}, 0, 3), "def2-svp", true}};
  std::ostringstream table;
  table << "\n| case | solver | converged | iterations | Fock builds | response builds | energy | lowest eigenvalue | follows | rescues | <S^2> |\n";
  for (const auto& c : cases) {
    Options dusk_default = tight(c.uhf), nos = tight(c.uhf);
    nos.confirm_convergence = nos.stability_check = nos.soscf = true;
    nos.rescues = 3;
    nos.full_rebuild_drop = 10;
    nos.warm_start_second_order = true;
    const Result a = run(c.mol, c.basis, dusk_default), b = run(c.mol, c.basis, nos);
    for (const auto* x : {&a, &b}) {
      char line[300];
      std::snprintf(line, sizeof line, "| %s | %s | %s | %d | %d | %d | %.10f | %s | %d | %d | %.4f |\n", c.name,
                    x == &a ? "DUSK default" : "NoSpherA2 features", x->converged ? "yes" : "no", x->iterations, x->fock_builds,
                    x->response_builds, x->energy, std::isnan(x->lowest_hessian_eigenvalue) ? "-" : fmt(x->lowest_hessian_eigenvalue).c_str(),
                    x->stability_follows, x->rescues, x->s_squared);
      table << line;
    }
    CAPTURE(std::string(c.name));
    CHECK(b.converged);
    if (a.converged && b.converged) CHECK(b.energy - a.energy < 1e-6);  // the stability analysis may find a lower one
  }
  MESSAGE(table.str());
}

TEST_CASE("solver: charge and multiplicity that do not fit the electron count are refused") {
  const Molecule bad = make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}}, 0, 2);
  CHECK_THROWS_AS(SCF(bad, load_basis(bad, "sto-3g"), tight()), std::invalid_argument);
  const Molecule ion = make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}}, 3, 1);
  CHECK_THROWS_AS(SCF(ion, load_basis(ion, "sto-3g"), tight()), std::invalid_argument);
}

TEST_CASE("solver: verbose run that stops at max_iterations reports non-convergence, a moved SCF runs") {
  const Result ref = run(water(), "sto-3g", tight());
  REQUIRE(ref.converged);
  Options o = tight();
  o.verbosity = 2;  // iteration lines, the not-converged table and the timer table go to stdout
  o.max_iterations = 3;
  SCF a(water(), load_basis(water(), "sto-3g"), o);
  const Result cut = a.run();
  CHECK(!cut.converged);
  CHECK(cut.iterations == 3);
  CHECK(cut.energy > ref.energy - 1e-8);  // an idempotent density cannot lie below the HF minimum

  // move-assign into an SCF of another molecule, then run: the moved object is the one that counts
  const Molecule h2 = stretched_h2();
  SCF b(h2, load_basis(h2, "sto-3g"), tight());
  Options full = tight();
  SCF c(water(), load_basis(water(), "sto-3g"), full);
  b = std::move(c);
  const Result r = b.run();
  REQUIRE(r.converged);
  CHECK(std::abs(r.energy - ref.energy) < 1e-9);
}


TEST_CASE("solver: rescue of a lost cold start (TiO triplet, core guess) ends in the energy of a run that needs none") {
  const Molecule tio = make_mol({{22, {0, 0, 0}}, {8, {0, 0, 1.620}}}, 0, 3);
  Options o = tight(true);
  o.guess = Guess::Core;
  o.second_order = SecondOrder::Off;
  const Result ref = run(tio, "def2-svp", o);  // no rescue allowed: converges slowly, 0 rescues
  REQUIRE(ref.converged);
  CHECK(ref.rescues == 0);

  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
    o.rescues = 3;
    o.second_order = so;
    o.verbosity = so == SecondOrder::Auto;  // the second pass also exercises the rescue and hand-over messages
    const Result r = run(tio, "def2-svp", o);
    CAPTURE(so == SecondOrder::Auto);
    CHECK(r.rescues >= 1);  // measured: 2 (energy 7.5 Eh and 1.1 Eh above its lowest)
    CHECK(r.rescues <= 3);
    REQUIRE(r.converged);
    CHECK(std::abs(r.energy - ref.energy) < 1e-7);
    CHECK(r.criteria.commutator < o.convergence.commutator);
  }
}

TEST_CASE("solver: SOSCF that gives up hands the orbitals to DIIS or to second order and the run still converges") {
  // O2 triplet from the core Hamiltonian, SOSCF from the first iteration (soscf_start huge): its steps are rejected
  const Molecule o2 = make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3);
  const Result ref = run(o2, "def2-svp", tight(true));
  REQUIRE(ref.converged);
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
    Options o = tight(true);
    o.guess = Guess::Core;
    o.soscf = true;
    o.soscf_start = 1e3;
    o.second_order = so;
    o.verbosity = so == SecondOrder::Auto;
    SCF scf(o2, load_basis(o2, "def2-svp"), o);
    int qn = 0, left = 0, after_second = 0;
    bool prev_qn = false;
    scf.set_iteration_callback([&](const IterationInfo& i) {
      if (i.soscf) ++qn;
      else if (prev_qn) {  // the first iteration after a quasi-Newton one that did not converge: SOSCF gave up
        ++left;
        if (i.second_order) ++after_second;
      }
      prev_qn = i.soscf;
    });
    const Result r = scf.run();
    CAPTURE(so == SecondOrder::Auto);
    CHECK(qn > 0);
    CHECK(left >= 1);
    CHECK((so == SecondOrder::Auto ? after_second >= 1 : after_second == 0));
    REQUIRE(r.converged);
    CHECK(std::abs(r.energy - ref.energy) < 1e-7);
  }
}

TEST_CASE("solver: stability analysis follows a saddle point at most twice per run (N2 at 2.2 A, UHF)") {
  const Molecule n2 = make_mol({{7, {0, 0, 0}}, {7, {0, 0, 2.2}}});
  Options o = tight(true);
  o.second_order = SecondOrder::Off;
  o.max_iterations = 300;
  const Result plain = run(n2, "def2-svp", o);
  REQUIRE(plain.converged);
  o.stability_check = true;
  SCF scf(n2, load_basis(n2, "def2-svp"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  // at most kStabilityFollows (2); the GitHub Windows runner (clang-cl, MKL, 2026-12-02) needs only one: it lands on
  // pyscf's lowest solution, eigenvalue +0.587
  CHECK(r.stability_follows >= 1);
  CHECK(r.stability_follows <= 2);
  // What is left after the follows depends on the path (issue #20; the stationary points are listed in
  // docs/conventions.md): a third saddle that is reported and not followed (Windows, MKL: eigenvalue -0.42; Linux,
  // MKL, 2026-12-01: -0.493, E = -108.4645005764) or a minimum (Linux, MKL, 2026-11-29: +0.013). Either way it is reported.
  CHECK(std::isfinite(r.lowest_hessian_eigenvalue));
  MESSAGE("N2 at 2.2 A after ", r.stability_follows, " follows: lowest Hessian eigenvalue ", r.lowest_hessian_eigenvalue, ", E = ", fix10(r.energy));
  CHECK(r.energy < plain.energy - 1e-3);                   // the follows lowered the energy (measured: 0.35 Eh)
  // pyscf 2.15.1 (tools/pyscf_stability_refs.py n2: UHF, newton, internal stability followed from 8 starts): lowest
  // solution -108.6643743014 (<S^2> 2.8937); local minima -108.5536859839 (2.7948) and -108.5453106422 (2.8586). None of
  // the 8 starts found a solution below the first; the check below fails if DUSK does.
  const double e_lowest = -108.6643743014;
  CHECK(r.energy > e_lowest - 1e-6);
  // A further run() of the same object starts from the orbitals and has two follows of its own: the way on from a
  // saddle that was reported and not followed. Linux: one follow, the pyscf minimum -108.5453106422 (eigenvalue +0.0128).
  const Result r2 = scf.run();
  REQUIRE(r2.converged);
  CHECK(std::isfinite(r2.lowest_hessian_eigenvalue));
  CHECK(r2.energy < r.energy + 1e-8);
  CHECK(r2.energy > e_lowest - 1e-6);
  if (r.lowest_hessian_eigenvalue < -1e-4) {
    CHECK(r2.stability_follows >= 1);
    CHECK(r2.energy < r.energy - 1e-3);
  }
  MESSAGE("N2 at 2.2 A after a second run(): ", r2.stability_follows, " follows, lowest Hessian eigenvalue ",
          r2.lowest_hessian_eigenvalue, ", E = ", fix10(r2.energy), ", above pyscf's lowest UHF solution by ", r2.energy - e_lowest);
}

TEST_CASE("solver: N2 at 2.2 A, UHF with second order and stability_check, against pyscf's lowest UHF solution") {
  // Issue #20: the same molecule with the default solver (SecondOrder::Auto). Linux: one follow, then the lowest UHF
  // solution pyscf finds (-108.6643743014, <S^2> 2.8937), 0.119 Eh below the minimum the DIIS-only path above ends in.
  // Which solution a path ends in is not guaranteed (measured on Linux only), so the agreement is a warning, not a check.
  const Molecule n2 = make_mol({{7, {0, 0, 0}}, {7, {0, 0, 2.2}}});
  const double e_lowest = -108.6643743014;
  Options o = tight(true);
  o.max_iterations = 300;
  o.stability_check = true;
  const Result r = run(n2, "def2-svp", o);
  REQUIRE(r.converged);
  CHECK(r.stability_follows >= 1);  // the spin-symmetric solution of the SAD guess is a saddle (eigenvalue -0.84)
  CHECK(std::isfinite(r.lowest_hessian_eigenvalue));
  CHECK(r.energy > e_lowest - 1e-6);
  CHECK(r.energy < -108.1167004867 - 1e-3);  // below the spin-symmetric solution (pyscf RHF -108.1167004868)
  WARN(std::abs(r.energy - e_lowest) < 1e-7);
  WARN(std::abs(r.s_squared - 2.89371) < 1e-4);
  MESSAGE("N2 at 2.2 A, second order Auto: ", r.stability_follows, " follows, lowest Hessian eigenvalue ",
          r.lowest_hessian_eigenvalue, ", E - E(pyscf lowest) = ", r.energy - e_lowest);
}

TEST_CASE("slow-solver: TiO triplet, core guess without ADIIS ends on a saddle; stability_check goes on to pyscf's ground state") {
  // Issue #20: -923.0223076397 (<S^2> 2.0387) is a saddle point of the UHF energy (lowest Hessian eigenvalue -0.083),
  // not a second state: DIIS converges on it from the core guess when ADIIS is off. No rescue starts, the energy never
  // rises 1 Eh above its lowest. pyscf 2.15.1 from its 1e guess ends on saddles as well (-923.0343, -922.9894) and
  // reaches -923.0939506922 (<S^2> 2.09233) after one stability follow; so do minao, atom and huckel directly
  // (tools/pyscf_stability_refs.py tio).
  const Molecule tio = make_mol({{22, {0, 0, 0}}, {8, {0, 0, 1.620}}}, 0, 3);
  const double e_pyscf = -923.0939506922;
  Options o = tight(true);
  o.guess = Guess::Core;
  o.second_order = SecondOrder::Off;
  o.adiis = false;
  o.max_iterations = 300;
  o.rescues = 3;
  const Result plain = run(tio, "def2-svp", o);
  REQUIRE(plain.converged);
  CHECK(plain.rescues == 0);
  CHECK(plain.energy > e_pyscf - 1e-7);
  o.stability_check = true;
  const Result st = run(tio, "def2-svp", o);
  REQUIRE(st.converged);
  CHECK(st.lowest_hessian_eigenvalue > -1e-4);
  CHECK(std::abs(st.energy - e_pyscf) < 1e-7);
  CHECK(std::abs(st.s_squared - 2.09233) < 1e-4);
  if (plain.energy > e_pyscf + 1e-3) CHECK(st.stability_follows >= 1);  // Linux: saddle 0.0716 Eh up, one follow
  MESSAGE("TiO core guess, ADIIS off: E = ", fix10(plain.energy), " (", plain.energy - e_pyscf, " above pyscf); with stability_check ",
          st.stability_follows, " follows, <S^2> ", st.s_squared, ", lowest Hessian eigenvalue ", st.lowest_hessian_eigenvalue, ", E - E(pyscf) = ",
          st.energy - e_pyscf);
}

// Issue 18: the spin-symmetric UHF solution of water with both O-H bonds at 2 A (def2-SVP, 104.5 degrees) is a saddle
// point (lowest Hessian eigenvalue -0.61 at the end of a second-order run). One follow reaches the minimum.
// Reference: pyscf 2.15.1, UHF from its default guess, then mf.stability() followed until stable: E = -75.7208332340,
// <S^2> = 1.834667; the symmetric saddle is -75.4994591425 in both programs.
TEST_CASE("solver: stability analysis takes UHF water at 2 A from the saddle to pyscf's minimum, DIIS and second order") {
  const Molecule mol = stretched_water();
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::On}) {
    Options o = tight(true);
    o.second_order = so;
    o.stability_check = true;
    const Result r = run(mol, "def2-svp", o);
    CAPTURE(so == SecondOrder::On);
    REQUIRE(r.converged);
    CHECK(r.stability_follows == 1);
    CHECK(std::abs(r.energy + 75.7208332340) < 1e-7);
    CHECK(r.s_squared == doctest::Approx(1.834667).epsilon(1e-5));
    REQUIRE(std::isfinite(r.lowest_hessian_eigenvalue));
    CHECK(r.lowest_hessian_eigenvalue > 0);
  }
  // without the analysis the second-order run reports the saddle it stopped on
  Options o = tight(true);
  o.second_order = SecondOrder::On;
  const Result saddle = run(mol, "def2-svp", o);
  REQUIRE(saddle.converged);
  CHECK(std::abs(saddle.energy + 75.4994591425) < 1e-7);
  CHECK(saddle.lowest_hessian_eigenvalue < -0.1);
}

// Singlet O2 (1.208 A, def2-SVP, UHF with Ms = 0): the closed-shell solution -149.4049443674 is a saddle; pyscf 2.15.1
// (tools/pyscf_stability_refs.py o2, 8 starts, mf.stability() followed until stable) has one broken-symmetry minimum,
// -149.4637690877 (<S^2> 1.01523), and passes a second broken-symmetry saddle -149.4616539674 (<S^2> 1.01872) on the
// way from its atom and 1e guesses. DUSK's DIIS path stops on that saddle after the first follow; until 2026-12-04 the
// stability analysis took it for a minimum (it accepted the zero mode of the rotation about the bond at residual 1e-3,
// lowest eigenvalue -3.7e-7, and missed -0.073), so DIIS ended 2.1e-3 Eh above pyscf.
TEST_CASE("solver: stability analysis takes singlet UHF O2 to pyscf's broken-symmetry minimum, DIIS and second order") {
  const Molecule o2 = make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}});
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto, SecondOrder::On}) {
    Options o = tight(true);
    o.second_order = so;
    o.max_iterations = 300;
    o.stability_check = true;
    const Result r = run(o2, "def2-svp", o);
    CAPTURE(int(so));
    MESSAGE("O2 singlet, second order ", int(so), ": ", r.stability_follows, " follows, E - E(pyscf) = ", r.energy + 149.4637690877, ", <S^2> ",
            r.s_squared, ", lowest Hessian eigenvalue ", r.lowest_hessian_eigenvalue);
    REQUIRE(r.converged);
    CHECK(r.stability_follows >= 1);
    CHECK(std::abs(r.energy + 149.4637690877) < 1e-7);
    CHECK(std::abs(r.s_squared - 1.01523) < 1e-4);
    CHECK(r.lowest_hessian_eigenvalue > -1e-4);
  }
}

TEST_CASE("solver: stability analysis with a perturbation whose energy rises along the eigenvector ends without a follow") {
  // stretched H2, UHF from the closed-shell guess: a saddle of the unperturbed energy (follows == 1 below). The
  // perturbation adds -K Tr(DSDS) with no Fock contribution; the trace falls when the spin symmetry breaks, so every
  // step along the eigenvector rises. DIIS iteration: exact_terms is false when the analysis starts, so the baseline
  // is rebuilt exactly.
  const Molecule h2 = stretched_h2();
  Options o = tight(true);
  o.second_order = SecondOrder::Off;
  o.stability_check = true;
  const Result free_run = run(h2, "def2-svp", o);
  REQUIRE(free_run.converged);
  REQUIRE(free_run.stability_follows == 1);

  SCF scf(h2, load_basis(h2, "def2-svp"), o);
  const Matrix S = scf.overlap();
  int evaluations = 0;
  scf.add_perturbation(callback_perturbation([&](const Matrix& D, Matrix&) {
    ++evaluations;
    return -50.0 * la::dot(la::gemm(D, false, S, false), la::gemm(S, false, D, false));  // -K Tr(D S D S)
  }), 1.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  CHECK(evaluations > 0);
  CHECK(r.stability_follows == 0);
  CHECK(r.lowest_hessian_eigenvalue < -1e-4);
}
TEST_CASE("solver: repeated stalled hand-offs between second order and DIIS end the run without convergence") {
  // a perturbation whose energy and Fock contribution are fresh random numbers at every evaluation (1e-3): no step can
  // lower the energy beyond that noise and the orbital gradient never falls, so second order gives up at its smallest
  // trust radius and DIIS hands back, over and over, until the stall counter ends the run
  const Result clean = run(water(), "sto-3g", tight());
  REQUIRE(clean.converged);
  for (SecondOrder so : {SecondOrder::On, SecondOrder::Auto}) {
    Options o = tight();
    o.second_order = so;
    o.max_iterations = 150;
    o.verbosity = so == SecondOrder::Auto;
    SCF scf(water(), load_basis(water(), "sto-3g"), o);
    std::mt19937 rng(5);
    constexpr double amp = 1e-3;
    scf.add_perturbation(callback_perturbation([&](const Matrix&, Matrix& F) {
      std::uniform_real_distribution<double> u(-1, 1);
      for (std::size_t i = 0; i < F.rows; ++i)
        for (std::size_t j = 0; j <= i; ++j) F(i, j) = F(j, i) = amp * u(rng);
      return amp * u(rng);
    }), 1.0);
    const Result r = scf.run();
    CAPTURE(so == SecondOrder::Auto);
    CHECK(!r.converged);
    CHECK(r.iterations < o.max_iterations);  // measured: 35 (the run ended itself, it did not run out of iterations)
    CHECK(std::abs(r.energy - clean.energy) < 20 * amp);
    CHECK(std::isfinite(r.energy));
  }
}

TEST_CASE("solver: a saddle followed on the last allowed iteration ends the run unconverged at the lower energy") {
  const Molecule h2 = stretched_h2();
  Options o = tight(true);
  o.second_order = SecondOrder::Off;
  o.stability_check = true;
  const Result full = run(h2, "def2-svp", o);
  REQUIRE(full.converged);
  REQUIRE(full.stability_follows == 1);
  Options p = o;
  p.stability_check = false;
  const Result plain = run(h2, "def2-svp", p);
  REQUIRE(plain.converged);
  p.stability_check = true;
  p.max_iterations = plain.iterations;  // the analysis runs in the last iteration the budget allows
  p.verbosity = 1;
  const Result r = run(h2, "def2-svp", p);
  CHECK(!r.converged);
  CHECK(r.stability_follows == 1);
  CHECK(r.energy < plain.energy - 1e-4);
  CHECK(r.energy > full.energy - 1e-8);
  CHECK(r.iterations == p.max_iterations);
}

TEST_CASE("solver: a failed confirmation iteration on the last allowed iteration ends the run unconverged") {
  // the convergence test sees no commutator or gradient, only the densities, which a strong level shift and damping
  // hold still: the criteria hold, the unshifted confirmation iteration moves the density and fails
  Options o = tight();
  o.convergence = {1e-6, 1e6, 1e6, 1e-5, 1e-4};
  o.level_shift = 5.0;
  o.damping = 0.5;
  o.damping_eases = false;
  o.second_order = SecondOrder::Off;
  o.confirm_convergence = true;
  o.max_iterations = 100;
  auto first_confirmation = [&](const Options& opt, bool& more_after) {
    SCF scf(water(), load_basis(water(), "sto-3g"), opt);
    int k = 0, last = 0;
    scf.set_iteration_callback([&](const IterationInfo& i) {
      if (i.confirmation && k == 0) k = i.iteration;
      last = i.iteration;
    });
    const Result r = scf.run();
    more_after = last > k;
    return std::make_pair(k, r);
  };
  bool more = false;
  const auto [k, full] = first_confirmation(o, more);
  REQUIRE(k > 0);
  REQUIRE(more);  // the first confirmation failed and the run went on from the canonical orbitals
  REQUIRE(full.converged);

  o.max_iterations = k;
  o.verbosity = 1;
  const auto [k2, cut] = first_confirmation(o, more);
  CHECK(k2 == k);
  CHECK(!cut.converged);
  CHECK(cut.iterations == k);
  CHECK(std::abs(cut.energy - full.energy) < 1e-3);
}

TEST_CASE("solver: ROHF (experimental) with a level shift and DIIS only reaches the unshifted energy") {
  const Molecule m = methyl();
  Options o = tight(true);
  o.reference = Reference::RestrictedOpen;
  o.second_order = SecondOrder::Off;
  const Result ref = run(m, "def2-svp", o);
  REQUIRE(ref.converged);
  o.level_shift = 0.5;
  const Result r = run(m, "def2-svp", o);
  REQUIRE(r.converged);
  CHECK(std::abs(r.energy - ref.energy) < 1e-8);
}

TEST_CASE("solver: SOSCF steps that raise the energy are halved once, then SOSCF gives up (noisy perturbation)") {
  // a perturbation of fresh random numbers (energy and Fock matrix, 1e-3) at every evaluation: a quasi-Newton step
  // cannot be told from noise, its energy rises about half the time
  const Result clean = run(water(), "sto-3g", tight());
  REQUIRE(clean.converged);
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
    Options o = tight();
    o.soscf = true;
    o.soscf_start = 1e3;
    o.second_order = so;
    o.max_iterations = 60;
    SCF scf(water(), load_basis(water(), "sto-3g"), o);
    std::mt19937 rng(11);
    constexpr double amp = 1e-3;
    scf.add_perturbation(callback_perturbation([&](const Matrix&, Matrix& F) {
      std::uniform_real_distribution<double> u(-1, 1);
      for (std::size_t i = 0; i < F.rows; ++i)
        for (std::size_t j = 0; j <= i; ++j) F(i, j) = F(j, i) = amp * u(rng);
      return amp * u(rng);
    }), 1.0);
    int qn = 0, left = 0;
    bool prev_qn = false;
    scf.set_iteration_callback([&](const IterationInfo& i) {
      qn += i.soscf;
      left += prev_qn && !i.soscf;
      prev_qn = i.soscf;
    });
    const Result r = scf.run();
    CAPTURE(so == SecondOrder::Auto);
    MESSAGE("quasi-Newton iterations ", qn, ", exits from SOSCF ", left, ", iterations ", r.iterations);
    CHECK(qn > 0);
    CHECK(left >= 1);
    CHECK(std::isfinite(r.energy));
    CHECK(std::abs(r.energy - clean.energy) < 20 * amp);
  }
}
TEST_CASE("solver: SOSCF from the first iteration with a level shift on the core guess reaches the DIIS energy") {
  // the hand-over to SOSCF comes at the level-shifted first iteration: the quasi-Newton step is scaled into its radius
  const Molecule m = make_mol({{9, {0, 0, 0}}, {1, {0, 0, 0.917}}});
  const Result ref = run(m, "def2-tzvp", tight());
  REQUIRE(ref.converged);
  Options o = tight();
  o.guess = Guess::Core;
  o.soscf = true;
  o.soscf_start = 1e3;
  o.level_shift = 1.0;
  o.second_order = SecondOrder::Off;
  SCF scf(m, load_basis(m, "def2-tzvp"), o);
  int qn = 0;
  scf.set_iteration_callback([&](const IterationInfo& i) { qn += i.soscf; });
  const Result r = scf.run();
  CHECK(qn > 0);
  REQUIRE(r.converged);
  CHECK(std::abs(r.energy - ref.energy) < 1e-7);
}

// Options::hessian_df: exact Fock builds and energies, density fitting only in the J/K part of the second-order Hessian
// products. The converged solution is set by the exact gradient, so the energy must not move (|dE| <= 1e-8 Eh) and the
// gradient meets the same threshold; only the path (iterations, exact builds) may differ.
namespace {

struct DfPair {
  Result off, on;
};

DfPair hessian_df_pair(const Molecule& mol, const char* basis, Options o) {
  o.second_order = SecondOrder::On;
  DfPair p;
  {
    SCF scf(mol, load_basis(mol, basis), o);
    p.off = scf.run();
  }
  {
    o.hessian_df = true;
    SCF scf(mol, load_basis(mol, basis), o);
    scf.set_hessian_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    p.on = scf.run();
  }
  return p;
}

int exact_builds(const Result& r) { return r.fock_builds + r.response_builds - r.response_builds_df; }

void check_hessian_df(const char* name, const DfPair& p, double gradient_threshold) {
  REQUIRE(p.off.converged);
  REQUIRE(p.on.converged);
  CHECK(std::abs(p.on.energy - p.off.energy) <= 1e-8);
  CHECK(p.off.criteria.gradient <= gradient_threshold);
  CHECK(p.on.criteria.gradient <= gradient_threshold);
  CHECK(p.off.response_builds_df == 0);
  CHECK(p.on.response_builds_df > 0);
  CHECK(p.on.response_builds_df == p.on.response_builds);  // every product of the second-order solver is fitted
  CHECK(exact_builds(p.on) < exact_builds(p.off));
  MESSAGE(name, ": dE ", fmt(p.on.energy - p.off.energy), " Eh; without the option ", p.off.iterations, " iterations, ",
          exact_builds(p.off), " exact J/K builds; with it ", p.on.iterations, " iterations, ", exact_builds(p.on),
          " exact builds and ", p.on.response_builds_df, " fitted products");
}

}  // namespace

TEST_CASE("solver: hessian_df RHF water reaches the exact energy with fitted Hessian products") {
  check_hessian_df("RHF water def2-SVP", hessian_df_pair(water(), "def2-svp", tight()), 7e-6);
}

TEST_CASE("solver: hessian_df UHF methyl radical reaches the exact energy with fitted Hessian products") {
  check_hessian_df("UHF CH3 def2-SVP", hessian_df_pair(methyl(), "def2-svp", tight(true)), 7e-6);
}

TEST_CASE("solver: hessian_df B3LYP water reaches the exact energy with fitted Hessian products") {
  Options o = tight();
  o.method = "b3lyp";
  check_hessian_df("B3LYP water def2-SVP", hessian_df_pair(water(), "def2-svp", o), 7e-6);
}

TEST_CASE("solver: hessian_df with a range-separated hybrid (wB97X) and with a pure functional (PBE)") {
  for (const char* m : {"wb97x", "pbe"}) {
    Options o = tight();
    o.method = m;
    check_hessian_df(m, hessian_df_pair(water(), "def2-svp", o), 7e-6);
  }
}

TEST_CASE("solver: hessian_df is ignored with RI Fock builds, without second order, and refused without a basis") {
  const Molecule mol = water();
  const auto aux = load_basis(mol, "def2-universal-jkfit");
  {  // RI Fock builds: the option is redundant, no product is counted as fitted, the energy is the RI one
    Options o = tight();
    o.second_order = SecondOrder::On;
    o.jk = JKMethod::RI;
    SCF a(mol, load_basis(mol, "def2-svp"), o);
    a.set_aux_basis(aux);
    const Result ra = a.run();
    o.hessian_df = true;
    SCF b(mol, load_basis(mol, "def2-svp"), o);
    b.set_aux_basis(aux);
    b.set_hessian_aux_basis(aux);
    const Result rb = b.run();
    REQUIRE(ra.converged);
    REQUIRE(rb.converged);
    CHECK(rb.response_builds_df == 0);
    CHECK(rb.energy == doctest::Approx(ra.energy).epsilon(1e-12));
    CHECK(rb.response_builds == ra.response_builds);
  }
  {  // SecondOrder::Off: no second-order product, the option has no effect
    Options o = tight();
    o.second_order = SecondOrder::Off;
    const Result ra = run(mol, "def2-svp", o);
    o.hessian_df = true;
    SCF b(mol, load_basis(mol, "def2-svp"), o);
    b.set_hessian_aux_basis(aux);
    const Result rb = b.run();
    CHECK(rb.response_builds_df == 0);
    CHECK(rb.energy == doctest::Approx(ra.energy).epsilon(1e-12));
    // the stability analysis is a Hessian product consumer: fitted, at the exact energy
    o.stability_check = true;
    SCF c(mol, load_basis(mol, "def2-svp"), o);
    c.set_hessian_aux_basis(aux);
    const Result rc = c.run();
    CHECK(rc.response_builds_df > 0);
    CHECK(rc.energy == doctest::Approx(ra.energy).epsilon(1e-12));
    CHECK(rc.lowest_hessian_eigenvalue > 0);
  }
  {  // no auxiliary basis for the option: refused at run()
    Options o = tight();
    o.hessian_df = true;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    CHECK_THROWS_AS(scf.run(), std::invalid_argument);
  }
}

// Indicative only: single run, no interval, 2 threads on a shared PC. Not a benchmark.
TEST_CASE("slow-solver: hessian_df alanine def2-SVP second-order solver, wall time and exact builds (report)") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "alanine.xyz");
  Options o;
  o.verbosity = 0;
  o.threads = 2;
  o.second_order = SecondOrder::On;
  DfPair p;
  double sec[2];
  for (int k = 0; k < 2; ++k) {
    o.hessian_df = k == 1;
    const auto t0 = std::chrono::steady_clock::now();
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    if (k) scf.set_hessian_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    (k ? p.on : p.off) = scf.run();
    sec[k] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }
  REQUIRE(p.off.converged);
  REQUIRE(p.on.converged);
  CHECK(std::abs(p.on.energy - p.off.energy) <= 1e-6);
  for (int k = 0; k < 2; ++k) {
    const Result& r = k ? p.on : p.off;
    MESSAGE("alanine HF def2-SVP, hessian_df ", k ? "on " : "off", ": ", sec[k], " s wall, ", r.iterations, " iterations, ",
            exact_builds(r), " exact J/K builds (", r.fock_builds, " Fock + ", r.response_builds - r.response_builds_df,
            " exact products), ", r.response_builds_df, " fitted products, E ", r.energy,
            " (single run, no interval, indicative only)");
  }
}

TEST_CASE("solver: options the second-order solver ignored are reported in Result::ignored_options") {
  Options o = tight();
  o.level_shift = 0.2, o.damping = 0.3;
  o.second_order = SecondOrder::On;
  const Result on = run(water(), "sto-3g", o);
  REQUIRE(on.converged);
  CHECK(on.ignored_options == std::vector<std::string>{"level_shift", "damping"});
  {  // a second run() of a converged SCF: iteration 1 never counts as converged (no dE yet), so one second-order step
     // is taken before iteration 2 passes; that step did ignore level_shift and damping, and the report says so
    SCF warm(water(), load_basis(water(), "sto-3g"), o);
    const Result first = warm.run();
    REQUIRE(first.converged);
    const Result again = warm.run();
    REQUIRE(again.converged);
    CHECK(again.iterations == 2);
    CHECK(std::abs(again.energy - first.energy) < 1e-10);
    CHECK(again.ignored_options == std::vector<std::string>{"level_shift", "damping"});
  }
  o.second_order = SecondOrder::Off;
  SCF scf(water(), load_basis(water(), "sto-3g"), o);
  const Result off = scf.run();
  REQUIRE(off.converged);
  CHECK(off.ignored_options.empty());  // DIIS used them
  // a run that ends on its first iteration took no step of either solver: nothing was ignored by second order
  o.max_iterations = 1;
  const Result one = run(water(), "sto-3g", o);
  CHECK(one.iterations == 1);
  CHECK(one.ignored_options.empty());
  o.max_iterations = Options{}.max_iterations;
  o.second_order = SecondOrder::On;
  o.level_shift = o.damping = 0;
  CHECK(run(water(), "sto-3g", o).ignored_options.empty());  // defaults are not reported
}