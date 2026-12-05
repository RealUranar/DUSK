// Round-2 hard cases: energy bookkeeping, argument checks, diffuse basis sets, near-linear dependence, second order with
// RI-JK and range separation, UHF RI-K, ECP + DFT + RI + second order, scans with ECP + RI.
// Result lines of the slow cases start with "HARD |" so that a script can pick them out of the log.
// "hard: ..." cases are fast (ctest entry "hard"), "slow-hard: ..." run with the slow label.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>

#include "doctest.h"

#include <bite/grid.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dft/grid.hpp"
#include "dusk/autoaux.hpp"
#include "dusk/ecp.hpp"
#include "dusk/io.hpp"
#include "dusk/dusk.h"

using namespace dusk;
using namespace testing_dusk;

namespace {

Options base(const char* method, bool uhf, bool ri) {
  Options o = tight(uhf);
  o.method = method;
  o.grid_level = 2;
  o.jk = ri ? JKMethod::RI : JKMethod::Direct;
  return o;
}

Molecule hi_molecule() { return make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}}); }

Molecule benzene() {
  const double R = 1.397, RH = 2.481, pi = std::numbers::pi;
  std::vector<std::pair<int, std::array<double, 3>>> a;
  for (int k = 0; k < 6; ++k) a.push_back({6, {R * std::cos(pi * k / 3), R * std::sin(pi * k / 3), 0}});
  for (int k = 0; k < 6; ++k) a.push_back({1, {RH * std::cos(pi * k / 3), RH * std::sin(pi * k / 3), 0}});
  return make_mol(a);
}

// two waters, O...O 3.0 A, same orientation (not optimised: a diffuse-basis stress test, not a dimer energy)
Molecule water_dimer() {
  std::vector<std::pair<int, std::array<double, 3>>> a;
  for (double x : {0.0, 3.0}) {
    a.push_back({8, {x, 0, 0.117790}});
    a.push_back({1, {x, 0.755453, -0.471161}});
    a.push_back({1, {x, -0.755453, -0.471161}});
  }
  return make_mol(a);
}

std::string num(double v) {
  char b[40];
  std::snprintf(b, sizeof b, "%.10f", v);
  return b;
}
std::string sci(double v) {
  char b[40];
  std::snprintf(b, sizeof b, "%.2e", v);
  return b;
}

double lowest_overlap_eigenvalue(const Matrix& S) {
  std::vector<double> w;
  la::eigh(S, w);
  return w.front();
}

}  // namespace

// E = nuclear + one_electron + coulomb + exchange + xc + perturbation, in every configuration, RHF and UHF
TEST_CASE("hard: energy components add up to the energy (HF, PBE, B3LYP, wB97X, RI on/off, perturbation on/off, RHF and UHF)") {
  int n = 0;
  double worst = 0;
  for (const bool uhf : {false, true})
    for (const char* method : {"hf", "pbe", "b3lyp", "wb97x"})
      for (const bool ri : {false, true})
        for (const bool pert : {false, true}) {
          const Molecule mol = uhf ? methyl() : water();
          SCF scf(mol, load_basis(mol, "sto-3g"), base(method, uhf, ri));
          if (ri) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
          if (pert) scf.add_perturbation(electric_field(scf, {0.01, 0.02, -0.015}), 1.0);
          const Result r = scf.run();
          CAPTURE(std::string(method));
          CAPTURE(uhf);
          CAPTURE(ri);
          CAPTURE(pert);
          REQUIRE(r.converged);
          double sum = 0;
          for (const char* k : {"nuclear", "one_electron", "coulomb", "exchange", "xc", "perturbation"}) {
            REQUIRE(r.components.count(k) == 1);
            sum += r.components.at(k);
          }
          CHECK(r.components.size() == 6);  // nothing else hides in there
          CHECK(std::abs(sum - r.energy) < 1e-9);
          if (pert) CHECK(r.components.at("perturbation") != 0.0);
          worst = std::max(worst, std::abs(sum - r.energy));
          ++n;
        }
  MESSAGE(n, " configurations, largest |sum of components - energy| = ", worst);
}

TEST_CASE("hard: set_guess with a wavefunction of the wrong dimensions throws a clear error, options are checked") {
  const Molecule mol = water();
  SCF small(mol, load_basis(mol, "sto-3g"), tight());
  const Result rs = small.run();
  SCF big(mol, load_basis(mol, "def2-svp"), tight());
  try {
    big.set_guess(rs.wfn);
    FAIL("no exception");
  } catch (const std::invalid_argument& e) {
    MESSAGE(std::string(e.what()));
    CHECK(std::string(e.what()).find("nbf = 24") != std::string::npos);
  }
  Wavefunction broken = big.run().wfn;
  broken.C[0].a.resize(broken.C[0].a.size() - 3);  // rows x cols no longer matches the storage
  CHECK_THROWS_AS(big.set_guess(broken), std::invalid_argument);
  Wavefunction few = big.run().wfn;
  few.C[0] = Matrix(few.C[0].rows, 2);  // fewer orbitals than electron pairs
  CHECK_THROWS_AS(big.set_guess(few), std::invalid_argument);
  // the SCF object is still usable and its next run is not affected by the refused guesses
  CHECK(big.run().converged);

  const auto bad = [&](auto tweak) {
    Options o = tight();
    tweak(o);
    SCF s(mol, load_basis(mol, "sto-3g"), o);
    return s;
  };
  CHECK_THROWS_AS(bad([](Options& o) { o.full_rebuild_every = 0; }).run(), std::invalid_argument);
  CHECK_THROWS_AS(bad([](Options& o) { o.damping = 1.0; }).run(), std::invalid_argument);
  CHECK_THROWS_AS(bad([](Options& o) { o.diis_size = 0; }).run(), std::invalid_argument);
  CHECK_THROWS_AS(bad([](Options& o) { o.max_iterations = 0; }).run(), std::invalid_argument);
  CHECK_THROWS_AS(bad([](Options& o) { o.memory_mb = 0; }).run(), std::invalid_argument);
  CHECK_THROWS_AS(bad([](Options& o) { o.method = "no_such_functional"; }).run(), std::invalid_argument);
  Options hf_upper = tight();
  hf_upper.method = "HF";
  CHECK(run(mol, "sto-3g", hf_upper).converged);
  // coincident atoms and NaN coordinates
  Molecule twin = make_mol({{1, {0, 0, 0}}, {1, {0, 0, 0}}});
  CHECK_THROWS_AS(SCF(twin, load_basis(twin, "sto-3g"), tight()), std::invalid_argument);
  Molecule nan_mol = mol;
  nan_mol.atoms[1].position[0] = std::nan("");
  CHECK_THROWS_AS(SCF(nan_mol, load_basis(mol, "sto-3g"), tight()), std::invalid_argument);
}

TEST_CASE("hard: the C interface refuses a bad option without changing the live options") {
  const Molecule mol = water();
  std::vector<int> Z;
  std::vector<double> xyz;
  for (const auto& a : mol.atoms) Z.push_back(a.Z), xyz.insert(xyz.end(), a.position.begin(), a.position.end());
  dusk_scf* h = dusk_create(3, Z.data(), xyz.data(), 0, 1, "sto-3g", nullptr);
  REQUIRE(h != nullptr);
  dusk_options o;
  dusk_options_default(&o);
  o.verbosity = 0;
  o.method = "pbe";
  REQUIRE(dusk_set_options(h, &o) == 0);
  o.method = "hf";
  o.second_order = 7;  // invalid
  CHECK(dusk_set_options(h, &o) < 0);
  o.second_order = 0;
  o.full_rebuild_every = 0;
  REQUIRE(dusk_set_options(h, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  CHECK(dusk_run(h, &r) < 0);  // full_rebuild_every = 0 is rejected at run time, with a message
  CHECK(std::string(dusk_last_error()).find("full_rebuild_every") != std::string::npos);
  o.full_rebuild_every = 8;
  REQUIRE(dusk_set_options(h, &o) == 0);
  CHECK(dusk_run(h, &r) == 0);
  CHECK(std::isnan(r.lowest_hessian_eigenvalue));  // DIIS converged: no Hessian eigenvalue
  dusk_destroy(h);
}

// ---------------------------------------------------------------------------------------------------------------------
// Diffuse functions. occ's local share has no aug-cc-pVDZ, so def2-SVPD (def2-SVP + diffuse s, p, d; converted from occ's
// def2-svpd.json by tools\convert_occ_basis.py --new) stands in. No matching fitting set exists: def2-universal-jkfit.
TEST_CASE("slow-hard: diffuse basis (def2-SVPD): F-, water dimer, benzene, HF and PBE, RI-JK, linear-dependence threshold 1e-6..1e-8") {
  struct Case {
    const char* name;
    Molecule mol;
  };
  const Case cases[] = {{"F-", make_mol({{9, {0, 0, 0}}}, -1, 1)}, {"water dimer", water_dimer()}, {"benzene", benzene()}};
  for (const auto& c : cases)
    for (const char* method : {"hf", "pbe"}) {
      const bite::Basis basis = load_basis(c.mol, "def2-svpd"), aux = load_basis(c.mol, "def2-universal-jkfit");
      double e[3] = {};
      std::size_t nmo[3] = {};
      double smin = 0;
      bool conv[3] = {};
      int it[3] = {};
      const double thr[3] = {1e-6, 1e-7, 1e-8};
      for (int k = 0; k < 3; ++k) {
        Options o = base(method, false, true);
        o.grid_level = 3;
        o.linear_dependence = thr[k];
        SCF scf(c.mol, basis, o);
        scf.set_aux_basis(aux);
        const Result r = scf.run();
        e[k] = r.energy, nmo[k] = r.wfn.nmo, conv[k] = r.converged, it[k] = r.iterations;
        smin = lowest_overlap_eigenvalue(scf.overlap());
      }
      MESSAGE("HARD | ", std::string(c.name), " | ", std::string(method), " | nbf ", basis.nbf(), " | smin ", sci(smin), " | converged ", conv[0], conv[1], conv[2],
              " | iterations ", it[0], ",", it[1], ",", it[2], " | dropped ", basis.nbf() - nmo[0], ",", basis.nbf() - nmo[1], ",",
              basis.nbf() - nmo[2], " | E(1e-7) ", num(e[1]), " | E(1e-6)-E(1e-8) ", sci(e[0] - e[2]));
      CAPTURE(c.name);
      CAPTURE(method);
      CHECK(conv[0]);
      CHECK(conv[1]);
      CHECK(conv[2]);
      CHECK(std::abs(e[0] - e[2]) < 1e-6);
    }
}

static std::filesystem::path write_dup_basis() {
  const auto file = std::filesystem::temp_directory_path() / "dusk_dup.gbs";
  {
    std::ofstream f(file);
    f << "H     0\n";
    for (double e : {0.3, 0.1, 0.03, 0.01}) f << "S   1   1.00\n  " << e << "  1.0\n";
    for (double e : {0.2, 0.06, 0.02}) f << "P   1   1.00\n  " << e << "  1.0\n";
    for (double e : {0.15, 0.05}) f << "D   1   1.00\n  " << e << "  1.0\n";
    for (double e : {0.1, 0.03}) f << "F   1   1.00\n  " << e << "  1.0\n";
    f << "G   1   1.00\n  0.1  1.0\n****\n";
  }
  return file;
}

// two identical centres 0.05 A apart, each with s, p, d, f functions of moderate exponents: S has eigenvalues of order
// (a r^2)^k, k up to 3 and more: those below Options::linear_dependence are projected out. Until 2026-12-04 none of
// these runs converged in 100 iterations: the AO density change stayed at 1e-4 (rms) and 1e-2 (max) from rounding noise
// along the kept eigenvectors of eigenvalue 1.5e-7; it is judged in the orthonormal basis now (#18), below a kept
// eigenvalue of 1e-4 (threshold 1e-6 keeps 1.4e-6, where the AO measure still stalled at 8e-6 rms).
// The only independent reference is at threshold 1e-5 (kept 1.5e-5): below it pyscf does not converge either, and the
// two programs differ by 4.6e-7 Eh at 1e-6 and 1.1e-6 Eh at 1e-7 (docs/crosscheck.md).
TEST_CASE("hard: near-linear dependence from two identical centres 0.05 A apart converges, nmo < nbf") {
  const Molecule mol = make_mol({{1, {0, 0, 0}}, {1, {0, 0, 0.05}}});
  const auto file = write_dup_basis();
  const bite::Basis basis = load_basis(mol, file.string());
  const std::size_t nbf = basis.nbf();
  {
    struct Ref { const char *molecule, *basis; double threshold; std::size_t nbf, nmo; double energy; };
    const Ref ref[] = {
#include "ref/lindep_dup_pyscf.inc"
    };
    Options o = tight();
    o.linear_dependence = ref[0].threshold;
    o.guess = Guess::Core;
    const Result r = SCF(mol, basis, o).run();
    MESSAGE("HARD | duplicate centres | threshold ", ref[0].threshold, " | nmo ", r.wfn.nmo, " | iterations ", r.iterations,
            " | E - E(pyscf) ", r.energy - ref[0].energy);
    CHECK(r.converged);
    CHECK(r.wfn.nbf == ref[0].nbf);
    CHECK(r.wfn.nmo == ref[0].nmo);
    CHECK(std::abs(r.energy - ref[0].energy) < 1e-8);
  }
  const double thresholds[] = {1e-7, 1e-6, 1e-11};
  double e[3] = {};
  for (int k = 0; k < 3; ++k)
    for (const Guess g : {Guess::Core, Guess::SAD}) {
      const double thr = thresholds[k];
      Options o = tight();
      o.linear_dependence = thr;
      o.guess = g;
      SCF scf(mol, basis, o);
      Result r;
      CHECK_NOTHROW(r = scf.run());
      MESSAGE("HARD | duplicate centres | threshold ", thr, " | guess ", std::string(g == Guess::Core ? "core" : "SAD")," | nbf ", nbf, " nmo ", r.wfn.nmo,
              " | smin ", sci(lowest_overlap_eigenvalue(scf.overlap())), " | converged ", r.converged, " | iterations ", r.iterations,
              " | E ", num(r.energy));
      CAPTURE(thr);
      CHECK(r.near_linear_dependence == (thr != 1e-6));  // kept 1.4e-6 at 1e-6: no warning, orthonormal measure all the same
      CHECK(r.converged);
      CHECK(r.iterations <= 20);
      if (k < 2) CHECK(r.wfn.nmo < nbf);
      if (g == Guess::Core) e[k] = r.energy;
      else CHECK(std::abs(r.energy - e[k]) < 1e-6);  // DUSK's own run-to-run scatter here is about 5e-8 Eh
    }
  // the second-order solver builds every Fock matrix in full, whose noise (about 3e-7 in the commutator here) is above
  // the tight commutator threshold 1e-7: it converges to the default criteria
  for (const double thr : {1e-7, 1e-11}) {
    Options o = tight();
    o.convergence = Convergence{};
    o.linear_dependence = thr;
    o.second_order = SecondOrder::On;
    o.guess = Guess::SAD;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    CAPTURE(thr);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - e[thr == 1e-7 ? 0 : 2]) < 1e-6);
  }
  std::filesystem::remove(file);
}

// ---------------------------------------------------------------------------------------------------------------------
TEST_CASE("slow-hard: second order with RI-JK and with a range-separated hybrid (wB97X, water) reaches the DIIS energy") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  for (const char* method : {"hf", "pbe0", "wb97x"})
    for (const bool ri : {false, true}) {
      double e[2] = {};
      int it[2] = {};
      for (int k = 0; k < 2; ++k) {
        Options o = base(method, false, ri);
        o.grid_level = 3;
        o.second_order = k ? SecondOrder::On : SecondOrder::Off;
        SCF scf(mol, basis, o);
        if (ri) scf.set_aux_basis(aux);
        const Result r = scf.run();
        CHECK(r.converged);
        e[k] = r.energy, it[k] = r.iterations;
        if (k) CHECK(r.lowest_hessian_eigenvalue > 0);
      }
      MESSAGE("HARD | second order | ", std::string(method), std::string(ri ? " RI-JK" : " exact"), " | DIIS ", num(e[0]), " (", it[0], " it) | second order ", num(e[1]), " (", it[1],
              " it) | diff ", sci(e[1] - e[0]));
      CHECK(std::abs(e[1] - e[0]) < 1e-8);
    }
}

// Fitting error stated: RI-JK with def2-universal-jkfit costs -2.9e-5 Eh for water RHF/def2-SVP (docs\STATUS.md), about
// 1e-5 per heavy atom; O2 (two heavy atoms, triplet) and CH3 are asserted within 2e-4 Eh of the exact-integral UHF.
TEST_CASE("slow-hard: UHF RI-K on O2 triplet and methyl against exact-integral UHF") {
  const Molecule o2 = make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.2075}}}, 0, 3);
  for (const Molecule& mol : {o2, methyl()}) {
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    Options oe = tight(true), orr = tight(true);
    oe.jk = JKMethod::Direct;
    orr.jk = JKMethod::RI;
    SCF se(mol, basis, oe), sr(mol, basis, orr);
    sr.set_aux_basis(aux);
    const Result re = se.run(), rr = sr.run();
    MESSAGE("HARD | UHF RI-K | ", std::string(mol.atoms.size() == 2 ? "O2 triplet" : "methyl"), " | exact ", num(re.energy), " | RI ", num(rr.energy), " | diff ", sci(rr.energy - re.energy),
            " | iterations ", re.iterations, "/", rr.iterations);
    CHECK(re.converged);
    CHECK(rr.converged);
    CHECK(std::abs(rr.energy - re.energy) < 2e-4);
  }
}

TEST_CASE("slow-hard: ECP + DFT + RI + second order on HI (PBE) converges to the DIIS energy") {
  const Molecule mol = hi_molecule();
  double e[2] = {};
  int it[2] = {};
  for (int k = 0; k < 2; ++k) {
    Options o = base("pbe", false, true);
    o.grid_level = 3;
    o.second_order = k ? SecondOrder::On : SecondOrder::Off;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    scf.set_ecp(load_ecp(mol, "def2-svp"));
    scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result r = scf.run();
    CHECK(r.converged);
    e[k] = r.energy, it[k] = r.iterations;
    if (k) CHECK(r.lowest_hessian_eigenvalue > 0);
  }
  MESSAGE("HARD | ECP+PBE+RI+second order | HI | DIIS ", num(e[0]), " (", it[0], " it) | second order ", num(e[1]), " (", it[1], " it) | diff ", sci(e[1] - e[0]));
  CHECK(std::abs(e[1] - e[0]) < 1e-8);
}

TEST_CASE("slow-hard: NH3+ doublet UKS B3LYP converges (no occ DFT reference exists for it in occ_dft.json)") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "nh3_cation.xyz", 1, 2);
  Options o = base("b3lyp", true, true);
  o.grid_level = 4;
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const Result r = scf.run();
  const Matrix S = scf.overlap();
  const Matrix Da = r.wfn.D[0], Db = r.wfn.D[1];
  double na = 0, nb = 0;
  for (std::size_t i = 0; i < S.a.size(); ++i) na += Da.a[i] * S.a[i], nb += Db.a[i] * S.a[i];
  MESSAGE("HARD | NH3+ UKS B3LYP RI | E ", num(r.energy), " | converged ", r.converged, " | iterations ", r.iterations, " | N_alpha ", na, " N_beta ", nb);
  CHECK(r.converged);
  CHECK(std::abs(na - 5) < 1e-8);
  CHECK(std::abs(nb - 4) < 1e-8);
}

TEST_CASE("slow-hard: electric-field scan on HI with ECP + RI: three points, warm starts need fewer iterations than cold starts") {
  const Molecule mol = hi_molecule();
  auto make = [&]() {
    Options o = tight();
    o.jk = JKMethod::RI;
    auto scf = std::make_unique<SCF>(mol, load_basis(mol, "def2-svp"), o);
    scf->set_ecp(load_ecp(mol, "def2-svp"));
    scf->set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    return scf;
  };
  auto scf = make();
  const std::size_t p = scf->add_perturbation(electric_field(*scf, {0, 0, 1.0}), 0.0);
  const auto pts = scan(*scf, p, 0.0, 0.005, [](const ScanPoint& s) { return s.strength < 0.0099; });
  REQUIRE(pts.size() == 3);
  int warm = 0, cold = 0;
  for (std::size_t k = 1; k < 3; ++k) {
    auto fresh = make();
    const std::size_t q = fresh->add_perturbation(electric_field(*fresh, {0, 0, 1.0}), pts[k].strength);
    (void)q;
    const Result c = fresh->run();
    warm += pts[k].result.iterations, cold += c.iterations;
    CHECK(std::abs(c.energy - pts[k].result.energy) < 1e-8);
  }
  MESSAGE("HARD | scan HI ECP+RI | iterations at the 3 points ", pts[0].result.iterations, ",", pts[1].result.iterations, ",", pts[2].result.iterations,
          " | warm points 2+3: ", warm, " | cold starts of the same points: ", cold, " | E ", num(pts[0].result.energy), " ", num(pts[1].result.energy), " ", num(pts[2].result.energy));
  CHECK(warm < cold);
}

// Third-party check of the Molden writer: tools\molden_eval.py evaluates MOs from the Molden FILE alone (real harmonics in
// Molden's order, written from the format description); dusk's own values are bite::ao_values times C.
TEST_CASE("hard: Molden orbitals evaluated by an independent Python reader equal bite::ao_values times C (s..g functions)") {
  if (std::system("python -I -c \"pass\" >nul 2>&1") != 0) {
    MESSAGE("python not on PATH: skipped");
    return;
  }
  const std::filesystem::path tools = std::filesystem::path(DUSK_TEST_DIR).parent_path() / "tools" / "molden_eval.py";
  struct Sys {
    const char* label;
    Molecule mol;
    const char* basis;
    std::vector<std::size_t> mos;
  };
  const Sys systems[] = {{"water def2-SVP (s p d)", water(), "def2-svp", {0, 1, 2, 4, 7, 12}},
                         {"Ne cc-pVQZ (s p d f g)", make_mol({{10, {0, 0, 0}}}), "cc-pvqz", {0, 1, 2, 3, 4, 9, 20, 40}}};
  const double pts[] = {0.3, -0.5, 0.7, -0.6, 0.2, 0.4, 1.1, 0.9, -0.8, 0.05, 0.15, -0.35, -1.7, 0.6, 1.3};
  const std::size_t np = 5;
  for (const auto& sy : systems) {
    const bite::Basis basis = load_basis(sy.mol, sy.basis);
    const Result r = run(sy.mol, sy.basis, tight());
    REQUIRE(r.converged);
    const auto dir = std::filesystem::temp_directory_path();
    const auto mf = dir / "dusk_eval.molden", pf = dir / "dusk_eval.pts", rf = dir / "dusk_eval.ref";
    write_molden(mf, sy.mol, basis, r.wfn);
    std::vector<double> ao(np * basis.nbf());
    bite::ao_values(basis, np, pts, 0, ao.data());  // [point][mu]
    {
      std::ofstream p(pf), ref(rf);
      for (std::size_t i = 0; i < np; ++i) p.precision(17), p << pts[3 * i] << " " << pts[3 * i + 1] << " " << pts[3 * i + 2] << '\n';
      ref.precision(17);
      for (const std::size_t mo : sy.mos)
        for (std::size_t i = 0; i < np; ++i) {
          double v = 0;
          for (std::size_t mu = 0; mu < basis.nbf(); ++mu) v += ao[i * basis.nbf() + mu] * r.wfn.C[0](mu, mo);
          ref << mo << " " << i << " " << v << '\n';
        }
    }
    const auto out = dir / "dusk_eval.out";
    const std::string cmd = "python -I \"" + tools.string() + "\" \"" + mf.string() + "\" \"" + pf.string() + "\" \"" + rf.string() + "\" > \"" + out.string() + "\" 2>&1";
    const int rc = std::system(cmd.c_str());
    std::ifstream in(out);
    std::string line;
    for (std::string l; std::getline(in, l);) line = l;
    MESSAGE("HARD | Molden vs independent reader | ", std::string(sy.label), " | ", line);
    CHECK(rc == 0);
  }
}

// numbers for docs\conventions.md; the sizes must grow with the level
TEST_CASE("hard: DFT grid sizes of water by level (reported, must increase)") {
  std::size_t prev = 0;
  for (int level = 1; level <= 5; ++level) {
    const std::size_t n = dft::make_grid(water(), level).size();
    MESSAGE("HARD | grid | level ", level, " | water points ", n);
    CHECK(n > prev);
    prev = n;
  }
}

// #18: the warning condition (Result::near_linear_dependence, which also switches the density-change criteria to the
// orthonormal basis); water/def2-SVP is not flagged (smallest kept eigenvalue 3.8e-2 against 1.4e-7).
TEST_CASE("hard: near_linear_dependence is set for the two-centre s-g basis, not for water/def2-SVP") {
  const auto file = write_dup_basis();
  const Molecule h2 = make_mol({{1, {0, 0, 0}}, {1, {0, 0, 0.05}}});
  Options o = tight();
  o.guess = Guess::Core;
  o.max_iterations = 2;  // only the overlap matrix matters here
  SCF bad(h2, load_basis(h2, file.string()), o);
  const Result rb = bad.run();
  std::filesystem::remove(file);
  CHECK(rb.near_linear_dependence);
  CHECK(rb.smallest_overlap_eigenvalue >= o.linear_dependence);
  const Result rw = run(water(), "def2-svp", tight());
  MESSAGE("HARD | smallest kept overlap eigenvalue | two-centre s-g ", sci(rb.smallest_overlap_eigenvalue), " | water def2-svp ", sci(rw.smallest_overlap_eigenvalue));
  CHECK(!rw.near_linear_dependence);
}
