// Input from NoSpherA2 (include/dusk/nosphera2.hpp): the parsed XCW settings become Options, an Input becomes the SCF.
// NoSpherA2 is not linked here: the cases fill Settings and Input the way NoSpherA2's parsed settings file would
// (options_parse.cpp: presets first, then single keywords) and its basis library would (element -> shells).
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/ecp.hpp"
#include "dusk/nosphera2.hpp"

using namespace dusk;
using namespace testing_dusk;
namespace n2 = dusk::nosphera2;

namespace {

std::filesystem::path basis_dir() { return std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis"; }
bite::BasisSet library(const char* name) { return bite::load_gaussian94(basis_dir() / (std::string(name) + ".gbs")); }

// a file with no damping keywords: the presets `normal` and `normal_conv`
n2::Settings parsed_default() {
  n2::Settings s;
  s.alpha_damp = 0.5, s.level_shift = 0.5, s.diis_stop_damping = 1e-3, s.diis_stop_shift = 1e-2;
  return s;
}

bool mentions(const std::vector<std::string>& notes, const char* what) {
  for (const auto& n : notes)
    if (n.find(what) != std::string::npos) return true;
  return false;
}

// a stand-in for the XCW criterion: E_p = (Tr(D M) - t)^2 for the dipole operator M, with its exact response
struct Criterion : Perturbation {
  Matrix M;
  double t;
  Criterion(Matrix m, double target) : M(std::move(m)), t(target) {}
  double evaluate(const Matrix& D, Matrix& F) override {
    const double d = la::dot(D, M) - t;
    F = M;
    for (double& v : F.a) v *= 2 * d;
    return d * d;
  }
  bool response(const Matrix&, const Matrix& dD, Matrix& F1) override {
    F1 = M;
    const double x = 2 * la::dot(dD, M);
    for (double& v : F1.a) v *= x;
    return true;
  }
};

Matrix dipole_z(const bite::Basis& basis) {
  const std::size_t n = basis.nbf();
  Matrix V(n, n);
  const auto mu = bite::multipole(basis, {0, 0, 0}, 1);
  std::copy(mu.begin() + 2 * n * n, mu.begin() + 3 * n * n, V.a.begin());
  return V;
}

n2::Input water_input() {
  n2::Input in;
  in.atoms = water().atoms;
  in.settings = parsed_default();
  in.basis = library("def2-svp");
  return in;
}

}  // namespace

TEST_CASE("nosphera2: the parsed settings become NoSpherA2's solver in Options") {
  std::vector<std::string> notes;
  const Options o = n2::to_options(parsed_default(), &notes);
  CHECK(o.convergence.energy == 1e-6);
  CHECK(o.convergence.commutator == 1e-5);
  CHECK(o.convergence.gradient == 7e-5);
  CHECK(o.convergence.density_rms == 1e-6);
  CHECK(o.convergence.density_max == 1e-5);
  CHECK(o.convergence.gradient_norm);
  CHECK(o.convergence.commutator_ao);
  CHECK(o.max_iterations == 100);
  CHECK(o.reference == Reference::Restricted);
  CHECK(o.damping == 0.5);
  CHECK(o.damping_off == 1e-3);
  CHECK(o.level_shift == 0.5);
  CHECK(o.level_shift_off == 1e-2);
  CHECK(o.soscf);
  CHECK(o.second_order == SecondOrder::Auto);
  CHECK(o.second_order_start == 0);
  CHECK(o.confirm_convergence);
  CHECK(o.rescues == 3);
  CHECK(o.full_rebuild_drop == 10);
  CHECK(o.full_rebuild_every == 8);
  CHECK(o.diis_size == 8);
  CHECK(!o.stability_check);
  CHECK(o.eri_file.empty());
  CHECK(o.guess == Guess::SAD);
  CHECK(mentions(notes, "damp"));

  n2::Settings s = parsed_default();
  s.use_diis = s.use_soscf = false;  // nodiis nososcf
  s.spin = n2::Spin::UHF;
  s.stability_check = true;
  s.broken_symmetry = 30;
  s.eri_save_path = "w.eri";
  s.guess_basis_name = "sto-3g";
  s.hessian_df_basis_name = "def2-universal-jkfit";
  notes.clear();
  const Options u = n2::to_options(s, &notes);
  CHECK(u.diis_size == 1);
  CHECK(!u.soscf);
  CHECK(u.second_order == SecondOrder::Auto);
  CHECK(u.second_order_start == u.soscf_start);  // TRAH takes SOSCF's place
  CHECK(u.reference == Reference::Unrestricted);
  CHECK(u.stability_check);
  CHECK(u.broken_symmetry == 30);
  CHECK(u.eri_file == "w.eri.dusk");
  CHECK(u.guess == Guess::SmallBasis);
  CHECK(u.guess_basis == "sto-3g");
  CHECK(mentions(notes, "nodiis"));
  CHECK(mentions(notes, "hessian_df_basis"));

  s = parsed_default();
  s.use_trah = false;  // notrah
  s.method_apply_damping = s.method_apply_shift = false;  // fast_conv
  s.spin = n2::Spin::ROHF;
  notes.clear();
  const Options f = n2::to_options(s, &notes);
  CHECK(f.second_order == SecondOrder::Off);
  CHECK(f.damping == 0);
  CHECK(f.level_shift == 0);
  CHECK(f.reference == Reference::RestrictedOpen);
  CHECK(mentions(notes, "EXPERIMENTAL"));
  CHECK(mentions(notes, "dynamic damping"));

  s = parsed_default();
  s.alpha_damp = 1.0;
  CHECK_THROWS_AS(n2::to_options(s), std::invalid_argument);
}

TEST_CASE("nosphera2: make_scf builds the SCF the settings and bases describe") {
  // orbital basis alone, then with df_basis and guess_basis: the same run as the SCF built by hand
  for (int variant = 0; variant < 2; ++variant) {
    n2::Input in = water_input();
    if (variant) in.df_basis = library("def2-universal-jkfit"), in.guess_basis = library("sto-3g");
    in.settings.guess_basis_name = variant ? "sto-3g" : "";
    SCF a = n2::make_scf(in);
    const Molecule mol = water();
    Options o = n2::to_options(in.settings);
    if (variant) o.jk = JKMethod::RI;
    SCF b(mol, load_basis(mol, "def2-svp"), o);
    if (variant) b.set_aux_basis(load_basis(mol, "def2-universal-jkfit")), b.set_guess_basis(load_basis(mol, "sto-3g"));
    const Result ra = a.run(), rb = b.run();
    CAPTURE(variant);
    REQUIRE(ra.converged);
    CHECK(ra.energy == rb.energy);
    CHECK(ra.iterations == rb.iterations);
    CHECK(a.basis().nbf() == b.basis().nbf());
    MESSAGE("water/def2-SVP through make_scf", std::string(variant ? " (RI-JK, sto-3g guess)" : ""), ": ", ra.energy, ", ", ra.iterations, " iterations");
  }
}

TEST_CASE("nosphera2: an XCW-like lambda scan on the SCF from make_scf") {
  const n2::Input in = water_input();
  SCF scf = n2::make_scf(in);
  const Matrix M = dipole_z(scf.basis());
  const double t = la::dot(scf.run().wfn.total_density(), M) - 1.0;  // the target one unit of dipole away
  auto crit = std::make_shared<Criterion>(M, t);
  const std::size_t p = scf.add_perturbation(crit, 0.0);
  double last = 1e300;
  for (double lambda : {0.0, 0.5, 1.0, 2.0}) {
    scf.set_strength(p, lambda);
    const Result r = scf.run();
    CAPTURE(lambda);
    REQUIRE(r.converged);
    const double c = la::dot(r.wfn.total_density(), M) - t;
    CHECK(c * c <= last + 1e-12);  // a larger weight cannot leave the criterion higher
    last = c * c;
    MESSAGE("lambda ", lambda, ": E + lambda criterion ", r.energy, ", criterion ", c * c, ", ", r.iterations, " iterations");
  }
}

TEST_CASE("nosphera2: charge, multiplicity, spin, ECPs, start orbitals and a missing element") {
  n2::Input m;
  m.atoms = methyl().atoms;
  m.settings = parsed_default();
  m.settings.multiplicity = 2;
  m.settings.spin = n2::Spin::UHF;
  m.basis = library("def2-svp");
  const Result r = n2::make_scf(m).run();
  REQUIRE(r.converged);
  CHECK(r.wfn.nalpha - r.wfn.nbeta == 1);
  CHECK(std::abs(r.energy - run(methyl(), "def2-svp", n2::to_options(m.settings)).energy) < 1e-12);

  // the orbitals of that run as `load_wfn`: the next fit starts at the solution
  m.start = r.wfn;
  const Result w = n2::make_scf(m).run();
  REQUIRE(w.converged);
  CHECK(std::abs(w.energy - r.energy) < 1e-8);
  CHECK(w.iterations < r.iterations);

  // HI with the def2 ECP of iodine, handed over as an EcpSet
  n2::Input hi;
  hi.atoms = make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}}).atoms;
  hi.settings = parsed_default();
  hi.basis = library("def2-svp");
  hi.ecp = bite::load_gaussian94_ecp(basis_dir() / "def2-svp.gbs");
  const Result e = n2::make_scf(hi).run();
  const Molecule mol = n2::molecule(hi);
  SCF ref(mol, load_basis(mol, "def2-svp"), n2::to_options(hi.settings));
  ref.set_ecp(load_ecp(mol, "def2-svp"));
  REQUIRE(e.converged);
  CHECK(e.energy == ref.run().energy);

  n2::Input bad = water_input();
  bad.basis = library("def2-svp");
  bad.atoms.push_back({118, {0, 0, 10}});
  CHECK_THROWS_AS(n2::make_scf(bad), std::invalid_argument);
}
