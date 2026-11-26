// What a consumer that runs many SCFs on one object needs: kept builders, the strength hook, the iteration callback,
// the stored-integral file, a guess basis object and the warm start under SecondOrder::Auto.
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "scf/timers.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

long timer_calls(const char* name) {
  for (const auto& e : scf_last_timers().entries())
    if (std::strcmp(e.name, name) == 0) return e.calls;
  return 0;
}

Matrix dipole_z_matrix(const bite::Basis& b) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  Matrix M(n, n);
  std::copy(m.begin() + 2 * n * n, m.begin() + 3 * n * n, M.a.begin());
  return M;
}

// E_p = (Tr(D M) - t)^2 with its exact response; records what the SCF tells it
class Square final : public Perturbation {
 public:
  Square(Matrix M, double t) : M_(std::move(M)), t_(t) {}
  double evaluate(const Matrix& D, Matrix& F) override {
    last_D = D;
    const double d = la::dot(D, M_) - t_;
    F = M_;
    for (double& v : F.a) v *= 2 * d;
    ++evaluations;
    return d * d;
  }
  bool response(const Matrix& D, const Matrix& dD, Matrix& F1) override {
    if (D.a != last_D.a) ++response_at_other_density;
    F1 = M_;
    for (double& v : F1.a) v *= 2 * la::dot(dD, M_);
    return true;
  }
  void strength_changed(double s) override { strength = s, ++strength_calls; }

  double strength = -1;
  int strength_calls = 0, evaluations = 0, response_at_other_density = 0;
  Matrix last_D;

 private:
  Matrix M_;
  double t_;
};

}  // namespace

TEST_CASE("perturbation: a scan keeps the J/K builder and the grid; same energies as fresh objects") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const Matrix M = dipole_z_matrix(basis);
  struct Case {
    const char* name;
    const char* method;
    JKMethod jk;
  };
  for (const Case& c : {Case{"HF stored", "hf", JKMethod::Stored}, Case{"PBE RI", "pbe", JKMethod::RI}}) {
    CAPTURE(c.name);
    Options o = tight();
    o.method = c.method, o.jk = c.jk;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    const std::size_t p = scf.add_perturbation(std::make_shared<Square>(M, 0.5), 0.0);
    REQUIRE(scf.run().converged);
    const long jk0 = timer_calls("jk_setup"), xc0 = timer_calls("xc_setup"), grid0 = timer_calls("grid_build");
    CHECK(jk0 == 1);
    for (double s : {0.05, 0.1}) {
      scf.set_strength(p, s);
      const Result r = scf.run();
      REQUIRE(r.converged);
      CHECK(timer_calls("jk_setup") == jk0);  // no integral setup in a later run
      CHECK(timer_calls("xc_setup") == xc0);
      CHECK(timer_calls("grid_build") == grid0);

      SCF fresh(mol, basis, o);
      fresh.set_aux_basis(aux);
      fresh.add_perturbation(std::make_shared<Square>(M, 0.5), s);
      const Result rf = fresh.run();
      REQUIRE(rf.converged);
      MESSAGE(std::string(c.name), " strength ", s, ": kept ", r.energy, ", fresh ", rf.energy, ", difference ", r.energy - rf.energy);
      CHECK(std::abs(r.energy - rf.energy) < 1e-10);
    }
    // what invalidates the builder rebuilds it
    scf.options().integral_threshold = 1e-13;
    REQUIRE(scf.run().converged);
    CHECK(timer_calls("jk_setup") == jk0 + 1);
    scf.set_aux_basis(aux);
    REQUIRE(scf.run().converged);
    CHECK(timer_calls("jk_setup") == jk0 + 2);
    scf.options().max_iterations = 99;  // does not
    REQUIRE(scf.run().converged);
    CHECK(timer_calls("jk_setup") == jk0 + 2);
  }
}

TEST_CASE("perturbation: the strength hook, response at the evaluated density, the iteration callback") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  for (SecondOrder so : {SecondOrder::Auto, SecondOrder::On}) {
    Options o = tight();
    o.second_order = so;
    SCF scf(mol, basis, o);
    auto sq = std::make_shared<Square>(dipole_z_matrix(basis), 0.5);
    const std::size_t p = scf.add_perturbation(sq, 0.2);
    CHECK(sq->strength == 0.2);
    std::vector<IterationInfo> log;
    scf.set_iteration_callback([&](const IterationInfo& i) { log.push_back(i); });
    for (double s : {0.2, 0.3}) {
      scf.set_strength(p, s);
      CHECK(sq->strength == s);
      const int calls = sq->strength_calls;
      log.clear();
      const Result r = scf.run();
      REQUIRE(r.converged);
      CHECK(sq->strength_calls == calls + 1);  // once more at the start of run()
      REQUIRE((int)log.size() == r.iterations);
      for (std::size_t k = 0; k < log.size(); ++k) {
        CHECK(log[k].iteration == (int)k + 1);
        REQUIRE(log[k].perturbation_energies.size() == 1);
      }
      CHECK(log.back().energy == r.energy);
      CHECK(std::abs(s * log.back().perturbation_energies[0] - r.components.at("perturbation")) < 1e-14);
      CHECK(r.fock_builds >= r.iterations);
      MESSAGE("second order ", std::string(so == SecondOrder::On ? "On" : "Auto"), ", strength ", s, ": ", r.iterations, " iterations, ",
              r.fock_builds, " Fock builds, ", r.response_builds, " response builds");
    }
    CHECK(sq->response_at_other_density == 0);
    scf.set_iteration_callback({});
    log.clear();
    REQUIRE(scf.run().converged);
    CHECK(log.empty());
  }
}

TEST_CASE("jk: Options::eri_file computes, saves, reuses, and rejects a stale or corrupt file") {
  const auto file = std::filesystem::temp_directory_path() / "dusk_test_eri.bin";
  std::filesystem::remove(file);
  auto run_with = [&](const Molecule& mol, bool use_file, long* computed, long* loaded) {
    Options o = tight();
    o.jk = JKMethod::Stored;
    if (use_file) o.eri_file = file.string();
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    if (computed) *computed = timer_calls("stored_eri_setup");
    if (loaded) *loaded = timer_calls("stored_eri_load");
    return r.energy;
  };
  long computed = 0, loaded = 0;
  const double ref = run_with(water(), false, nullptr, nullptr);
  CHECK(std::abs(run_with(water(), true, &computed, &loaded) - ref) < 1e-10);
  CHECK(computed == 1);
  REQUIRE(std::filesystem::exists(file));
  CHECK(std::abs(run_with(water(), true, &computed, &loaded) - ref) < 1e-10);
  CHECK(computed == 0);
  CHECK(loaded == 1);

  Molecule moved = water();
  moved.atoms[1].position[1] += 0.01;  // another geometry: the file is stale and recomputed
  const double ref_moved = run_with(moved, false, nullptr, nullptr);
  CHECK(std::abs(run_with(moved, true, &computed, &loaded) - ref_moved) < 1e-10);
  CHECK(computed == 1);

  std::filesystem::resize_file(file, std::filesystem::file_size(file) / 2);  // truncated
  CHECK(std::abs(run_with(moved, true, &computed, &loaded) - ref_moved) < 1e-10);
  CHECK(computed == 1);
  CHECK(std::abs(run_with(moved, true, &computed, &loaded) - ref_moved) < 1e-10);  // and good again
  CHECK(computed == 0);
  std::filesystem::remove(file);
}

TEST_CASE("convergence: a guess basis object is the same guess as its name") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.guess = Guess::SmallBasis;
  o.guess_basis = "sto-3g";
  SCF by_name(mol, basis, o);
  const Result a = by_name.run();
  o.guess_basis = "no-such-basis";  // proves the object is used
  SCF by_object(mol, basis, o);
  by_object.set_guess_basis(load_basis(mol, "sto-3g"));
  const Result b = by_object.run();
  REQUIRE(a.converged);
  REQUIRE(b.converged);
  CHECK(a.iterations == b.iterations);
  CHECK(std::abs(a.energy - b.energy) < 1e-12);
}

TEST_CASE("convergence: warm starts under SecondOrder::Auto, Fock builds of a perturbation scan") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Matrix M = dipole_z_matrix(basis);
  SCF ref(mol, basis, tight());
  const double t = la::dot(ref.run().wfn.total_density(), M) - 0.1;
  const std::vector<double> lambdas = {0.0, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0};
  std::vector<double> energy[2];
  for (int warm = 0; warm < 2; ++warm) {
    Options o = tight();
    o.warm_start_second_order = warm == 1;
    SCF scf(mol, basis, o);
    const std::size_t p = scf.add_perturbation(std::make_shared<Square>(M, t), 0.0);
    int it = 0, fb = 0, rb = 0;
    std::string per;
    for (double l : lambdas) {
      scf.set_strength(p, l);
      const Result r = scf.run();
      REQUIRE(r.converged);
      energy[warm].push_back(r.energy);
      if (l > 0) it += r.iterations, fb += r.fock_builds, rb += r.response_builds;  // the first run is cold
      per += " " + std::to_string(r.fock_builds) + "+" + std::to_string(r.response_builds);
    }
    MESSAGE("warm start ", std::string(warm ? "second order" : "DIIS"), ": scan after the first point ", it, " iterations, ", fb,
            " Fock builds + ", rb, " response builds = ", fb + rb, " J/K builds; per point (Fock+response):", per);
    // second order measured 24 + 29 = 53 (DIIS 55 + 6 = 61); 25 + 146 before the model-Hessian preconditioner
    if (warm) CHECK(fb + rb <= 60);
  }
  for (std::size_t k = 0; k < lambdas.size(); ++k) CHECK(std::abs(energy[0][k] - energy[1][k]) < 1e-9);
}

TEST_CASE("convergence: warm restart after an electric-field step (HF, PBE), J/K builds of either warm start") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  for (const char* method : {"hf", "pbe"}) {
    double e[2] = {};
    for (int warm = 0; warm < 2; ++warm) {
      Options o = tight();
      o.method = method;
      o.warm_start_second_order = warm == 1;
      SCF scf(mol, basis, o);
      REQUIRE(scf.run().converged);
      scf.add_perturbation(electric_field(scf, {0.0, 0.0, 0.005}), 1.0);
      const Result r = scf.run();
      REQUIRE(r.converged);
      e[warm] = r.energy;
      MESSAGE(std::string(method), " field step, warm start ", std::string(warm ? "second order" : "DIIS"), ": ", r.iterations, " iterations, ",
              r.fock_builds, " Fock + ", r.response_builds, " response builds = ", r.fock_builds + r.response_builds, " J/K builds");
    }
    CAPTURE(std::string(method));
    CHECK(std::abs(e[0] - e[1]) < 1e-8);
  }
}
