// dusk::Input (include/dusk/input.hpp): an SCF job as plain data from a host program. The cases play the host: they
// turn a basis library into BasisShell lists, ECPs into ElementEcp, and attach an XCW-like model term, then compare with
// the SCF built from DUSK's own files and check what the term is asked for.
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>

#include "doctest.h"

#include <bite/basis_io.hpp>
#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/ecp.hpp"
#include "dusk/input.hpp"
#include "guess/sad.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

std::filesystem::path basis_file(const char* name) {
  return std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis" / (std::string(name) + ".gbs");
}

// what a host's basis library would hand over: element -> shells
std::map<int, std::vector<BasisShell>> library(const char* name, const std::vector<int>& elements) {
  const bite::BasisSet set = bite::load_gaussian94(basis_file(name));
  std::map<int, std::vector<BasisShell>> out;
  for (int Z : elements)
    if (!out.count(Z))
      for (const bite::ElementShell& s : set.shells(Z)) out[Z].push_back({s.l, s.exponents, s.coefficients, s.ncontr});
  return out;
}

Input host_input(const Molecule& mol, const char* basis, Options o) {
  Input in;
  for (const auto& a : mol.atoms) in.atomic_numbers.push_back(a.Z), in.positions.push_back(a.position);
  in.charge = mol.charge;
  in.multiplicity = mol.multiplicity;
  std::vector<int> el(in.atomic_numbers);
  in.basis.elements = library(basis, el);
  in.options = o;
  return in;
}

Matrix dipole_z(const bite::Basis& basis) {
  const std::size_t n = basis.nbf();
  Matrix V(n, n);
  const auto mu = bite::multipole(basis, {0, 0, 0}, 1);
  std::copy(mu.begin() + 2 * n * n, mu.begin() + 3 * n * n, V.a.begin());
  return V;
}

// An XCW-like criterion E_p = (Tr(D M) - t)^2 with its exact response, recording what the SCF asks of it
struct Criterion : Perturbation {
  Matrix M, last_D;
  double t, strength = 0;
  int evaluations = 0, exact = 0, responses = 0, responses_elsewhere = 0, saves = 0, restores = 0;
  bool next_exact = true;
  Criterion(Matrix m, double target) : M(std::move(m)), t(target) {}
  void strength_changed(double s) override { strength = s; }
  void exact_evaluation(bool e) override { next_exact = e; }
  double evaluate(const Matrix& D, Matrix& F) override {
    ++evaluations, exact += next_exact;
    last_D = D;
    const double d = la::dot(D, M) - t;
    F = M;
    for (double& v : F.a) v *= 2 * d;
    return d * d;
  }
  bool response(const Matrix& D, const Matrix& dD, Matrix& F1) override {
    ++responses;
    if (D.a != last_D.a) ++responses_elsewhere;
    F1 = M;
    const double x = 2 * la::dot(dD, M);
    for (double& v : F1.a) v *= x;
    return true;
  }
  void save() override { ++saves; }
  void restore() override { ++restores; }
};

}  // namespace

TEST_CASE("input: a host's basis library and settings give the SCF of DUSK's own files") {
  const Molecule mol = water();
  for (int variant = 0; variant < 3; ++variant) {
    Options o = tight();
    if (variant == 1) o.reference = Reference::Unrestricted, o.stability_check = true, o.confirm_convergence = true;
    if (variant == 2) o.jk = JKMethod::RI, o.guess = Guess::SmallBasis;
    Input in = host_input(mol, "def2-svp", o);
    if (variant == 2) {
      in.aux_basis.elements = library("def2-universal-jkfit", {8, 1});
      in.guess_basis.elements = library("sto-3g", {8, 1});
    }
    SCF a = make_scf(in);
    SCF b(mol, load_basis(mol, "def2-svp"), o);
    if (variant == 2) b.set_aux_basis(load_basis(mol, "def2-universal-jkfit")), b.set_guess_basis(load_basis(mol, "sto-3g"));
    const Result ra = a.run(), rb = b.run();
    CAPTURE(variant);
    REQUIRE(ra.converged);
    CHECK(ra.energy == rb.energy);
    CHECK(ra.iterations == rb.iterations);
  }
}

TEST_CASE("input: per-atom shells, coefficient conventions") {
  const Molecule mol = water();
  const Result ref = run(mol, "def2-svp", tight());
  // per-atom lists equal to the element's: the same basis
  Input in = host_input(mol, "def2-svp", tight());
  for (int Z : in.atomic_numbers) in.basis.atoms.push_back(in.basis.elements.at(Z));
  CHECK(make_scf(in).run().energy == ref.energy);
  // one hydrogen with sto-3g instead: fewer functions, converges
  Input mixed = host_input(mol, "def2-svp", tight());
  mixed.basis.atoms.resize(3);
  mixed.basis.atoms[2] = library("sto-3g", {1}).at(1);
  SCF ms = make_scf(mixed);
  CHECK(ms.basis().nbf() == make_scf(in).basis().nbf() - 4);  // def2-SVP H: 2s1p = 5 functions, sto-3g H: 1
  CHECK(ms.run().converged);
  // a basis function's scale does not change the SCF energy: Primitive (no contracted renormalisation) gives the same
  // functions up to a factor, Raw coefficients of single primitives too
  Input prim = host_input(mol, "def2-svp", tight());
  prim.basis.normalization = BasisNormalization::Primitive;
  CHECK(std::abs(make_scf(prim).run().energy - ref.energy) < 1e-9);
  Input unc = host_input(mol, "def2-svp", tight()), raw = unc;
  for (Input* x : {&unc, &raw})
    for (auto& [Z, shells] : x->basis.elements) {
      std::vector<BasisShell> one;
      for (const BasisShell& s : shells)
        for (double e : s.exponents) one.push_back({s.l, {e}, {x == &raw ? 3.7 : 1.0}, 1});
      shells = one;
    }
  raw.basis.normalization = BasisNormalization::Raw;
  CHECK(std::abs(make_scf(unc).run().energy - make_scf(raw).run().energy) < 1e-9);
}

TEST_CASE("input: atoms of one element with different shells get their own SAD density") {
  // water with one hydrogen in sto-3g, the other in def2-SVP, in both orders: each hydrogen's block of the SAD density is
  // the one of an all-sto-3g / all-def2-SVP water (the atomic calculation does not see the other atoms)
  const Molecule mol = water();
  const Options o = tight();
  auto block = [](const Matrix& D, std::size_t f, std::size_t n) {
    Matrix B(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) B(i, j) = D(f + i, f + j);
    return B;
  };
  const Matrix Ds = sad_density(mol, load_basis(mol, "sto-3g"), o), Dl = sad_density(mol, load_basis(mol, "def2-svp"), o);
  const std::size_t nOs = 5, nOl = 14, nHs = 1, nHl = 5;
  for (int small_first = 0; small_first < 2; ++small_first) {
    Input in = host_input(mol, "def2-svp", o);
    in.basis.atoms.resize(3);
    in.basis.atoms[small_first ? 1 : 2] = library("sto-3g", {1}).at(1);
    const bite::Basis b = basis(in, in.basis);
    const Matrix D = sad_density(mol, b, o);
    const std::size_t h1 = nOl, h2 = nOl + (small_first ? nHs : nHl);
    const Matrix A = block(D, h1, small_first ? nHs : nHl), B = block(D, h2, small_first ? nHl : nHs);
    const Matrix As = block(small_first ? Ds : Dl, small_first ? nOs : nOl, small_first ? nHs : nHl);
    const Matrix Bs = block(small_first ? Dl : Ds, small_first ? nOl + nHl : nOs + nHs, small_first ? nHl : nHs);
    CAPTURE(small_first);
    double da = 0, db = 0;
    for (std::size_t k = 0; k < A.a.size(); ++k) da = std::max(da, std::abs(A.a[k] - As.a[k]));
    for (std::size_t k = 0; k < B.a.size(); ++k) db = std::max(db, std::abs(B.a[k] - Bs.a[k]));
    CHECK(da < 1e-12);
    CHECK(db < 1e-12);
    CHECK(make_scf(in).run().converged);
  }
}

TEST_CASE("input: ECPs as plain data") {
  const Molecule hi = make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}});
  Input in = host_input(hi, "def2-svp", tight());
  const bite::EcpSet ecp = bite::load_gaussian94_ecp(basis_file("def2-svp"));
  const bite::EcpPotential& p = ecp.potential(53);
  ElementEcp e;
  e.ncore = p.ncore;
  for (const auto& t : p.local) e.local.push_back({t.power, t.exponent, t.coefficient});
  for (const auto& l : p.semilocal) {
    e.semilocal.emplace_back();
    for (const auto& t : l) e.semilocal.back().push_back({t.power, t.exponent, t.coefficient});
  }
  in.ecp[53] = e;
  SCF ref(hi, load_basis(hi, "def2-svp"), tight());
  ref.set_ecp(load_ecp(hi, "def2-svp"));
  const Result a = make_scf(in).run();
  REQUIRE(a.converged);
  CHECK(a.energy == ref.run().energy);
}

TEST_CASE("input: an XCW-like model term costs one evaluation per Fock build and nothing it does not need") {
  for (SecondOrder so : {SecondOrder::Off, SecondOrder::Auto}) {
    CAPTURE(so == SecondOrder::Auto);
    Options o = tight();
    o.second_order = so;
    Input in = host_input(water(), "def2-svp", o);
    SCF probe = make_scf(in);
    const Matrix M = dipole_z(probe.basis());
    const double t = la::dot(probe.run().wfn.total_density(), M) - 1.0;
    auto crit = std::make_shared<Criterion>(M, t);
    in.perturbations.push_back({crit, 0.0});
    SCF scf = make_scf(in);
    CHECK(crit->strength == 0.0);

    // lambda 0, cold start: the criterion evaluated once per Fock build of a density (the guess has no terms),
    // never exactly in a DIIS iteration, no response (strength 0)
    const Result r0 = scf.run();
    REQUIRE(r0.converged);
    CHECK(crit->evaluations == r0.fock_builds - 1);
    if (so == SecondOrder::Off) CHECK(crit->exact == 0);
    CHECK(crit->responses == 0);

    // the scan: each lambda warm-started; every response at the density of the last evaluation
    double last = 1e300;
    for (double lambda : {0.5, 1.0, 2.0}) {
      CAPTURE(lambda);
      scf.set_strength(0, lambda);
      const int ev0 = crit->evaluations;
      const Result r = scf.run();
      REQUIRE(r.converged);
      CHECK(crit->evaluations - ev0 == r.fock_builds);  // warm start: no guess build
      const double c = la::dot(r.wfn.total_density(), M) - t;
      CHECK(c * c <= last + 1e-12);
      last = c * c;
      MESSAGE(std::string(so == SecondOrder::Auto ? "Auto" : "Off"), ", lambda ", lambda, ": ", r.iterations, " iterations, ", r.fock_builds,
              " Fock builds, ", r.response_builds, " response builds, criterion ", c * c);
    }
    CHECK(crit->responses_elsewhere == 0);
    CHECK(crit->restores <= crit->saves);
    if (so == SecondOrder::Auto) CHECK(crit->exact > 0);  // the warm starts run second order: exact evaluations
  }
}

TEST_CASE("input: invalid input is rejected with a message") {
  const Input good = host_input(water(), "sto-3g", tight());
  auto bad = [&](auto change) {
    Input in = good;
    change(in);
    CHECK_THROWS_AS(make_scf(in), std::invalid_argument);
  };
  bad([](Input& in) { in.positions.pop_back(); });
  bad([](Input& in) { in.atomic_numbers[0] = 0; });
  bad([](Input& in) { in.positions[1][2] = std::nan(""); });
  bad([](Input& in) { in.basis.elements.erase(1); });
  bad([](Input& in) { in.basis.atoms.resize(2); });
  bad([](Input& in) { in.basis.elements[8][0].exponents[0] = -1; });
  bad([](Input& in) { in.basis.elements[8][0].coefficients.pop_back(); });
  bad([](Input& in) { in.perturbations.push_back({nullptr, 1.0}); });
  Input none = good;
  none.atomic_numbers.clear(), none.positions.clear();
  CHECK_THROWS_AS(molecule(none), std::invalid_argument);
}
