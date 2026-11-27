#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>

#include "doctest.h"

#include "common.hpp"
#include "dusk/autoaux.hpp"
#include "dusk/dusk.h"

using namespace dusk;
using namespace testing_dusk;

namespace {

struct Handle {
  dusk_scf* p = nullptr;
  ~Handle() { dusk_destroy(p); }
};

dusk_scf* create(const Molecule& m, const char* basis, const char* aux = nullptr) {
  std::vector<int> Z;
  std::vector<double> xyz;
  for (const auto& a : m.atoms) {
    Z.push_back(a.Z);
    xyz.insert(xyz.end(), a.position.begin(), a.position.end());
  }
  return dusk_create(Z.size(), Z.data(), xyz.data(), m.charge, m.multiplicity, basis, aux);
}

// the C options equivalent of testing_dusk::tight()
dusk_options tight_c(bool uhf) {
  dusk_options o;
  dusk_options_default(&o);
  const Convergence c = Convergence::tight();
  o.conv_energy = c.energy, o.conv_commutator = c.commutator, o.conv_gradient = c.gradient;
  o.conv_density_rms = c.density_rms, o.conv_density_max = c.density_max;
  o.integral_threshold = 1e-14;
  o.verbosity = 0;
  if (uhf) o.reference = DUSK_UNRESTRICTED;
  return o;
}

double max_diff(const double* a, const std::vector<double>& b) {
  double d = 0;
  for (std::size_t i = 0; i < b.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
  return d;
}

std::vector<double> get(const dusk_scf* h, dusk_quantity q, int spin, std::size_t n) {
  std::vector<double> v(n);
  REQUIRE(dusk_get_matrix(h, q, spin, v.data(), n) == 0);
  return v;
}

// E_p = 0.5 c D00^2
double quad_c(void* user, std::size_t, const double* D, double* F) {
  const double c = *static_cast<double*>(user);
  F[0] = c * D[0];
  return 0.5 * c * D[0] * D[0];
}

void check_against_cxx(const Molecule& mol, bool uhf) {
  const Result ref = run(mol, "def2-svp", tight(uhf));
  Handle h{create(mol, "def2-svp")};
  REQUIRE(h.p);
  const dusk_options o = tight_c(uhf);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(r.converged == 1);
  CHECK(r.iterations == ref.iterations);
  CHECK(std::abs(r.energy - ref.energy) < 1e-12);
  CHECK(std::abs(r.e_nuclear - ref.components.at("nuclear")) < 1e-12);

  std::size_t nbf, nmo;
  int na, nb;
  REQUIRE(dusk_get_dims(h.p, &nbf, &nmo, &na, &nb) == 0);
  CHECK(nbf == ref.wfn.nbf);
  CHECK(nmo == ref.wfn.nmo);
  CHECK(na == ref.wfn.nalpha);
  CHECK(nb == ref.wfn.nbeta);
  const std::size_t n2 = nbf * nbf;
  SCF scf(mol, load_basis(mol, "def2-svp"), tight(uhf));
  CHECK(max_diff(get(h.p, DUSK_Q_OVERLAP, 0, n2).data(), scf.overlap().a) == 0);
  CHECK(max_diff(get(h.p, DUSK_Q_CORE_H, 0, n2).data(), scf.core_hamiltonian().a) == 0);
  const Matrix Dt = ref.wfn.total_density();
  CHECK(max_diff(get(h.p, DUSK_Q_D_TOTAL, 0, n2).data(), Dt.a) == 0);
  for (int s = 0; s < (uhf ? 2 : 1); ++s) {
    CHECK(max_diff(get(h.p, DUSK_Q_C, s, nbf * nmo).data(), ref.wfn.C[s].a) == 0);
    CHECK(max_diff(get(h.p, DUSK_Q_EPS, s, nmo).data(), ref.wfn.eps[s]) == 0);
    CHECK(max_diff(get(h.p, DUSK_Q_D, s, n2).data(), ref.wfn.D[s].a) == 0);
    CHECK(max_diff(get(h.p, DUSK_Q_F, s, n2).data(), ref.wfn.F[s].a) == 0);
  }
}

}  // namespace

TEST_CASE("capi: water RHF energy and matrices equal the C++ API") { check_against_cxx(water(), false); }
TEST_CASE("capi: methyl UHF energy and matrices equal the C++ API") { check_against_cxx(methyl(), true); }

TEST_CASE("capi: callback perturbation equals callback_perturbation") {
  const auto mol = water();
  double c = 0.05;
  SCF scf(mol, load_basis(mol, "def2-svp"), tight());
  scf.add_perturbation(callback_perturbation([&](const Matrix& D, Matrix& F) {
                         F(0, 0) = c * D(0, 0);
                         return 0.5 * c * D(0, 0) * D(0, 0);
                       }),
                       1.0);
  const Result ref = scf.run();
  REQUIRE(ref.converged);

  Handle h{create(mol, "def2-svp")};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  CHECK(dusk_add_callback(h.p, quad_c, &c, 1.0) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(std::abs(r.energy - ref.energy) < 1e-10);
  CHECK(r.e_perturbation != 0.0);

  // set_strength 0 gives back the unperturbed energy; a warm start from another handle converges at once
  CHECK(dusk_set_strength(h.p, 0, 0.0) == 0);
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(std::abs(r.energy - run(mol, "def2-svp", tight()).energy) < 1e-9);
  Handle g{create(mol, "def2-svp")};
  REQUIRE(dusk_set_options(g.p, &o) == 0);
  CHECK(dusk_set_guess_from(g.p, h.p) == 0);
  dusk_result r2;
  r2.struct_size = sizeof r2;
  REQUIRE(dusk_run(g.p, &r2) == 0);
  CHECK(r2.iterations <= 3);
  CHECK(std::abs(r2.energy - r.energy) < 1e-9);
}

TEST_CASE("capi: built-in perturbations, AutoAux and output files") {
  const auto mol = water();
  Handle h{create(mol, "sto-3g", "auto")};
  REQUIRE(h.p);
  const double f[3] = {0, 0, 1};
  CHECK(dusk_add_electric_field(h.p, f, nullptr, 0.01) == 0);
  const double q = 0.5, xyz[3] = {0, 0, 6};
  CHECK(dusk_add_point_charges(h.p, 1, &q, xyz, 1.0) == 1);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);

  const auto basis = load_basis(mol, "sto-3g");
  SCF scf(mol, basis, tight());
  scf.set_aux_basis(auto_aux(mol, basis));
  scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.01);
  scf.add_perturbation(point_charges(scf, {{0.5, {0, 0, 6}}}), 1.0);
  CHECK(std::abs(r.energy - scf.run().energy) < 1e-10);

  const auto dir = std::filesystem::temp_directory_path();
  const std::string molden = (dir / "dusk_capi.molden").string(), json = (dir / "dusk_capi.json").string();
  CHECK(dusk_write_molden(h.p, molden.c_str()) == 0);
  CHECK(dusk_write_json(h.p, json.c_str(), 1) == 0);
  CHECK(std::filesystem::file_size(molden) > 0);
  CHECK(std::filesystem::file_size(json) > 0);
}

TEST_CASE("capi: too-small buffer is an error and writes nothing") {
  Handle h{create(water(), "sto-3g")};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  REQUIRE(dusk_run(h.p, nullptr) == 0);
  std::size_t nbf;
  REQUIRE(dusk_get_dims(h.p, &nbf, nullptr, nullptr, nullptr) == 0);
  std::vector<double> buf(nbf * nbf, -777.0);
  for (auto q : {DUSK_Q_OVERLAP, DUSK_Q_D_TOTAL}) {
    CHECK(dusk_get_matrix(h.p, q, 0, buf.data(), nbf * nbf - 1) == DUSK_ERR_BUFFER_TOO_SMALL);
    CHECK(std::strlen(dusk_last_error()) > 0);
    for (double x : buf) CHECK(x == -777.0);
  }
}

TEST_CASE("capi: errors do not crash and leave a message") {
  const auto mol = water();
  // unknown basis
  CHECK(create(mol, "no-such-basis") == nullptr);
  CHECK(std::strlen(dusk_last_error()) > 0);
  // odd electron count with RHF (rejected at construction or at run, either is an error)
  dusk_scf* m = create(methyl(), "sto-3g");
  const int st = m ? dusk_run(m, nullptr) : DUSK_ERR_FAILED;
  CHECK(st < 0);
  CHECK(std::strlen(dusk_last_error()) > 0);
  dusk_destroy(m);
  // NULL handle everywhere
  dusk_result r;
  r.struct_size = sizeof r;
  const dusk_options o = tight_c(false);
  CHECK(dusk_run(nullptr, &r) < 0);
  CHECK(dusk_set_options(nullptr, &o) < 0);
  CHECK(dusk_get_dims(nullptr, nullptr, nullptr, nullptr, nullptr) < 0);
  CHECK(dusk_get_matrix(nullptr, DUSK_Q_OVERLAP, 0, nullptr, 0) < 0);
  CHECK(dusk_add_callback(nullptr, quad_c, nullptr, 1.0) < 0);
  CHECK(dusk_set_strength(nullptr, 0, 1.0) < 0);
  CHECK(dusk_set_guess_from(nullptr, nullptr) < 0);
  CHECK(dusk_write_molden(nullptr, "x") < 0);
  CHECK(dusk_write_json(nullptr, "x", 0) < 0);
  CHECK(std::strlen(dusk_last_error()) > 0);
  CHECK(dusk_destroy(nullptr) == 0);
  // no run yet, bad index
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  CHECK(dusk_get_matrix(h.p, DUSK_Q_D, 0, nullptr, 0) == DUSK_ERR_NO_RESULT);
  CHECK(dusk_set_strength(h.p, 5, 1.0) == DUSK_ERR_INVALID_ARGUMENT);  // the header's promise (review-round2 item 15)
  CHECK(std::string(dusk_last_error()).find("out of range") != std::string::npos);
}

TEST_CASE("capi: options struct from an older caller keeps defaults for the missing tail") {
  const auto mol = methyl();
  // an "older" dusk_options that ends before guess_basis: head set, tail is garbage
  dusk_options o;
  std::memset(&o, 0xFF, sizeof o);
  dusk_options d;
  dusk_options_default(&d);
  std::memcpy(&o, &d, offsetof(dusk_options, guess_basis));
  o.struct_size = offsetof(dusk_options, guess_basis);
  o.reference = DUSK_UNRESTRICTED;
  o.verbosity = 0;
  Handle h{create(mol, "def2-svp")};
  REQUIRE(h.p);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);

  Options ref;  // all defaults except what the old struct carried
  ref.reference = Reference::Unrestricted;
  ref.verbosity = 0;
  CHECK(std::abs(r.energy - run(mol, "def2-svp", ref).energy) < 1e-10);
  // struct_size 0 is rejected
  o.struct_size = 0;
  CHECK(dusk_set_options(h.p, &o) < 0);
}

namespace {
struct IterLog {
  int calls = 0, last_it = 0;
  double last_e = 0, last_ep = 0;
  std::size_t nterm = 0;
};
void iter_c(void* user, int it, double e, double, double, int, std::size_t nterm, const double* ep) {
  auto& l = *static_cast<IterLog*>(user);
  ++l.calls, l.last_it = it, l.last_e = e, l.nterm = nterm, l.last_ep = nterm ? ep[0] : 0;
}
}  // namespace

TEST_CASE("capi: iteration callback, eri_file, build counts") {
  const auto file = std::filesystem::temp_directory_path() / "dusk_capi_eri.bin";
  std::filesystem::remove(file);
  const std::string path = file.string();
  Handle h{create(water(), "def2-svp")};
  REQUIRE(h.p);
  dusk_options o = tight_c(false);
  o.jk = DUSK_JK_STORED;
  o.eri_file = path.c_str();
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  double c = 0.3;
  REQUIRE(dusk_add_callback(h.p, quad_c, &c, 1.0) == 0);
  IterLog log;
  REQUIRE(dusk_set_iteration_callback(h.p, iter_c, &log) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(std::filesystem::exists(file));
  CHECK(log.calls == r.iterations);
  CHECK(log.last_it == r.iterations);
  CHECK(log.last_e == r.energy);
  CHECK(log.nterm == 1);
  CHECK(std::abs(log.last_ep - r.e_perturbation) < 1e-14);
  CHECK(r.fock_builds >= r.iterations);
  REQUIRE(dusk_set_iteration_callback(h.p, nullptr, nullptr) == 0);
  const int calls = log.calls;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(log.calls == calls);  // removed: not called by the second run
  std::filesystem::remove(file);
}
