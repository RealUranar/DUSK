#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <string>

#include "doctest.h"

#include <bite/basis_io.hpp>

#include "common.hpp"
#include "dusk/autoaux.hpp"
#include "dusk/dusk.h"
#include "dusk/hessian.hpp"
#include "dusk/mp2.hpp"
#include "dusk/opt.hpp"
#include "dusk/perturbation.hpp"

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

TEST_CASE("capi: nothing is printed unless asked for") {
  dusk_options o;
  dusk_options_default(&o);
  CHECK(o.verbosity == 0);
}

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

  const auto dir = testing_dusk::temp_dir();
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

namespace {
// a basis file as the flat shell arrays of dusk_shells, atom by atom (what a host's own library would hand over)
struct FlatShells {
  std::vector<int> atom, l, nprim;
  std::vector<double> e, c;
  dusk_shells view() const { return {atom.size(), atom.data(), l.data(), nprim.data(), e.data(), c.data()}; }
};
FlatShells flat(const Molecule& m, const char* name) {
  const bite::BasisSet set = bite::load_gaussian94(std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis" / (std::string(name) + ".gbs"));
  FlatShells f;
  for (std::size_t a = 0; a < m.atoms.size(); ++a)
    for (const bite::ElementShell& s : set.shells(m.atoms[a].Z)) {
      REQUIRE(s.ncontr == 1);
      f.atom.push_back((int)a), f.l.push_back(s.l), f.nprim.push_back((int)s.exponents.size());
      f.e.insert(f.e.end(), s.exponents.begin(), s.exponents.end());
      f.c.insert(f.c.end(), s.coefficients.begin(), s.coefficients.end());
    }
  return f;
}
}  // namespace

TEST_CASE("capi: a basis given as shells equals the bundled file, with and without density fitting") {
  const Molecule mol = water();
  std::vector<int> Z;
  std::vector<double> xyz;
  for (const auto& a : mol.atoms) Z.push_back(a.Z), xyz.insert(xyz.end(), a.position.begin(), a.position.end());
  const FlatShells orb = flat(mol, "def2-svp"), fit = flat(mol, "def2-universal-jkfit");
  const dusk_shells ob = orb.view(), fb = fit.view();
  for (int ri = 0; ri < 2; ++ri) {
    Handle a{dusk_create_shells(Z.size(), Z.data(), xyz.data(), 0, 1, &ob, ri ? &fb : nullptr)};
    Handle b{create(mol, "def2-svp", ri ? "def2-universal-jkfit" : nullptr)};
    REQUIRE(a.p);
    REQUIRE(b.p);
    const dusk_options o = tight_c(false);
    REQUIRE(dusk_set_options(a.p, &o) == 0);
    REQUIRE(dusk_set_options(b.p, &o) == 0);
    dusk_result ra, rb;
    ra.struct_size = rb.struct_size = sizeof ra;
    REQUIRE(dusk_run(a.p, &ra) == 0);
    REQUIRE(dusk_run(b.p, &rb) == 0);
    CAPTURE(ri);
    CHECK(ra.energy == rb.energy);
  }
  // malformed shells are refused with a message
  FlatShells bad = orb;
  bad.atom[0] = 3;
  const dusk_shells bv = bad.view();
  CHECK(dusk_create_shells(Z.size(), Z.data(), xyz.data(), 0, 1, &bv, nullptr) == nullptr);
  CHECK(std::string(dusk_last_error()).find("atom 3") != std::string::npos);
  FlatShells none = orb;
  for (int& at : none.atom) at = at == 2 ? 1 : at;  // the second hydrogen without shells
  const dusk_shells nv = none.view();
  CHECK(dusk_create_shells(Z.size(), Z.data(), xyz.data(), 0, 1, &nv, nullptr) == nullptr);
  CHECK(std::string(dusk_last_error()).find("atom 2") != std::string::npos);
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
  const auto file = testing_dusk::temp_dir() / "dusk_capi_eri.bin";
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

// ---- coverage of the argument checks, response callbacks and one-electron perturbations ---------------------------

namespace {

struct RespCtx {
  double c = 0.3;
  int e_calls = 0, r_calls = 0, dirty = 0, ret = 1;
  std::size_t nbf = 0;
};
double resp_e(void* user, std::size_t, const double* D, double* F) {
  auto& x = *static_cast<RespCtx*>(user);
  ++x.e_calls;
  F[0] = x.c * D[0];
  return 0.5 * x.c * D[0] * D[0];
}
int resp_f(void* user, std::size_t nbf, const double*, const double* dD, double* F1) {
  auto& x = *static_cast<RespCtx*>(user);
  ++x.r_calls;
  x.nbf = nbf;
  for (std::size_t i = 0; i < nbf * nbf; ++i) x.dirty += F1[i] != 0.0;  // the library hands over a zeroed matrix
  F1[0] = x.c * dD[0];
  return x.ret;
}
double throw_std(void*, std::size_t, const double*, double*) { throw std::runtime_error("boom from callback"); }
double throw_int(void*, std::size_t, const double*, double*) { throw 42; }

std::string last() { return dusk_last_error(); }
bool has(const char* frag) { return last().find(frag) != std::string::npos; }

dusk_scf* finished_water(const char* basis = "sto-3g") {
  dusk_scf* h = create(water(), basis);
  REQUIRE(h);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h, &o) == 0);
  REQUIRE(dusk_run(h, nullptr) == 0);
  return h;
}

}  // namespace

TEST_CASE("capi: response callback is called with a zeroed F1; its energy equals the run without a response") {
  const auto mol = water();
  double e[3];
  RespCtx ctx[3];
  for (int k = 0; k < 3; ++k) {  // 0: no response, 1: response, 2: response that answers "not available"
    ctx[k].ret = k == 2 ? 0 : 1;
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    dusk_options o = tight_c(false);
    o.second_order = DUSK_SECOND_ORDER_ON;
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    const ptrdiff_t idx = k == 0 ? dusk_add_callback(h.p, resp_e, &ctx[k], 1.0)
                                 : dusk_add_callback_response(h.p, resp_e, resp_f, &ctx[k], 1.0);
    CHECK(idx == 0);
    dusk_result r;
    r.struct_size = sizeof r;
    REQUIRE(dusk_run(h.p, &r) == 0);
    e[k] = r.energy;
    CAPTURE(k);
    CHECK(ctx[k].e_calls > 0);
    if (k > 0) CHECK(ctx[k].r_calls > 0);
    if (k == 0) CHECK(ctx[k].r_calls == 0);
    CHECK(r.hessian_eigenvalue_converged == 1);  // converged, or no check ran
    CHECK(ctx[k].dirty == 0);
    if (k > 0) CHECK(ctx[k].nbf == 7);
  }
  CHECK(std::abs(e[1] - e[0]) < 1e-9);
  CHECK(std::abs(e[2] - e[0]) < 1e-9);
  // NULL function pointers
  Handle h{create(mol, "sto-3g")};
  CHECK(dusk_add_callback(h.p, nullptr, nullptr, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("null callback"));
  CHECK(dusk_add_callback_response(h.p, nullptr, resp_f, nullptr, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_add_callback_response(nullptr, resp_e, resp_f, nullptr, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("null pointer"));
}

TEST_CASE("capi: one-electron perturbation V = S shifts the energy by strength * N and keeps the orbitals") {
  const auto mol = water();
  Handle h0{finished_water()};
  dusk_result r0;
  r0.struct_size = sizeof r0;
  REQUIRE(dusk_run(h0.p, &r0) == 0);
  const std::vector<double> S = get(h0.p, DUSK_Q_OVERLAP, 0, 49), C0 = get(h0.p, DUSK_Q_C, 0, 49);

  Handle h{create(mol, "sto-3g")};
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  CHECK(dusk_add_one_electron(h.p, S.data(), S.size(), 0.3) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(std::abs(r.energy - (r0.energy + 0.3 * 10)) < 1e-9);  // Tr(D S) = 10 electrons
  const std::vector<double> C = get(h.p, DUSK_Q_C, 0, 49);
  double dc = 0;  // same orbitals up to a sign per MO
  for (int j = 0; j < 7; ++j) {
    double plus = 0, minus = 0;
    for (int i = 0; i < 7; ++i)
      plus = std::max(plus, std::abs(C[i * 7 + j] - C0[i * 7 + j])), minus = std::max(minus, std::abs(C[i * 7 + j] + C0[i * 7 + j]));
    dc = std::max(dc, std::min(plus, minus));
  }
  CHECK(dc < 1e-6);
  // second perturbation gets index 1; bad lengths and NULL are refused and add nothing
  CHECK(dusk_add_one_electron(h.p, S.data(), S.size(), 0.0) == 1);
  CHECK(dusk_add_one_electron(h.p, S.data(), S.size() - 1, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("nbf*nbf"));
  CHECK(dusk_add_one_electron(h.p, nullptr, 49, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_add_one_electron(nullptr, S.data(), 49, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_set_strength(h.p, 2, 1.0) == DUSK_ERR_INVALID_ARGUMENT);  // still only two perturbations
}

TEST_CASE("capi: electric field about an origin equals the C++ API; NULL field and bad point charges are refused") {
  const Molecule mol = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.97}}}, -1, 1);  // charged: the origin matters
  const double field[3] = {0, 0.3, 1}, origin[3] = {0.1, 0.2, 0.3};
  double e[2];
  for (int k = 0; k < 2; ++k) {
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    const dusk_options o = tight_c(false);
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    REQUIRE(dusk_add_electric_field(h.p, field, k ? origin : nullptr, 0.05) == 0);
    dusk_result r;
    r.struct_size = sizeof r;
    REQUIRE(dusk_run(h.p, &r) == 0);
    e[k] = r.energy;
  }
  SCF scf(mol, load_basis(mol, "sto-3g"), tight());
  scf.add_perturbation(electric_field(scf, {0, 0.3, 1}, {0.1, 0.2, 0.3}), 0.05);
  CHECK(std::abs(e[1] - scf.run().energy) < 1e-10);
  CHECK(std::abs(e[1] - e[0]) > 1e-4);

  Handle h{create(mol, "sto-3g")};
  CHECK(dusk_add_electric_field(h.p, nullptr, origin, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("field is NULL"));
  const double q = 1.0, xyz[3] = {0, 0, 5};
  CHECK(dusk_add_point_charges(h.p, 0, &q, xyz, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("ncharge must be > 0"));
  CHECK(dusk_add_point_charges(h.p, 1, nullptr, xyz, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_add_point_charges(h.p, 1, &q, nullptr, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_add_point_charges(nullptr, 1, &q, xyz, 1.0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_add_point_charges(h.p, 1, &q, xyz, 1.0) == 0);  // none of the refused calls left a perturbation behind
}

TEST_CASE("capi: dusk_create and dusk_create_shells refuse NULL arguments and empty shells, each with its message") {
  const int Z[3] = {8, 1, 1};
  const double xyz[9] = {0, 0, 0.2, 0, 1.4, -0.9, 0, -1.4, -0.9};
  CHECK(dusk_create(0, Z, xyz, 0, 1, "sto-3g", nullptr) == nullptr);
  CHECK(has("natom must be > 0"));
  CHECK(dusk_create(3, nullptr, xyz, 0, 1, "sto-3g", nullptr) == nullptr);
  CHECK(dusk_create(3, Z, nullptr, 0, 1, "sto-3g", nullptr) == nullptr);
  CHECK(dusk_create(3, Z, xyz, 0, 1, nullptr, nullptr) == nullptr);
  CHECK(dusk_create(3, Z, xyz, 0, 1, "sto-3g", "no-such-aux") == nullptr);
  CHECK(std::strlen(dusk_last_error()) > 0);

  const FlatShells orb = flat(water(), "sto-3g");
  const dusk_shells ok = orb.view();
  CHECK(dusk_create_shells(0, Z, xyz, 0, 1, &ok, nullptr) == nullptr);
  CHECK(has("natom must be > 0"));
  CHECK(dusk_create_shells(3, nullptr, xyz, 0, 1, &ok, nullptr) == nullptr);
  CHECK(dusk_create_shells(3, Z, nullptr, 0, 1, &ok, nullptr) == nullptr);
  CHECK(dusk_create_shells(3, Z, xyz, 0, 1, nullptr, nullptr) == nullptr);
  // every field of dusk_shells in turn, for the orbital basis and for the auxiliary one
  for (int which = 0; which < 6; ++which)
    for (int aux = 0; aux < 2; ++aux) {
      dusk_shells s = ok;
      switch (which) {
        case 0: s.nshell = 0; break;
        case 1: s.atom = nullptr; break;
        case 2: s.l = nullptr; break;
        case 3: s.nprim = nullptr; break;
        case 4: s.exponents = nullptr; break;
        case 5: s.coefficients = nullptr; break;
      }
      CAPTURE(which);
      CAPTURE(aux);
      dusk_scf* h = dusk_create_shells(3, Z, xyz, 0, 1, aux ? &ok : &s, aux ? &s : nullptr);
      CHECK(h == nullptr);
      CHECK(has("dusk_shells: nshell must be > 0 and no array may be NULL"));
      dusk_destroy(h);
    }
  FlatShells neg = orb;
  neg.atom[0] = -1;
  dusk_shells nv = neg.view();
  CHECK(dusk_create_shells(3, Z, xyz, 0, 1, &nv, nullptr) == nullptr);
  CHECK(has("on atom -1"));
  FlatShells np0 = orb;
  np0.nprim[1] = 0;
  nv = np0.view();
  CHECK(dusk_create_shells(3, Z, xyz, 0, 1, &nv, nullptr) == nullptr);
  CHECK(has("shell 1 has no primitive"));
}

TEST_CASE("capi: dusk_set_ecp, dusk_set_options and dusk_get_dims argument checks") {
  Handle h{create(water(), "sto-3g")};
  REQUIRE(h.p);
  CHECK(dusk_set_ecp(h.p, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(has("null ECP name"));
  CHECK(dusk_set_ecp(nullptr, "def2-svp") == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_set_ecp(h.p, "def2-svp") == 0);  // no atom of water has an ECP: 0 atoms changed
  CHECK(dusk_set_ecp(h.p, "no-such-ecp") == DUSK_ERR_FAILED);
  CHECK(std::strlen(dusk_last_error()) > 0);

  // a rejected enum leaves the live options untouched: max_iterations = 1 from the first call still holds
  dusk_options one = tight_c(false);
  one.max_iterations = 1;
  REQUIRE(dusk_set_options(h.p, &one) == 0);
  struct Bad {
    int dusk_options::*field;
    int value;
    const char* what;
  };
  const Bad bad[] = {{&dusk_options::reference, 3, "reference"}, {&dusk_options::reference, -1, "reference"},
                     {&dusk_options::jk, 5, "jk"} /* 4 is DUSK_JK_COSX */, {&dusk_options::guess, 4, "guess"},
                     {&dusk_options::second_order, 3, "second_order"}};
  for (const Bad& b : bad) {
    dusk_options o = tight_c(false);
    o.*(b.field) = b.value;
    CAPTURE(b.what);
    CHECK(dusk_set_options(h.p, &o) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(last() == std::string("invalid ") + b.what);
  }
  {  // a double hybrid is accepted (its MP2 part runs inside dusk_run, test "capi: double-hybrid result fields ...")
    dusk_options o = tight_c(false);
    o.method = "B2GP-PLYP";
    Handle other{create(water(), "sto-3g")};  // not h: the run below relies on h's one-iteration options
    CHECK(dusk_set_options(other.p, &o) == 0);
  }
  CHECK(dusk_set_options(h.p, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_options_default(nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  dusk_result r;
  r.struct_size = sizeof r;
  CHECK(dusk_run(h.p, &r) == DUSK_NOT_CONVERGED);  // the documented return 1; result still filled
  CHECK(r.converged == 0);
  CHECK(r.iterations == 1);
  CHECK(std::isfinite(r.energy));

  // get_dims: nbf needs no run, the others do; every output pointer is optional
  Handle g{create(water(), "sto-3g")};
  std::size_t nbf = 0, nmo = 0;
  int na = -1, nb = -1;
  CHECK(dusk_get_dims(g.p, &nbf, nullptr, nullptr, nullptr) == 0);
  CHECK(nbf == 7);
  CHECK(dusk_get_dims(g.p, nullptr, nullptr, nullptr, nullptr) == 0);
  CHECK(dusk_get_dims(g.p, &nbf, &nmo, &na, &nb) == DUSK_ERR_NO_RESULT);
  CHECK(has("no finished run"));
  CHECK(dusk_get_dims(g.p, nullptr, nullptr, &na, nullptr) == DUSK_ERR_NO_RESULT);
  CHECK(nmo == 0);
  CHECK(na == -1);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(g.p, &o) == 0);
  REQUIRE(dusk_run(g.p, nullptr) == 0);
  nmo = 99, na = 99, nb = 99;
  CHECK(dusk_get_dims(g.p, nullptr, &nmo, nullptr, nullptr) == 0);
  CHECK(nmo == 7);
  CHECK(dusk_get_dims(g.p, nullptr, nullptr, &na, nullptr) == 0);
  CHECK(na == 5);
  CHECK(dusk_get_dims(g.p, nullptr, nullptr, nullptr, &nb) == 0);
  CHECK(nb == 5);
}

TEST_CASE("capi: dusk_get_matrix argument checks write nothing") {
  Handle g{create(water(), "sto-3g")};
  std::vector<double> buf(49, -777.0);
  // before a run: the overlap is available, quantities of the wavefunction are not (also an unknown quantity: result first)
  CHECK(dusk_get_matrix(g.p, DUSK_Q_OVERLAP, 0, buf.data(), 49) == 0);
  CHECK(buf[0] != -777.0);
  std::fill(buf.begin(), buf.end(), -777.0);
  CHECK(dusk_get_matrix(g.p, DUSK_Q_C, 0, buf.data(), 49) == DUSK_ERR_NO_RESULT);
  CHECK(dusk_get_matrix(g.p, 99, 0, buf.data(), 49) == DUSK_ERR_NO_RESULT);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(g.p, &o) == 0);
  REQUIRE(dusk_run(g.p, nullptr) == 0);
  for (int spin : {-1, 2}) {
    CHECK(dusk_get_matrix(g.p, DUSK_Q_D, spin, buf.data(), 49) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(has("spin must be 0 or 1"));
  }
  CHECK(dusk_get_matrix(g.p, 99, 0, buf.data(), 49) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(last() == "unknown quantity");
  CHECK(dusk_get_matrix(g.p, (dusk_quantity)-1, 0, buf.data(), 49) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_get_matrix(g.p, DUSK_Q_OVERLAP, 0, nullptr, 49) == DUSK_ERR_BUFFER_TOO_SMALL);  // NULL out
  CHECK(has("need 49 doubles"));
  CHECK(dusk_get_matrix(g.p, DUSK_Q_EPS, 0, buf.data(), 6) == DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK(has("need 7 doubles"));
  for (double x : buf) CHECK(x == -777.0);
  // a restricted wavefunction: spin 1 returns the alpha quantities
  const auto a = get(g.p, DUSK_Q_C, 0, 49), b = get(g.p, DUSK_Q_C, 1, 49);
  CHECK(a == b);
  // exactly the needed capacity works
  CHECK(dusk_get_matrix(g.p, DUSK_Q_EPS, 0, buf.data(), 7) == 0);
  CHECK(buf[8] == -777.0);
}

TEST_CASE("capi: exceptions of every type in a callback come back as DUSK_ERR_FAILED") {
  for (int k = 0; k < 2; ++k) {
    Handle h{create(water(), "sto-3g")};
    REQUIRE(h.p);
    const dusk_options o = tight_c(false);
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    REQUIRE(dusk_add_callback(h.p, k ? throw_int : throw_std, nullptr, 1.0) == 0);
    CAPTURE(k);
    CHECK(dusk_run(h.p, nullptr) == DUSK_ERR_FAILED);
    CHECK(last() == (k ? "unknown exception" : "boom from callback"));
    std::size_t nmo;
    CHECK(dusk_get_dims(h.p, nullptr, &nmo, nullptr, nullptr) == DUSK_ERR_NO_RESULT);  // the failed run left no result
  }
}

TEST_CASE("capi: output files and guess from: NULL path, no result, unwritable path, unfinished other") {
  const auto dir = testing_dusk::temp_dir();
  const std::string ok = (dir / "dusk_capi_args.molden").string();
  const std::string nodir = (dir / "dusk_no_such_dir" / "x.molden").string();
  Handle g{create(water(), "sto-3g")};
  CHECK(dusk_write_molden(g.p, ok.c_str()) == DUSK_ERR_NO_RESULT);
  CHECK(dusk_write_json(g.p, ok.c_str(), 0) == DUSK_ERR_NO_RESULT);
  CHECK(dusk_set_guess_from(g.p, g.p) == DUSK_ERR_NO_RESULT);  // other has not run
  CHECK(has("no finished run"));
  CHECK(dusk_set_guess_from(g.p, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  Handle h{finished_water()};
  CHECK(dusk_write_molden(h.p, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(last() == "path is NULL");
  CHECK(dusk_write_json(h.p, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(last() == "path is NULL");
  CHECK(dusk_write_molden(h.p, nodir.c_str()) == DUSK_ERR_FAILED);
  CHECK(has("cannot write"));
  CHECK(dusk_write_json(h.p, nodir.c_str(), 1) == DUSK_ERR_FAILED);
  CHECK(!std::filesystem::exists(nodir));
  CHECK(dusk_set_iteration_callback(nullptr, iter_c, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  // a handle that has run is a valid guess source for a run in the same basis
  CHECK(dusk_set_guess_from(g.p, h.p) == 0);
}

TEST_CASE("capi: gradients with a field and point charges, dusk_source_gradient equals SCF::source_gradient") {
  const Molecule mol = water();
  const double field[3] = {0.01, -0.02, 0.015}, origin[3] = {0.1, -0.2, 0.3};
  const double q[2] = {0.5, -0.7}, xyz[6] = {3.0, 1.0, -2.0, -2.5, 2.0, 2.5};
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  REQUIRE(dusk_add_electric_field(h.p, field, origin, 1.0) == 0);
  REQUIRE(dusk_add_point_charges(h.p, 2, q, xyz, 1.0) == 1);
  double g[9], gq[6], gf[1] = {7.0};
  CHECK(dusk_source_gradient(h.p, 1, gq, 6) == DUSK_ERR_NO_RESULT);
  REQUIRE(dusk_run(h.p, nullptr) == 0);
  SCF scf(mol, load_basis(mol, "sto-3g"), tight());
  scf.add_perturbation(electric_field(scf, {field[0], field[1], field[2]}, {origin[0], origin[1], origin[2]}));
  scf.add_perturbation(point_charges(scf, {{q[0], {xyz[0], xyz[1], xyz[2]}}, {q[1], {xyz[3], xyz[4], xyz[5]}}}));
  const Result r = scf.run();
  REQUIRE(r.converged);
  REQUIRE(dusk_nuclear_gradient(h.p, 1, g, 9) == 0);
  CHECK(max_diff(g, scf.gradient(r).a) < 1e-10);
  CHECK(dusk_source_gradient(h.p, 1, gq, 5) == DUSK_ERR_BUFFER_TOO_SMALL);
  REQUIRE(dusk_source_gradient(h.p, 1, gq, 6) == 0);
  CHECK(max_diff(gq, scf.source_gradient(r, 1).a) < 1e-10);
  CHECK(std::abs(gq[0]) > 1e-4);
  CHECK(dusk_source_gradient(h.p, 0, gf, 1) == 0);  // the field has no sources: nothing written
  CHECK(gf[0] == 7.0);
  CHECK(dusk_source_gradient(h.p, 2, gq, 6) == DUSK_ERR_INVALID_ARGUMENT);
  {  // set_ecp after the run (HI, the same ECP again) refuses both gradients
    Handle e{create(make_mol({{53, {0, 0, 0}}, {1, {0.10, 0, 1.609}}}), "def2-svp")};
    REQUIRE(e.p);
    REQUIRE(dusk_set_options(e.p, &o) == 0);
    REQUIRE(dusk_set_ecp(e.p, "def2-svp") == 1);
    REQUIRE(dusk_add_point_charges(e.p, 2, q, xyz, 1.0) == 0);
    REQUIRE(dusk_run(e.p, nullptr) == 0);
    double g2[6], gq2[6];
    REQUIRE(dusk_source_gradient(e.p, 0, gq2, 6) == 0);
    REQUIRE(dusk_set_ecp(e.p, "def2-svp") == 1);
    CHECK(dusk_source_gradient(e.p, 0, gq2, 6) == DUSK_ERR_FAILED);
    CHECK(dusk_nuclear_gradient(e.p, 1, g2, 6) == DUSK_ERR_FAILED);
  }
}

TEST_CASE("capi: dusk_nuclear_gradient equals SCF::gradient (RHF, density-fitted PBE) and checks its arguments") {
  const Molecule mol = make_mol({{8, {0, 0, 0.117790}}, {1, {0.05, 0.755453, -0.471161}}, {1, {0, -0.80, -0.45}}});
  const char* const aux = "def2-universal-jkfit";
  double g[9];
  auto untouched = [&] { return std::all_of(g, g + 9, [](double x) { return x == 7.0; }); };
  for (int ri = 0; ri < 2; ++ri) {
    Handle h{create(mol, "def2-svp", ri ? aux : nullptr)};
    REQUIRE(h.p);
    dusk_options o = tight_c(false);
    Options oc = tight();
    if (ri) o.method = "pbe", o.grid_level = 1, oc.method = "pbe", oc.grid_level = 1;
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    std::fill(g, g + 9, 7.0);
    CHECK(dusk_nuclear_gradient(h.p, 1, g, 9) == DUSK_ERR_NO_RESULT);
    REQUIRE(dusk_run(h.p, nullptr) == 0);
    CHECK(dusk_nuclear_gradient(h.p, 1, g, 8) == DUSK_ERR_BUFFER_TOO_SMALL);
    CHECK(dusk_nuclear_gradient(h.p, 1, nullptr, 9) == DUSK_ERR_BUFFER_TOO_SMALL);
    CHECK(untouched());
    SCF scf(mol, load_basis(mol, "def2-svp"), oc);
    if (ri) scf.set_aux_basis(load_basis(mol, aux));
    const Result r = scf.run();
    REQUIRE(r.converged);
    for (int gr = 1; gr >= 0; --gr) {
      REQUIRE(dusk_nuclear_gradient(h.p, gr, g, 9) == 0);
      const double dev = max_diff(g, scf.gradient(r, gr != 0).a);
      CAPTURE(ri);
      CAPTURE(gr);
      CHECK(dev < 1e-10);
    }
    CHECK(std::abs(g[1]) > 1e-3);  // a gradient, not zeros
  }
  std::fill(g, g + 9, 7.0);
  CHECK(dusk_nuclear_gradient(nullptr, 1, g, 9) == DUSK_ERR_INVALID_ARGUMENT);
  {  // a case SCF::gradient refuses: the reason comes back as the message
    Handle h{create(water(), "sto-3g")};
    REQUIRE(h.p);
    std::vector<double> V(7 * 7, 0.0);  // a one-electron term has no gradient (water/STO-3G: nbf = 7)
    V[0] = 0.01;
    REQUIRE(dusk_add_one_electron(h.p, V.data(), V.size(), 1.0) == 0);
    REQUIRE(dusk_run(h.p, nullptr) == 0);
    CHECK(dusk_nuclear_gradient(h.p, 1, g, 9) == DUSK_ERR_FAILED);
    CHECK(std::string(dusk_last_error()).find("perturbation") != std::string::npos);
  }
  {  // run stamp: a strength changed after dusk_run is refused until the next run; ROHF is refused with its reason
    Handle h{create(water(), "sto-3g")};
    REQUIRE(h.p);
    dusk_options o = tight_c(false);
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    const double field[3] = {0.0, 0.0, 0.01};
    const ptrdiff_t p = dusk_add_electric_field(h.p, field, nullptr, 0.0);
    REQUIRE(p >= 0);
    REQUIRE(dusk_run(h.p, nullptr) == 0);
    REQUIRE(dusk_set_strength(h.p, (size_t)p, 1.0) == 0);
    CHECK(dusk_nuclear_gradient(h.p, 1, g, 9) == DUSK_ERR_FAILED);
    CHECK(std::string(dusk_last_error()).find("strength changed after run") != std::string::npos);
    REQUIRE(dusk_set_strength(h.p, (size_t)p, 0.0) == 0);
    REQUIRE(dusk_run(h.p, nullptr) == 0);
    double g0[9];
    CHECK(dusk_nuclear_gradient(h.p, 1, g0, 9) == 0);
    CHECK(std::abs(g0[2]) > 1e-3);
  }
  {
    Handle h{create(methyl(), "sto-3g")};
    REQUIRE(h.p);
    dusk_options o = tight_c(true);
    o.reference = DUSK_RESTRICTED_OPEN;
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    REQUIRE(dusk_run(h.p, nullptr) >= 0);  // the ROHF refusal comes before the convergence check
    double g4[12];
    CHECK(dusk_nuclear_gradient(h.p, 1, g4, 12) == DUSK_ERR_FAILED);
    CHECK(std::string(dusk_last_error()).find("ROHF") != std::string::npos);
  }
  {  // a run that did not converge
    Handle h{create(water(), "sto-3g")};
    REQUIRE(h.p);
    dusk_options o = tight_c(false);
    o.max_iterations = 1;
    REQUIRE(dusk_set_options(h.p, &o) == 0);
    REQUIRE(dusk_run(h.p, nullptr) == DUSK_NOT_CONVERGED);
    CHECK(dusk_nuclear_gradient(h.p, 1, g, 9) == DUSK_ERR_FAILED);
    CHECK(std::string(dusk_last_error()).find("converge") != std::string::npos);
  }
  CHECK(untouched());
}

TEST_CASE("capi: scratch_dir and spill are accepted, an invalid spill is rejected") {
  dusk_options d;
  REQUIRE(dusk_options_default(&d) == 0);
  CHECK(d.spill == DUSK_SPILL_AUTO);
  CHECK(d.scratch_dir == nullptr);
  Handle h{create(water(), "sto-3g")};
  REQUIRE(h.p);
  dusk_options o = d;
  o.verbosity = 0;
  o.spill = DUSK_SPILL_ALWAYS;
  o.scratch_dir = ".";
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(r.converged);
  o.spill = 3;
  CHECK(dusk_set_options(h.p, &o) < 0);
}

namespace {
double c_energy(const Molecule& mol, const char* basis, const dusk_options& o, const char* hess_aux = nullptr,
                int* status = nullptr) {
  Handle h{create(mol, basis)};
  REQUIRE(h.p);
  if (hess_aux) REQUIRE(dusk_set_hessian_aux_basis(h.p, hess_aux) == 0);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  const int st = dusk_run(h.p, &r);
  if (status) *status = st;
  return r.energy;
}
}  // namespace

TEST_CASE("capi: nl_grid_level, grid_radial_points and hessian_df reach Options") {
  dusk_options d;
  REQUIRE(dusk_options_default(&d) == 0);
  const Options cd;
  CHECK(d.nl_grid_level == cd.nl_grid_level);
  CHECK(d.grid_radial_points == cd.grid_radial_points);
  CHECK(d.hessian_df == 0);
  const auto mol = water();
  {  // VV10 grid: the C result equals the C++ one for the same level, and the two levels differ
    double e[2];
    for (int k = 0; k < 2; ++k) {
      const int nl = k ? 3 : 1;
      dusk_options o = tight_c(false);
      o.method = "vv10";
      o.grid_level = 2;
      o.nl_grid_level = nl;
      e[k] = c_energy(mol, "sto-3g", o);
      Options co = tight();
      co.method = "vv10";
      co.grid_level = 2;
      co.nl_grid_level = nl;
      CHECK(std::abs(e[k] - run(mol, "sto-3g", co).energy) < 1e-9);
    }
    CHECK(std::abs(e[0] - e[1]) > 1e-8);
  }
  {  // radial points
    dusk_options o = tight_c(false);
    o.method = "pbe";
    o.grid_level = 2;
    const double e0 = c_energy(mol, "sto-3g", o);
    o.grid_radial_points = 120;
    const double e1 = c_energy(mol, "sto-3g", o);
    Options co = tight();
    co.method = "pbe";
    co.grid_level = 2;
    co.grid_radial_points = 120;
    CHECK(std::abs(e1 - run(mol, "sto-3g", co).energy) < 1e-9);
    CHECK(std::abs(e1 - e0) > 1e-9);
  }
  {  // hessian_df: refused without its auxiliary basis, same energy with it
    dusk_options o = tight_c(false);
    o.second_order = DUSK_SECOND_ORDER_ON;
    const double e0 = c_energy(mol, "def2-svp", o);
    o.hessian_df = 1;
    int st = 0;
    c_energy(mol, "def2-svp", o, nullptr, &st);
    CHECK(st != 0);
    CHECK(std::string(dusk_last_error()).find("auxiliary basis") != std::string::npos);
    CHECK(std::abs(c_energy(mol, "def2-svp", o, "def2-universal-jkfit") - e0) < 1e-8);
    CHECK(std::abs(c_energy(mol, "def2-svp", o, "auto") - e0) < 1e-8);
  }
  {  // argument checks
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    CHECK(dusk_set_hessian_aux_basis(h.p, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(dusk_set_hessian_aux_basis(nullptr, "auto") == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(dusk_set_hessian_aux_basis(h.p, "no-such-basis") != 0);
  }
}

TEST_CASE("capi: double-hybrid result fields equal dusk::double_hybrid; an older dusk_result keeps working") {
  const auto mol = water();
  dusk_options o = tight_c(false);
  o.method = "b2plyp";
  o.grid_level = 2;
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result r;
  r.struct_size = sizeof r;
  REQUIRE(dusk_run(h.p, &r) == 0);
  Options co = tight();
  co.method = "b2plyp";
  co.grid_level = 2;
  SCF scf(mol, load_basis(mol, "sto-3g"), co);
  const Result cr = scf.run();
  const DoubleHybridResult d = double_hybrid(scf, cr);
  CHECK(r.double_hybrid == 1);
  CHECK(r.frozen_core == d.frozen_core);
  CHECK(std::abs(r.energy - d.e_total) < 1e-9);
  CHECK(std::abs(r.e_scf - d.e_scf) < 1e-9);
  CHECK(std::abs(r.e_mp2_os - d.e_mp2_os) < 1e-9);
  CHECK(std::abs(r.e_mp2_ss - d.e_mp2_ss) < 1e-9);
  CHECK(std::abs(r.e_pt2 - d.e_pt2) < 1e-9);
  CHECK(std::abs(r.e_scf + r.e_pt2 + r.e_dispersion - r.energy) < 1e-12);
  CHECK(r.e_pt2 < 0);
  // a caller with the previous dusk_result (ends at crit_density_max) gets the energy and nothing is written beyond
  dusk_result old;
  std::memset(&old, 0x5A, sizeof old);
  old.struct_size = offsetof(dusk_result, double_hybrid);
  REQUIRE(dusk_run(h.p, &old) == 0);
  CHECK(std::abs(old.energy - d.e_total) < 1e-9);
  unsigned char tail[sizeof old - offsetof(dusk_result, double_hybrid)];
  std::memset(tail, 0x5A, sizeof tail);
  CHECK(std::memcmp(reinterpret_cast<const unsigned char*>(&old) + offsetof(dusk_result, double_hybrid), tail, sizeof tail) == 0);
  // a plain method: no MP2 part, e_scf = energy
  dusk_options p = tight_c(false);
  Handle g{create(mol, "sto-3g")};
  REQUIRE(dusk_set_options(g.p, &p) == 0);
  dusk_result q;
  q.struct_size = sizeof q;
  REQUIRE(dusk_run(g.p, &q) == 0);
  CHECK(q.double_hybrid == 0);
  CHECK(q.e_scf == q.energy);
  CHECK(q.e_pt2 == 0);
}

namespace {
// a C run of a fresh handle; the result (struct_size set) and the status
int c_run(dusk_scf* h, const dusk_options& o, dusk_result& r) {
  REQUIRE(dusk_set_options(h, &o) == 0);
  r.struct_size = sizeof r;
  return dusk_run(h, &r);
}
std::vector<double> xyz_of(const Molecule& m) {
  std::vector<double> x;
  for (const auto& a : m.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
  return x;
}
}  // namespace

TEST_CASE("capi: relativity, solvent, COSX and ri_mixed_precision reach Options; e_solvent") {
  dusk_options d;
  REQUIRE(dusk_options_default(&d) == 0);
  const Options cd;
  CHECK(d.relativity == DUSK_RELATIVITY_NONE);
  CHECK(d.light_speed == cd.light_speed);
  CHECK(d.solvent_model == DUSK_SOLVENT_CPCM);
  CHECK(d.solvent_name == nullptr);
  CHECK(d.solvent_eps == cd.solvent.eps);
  CHECK(d.solvent_lebedev_points == cd.solvent.lebedev_points);
  CHECK(d.solvent_radii_scale == cd.solvent.radii_scale);
  CHECK(d.solvent_probe_radius == cd.solvent.probe_radius);
  CHECK(d.cosx_grid_level == cd.cosx_grid_level);
  CHECK(d.cosx_overlap_fit == 1);
  CHECK(d.ri_mixed_precision == 0);
  CHECK(DUSK_JK_COSX == static_cast<int>(JKMethod::COSX));

  {  // HI, sfX2C-1e with a speed of light away from the default (both fields must arrive), basis file of test_x2c
    const std::string gbs = std::string(DUSK_TEST_DIR) + "/ref/dzp-dkh.gbs";
    const Molecule mol = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/hi.xyz");
    Handle h{create(mol, gbs.c_str())};
    REQUIRE(h.p);
    dusk_options o = tight_c(false);
    o.relativity = DUSK_RELATIVITY_X2C;
    o.light_speed = 150.0;
    dusk_result r;
    REQUIRE(c_run(h.p, o, r) == 0);
    Options co = tight();
    co.relativity = Relativity::X2C;
    co.light_speed = 150.0;
    SCF scf(mol, load_basis(mol, gbs), co);
    const Result cr = scf.run();
    CHECK(std::abs(r.energy - cr.energy) <= 1e-10);
    CHECK(r.e_solvent == 0);
  }
  const auto mol = water();
  {  // PCM: a named solvent with every surface option set, and a bare dielectric constant
    for (int k = 0; k < 2; ++k) {
      CAPTURE(k);
      dusk_options o = tight_c(false);
      Options co = tight();
      if (k == 0) {
        o.solvent_name = "water", o.solvent_model = DUSK_SOLVENT_IEFPCM, o.solvent_lebedev_points = 110;
        o.solvent_radii_scale = 1.1, o.solvent_probe_radius = 0.1;
        co.solvent.name = "water", co.solvent.model = SolventModel::IEFPCM, co.solvent.lebedev_points = 110;
        co.solvent.radii_scale = 1.1, co.solvent.probe_radius = 0.1;
      } else {
        o.solvent_eps = 35.7, o.solvent_model = DUSK_SOLVENT_COSMO;
        co.solvent.eps = 35.7, co.solvent.model = SolventModel::COSMO;
      }
      Handle h{create(mol, "sto-3g")};
      REQUIRE(h.p);
      dusk_result r;
      REQUIRE(c_run(h.p, o, r) == 0);
      const Result cr = run(mol, "sto-3g", co);
      CHECK(std::abs(r.energy - cr.energy) <= 1e-10);
      CHECK(std::abs(r.e_solvent - cr.components.at("solvent")) <= 1e-10);
      CHECK(r.e_solvent < -1e-4);
    }
  }
  {  // COSX on a grid other than the default, without the overlap fit
    dusk_options o = tight_c(false);
    o.jk = DUSK_JK_COSX, o.cosx_grid_level = 2, o.cosx_overlap_fit = 0;
    Handle h{create(mol, "def2-svp")};
    REQUIRE(h.p);
    dusk_result r;
    REQUIRE(c_run(h.p, o, r) == 0);
    Options co = tight();
    co.jk = JKMethod::COSX, co.cosx_grid_level = 2, co.cosx_overlap_fit = false;
    const Result cr = run(mol, "def2-svp", co);
    CHECK(std::abs(r.energy - cr.energy) <= 1e-10);
    CHECK(std::abs(r.energy - run(mol, "def2-svp", tight()).energy) > 1e-7);  // not the exact-exchange energy
  }
  {  // RI with mixed-precision K
    dusk_options o = tight_c(false);
    o.jk = DUSK_JK_RI, o.ri_mixed_precision = 1;
    Handle h{create(mol, "def2-svp", "def2-universal-jkfit")};
    REQUIRE(h.p);
    dusk_result r;
    REQUIRE(c_run(h.p, o, r) == 0);
    Options co = tight();
    co.jk = JKMethod::RI, co.ri_mixed_precision = true;
    SCF scf(mol, load_basis(mol, "def2-svp"), co);
    scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result cr = scf.run();
    CHECK(r.iterations == cr.iterations);
    CHECK(std::abs(r.energy - cr.energy) <= 1e-10);
  }
  {  // every new value out of range is refused and leaves the options as they were
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    const dusk_options good = tight_c(false);
    REQUIRE(dusk_set_options(h.p, &good) == 0);
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    const auto refused = [&](auto&& set, const char* field) {
      dusk_options o = good;
      set(o);
      CAPTURE(field);
      CHECK(dusk_set_options(h.p, &o) == DUSK_ERR_INVALID_ARGUMENT);
      CHECK(std::string(dusk_last_error()).find(field) != std::string::npos);
    };
    refused([](dusk_options& o) { o.jk = 5; }, "jk");
    refused([](dusk_options& o) { o.relativity = 2; }, "relativity");
    refused([](dusk_options& o) { o.relativity = -1; }, "relativity");
    refused([](dusk_options& o) { o.light_speed = 0; }, "light_speed");
    refused([&](dusk_options& o) { o.light_speed = inf; }, "light_speed");
    refused([](dusk_options& o) { o.solvent_model = 3; }, "solvent_model");
    refused([](dusk_options& o) { o.solvent_eps = 0.5; }, "solvent_eps");
    refused([&](dusk_options& o) { o.solvent_eps = nan; }, "solvent_eps");
    refused([](dusk_options& o) { o.solvent_lebedev_points = 100; }, "solvent_lebedev_points");
    refused([](dusk_options& o) { o.solvent_radii_scale = 0; }, "solvent_radii_scale");
    refused([](dusk_options& o) { o.solvent_probe_radius = -0.1; }, "solvent_probe_radius");
    refused([](dusk_options& o) { o.solvent_name = "no-such-solvent"; }, "unknown solvent");
    refused([](dusk_options& o) { o.cosx_grid_level = 0; }, "cosx_grid_level");
    refused([](dusk_options& o) { o.cosx_grid_level = 6; }, "cosx_grid_level");
    dusk_result r;
    r.struct_size = sizeof r;
    REQUIRE(dusk_run(h.p, &r) == 0);
    CHECK(std::abs(r.energy - run(mol, "sto-3g", tight()).energy) <= 1e-10);  // no solvent, no X2C arrived
    CHECK(r.e_solvent == 0);
    dusk_options o = good;  // an infinite dielectric constant (conductor) is valid
    o.solvent_eps = inf;
    CHECK(dusk_set_options(h.p, &o) == 0);
  }
}

TEST_CASE("capi: grid_pruning reaches Options and dusk_frequencies") {
  dusk_options d;
  REQUIRE(dusk_options_default(&d) == 0);
  CHECK(d.grid_pruning == DUSK_GRID_PRUNING_ON);
  CHECK(DUSK_GRID_PRUNING_ON == static_cast<int>(GridPruning::On));
  CHECK(DUSK_GRID_PRUNING_OFF == static_cast<int>(GridPruning::Off));
  CHECK(DUSK_GRID_PRUNING_CORE == static_cast<int>(GridPruning::Core));
  const auto mol = water();
  dusk_options o = tight_c(false);
  o.method = "pbe";
  Options co = tight();
  co.method = "pbe";
  const Options tight_pbe = co;  // grid_pruning not set
  {  // the energy of each setting equals the C++ one; OFF and CORE are other grids than the default ON
    double e[3];
    for (int p : {DUSK_GRID_PRUNING_ON, DUSK_GRID_PRUNING_OFF, DUSK_GRID_PRUNING_CORE}) {
      CAPTURE(p);
      Handle h{create(mol, "sto-3g")};
      REQUIRE(h.p);
      o.grid_pruning = p;
      dusk_result r;
      REQUIRE(c_run(h.p, o, r) == 0);
      co.grid_pruning = static_cast<GridPruning>(p);
      CHECK(r.energy == run(mol, "sto-3g", co).energy);
      e[p] = r.energy;
    }
    CHECK(e[DUSK_GRID_PRUNING_ON] == run(mol, "sto-3g", tight_pbe).energy);
    CHECK(std::abs(e[DUSK_GRID_PRUNING_OFF] - e[DUSK_GRID_PRUNING_ON]) > 1e-9);
    CHECK(e[DUSK_GRID_PRUNING_CORE] != e[DUSK_GRID_PRUNING_ON]);
  }
  {  // dusk_frequencies builds its SCFs with the handle's grid_pruning: hessian_fd's Hessian with the same option
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    std::vector<double> H[2];
    for (int k = 0; k < 2; ++k) {
      o.grid_pruning = k == 0 ? DUSK_GRID_PRUNING_ON : DUSK_GRID_PRUNING_CORE;
      REQUIRE(dusk_set_options(h.p, &o) == 0);
      H[k].assign(81, 0.0);
      REQUIRE(dusk_frequencies(h.p, nullptr, nullptr, nullptr, 0, H[k].data(), H[k].size()) == 0);
      co.grid_pruning = k == 0 ? GridPruning::On : GridPruning::Core;
      CHECK(max_diff(H[k].data(), hessian_fd(mol, "sto-3g", co).hessian.a) <= 1e-10);
    }
    CHECK(max_diff(H[0].data(), H[1]) > 1e-10);  // the two grids
  }
  {  // out of range: refused, the live options unchanged
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    for (int bad : {-1, 3}) {
      o.grid_pruning = bad;
      CHECK(dusk_set_options(h.p, &o) == DUSK_ERR_INVALID_ARGUMENT);
      CHECK(std::string(dusk_last_error()).find("grid_pruning") != std::string::npos);
    }
  }
  {  // a dusk_options that ends before grid_pruning keeps ON (the tail, -1 if it were read, would be refused)
    dusk_options t = tight_c(false);
    std::memset(reinterpret_cast<char*>(&t) + offsetof(dusk_options, grid_pruning), 0xFF,
                sizeof t - offsetof(dusk_options, grid_pruning));
    t.struct_size = offsetof(dusk_options, grid_pruning);
    Handle h{create(mol, "sto-3g")};
    REQUIRE(h.p);
    CHECK(dusk_set_options(h.p, &t) == 0);
  }
}

TEST_CASE("capi: a dusk_options of the previous size keeps the new defaults") {
  // the appended fields start where the previous version ended (its last field reserved4), and the previous
  // dusk_result ended at e_dispersion: no earlier field has moved
  static_assert(offsetof(dusk_options, relativity) == offsetof(dusk_options, reserved4) + sizeof(int));
  static_assert(offsetof(dusk_result, e_solvent) == offsetof(dusk_result, e_dispersion) + sizeof(double));
  static_assert(offsetof(dusk_options, grid_pruning) == offsetof(dusk_options, ri_mixed_precision) + sizeof(int));
  static_assert(sizeof(dusk_options) == offsetof(dusk_options, reserved5) + sizeof(int));  // no tail padding
  static_assert(offsetof(dusk_result, hessian_eigenvalue_converged) == offsetof(dusk_result, e_solvent) + sizeof(double));
  // symmetry_order, symmetry_broken appended (2026-12-30) after the int + padding of the previous version
  static_assert(offsetof(dusk_result, symmetry_order) == offsetof(dusk_result, hessian_eigenvalue_converged) + sizeof(double));
  static_assert(sizeof(dusk_result) == offsetof(dusk_result, symmetry_broken) + sizeof(int));  // no tail padding
  const std::size_t prev = offsetof(dusk_options, relativity);
  const auto mol = water();
  // previous-size options: the head set, the new tail garbage (relativity -1 would be refused if it were read)
  const dusk_options t = tight_c(false);
  dusk_options o;
  std::memset(&o, 0xFF, sizeof o);
  std::memcpy(&o, &t, prev);
  o.struct_size = prev;
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  // a previous-size result: e_solvent not written, struct_size kept, so the same struct can be passed again
  dusk_result r;
  std::memset(&r, 0x5A, sizeof r);
  r.struct_size = offsetof(dusk_result, e_solvent);
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(r.struct_size == offsetof(dusk_result, e_solvent));
  CHECK(std::abs(r.energy - run(mol, "sto-3g", tight()).energy) <= 1e-10);
  unsigned char tail[sizeof(double)];
  std::memset(tail, 0x5A, sizeof tail);
  CHECK(std::memcmp(&r.e_solvent, tail, sizeof tail) == 0);
  REQUIRE(dusk_run(h.p, &r) == 0);
  CHECK(std::memcmp(&r.e_solvent, tail, sizeof tail) == 0);
  // a result of the size before hessian_eigenvalue_converged: that int is neither written nor overrun
  {
    std::vector<unsigned char> buf(sizeof(dusk_result) + 16, 0x5A);
    dusk_result* q = reinterpret_cast<dusk_result*>(buf.data());
    q->struct_size = offsetof(dusk_result, hessian_eigenvalue_converged);
    REQUIRE(dusk_run(h.p, q) == 0);
    for (std::size_t i = offsetof(dusk_result, hessian_eigenvalue_converged); i < buf.size(); ++i) CHECK(buf[i] == 0x5A);
    CHECK(std::abs(q->e_solvent) < 1);
  }
  // the same for the option and result structs of dusk_optimize / dusk_frequencies: their struct_size is honoured
  dusk_opt_options oo;
  REQUIRE(dusk_opt_options_default(&oo) == 0);
  const dusk::OptOptions coo;
  CHECK(oo.struct_size == sizeof oo);
  CHECK(oo.conv_gmax == coo.convergence.gmax);
  CHECK(oo.max_steps == coo.max_steps);
  CHECK(oo.trust == coo.trust);
  CHECK(oo.grid_response == 1);
  dusk_freq_options fo;
  REQUIRE(dusk_freq_options_default(&fo) == 0);
  CHECK(fo.step == dusk::HessianOptions{}.step);
  CHECK(fo.temperature == 298.15);
  CHECK(fo.pressure == 101325.0);
  CHECK(fo.symmetry_number == 0);  // detected (until 2026-12-19: 1)
  CHECK(fo.qrrho == 0);
  CHECK(fo.qrrho_freq0 == 100.0);
  CHECK(fo.qrrho_bav == 1e-44);
  CHECK(fo.symmetry_tolerance == dusk::kSymmetryTolerance);
}

TEST_CASE("capi: dusk_optimize and dusk_frequencies equal the C++ results (water HF/STO-3G)") {
  const auto mol = water();
  const dusk_options o = tight_c(false);
  // optimisation from the handle's geometry: the C++ dusk::optimize with the same options
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_opt_result r;
  r.struct_size = sizeof r;
  std::vector<double> x(9);
  REQUIRE(dusk_optimize(h.p, nullptr, &r, x.data(), x.size()) == 0);
  const OptResult cr = dusk::optimize(mol, "sto-3g", tight());
  REQUIRE(cr.converged);
  CHECK(r.converged == 1);
  CHECK(r.steps == cr.evaluations);
  CHECK(r.steps > 2);
  CHECK(std::abs(r.energy - cr.energy) <= 1e-10);
  CHECK(max_diff(x.data(), xyz_of(cr.molecule)) <= 1e-10);
  CHECK(r.gmax <= OptConvergence{}.gmax);
  CHECK(r.grms <= r.gmax);
  int its = 0;
  for (const auto& st : cr.trajectory) its += st.scf_iterations;
  CHECK(r.scf_iterations == its);
  // the handle is unchanged: still at the start geometry, no result
  CHECK(dusk_get_dims(h.p, nullptr, nullptr, nullptr, nullptr) == 0);
  CHECK(dusk_nuclear_gradient(h.p, 1, x.data(), 0) == DUSK_ERR_NO_RESULT);

  // a basis given as shells moves with its atoms: the same optimisation, Cartesian coordinates, max_steps reached
  {
    std::vector<int> Z = {8, 1, 1};
    const std::vector<double> x0 = xyz_of(mol);
    const FlatShells orb = flat(mol, "sto-3g");
    const dusk_shells ob = orb.view();
    Handle s{dusk_create_shells(3, Z.data(), x0.data(), 0, 1, &ob, nullptr)};
    Handle n{create(mol, "sto-3g")};
    REQUIRE(s.p);
    REQUIRE(dusk_set_options(s.p, &o) == 0);
    REQUIRE(dusk_set_options(n.p, &o) == 0);
    dusk_opt_options oo;
    REQUIRE(dusk_opt_options_default(&oo) == 0);
    oo.coordinates = DUSK_OPT_CARTESIAN, oo.max_steps = 3;
    std::vector<double> xs(9), xn(9);
    dusk_opt_result rs, rn;
    rs.struct_size = rn.struct_size = sizeof rs;
    CHECK(dusk_optimize(s.p, &oo, &rs, xs.data(), 9) == DUSK_NOT_CONVERGED);
    CHECK(dusk_optimize(n.p, &oo, &rn, xn.data(), 9) == DUSK_NOT_CONVERGED);
    CHECK(rs.converged == 0);
    CHECK(rs.steps == 3);
    CHECK(rs.energy == rn.energy);
    CHECK(max_diff(xs.data(), xn) == 0);
    dusk::OptOptions coo;
    coo.coordinates = OptCoordinates::Cartesian, coo.max_steps = 3;
    const OptResult cc = dusk::optimize(mol, "sto-3g", tight(), coo);
    CHECK(std::abs(rn.energy - cc.energy) <= 1e-10);
    CHECK(max_diff(xn.data(), xyz_of(cc.molecule)) <= 1e-10);
  }

  // frequencies at the minimum: dusk::hessian_fd + frequencies + thermo with the same options
  {
    Molecule m = cr.molecule;
    Handle f{create(m, "sto-3g")};
    REQUIRE(f.p);
    dusk_options fo = o;
    fo.conv_commutator = 1e-9;
    REQUIRE(dusk_set_options(f.p, &fo) == 0);
    dusk_freq_options q;
    REQUIRE(dusk_freq_options_default(&q) == 0);
    q.symmetry_number = 2, q.temperature = 350.0, q.pressure = 2e5;
    dusk_freq_result fr;
    fr.struct_size = sizeof fr;
    std::vector<double> freq(9, -1.0), H(81);
    REQUIRE(dusk_frequencies(f.p, &q, &fr, freq.data(), freq.size(), H.data(), H.size()) == 0);
    Options co = tight();
    co.convergence.commutator = 1e-9;
    const HessianResult ch = hessian_fd(m, "sto-3g", co);
    const Frequencies cf = frequencies(ch.molecule, ch.hessian);
    const Thermo ct = thermo(ch.molecule, cf, ch.energy, 350.0, 2e5, 2);
    CHECK(std::abs(fr.energy - ch.energy) <= 1e-10);
    CHECK(max_diff(H.data(), ch.hessian.a) <= 1e-10);
    REQUIRE(fr.nvib == 3);
    REQUIRE(cf.frequencies.size() == 3);
    CHECK(max_diff(freq.data(), cf.frequencies) <= 1e-10);
    CHECK(freq[3] == -1.0);  // only nvib written
    CHECK(fr.imaginary == 0);
    CHECK(fr.linear == 0);
    CHECK(fr.evaluations == 19);
    CHECK(fr.asymmetry == ch.asymmetry);
    const double ours[] = {fr.zpe, fr.e_trans, fr.e_rot, fr.e_vib, fr.s_elec, fr.s_trans, fr.s_rot, fr.s_vib, fr.cv,
                           fr.u, fr.h, fr.s, fr.g, fr.rotational_constants[0], fr.rotational_constants[1],
                           fr.rotational_constants[2]};
    const double theirs[] = {ct.zpe, ct.e_trans, ct.e_rot, ct.e_vib, ct.s_elec, ct.s_trans, ct.s_rot, ct.s_vib, ct.cv,
                             ct.u, ct.h, ct.s, ct.g, ct.rotational_constants[0], ct.rotational_constants[1],
                             ct.rotational_constants[2]};
    for (int k = 0; k < 16; ++k) {
      CAPTURE(k);
      CHECK(std::abs(ours[k] - theirs[k]) <= 1e-10);
    }
    CHECK(fr.zpe > 0.01);
    CHECK(fr.symmetry_number == 2);
    CHECK(fr.symmetry_detected == 0);
    // the defaults detect sigma (C2v: 2); quasi-RRHO entropy and energy with the molecule's B_av
    dusk_freq_options q2;
    REQUIRE(dusk_freq_options_default(&q2) == 0);
    q2.qrrho = DUSK_QRRHO_ENTROPY | DUSK_QRRHO_ENTHALPY, q2.qrrho_bav = 0;
    dusk_freq_result fr2;
    fr2.struct_size = sizeof fr2;
    REQUIRE(dusk_frequencies(f.p, &q2, &fr2, nullptr, 0, nullptr, 0) == 0);
    ThermoOptions cto;
    cto.qrrho_entropy = cto.qrrho_enthalpy = true, cto.qrrho_bav = 0;
    const Thermo cq = thermo(ch.molecule, cf, ch.energy, cto);
    CHECK(fr2.symmetry_number == 2);
    CHECK(fr2.symmetry_detected == 1);
    CHECK(std::abs(fr2.s_vib - cq.s_vib) <= 1e-12);
    CHECK(std::abs(fr2.e_vib - cq.e_vib) <= 1e-10);
    CHECK(std::abs(fr2.g - cq.g) <= 1e-10);
    // NULL outputs and an older (shorter) result: only its head is written
    dusk_freq_result old;
    std::memset(&old, 0x5A, sizeof old);
    old.struct_size = offsetof(dusk_freq_result, asymmetry);
    q.verbosity = 0;
    REQUIRE(dusk_frequencies(f.p, &q, &old, nullptr, 0, nullptr, 0) == 0);
    CHECK(old.struct_size == offsetof(dusk_freq_result, asymmetry));
    CHECK(old.nvib == 3);
    unsigned char tail[sizeof(double)];
    std::memset(tail, 0x5A, sizeof tail);
    CHECK(std::memcmp(&old.asymmetry, tail, sizeof tail) == 0);
  }
}

TEST_CASE("capi: dusk_frequencies with method analytic equals hessian_analytic; an older struct gets finite differences") {
  static_assert(offsetof(dusk_freq_options, method) == offsetof(dusk_freq_options, reserved1) + sizeof(int));
  static_assert(offsetof(dusk_freq_result, cphf_iterations) == offsetof(dusk_freq_result, symmetry_detected) + sizeof(int));
  const auto mol = water();
  const dusk_options o = tight_c(false);
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_freq_options q;
  REQUIRE(dusk_freq_options_default(&q) == 0);
  CHECK(q.method == DUSK_FREQ_FD);
  CHECK(q.cphf_tolerance == dusk::HessianAnalyticOptions{}.cphf_tolerance);
  CHECK(q.cphf_max_iterations == dusk::HessianAnalyticOptions{}.cphf_max_iterations);
  CHECK(q.cphf_batch == 0);
  q.method = DUSK_FREQ_ANALYTIC;
  dusk_freq_result fr;
  fr.struct_size = sizeof fr;
  std::vector<double> freq(9, -1.0), H(81);
  // before a run there is nothing to differentiate
  CHECK(dusk_frequencies(h.p, &q, &fr, freq.data(), 9, H.data(), 81) == DUSK_ERR_NO_RESULT);
  dusk_result res;
  res.struct_size = sizeof res;
  REQUIRE(dusk_run(h.p, &res) == 0);
  REQUIRE(dusk_frequencies(h.p, &q, &fr, freq.data(), 9, H.data(), 81) == 0);
  Options co = tight();
  SCF scf(mol, load_basis(mol, "sto-3g"), co);
  const Result cr = scf.run();
  const HessianResult ch = hessian_analytic(scf, cr);
  const Frequencies cf = frequencies(ch.molecule, ch.hessian);
  CHECK(fr.evaluations == 1);
  CHECK(fr.cphf_iterations == ch.cphf_iterations);
  CHECK(fr.cphf_iterations > 0);
  CHECK(max_diff(H.data(), ch.hessian.a) <= 1e-10);
  CHECK(max_diff(freq.data(), cf.frequencies) <= 1e-8);
  CHECK(std::abs(fr.energy - ch.energy) <= 1e-10);
  MESSAGE("analytic Hessian, C API against C++: " << max_diff(H.data(), ch.hessian.a));
  // a looser tolerance is passed on; refused values are refused before anything runs
  dusk_freq_options bad = q;
  bad.cphf_max_iterations = 0;
  CHECK(dusk_frequencies(h.p, &bad, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  bad = q, bad.cphf_tolerance = 0;
  CHECK(dusk_frequencies(h.p, &bad, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  bad = q, bad.cphf_batch = -1;
  CHECK(dusk_frequencies(h.p, &bad, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  bad = q, bad.method = 2;
  CHECK(dusk_frequencies(h.p, &bad, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  // a caller of the previous header (no qrrho, no method fields, garbage never read): finite differences as before
  Handle g{create(mol, "sto-3g")};
  dusk_options of = o;
  of.conv_commutator = 1e-9;
  REQUIRE(g.p);
  REQUIRE(dusk_set_options(g.p, &of) == 0);
  dusk_freq_options full;
  REQUIRE(dusk_freq_options_default(&full) == 0);
  const std::size_t prev = offsetof(dusk_freq_options, method);
  std::vector<unsigned char> raw(sizeof(dusk_freq_options), 0xFF);
  std::memcpy(raw.data(), &full, prev);
  reinterpret_cast<dusk_freq_options*>(raw.data())->struct_size = prev;
  dusk_freq_result old;
  old.struct_size = offsetof(dusk_freq_result, cphf_iterations);
  std::vector<double> freq2(9), H2(81);
  REQUIRE(dusk_frequencies(g.p, reinterpret_cast<dusk_freq_options*>(raw.data()), &old, freq2.data(), 9, H2.data(), 81) == 0);
  CHECK(old.evaluations == 6 * 3 + 1);
  Options fdo = tight();
  fdo.convergence.commutator = 1e-9;
  const HessianResult fd = hessian_fd(mol, "sto-3g", fdo);
  CHECK(max_diff(H2.data(), fd.hessian.a) <= 1e-9);
  CHECK(max_diff(H2.data(), ch.hessian.a) <= 1e-3);  // and near the analytic one
}

TEST_CASE("capi: dusk_frequencies method analytic refuses what hessian_analytic refuses with an error code, not an exception") {
  const auto mol = water();
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  dusk_options o = tight_c(false);
  o.method = "vv10";  // VV10 non-local correlation: no analytic Hessian (laplacian meta-GGAs have one since AG1)
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result res;
  res.struct_size = sizeof res;
  REQUIRE(dusk_run(h.p, &res) == 0);
  dusk_freq_options q;
  REQUIRE(dusk_freq_options_default(&q) == 0);
  q.method = DUSK_FREQ_ANALYTIC;
  std::vector<double> freq(9), H(81);
  CHECK(dusk_frequencies(h.p, &q, nullptr, freq.data(), 9, H.data(), 81) == DUSK_ERR_FAILED);
  CHECK(std::string(dusk_last_error()).find("VV10") != std::string::npos);
  CHECK(std::string(dusk_last_error()).find("hessian_analytic") != std::string::npos);
  // a laplacian meta-GGA (SCAN-L) now gets its analytic Hessian through the C API: symmetric, the frequencies of hessian_analytic
  o.method = "scan-l";
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  REQUIRE(dusk_run(h.p, &res) == 0);
  REQUIRE(dusk_frequencies(h.p, &q, nullptr, freq.data(), 9, H.data(), 81) == 0);
  double asym = 0;
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j) asym = std::max(asym, std::abs(H[9 * i + j] - H[9 * j + i]));
  CHECK(asym < 1e-12);
  CHECK(freq[2] > 1000.0);  // the first nvib = 3 entries, ascending
}

TEST_CASE("capi: dusk_optimize and dusk_frequencies check their arguments and refuse what has no gradient") {
  const auto mol = water();
  Handle h{create(mol, "sto-3g")};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  std::vector<double> x(9, 7.0), fq(9, 7.0);
  CHECK(dusk_optimize(nullptr, nullptr, nullptr, x.data(), 9) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_frequencies(nullptr, nullptr, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_opt_options_default(nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_freq_options_default(nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  // buffers, checked before anything runs
  CHECK(dusk_optimize(h.p, nullptr, nullptr, x.data(), 8) == DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK(std::string(dusk_last_error()).find("need 9") != std::string::npos);
  CHECK(dusk_optimize(h.p, nullptr, nullptr, nullptr, 9) == DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK(dusk_frequencies(h.p, nullptr, nullptr, fq.data(), 8, nullptr, 0) == DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK(dusk_frequencies(h.p, nullptr, nullptr, nullptr, 0, fq.data(), 9) == DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK(std::string(dusk_last_error()).find("need 81") != std::string::npos);
  // options out of range
  dusk_opt_options good;
  REQUIRE(dusk_opt_options_default(&good) == 0);
  const auto opt_refused = [&](auto&& set) {
    dusk_opt_options oo = good;
    set(oo);
    CHECK(dusk_optimize(h.p, &oo, nullptr, x.data(), 9) == DUSK_ERR_INVALID_ARGUMENT);
  };
  opt_refused([](dusk_opt_options& oo) { oo.struct_size = 0; });
  opt_refused([](dusk_opt_options& oo) { oo.max_steps = 0; });
  opt_refused([](dusk_opt_options& oo) { oo.coordinates = 2; });
  opt_refused([](dusk_opt_options& oo) { oo.conv_gmax = -1; });
  opt_refused([](dusk_opt_options& oo) { oo.conv_energy = std::numeric_limits<double>::quiet_NaN(); });
  opt_refused([](dusk_opt_options& oo) { oo.trust = 0; });
  opt_refused([](dusk_opt_options& oo) { oo.trust_min = 2, oo.trust_max = 1; });
  dusk_freq_options fgood;
  REQUIRE(dusk_freq_options_default(&fgood) == 0);
  const auto freq_refused = [&](auto&& set) {
    dusk_freq_options q = fgood;
    set(q);
    CHECK(dusk_frequencies(h.p, &q, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  };
  freq_refused([](dusk_freq_options& q) { q.struct_size = 0; });
  freq_refused([](dusk_freq_options& q) { q.step = 0; });
  freq_refused([](dusk_freq_options& q) { q.step = std::numeric_limits<double>::infinity(); });
  freq_refused([](dusk_freq_options& q) { q.temperature = -1; });
  freq_refused([](dusk_freq_options& q) { q.pressure = std::numeric_limits<double>::quiet_NaN(); });
  freq_refused([](dusk_freq_options& q) { q.symmetry_number = -1; });  // 0 is 'detected'
  freq_refused([](dusk_freq_options& q) { q.qrrho = 4; });
  freq_refused([](dusk_freq_options& q) { q.qrrho_freq0 = 0; });
  freq_refused([](dusk_freq_options& q) { q.qrrho_bav = -1e-44; });
  freq_refused([](dusk_freq_options& q) { q.symmetry_tolerance = 0; });
  CHECK(x[0] == 7.0);  // nothing written by any refusal
  // COSX with the default overlap fit has no gradient: DUSK_ERR_FAILED with SCF::gradient's message, nothing written
  {
    dusk_options c = o;
    c.jk = DUSK_JK_COSX;
    REQUIRE(dusk_set_options(h.p, &c) == 0);
    CHECK(dusk_optimize(h.p, nullptr, nullptr, x.data(), 9) == DUSK_ERR_FAILED);
    CHECK(std::string(dusk_last_error()).size() > 0);
    CHECK(dusk_frequencies(h.p, nullptr, nullptr, fq.data(), 9, nullptr, 0) == DUSK_ERR_FAILED);
    CHECK(x[0] == 7.0);
    CHECK(fq[0] == 7.0);
  }
  // perturbations hold data of one geometry: refused
  {
    Handle p{create(mol, "sto-3g")};
    REQUIRE(dusk_set_options(p.p, &o) == 0);
    const double field[3] = {0, 0, 0.01};
    REQUIRE(dusk_add_electric_field(p.p, field, nullptr, 1.0) >= 0);
    CHECK(dusk_optimize(p.p, nullptr, nullptr, x.data(), 9) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(std::string(dusk_last_error()).find("perturbations") != std::string::npos);
    CHECK(dusk_frequencies(p.p, nullptr, nullptr, nullptr, 0, nullptr, 0) == DUSK_ERR_INVALID_ARGUMENT);
  }
}

namespace {

// dusk_options of the last published header (main 6567afa), field for field: an "old caller" compiled before the
// appends of 2026-12 (nl_grid_level ... ri_mixed_precision) that links today's library
struct OptionsV6567afa {
  size_t struct_size;
  const char* method;
  int reference, jk, guess;
  int verbosity;
  const char* guess_basis;
  double conv_energy, conv_commutator, conv_gradient, conv_density_rms, conv_density_max;
  int max_iterations;
  int diis_size;
  int adiis;
  double adiis_threshold;
  double damping;
  double level_shift;
  int second_order;
  int incremental_fock;
  int full_rebuild_every;
  double integral_threshold;
  double linear_dependence;
  int grid_level;
  double memory_mb;
  int threads;
  const char* eri_file;
  int warm_start_second_order;
  int reserved0;
  int stability_check, confirm_convergence, soscf;
  double soscf_start, second_order_start;
  int rescues;
  double level_shift_off, damping_off, broken_symmetry;
  int check_hessian;
  double full_rebuild_drop;
  int conv_gradient_norm, conv_commutator_ao;
  int damping_eases;
  int reserved1;
  int ri_single_precision;
  int reserved2;
  const char* scratch_dir;
  int spill;
};

// dusk_freq_options as first added (101b2a7), before the qrrho fields were appended
struct FreqOptionsV1 {
  size_t struct_size;
  double step, temperature, pressure;
  int symmetry_number, grid_response, verbosity, reserved0;
};

constexpr unsigned char kGuard = 0xA5;

// the caller's struct followed by guard bytes the library must not touch
template <class T>
struct Guarded {
  T s;
  unsigned char guard[64];
  Guarded() { std::memset(static_cast<void*>(this), kGuard, sizeof *this); }
  bool intact() const {
    return std::all_of(std::begin(guard), std::end(guard), [](unsigned char b) { return b == kGuard; });
  }
};

bool all_guard(const void* p, size_t from, size_t to) {
  const auto* b = static_cast<const unsigned char*>(p);
  return std::all_of(b + from, b + to, [](unsigned char c) { return c == kGuard; });
}

// a heap block of exactly sizeof(T), filled with kGuard: under ASan any access past it is reported
template <class T>
std::unique_ptr<T, void (*)(void*)> exact_block() {
  std::unique_ptr<T, void (*)(void*)> p(static_cast<T*>(std::malloc(sizeof(T))), std::free);
  REQUIRE(p);
  std::memset(static_cast<void*>(p.get()), kGuard, sizeof(T));
  return p;
}

}  // namespace

TEST_CASE("capi: dusk_options_default never writes past an older caller's struct (guard bytes)") {
  static_assert(offsetof(OptionsV6567afa, warm_start_second_order) == offsetof(dusk_options, warm_start_second_order));
  static_assert(offsetof(OptionsV6567afa, scratch_dir) == offsetof(dusk_options, scratch_dir));
  static_assert(offsetof(OptionsV6567afa, spill) == offsetof(dusk_options, spill));
  static_assert(sizeof(OptionsV6567afa) < sizeof(dusk_options));
  static_assert(sizeof(void*) != 8 || sizeof(OptionsV6567afa) == offsetof(dusk_options, nl_grid_level));
  const dusk::Options d;
  const auto defaults = [&](const OptionsV6567afa& o) {
    CHECK(o.struct_size == sizeof(OptionsV6567afa));
    REQUIRE(o.method);
    CHECK(std::string(o.method) == "hf");
    CHECK(o.jk == DUSK_JK_AUTO);
    CHECK(o.guess == DUSK_GUESS_SAD);
    CHECK(o.conv_energy == d.convergence.energy);
    CHECK(o.max_iterations == d.max_iterations);
    CHECK(o.memory_mb == d.memory_mb);
    CHECK(o.warm_start_second_order == (d.warm_start_second_order ? 1 : 0));
    CHECK(o.full_rebuild_drop == d.full_rebuild_drop);
    CHECK(o.scratch_dir == nullptr);
    CHECK(o.spill == static_cast<int>(d.spill));
  };
  // the exported symbol an old binary calls (it passes no size): exactly the 6567afa struct
  {
    Guarded<OptionsV6567afa> g;
    REQUIRE((dusk_options_default)(reinterpret_cast<dusk_options*>(&g.s)) == 0);
    defaults(g.s);
    CHECK(g.intact());
  }
  // the sized call with the old size: the same
  {
    Guarded<OptionsV6567afa> g;
    REQUIRE(dusk_options_init(reinterpret_cast<dusk_options*>(&g.s), sizeof g.s) == 0);
    defaults(g.s);
    CHECK(g.intact());
  }
  // a heap block of exactly the old size: filled, then read by dusk_set_options (ASan: nothing beyond it is touched)
  Handle h{create(water(), "sto-3g")};
  REQUIRE(h.p);
  {
    auto p = exact_block<OptionsV6567afa>();
    REQUIRE((dusk_options_default)(reinterpret_cast<dusk_options*>(p.get())) == 0);
    defaults(*p);
    p->conv_energy = 1e-9;
    CHECK(dusk_set_options(h.p, reinterpret_cast<const dusk_options*>(p.get())) == 0);
  }
  // a part of a field-wise struct: only struct_size bytes are written
  {
    Guarded<dusk_options> g;
    const size_t n = offsetof(dusk_options, guess_basis);
    REQUIRE(dusk_options_init(&g.s, n) == 0);
    CHECK(g.s.struct_size == n);
    CHECK(g.s.verbosity == d.verbosity);
    CHECK(all_guard(&g.s, n, sizeof g.s));
    CHECK(g.intact());
  }
  // a caller newer than the library (larger struct): the library's part is written, the rest left alone, struct_size kept
  {
    Guarded<dusk_options> g;
    REQUIRE(dusk_options_init(&g.s, sizeof g.s + 16) == 0);
    CHECK(g.s.struct_size == sizeof g.s + 16);
    CHECK(g.s.ri_mixed_precision == (d.ri_mixed_precision ? 1 : 0));
    CHECK(g.intact());
  }
  // refused: no struct_size room, NULL; nothing written
  {
    Guarded<dusk_options> g;
    CHECK(dusk_options_init(&g.s, sizeof(size_t) - 1) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(dusk_options_init(&g.s, 2 * sizeof(size_t) - 1) == DUSK_ERR_INVALID_ARGUMENT);
    {  // a reader refuses a struct_size below the minimum too (nothing beyond it is read as a member)
      dusk_options small;
      REQUIRE(dusk_options_init(&small, 2 * sizeof(size_t)) == 0);
      small.struct_size = 2 * sizeof(size_t) - 1;
      CHECK(dusk_set_options(h.p, &small) == DUSK_ERR_INVALID_ARGUMENT);
    }
    CHECK(dusk_options_init(&g.s, 0) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(all_guard(&g.s, 0, sizeof g.s));
    CHECK(dusk_options_init(nullptr, sizeof g.s) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(dusk_options_default(nullptr) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK((dusk_options_default)(nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  }
  // the header macro: the whole struct of this header
  {
    Guarded<dusk_options> g;
    REQUIRE(dusk_options_default(&g.s) == 0);
    CHECK(g.s.struct_size == sizeof(dusk_options));
    CHECK(g.s.light_speed == d.light_speed);
    CHECK(g.s.cosx_grid_level == d.cosx_grid_level);
    CHECK(g.s.solvent_name == nullptr);
    CHECK(g.intact());
    CHECK(dusk_set_options(h.p, &g.s) == 0);
  }
}

TEST_CASE("capi: dusk_opt_options_default and dusk_freq_options_default never write past an older caller's struct") {
  static_assert(offsetof(FreqOptionsV1, verbosity) == offsetof(dusk_freq_options, verbosity));
  static_assert(sizeof(FreqOptionsV1) == offsetof(dusk_freq_options, qrrho_freq0));
  static_assert(sizeof(dusk_opt_options) == offsetof(dusk_opt_options, verbosity) + sizeof(int));  // not grown yet
  const dusk::HessianOptions hd;
  const dusk::OptOptions od;
  Handle h{create(water(), "sto-3g")};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  std::vector<double> buf(9, 0.0);
  // freq: the exported symbol writes the first layout (no qrrho fields), the sized call the size asked for
  for (int sized = 0; sized < 2; ++sized) {
    Guarded<FreqOptionsV1> g;
    auto* out = reinterpret_cast<dusk_freq_options*>(&g.s);
    REQUIRE((sized ? dusk_freq_options_init(out, sizeof g.s) : (dusk_freq_options_default)(out)) == 0);
    CHECK(g.s.struct_size == sizeof(FreqOptionsV1));
    CHECK(g.s.step == hd.step);
    CHECK(g.s.temperature == 298.15);
    CHECK(g.s.symmetry_number == 0);
    CHECK(g.s.grid_response == 1);
    CHECK(g.intact());
  }
  {
    // read back by dusk_frequencies from an exact-size heap block (stops at the too-small buffer, after the options)
    auto p = exact_block<FreqOptionsV1>();
    REQUIRE((dusk_freq_options_default)(reinterpret_cast<dusk_freq_options*>(p.get())) == 0);
    CHECK(dusk_frequencies(h.p, reinterpret_cast<const dusk_freq_options*>(p.get()), nullptr, buf.data(), 8, nullptr, 0) ==
          DUSK_ERR_BUFFER_TOO_SMALL);
  }
  // opt: the exported symbol writes the whole (first) struct; a smaller struct_size is honoured
  {
    Guarded<dusk_opt_options> g;
    REQUIRE((dusk_opt_options_default)(&g.s) == 0);
    CHECK(g.s.struct_size == sizeof(dusk_opt_options));
    CHECK(g.s.verbosity == od.verbosity);
    CHECK(g.intact());
  }
  struct OptHead {  // dusk_opt_options up to the trust radii
    size_t struct_size;
    double conv_energy, conv_grms, conv_gmax, conv_drms, conv_dmax;
    int coordinates, max_steps;
  };
  static_assert(sizeof(OptHead) == offsetof(dusk_opt_options, trust));
  {
    Guarded<OptHead> g;
    REQUIRE(dusk_opt_options_init(reinterpret_cast<dusk_opt_options*>(&g.s), sizeof g.s) == 0);
    CHECK(g.s.struct_size == sizeof(OptHead));
    CHECK(g.s.max_steps == od.max_steps);
    CHECK(g.s.conv_gmax == od.convergence.gmax);
    CHECK(g.intact());
    auto p = exact_block<OptHead>();
    std::memcpy(static_cast<void*>(p.get()), &g.s, sizeof g.s);
    CHECK(dusk_optimize(h.p, reinterpret_cast<const dusk_opt_options*>(p.get()), nullptr, buf.data(), 8) ==
          DUSK_ERR_BUFFER_TOO_SMALL);
  }
  // refused like dusk_options_init
  CHECK(dusk_opt_options_init(nullptr, sizeof(dusk_opt_options)) == DUSK_ERR_INVALID_ARGUMENT);
  CHECK(dusk_freq_options_init(nullptr, sizeof(dusk_freq_options)) == DUSK_ERR_INVALID_ARGUMENT);
  {
    Guarded<dusk_freq_options> g;
    CHECK(dusk_freq_options_init(&g.s, 4) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(all_guard(&g.s, 0, sizeof g.s));
    REQUIRE(dusk_freq_options_default(&g.s) == 0);  // the macro: the whole struct of this header
    CHECK(g.s.struct_size == sizeof(dusk_freq_options));
    CHECK(g.s.qrrho_freq0 == 100.0);
    CHECK(g.s.qrrho == 0);
    CHECK(g.intact());
  }
}

TEST_CASE("capi: symmetry found, set and used by dusk_run; a misfit is an error") {
  Molecule w = water();
  std::vector<int> Z;
  std::vector<double> xyz;
  for (const auto& a : w.atoms) {
    Z.push_back(a.Z);
    xyz.insert(xyz.end(), a.position.begin(), a.position.end());
  }
  std::vector<double> ops(12 * 120, -7.0), x = xyz;
  std::size_t nop = 99;
  double shift = -1;
  CHECK(dusk_find_symmetry(Z.size(), Z.data(), x.data(), 1e-3, ops.data(), 12 * 4 - 1, &nop, &shift) ==
        DUSK_ERR_BUFFER_TOO_SMALL);
  CHECK((x == xyz && nop == 99 && shift == -1 && ops[0] == -7.0));
  CHECK(dusk_find_symmetry(Z.size(), Z.data(), x.data(), 0.0, ops.data(), ops.size(), &nop, &shift) ==
        DUSK_ERR_INVALID_ARGUMENT);
  REQUIRE(dusk_find_symmetry(Z.size(), Z.data(), x.data(), 1e-3, ops.data(), ops.size(), &nop, &shift) == 0);
  REQUIRE(nop == 4);
  Handle h{dusk_create(Z.size(), Z.data(), x.data(), 0, 1, "def2-svp", nullptr)};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result plain{}, sym{};
  plain.struct_size = sym.struct_size = sizeof(dusk_result);
  REQUIRE(dusk_run(h.p, &plain) == 0);
  CHECK(plain.symmetry_order == 1);
  REQUIRE(dusk_set_symmetry(h.p, nop, ops.data()) == 0);
  REQUIRE(dusk_run(h.p, &sym) == 0);
  CHECK(sym.symmetry_order == 4);
  CHECK(sym.symmetry_broken == 0);
  CHECK(std::abs(sym.energy - plain.energy) < 1e-9);

  std::vector<double> wrong(ops.begin(), ops.begin() + 24);  // identity and a shifted identity
  std::copy(ops.begin(), ops.begin() + 12, wrong.begin() + 12);
  wrong[21] += 1.0;
  CHECK(dusk_set_symmetry(h.p, 2, wrong.data()) == DUSK_ERR_FAILED);
  CHECK(std::string(dusk_last_error()).find("symmetry operation") != std::string::npos);
  CHECK(dusk_set_symmetry(h.p, 2, nullptr) == DUSK_ERR_INVALID_ARGUMENT);
  REQUIRE(dusk_run(h.p, &sym) == 0);
  CHECK(sym.symmetry_order == 4);  // what it had
  REQUIRE(dusk_set_symmetry(h.p, 0, nullptr) == 0);
  REQUIRE(dusk_run(h.p, &sym) == 0);
  CHECK(sym.symmetry_order == 1);
}

TEST_CASE("capi: symmetry operations given by the caller (NH3)") {
  const double r = 1.77, z = -0.53, c = -0.5, s = std::sqrt(3.0) / 2;
  const int Z[4] = {7, 1, 1, 1};
  const double xyz[12] = {0, 0, 0.19, r, 0, z, r * c, r * s, z, r * c, -r * s, z};
  // C3v about z: the rotations by 0, 120, 240 degrees and their products with the mirror y -> -y
  std::vector<double> ops;
  for (double mirror : {1.0, -1.0})
    for (double sn : {0.0, s, -s}) {
      const double cs = sn == 0 ? 1.0 : c;
      ops.insert(ops.end(), {cs, -sn * mirror, 0, sn, cs * mirror, 0, 0, 0, 1, 0, 0, 0});
    }
  {  // coordinates rounded as in a CIF: refused as they are, accepted after dusk_symmetrise with the same operations
    double x[12], shift = -1;
    for (int i = 0; i < 12; ++i) x[i] = std::round(xyz[i] * 1e4) / 1e4;
    std::vector<double> g = ops, bad2(ops.begin(), ops.begin() + 24);
    Handle r{dusk_create(4, Z, x, 0, 1, "def2-svp", nullptr)};
    REQUIRE(r.p);
    CHECK(dusk_set_symmetry(r.p, 6, ops.data()) == DUSK_ERR_FAILED);
    const std::vector<double> x0(x, x + 12);
    CHECK(dusk_symmetrise(4, Z, x, 2, bad2.data(), &shift) == DUSK_ERR_FAILED);  // E and C3 alone: no group
    CHECK((std::equal(x0.begin(), x0.end(), x) && shift == -1));
    REQUIRE_MESSAGE(dusk_symmetrise(4, Z, x, 6, g.data(), &shift) == 0, dusk_last_error());
    CHECK((shift > 0 && shift < 2e-4));
    Handle q{dusk_create(4, Z, x, 0, 1, "def2-svp", nullptr)};
    REQUIRE(q.p);
    CHECK_MESSAGE(dusk_set_symmetry(q.p, 6, g.data()) == 0, dusk_last_error());
  }
  Handle h{dusk_create(4, Z, xyz, 0, 1, "def2-svp", nullptr)};
  REQUIRE(h.p);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(h.p, &o) == 0);
  dusk_result plain{}, sym{};
  plain.struct_size = sym.struct_size = sizeof(dusk_result);
  REQUIRE(dusk_run(h.p, &plain) == 0);
  REQUIRE_MESSAGE(dusk_set_symmetry(h.p, 6, ops.data()) == 0, dusk_last_error());
  REQUIRE(dusk_run(h.p, &sym) == 0);
  CHECK(sym.symmetry_order == 6);
  CHECK(std::abs(sym.energy - plain.energy) < 1e-9);
  MESSAGE("NH3 |dE| " << std::abs(sym.energy - plain.energy));
}
