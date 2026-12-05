#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>

#include "doctest.h"

#include <bite/basis_io.hpp>

#include "common.hpp"
#include "dusk/autoaux.hpp"
#include "dusk/dusk.h"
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
                     {&dusk_options::jk, 4, "jk"},               {&dusk_options::guess, 4, "guess"},
                     {&dusk_options::second_order, 3, "second_order"}};
  for (const Bad& b : bad) {
    dusk_options o = tight_c(false);
    o.*(b.field) = b.value;
    CAPTURE(b.what);
    CHECK(dusk_set_options(h.p, &o) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(last() == std::string("invalid ") + b.what);
  }
  {  // a double hybrid would give only its SCF part as the energy: refused
    dusk_options o = tight_c(false);
    o.method = "B2GP-PLYP";
    CHECK(dusk_set_options(h.p, &o) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(has("double hybrids: the C API has no MP2 part"));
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
  CHECK(dusk_get_matrix(g.p, (dusk_quantity)99, 0, buf.data(), 49) == DUSK_ERR_NO_RESULT);
  const dusk_options o = tight_c(false);
  REQUIRE(dusk_set_options(g.p, &o) == 0);
  REQUIRE(dusk_run(g.p, nullptr) == 0);
  for (int spin : {-1, 2}) {
    CHECK(dusk_get_matrix(g.p, DUSK_Q_D, spin, buf.data(), 49) == DUSK_ERR_INVALID_ARGUMENT);
    CHECK(has("spin must be 0 or 1"));
  }
  CHECK(dusk_get_matrix(g.p, (dusk_quantity)99, 0, buf.data(), 49) == DUSK_ERR_INVALID_ARGUMENT);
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
  const auto dir = std::filesystem::temp_directory_path();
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
