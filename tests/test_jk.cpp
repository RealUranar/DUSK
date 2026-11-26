// Coulomb/exchange back-ends: stored four-centre integrals, RI-J, AutoAux, the Auto policy.
#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "integrals/jk_builders.hpp"
#include "molscf/autoaux.hpp"

using namespace molscf;
using namespace testing_molscf;

namespace {

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}
double max_diff(const std::vector<Matrix>& A, const std::vector<Matrix>& B) {
  double m = 0;
  for (std::size_t s = 0; s < A.size(); ++s) m = std::max(m, max_diff(A[s], B[s]));
  return m;
}
bool identical(const std::vector<Matrix>& A, const std::vector<Matrix>& B) {
  for (std::size_t s = 0; s < A.size(); ++s)
    if (A[s].a.size() != B[s].a.size() || std::memcmp(A[s].a.data(), B[s].a.data(), A[s].a.size() * sizeof(double)) != 0)
      return false;
  return true;
}

Matrix random_symmetric(std::size_t n, unsigned seed) {
  std::mt19937_64 g(seed);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  Matrix M(n, n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = u(g);
  return M;
}

Options with(JKMethod m, bool uhf = false) {
  Options o = tight(uhf);
  o.jk = m;
  return o;
}

struct Built {
  std::vector<Matrix> J, K;
};
Built build(JKBuilder& b, const std::vector<Matrix>& D) {
  Built r;
  b.build(D, &r.J, &r.K);
  return r;
}

double rhf_energy(const Molecule& mol, const gtoint::Basis& basis, const gtoint::Basis* aux, JKMethod m) {
  SCF scf(mol, basis, with(m));
  if (aux) scf.set_aux_basis(*aux);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return r.energy;
}

std::string field(const std::string& obj, const std::string& key) {
  const std::size_t k = obj.find("\"" + key + "\"");
  if (k == std::string::npos) return {};
  std::size_t i = obj.find(':', k) + 1;
  while (i < obj.size() && std::isspace((unsigned char)obj[i])) ++i;
  if (obj[i] == '"') return obj.substr(i + 1, obj.find('"', i + 1) - i - 1);
  return obj.substr(i, obj.find_first_of(",}", i) - i);
}

}  // namespace

TEST_CASE("jk: stored equals direct for random and SCF densities, water and methyl, def2-SVP") {
  for (const bool is_water : {true, false}) {
    const Molecule mol = is_water ? water() : methyl();
    const gtoint::Basis basis = load_basis(mol, "def2-svp");
    const std::size_t n = basis.nbf();
    auto direct = make_jk(basis, nullptr, with(JKMethod::Direct));
    auto stored = make_jk(basis, nullptr, with(JKMethod::Stored));
    const auto* sj = dynamic_cast<StoredJK*>(stored.get());
    REQUIRE(sj != nullptr);
    MESSAGE(std::string(is_water ? "water" : "methyl"), " def2-SVP: nbf = ", n, ", StoredJK = ", sj->bytes(), " bytes");

    const std::vector<Matrix> Dr = {random_symmetric(n, 1), random_symmetric(n, 2)};
    const Built a = build(*direct, Dr), b = build(*stored, Dr);
    MESSAGE("random: max|dJ| = ", max_diff(a.J, b.J), ", max|dK| = ", max_diff(a.K, b.K));
    CHECK(max_diff(a.J, b.J) < 1e-10);
    CHECK(max_diff(a.K, b.K) < 1e-10);

    const Options o = with(JKMethod::Direct, !is_water);
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    std::vector<Matrix> Ds = {r.wfn.D[0]};
    if (!is_water) Ds.push_back(r.wfn.D[1]);
    const Built c = build(*direct, Ds), d = build(*stored, Ds);
    MESSAGE("SCF density: max|dJ| = ", max_diff(c.J, d.J), ", max|dK| = ", max_diff(c.K, d.K));
    CHECK(max_diff(c.J, d.J) < 1e-10);
    CHECK(max_diff(c.K, d.K) < 1e-10);

    SCF scf2(mol, basis, with(JKMethod::Stored, !is_water));
    const double de = scf2.run().energy - r.energy;
    MESSAGE("SCF energy stored - direct = ", de);
    CHECK(std::abs(de) < 1e-9);
  }
}

TEST_CASE("jk: stored is bit-identical for 1 and 4 threads, save/load round trip, stale files rejected") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp");
  Options o1 = with(JKMethod::Stored), o4 = o1;
  o1.threads = 1;
  o4.threads = 4;
  StoredJK s1(basis, o1), s4(basis, o4);
  const std::vector<Matrix> D = {random_symmetric(basis.nbf(), 7)};
  const Built a = build(s1, D), b = build(s4, D);
  CHECK(identical(a.J, b.J));
  CHECK(identical(a.K, b.K));

  const auto file = std::filesystem::temp_directory_path() / "molscf_test_eri.bin";
  s1.save(file);
  {
    StoredJK loaded(basis, o4, file);
    const Built c = build(loaded, D);
    CHECK(identical(a.J, c.J));
    CHECK(identical(a.K, c.K));
  }
  const gtoint::Basis other = load_basis(mol, "sto-3g");
  CHECK_THROWS_AS(StoredJK(other, o1, file), std::runtime_error);
  Molecule moved = mol;
  moved.atoms[1].position[2] += 0.01;  // same basis size, other geometry
  CHECK_THROWS_AS(StoredJK(load_basis(moved, "def2-svp"), o1, file), std::runtime_error);
  Options coarse = o1;
  coarse.integral_threshold = 1e-10;
  CHECK_THROWS_AS(StoredJK(basis, coarse, file), std::runtime_error);
  std::filesystem::resize_file(file, std::filesystem::file_size(file) - 8);
  CHECK_THROWS_AS(StoredJK(basis, o1, file), std::runtime_error);
  std::filesystem::remove(file);
}

TEST_CASE("jk: explicit Stored over the memory budget throws with the size, RI without aux throws") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp");
  Options o = with(JKMethod::Stored);
  o.memory_mb = 0.01;
  try {
    make_jk(basis, nullptr, o);
    FAIL("no exception");
  } catch (const std::runtime_error& e) {
    MESSAGE(std::string(e.what()));
    CHECK(std::string(e.what()).find("MB") != std::string::npos);
  }
  CHECK_THROWS_AS(make_jk(basis, nullptr, with(JKMethod::RI)), std::invalid_argument);
}

TEST_CASE("jk: RI-JK against exact J, K and RHF energy, water def2-SVP / def2-universal-jkfit") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const double e_exact = rhf_energy(mol, basis, nullptr, JKMethod::Direct);
  const double e_ri = rhf_energy(mol, basis, &aux, JKMethod::RI);

  SCF scf(mol, basis, with(JKMethod::Direct));
  const Result r = scf.run();
  auto direct = make_jk(basis, nullptr, with(JKMethod::Direct));
  auto ri = make_jk(basis, &aux, with(JKMethod::RI));
  const Built a = build(*direct, {r.wfn.D[0]}), b = build(*ri, {r.wfn.D[0]});
  MESSAGE("naux = ", aux.nbf(), ": max|J_RI - J| = ", max_diff(a.J, b.J), ", max|K_RI - K| = ", max_diff(a.K, b.K),
          " (RI-K)");
  MESSAGE("RHF energy: exact ", e_exact, ", RI-J ", e_ri, ", error ", e_ri - e_exact, " Eh");
  CHECK(max_diff(a.K, b.K) < 1e-3);
  CHECK(std::abs(e_ri - e_exact) < 1e-4);
  CHECK(std::abs(e_ri - e_exact) > 1e-8);  // it is a fit, not the exact J: guards against RI silently being Direct
}

TEST_CASE("jk: AutoAux for water def2-SVP against def2-universal-jkfit") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), jkfit = load_basis(mol, "def2-universal-jkfit");
  const gtoint::Basis aa = auto_aux(mol, basis);
  const double e_exact = rhf_energy(mol, basis, nullptr, JKMethod::Direct);
  const double err_jkfit = rhf_energy(mol, basis, &jkfit, JKMethod::RI) - e_exact;
  const double err_auto = rhf_energy(mol, basis, &aa, JKMethod::RI) - e_exact;
  MESSAGE("auxiliary functions: AutoAux ", aa.nbf(), " (", aa.nshell(), " shells), def2-universal-jkfit ", jkfit.nbf());
  MESSAGE("RI-JK energy error: AutoAux ", err_auto, " Eh, def2-universal-jkfit ", err_jkfit, " Eh");
  CHECK(std::abs(err_auto) < 10 * std::abs(err_jkfit));
  CHECK(std::abs(err_auto) < 1e-4);

  for (std::size_t ia = 0; ia < mol.atoms.size(); ++ia)
    for (int l = 0; l <= gtoint::max_angular_momentum; ++l) {
      std::vector<double> e;
      for (const auto& s : aa.input_shells())
        if (s.atom == static_cast<int>(ia) && s.l == l) e.push_back(s.exponents[0]);
      std::sort(e.begin(), e.end());
      for (std::size_t i = 0; i < e.size(); ++i) {
        CHECK(e[i] > 0);
        if (i) CHECK((e[i] - e[i - 1]) / e[i] > 1e-10);
      }
    }
}

TEST_CASE("jk: Auto policy picks RI with an aux basis, Stored when it fits, Direct otherwise") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::Auto);
  CHECK(resolve_jk_method(basis, true, o) == JKMethod::RI);
  CHECK(dynamic_cast<RIBuilder*>(make_jk(basis, &aux, o).get()) != nullptr);
  CHECK(resolve_jk_method(basis, false, o) == JKMethod::Stored);
  CHECK(dynamic_cast<StoredJK*>(make_jk(basis, nullptr, o).get()) != nullptr);
  o.memory_mb = 0.1;  // water def2-SVP needs more than 0.1 MB (checked below)
  CHECK(stored_jk_bytes(basis, o) > 0.1 * 1048576.0);
  CHECK(resolve_jk_method(basis, false, o) == JKMethod::Direct);
  auto d = make_jk(basis, nullptr, o);
  CHECK(dynamic_cast<StoredJK*>(d.get()) == nullptr);
  CHECK(dynamic_cast<RIBuilder*>(d.get()) == nullptr);
  // an alanine-sized basis (119 functions in def2-SVP) against the default 8000 MB budget
  MESSAGE("StoredJK for water def2-SVP: ", stored_jk_bytes(basis, o), " bytes");
}

TEST_CASE("jk: every builder is linear in the density") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf();
  const Matrix D1 = random_symmetric(n, 11), D2 = random_symmetric(n, 12);
  Matrix Dsum = D1;
  for (std::size_t i = 0; i < Dsum.a.size(); ++i) Dsum.a[i] += D2.a[i];
  for (const JKMethod m : {JKMethod::Direct, JKMethod::Stored, JKMethod::RI}) {
    auto b = make_jk(basis, &aux, with(m));
    const Built s = build(*b, {Dsum}), x = build(*b, {D1}), y = build(*b, {D2});
    double dj = 0, dk = 0;
    for (std::size_t i = 0; i < s.J[0].a.size(); ++i) {
      dj = std::max(dj, std::abs(s.J[0].a[i] - x.J[0].a[i] - y.J[0].a[i]));
      dk = std::max(dk, std::abs(s.K[0].a[i] - x.K[0].a[i] - y.K[0].a[i]));
    }
    MESSAGE("method ", static_cast<int>(m), ": linearity residual J ", dj, ", K ", dk);
    CHECK(dj < 1e-10);
    CHECK(dk < 1e-10);
  }
}


// ---- RI-K -----------------------------------------------------------------------------------------------------

namespace {

bool exactly_symmetric(const Matrix& M) {
  for (std::size_t i = 0; i < M.rows; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (M(i, j) != M(j, i)) return false;
  return true;
}

// objects of the top-level list of a reference file (nested objects skipped by brace counting)
std::vector<std::string> ref_entries(const std::string& file, std::filesystem::path& dir) {
  const char* env = std::getenv("MOLSCF_REF_DIR");
  dir = env ? std::filesystem::path(env) : std::filesystem::path(MOLSCF_TEST_DIR) / "ref";
  std::vector<std::string> out;
  std::ifstream in(dir / file);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  for (std::size_t b = text.find('{'); b != std::string::npos;) {
    std::size_t e = b;
    for (int depth = 0; e < text.size(); ++e) {
      depth += text[e] == '{' ? 1 : text[e] == '}' ? -1 : 0;
      if (depth == 0) break;
    }
    out.push_back(text.substr(b, e - b + 1));
    b = text.find('{', e + 1);
  }
  return out;
}

struct OccCase {
  Molecule mol;
  std::string basis, df, method, name;
  double energy;
  bool unrestricted;
};
OccCase occ_case(const std::string& obj, const std::filesystem::path& dir) {
  auto xyz = dir / "geom" / field(obj, "xyz");
  if (!std::filesystem::exists(xyz)) xyz += ".xyz";
  const std::string ref = field(obj, "reference");
  return {read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity"))), field(obj, "basis"),
          field(obj, "df_basis"), field(obj, "method"), field(obj, "name"), std::stod(field(obj, "energy")),
          !ref.empty() && (ref[0] == 'u' || ref[0] == 'U')};
}

Result ri_scf(const OccCase& c, Options o) {
  const gtoint::Basis basis = load_basis(c.mol, c.basis), aux = load_basis(c.mol, c.df);
  o.jk = JKMethod::RI;
  if (c.unrestricted) o.reference = Reference::Unrestricted;
  SCF scf(c.mol, basis, o);
  scf.set_aux_basis(aux);
  return scf.run();
}

double hf_vs_occ(const std::string& name, const std::string& basis_name) {
  std::filesystem::path dir;
  for (const auto& obj : ref_entries("occ_hf.json", dir)) {
    if (field(obj, "name") != name || field(obj, "basis") != basis_name || field(obj, "df_basis") != "def2-universal-jkfit") continue;
    const OccCase c = occ_case(obj, dir);
    const Result r = ri_scf(c, tight());
    REQUIRE(r.converged);
    MESSAGE(name, " ", basis_name, ": molscf RI-JK ", r.energy, ", occ ", c.energy, ", molscf - occ ", r.energy - c.energy, " Eh");
    return r.energy - c.energy;
  }
  FAIL("no occ entry for ", name, " ", basis_name);
  return 0;
}

}  // namespace

TEST_CASE("jk: RI-K against exact K, symmetry, linearity, on SCF, difference and random densities") {
  for (const bool is_water : {true, false}) {
    const Molecule mol = is_water ? water() : methyl();
    const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    const std::size_t n = basis.nbf();
    auto direct = make_jk(basis, nullptr, with(JKMethod::Direct));
    auto ri = make_jk(basis, &aux, with(JKMethod::RI));
    const auto* rb = dynamic_cast<RIBuilder*>(ri.get());
    REQUIRE(rb != nullptr);
    CHECK(rb->in_core());

    // densities of the first two SCF iterations (max_iterations = 1, 2) and the converged one
    std::vector<Matrix> Dscf;
    for (int it : {1, 2, 100}) {
      Options o = with(JKMethod::Direct, !is_water);
      o.max_iterations = it;
      SCF scf(mol, basis, o);
      Dscf.push_back(scf.run().wfn.D[0]);
    }
    Matrix Ddiff = Dscf[1];
    la::axpy(Ddiff, -1.0, Dscf[0]);
    const std::vector<std::pair<const char*, Matrix>> cases = {
        {"SCF density", Dscf[2]}, {"difference density", Ddiff}, {"random indefinite", random_symmetric(n, 5)}};
    for (const auto& [label, D] : cases) {
      const Built a = build(*direct, {D}), b = build(*ri, {D});
      MESSAGE((is_water ? "water" : "methyl"), " ", std::string(label), ": max|K_RI - K| = ", max_diff(a.K, b.K), ", max|J_RI - J| = ", max_diff(a.J, b.J),
              ", max|K| = ", la::maxabs(a.K[0]));
      CHECK(exactly_symmetric(b.K[0]));
      CHECK(exactly_symmetric(b.J[0]));
      if (std::string(label) != "random indefinite") CHECK(max_diff(a.K, b.K) < 5e-3);
    }
    // B not in core: J of the fitter route and the batched direct RI-K equal the in-core results to rounding; with
    // one column of Z per pass (memory_mb 0.01) make_jk takes the exact K instead
    const Built j1 = build(*ri, {Dscf[2]});
    Options small = with(JKMethod::RI);
    small.memory_mb = 0.01;
    RIBuilder direct_ri(basis, aux, small, 0.0);
    CHECK_FALSE(direct_ri.in_core());
    const Built j2 = build(direct_ri, {Dscf[2]});
    const Built j3 = build(*make_jk(basis, &aux, small), {Dscf[2]});
    MESSAGE("J from B vs J from the fitter: ", max_diff(j1.J, j2.J), "; direct RI-K vs in-core: ", max_diff(j2.K, j1.K),
            "; fallback K vs exact: ", max_diff(j3.K, build(*direct, {Dscf[2]}).K));
    CHECK(max_diff(j1.J, j2.J) < 1e-10);
    CHECK(max_diff(j2.K, j1.K) < 1e-10);
    CHECK(max_diff(j3.K, build(*direct, {Dscf[2]}).K) < 1e-12);

    const Matrix R1 = random_symmetric(n, 21), R2 = random_symmetric(n, 22);
    Matrix Rs = R1;
    la::axpy(Rs, 1.0, R2);
    const Built s = build(*ri, {Rs}), x = build(*ri, {R1}), y = build(*ri, {R2});
    Matrix sum = x.K[0];
    la::axpy(sum, 1.0, y.K[0]);
    CHECK(max_diff(s.K[0], sum) < 1e-10);
  }
}

TEST_CASE("jk: RI-K and RI-J equal the brute-force contraction of B B^T") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  RIBuilder ri(basis, aux, with(JKMethod::RI), 0.0);
  REQUIRE(ri.in_core());
  auto bat = [&](std::size_t m, std::size_t v, std::size_t q) { return ri.b(m, v, q); };
  std::vector<double> eri(n * n * n * n, 0.0);
  for (std::size_t m = 0; m < n; ++m)
    for (std::size_t v = 0; v < n; ++v)
      for (std::size_t l = 0; l < n; ++l)
        for (std::size_t s = 0; s < n; ++s) {
          double t = 0;
          for (std::size_t q = 0; q < na; ++q) t += bat(m, v, q) * bat(l, s, q);
          eri[((m * n + v) * n + l) * n + s] = t;
        }
  for (int seed : {31, 32}) {
    const Matrix D = random_symmetric(n, seed);
    Matrix Jb(n, n), Kb(n, n);
    for (std::size_t m = 0; m < n; ++m)
      for (std::size_t v = 0; v < n; ++v)
        for (std::size_t l = 0; l < n; ++l)
          for (std::size_t s = 0; s < n; ++s) {
            Jb(m, v) += eri[((m * n + v) * n + l) * n + s] * D(l, s);
            Kb(m, l) += eri[((m * n + v) * n + l) * n + s] * D(v, s);
          }
    const Built r = build(ri, {D});
    MESSAGE("seed ", seed, ": max|K - brute| = ", max_diff(r.K[0], Kb), ", max|J - brute| = ", max_diff(r.J[0], Jb));
    CHECK(max_diff(r.K[0], Kb) < 1e-10);
    CHECK(max_diff(r.J[0], Jb) < 1e-10);
  }
}

namespace {
Matrix occupied_block(const Matrix& C, int nocc) {
  Matrix Co(C.rows, nocc);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (int j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  return Co;
}
}  // namespace

TEST_CASE("jk: RI-K of methyl UHF spin densities: orbital path = density path, brute force B B^T, exact K, "
          "threads 1 = 8, batched direct = in core") {
  const Molecule mol = methyl();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  SCF scf(mol, basis, with(JKMethod::Direct, true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha), occupied_block(r.wfn.C[1], r.wfn.nbeta)};
  const std::vector<Matrix> D = {la::gemm(C[0], false, C[0], true), la::gemm(C[1], false, C[1], true)};
  REQUIRE(max_diff(D[0], D[1]) > 1e-2);  // two different spin densities

  Options o8 = with(JKMethod::RI, true), o1 = o8, osmall = o8;
  o8.threads = 8, o1.threads = 1, osmall.memory_mb = 0.01;
  RIBuilder ri(basis, aux, o8, 0.0), ri1(basis, aux, o1, 0.0), direct_ri(basis, aux, osmall, 0.0);
  REQUIRE(ri.in_core());
  REQUIRE_FALSE(direct_ri.in_core());
  Built dens, orb, one, dir, dir_orb;
  ri.build(D, &dens.J, &dens.K);
  ri.build_occ(C, D, &orb.J, &orb.K);
  ri1.build_occ(C, D, &one.J, &one.K);
  direct_ri.build(D, &dir.J, &dir.K);
  direct_ri.build_occ(C, D, &dir_orb.J, &dir_orb.K);
  const Built exact = build(*make_jk(basis, nullptr, with(JKMethod::Direct)), D);

  std::vector<double> Bd(n * n * na);
  for (std::size_t m = 0; m < n; ++m)
    for (std::size_t v = 0; v < n; ++v)
      for (std::size_t q = 0; q < na; ++q) Bd[(m * n + v) * na + q] = ri.b(m, v, q);
  Matrix Kb[2] = {Matrix(n, n), Matrix(n, n)};
  for (std::size_t m = 0; m < n; ++m)
    for (std::size_t l = 0; l < n; ++l)
      for (std::size_t v = 0; v < n; ++v)
        for (std::size_t s = 0; s < n; ++s) {
          double t = 0;
          for (std::size_t q = 0; q < na; ++q) t += Bd[(m * n + v) * na + q] * Bd[(l * n + s) * na + q];
          for (int sp = 0; sp < 2; ++sp) Kb[sp](m, l) += t * D[sp](v, s);
        }
  const std::vector<Matrix> brute = {Kb[0], Kb[1]};
  MESSAGE("orbital vs density path: K ", max_diff(orb.K, dens.K), ", J ", max_diff(orb.J, dens.J));
  MESSAGE("K vs brute-force B B^T ", max_diff(orb.K, brute), ", vs exact K ", max_diff(orb.K, exact.K));
  MESSAGE("threads 1 vs 8: K ", max_diff(one.K, orb.K), ", J ", max_diff(one.J, orb.J));
  MESSAGE("batched direct vs in core: density path K ", max_diff(dir.K, dens.K), ", orbital path K ", max_diff(dir_orb.K, orb.K),
          ", J ", max_diff(dir.J, dens.J));
  CHECK(max_diff(orb.K, dens.K) < 1e-10);
  CHECK(max_diff(orb.J, dens.J) == 0.0);
  CHECK(max_diff(orb.K, brute) < 1e-10);
  CHECK(max_diff(dens.K, brute) < 1e-10);
  CHECK(max_diff(orb.K, exact.K) < 5e-3);
  CHECK(max_diff(one.K, orb.K) < 1e-10);
  CHECK(max_diff(one.J, orb.J) < 1e-10);
  CHECK(max_diff(dir.K, dens.K) < 1e-10);
  CHECK(max_diff(dir_orb.K, orb.K) < 1e-10);
  CHECK(max_diff(dir.J, dens.J) < 1e-10);
  for (const auto& k : orb.K) CHECK(exactly_symmetric(k));
}

TEST_CASE("jk: RI-JK SCF: second order = DIIS, threads 1 = 8, orbitals = incremental") {
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : water();
    const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    auto energy = [&](auto&& tweak) {
      Options o = with(JKMethod::RI, uhf);
      tweak(o);
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      CHECK(r.converged);
      return r.energy;
    };
    const double e = energy([](Options& o) { o.threads = 8; });
    const double e_second = energy([](Options& o) { o.second_order = SecondOrder::On; });
    const double e_one = energy([](Options& o) { o.threads = 1; });
    const double e_damped = energy([](Options& o) { o.damping = 0.3; });  // density path, incremental builds
    MESSAGE(std::string(uhf ? "methyl UHF" : "water RHF"), ": E ", e, ", second order - DIIS ", e_second - e, ", threads 1 - 8 ", e_one - e,
            ", damped (incremental, density path) - orbitals ", e_damped - e);
    CHECK(std::abs(e_second - e) < 1e-8);
    CHECK(std::abs(e_one - e) < 1e-10);
    CHECK(std::abs(e_damped - e) < 1e-8);
  }
}

TEST_CASE("jk: RI-JK HF energies against occ (water, ethane, def2-SVP, def2-universal-jkfit)") {
  std::filesystem::path dir;
  if (ref_entries("occ_hf.json", dir).empty()) {
    MESSAGE("occ_hf.json not present: skipped");
    return;
  }
  for (const char* name : {"water", "ethane"}) CHECK(std::abs(hf_vs_occ(name, "def2-svp")) < 1e-6);
}

TEST_CASE("slow-jk: RI-JK HF energy of alanine against occ, timing of Direct, Stored and RI-JK") {
  std::filesystem::path dir;
  if (ref_entries("occ_hf.json", dir).empty()) {
    MESSAGE("occ_hf.json not present: skipped");
    return;
  }
  CHECK(std::abs(hf_vs_occ("alanine", "def2-svp")) < 1e-6);
  const auto xyz = dir / "geom" / "alanine.xyz";
  const Molecule mol = read_xyz(xyz, 0, 1);
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  for (const JKMethod m : {JKMethod::Direct, JKMethod::Stored, JKMethod::RI}) {
    Options o = with(m);
    o.convergence = Convergence{};  // default thresholds: timing, not accuracy
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    const auto t0 = std::chrono::steady_clock::now();
    const Result r = scf.run();
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    MESSAGE("alanine def2-SVP RHF, jk method ", static_cast<int>(m), ": ", s, " s, ", r.iterations, " iterations, E = ", r.energy);
  }
}

TEST_CASE("jk: RI-JK incremental Fock on and off give the same energy") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  double e[2];
  for (int inc = 0; inc < 2; ++inc) {
    Options o = with(JKMethod::RI);
    o.incremental_fock = inc;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    e[inc] = scf.run().energy;
  }
  MESSAGE("incremental - full = ", e[1] - e[0]);
  CHECK(std::abs(e[1] - e[0]) < 1e-8);
}

TEST_CASE("slow-jk: hybrid DFT with RI-JK against occ_dft.json (fine grid vs level 5), range-separated RI-K") {
  std::filesystem::path dir;
  const auto entries = ref_entries("occ_dft.json", dir);
  if (entries.empty()) {
    MESSAGE("occ_dft.json not present: skipped");
    return;
  }
  for (const auto& obj : entries) {
    if (field(obj, "grid") != "fine" || field(obj, "name") != "water" || field(obj, "basis") != "def2-svp") continue;
    const std::string m = field(obj, "method");
    if (m != "b3lyp" && m != "pbe0" && m != "wb97x") continue;
    const OccCase c = occ_case(obj, dir);
    Options o = tight();
    o.method = m;
    o.grid_level = 5;
    const Result r = ri_scf(c, o);
    MESSAGE("water ", m, ": molscf RI-JK ", r.energy, ", occ fine ", c.energy, ", molscf - occ ", r.energy - c.energy, " Eh, converged ", r.converged);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - c.energy) < 1e-5);
  }
}

TEST_CASE("jk: range-separated RI-K (erfc and erf) against integral-direct K") {
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  SCF scf(mol, basis, with(JKMethod::Direct));
  const Matrix D = scf.run().wfn.D[0];
  for (const double omega : {0.0, -0.3, 0.3}) {
    auto ri = make_jk(basis, &aux, with(JKMethod::RI), omega);
    const auto* rb = dynamic_cast<RIBuilder*>(ri.get());
    REQUIRE(rb != nullptr);
    CHECK(rb->in_core());
    std::vector<Matrix> k, ke;
    ri->build({D}, nullptr, &k);
    make_jk(basis, nullptr, with(JKMethod::Direct), omega)->build({D}, nullptr, &ke);
    MESSAGE("omega ", omega, ": max|K_RI - K| = ", max_diff(k, ke), ", max|K| = ", la::maxabs(ke[0]),
            ", dropped metric eigenvectors ", rb->fit_info().ndropped, " of ", aux.nbf());
    CHECK(exactly_symmetric(k[0]));
    CHECK(max_diff(k, ke) < 5e-3);
  }
  // no room for B: integral-direct RI, the same K
  Options small = with(JKMethod::RI);
  small.memory_mb = 0.01;
  RIBuilder direct_ri(basis, aux, small, -0.3);
  CHECK_FALSE(direct_ri.in_core());
  std::vector<Matrix> k1, k2;
  direct_ri.build({D}, nullptr, &k1);
  make_jk(basis, &aux, with(JKMethod::RI), -0.3)->build({D}, nullptr, &k2);
  MESSAGE("omega -0.3: direct RI-K vs in-core ", max_diff(k1, k2));
  CHECK(max_diff(k1, k2) < 1e-10);
}

// RI-K per-thread accumulation: slices of the density factors go to threads by a fixed rule and the private K are folded in thread
// order, so for one thread count the result does not depend on how the threads happen to be scheduled.
TEST_CASE("jk: RI-K is bit-reproducible run to run for a fixed thread count, 1 and 8 threads agree to 1e-10") {
  const std::filesystem::path geom = std::filesystem::path(MOLSCF_TEST_DIR) / "ref" / "geom" / "ethane.xyz";
  // (found by this test: MklThreads used to leak its thread count into the calling thread, making the first run differ)
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : read_xyz(geom);
    const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    auto run_with = [&](int threads, bool direct_k_only) {
      Options o = with(JKMethod::RI, uhf);
      o.threads = threads;
      o.method = direct_k_only ? "hf" : "pbe0";  // pbe0 adds the same RI-K with a scaled coefficient
      o.grid_level = 2;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      REQUIRE(r.converged);
      return r.energy;
    };
    for (const bool hf : {true, false}) {
      const double a = run_with(8, hf), b = run_with(8, hf), c = run_with(8, hf), e1 = run_with(1, hf), e1b = run_with(1, hf);
      MESSAGE(std::string(uhf ? "methyl UHF " : "ethane RHF "), std::string(hf ? "HF" : "PBE0"), ": 8 threads ", a, " runs differ by ", b - a, ", ", c - a,
              "; 1 thread differ by ", e1b - e1, "; 1 - 8 threads ", e1 - a);
      CHECK(std::memcmp(&a, &b, sizeof a) == 0);
      CHECK(std::memcmp(&a, &c, sizeof a) == 0);
      CHECK(std::memcmp(&e1, &e1b, sizeof a) == 0);
      CHECK(std::abs(e1 - a) < 1e-10);
    }
  }
  // the builder alone, several builds of one density: identical K and J
  const Molecule mol = water();
  const gtoint::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::RI);
  o.threads = 8;
  RIBuilder ri(basis, aux, o, 0.0);
  const std::vector<Matrix> D = {random_symmetric(basis.nbf(), 5)};
  const Built first = build(ri, D);
  for (int i = 0; i < 5; ++i) {
    const Built again = build(ri, D);
    CHECK(identical(first.K, again.K));
    CHECK(identical(first.J, again.J));
  }
}
