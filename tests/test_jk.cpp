// Coulomb/exchange back-ends: stored four-centre integrals, RI-J, AutoAux, the Auto policy.
#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <unistd.h>
#endif

#include <bite/drivers.hpp>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "core/scratch.hpp"
#include "integrals/jk_builders.hpp"
#include "scf/fock.hpp"
#include "scf/timers.hpp"
#include "dusk/autoaux.hpp"
#include "dusk/ecp.hpp"

using namespace dusk;
using namespace testing_dusk;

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

double rhf_energy(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux, JKMethod m) {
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
    const bite::Basis basis = load_basis(mol, "def2-svp");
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
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o1 = with(JKMethod::Stored), o4 = o1;
  o1.threads = 1;
  o4.threads = 4;
  StoredJK s1(basis, o1), s4(basis, o4);
  const std::vector<Matrix> D = {random_symmetric(basis.nbf(), 7)};
  const Built a = build(s1, D), b = build(s4, D);
  CHECK(identical(a.J, b.J));
  CHECK(identical(a.K, b.K));

  const auto file = testing_dusk::temp_dir() / "dusk_test_eri.bin";
  s1.save(file);
  {
    StoredJK loaded(basis, o4, file);
    const Built c = build(loaded, D);
    CHECK(identical(a.J, c.J));
    CHECK(identical(a.K, c.K));
  }
  const bite::Basis other = load_basis(mol, "sto-3g");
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

// A background save whose builder goes before anyone collects it (direct use, exception path): the destructor must not
// throw or terminate; it removes the file and warns on stderr, and no entry stays behind.
TEST_CASE("jk: a background integral save whose builder goes first reports its error and leaves no pending entry") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  const Options o = with(JKMethod::Stored);
  const auto dir = testing_dusk::temp_dir() / "dusk_z5_no_such_dir";
  std::filesystem::remove_all(dir);
  const auto bad = dir / "eri.bin";
  const auto good = testing_dusk::temp_dir() / "dusk_z5_eri.bin";
  std::filesystem::remove(good);
  const auto err_file = testing_dusk::temp_dir() / "dusk_z5_stderr.txt";
  std::string warning;
#if defined(__unix__) || defined(__APPLE__)
  std::fflush(stderr);
  const int saved = dup(2);
  const int fd = open(err_file.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
  REQUIRE(fd >= 0);
  dup2(fd, 2);
  close(fd);
#endif
  CHECK_NOTHROW([&] {
    StoredJK s(basis, o);
    s.save_background(bad);
  }());  // destroyed uncollected
#if defined(__unix__) || defined(__APPLE__)
  std::fflush(stderr);
  dup2(saved, 2);
  close(saved);
  std::ifstream in(err_file);
  warning.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  std::filesystem::remove(err_file);
  CHECK(warning.find("not written") != std::string::npos);
  CHECK(warning.find(bad.string()) != std::string::npos);
#endif
  CHECK(!std::filesystem::exists(bad));
  CHECK(!std::filesystem::exists(bad.string() + ".tmp"));
  CHECK(finish_eri_save(bad) == -1);  // no entry outlives its builder

  {  // a good save collected by nobody: complete file, the entry is gone, a later save of the path works
    StoredJK s(basis, o);
    s.save_background(good);
  }
  CHECK(std::filesystem::exists(good));
  CHECK(finish_eri_save(good) == -1);
  {
    StoredJK loaded(basis, o, good);
    StoredJK s(basis, o);
    s.save_background(good);
    CHECK(finish_eri_save(good) >= 0);  // collected by the owner: unchanged behaviour
  }
  std::filesystem::remove(good);
}

// Stored over memory_mb never fails through make_jk: on disk (spill Auto / Always) or integral-direct (Never). The
// in-memory StoredJK itself still refuses with the size.
TEST_CASE("jk: Stored over the memory budget goes to disk or integral-direct, never an error; RI without aux throws") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = with(JKMethod::Stored);
  o.memory_mb = 0.01;
  try {
    StoredJK in_memory(basis, o);
    FAIL("no exception");
  } catch (const std::runtime_error& e) {
    MESSAGE(std::string(e.what()));
    CHECK(std::string(e.what()).find("MB") != std::string::npos);
  }
  for (const JKMethod m : {JKMethod::Stored, JKMethod::Auto}) {
    Options x = o;
    x.jk = m;
    x.spill = Spill::Always;
    const auto disk = make_jk(basis, nullptr, x);
    REQUIRE(dynamic_cast<SpilledJK*>(disk.get()) != nullptr);
    CHECK(dynamic_cast<SpilledJK*>(disk.get())->on_disk());
    x.spill = Spill::Never;
    const auto direct = make_jk(basis, nullptr, x);
    CHECK(dynamic_cast<SpilledJK*>(direct.get()) == nullptr);
    CHECK(dynamic_cast<StoredJK*>(direct.get()) == nullptr);
  }
  CHECK_THROWS_AS(make_jk(basis, nullptr, with(JKMethod::RI)), std::invalid_argument);
}

TEST_CASE("jk: RI-JK against exact J, K and RHF energy, water def2-SVP / def2-universal-jkfit") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), jkfit = load_basis(mol, "def2-universal-jkfit");
  const bite::Basis aa = auto_aux(mol, basis);
  const double e_exact = rhf_energy(mol, basis, nullptr, JKMethod::Direct);
  const double err_jkfit = rhf_energy(mol, basis, &jkfit, JKMethod::RI) - e_exact;
  const double err_auto = rhf_energy(mol, basis, &aa, JKMethod::RI) - e_exact;
  MESSAGE("auxiliary functions: AutoAux ", aa.nbf(), " (", aa.nshell(), " shells), def2-universal-jkfit ", jkfit.nbf());
  MESSAGE("RI-JK energy error: AutoAux ", err_auto, " Eh, def2-universal-jkfit ", err_jkfit, " Eh");
  CHECK(std::abs(err_auto) < 10 * std::abs(err_jkfit));
  CHECK(std::abs(err_auto) < 1e-4);

  for (std::size_t ia = 0; ia < mol.atoms.size(); ++ia)
    for (int l = 0; l <= bite::max_angular_momentum; ++l) {
      std::vector<double> e;
      for (const auto& s : aa.input_shells())
        if (s.atom == static_cast<int>(ia) && s.l == l) e.push_back(s.exponents[0]);
      std::sort(e.begin(), e.end());
      for (std::size_t i = 0; i < e.size(); ++i) {
        CHECK(e[i] > 0);
        if (i) CHECK((e[i] - e[i - 1]) / e[i] > 1e-10);
      }
    }
  // H's p shell is one primitive, so its l = 2 series starts and ends at twice its exponent: one function (Linux made it
  // two when a_eff came out a few ulps above the exponent)
  int n2 = 0;
  for (const auto& s : aa.input_shells()) n2 += s.atom == 1 && s.l == 2;
  CHECK(n2 == 1);
}

// tests/ref/autoaux_pyscf.txt from tools/gen_autoaux_refs.py: pyscf's AutoAux of one atom per element and basis (for the
// def2 ECP elements with l_val of the valence, as the paper prescribes); here with Molecule::ncore from the def2 ECP.
// Same number of shells per l, every exponent to 1e-10 relative.
TEST_CASE("jk: AutoAux against pyscf, shell by shell, H to Au in def2-SVP, def2-TZVP, cc-pVDZ") {
  std::ifstream in(std::string(DUSK_TEST_DIR) + "/ref/autoaux_pyscf.txt");
  REQUIRE_MESSAGE(in.good(), "tests/ref/autoaux_pyscf.txt missing");
  std::map<std::pair<std::string, int>, std::vector<std::pair<int, double>>> ref;
  for (std::string line; std::getline(in, line);) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ls(line);
    std::string basis;
    int Z = 0, l = 0;
    double a = 0;
    ls >> basis >> Z >> l >> a;
    ref[{basis, Z}].push_back({l, a});
  }
  CHECK(ref.size() == 61);
  int n_shells = 0;
  double worst = 0;
  for (auto& [key, want] : ref) {
    Molecule mol = make_mol({{key.second, {0, 0, 0}}});
    const auto ecp = load_ecp(mol, key.first);
    if (!ecp.empty()) mol.ncore = {ecp[0].potential.ncore};
    const bite::Basis aux = auto_aux(mol, load_basis(mol, key.first));
    std::vector<std::pair<int, double>> got;
    for (const auto& s : aux.input_shells()) got.push_back({s.l, s.exponents[0]});
    std::sort(got.begin(), got.end());
    std::sort(want.begin(), want.end());
    INFO(key.first, " Z = ", key.second);
    REQUIRE(got.size() == want.size());
    for (std::size_t i = 0; i < got.size(); ++i) {
      CHECK(got[i].first == want[i].first);
      worst = std::max(worst, std::abs(got[i].second - want[i].second) / want[i].second);
      CHECK(std::abs(got[i].second - want[i].second) <= 1e-10 * want[i].second);
    }
    n_shells += static_cast<int>(got.size());
  }
  MESSAGE(ref.size(), " element/basis pairs, ", n_shells, " shells, largest relative exponent difference ", worst);
}

TEST_CASE("jk: Auto policy picks RI with an aux basis, Stored when it fits, Direct otherwise") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const char* env = std::getenv("DUSK_REF_DIR");
  dir = env ? std::filesystem::path(env) : std::filesystem::path(DUSK_TEST_DIR) / "ref";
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
  const bite::Basis basis = load_basis(c.mol, c.basis), aux = load_basis(c.mol, c.df);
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
    MESSAGE(name, " ", basis_name, ": dusk RI-JK ", r.energy, ", occ ", c.energy, ", dusk - occ ", r.energy - c.energy, " Eh");
    return r.energy - c.energy;
  }
  FAIL("no occ entry for ", name, " ", basis_name);
  return 0;
}

}  // namespace

TEST_CASE("jk: RI-K against exact K, symmetry, linearity, on SCF, difference and random densities") {
  for (const bool is_water : {true, false}) {
    const Molecule mol = is_water ? water() : methyl();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
    // B not in core: J of the fitter route and the batched direct RI-K equal the in-core results to rounding, also
    // through make_jk with one column of Z per pass (memory_mb 0.01, spill Never: no exact-K substitution)
    const Built j1 = build(*ri, {Dscf[2]});
    Options small = with(JKMethod::RI);
    small.memory_mb = 0.01;
    small.spill = Spill::Never;  // B recomputed every build (B on disk: test "jk: RI B on disk")
    RIBuilder direct_ri(basis, aux, small, 0.0);
    CHECK_FALSE(direct_ri.in_core());
    const Built j2 = build(direct_ri, {Dscf[2]});
    const Built j3 = build(*make_jk(basis, &aux, small), {Dscf[2]});
    MESSAGE("J from B vs J from the fitter: ", max_diff(j1.J, j2.J), "; direct RI-K vs in-core: ", max_diff(j2.K, j1.K),
            "; make_jk K (many passes) vs in-core: ", max_diff(j3.K, j1.K));
    CHECK(max_diff(j1.J, j2.J) < 1e-10);
    CHECK(max_diff(j2.K, j1.K) < 1e-10);
    CHECK(max_diff(j3.K, j1.K) < 1e-10);  // was the exact K (1e-12 from it) before x3-spill-never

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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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

TEST_CASE("jk: RI-K of response densities from factors = density path: methyl UHF and water RHF, B Co reused and "
          "refreshed, direct RI falls back") {
  for (const bool uhf : {true, false}) {
    const Molecule mol = uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    const std::size_t n = basis.nbf();
    SCF scf(mol, basis, with(JKMethod::Direct, uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    std::vector<Matrix> Co = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
    if (uhf) Co.push_back(occupied_block(r.wfn.C[1], r.wfn.nbeta));
    std::mt19937_64 g(7);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    const auto factors = [&] {
      std::vector<Matrix> Y;
      for (const Matrix& c : Co) {
        Y.emplace_back(n, c.cols);
        for (double& v : Y.back().a) v = u(g);
      }
      return Y;
    };
    const auto density = [&](const std::vector<Matrix>& Y) {
      std::vector<Matrix> dD;
      for (std::size_t s = 0; s < Co.size(); ++s) {
        dD.push_back(la::gemm(Co[s], false, Y[s], true));
        la::axpy(dD.back(), 1.0, la::gemm(Y[s], false, Co[s], true));
      }
      return dD;
    };
    Options o = with(JKMethod::RI, uhf), osmall = o;
    osmall.memory_mb = 0.01;
    RIBuilder ri(basis, aux, o, 0.0), direct_ri(basis, aux, osmall, 0.0);
    REQUIRE(ri.in_core());
    REQUIRE_FALSE(direct_ri.in_core());
    // relative to max |K| of the density path; tolerance fixed before the numbers were seen
    const auto check = [&](RIBuilder& b, const std::vector<Matrix>& Y, const char* what) {
      const std::vector<Matrix> dD = density(Y);
      Built f, d;
      b.build_response(Co, Y, dD, &f.J, &f.K);
      b.build(dD, &d.J, &d.K);
      double kmax = 0;
      for (const Matrix& k : d.K) kmax = std::max(kmax, la::maxabs(k));
      const std::string ref = std::string(uhf ? "UHF " : "RHF ") + what;
      MESSAGE(ref, ": factors vs density path, K ", max_diff(f.K, d.K) / kmax, " relative, J ", max_diff(f.J, d.J));
      CHECK(max_diff(f.K, d.K) < 1e-12 * kmax);
      CHECK(max_diff(f.J, d.J) == 0.0);
      for (const auto& k : f.K) CHECK(exactly_symmetric(k));
    };
    // the factored path keeps B Co (nbf nocc naux doubles, counted in estimated_bytes); the density path keeps nothing
    std::size_t r_occ = 0;
    for (const Matrix& c : Co) r_occ += c.cols;
    const std::size_t before = ri.estimated_bytes(), zo_bytes = 8 * n * r_occ * (aux.nbf() - ri.fit_info().ndropped);
    check(ri, factors(), "first call (B Co computed)");
    CHECK(ri.estimated_bytes() == before + zo_bytes);
    check(ri, factors(), "second call (B Co reused)");
    for (double& v : Co[0].a) v *= 0.75;  // new reference orbitals: B Co must be recomputed
    check(ri, factors(), "changed Co");
    CHECK(ri.estimated_bytes() == before + zo_bytes);
    ri.release_response();
    CHECK(ri.estimated_bytes() == before);
    check(direct_ri, factors(), "direct RI (falls back)");
    // set_low_precision: B Co kept as float, then double again
    const std::vector<Matrix> Y = factors(), dD = density(Y);
    Built d, l, reused, back;
    ri.build_response(Co, Y, dD, &d.J, &d.K);
    REQUIRE(ri.set_low_precision(true));
    ri.build_response(Co, Y, dD, &l.J, &l.K);
    CHECK(ri.estimated_bytes() == before + zo_bytes / 2);
    ri.build_response(Co, Y, dD, &reused.J, &reused.K);
    ri.set_low_precision(false);
    ri.build_response(Co, Y, dD, &back.J, &back.K);
    double kmax = 0;
    for (const Matrix& k : d.K) kmax = std::max(kmax, la::maxabs(k));
    MESSAGE(std::string(uhf ? "UHF" : "RHF"), ": single - double response K ", max_diff(l.K, d.K), " (max|K| ", kmax, ")");
    CHECK(max_diff(l.K, d.K) > 0.0);
    CHECK(max_diff(l.K, d.K) < 1e-5 * kmax);
    CHECK(identical(l.J, d.J));
    CHECK(identical(reused.K, l.K));
    CHECK(identical(back.K, d.K));
    for (const auto& k : l.K) CHECK(exactly_symmetric(k));
  }
}

TEST_CASE("jk: RIBuilder::exchange_occupied = K Co (factors and full-rank density; in core and by batches; double and single)") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-tzvp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf();
  std::mt19937_64 g(7);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  const auto random = [&](std::size_t c) {
    Matrix M(n, c);
    for (double& v : M.a) v = u(g);
    return M;
  };
  Options o = with(JKMethod::RI, true), small = o;
  small.threads = 1;
  small.memory_mb = (6000.0 * aux.nbf() + RIBuilder::thread_buffer_bytes(n, aux.nbf(), 2, 1)) / 0.75 / 1048576;
  RIBuilder core(basis, aux, o, 0.0), batches(basis, aux, small, 0.0);
  REQUIRE(core.in_core());
  REQUIRE_FALSE(batches.in_core());
  const std::vector<Matrix> Co = {random(3), random(2)};  // two spins
  for (RIBuilder* b : {&core, &batches})
    for (const bool factors : {true, false})
      for (const bool low : {false, true}) {
        const std::vector<Matrix> Y = {random(3), random(2)};
        std::vector<Matrix> D, V, K;
        for (int s = 0; s < 2; ++s) {
          Matrix M = la::gemm(factors ? Co[s] : random(n), false, factors ? Y[s] : random(n), true), T = M;
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) T(i, j) = M(i, j) + M(j, i);
          D.push_back(T);
        }
        b->build(D, nullptr, &K);
        for (int call = 0; call < 2; ++call) {  // the second one with the B Co the first one kept
          REQUIRE(b->exchange_occupied(Co, D, factors ? &Y : nullptr, low, V));
          for (int s = 0; s < 2; ++s) {
            const Matrix ref = la::gemm(K[s], false, Co[s], false);
            CHECK(max_diff(V[s], ref) < (low ? 1e-5 : 1e-11) * la::maxabs(ref));
          }
        }
      }
}

TEST_CASE("jk: RI-K of many response densities times Co = K of the densities: CH3 UHF, water RHF, threads, small budget") {
  for (const bool uhf : {true, false}) {
    const Molecule mol = uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    const std::size_t n = basis.nbf(), np = 5;
    std::mt19937_64 g(11);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    const auto fill = [&](std::size_t cols) {
      Matrix m(n, cols);
      for (double& v : m.a) v = u(g);
      return m;
    };
    std::vector<Matrix> Co = {fill(uhf ? 5 : 12)}, Y, dD;  // few and many (> nbf / 3) occupied orbitals
    if (uhf) Co.push_back(fill(4));
    const std::size_t ns = Co.size();
    for (std::size_t t = 0; t < np * ns; ++t) {
      Y.push_back(fill(Co[t % ns].cols));
      dD.push_back(la::gemm(Co[t % ns], false, Y[t], true));
      la::axpy(dD.back(), 1.0, la::gemm(Y[t], false, Co[t % ns], true));
    }
    Options o = with(JKMethod::RI, uhf), osmall = o;
    osmall.memory_mb = 0.01;
    for (const double omega : {0.0, -0.3}) {
      RIBuilder ri(basis, aux, o, omega), direct_ri(basis, aux, osmall, omega);
      REQUIRE(ri.in_core());
      std::vector<Matrix> K, V, V1, Vl;
      ri.build(dD, nullptr, &K);
      const std::size_t before = ri.estimated_bytes();
      REQUIRE(ri.response_exchange_occ(Co, Y, V));
      CHECK(ri.estimated_bytes() == before);
      REQUIRE(V.size() == np * ns);
      double kmax = 0, diff = 0;
      for (std::size_t t = 0; t < V.size(); ++t) {
        const Matrix ref = la::gemm(K[t], false, Co[t % ns], false);
        kmax = std::max(kmax, la::maxabs(ref)), diff = std::max(diff, max_diff(V[t], ref));
      }
      MESSAGE(std::string(uhf ? "UHF" : "RHF"), ", omega ", omega, ": relative difference ", diff / kmax);
      CHECK(diff < 1e-12 * kmax);
      Options one = o;
      one.threads = 1;
      RIBuilder ri1(basis, aux, one, omega);
      REQUIRE(ri1.response_exchange_occ(Co, Y, V1));
      for (std::size_t t = 0; t < V.size(); ++t) CHECK(max_diff(V1[t], V[t]) < 1e-12 * kmax);
      RIBuilder loops(basis, aux, o, omega);  // DUSK's own loops
      loops.set_bite_k(false);
      REQUIRE(loops.response_exchange_occ(Co, Y, Vl));
      for (std::size_t t = 0; t < V.size(); ++t) CHECK(max_diff(Vl[t], V[t]) < 1e-12 * kmax);
#if !defined(DUSK_BITE_NO_BLAS)
      CHECK(ri.response_exchange_bytes(uhf ? 9 : 12) == 0);
      for (std::size_t t = 0; t < V.size(); ++t) CHECK(max_diff(V1[t], V[t]) == 0.0);  // BITE: the same bits for every thread count
#endif
      CHECK(loops.response_exchange_bytes(uhf ? 9 : 12) == 8 * n * (uhf ? 9 : 12) * (aux.nbf() - loops.fit_info().ndropped));
      V.clear();
      CHECK_FALSE(direct_ri.response_exchange_occ(Co, Y, V));  // B not in core: the caller builds K
      CHECK(V.empty());
    }
  }
}

TEST_CASE("jk: RI-JK SCF: second order = DIIS, threads 1 = 8, orbitals = incremental") {
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
    MESSAGE("water ", m, ": dusk RI-JK ", r.energy, ", occ fine ", c.energy, ", dusk - occ ", r.energy - c.energy, " Eh, converged ", r.converged);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - c.energy) < 1e-5);
  }
}

TEST_CASE("jk: range-separated RI-K (erfc and erf) against integral-direct K") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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

// Options::ri_rsh_one_tensor: K(1/r) + sr K(erfc) and J from one tensor. J is the one of the plain tensor; K the same
// in core, integral-direct and (to its rounding) with a float B; its fitting error in water is twice that of two fits, from 14
// atoms on the two are equal (docs/CHANGES.md)
TEST_CASE("jk: J and K of a range-separated hybrid from one fitted tensor") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const Matrix D = SCF(mol, basis, with(JKMethod::Direct)).run().wfn.D[0];
  const double sr = -0.85, om = -0.3;
  auto k_of = [&](std::unique_ptr<JKBuilder> b, std::vector<Matrix>* J = nullptr) {
    std::vector<Matrix> K;
    b->build({D}, J, &K);
    return K;
  };
  auto sum = [&](std::vector<Matrix> k, const std::vector<Matrix>& s) { return la::axpy(k[0], sr, s[0]), k; };
  const auto exact = sum(k_of(make_jk(basis, nullptr, with(JKMethod::Direct))), k_of(make_jk(basis, nullptr, with(JKMethod::Direct), om)));
  std::vector<Matrix> J2, J1, Jd, Jf;
  const auto two = sum(k_of(make_jk(basis, &aux, with(JKMethod::RI)), &J2), k_of(make_jk(basis, &aux, with(JKMethod::RI), om)));
  Options small = with(JKMethod::RI);
  small.memory_mb = 0.01;
  const auto one = k_of(std::make_unique<RIBuilder>(basis, aux, with(JKMethod::RI), 0.0, false, nullptr, sr, om), &J1);
  const auto direct = k_of(std::make_unique<RIBuilder>(basis, aux, small, 0.0, false, nullptr, sr, om), &Jd);
  const auto single = k_of(std::make_unique<RIBuilder>(basis, aux, with(JKMethod::RI), 0.0, true, nullptr, sr, om), &Jf);
  const double e2 = la::dot(D, two[0]) - la::dot(D, exact[0]), e1 = la::dot(D, one[0]) - la::dot(D, exact[0]);
  MESSAGE("exchange energy error: two fits ", -e2, ", one tensor ", -e1, "; max|K1 - K2| = ", max_diff(one, two));
  CHECK(std::abs(e2) < 2e-5);
  CHECK(std::abs(e1) < 4e-5);
  CHECK(max_diff(J1, J2) < 1e-10);
  CHECK(max_diff(Jd, J2) < 1e-10);
  CHECK(max_diff(direct, one) < 1e-10);
  CHECK(max_diff(Jf, J2) < 1e-5);
  CHECK(max_diff(single, one) < 1e-5);
  // the SCF: one builder, near the energy of two; with and without the shortcuts of the 1/r builder
  double e[3];
  for (int k = 0; k < 3; ++k) {
    Options o = with(JKMethod::RI);
    o.method = "wb97x", o.convergence = Convergence::tight(), o.ri_rsh_one_tensor = k > 0;
    if (k == 2) o.ri_mixed_precision = true, o.ri_occ_k_from = 1;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    const Result r = scf.run();
    REQUIRE(r.converged);
    e[k] = r.energy;
  }
  MESSAGE("water wB97X: E(one tensor) - E(two) = ", e[1] - e[0]);
  CHECK(e[1] != e[0]);
  CHECK(std::abs(e[1] - e[0]) < 5e-5);
  CHECK(std::abs(e[2] - e[1]) < 1e-9);
  // the known limit: a chloride ion is fitted ten times worse than by two fits (Options::ri_rsh_one_tensor)
  Molecule cl;
  cl.atoms.push_back({17, {0, 0, 0}});
  cl.charge = -1;
  const bite::Basis b_cl = load_basis(cl, "def2-tzvp"), x_cl = load_basis(cl, "def2-universal-jkfit");
  for (int k = 0; k < 3; ++k) {
    Options o = with(k ? JKMethod::RI : JKMethod::Direct);
    o.method = "wb97x", o.convergence = Convergence::tight(), o.ri_rsh_one_tensor = k > 1;
    SCF scf(cl, b_cl, o);
    if (k) scf.set_aux_basis(x_cl);
    const Result r = scf.run();
    REQUIRE(r.converged);
    e[k] = r.energy;
  }
  MESSAGE("Cl- wB97X/def2-TZVP: error of two fits ", e[1] - e[0], ", of one tensor ", e[2] - e[0]);
  CHECK(std::abs(e[1] - e[0]) < 1e-4);
  CHECK(std::abs(e[2] - e[0]) < 6e-4);
}

// RI-K per-thread accumulation: slices of the density factors go to threads by a fixed rule and the private K are folded in thread
// order, so for one thread count the result does not depend on how the threads happen to be scheduled.
TEST_CASE("jk: RI-K is bit-reproducible run to run for a fixed thread count, 1 and 8 threads agree to 1e-10") {
  const std::filesystem::path geom = std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "ethane.xyz";
  // (found by this test: MklThreads used to leak its thread count into the calling thread, making the first run differ)
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : read_xyz(geom);
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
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

// ---- single-precision B, skipped pairs, empty densities, many passes of direct RI-K ----

namespace {

double max_abs(const std::vector<Matrix>& A) {
  double m = 0;
  for (const auto& M : A)
    for (double x : M.a) m = std::max(m, std::abs(x));
  return m;
}

// DUSK_RI_SINGLE switches make_jk to the float B tensor; restored on scope exit
struct SingleEnv {
  SingleEnv() { set("1"); }
  ~SingleEnv() { set(nullptr); }
  static void set(const char* v) {
#ifdef _WIN32
    _putenv_s("DUSK_RI_SINGLE", v ? v : "");
#else
    if (v) setenv("DUSK_RI_SINGLE", v, 1);
    else unsetenv("DUSK_RI_SINGLE");
#endif
  }
};

}  // namespace

// Float storage rounds every B element once (relative error <= 2^-24 = 6e-8, checked element by element; elements below 1e-38 underflow); J and K
// accumulate in double, so their errors are of the order of that rounding, not larger. Tolerance for J and K: 1e-6 of
// the largest element (about 17 rounding errors, for the sum over the auxiliary index), fixed before measuring.
TEST_CASE("jk: single-precision B against double, RI-J and RI-K, RHF water and UHF methyl, density and orbital paths") {
  const double eps_f = std::ldexp(1.0, -24);
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    const std::size_t n = basis.nbf(), na = aux.nbf();
    SCF scf(mol, basis, with(JKMethod::Direct, uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
    if (uhf) C.push_back(occupied_block(r.wfn.C[1], r.wfn.nbeta));
    std::vector<Matrix> D;
    for (const auto& c : C) D.push_back(la::gemm(c, false, c, true));

    const Options o = with(JKMethod::RI, uhf);
    RIBuilder rd(basis, aux, o, 0.0), rf(basis, aux, o, 0.0, true);
    REQUIRE(rd.in_core());
    REQUIRE(rf.in_core());

    std::size_t differing = 0;
    bool within_rounding = true;
    for (std::size_t m = 0; m < n; ++m)
      for (std::size_t v = 0; v <= m; ++v)
        for (std::size_t q = 0; q < na; ++q) {
          const double bd = rd.b(m, v, q), bf = rf.b(m, v, q);
          within_rounding = within_rounding && std::abs(bf - bd) <= eps_f * std::abs(bd) + 1.2e-38;  // + float underflow (smallest normal)
          differing += bf != bd;
        }
    CHECK(within_rounding);
    CHECK(differing > 0);  // the float path is really in use

    Built dd, df, od, of;
    rd.build(D, &dd.J, &dd.K);
    rf.build(D, &df.J, &df.K);
    rd.build_occ(C, D, &od.J, &od.K);
    rf.build_occ(C, D, &of.J, &of.K);
    const double dJ = max_diff(df.J, dd.J), dK = max_diff(df.K, dd.K), oJ = max_diff(of.J, od.J), oK = max_diff(of.K, od.K);
    MESSAGE((uhf ? "methyl UHF" : "water RHF"), ": float - double, density path: max|dJ| ", dJ, " (max|J| ", max_abs(dd.J), "), max|dK| ", dK,
            " (max|K| ", max_abs(dd.K), "); orbital path: max|dJ| ", oJ, ", max|dK| ", oK);
    CHECK(dJ > 0.0);
    CHECK(dK > 0.0);
    CHECK(dJ < 1e-6 * max_abs(dd.J));
    CHECK(dK < 1e-6 * max_abs(dd.K));
    CHECK(oJ < 1e-6 * max_abs(od.J));
    CHECK(oK < 1e-6 * max_abs(od.K));
    for (const auto& k : of.K) CHECK(exactly_symmetric(k));
  }
}

// make_jk takes the float tensor from DUSK_RI_SINGLE. A converged energy has errors of the same size as the Fock
// matrix, tolerance 5e-6 Eh = 2 * 6e-8 * a Coulomb energy of about 40 Eh, fixed before measuring.
TEST_CASE("jk: DUSK_RI_SINGLE energies against double B: water RHF PBE (RI-J) and B3LYP, methyl UHF HF") {
  struct Case {
    const char* name;
    Molecule mol;
    const char* method;
    bool uhf;
  };
  const Case cases[] = {{"water PBE", water(), "pbe", false}, {"water B3LYP", water(), "b3lyp", false},
                        {"methyl UHF HF", methyl(), "hf", true}};
  for (const auto& c : cases) {
    const bite::Basis basis = load_basis(c.mol, "def2-svp"), aux = load_basis(c.mol, "def2-universal-jkfit");
    Options o = with(JKMethod::RI, c.uhf);
    o.method = c.method;
    SCF sd(c.mol, basis, o);
    sd.set_aux_basis(aux);
    const Result rd = sd.run();
    Result rf;
    {
      const SingleEnv env;
      SCF sf(c.mol, basis, o);
      sf.set_aux_basis(aux);
      rf = sf.run();
    }
    REQUIRE(rd.converged);
    REQUIRE(rf.converged);
    MESSAGE(c.name, ": E(double B) ", rd.energy, ", E(float B) ", rf.energy, ", difference ", rf.energy - rd.energy, " Eh");
    CHECK(rf.energy != rd.energy);
    CHECK(std::abs(rf.energy - rd.energy) < 5e-6);
  }
}

// Options::ri_single_precision does what the environment variable does, without it; same tolerance as the test above.
TEST_CASE("jk: Options::ri_single_precision energy against double B: water RHF PBE (RI-J)") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::RI, false);
  o.method = "pbe";
  REQUIRE_FALSE(o.ri_single_precision);  // default off
  REQUIRE(std::getenv("DUSK_RI_SINGLE") == nullptr);
  SCF sd(mol, basis, o);
  sd.set_aux_basis(aux);
  const Result rd = sd.run();
  o.ri_single_precision = true;
  SCF sf(mol, basis, o);
  sf.set_aux_basis(aux);
  const Result rf = sf.run();
  REQUIRE(rd.converged);
  REQUIRE(rf.converged);
  MESSAGE("water PBE: E(double B) ", rd.energy, ", E(float B, option) ", rf.energy, ", difference ", rf.energy - rd.energy, " Eh");
  CHECK(rf.energy != rd.energy);
  CHECK(std::abs(rf.energy - rd.energy) < 5e-6);
}

// Two waters 25 A apart: the cross shell pairs are screened out and are exact zero rows (RIBuilder::b returns 0).
TEST_CASE("jk: RI with screened shell pairs: b = 0 for the far pair, kept pairs < all, float = double") {
  const Molecule mol = make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}},
                                 {8, {25, 0, 0.117790}}, {1, {25, 0.755453, -0.471161}}, {1, {25, -0.755453, -0.471161}}});
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  const Options o = with(JKMethod::RI);
  RIBuilder rd(basis, aux, o, 0.0), rf(basis, aux, o, 0.0, true);
  REQUIRE(rd.in_core());
  REQUIRE(rf.in_core());
  CHECK(rd.kept_pairs() < n * (n + 1) / 2);  // the cross pairs (n / 2)^2 are gone
  CHECK(rd.kept_pairs() == rf.kept_pairs());
  double near_pair = 0;
  for (std::size_t q = 0; q < na; ++q) {
    near_pair = std::max(near_pair, std::abs(rd.b(0, 1, q)));
    CHECK(rd.b(0, n - 1, q) == 0.0);
    CHECK(rf.b(0, n - 1, q) == 0.0);
    CHECK(rf.b(n - 1, 0, q) == 0.0);
  }
  CHECK(near_pair > 1e-3);  // the same lookup finds a kept pair

  const Matrix D = random_symmetric(n, 5);
  const Built d = build(rd, {D}), f = build(rf, {D});
  MESSAGE("far fragments: float - double max|dJ| ", max_diff(f.J, d.J), " (max|J| ", max_abs(d.J), "), max|dK| ", max_diff(f.K, d.K),
          " (max|K| ", max_abs(d.K), ")");
  CHECK(max_diff(f.J, d.J) < 1e-6 * max_abs(d.J));
  CHECK(max_diff(f.K, d.K) < 1e-6 * max_abs(d.K));
}

// Config B (BITE without BLAS) forms B = (mu nu|P) X itself (ri_jk.cpp b_tensor_pairs, LAPACK inverse root); config A
// calls bite's b_tensor_pairs. Either way B is bite's tensor to rounding, zero rows stay exact zeros, and the same for
// every thread count.
TEST_CASE("jk: RI B tensor equals bite's b_tensor_pairs, screened rows zero, 1 and 4 threads bit-identical") {
  const Molecule mol = make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}},
                                 {8, {25, 0, 0.117790}}, {1, {25, 0.755453, -0.471161}}, {1, {25, -0.755453, -0.471161}}});
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  Options o1 = with(JKMethod::RI), o4 = o1;
  o1.threads = 1, o4.threads = 4;
  RIBuilder r1(basis, aux, o1, 0.0), r4(basis, aux, o4, 0.0);
  REQUIRE(r1.in_core());
  const std::vector<bite::ShellPair> pairs = r1.pairs();
  std::vector<double> ref(bite::pair_blocks_size(basis, aux, pairs));
  r1.fitter().b_tensor_pairs(basis, pairs, ref.data());
  double diff = 0, big = 0;
  std::size_t o = 0, same = 0, total = 0;
  for (const auto& p : pairs) {
    const auto si = basis.shell(p.i), sj = basis.shell(p.j);
    for (int a = 0; a < si.nfunc; ++a)
      for (int c = 0; c < sj.nfunc; ++c, o += na)
        for (std::size_t q = 0; q < na; ++q) {
          const double b1 = r1.b(si.offset + a, sj.offset + c, q);
          diff = std::max(diff, std::abs(b1 - ref[o + q]));
          big = std::max(big, std::abs(ref[o + q]));
          same += b1 == r4.b(si.offset + a, sj.offset + c, q), ++total;
          if (ref[o + q] == 0.0) CHECK(b1 == 0.0);
        }
  }
  MESSAGE("max|B - bite B| = ", diff, " (max|B| ", big, "), ", total, " elements, ", n, " bf, ", na, " aux");
  // A: the same call, 0. B: X from another Cholesky of the metric, ~eps cond(L): 1.4e-12 of max|B| here
  CHECK(diff <= 1e-11 * big);
  CHECK(same == total);
  for (std::size_t q = 0; q < na; ++q) CHECK(r4.b(0, n - 1, q) == 0.0);  // a screened cross pair
}

// K of the SCF's Fock builds (set_screened_exchange) through BITE's screened RI exchange (bite::RiExchange) where screening
// pays: within its bound 10 x integral_threshold x columns of the unscreened loops, same bits for every thread count.
// Without the switch, for ROHF and for compact molecules: the loops, bit for bit.
TEST_CASE("jk: RI K is screened in extended molecules only, and only in Fock builds") {
  std::vector<std::pair<int, std::array<double, 3>>> at;
  for (int k = 0; k < 8; ++k)
    for (const auto& a : {std::pair<int, std::array<double, 3>>{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}})
      at.push_back({a.first, {a.second[0] + 25.0 * k, a.second[1], a.second[2]}});
  const Molecule far = make_mol(at), one = make_mol({at[0], at[1], at[2]});
  for (const Molecule* mol : {&far, &one}) {
    const bite::Basis basis = load_basis(*mol, "def2-svp"), aux = load_basis(*mol, "def2-universal-jkfit");
    const std::size_t n = basis.nbf(), nw = mol->atoms.size() / 3, per = n / nw;
    Options o1 = with(JKMethod::RI), o4 = o1, oro = o1;
    o1.threads = 1, o4.threads = 4, oro.threads = 4, oro.reference = Reference::RestrictedOpen;
    RIBuilder r1(basis, aux, o1, 0.0), r4(basis, aux, o4, 0.0), loops(basis, aux, o4, 0.0), ro(basis, aux, oro, 0.0);
    loops.set_bite_k(false);
    std::vector<Matrix> C = {Matrix(n, 5 * nw), Matrix(n, 4 * nw)}, D(2, Matrix(n, n));  // orbitals of one water each
    for (std::size_t s = 0; s < 2; ++s) {
      const std::size_t no = C[s].cols / nw;
      for (std::size_t m = 0; m < n; ++m)
        for (std::size_t i = 0; i < no; ++i) C[s](m, m / per * no + i) = 0.3 * std::cos(1.7 * m * (i + 1) + 0.9 * i * i + s);
      for (std::size_t m = 0; m < n; ++m)
        for (std::size_t v = 0; v < n; ++v)
          for (std::size_t i = 0; i < C[s].cols; ++i) D[s](m, v) += C[s](m, i) * C[s](v, i);
    }
    {  // Options::ri_occ_k_from: a screened K that is cheaper than the one of the occupied orbitals alone takes its place
      RIBuilder r(basis, aux, o4, 0.0);
      const std::vector<Matrix> X = {C[0]};
      const auto k = [&](bool screen, bool whole) {
        std::vector<Matrix> K;
        r.set_screened_exchange(screen);
        CHECK(r.set_occupied_only(true) == !whole);
        r.build_occ(X, {}, nullptr, &K);
        r.set_occupied_only(false), r.set_screened_exchange(false);
        return K[0];
      };
      k(true, true);  // nothing is known before the first build
      const Matrix K = k(true, mol == &far), L = k(false, false);
      CHECK(r.screens_k() == (mol == &far));
      for (std::size_t s = 0; s < n; ++s)  // both are exact on the orbitals
        for (std::size_t i = 0; i < X[0].cols; ++i) {
          double d = 0;
          for (std::size_t m = 0; m < n; ++m) d += (K(s, m) - L(s, m)) * X[0](m, i);
          REQUIRE(std::abs(d) < 1e-8);
        }
    }
    D[1](0, 0) -= 0.5;  // eigenvalues of both signs
    const auto same = [&](const Matrix& a, const Matrix& b) { return std::memcmp(a.a.data(), b.a.data(), n * n * sizeof(double)) == 0; };
    for (std::size_t nd = 1; nd <= 2; ++nd)
      for (bool occ : {true, false}) {
        const std::vector<Matrix> X(C.begin(), C.begin() + nd), Dn(D.begin(), D.begin() + nd);
        const auto k = [&](RIBuilder& r, bool screen) {
          std::vector<Matrix> K;
          r.set_screened_exchange(screen);
          if (occ) r.build_occ(X, {}, nullptr, &K);
          else r.build(Dn, nullptr, &K);
          r.set_screened_exchange(false);
          return K;
        };
        const auto K1 = k(r1, true), K4 = k(r4, true);
        CHECK(r4.screens_k() == (mol == &far));
        const auto L = k(loops, true), R = k(ro, true), U = k(r4, false);
        CHECK_FALSE(ro.screens_k());
        for (std::size_t s = 0; s < nd; ++s) {
          double diff = 0;
          for (std::size_t q = 0; q < n * n; ++q)
            diff = std::max({diff, std::abs(K1[s].a[q] - L[s].a[q]), std::abs(K4[s].a[q] - L[s].a[q])});
          CHECK(diff <= 10 * o1.integral_threshold * n + 1e-11);
          if (occ) CHECK(same(K4[s], mol == &far ? K1[s] : L[s]));  // build(): its eigenvectors are not bit-reproducible
          if (occ) CHECK((same(R[s], L[s]) && same(U[s], L[s])));
          else for (std::size_t q = 0; q < n * n; ++q) REQUIRE(std::max(std::abs(R[s].a[q] - L[s].a[q]), std::abs(U[s].a[q] - L[s].a[q])) < 1e-11);
        }
      }
  }
}

// Near-linearly-dependent auxiliary basis (two H atoms 0.00005 A apart): BITE's Auto solver decides Cholesky or the
// eigen pseudo-inverse from its own factor and condition estimate; config B's own product (ri_jk.cpp) follows that
// decision, so B is bite's tensor to rounding times the condition on either path.
TEST_CASE("jk: RI B tensor of an ill-conditioned auxiliary basis equals bite's b_tensor_pairs") {
  const Molecule mol = make_mol({{1, {0, 0, 0}}, {1, {0, 0, 0.0001}}, {8, {0, 0, 2.5}}});
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t na = aux.nbf();
  Options o = with(JKMethod::RI);
  o.threads = 4;
  RIBuilder r(basis, aux, o, 0.0);
  const std::vector<bite::ShellPair> pairs = r.pairs();
  std::vector<double> ref(bite::pair_blocks_size(basis, aux, pairs));
  r.fitter().b_tensor_pairs(basis, pairs, ref.data());
  double diff = 0, big = 0;
  std::size_t o2 = 0;
  for (const auto& p : pairs) {
    const auto si = basis.shell(p.i), sj = basis.shell(p.j);
    for (int a = 0; a < si.nfunc; ++a)
      for (int c = 0; c < sj.nfunc; ++c, o2 += na)
        for (std::size_t q = 0; q < na; ++q) {
          diff = std::max(diff, std::abs(r.b(si.offset + a, sj.offset + c, q) - ref[o2 + q]));
          big = std::max(big, std::abs(ref[o2 + q]));
        }
  }
  MESSAGE("method ", (int)r.fitter().info().method, ", condition ", r.fitter().info().condition, ", dropped ",
          r.fitter().info().ndropped, ", max|B - bite B| = ", diff, " (max|B| ", big, ")");
  CHECK(r.fitter().info().method == bite::FitInfo::Method::EigenPseudoInverse);  // the case exercises the eigen path
  CHECK(diff <= 1e-8 * big);
}

TEST_CASE("jk: RI with an empty density: zero rank gives K = 0, a spin without orbitals gives K = 0") {
  const Molecule mol = methyl();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf();
  SCF scf(mol, basis, with(JKMethod::Direct, true));
  const Result r = scf.run();
  REQUIRE(r.converged);
  RIBuilder ri(basis, aux, with(JKMethod::RI, true), 0.0);
  REQUIRE(ri.in_core());

  // D = 0: no eigenvalue above the rank cut, nothing to contract
  const Built zero = build(ri, {Matrix(n, n), Matrix(n, n)});
  CHECK(max_abs(zero.K) == 0.0);
  CHECK(max_abs(zero.J) == 0.0);
  std::vector<Matrix> none = {Matrix(n, 0), Matrix(n, 0)}, Dz = {Matrix(n, n), Matrix(n, n)};
  Built zo;
  ri.build_occ(none, Dz, &zo.J, &zo.K);
  CHECK(max_abs(zo.K) == 0.0);
  CHECK(max_abs(zo.J) == 0.0);

  // alpha electrons only (the beta block has no columns)
  const std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha), Matrix(n, 0)};
  const std::vector<Matrix> D = {la::gemm(C[0], false, C[0], true), Matrix(n, n)};
  Built dens, orb;
  ri.build(D, &dens.J, &dens.K);
  ri.build_occ(C, D, &orb.J, &orb.K);
  MESSAGE("alpha only: orbital vs density path K ", max_diff(orb.K, dens.K), ", J ", max_diff(orb.J, dens.J));
  CHECK(max_abs({orb.K[1]}) == 0.0);
  CHECK(max_abs({orb.K[0]}) > 0.1);
  CHECK(max_diff(orb.K, dens.K) < 1e-10);
  CHECK(max_diff(orb.J, dens.J) < 1e-10);
}

// Direct RI-K stays RI-K however many passes over the integrals it needs (it used to be replaced by the exact K beyond
// two passes, a different number: RI differs from it by about 1e-3). Tolerance 1e-10, as for one pass.
TEST_CASE("jk: direct RI-K: more than two passes and one pass both give the in-core RI-K") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  SCF scf(mol, basis, with(JKMethod::Direct));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
  const std::vector<Matrix> D = {la::gemm(C[0], false, C[0], true)};
  const Matrix Dfull = random_symmetric(n, 9);  // rank n

  const Options o = with(JKMethod::RI);
  RIBuilder core(basis, aux, o, 0.0);
  REQUIRE(core.in_core());
  const Built exact = build(*make_jk(basis, nullptr, with(JKMethod::Direct)), D);
  const Built exact_full = build(*make_jk(basis, nullptr, with(JKMethod::Direct)), {Dfull});
  const Built ri_occ = [&] {
    Built b;
    core.build_occ(C, D, &b.J, &b.K);
    return b;
  }();
  const Built ri_full = build(core, {Dfull});

  // budget of 0.01 MB: one column of Z does not fit, rank 5 (orbitals) and rank 24 need far more than two passes
  Options osmall = o;
  osmall.memory_mb = 0.01;
  osmall.spill = Spill::Never;  // B recomputed every pass
  RIBuilder many(basis, aux, osmall, 0.0);
  REQUIRE_FALSE(many.in_core());
  Built b1, b2;
  many.build_occ(C, D, &b1.J, &b1.K);
  many.build({Dfull}, &b2.J, &b2.K);
  CHECK(many.last_passes() > 2);  // B recomputed several times per build (the one-time note at verbosity 1)
  MESSAGE("many passes: K - in-core RI K ", max_diff(b1.K, ri_occ.K), " (orbitals), ", max_diff(b2.K, ri_full.K),
          " (rank n); RI - exact K ", max_diff(ri_occ.K, exact.K), ", ", max_diff(ri_full.K, exact_full.K));
  CHECK(max_diff(b1.K, ri_occ.K) < 1e-10);
  CHECK(max_diff(b2.K, ri_full.K) < 1e-10);
  CHECK(max_diff(ri_occ.K, exact.K) > 1e-6);  // the exact K is a different number: the check above can tell them apart
  CHECK(max_diff(b1.J, ri_occ.J) < 1e-10);    // J is the fitter's RI-J in both

  // budget of six columns of Z (z = 8 nbf naux bytes per column): B does not fit, Z gets half (three columns), rank 5 in two passes
  Options oone = o;
  oone.memory_mb = (6.0 * 8.0 * n * na + RIBuilder::thread_buffer_bytes(n, na, 1, oone.threads)) / 0.75 / 1048576.0;  // plus the thread buffers
  RIBuilder one(basis, aux, oone, 0.0);
  REQUIRE_FALSE(one.in_core());
  Built b3;
  one.build_occ(C, D, &b3.J, &b3.K);
  CHECK(one.last_passes() == 2);  // half the budget holds Z: three columns, rank 5 in two passes (at most two: no note)
  MESSAGE("one pass: K - in-core RI K ", max_diff(b3.K, ri_occ.K), ", K - exact K ", max_diff(b3.K, exact.K));
  CHECK(max_diff(b3.K, ri_occ.K) < 1e-10);
  CHECK(max_diff(b3.K, exact.K) > 1e-6);
}

// ---- SCF::set_jk_builder (issue #5): the host callback is DUSK's own exact builder behind the public contract ----

namespace {

struct HookStats {
  int calls = 0, k_calls = 0, max_nd = 0;
};

// Callback that forwards to DUSK's integral-direct builder (the reference path) and counts its calls
JKCallback exact_hook(const bite::Basis& basis, const Options& opt, HookStats& st) {
  std::shared_ptr<JKBuilder> jk = make_jk(basis, nullptr, opt);
  return [jk, &st](const Matrix* D, int nd, Matrix* J, Matrix* K) {
    ++st.calls;
    st.max_nd = std::max(st.max_nd, nd);
    if (K) ++st.k_calls;
    std::vector<Matrix> d(D, D + nd), j, k;
    jk->build(d, &j, K ? &k : nullptr);
    for (int s = 0; s < nd; ++s) {
      J[s] = j[s];
      if (K) K[s] = k[s];
    }
  };
}

// Run with and without the hook; the energies agree to 1e-9 Eh in the same number of iterations
HookStats hook_vs_plain(const Molecule& mol, const char* basis_name, Options o, bool expect_response = false) {
  o.jk = JKMethod::Direct;
  const bite::Basis basis = load_basis(mol, basis_name);
  SCF plain(mol, basis, o);
  const Result r0 = plain.run();
  HookStats st;
  SCF hooked(mol, basis, o);
  hooked.set_jk_builder(exact_hook(basis, o, st));
  const Result r1 = hooked.run();
  MESSAGE("hook: E ", r1.energy, ", E - E(plain) ", r1.energy - r0.energy, ", iterations ", r1.iterations, " / ", r0.iterations,
          ", callback calls ", st.calls);
  CHECK(r0.converged);
  CHECK(r1.converged);
  CHECK(std::abs(r1.energy - r0.energy) <= 1e-9);
  CHECK(r1.iterations == r0.iterations);
  CHECK(st.calls > 0);
  CHECK(st.calls >= r1.fock_builds + r1.response_builds - 1);  // the build after the first step mixes J/K it has
  if (expect_response) CHECK(r1.response_builds > 0);
  return st;
}

}  // namespace

TEST_CASE("jk: external J/K builder, RHF water STO-3G: same energy and iterations, one density per call") {
  const HookStats st = hook_vs_plain(water(), "sto-3g", tight());
  CHECK(st.max_nd == 1);
}

TEST_CASE("jk: external J/K builder, UHF methyl STO-3G: two densities per call") {
  const HookStats st = hook_vs_plain(methyl(), "sto-3g", tight(true));
  CHECK(st.max_nd == 2);
}

TEST_CASE("jk: external J/K builder, B3LYP water RKS: K requested for the hybrid, J-only never") {
  Options o = tight();
  o.method = "b3lyp";
  o.grid_level = 1;
  const HookStats st = hook_vs_plain(water(), "sto-3g", o);
  CHECK(st.k_calls == st.calls);
}

TEST_CASE("jk: external J/K builder, PBE water RKS: K is not requested") {
  Options o = tight();
  o.method = "pbe";
  o.grid_level = 1;
  const HookStats st = hook_vs_plain(water(), "sto-3g", o);
  CHECK(st.k_calls == 0);
}

TEST_CASE("jk: external J/K builder, second-order solver (RHF and UHF): response products go through the hook") {
  Options o = tight();
  o.second_order = SecondOrder::On;
  hook_vs_plain(water(), "sto-3g", o, true);
  Options u = tight(true);
  u.second_order = SecondOrder::On;
  hook_vs_plain(methyl(), "sto-3g", u, true);
}

// Options::confirm_convergence (NoSpherA2): the confirmation iteration builds F again at the converged density; when the
// last iteration's J/K were a full double-precision build of that density (second order), they are kept: one J/K call
// fewer than Fock builds + response builds, the same energy. Under DIIS the last build may be incremental: built again.
TEST_CASE("jk: the confirmation iteration keeps the full J/K build of its density (one J/K call fewer)") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  for (SecondOrder so : {SecondOrder::On, SecondOrder::Off}) {
    CAPTURE(so == SecondOrder::On);
    for (const char* method : {"hf", "pbe0"}) {
      CAPTURE(method);
      Options o = tight();
      o.jk = JKMethod::Direct;
      o.method = method;
      o.grid_level = 1;
      o.second_order = so;
      o.incremental_fock = true;
      const Result ref = SCF(mol, basis, o).run();
      o.confirm_convergence = true;
      HookStats st;
      SCF s(mol, basis, o);
      s.set_jk_builder(exact_hook(basis, o, st));
      const Result r = s.run();
      const std::string what = std::string(method) + (so == SecondOrder::On ? " second order" : " DIIS");
      MESSAGE(what, ": ", r.iterations, " iterations, ", r.fock_builds,
              " Fock + ", r.response_builds, " response builds, ", st.calls, " J/K calls, E - E(unconfirmed) ", r.energy - ref.energy);
      REQUIRE(r.converged);
      CHECK(std::abs(r.energy - ref.energy) < 1e-9);
      if (so == SecondOrder::On) CHECK(st.calls == r.fock_builds + r.response_builds - 1);
      else CHECK(st.calls >= r.fock_builds + r.response_builds - 2);  // and the one after the first step
    }
  }
}

// FockModel::reuse_built directly: a stale build must never be kept. Same density after a full build: no J/K call, the same
// F bit for bit; another density (also a tiny change), or the last build incremental: built afresh, F equal to a new model's.
TEST_CASE("jk: reuse_built keeps a build only for a bitwise-equal density of a full build") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "sto-3g");
  for (const char* method : {"hf", "pbe0"}) {
    CAPTURE(method);
    Options o = tight();
    o.jk = JKMethod::Direct;
    o.method = method;
    o.grid_level = 1;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    const std::vector<Term> none;
    HookStats st;
    FockModel m(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false, exact_hook(basis, o, st));
    auto fresh = [&](const std::vector<Matrix>& D) {
      HookStats s2;
      FockModel f(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false, exact_hook(basis, o, s2));
      std::vector<Matrix> F;
      f.build(D, true, F, nullptr, false);
      return F;
    };
    auto same = [](const Matrix& a, const Matrix& b) { return a.a == b.a; };
    const std::vector<Matrix> D1 = {r.wfn.D[0]};
    std::vector<Matrix> D2 = D1, F;
    D2[0].a[3] = std::nextafter(D2[0].a[3], 1.0);  // one ulp
    const std::vector<Matrix> Fref1 = fresh(D1), Fref2 = fresh(D2);
    m.build(D1, true, F, nullptr, false);
    const int c1 = st.calls;
    CHECK(same(F[0], Fref1[0]));
    m.reuse_built = true;  // same density, full build: kept
    m.build(D1, true, F, nullptr, false);
    CHECK(st.calls == c1);
    CHECK(same(F[0], Fref1[0]));
    CHECK_FALSE(m.reuse_built);  // reset by build()
    m.reuse_built = true;  // one ulp elsewhere: built afresh
    m.build(D2, true, F, nullptr, false);
    CHECK(st.calls == c1 + 1);
    CHECK(same(F[0], Fref2[0]));
    m.build(D1, false, F, nullptr, false);  // incremental build of D1 (the change D1 - D2)
    const int c3 = st.calls;
    CHECK(c3 == c1 + 2);
    m.reuse_built = true;  // the last build was incremental: not kept
    m.build(D1, true, F, nullptr, false);
    CHECK(st.calls == c3 + 1);
    CHECK(same(F[0], Fref1[0]));
    m.build(D1, true, F, nullptr, false);  // flag unset: always built
    CHECK(st.calls == c3 + 2);
  }
}

TEST_CASE("jk: external J/K builder is refused for range-separated exchange and for RI, and can be removed") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "sto-3g");
  HookStats st;
  {
    Options o = tight();
    o.method = "wb97x";
    o.grid_level = 1;
    SCF scf(mol, basis, o);
    scf.set_jk_builder(exact_hook(basis, o, st));
    CHECK_THROWS_AS(scf.run(), std::invalid_argument);
  }
  {
    Options o = tight();
    Options oh = tight();
    oh.jk = JKMethod::Direct;
    o.jk = JKMethod::RI;
    SCF scf(mol, basis, o);
    scf.set_jk_builder(exact_hook(basis, oh, st));
    CHECK_THROWS_AS(scf.run(), std::invalid_argument);
  }
  CHECK(st.calls == 0);
  {  // an empty function restores DUSK's builders
    Options o = tight();
    o.jk = JKMethod::Direct;
    SCF scf(mol, basis, o);
    scf.set_jk_builder(exact_hook(basis, o, st));
    scf.set_jk_builder({});
    CHECK(scf.run().converged);
    CHECK(st.calls == 0);
  }
}
// The per-thread buffers of RI-K (private K, gather buffers) are part of Options::memory_mb: a limit that holds B but not B
// plus the buffers sends B to the direct path, and the energy does not change.
TEST_CASE("jk: RI memory_mb counts the per-thread buffers, same energy, estimate within the limit, 1 and 2 threads") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  for (const int threads : {1, 2}) {
    Options big = with(JKMethod::RI);
    big.threads = threads;
    RIBuilder full(basis, aux, big, 0.0);
    REQUIRE(full.in_core());
    const std::size_t R = full.thread_bytes();
    CHECK(R == RIBuilder::thread_buffer_bytes(basis.nbf(), aux.nbf(), 1, threads));
    const double b_bytes = double(full.estimated_bytes() - R) - double(std::min(big.memory_mb / 4, 256.0) * 1048576.0);
    CHECK(full.estimated_bytes() <= big.memory_mb * 1048576.0);
    // B alone fits 3/4 of the limit (the old rule: in core), B plus half the thread buffers does not
    Options small = big;
    small.memory_mb = (b_bytes + 0.5 * R) / 0.75 / 1048576.0;
    RIBuilder lim(basis, aux, small, 0.0);
    CHECK_FALSE(lim.in_core());
    MESSAGE(threads, " thread(s): B ", b_bytes, " bytes, thread buffers ", R, " bytes, limit ", small.memory_mb * 1048576.0,
            " bytes, estimate ", lim.estimated_bytes());
    CHECK(lim.estimated_bytes() <= small.memory_mb * 1048576.0);
    auto energy = [&](const Options& o) {
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      REQUIRE(r.converged);
      return r.energy;
    };
    const double e0 = energy(big), e1 = energy(small);
    MESSAGE("E(unlimited) - E(limited) = ", e0 - e1);
    CHECK(std::abs(e0 - e1) < 1e-10);
  }
}

TEST_CASE("jk: J/K builders and the XC cache share memory_mb (wB97X RI, small memory_mb): reported bytes within it") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  constexpr double MB = 1048576.0;
  Options o = with(JKMethod::RI);
  o.method = "wb97x";
  o.threads = 2;
  SCF scf(mol, basis, o);
  std::vector<Term> none;
  struct Plan {
    FockModel::MemoryPlan p;
    bool jk_core, sr_core;
    double xc_bytes;
  };
  auto plan = [&](const Options& op) {
    FockModel m(mol, basis, &aux, op, scf.core_hamiltonian(), none, false);
    const auto* jk = dynamic_cast<const RIBuilder*>(m.jk());
    const auto* sr = dynamic_cast<const RIBuilder*>(m.jk_short());
    REQUIRE(jk);
    REQUIRE(sr);
    REQUIRE(m.xc());
    const FockModel::MemoryPlan& p = m.memory_plan();
    CHECK(p.total == op.memory_mb * MB);
    CHECK(p.jk == double(jk->memory_bytes()));
    CHECK(p.jk_sr == double(sr->memory_bytes()));
    // the K(erfc) builder within what the K(1/r) builder left of the 3/4, B Co only next to both
    CHECK(p.jk_sr <= std::max(0.0, 0.75 * p.total - p.jk));
    CHECK(p.jk + p.jk_sr + p.response <= std::max(0.75 * p.total, p.jk));
    // the Vxc buffers of one chunk are kept even below about 64 MB (then the AO cache is off)
    const double ao = double(m.xc()->ao_cache_bytes()), buf = double(m.xc()->buffer_bytes());
    const double xc = ao + std::min(buf, p.xc);
    CHECK(ao <= std::max(0.0, p.xc - buf));
    MESSAGE("memory_mb ", op.memory_mb, ": jk ", p.jk, " (in core ", jk->in_core(), "), jk_sr ", p.jk_sr, " (in core ",
            sr->in_core(), "), response ", p.response, ", scf ", p.scf, ", xc ", p.xc, " (held ", xc, ")");
    // everything the SCF stage counts fits memory_mb
    CHECK(p.jk + p.jk_sr + p.response + p.reserved + p.scf + xc <= p.total);
    return Plan{p, jk->in_core(), sr->in_core(), xc};
  };
  // generous: both tensors in core, the XC object caches the whole (small) grid
  const Plan big = plan(o);
  CHECK(big.jk_core);
  CHECK(big.sr_core);
  // a limit at which one tensor fits 3/4 of it but the two do not: before, each builder planned with 3/4 of it (both in
  // core, 1.5 x the limit); now each gets half of the 3/4 and runs integral-direct RI (B in batches, one pass)
  RIBuilder probe(basis, aux, o, 0.0);
  REQUIRE(probe.in_core());
  const double R = double(probe.thread_bytes());
  const double b = double(probe.estimated_bytes()) - R - std::min(o.memory_mb / 4, 256.0) * MB;
  Options small = o;
  small.memory_mb = 2.4 * (b + R) / MB;
  const Plan lim = plan(small);
  CHECK_FALSE(lim.jk_core);
  CHECK_FALSE(lim.sr_core);
  CHECK(lim.p.jk + lim.p.jk_sr <= 0.75 * lim.p.total);
  // same energy: integral-direct RI is the same fit (one pass over B)
  auto energy = [&](const Options& op) {
    SCF s(mol, basis, op);
    s.set_aux_basis(aux);
    const Result r = s.run();
    REQUIRE(r.converged);
    return r.energy;
  };
  const double e0 = energy(o), e1 = energy(small);
  MESSAGE("E(memory_mb ", o.memory_mb, ") - E(memory_mb ", small.memory_mb, ") = ", e0 - e1);
  CHECK(std::abs(e0 - e1) < 1e-10);
}

TEST_CASE("jk: hessian_df's tensor and the buffers of the direct Fock builds share 3/4 of memory_mb") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), haux = load_basis(mol, "def2-universal-jkfit");
  constexpr double MB = 1048576.0;
  std::vector<Term> none;
  for (const char* method : {"b3lyp", "wb97x"}) {
    int fitted = 0, cut = 0;
    for (const double mb : {0.2, 2.0, 3.0, 4.0, 6.0, 8.0, 200.0}) {
      Options o = with(JKMethod::Direct);
      o.method = method, o.threads = 8, o.hessian_df = true, o.memory_mb = mb;
      SCF scf(mol, basis, o);
      FockModel plain(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false);
      FockModel m(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false, {}, &haux);
      const FockModel::MemoryPlan& p = m.memory_plan();
      if (p.reserved == 0) {  // dropped: as without the option
        CHECK(p.jk == plain.memory_plan().jk);
        continue;
      }
      Options r = o;
      r.jk = JKMethod::RI, r.memory_mb = p.reserved / 0.75 / MB;
      double need = double(RIBuilder::in_core_bytes(basis, haux, r, 0.0));
      if (m.jk_short()) need += double(RIBuilder::in_core_bytes(basis, haux, r, -dft::parse_functional(method).omega));
      CHECK(need + std::max(p.jk, p.jk_sr) <= 0.75 * p.total);
      CHECK(p.xc <= 0.25 * p.total);
      ++fitted, cut += p.jk < plain.memory_plan().jk;
      MESSAGE(method, " memory_mb ", mb, ": tensor ", need, ", buffers ", p.jk, " (without the option ", plain.memory_plan().jk, ")");
    }
    CHECK(fitted > 0);
    CHECK(fitted < 7);
    CHECK(cut > 0);
  }
}

TEST_CASE("jk: the SCF memory plan counts the XC work scratch and the integral-direct buffers; energies do not change") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  constexpr double MB = 1048576.0;
  std::vector<Term> none;
  for (const bool uhf : {false, true}) {
    Options o = with(JKMethod::Direct, uhf);
    o.method = "b3lyp";
    o.threads = 2;
    SCF scf(mol, basis, o);
    const std::size_t n = basis.nbf();
    // the builder reports the buffers of a two-density J and K build: 4 a thread (2 threads), within 3/4 of memory_mb
    for (const double mb : {o.memory_mb, 2.0}) {
      Options op = o;
      op.memory_mb = mb;
      FockModel m(mol, basis, nullptr, op, scf.core_hamiltonian(), none, uhf);
      const FockModel::MemoryPlan& p = m.memory_plan();
      CHECK(p.jk == double(m.jk()->memory_bytes()));
      CHECK(p.jk == std::min(std::floor(0.75 * mb * MB), double(4 * 2 * 4 * n * n * sizeof(double))));
      REQUIRE(m.xc());
      const double work = double(m.xc()->work_bytes()), ao = double(m.xc()->ao_cache_bytes());
      CHECK(work > 0);
      // the work scratch comes out of the XC share first, the AO cache only from what it and the buffers leave
      CHECK(ao <= std::max(0.0, p.xc - work - double(m.xc()->buffer_bytes())));
      MESSAGE("memory_mb ", mb, (uhf ? " UKS" : " RKS"), ": jk ", p.jk, ", xc ", p.xc, " (work ", work, ", AO cache ", ao, ")");
      if (mb == o.memory_mb) CHECK(p.jk + p.scf + work + double(m.xc()->buffer_bytes()) + ao <= p.total);
    }
  }
  // the polarised response kernel is counted for UKS: 24 against 7 doubles a grid point
  Options o = with(JKMethod::Direct);
  o.method = "b3lyp";
  o.threads = 2;
  SCF scf(mol, basis, o);
  FockModel r(mol, basis, nullptr, o, scf.core_hamiltonian(), none, false), u(mol, basis, nullptr, o, scf.core_hamiltonian(), none, true);
  CHECK(double(u.xc()->work_bytes() - r.xc()->work_bytes()) == 8.0 * 17 * double(r.xc()->grid().size()));
  // neither the window of the direct builder nor the smaller AO cache changes a bit of the energy (DIIS alone: the model
  // Hessian of the quasi-Newton steps needs memory of its own and is left out at 2 MB)
  auto energy = [&](double mb) {
    Options op = o;
    op.memory_mb = mb, op.second_order = SecondOrder::Off;
    SCF s(mol, basis, op);
    const Result res = s.run();
    REQUIRE(res.converged);
    return res.energy;
  };
  CHECK(energy(o.memory_mb) == energy(2.0));
}

// ---- B on disk (Options::spill, scratch_dir): tolerances fixed before the first run, 1e-10 in K and in the energy ----
TEST_CASE("jk: ScratchFile round trip, deleted with the object, no room and a missing directory throw; keep_on_disk") {
  std::filesystem::path where;
  {
    ScratchFile f("", 1000);
    where = f.path();
    CHECK(std::filesystem::exists(where));
    CHECK(where.parent_path() == std::filesystem::current_path());
    const std::vector<double> a = {1.5, -2.25, 3.0}, b = {4.0, 5.0};
    CHECK(f.append(a.data(), a.size()) == 0);
    CHECK(f.append(b.data(), b.size()) == 3);
    std::vector<double> x(2), y(3);
    f.read(3, x.data(), 2);
    f.read(0, y.data(), 3);
    CHECK(x == b);
    CHECK(y == a);
    CHECK_THROWS_AS(f.read(4, x.data(), 2), std::runtime_error);  // beyond what was written
  }
  CHECK_FALSE(std::filesystem::exists(where));
  CHECK_THROWS_AS(ScratchFile("no/such/directory/dusk", 8), std::runtime_error);
  try {
    ScratchFile f("", std::size_t(1) << 62);
    FAIL("no exception");
  } catch (const std::runtime_error& e) {
    MESSAGE(std::string(e.what()));
    CHECK(std::string(e.what()).find("MB needed") != std::string::npos);
  }
  CHECK(keep_on_disk(Spill::Auto, 1.0, 0.5));
  CHECK(keep_on_disk(Spill::Auto, 1.0, 0.8));
  CHECK_FALSE(keep_on_disk(Spill::Auto, 1.0, 0.9));
  CHECK_FALSE(keep_on_disk(Spill::Never, 1.0, 0.0));
  CHECK(keep_on_disk(Spill::Always, 1.0, 100.0));

  // SpillMeter: re-checked on every read, a drop is for good
  SpillMeter m(Spill::Auto, 0, "test data");
  CHECK(m.wanted());
  m.compute(1.0);
  CHECK(m.read(0.5));
  CHECK(m.read(0.7));
  CHECK_FALSE(m.read(0.9));  // the cache stopped holding the file
  CHECK(m.dropped());
  CHECK_FALSE(m.wanted());
  CHECK_FALSE(m.read(0.1));  // no way back
  SpillMeter always(Spill::Always, 0, "test data");
  always.compute(1.0);
  CHECK(always.read(50.0));
  always.drop("a read error");
  CHECK_FALSE(always.wanted());
  CHECK_FALSE(SpillMeter(Spill::Never, 0, "test data").wanted());
}

TEST_CASE("jk: RI B on disk gives the in-core K and energy; many passes stay RI; no disk falls back to recomputing") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf();
  SCF hf(mol, basis, with(JKMethod::Direct));
  const Result r = hf.run();
  REQUIRE(r.converged);
  const std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
  const std::vector<Matrix> D = {la::gemm(C[0], false, C[0], true)};
  const Options o = with(JKMethod::RI);
  RIBuilder core(basis, aux, o, 0.0);
  REQUIRE(core.in_core());
  Built ref;
  core.build_occ(C, D, &ref.J, &ref.K);

  // B does not fit, one pass (six columns of Z): the first build writes B, the second reads it back
  Options one = o;
  one.memory_mb = (6.0 * 8.0 * n * na + RIBuilder::thread_buffer_bytes(n, na, 1, one.threads)) / 0.75 / 1048576.0;
  one.spill = Spill::Always;
  std::filesystem::path file;
  {
    RIBuilder disk(basis, aux, one, 0.0);
    REQUIRE_FALSE(disk.in_core());
    Built b1, b2;
    disk.build_occ(C, D, &b1.J, &b1.K);
    REQUIRE(disk.on_disk());
    file = disk.scratch_path();
    CHECK(std::filesystem::exists(file));
    disk.build_occ(C, D, &b2.J, &b2.K);
    CHECK(disk.on_disk());
    MESSAGE("B on disk: K - in-core K ", max_diff(b1.K, ref.K), ", file ", file.string());
    CHECK(max_diff(b1.K, ref.K) < 1e-10);
    CHECK(identical(b2.K, b1.K));  // read back what was computed: the same bits
  }
  CHECK_FALSE(std::filesystem::exists(file));

  // many passes (0.01 MB): B on disk, RI-K
  Options many = o;
  many.memory_mb = 0.01;
  many.spill = Spill::Always;
  RIBuilder m(basis, aux, many, 0.0);
  Built bm;
  m.build_occ(C, D, &bm.J, &bm.K);
  CHECK(m.on_disk());
  MESSAGE("many passes on disk: K - in-core K ", max_diff(bm.K, ref.K));
  CHECK(max_diff(bm.K, ref.K) < 1e-10);

  // Never, and a directory that does not exist: recomputed, the same K
  for (const bool missing : {false, true}) {
    Options x = one;
    if (missing) x.scratch_dir = "no/such/directory/dusk";
    else x.spill = Spill::Never;
    RIBuilder rb(basis, aux, x, 0.0);
    Built b;
    rb.build_occ(C, D, &b.J, &b.K);
    rb.build_occ(C, D, &b.J, &b.K);
    CHECK_FALSE(rb.on_disk());
    CHECK(rb.scratch_path().empty());
    CHECK(max_diff(b.K, ref.K) < 1e-10);
  }

  // the SCF energy with B on disk equals the one with B in core
  auto energy = [&](const Options& opt) {
    SCF scf(mol, basis, opt);
    scf.set_aux_basis(aux);
    const Result res = scf.run();
    REQUIRE(res.converged);
    return res.energy;
  };
  const double e0 = energy(o), e1 = energy(one);
  MESSAGE("E(B in core) - E(B on disk) = ", e0 - e1);
  CHECK(std::abs(e0 - e1) < 1e-10);
}

// ---- stored integrals on disk (SpilledJK); tolerances fixed before the first run: streamed = in memory bit for bit,
// against integral-direct and in the energy 1e-10 ----
TEST_CASE("jk: stored integrals on disk: bit-identical to memory, eri_file kept and reused, failures integral-direct") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  const std::size_t n = basis.nbf();
  const std::vector<Matrix> D = {random_symmetric(n, 31), random_symmetric(n, 32)};
  const Options big = with(JKMethod::Stored);
  StoredJK mem(basis, big);
  const Built ref = build(mem, D);
  const Built direct = build(*make_jk(basis, nullptr, with(JKMethod::Direct)), D);
  Options small = big;
  small.memory_mb = 0.01;
  auto direct_jk = [&] { return make_jk(basis, nullptr, with(JKMethod::Direct)); };

  std::filesystem::path file;
  {
    Options a = small;
    a.spill = Spill::Always;
    SpilledJK s(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
    REQUIRE(s.on_disk());
    file = s.file();
    CHECK(std::filesystem::exists(file));
    CHECK(file.parent_path() == std::filesystem::current_path());
    const Built b1 = build(s, D), b2 = build(s, D);
    CHECK(s.on_disk());
    CHECK(identical(b1.J, ref.J));
    CHECK(identical(b1.K, ref.K));
    CHECK(identical(b2.K, ref.K));
  }
  CHECK_FALSE(std::filesystem::exists(file));

  // Options::eri_file: written by the first builder, kept, opened (not recomputed) by the second
  const ScratchName reserved(testing_dusk::temp_dir().string(), 0);  // a unique name, removed at the end
  const std::filesystem::path eri = reserved.path();
  std::filesystem::remove(eri);
  {
    Options a = small;
    a.spill = Spill::Always;
    a.eri_file = eri.string();
    {
      SpilledJK s(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
      REQUIRE(s.on_disk());
      CHECK(s.file() == eri);
      CHECK(identical(build(s, D).K, ref.K));
    }
    REQUIRE(std::filesystem::exists(eri));
    const auto written = std::filesystem::last_write_time(eri);
    SpilledJK again(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
    REQUIRE(again.on_disk());
    CHECK(std::filesystem::last_write_time(eri) == written);
    CHECK(identical(build(again, D).J, ref.J));
  }

  // Auto: kept or dropped by the timing of the first build; the result is right either way
  {
    Options a = small;
    SpilledJK s(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
    const Built b1 = build(s, D), b2 = build(s, D);
    MESSAGE("spill Auto after one timed build: ", std::string(s.on_disk() ? "kept on disk" : "dropped, integral-direct"));
    CHECK(max_diff(b1.K, direct.K) < 1e-10);
    CHECK(max_diff(b2.J, direct.J) < 1e-10);
  }

  // a write limit no disk can keep: integral-direct from the start, the same bits as DirectJK, no file left; Always ignores it
  for (const bool named : {false, true}) {
    const ScratchName dir_name(testing_dusk::temp_dir().string(), 0);
    const std::filesystem::path dir = dir_name.path().string() + ".d";
    std::filesystem::create_directory(dir);
    Options a = small;
    a.spill_write_seconds = 1e-12;
    a.scratch_dir = dir.string();
    if (named) a.eri_file = (dir / "eri").string();
    {
      SpilledJK s(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
      CHECK_FALSE(s.on_disk());
      CHECK(std::filesystem::is_empty(dir));
      const Built b = build(s, D);
      CHECK(identical(b.J, direct.J));
      CHECK(identical(b.K, direct.K));
      a.spill_write_seconds = 1e5;
      SpilledJK kept(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
      CHECK(kept.on_disk());
      CHECK(identical(build(kept, D).K, ref.K));
      a.spill = Spill::Always;
      a.eri_file.clear();
      a.spill_write_seconds = 1e-12;
      SpilledJK always(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
      CHECK(always.on_disk());
    }
    std::filesystem::remove_all(dir);
  }

  // an invalid limit is refused by name, whether or not the integrals fit in memory
  for (const double bad : {-1.0, std::numeric_limits<double>::quiet_NaN()})
    for (Options a : {big, small}) {
      a.spill_write_seconds = bad;
      std::string what;
      try {
        SCF scf(mol, basis, a);
        (void)scf.run();
      } catch (const std::invalid_argument& e) {
        what = e.what();
      }
      CHECK(what.find("spill_write_seconds") != std::string::npos);
    }

  // no such directory: integral-direct from the start, the same J and K
  {
    Options a = small;
    a.spill = Spill::Always;
    a.scratch_dir = "no/such/directory/dusk";
    SpilledJK s(basis, a, 0.0, stored_jk_bytes(basis, a), direct_jk());
    CHECK_FALSE(s.on_disk());
    CHECK(s.file().empty());
    const Built b = build(s, D);
    CHECK(max_diff(b.K, direct.K) < 1e-10);
    CHECK(max_diff(b.J, direct.J) < 1e-10);
  }

  // the SCF energy with the stored integrals on disk equals the one with them in memory
  auto energy = [&](const Options& opt) {
    SCF scf(mol, basis, opt);
    const Result r = scf.run();
    REQUIRE(r.converged);
    return r.energy;
  };
  Options a = small;
  a.spill = Spill::Always;
  const double e0 = energy(big), e1 = energy(a);
  MESSAGE("E(stored in memory) - E(stored on disk) = ", e0 - e1);
  CHECK(std::abs(e0 - e1) < 1e-10);
}

// The spill choice never changes the result: K stays RI-K under Auto however many passes (B from disk, or recomputed if
// reading loses), and also without a usable disk (here a scratch directory that does not exist), so the energy is the
// in-core RI energy. Tolerance fixed before the run: 1e-10.
// ---- Options::eri_file written in the background (backlog Y2): byte for byte the synchronous file, complete when
// SCF::run returns, read back by a second builder that waits for it, a write error still thrown by run() ----
TEST_CASE("jk: stored integrals saved in the background equal the synchronous file and are read back") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  const std::size_t n = basis.nbf();
  const std::vector<Matrix> D = {random_symmetric(n, 41), random_symmetric(n, 42)};
  const std::string dir = testing_dusk::temp_dir().string();
  const ScratchName r1(dir, 0), r2(dir, 0), r3(dir, 0);  // unique names, removed at the end
  const std::filesystem::path sync = r1.path(), bg = r2.path(), via_scf = r3.path();
  for (const auto& f : {sync, bg, via_scf}) std::filesystem::remove(f);
  auto content = [](const std::filesystem::path& f) {
    std::ifstream in(f, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  auto calls = [](const TimerTable& t, const char* name) -> long {
    for (const auto& e : t.entries())
      if (std::strcmp(e.name, name) == 0) return static_cast<long>(e.calls);
    return 0;
  };
  const Options o = with(JKMethod::Stored);
  StoredJK mem(basis, o);
  mem.save(sync);
  const Built ref = build(mem, D);
  REQUIRE(std::filesystem::exists(sync));
  {
    Options a = o;
    a.eri_file = bg.string();
    const auto jk = make_jk(basis, nullptr, a, 0.0, nullptr, true);
    const Built b = build(*jk, D);  // while the file may still be written
    CHECK(identical(b.J, ref.J));
    CHECK(identical(b.K, ref.K));
    TimerTable t;
    std::unique_ptr<JKBuilder> reader;
    {
      const TimerScope scope(t);
      reader = make_jk(basis, nullptr, a);  // waits for the save, then reads the file
    }
    CHECK(calls(t, "stored_eri_load") == 1);
    CHECK(calls(t, "stored_eri_setup") == 0);
    CHECK(identical(build(*reader, D).K, ref.K));
    CHECK(finish_eri_save(bg) >= 0);
    CHECK(finish_eri_save(bg) == -1);  // collected once
  }
  REQUIRE(std::filesystem::exists(bg));
  CHECK_FALSE(std::filesystem::exists(bg.string() + ".tmp"));
  CHECK(content(bg) == content(sync));

  SCF plain(mol, basis, o);
  const Result r0 = plain.run();
  REQUIRE(r0.converged);
  {
    Options a = o;
    a.eri_file = via_scf.string();
    SCF scf(mol, basis, a);
    const Result r = scf.run();
    REQUIRE(r.converged);
    CHECK(std::abs(r.energy - r0.energy) < 1e-12);
    CHECK(calls(scf_last_timers(), "stored_eri_setup") == 1);
    // complete when run() returns, while the SCF and its builder are still alive
    REQUIRE(std::filesystem::exists(via_scf));
    CHECK_FALSE(std::filesystem::exists(via_scf.string() + ".tmp"));
    CHECK(content(via_scf) == content(sync));
    CHECK(finish_eri_save(via_scf) == -1);  // run() collected it
    SCF again(mol, basis, a);
    CHECK(std::abs(again.run().energy - r0.energy) < 1e-12);
    CHECK(calls(scf_last_timers(), "stored_eri_load") == 1);
    CHECK(calls(scf_last_timers(), "stored_eri_setup") == 0);
  }
  {  // a file that cannot be written: run() throws bite's std::runtime_error, as with the synchronous save
    Options a = o;
    const std::filesystem::path bad = std::filesystem::path(dir) / "dusk-no-such-directory" / "eri.bin";
    a.eri_file = bad.string();
    SCF scf(mol, basis, a);
    CHECK_THROWS_AS(scf.run(), std::runtime_error);
    CHECK_FALSE(std::filesystem::exists(bad));
    CHECK(finish_eri_save(bad) == -1);
    CHECK_THROWS_AS(scf.run(), std::runtime_error);  // the builder went with the error: the next run tries again
  }
}

TEST_CASE("jk: spill Auto keeps RI-K (the result does not depend on timing), also without a usable disk") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  SCF hf(mol, basis, with(JKMethod::Direct));
  const Result r = hf.run();
  REQUIRE(r.converged);
  const std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
  const std::vector<Matrix> D = {la::gemm(C[0], false, C[0], true)};
  RIBuilder core(basis, aux, with(JKMethod::RI), 0.0);
  Built ref;
  core.build_occ(C, D, &ref.J, &ref.K);
  Options a = with(JKMethod::RI);
  a.memory_mb = 0.01;  // one column of Z per pass: many passes
  RIBuilder rb(basis, aux, a, 0.0);
  for (int build = 0; build < 3; ++build) {
    Built b;
    rb.build_occ(C, D, &b.J, &b.K);
    CHECK(max_diff(b.K, ref.K) < 1e-10);
  }
  Options none = a;
  none.scratch_dir = "no/such/directory/dusk";
  RIBuilder rn(basis, aux, none, 0.0);
  Built bn;
  rn.build_occ(C, D, &bn.J, &bn.K);
  CHECK_FALSE(rn.on_disk());
  CHECK(max_diff(bn.K, ref.K) < 1e-10);
  auto energy = [&](const Options& o) {
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    const Result res = scf.run();
    REQUIRE(res.converged);
    return res.energy;
  };
  const double e0 = energy(with(JKMethod::RI)), e1 = energy(a);
  MESSAGE("RI energy in core - spill Auto with many passes: ", e0 - e1);
  CHECK(std::abs(e0 - e1) < 1e-10);
}

// Finding of the W51 benchmark: alanine def2-SVP RI HF at memory_mb 20 with spill Never gave -321.567012 Eh against
// -321.566638 in memory or with spill Always (RI-J + the exact K: the direct RI-K beyond two passes over B was replaced
// by the exact K). memory_mb and spill must not change the result: RI-K stays RI-K, recomputed as often as the budget
// needs. RHF and UHF HF, and a range-separated hybrid (both RI builders direct), at 0.01 MB (one column of Z per pass)
// against the default memory_mb. Tolerance fixed before the run: 1e-10 Eh.
TEST_CASE("jk: spill Never at a tiny memory_mb gives the in-memory result or refuses: RI energies of water and methyl") {
  struct Run {
    const char* label;
    bool uhf;
    const char* method;
  };
  for (const Run& c : {Run{"water RHF HF", false, "hf"}, Run{"methyl UHF HF", true, "hf"}, Run{"water wB97X", false, "wb97x"}}) {
    const Molecule mol = c.uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    auto energy = [&](double memory_mb) {
      Options o = with(JKMethod::RI, c.uhf);
      o.method = c.method;
      o.spill = Spill::Never;
      if (memory_mb > 0) o.memory_mb = memory_mb;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result res = scf.run();
      REQUIRE(res.converged);
      return res.energy;
    };
    const double e0 = energy(0), e1 = energy(0.01);
    MESSAGE(std::string(c.label), ": E(default memory_mb) - E(0.01 MB, spill Never) = ", e0 - e1);
    CHECK(std::abs(e0 - e1) < 1e-10);
  }
}

// ---- single-precision K of the early SCF iterations (JKBuilder::set_low_precision, Options::ri_mixed_precision) ----

namespace {

long timer_calls(const char* name) {
  for (const auto& e : scf_last_timers().entries())
    if (std::strcmp(e.name, name) == 0) return e.calls;
  return 0;
}

}  // namespace

TEST_CASE("jk: RI-K in single precision against double: water RHF, methyl UHF, orbital and density paths, then double again") {
  for (const bool uhf : {false, true}) {
    const Molecule mol = uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    SCF scf(mol, basis, with(JKMethod::Direct, uhf));
    const Result r = scf.run();
    REQUIRE(r.converged);
    std::vector<Matrix> C = {occupied_block(r.wfn.C[0], r.wfn.nalpha)};
    if (uhf) C.push_back(occupied_block(r.wfn.C[1], r.wfn.nbeta));
    std::vector<Matrix> D;
    for (const auto& c : C) D.push_back(la::gemm(c, false, c, true));
    RIBuilder rb(basis, aux, with(JKMethod::RI, uhf), 0.0);
    REQUIRE(rb.in_core());
    Built dd, od, dl, ol, after;
    rb.build(D, &dd.J, &dd.K);
    rb.build_occ(C, D, &od.J, &od.K);
    REQUIRE(rb.set_low_precision(true));
    rb.build(D, &dl.J, &dl.K);
    rb.build_occ(C, D, &ol.J, &ol.K);
    CHECK_FALSE(rb.set_low_precision(false));
    rb.build_occ(C, D, &after.J, &after.K);
    const double dK = max_diff(dl.K, dd.K), oK = max_diff(ol.K, od.K);
    MESSAGE(std::string(uhf ? "methyl UHF" : "water RHF"), ": single - double K, density path ", dK, ", orbital path ", oK,
            " (max|K| ", max_abs(od.K), ")");
    CHECK(identical(dl.J, dd.J));  // J is not affected
    CHECK(dK > 0.0);               // the single-precision path is really in use
    CHECK(oK > 0.0);
    CHECK(dK < 1e-5 * max_abs(dd.K));
    CHECK(oK < 1e-5 * max_abs(od.K));
    for (const auto& k : ol.K) CHECK(exactly_symmetric(k));
    CHECK(identical(after.K, od.K));  // back in double: the double K, bit for bit
  }
  // B not in core: the hint is declined
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::RI);
  o.memory_mb = 0.01;
  RIBuilder direct(basis, aux, o, 0.0);
  REQUIRE_FALSE(direct.in_core());
  CHECK_FALSE(direct.set_low_precision(true));
}

TEST_CASE("jk: Options::ri_mixed_precision ends at the double-precision energy: water HF and B3LYP, methyl UHF, damped") {
  struct Case {
    const char* name;
    bool uhf;
    const char* method;
    double damping;
  };
  for (const Case& c : {Case{"water RHF", false, "hf", 0.0}, Case{"water B3LYP", false, "b3lyp", 0.0},
                        Case{"methyl UHF", true, "hf", 0.0}, Case{"water RHF damped (incremental)", false, "hf", 0.5}}) {
    const Molecule mol = c.uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    double e[2];
    int its[2], flagged[2];
    long low[2];
    bool last_flagged = false;
    for (int mixed = 0; mixed < 2; ++mixed) {
      Options o = with(JKMethod::RI, c.uhf);
      o.method = c.method;
      o.damping = c.damping;
      o.guess_rank_cut = 0;  // its single-precision builds are not the ones counted here
      o.ri_mixed_precision = mixed;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      flagged[mixed] = 0;
      scf.set_iteration_callback([&](const IterationInfo& i) { flagged[mixed] += i.low_precision, last_flagged = i.low_precision; });
      const Result r = scf.run();
      REQUIRE(r.converged);
      e[mixed] = r.energy, its[mixed] = r.iterations, low[mixed] = timer_calls("ri_k_single");
    }
    MESSAGE(std::string(c.name), ": mixed - double ", e[1] - e[0], " Eh, iterations ", its[0], " / ", its[1], ", single-precision builds ",
            low[1]);
    CHECK(low[0] == 0);
    CHECK(low[1] > 0);
    CHECK(std::abs(e[1] - e[0]) < 1e-10);
    // IterationInfo::low_precision: the single-precision iterations are flagged, the converged one never is
    CHECK(flagged[0] == 0);
    CHECK(flagged[1] > 0);
    CHECK_FALSE(last_flagged);
  }
}

TEST_CASE("jk: Options::ri_mixed_precision in the second-order steps ends at the double-precision solution: RI and hessian_df") {
  for (const bool uhf : {false, true})
    for (const bool df : {false, true}) {
      const Molecule mol = uhf ? methyl() : water();
      const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
      Result r[2];
      long low[2];
      for (int mixed = 0; mixed < 2; ++mixed) {
        Options o = with(df ? JKMethod::Direct : JKMethod::RI, uhf);
        o.second_order = SecondOrder::On, o.stability_check = true, o.guess_rank_cut = 0;
        o.convergence = Convergence::tight();
        o.hessian_df = df, o.ri_mixed_precision = mixed;
        SCF scf(mol, basis, o);
        if (df) scf.set_hessian_aux_basis(aux);
        else scf.set_aux_basis(aux);
        r[mixed] = scf.run();
        REQUIRE(r[mixed].converged);
        low[mixed] = timer_calls("ri_k_single");
      }
      MESSAGE(std::string(uhf ? "methyl UHF" : "water RHF"), df ? " hessian_df" : " RI", ": mixed - double ", r[1].energy - r[0].energy,
              " Eh, response builds ", r[0].response_builds, " / ", r[1].response_builds, ", single-precision K ", low[1]);
      CHECK(low[0] == 0);
      CHECK(low[1] > 0);
      CHECK(std::abs(r[1].energy - r[0].energy) < 1e-10);
      CHECK(r[1].response_builds <= r[0].response_builds + 2);
    }
}

// one build for both: the slices of the two spins lie on different threads, summed in another order (double: 1e-16)
TEST_CASE("jk: second-order products keep equal spins equal") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::RI, true);
  SCF scf(mol, basis, o);
  scf.set_aux_basis(aux);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const Matrix C = occupied_block(r.wfn.C[0], r.wfn.nalpha);
  Matrix Y(C.rows, C.cols);
  std::mt19937_64 g(7);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  for (double& v : Y.a) v = u(g);
  Matrix d = la::gemm(C, false, Y, true);
  la::axpy(d, 1.0, la::gemm(Y, false, C, true));
  const std::vector<Matrix> D(2, r.wfn.D[0]), dD(2, d), Co(2, C), Ys(2, Y);
  const std::vector<Term> none;
  for (const int threads : {2, 3, 5, 7, -3, -7}) {  // negative: single-precision K
    o.threads = std::abs(threads);
    FockModel m(mol, basis, &aux, o, scf.core_hamiltonian(), none, true);
    m.low_precision_response = threads < 0;
    std::vector<Matrix> f;
    m.response(D, dD, f, false, 0.0, &Co, &Ys, false);
    CAPTURE(threads);
    CHECK(f[0].a == f[1].a);
  }
}

// FockModel::build, mix > 0: J and K of a damped density mixed from the last build's and those of the new orbitals (methyl UHF)
TEST_CASE("jk: a Fock build from a damped density mixes J and K of its parts (RI)") {
  const Molecule mol = methyl();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Options o = with(JKMethod::RI, true);
  SCF scf(mol, basis, o);
  scf.set_aux_basis(aux);
  const Result r = scf.run();
  const Matrix H = scf.core_hamiltonian();
  const std::vector<Term> none;
  FockModel mixed(mol, basis, &aux, o, H, none, true), plain(mol, basis, &aux, o, H, none, true);
  const int nocc[2] = {5, 4};
  std::vector<Matrix> D0(2), Dn(2), Dm(2), Co(2), F, Fref;
  const double w = 0.3;
  for (int s = 0; s < 2; ++s) {  // old: the converged orbitals shifted by one column; new: the converged ones
    Matrix Cold(basis.nbf(), nocc[s]);
    Co[s] = Cold;
    for (std::size_t m = 0; m < basis.nbf(); ++m)
      for (int i = 0; i < nocc[s]; ++i) Cold(m, i) = r.wfn.C[s](m, i + 1), Co[s](m, i) = r.wfn.C[s](m, i);
    D0[s] = la::gemm(Cold, false, Cold, true), Dn[s] = la::gemm(Co[s], false, Co[s], true);
    Dm[s] = D0[s];
    for (std::size_t k = 0; k < Dm[s].a.size(); ++k) Dm[s].a[k] = w * D0[s].a[k] + (1 - w) * Dn[s].a[k];
  }
  const double eref = plain.build(Dm, true, Fref);
  mixed.build(D0, true, F);
  const double e = mixed.build(Dm, true, F, nullptr, true, &Co, w);
  CHECK(std::abs(e - eref) < 1e-10);
  for (int s = 0; s < 2; ++s) {
    la::axpy(F[s], -1.0, Fref[s]);
    CHECK(la::maxabs(F[s]) < 1e-11);
  }
}

TEST_CASE("jk: the cheap guess K, the coarse XC grid and J from raw integrals end at the energy of the plain run") {
  struct Case {
    bool uhf;
    const char* method;
  };
  for (const Case& c : {Case{false, "pbe"}, Case{false, "b3lyp"}, Case{true, "pbe"}, Case{true, "b3lyp"}, Case{false, "r2scan"},
                        Case{false, "wb97m-v"}, Case{true, "wb97m-v"}}) {
    const Molecule mol = c.uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    double e[4];
    for (int k = 0; k < 4; ++k) {  // 3: default thresholds, the last iterations on the coarse grid and its correction
      Options o = with(JKMethod::RI, c.uhf);
      o.method = c.method;
      if (k < 3) o.convergence = Convergence::tight();
      if (k == 0) o.guess_rank_cut = 0;
      else o.xc_coarse_level = 1, o.xc_grid_final = k == 1 ? 0 : 1e-5;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      REQUIRE(r.converged);
      e[k] = r.energy;
    }
    CAPTURE(c.method);
    CHECK(std::abs(e[1] - e[0]) < 1e-9);
    CHECK(std::abs(e[2] - e[0]) < 1e-9);
    CHECK(std::abs(e[3] - e[0]) < 1e-8);
  }
  // damped densities: J and K from the orbitals and the last J, K, never from a factor of the density; RKS and UKS, single
  // precision first
  for (const Case& c : {Case{false, "b3lyp"}, Case{true, "b3lyp"}, Case{false, "wb97x"}}) {
    const Molecule mol = c.uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    double e[2];
    for (int k = 0; k < 2; ++k) {
      Options o = with(JKMethod::RI, c.uhf);
      o.method = c.method, o.convergence = Convergence::tight(), o.second_order = SecondOrder::Off;
      if (k) o.damping = 0.3, o.damping_eases = false, o.ri_mixed_precision = true;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      REQUIRE(r.converged);
      // the one factor: the first double-precision build, which cannot go on from single-precision matrices
      CHECK(timer_calls("ri_k_factor") <= (c.method[0] == 'w' ? 2 : 1));
      e[k] = r.energy;
    }
    CAPTURE(c.method);
    CHECK(std::abs(e[1] - e[0]) < 1e-9);
  }
  // default thresholds end on the corrected coarse grid (its energy and Fock matrix are the final grid's to first order)
  {
    const Molecule mol = water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    Result r[2];
    for (int k = 0; k < 2; ++k) {
      Options o = with(JKMethod::RI);
      o.method = "b3lyp", o.convergence = Convergence();
      if (k) o.xc_coarse_level = 1, o.xc_grid_final = 1e-5;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      r[k] = scf.run();
      REQUIRE(r[k].converged);
    }
    CHECK(std::abs(r[1].energy - r[0].energy) < 1e-8);
    CHECK(max_diff({r[1].wfn.D[0]}, {r[0].wfn.D[0]}) < 1e-5);
  }
  // xc_coarse_level alone: the switch of the grids is not a rise of the energy for the quasi-Newton steps
  {
    const Molecule mol = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/alanine.xyz");
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    Options o = with(JKMethod::RI);
    o.method = "b3lyp", o.convergence = Convergence(), o.xc_coarse_level = 1;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    const Result r = scf.run();
    REQUIRE(r.converged);
    CHECK(r.response_builds <= 1);  // the line search of the first step; second-order steps take several each
  }
  // Options::ri_occ_k_from: energy, density and all orbital energies, the virtual ones included, of the full K
  for (const Case& c : {Case{false, "hf"}, Case{false, "b3lyp"}, Case{true, "hf"}, Case{true, "b3lyp"}, Case{false, "wb97x"}}) {
    const Molecule mol = c.uhf ? methyl() : water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    Result r[4];  // 2, 3: with the stability analysis, whose Hessian needs the full K
    for (int k = 0; k < 4; ++k) {
      Options o = with(JKMethod::RI, c.uhf);
      o.method = c.method, o.convergence = Convergence::tight(), o.ri_occ_k_from = k % 2, o.stability_check = k > 1;
      o.second_order = SecondOrder::Off;  // the quasi-Newton steps of Auto take the full K
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      r[k] = scf.run();
      REQUIRE(r[k].converged);
      CHECK((timer_calls("ri_k_occ") > 0) == (k % 2 == 1));
    }
    CAPTURE(c.method);
    for (int k : {1, 3}) {
      CHECK(std::abs(r[k].energy - r[0].energy) < 1e-9);
      for (std::size_t s = 0; s < r[0].wfn.eps.size(); ++s)
        for (std::size_t i = 0; i < r[0].wfn.eps[s].size(); ++i) CHECK(std::abs(r[k].wfn.eps[s][i] - r[0].wfn.eps[s][i]) < 1e-6);
    }
    CHECK(std::abs(r[3].lowest_hessian_eigenvalue - r[2].lowest_hessian_eigenvalue) < 1e-5);
  }
  // a run cut off on the corrected coarse grid leaves nothing behind for the next one
  {
    const Molecule mol = water();
    const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
    Options o = with(JKMethod::RI);
    o.method = "pbe", o.xc_coarse_level = 1, o.xc_grid_switch = 1e-1, o.xc_grid_final = 1e-9, o.max_iterations = 5;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    CHECK_FALSE(scf.run().converged);
    const Result r = scf.run();  // warm, from the orbitals of the first
    REQUIRE(r.converged);
    o.xc_coarse_level = 0, o.max_iterations = 100;
    SCF plain(mol, basis, o);
    plain.set_aux_basis(aux);
    CHECK(std::abs(r.energy - plain.run().energy) < 1e-8);
  }
  // the raw J (no K asked for yet) and the fitted one
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::vector<Matrix> D = {random_symmetric(basis.nbf(), 3)};
  RIBuilder raw(basis, aux, with(JKMethod::RI), 0.0);
  std::vector<Matrix> J1, J2, K;
  raw.build(D, &J1, nullptr);
  raw.build(D, &J2, &K);
  CHECK(max_diff(J1, J2) < 1e-11);
}

// Y6: the float paths of RI are as reproducible as the double one (test above). Single-precision B (Options::ri_single_precision):
// J's gamma summed in fixed row blocks, so J is also the same for every thread count (it used to merge per-thread partials
// under omp critical, in arrival order: energies differed from run to run). Single-precision K (set_low_precision,
// Options::ri_mixed_precision): fixed slice-to-thread rule and fixed-order fold as in double, bit-identical for a fixed
// thread count; K differs in rounding between thread counts (the slices depend on it, as in double).
TEST_CASE("jk: RI with single-precision B / mixed-precision K is bit-identical over repeated builds at several threads") {
  const Molecule mol = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/ethane.xyz");
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::vector<Matrix> D = {random_symmetric(basis.nbf(), 7)};
  Options o = with(JKMethod::RI);
  o.threads = 8;
  {  // float B: J and K of repeated builds, and J at 3 threads
    Options o3 = o;
    o3.threads = 3;
    RIBuilder ri(basis, aux, o, 0.0, true), ri3(basis, aux, o3, 0.0, true);
    REQUIRE(ri.in_core());
    const Built first = build(ri, D), three = build(ri3, D);
    for (int i = 0; i < 8; ++i) {
      const Built again = build(ri, D);
      CHECK(identical(first.J, again.J));
      CHECK(identical(first.K, again.K));
    }
    CHECK(identical(first.J, three.J));
    RIBuilder dbl(basis, aux, o, 0.0);
    CHECK_FALSE(identical(first.J, build(dbl, D).J));  // the float B is in use
    MESSAGE("float B: K 3 - 8 threads ", max_diff(first.K, three.K));
  }
  {  // double B, single-precision K
    RIBuilder ri(basis, aux, o, 0.0);
    REQUIRE(ri.set_low_precision(true));
    const Built first = build(ri, D);
    for (int i = 0; i < 4; ++i) CHECK(identical(first.K, build(ri, D).K));
  }
  // whole SCF with ri_mixed_precision (and with ri_single_precision): energy and density bit for bit, RHF HF, RKS PBE0, UHF
  for (const bool uhf : {false, true})
    for (const char* method : {"hf", "pbe0"}) {
      if (uhf && std::string(method) == "pbe0") continue;
      for (const bool single : {false, true}) {
        const Molecule m = uhf ? methyl() : mol;
        const bite::Basis b = uhf ? load_basis(m, "def2-svp") : basis, a = uhf ? load_basis(m, "def2-universal-jkfit") : aux;
        double e[2];
        Matrix d[2];
        long low = 0;
        for (int run = 0; run < 2; ++run) {
          Options so = with(JKMethod::RI, uhf);
          so.method = method, so.threads = 8, so.grid_level = 2;
          so.ri_mixed_precision = !single, so.ri_single_precision = single;
          SCF scf(m, b, so);
          scf.set_aux_basis(a);
          const Result r = scf.run();
          REQUIRE(r.converged);
          e[run] = r.energy, d[run] = r.wfn.total_density(), low += timer_calls("ri_k_single");
        }
        MESSAGE((uhf ? "methyl UHF " : "ethane RHF "), std::string(method), single ? " float B" : " mixed K", ": runs differ by ", e[1] - e[0]);
        CHECK(std::memcmp(&e[0], &e[1], sizeof(double)) == 0);
        CHECK(identical({d[0]}, {d[1]}));
        if (!single) CHECK(low > 0);  // the single-precision K was in use
      }
    }
}

#if defined(DUSK_OPENBLAS_CALLBACK)
#include "core/blas.hpp"
TEST_CASE("jk: RI-J/K make no threaded OpenBLAS call from inside their OpenMP regions (config B)") {
  // A pthreads OpenBLAS threads also inside a parallel region; with the OpenMP callback (blas::openblas_on_openmp) each
  // such call is serialised and starts its own threads (sucrose RI-HF 1.5x slower, OMP_PROC_BIND 176x). The regions set
  // the BLAS count to 1 first. Alanine def2-SVP (nbf 119, naux 582): half-transform dgemms above OpenBLAS's threading
  // threshold (before the fix 1547 such calls in an 11-iteration RI-HF; water def2-TZVP stays below it).
  const Molecule mol = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/alanine.xyz", 0, 1);
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), nocc = 24;
  Options o = with(JKMethod::RI), osmall = o;
  o.threads = 4, osmall.threads = 4, osmall.memory_mb = 0.01;
  RIBuilder ri(basis, aux, o, 0.0), direct_ri(basis, aux, osmall, 0.0);
  REQUIRE(ri.in_core());
  REQUIRE_FALSE(direct_ri.in_core());
  Matrix C = random_symmetric(n, 41), Co(n, nocc);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  const std::vector<Matrix> D = {la::gemm(Co, false, Co, true)}, Dfull = {random_symmetric(n, 42)};
  blas::set_num_threads(4);
  const long before = blas::detail::nested_calls.load();
  Built a, b, c, d, e;
  ri.build(D, &a.J, &a.K);
  ri.build_occ({Co}, D, &b.J, &b.K);
  direct_ri.build(D, &c.J, &c.K);
  direct_ri.build_occ({Co}, D, &d.J, &d.K);
  ri.build(Dfull, &e.J, &e.K);
  direct_ri.build(Dfull, &e.J, &e.K);
  if (ri.set_low_precision(true)) ri.build(Dfull, &e.J, &e.K);
  MESSAGE("threaded OpenBLAS calls from inside a parallel region: ", blas::detail::nested_calls.load() - before);
  CHECK(blas::detail::nested_calls.load() == before);
  CHECK(max_diff(a.K, b.K) < 1e-10);
  CHECK(max_diff(a.K, c.K) < 1e-10);
}
#endif
