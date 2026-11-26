// Coulomb/exchange back-ends: stored four-centre integrals, RI-J, AutoAux, the Auto policy.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>

#include "doctest.h"

#include "common.hpp"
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
    MESSAGE(std::string(is_water ? "water" : "methyl"), " def2-SVP: nbf = ", n, ", pairs kept = ", sj->npairs(), " of ", n * (n + 1) / 2,
            ", StoredJK = ", sj->bytes(), " bytes");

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

TEST_CASE("jk: RI-J against exact J and RHF energy, water def2-SVP / def2-universal-jkfit") {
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
          " (K is exact until RI-K exists)");
  MESSAGE("RHF energy: exact ", e_exact, ", RI-J ", e_ri, ", error ", e_ri - e_exact, " Eh");
  CHECK(max_diff(a.K, b.K) < 1e-12);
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
  MESSAGE("RI-J energy error: AutoAux ", err_auto, " Eh, def2-universal-jkfit ", err_jkfit, " Eh");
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
  CHECK(resolve_jk_method(basis.nbf(), true, o) == JKMethod::RI);
  CHECK(dynamic_cast<RIJBuilder*>(make_jk(basis, &aux, o).get()) != nullptr);
  CHECK(resolve_jk_method(basis.nbf(), false, o) == JKMethod::Stored);
  CHECK(dynamic_cast<StoredJK*>(make_jk(basis, nullptr, o).get()) != nullptr);
  o.memory_mb = 0.1;  // the 8*np(np+1)/2 bound of 24 functions is 0.35 MB
  CHECK(resolve_jk_method(basis.nbf(), false, o) == JKMethod::Direct);
  auto d = make_jk(basis, nullptr, o);
  CHECK(dynamic_cast<StoredJK*>(d.get()) == nullptr);
  CHECK(dynamic_cast<RIJBuilder*>(d.get()) == nullptr);
  // an alanine-sized basis (119 functions in def2-SVP) against the default 8000 MB budget
  MESSAGE("StoredJK upper bound, 119 functions: ", stored_jk_bytes(119) / 1048576.0, " MB");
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
    CHECK(dj < 1e-11);
    CHECK(dk < 1e-11);
  }
}

TEST_CASE("jk: RI-J energies against occ_hf.json (reported, not asserted)") {
  const std::filesystem::path root = "D:/Claude_SCF/tests/ref", json = root / "occ_hf.json";
  if (!std::filesystem::exists(json)) {
    MESSAGE("D:/Claude_SCF/tests/ref/occ_hf.json not present: comparison skipped");
    return;
  }
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  int compared = 0;
  for (std::size_t b = text.find('{'); b != std::string::npos; b = text.find('{', b + 1)) {
    const std::string obj = text.substr(b, text.find('}', b) - b + 1);
    const std::string df = field(obj, "df_basis"), method = field(obj, "method");
    if (df.empty() || df == "null" || method.empty()) continue;
    std::string m = method, ref = field(obj, "reference");
    std::transform(m.begin(), m.end(), m.begin(), [](unsigned char c) { return std::tolower(c); });
    if (m != "hf") continue;
    try {
      auto xyz = root / "geom" / field(obj, "xyz");
      if (!std::filesystem::exists(xyz)) xyz += ".xyz";
      const Molecule mol = read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
      const gtoint::Basis basis = load_basis(mol, field(obj, "basis")), aux = load_basis(mol, df);
      const bool uhf = !ref.empty() && (ref[0] == 'u' || ref[0] == 'U');
      Options o = with(JKMethod::RI, uhf);
      SCF scf(mol, basis, o);
      scf.set_aux_basis(aux);
      const Result r = scf.run();
      const double expected = std::stod(field(obj, "energy"));
      MESSAGE(field(obj, "name"), " (", field(obj, "basis"), " / ", df, "): RI-J ", r.energy, ", occ ", expected,
              ", difference ", r.energy - expected, " Eh, converged ", r.converged);
      ++compared;
    } catch (const std::exception& e) {
      MESSAGE("entry ", field(obj, "name"), " skipped: ", e.what());
    }
  }
  MESSAGE("occ entries with a df_basis compared: ", compared);
}
