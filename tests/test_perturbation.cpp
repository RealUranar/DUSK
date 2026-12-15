#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "doctest.h"

#include <bite/drivers.hpp>
#include <bite/grid.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/ci.hpp"
#include "dusk/io.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// <mu| r_c - O_c |nu>, c = 0, 1, 2 for x, y, z
Matrix dipole_matrix(const bite::Basis& b, int c, std::array<double, 3> o = {}) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, o, 1);
  Matrix M(n, n);
  std::copy(m.begin() + c * n * n, m.begin() + (c + 1) * n * n, M.a.begin());
  return M;
}

// total dipole z (origin 0) of a closed-shell or open-shell density
double dipole_z(const Molecule& mol, const bite::Basis& b, const Matrix& Dtotal) {
  double mu = -la::dot(Dtotal, dipole_matrix(b, 2));
  for (const auto& a : mol.atoms) mu += a.Z * a.position[2];
  return mu;
}

// max |F D S - S D F| in the orthogonal basis, the quantity the SCF converges
double commutator(const Matrix& F, const Matrix& D, const Matrix& S) {
  const Matrix X = la::orthogonalizer(S, 1e-7), FDS = la::gemm(la::gemm(F, false, D, false), false, S, false);
  Matrix err = FDS;
  for (std::size_t i = 0; i < err.rows; ++i)
    for (std::size_t j = 0; j < err.cols; ++j) err(i, j) -= FDS(j, i);
  return la::maxabs(la::gemm(la::gemm(X, true, err, false), false, X, false));
}

double field_energy(SCF& scf, std::size_t p, double f) {
  scf.set_strength(p, f);
  const Result r = scf.run();
  REQUIRE(r.converged);
  return r.energy;
}

}  // namespace

TEST_CASE("perturbation: electric field gives the dipole and a stable polarisability") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  const Result r0 = scf.run();
  REQUIRE(r0.converged);
  const double mu = dipole_z(mol, basis, r0.wfn.total_density());

  const double h = 1e-4, fd = -(field_energy(scf, p, h) - field_energy(scf, p, -h)) / (2 * h);
  const double E0 = field_energy(scf, p, 0.0);
  auto alpha = [&](double s) { return -(field_energy(scf, p, s) + field_energy(scf, p, -s) - 2 * E0) / (s * s); };
  const double a1 = alpha(2e-3), a2 = alpha(1e-3);
  MESSAGE("water RHF/def2-SVP: mu_z = ", mu, ", -dE/dF = ", fd, ", alpha_zz(h=2e-3) = ", a1, ", alpha_zz(h=1e-3) = ", a2);
  CHECK(std::abs(fd - mu) < 1e-5);
  CHECK(a2 > 0);
  CHECK(std::abs(a1 - a2) < 0.01 * a2);
}

TEST_CASE("perturbation: electric-field origin") {
  const std::array<double, 3> F = {0.01, 0.02, 0.03}, O = {1.3, -0.7, 2.1};
  auto energy = [&](const Molecule& mol, const Options& o, std::array<double, 3> origin) {
    SCF scf(mol, load_basis(mol, "sto-3g"), o);
    scf.add_perturbation(electric_field(scf, F, origin), 1.0);
    const Result r = scf.run();
    REQUIRE(r.converged);
    return r.energy;
  };
  const double dn = energy(water(), tight(), O) - energy(water(), tight(), {});
  Molecule cation = water();
  cation.charge = 1, cation.multiplicity = 2;
  const double dc = energy(cation, tight(true), O) - energy(cation, tight(true), {});
  const double expect = F[0] * O[0] + F[1] * O[1] + F[2] * O[2];  // E_p(O) - E_p(0) = q F.O: mu(O) = mu(0) - q O
  MESSAGE("neutral: dE = ", dn, "; H2O+ UHF: dE = ", dc, ", q F.O = ", expect);
  CHECK(std::abs(dn) < 1e-9);
  CHECK(std::abs(dc - expect) < 1e-9);
}

TEST_CASE("perturbation: point charges") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF ref(mol, basis, tight());
  const Result r0 = ref.run();

  SCF zero(mol, basis, tight());
  zero.add_perturbation(point_charges(zero, {{0.0, {1.0, 2.0, 3.0}}}), 1.0);
  CHECK(std::abs(zero.run().energy - r0.energy) < 1e-12);

  const double R = 50, q = 1.0;
  SCF scf(mol, basis, tight());
  scf.add_perturbation(point_charges(scf, {{q, {0, 0, R}}}), 1.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  // potential of the neutral molecule on the z axis: mu_z / R^2 + Theta / (2 R^3), Theta = sum q_i (3 z^2 - r^2)
  const Matrix D = r0.wfn.total_density();
  const std::size_t n = basis.nbf();
  const auto m2 = bite::multipole(basis, {0, 0, 0}, 2);  // xx xy xz yy yz zz
  double theta = 0;
  for (std::size_t k = 0; k < n * n; ++k) theta -= D.a[k] * (2 * m2[5 * n * n + k] - m2[k] - m2[3 * n * n + k]);
  for (const auto& a : mol.atoms) {
    const auto& x = a.position;
    theta += a.Z * (2 * x[2] * x[2] - x[0] * x[0] - x[1] * x[1]);
  }
  const double dE = r.energy - r0.energy, e1 = q * dipole_z(mol, basis, D) / (R * R), e2 = e1 + q * theta / (2 * R * R * R);
  MESSAGE("point charge +1 at 50 bohr: dE = ", dE, ", charge-dipole = ", e1, ", + charge-quadrupole = ", e2,
          "; residuals ", dE - e1, ", ", dE - e2);
  CHECK(std::abs(dE - e1) < 3e-5);  // quadrupole term ~ 1e-5
  CHECK(std::abs(dE - e2) < 2e-6);  // left: induction -alpha q^2 / (2 R^4) ~ -5e-7 and octupole
}

namespace {
// XCW stand-in: E_p = (Tr(D M) - t)^2
std::shared_ptr<Perturbation> square_deviation(Matrix M, double t) {
  return callback_perturbation([M = std::move(M), t](const Matrix& D, Matrix& F) {
    const double d = la::dot(D, M) - t;
    F = M;
    for (double& v : F.a) v *= 2 * d;
    return d * d;
  });
}
}  // namespace

TEST_CASE("perturbation: scan of a density-dependent term, extrapolation, stationarity") {
  const auto mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  const Matrix M = dipole_matrix(basis, 2);
  SCF ref(mol, basis, tight());
  const double x0 = la::dot(ref.run().wfn.total_density(), M), t = x0 - 0.1;

  SCF a(mol, basis, tight());
  const std::size_t p = a.add_perturbation(square_deviation(M, t), 0.0);
  const auto pts = scan(a, p, 0.0, 0.05, [](const ScanPoint& s) { return s.strength < 0.3 - 1e-9; });
  REQUIRE(pts.size() == 7);

  SCF b(mol, basis, tight());
  const std::size_t pb = b.add_perturbation(square_deviation(M, t), 0.0);
  int with = 0, without = 0;
  double prev_gap = 1e9;
  for (const auto& s : pts) {
    with += s.result.iterations;
    b.set_strength(pb, s.strength);
    const Result rb = b.run();  // plain warm start from the previous orbitals
    REQUIRE(rb.converged);
    without += rb.iterations;
    CHECK(std::abs(rb.energy - s.result.energy) < 1e-8);

    REQUIRE(s.result.converged);
    const Wavefunction& w = s.result.wfn;
    const double x = la::dot(w.total_density(), M), gap = std::abs(x - t);
    CHECK(gap < prev_gap);
    prev_gap = gap;
    CHECK(std::abs(s.result.components.at("perturbation") - s.strength * (x - t) * (x - t)) < 1e-12);
    double sum = 0;
    for (const auto& [k, v] : s.result.components) sum += v;
    CHECK(std::abs(sum - s.result.energy) < 1e-12);
    const double c = commutator(w.F[0], w.D[0], a.overlap());
    CHECK(c < Convergence::tight().commutator);
    if (s.strength >= 0.1) {  // without lambda * dE_p/dD the converged density is not stationary
      Matrix Fbare = w.F[0];
      la::axpy(Fbare, -s.strength * 2 * (x - t), M);
      CHECK(commutator(Fbare, w.D[0], a.overlap()) > 1e-4);
    }
  }
  MESSAGE("x0 = ", x0, ", target ", t, ", final x = ", la::dot(pts.back().result.wfn.total_density(), M),
          "; SCF iterations over 7 points: extrapolated ", with, ", plain warm start ", without);
  CHECK(with <= without);
}

TEST_CASE("perturbation: scan halves the step where the SCF fails") {
  const auto mol = water();
  const auto basis = load_basis(mol, "sto-3g");
  const Matrix M = dipole_matrix(basis, 2);
  Options o = tight();
  o.max_iterations = 30;
  SCF scf(mol, basis, o);
  std::size_t idx = 0;
  int calls = 0;
  // an ordinary field up to strength 0.25, above it a Fock contribution that flips sign every iteration
  idx = scf.add_perturbation(callback_perturbation([&](const Matrix& D, Matrix& F) {
                               F = M;
                               if (scf.strength(idx) > 0.25)
                                 for (double& v : F.a) v *= (++calls % 2 ? 5.0 : -5.0);
                               return la::dot(D, F);
                             }),
                             0.0);
  const auto pts = scan(scf, idx, 0.0, 0.1, [](const ScanPoint&) { return true; }, 4);
  std::ostringstream s;
  for (const auto& pt : pts) s << pt.strength << " ";
  MESSAGE("converged points at strengths: ", s.str());
  REQUIRE(pts.size() >= 4);
  for (const auto& pt : pts) {
    CHECK(pt.result.converged);
    CHECK(pt.strength <= 0.25 + 1e-12);
  }
  CHECK(std::abs(pts[1].strength - 0.1) < 1e-12);
  CHECK(std::abs(pts.back().strength - 0.25) < 1e-12);  // 0.2 + 0.1 failed, 0.2 + 0.05 converged
  CHECK(calls > 0);
}

// ---- Molden ---------------------------------------------------------------------------------------------

namespace {

struct MoldenMO {
  std::string spin;
  double ene = 0, occ = 0;
  std::vector<double> c;  // in file order
};
struct MoldenFile {
  std::string text;
  std::string shells;  // one letter per shell, file order
  std::vector<MoldenMO> mos;
};

MoldenFile read_molden(const std::filesystem::path& file) {
  std::ifstream in(file);
  REQUIRE(in);
  MoldenFile m;
  std::string line, section;
  int skip = 0;
  while (std::getline(in, line)) {
    m.text += line + "\n";
    std::istringstream ls(line);
    std::string a, b;
    ls >> a >> b;
    if (a.empty()) continue;
    if (a[0] == '[') {
      section = a;
      continue;
    }
    if (section == "[GTO]") {
      if (skip > 0) --skip;
      else if (std::isalpha((unsigned char)a[0])) m.shells += a[0], skip = std::stoi(b);
      continue;
    }
    if (section != "[MO]") continue;
    if (a == "Sym=") m.mos.emplace_back();
    else if (a == "Ene=") m.mos.back().ene = std::stod(b);
    else if (a == "Spin=") m.mos.back().spin = b;
    else if (a == "Occup=") m.mos.back().occ = std::stod(b);
    else m.mos.back().c.push_back(std::stod(b));
  }
  return m;
}

// position j (file order) -> bite component index, written down independently of the library:
// Molden: p = x y z, then m = 0, +1, -1, +2, -2, ... ; bite: m = -l..l (index l + m), p = y z x
std::size_t bite_index(int l, int j) {
  static const int m[] = {0, 1, -1, 2, -2, 3, -3, 4, -4};
  return l == 1 ? std::size_t(j == 0 ? 2 : j == 1 ? 0 : 1) : std::size_t(l + m[j]);
}

// back to bite order; every shell of these files holds one contracted function
Matrix to_bite(const MoldenFile& f, std::size_t first_mo, std::size_t nmo, std::size_t nbf) {
  Matrix C(nbf, nmo);
  for (std::size_t i = 0; i < nmo; ++i) {
    std::size_t pos = 0;
    for (char ch : f.shells) {
      const int l = int(std::string("spdfg").find(ch));
      for (int j = 0; j < 2 * l + 1; ++j) C(pos + bite_index(l, j), i) = f.mos.at(first_mo + i).c.at(pos + j);
      pos += 2 * l + 1;
    }
    REQUIRE(pos == nbf);
  }
  return C;
}

double orthonormality_error(const Matrix& C, const Matrix& S) {
  Matrix G = la::gemm(la::gemm(C, true, S, false), false, C, false);
  for (std::size_t i = 0; i < G.rows; ++i) G(i, i) -= 1;
  return la::maxabs(G);
}

double diff(const Matrix& A, const Matrix& B) {
  double d = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) d = std::max(d, std::abs(A.a[i] - B.a[i]));
  return d;
}

std::filesystem::path tmp(const char* name) { return std::filesystem::temp_directory_path() / name; }

}  // namespace

TEST_CASE("perturbation: Molden RHF water and UHF methyl read back") {
  {
    const auto mol = water();
    SCF scf(mol, load_basis(mol, "def2-svp"), tight());
    const Result r = scf.run();
    write_molden(tmp("dusk_water.molden"), mol, scf.basis(), r.wfn);
    const MoldenFile f = read_molden(tmp("dusk_water.molden"));
    REQUIRE(f.mos.size() == r.wfn.nmo);
    CHECK(f.text.find("[5D]") != std::string::npos);
    CHECK(f.shells.find('d') != std::string::npos);
    CHECK(f.mos[0].occ == 2.0);
    CHECK(f.mos[5].occ == 0.0);
    CHECK(f.mos[0].spin == "Alpha");
    CHECK(std::abs(f.mos[0].ene - r.wfn.eps[0][0]) < 1e-12);
    const Matrix C = to_bite(f, 0, r.wfn.nmo, r.wfn.nbf);
    CHECK(orthonormality_error(C, scf.overlap()) < 1e-9);
    CHECK(diff(C, r.wfn.C[0]) < 1e-13);
  }
  {
    const auto mol = methyl();
    SCF scf(mol, load_basis(mol, "def2-svp"), tight(true));
    const Result r = scf.run();
    REQUIRE(r.converged);
    write_molden(tmp("dusk_methyl.molden"), mol, scf.basis(), r.wfn);
    const MoldenFile f = read_molden(tmp("dusk_methyl.molden"));
    const std::size_t nmo = r.wfn.nmo;
    REQUIRE(f.mos.size() == 2 * nmo);
    CHECK(f.shells.find('d') != std::string::npos);
    CHECK(f.mos[4].occ == 1.0);
    CHECK(f.mos[5].occ == 0.0);
    CHECK(f.mos[nmo].spin == "Beta");
    CHECK(f.mos[nmo + 3].occ == 1.0);
    CHECK(f.mos[nmo + 4].occ == 0.0);
    for (int s = 0; s < 2; ++s) {
      const Matrix C = to_bite(f, s * nmo, nmo, r.wfn.nbf);
      CHECK(orthonormality_error(C, scf.overlap()) < 1e-9);
      CHECK(diff(C, r.wfn.C[s]) < 1e-13);
    }
  }
}

TEST_CASE("perturbation: Molden with given occupations (CASCI natural orbitals) reads back") {
  const auto mol = water();
  SCF scf(mol, load_basis(mol, "def2-svp"), tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const CIRoot x = ci(scf, r, {.frozen_core = 3, .active_orbitals = 4, .active_electrons = 4}).roots[0];
  Wavefunction w = r.wfn;
  w.C[0] = x.natural_orbitals;
  const std::array<std::vector<double>, 2> occ{x.occupations, {}};
  write_molden(tmp("dusk_water_nat.molden"), mol, scf.basis(), w, &occ);
  const MoldenFile f = read_molden(tmp("dusk_water_nat.molden"));
  REQUIRE(f.mos.size() == w.nmo);
  double docc = 0, sum = 0;
  for (std::size_t i = 0; i < w.nmo; ++i) docc = std::max(docc, std::abs(f.mos[i].occ - x.occupations[i])), sum += f.mos[i].occ;
  CHECK(docc < 1e-12);
  CHECK(f.mos[5].occ > 1e-4);  // the weakly occupied active natural orbitals are fractional
  CHECK(f.mos[5].occ < 0.5);
  CHECK(std::abs(sum - 10) < 1e-10);
  // sum_k n_k C_k C_k^T from the file is the CI's total density
  const Matrix C = to_bite(f, 0, w.nmo, w.nbf);
  Matrix D(w.nbf, w.nbf), Dci = x.D[0];
  la::axpy(Dci, 1.0, x.D[1]);
  for (std::size_t m = 0; m < w.nbf; ++m)
    for (std::size_t n = 0; n < w.nbf; ++n)
      for (std::size_t k = 0; k < w.nmo; ++k) D(m, n) += f.mos[k].occ * C(m, k) * C(n, k);
  CHECK(diff(D, Dci) < 1e-10);
  const std::array<std::vector<double>, 2> short_occ{std::vector<double>(3, 2.0), {}};
  CHECK_THROWS_AS(write_molden(tmp("dusk_water_nat.molden"), mol, scf.basis(), w, &short_occ), std::invalid_argument);
}

TEST_CASE("perturbation: Molden with g functions (Ne cc-pVQZ)") {
  const auto mol = make_mol({{10, {0, 0, 0}}});
  Options o;
  o.verbosity = 0;
  SCF scf(mol, load_basis(mol, "cc-pvqz"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  write_molden(tmp("dusk_ne.molden"), mol, scf.basis(), r.wfn);
  const MoldenFile f = read_molden(tmp("dusk_ne.molden"));
  CHECK(f.shells.find('g') != std::string::npos);
  CHECK(f.text.find("[9G]") != std::string::npos);
  const Matrix C = to_bite(f, 0, r.wfn.nmo, r.wfn.nbf);
  CHECK(orthonormality_error(C, scf.overlap()) < 1e-9);
  CHECK(diff(C, r.wfn.C[0]) < 1e-13);
}

TEST_CASE("perturbation: Molden component order against the Molden harmonics, l <= g; higher l throws") {
  std::vector<bite::Shell> sh;
  for (int l = 0; l <= 4; ++l) {
    bite::Shell s;
    s.l = l, s.exponents = {0.8}, s.coefficients = {1.0}, s.atom = 0;
    sh.push_back(s);
  }
  const bite::Basis b(sh, bite::Angular::Spherical);
  Molecule mol;
  mol.atoms.push_back({1, {0, 0, 0}});
  Wavefunction w;
  w.nbf = w.nmo = 25;
  w.nalpha = w.nbeta = 1;
  w.C[0] = Matrix(25, 25);
  for (std::size_t i = 0; i < 25; ++i) w.C[0](i, i) = 1;  // MO g of the file is basis function g of bite
  w.eps[0].assign(25, 0.0);
  write_molden(tmp("dusk_order.molden"), mol, b, w);
  const MoldenFile f = read_molden(tmp("dusk_order.molden"));

  // standard real solid harmonics (cos-type for m > 0) in Molden order, constants dropped
  auto poly = [](int l, double x, double y, double z) -> std::vector<double> {
    const double r2 = x * x + y * y + z * z;
    switch (l) {
      case 1: return {x, y, z};
      case 2: return {3 * z * z - r2, x * z, y * z, x * x - y * y, x * y};
      case 3:
        return {z * (5 * z * z - 3 * r2), x * (5 * z * z - r2), y * (5 * z * z - r2), z * (x * x - y * y), x * y * z,
                x * x * x - 3 * x * y * y, 3 * x * x * y - y * y * y};
      default:
        return {35 * z * z * z * z - 30 * z * z * r2 + 3 * r2 * r2, x * z * (7 * z * z - 3 * r2),
                y * z * (7 * z * z - 3 * r2), (x * x - y * y) * (7 * z * z - r2), x * y * (7 * z * z - r2),
                x * z * (x * x - 3 * y * y), y * z * (3 * x * x - y * y), x * x * x * x - 6 * x * x * y * y + y * y * y * y,
                x * y * (x * x - y * y)};
    }
  };
  const double pts[6] = {0.3, -0.5, 0.7, -0.6, 0.2, 0.4};
  std::vector<double> ao(2 * 25);
  bite::ao_values(b, 2, pts, 0, ao.data());  // [point][mu]
  std::size_t off = 1;  // after the s function
  auto gauss = [](const double* r) { return std::exp(-0.8 * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2])); };
  const double g1 = gauss(pts), g2 = gauss(pts + 3);
  for (int l = 1; l <= 4; ++l) {
    const auto p1 = poly(l, pts[0], pts[1], pts[2]), p2 = poly(l, pts[3], pts[4], pts[5]);
    for (int g = 0; g < 2 * l + 1; ++g) {
      const auto& c = f.mos[off + g].c;
      std::size_t pos = 0;
      for (std::size_t k = 0; k < c.size(); ++k)
        if (c[k] != 0.0) pos = k;
      REQUIRE(pos >= off);
      REQUIRE(pos < off + 2 * l + 1);
      const double a1 = ao[off + g] / g1, a2 = ao[25 + off + g] / g2, q1 = p1[pos - off], q2 = p2[pos - off];
      CHECK(a1 * q1 > 0);                                                         // sign
      CHECK(std::abs(a1 * q2 - a2 * q1) < 1e-8 * (std::abs(a1 * q2) + std::abs(a2 * q1)));  // same polynomial
    }
    off += 2 * l + 1;
  }

  bite::Shell h;
  h.l = 5, h.exponents = {1.0}, h.coefficients = {1.0}, h.atom = 0;
  const bite::Basis bh({h}, bite::Angular::Spherical);
  Wavefunction wh;
  wh.nbf = wh.nmo = 11;
  wh.C[0] = Matrix(11, 11);
  wh.eps[0].assign(11, 0.0);
  CHECK_THROWS_AS(write_molden(tmp("dusk_h.molden"), mol, bh, wh), std::invalid_argument);
}

// ---- JSON -----------------------------------------------------------------------------------------------

namespace {
// outside strings the brackets must nest and close; no bare nan/inf
bool plausible_json(const std::string& s) {
  std::string stack;
  bool str = false;
  for (char c : s) {
    if (c == '"') str = !str;
    if (str) continue;
    if (c == '{' || c == '[') stack += c;
    if (c == '}' || c == ']') {
      if (stack.empty() || stack.back() != (c == '}' ? '{' : '[')) return false;
      stack.pop_back();
    }
  }
  return !str && stack.empty() && s.find("nan") == std::string::npos && s.find("inf") == std::string::npos;
}
}  // namespace

TEST_CASE("perturbation: JSON output") {
  const auto mol = water();
  SCF scf(mol, load_basis(mol, "sto-3g"), tight());
  Result r = scf.run();
  const auto f1 = tmp("dusk_a.json"), f2 = tmp("dusk_b.json"), f3 = tmp("dusk_c.json");
  write_json(f1, r);
  write_json(f2, r, true);
  r.energy = std::nan("");
  write_json(f3, r);
  auto slurp = [](const std::filesystem::path& p) {
    std::ifstream in(p);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  };
  const std::string a = slurp(f1), b = slurp(f2), c = slurp(f3);
  for (const std::string* s : {&a, &b, &c}) CHECK(plausible_json(*s));
  for (const char* key : {"\"energy\":", "\"converged\":true", "\"iterations\":", "\"lowest_hessian_eigenvalue\":null", "\"components\":{\"coulomb\":",
                          "\"perturbation\":", "\"orbital_energies\":[["})
    CHECK(a.find(key) != std::string::npos);
  CHECK(a.find("\"C\":") == std::string::npos);
  CHECK(b.find("\"C\":[[[") != std::string::npos);
  CHECK(b.find("\"F\":[[[") != std::string::npos);
  CHECK(c.find("\"energy\":null") != std::string::npos);

  const char* py = "python -I -c \"import json,sys; json.load(open(sys.argv[1]))\" ";
  if (std::system("python -I -c \"pass\" >nul 2>&1") == 0) {
    CHECK(std::system((std::string(py) + f1.string() + " >nul 2>&1").c_str()) == 0);
    CHECK(std::system((std::string(py) + f2.string() + " >nul 2>&1").c_str()) == 0);
    CHECK(std::system((std::string(py) + f3.string() + " >nul 2>&1").c_str()) == 0);
  } else
    MESSAGE("python not on PATH: JSON checked structurally only");
}

TEST_CASE("perturbation: write_molden refuses a non-spherical or non-unit-normalised basis and shells out of atom order") {
  bite::Shell s;
  s.l = 0, s.exponents = {1.0}, s.coefficients = {1.0}, s.atom = 0;
  Molecule mol;
  mol.atoms.push_back({1, {0, 0, 0}});
  mol.atoms.push_back({1, {0, 0, 1.4}});
  Wavefunction w;
  w.nbf = w.nmo = 2;
  w.C[0] = Matrix(2, 2);
  w.eps[0].assign(2, 0.0);

  // basis kinds the file format cannot hold: refused before the file is opened
  struct Kind {
    bite::Angular a;
    bite::Normalization n;
  };
  for (const Kind k : {Kind{bite::Angular::Cartesian, bite::Normalization::Unit}, Kind{bite::Angular::Spherical, bite::Normalization::Primitive},
                       Kind{bite::Angular::Spherical, bite::Normalization::Raw}}) {
    const auto file = tmp("dusk_kind.molden");
    std::filesystem::remove(file);
    bite::Shell s1 = s;
    s1.atom = 1;
    const bite::Basis b({s, s1}, k.a, k.n);
    CHECK_THROWS_WITH_AS(write_molden(file, mol, b, w), "write_molden: needs a spherical basis with Normalization::Unit", std::invalid_argument);
    CHECK(!std::filesystem::exists(file));
  }

  // shells not in atom order, and a shell on an atom the molecule does not have
  bite::Shell s1 = s, s2 = s;
  s1.atom = 1, s2.atom = 0;
  const bite::Basis back({s1, s2}, bite::Angular::Spherical);
  CHECK_THROWS_WITH_AS(write_molden(tmp("dusk_back.molden"), mol, back, w), "write_molden: shells must be ordered by atom", std::invalid_argument);
  bite::Shell s3 = s;
  s3.atom = 2;
  const bite::Basis outside({s, s3}, bite::Angular::Spherical);
  CHECK_THROWS_WITH_AS(write_molden(tmp("dusk_out.molden"), mol, outside, w), "write_molden: shells must be ordered by atom", std::invalid_argument);
  // the same shells in atom order are written
  const bite::Basis fine({s, s1}, bite::Angular::Spherical);
  write_molden(tmp("dusk_fine.molden"), mol, fine, w);
  CHECK(std::filesystem::file_size(tmp("dusk_fine.molden")) > 0);
}
