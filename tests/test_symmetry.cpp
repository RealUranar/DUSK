// Point-group symmetry (docs/symmetry.md): operations, rotation blocks, the action on basis sets.
#include <doctest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <map>
#include <limits>
#include <random>

#include <bite/bite.hpp>
#include <bite/ecp.hpp>
#include <bite/grid.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "core/symmetry.hpp"
#include "cosx/cosx.hpp"
#include "dft/xc.hpp"
#include "dusk/ecp.hpp"
#include "dusk/hessian.hpp"
#include "dusk/opt.hpp"
#include "dusk/perturbation.hpp"
#include "dusk/response.hpp"
#include "dusk/symmetry.hpp"
#include "dusk/tddft.hpp"
#include "integrals/jk_builders.hpp"
#include "scf/fock.hpp"
#include "x2c/x2c.hpp"

using namespace dusk;
using testing_dusk::make_mol;

namespace {

using Atoms = std::vector<std::pair<int, std::array<double, 3>>>;
using Mat3 = std::array<double, 9>;

Mat3 mul(const Mat3& A, const Mat3& B) {
  Mat3 C{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) C[3 * i + j] += A[3 * i + k] * B[3 * k + j];
  return C;
}
Mat3 random_orthogonal(std::mt19937& gen, bool improper) {
  std::normal_distribution<double> nd;
  double w = nd(gen), x = nd(gen), y = nd(gen), z = nd(gen);
  const double n = std::sqrt(w * w + x * x + y * y + z * z), s = improper ? -1 : 1;
  w /= n, x /= n, y /= n, z /= n;
  Mat3 R{1 - 2 * (y * y + z * z), 2 * (x * y - w * z),     2 * (x * z + w * y),
         2 * (x * y + w * z),     1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
         2 * (x * z - w * y),     2 * (y * z + w * x),     1 - 2 * (x * x + y * y)};
  for (double& v : R) v *= s;
  return R;
}
/// random rotation and translation
Molecule tilted(Molecule m, unsigned seed) {
  std::mt19937 gen(seed);
  const Mat3 R = random_orthogonal(gen, false);
  std::uniform_real_distribution<double> u(-2, 2);
  const std::array<double, 3> t{u(gen), u(gen), u(gen)};
  for (auto& a : m.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = R[3 * i] * p[0] + R[3 * i + 1] * p[1] + R[3 * i + 2] * p[2] + t[i];
  }
  return m;
}
Molecule rounded(Molecule m) {  // 4 decimals in angstrom
  for (auto& a : m.atoms)
    for (double& x : a.position) x = std::round(x / bite::bohr_per_angstrom * 1e4) / 1e4 * bite::bohr_per_angstrom;
  return m;
}

const double pi = std::acos(-1.0);
std::array<double, 3> cyl(double rho, double deg, double z) {
  return {rho * std::cos(deg * pi / 180), rho * std::sin(deg * pi / 180), z};
}
Molecule nh3() {
  return make_mol({{7, {0, 0, 0.1}}, {1, cyl(0.94, 0, -0.28)}, {1, cyl(0.94, 120, -0.28)}, {1, cyl(0.94, 240, -0.28)}});
}
Molecule ch4() {
  const double a = 0.629;
  return make_mol({{6, {0, 0, 0}}, {1, {a, a, a}}, {1, {a, -a, -a}}, {1, {-a, a, -a}}, {1, {-a, -a, a}}});
}
Molecule benzene() {
  Atoms at;
  for (int k = 0; k < 6; ++k) at.push_back({6, cyl(1.39, 60 * k, 0)}), at.push_back({1, cyl(2.47, 60 * k, 0)});
  return make_mol(at);
}
Molecule ethane() {
  Atoms at{{6, {0, 0, 0.765}}, {6, {0, 0, -0.765}}};
  for (int k = 0; k < 3; ++k)
    at.push_back({1, cyl(1.02, 120 * k, 1.16)}), at.push_back({1, cyl(1.02, 120 * k + 60, -1.16)});
  return make_mol(at);
}
Molecule octahedron() {
  const double d = 1.56;
  return make_mol({{16, {0, 0, 0}}, {9, {d, 0, 0}}, {9, {-d, 0, 0}}, {9, {0, d, 0}},
                   {9, {0, -d, 0}}, {9, {0, 0, d}}, {9, {0, 0, -d}}});
}
Molecule ch3i() {
  return make_mol({{6, {0, 0, 0}}, {53, {0, 0, 2.14}}, {1, cyl(1.03, 0, -0.36)},
                   {1, cyl(1.03, 120, -0.36)}, {1, cyl(1.03, 240, -0.36)}});
}

struct Residuals {
  double closure = 0, orthogonality = 0;
};
Residuals residuals(const std::vector<SymmetryOperation>& ops) {
  Residuals r;
  for (const auto& g : ops) {
    const Mat3 Wt{g.W[0], g.W[3], g.W[6], g.W[1], g.W[4], g.W[7], g.W[2], g.W[5], g.W[8]}, P = mul(Wt, g.W);
    for (int i = 0; i < 9; ++i) r.orthogonality = std::max(r.orthogonality, std::abs(P[i] - (i % 4 == 0)));
    for (const auto& a : ops) {
      const Mat3 ga = mul(g.W, a.W);
      double best = 1e300;
      for (const auto& k : ops) {
        double d = 0;
        for (int i = 0; i < 9; ++i) d = std::max(d, std::abs(ga[i] - k.W[i]));
        best = std::min(best, d);
      }
      r.closure = std::max(r.closure, best);
    }
  }
  return r;
}

/// detected and symmetrised: the molecule is moved, the group returned
SymmetryGroup exact_group(Molecule& m) {
  auto ops = detect_symmetry(m);
  symmetrise(m, ops);
  return SymmetryGroup(ops, m);
}

/// max |T(g)^T X T(g) - X| over the group
double invariance(const BasisSymmetry& sym, std::size_t h, const Matrix& X) {
  double e = 0;
  for (std::size_t g = 0; g < h; ++g) {
    const Matrix T = sym.matrix(static_cast<int>(g));
    Matrix d = la::gemm(T, true, la::gemm(X, false, T, false), false);
    la::axpy(d, -1.0, X);
    e = std::max(e, la::maxabs(d));
  }
  return e;
}
Matrix square(std::size_t n, std::vector<double> a) {
  Matrix M(n, n);
  M.a = std::move(a);
  return M;
}

Molecule ch3br() {
  Molecule m = ch3i();
  for (auto& a : m.atoms)
    if (a.Z == 53) a.Z = 35;
  return m;
}
}  // namespace

TEST_CASE("symmetry: rotation blocks are an orthogonal representation") {
  std::mt19937 gen(1);
  double orth = 0, rep = 0, p = 0;
  for (int trial = 0; trial < 4; ++trial) {
    const Mat3 A = random_orthogonal(gen, trial & 1), B = random_orthogonal(gen, trial & 2);
    for (int l = 0; l <= 10; ++l) {
      const std::size_t n = 2 * l + 1;
      const Matrix DA = square(n, rotation_block(l, A)), DB = square(n, rotation_block(l, B));
      const Matrix DAB = square(n, rotation_block(l, mul(A, B)));
      const Matrix O = la::gemm(DA, true, DA, false), P = la::gemm(DA, false, DB, false);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
          orth = std::max(orth, std::abs(O(i, j) - (i == j)));
          rep = std::max(rep, std::abs(P(i, j) - DAB(i, j)));
        }
    }
    const auto D1 = rotation_block(1, A);
    const int yzx[3] = {1, 2, 0};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) p = std::max(p, std::abs(D1[3 * i + j] - A[3 * yzx[i] + yzx[j]]));
  }
  MESSAGE("a: orthogonality " << orth << " representation " << rep << " p " << p);
  CHECK(orth <= 1e-12);
  CHECK(rep <= 1e-12);
  CHECK(p <= 1e-13);
}

TEST_CASE("symmetry: detected group orders and exact symmetrisation") {
  struct Case {
    std::string name;
    Molecule m;
    std::size_t order;
    bool round;
  };
  const std::vector<Case> cases{
      {"water", testing_dusk::water(), 4, false},
      {"NH3", nh3(), 6, true},
      {"CH4", ch4(), 24, false},
      {"benzene", benzene(), 24, true},
      {"ethane", ethane(), 12, false},
      {"C1", make_mol({{6, {0, 0, 0}}, {1, {0.3, 0.2, 1.0}}, {9, {1.3, 0, -0.4}},
                       {17, {-0.8, 1.4, -0.5}}, {35, {-0.7, -1.6, -0.6}}}), 1, false},
      {"C2h", make_mol({{8, {0.7, 0.1, 0}}, {8, {-0.7, -0.1, 0}}, {1, {0.9, 1.0, 0}}, {1, {-0.9, -1.0, 0}}}), 4, false},
      {"octahedron", octahedron(), 48, false},
      {"CO2", make_mol({{6, {0, 0, 0}}, {8, {0, 0, 1.16}}, {8, {0, 0, -1.16}}}), 16, false},
      {"HCN", make_mol({{1, {0, 0, -1.07}}, {6, {0, 0, 0}}, {7, {0, 0, 1.16}}}), 8, false},
      {"Ar", make_mol({{18, {0.1, 0.2, 0.3}}}), 48, false}};
  double closure = 0, orth = 0, moved = 0;
  unsigned seed = 10;
  for (const auto& c : cases) {
    std::vector<Molecule> variants{c.m, tilted(c.m, ++seed)};
    if (c.round) variants.push_back(rounded(c.m)), variants.push_back(rounded(tilted(c.m, ++seed)));
    for (std::size_t v = 0; v < variants.size(); ++v) {
      CAPTURE(c.name);
      CAPTURE(v);
      Molecule m = variants[v];
      auto ops = detect_symmetry(m);
      REQUIRE(ops.size() == c.order);
      CHECK(ops[0].W == Mat3{1, 0, 0, 0, 1, 0, 0, 0, 1});
      const double d = symmetrise(m, ops);
      CHECK(d <= 1e-3);
      const Residuals r = residuals(ops);
      closure = std::max(closure, r.closure), orth = std::max(orth, r.orthogonality), moved = std::max(moved, d);
      CHECK_NOTHROW(SymmetryGroup(ops, m));
    }
  }
  MESSAGE("c: closure " << closure << " orthogonality " << orth << " displacement " << moved);
  CHECK(closure <= 1e-12);
  CHECK(orth <= 1e-12);

  Molecule b = tilted(benzene(), 3);
  const SymmetryGroup g = exact_group(b);
  CHECK(g.unique_atoms() == std::vector<std::size_t>{0, 1});
  CHECK(g.orbit_sizes() == std::vector<std::size_t>{6, 6});
}

TEST_CASE("symmetry: find_symmetry on rounded coordinates and without symmetry") {
  struct Case {
    Molecule m;
    std::size_t order;
  };
  for (const Case& c : {Case{rounded(benzene()), 24}, Case{rounded(tilted(nh3(), 5)), 6},
                        Case{rounded(testing_dusk::water()), 4}}) {
    CAPTURE(c.order);
    Molecule m = c.m;
    double shift = -1;
    const auto ops = find_symmetry(m, 1e-3, &shift);
    REQUIRE(ops.size() == c.order);
    CHECK(shift >= 0);
    CHECK(shift <= 2e-4);
    MESSAGE("order " << c.order << " shift " << shift);
    CHECK_NOTHROW(SymmetryGroup(ops, m));  // the atoms on their images within 1e-10 bohr
  }
  Molecule m = make_mol({{6, {0, 0, 0}}, {1, {0.3, 0.2, 1.0}}, {9, {1.3, 0, -0.4}}, {17, {-0.8, 1.4, -0.5}},
                         {35, {-0.7, -1.6, -0.6}}});
  const Molecule before = m;
  double shift = -1;
  CHECK(find_symmetry(m, 1e-3, &shift).size() == 1);
  CHECK(shift == 0);
  for (std::size_t i = 0; i < m.atoms.size(); ++i) CHECK(m.atoms[i].position == before.atoms[i].position);
}

TEST_CASE("symmetry: overlap and core Hamiltonian are invariant") {
  struct Case {
    std::string name;
    Molecule m;
    const char* basis;
    bool hamiltonian, ecp;
  };
  const std::vector<Case> cases{{"NH3", nh3(), "def2-tzvp", true, false},
                                {"benzene", benzene(), "def2-tzvp", true, false},
                                {"CH4", ch4(), "def2-tzvp", true, false},
                                {"NH3 g", nh3(), "cc-pvqz", true, false},
                                {"benzene aux", benzene(), "def2-universal-jkfit", false, false},
                                {"CH3I aux", ch3i(), "def2-universal-jkfit", false, false},
                                {"CH3Br", ch3br(), "def2-svp", true, false},
                                {"CH3I ECP", ch3i(), "def2-svp", true, true}};
  double es = 0, eh = 0, ea = 0;
  unsigned seed = 20;
  for (const auto& c : cases) {
    CAPTURE(c.name);
    Molecule m = tilted(c.m, ++seed);
    std::vector<bite::EcpCenter> ecp;
    if (c.ecp) {
      ecp = load_ecp(m, c.basis);
      REQUIRE_FALSE(ecp.empty());
      m.ncore.assign(m.atoms.size(), 0);
      for (const auto& e : ecp) m.ncore[e.atom] = e.potential.ncore;
    }
    const SymmetryGroup g = exact_group(m);
    REQUIRE(g.order() > 1);
    if (c.ecp) ecp = load_ecp(m, c.basis);  // the atoms moved
    const bite::Basis basis = load_basis(m, c.basis);
    const BasisSymmetry sym(g, basis);
    const std::size_t n = basis.nbf();
    const Matrix S = square(n, bite::overlap(basis));
    const double s = invariance(sym, g.order(), S), a = sym.asymmetry(S, 4);
    MESSAGE(c.name << ": order " << g.order() << " nbf " << n << " max_l " << basis.max_l() << " S " << s
                   << " average(S)-S " << a);
    es = std::max(es, s), ea = std::max(ea, a);
    if (!c.hamiltonian) continue;
    std::vector<bite::PointCharge> nuclei;
    for (std::size_t i = 0; i < m.atoms.size(); ++i) nuclei.push_back({m.z_eff(i), m.atoms[i].position});
    Matrix H = square(n, bite::kinetic(basis));
    la::axpy(H, 1.0, square(n, bite::nuclear(basis, nuclei)));
    if (c.ecp) la::axpy(H, 1.0, square(n, bite::ecp(basis, ecp)));
    const double h = invariance(sym, g.order(), H);
    MESSAGE(c.name << ": H " << h);
    eh = std::max(eh, h);
    if (!c.ecp && n < 200) {
      const double x = invariance(sym, g.order(), x2c_core_hamiltonian(basis, nuclei, Options{}));
      MESSAGE(c.name << ": X2C H " << x);
      eh = std::max(eh, x);
    }
  }
  MESSAGE("d: S " << es << " H " << eh << " average(S)-S " << ea);
  CHECK(es <= 1e-10);
  CHECK(eh <= 1e-8);
  CHECK(ea <= 1e-10);
}

TEST_CASE("symmetry: the average is a projection, equal to the dense formula, independent of the threads") {
  Molecule m = tilted(ch4(), 30);
  const SymmetryGroup g = exact_group(m);
  const bite::Basis basis = load_basis(m, "cc-pvtz");
  const BasisSymmetry sym(g, basis);
  const std::size_t n = basis.nbf();
  std::mt19937 gen(2);
  std::uniform_real_distribution<double> u(-1, 1);
  Matrix X(n, n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = u(gen);
  const Matrix A = sym.average(X, 1), B = sym.average(X, 8), AA = sym.average(A, 4);
  CHECK(A.a == B.a);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) REQUIRE(A(i, j) == A(j, i));
  Matrix dense(n, n);
  for (std::size_t k = 0; k < g.order(); ++k) {
    const Matrix T = sym.matrix(static_cast<int>(k));
    la::axpy(dense, 1.0 / g.order(), la::gemm(T, true, la::gemm(X, false, T, false), false));
  }
  Matrix d1 = AA, d2 = dense;
  la::axpy(d1, -1.0, A);
  la::axpy(d2, -1.0, A);
  // a non-symmetric matrix takes the other branch
  X(0, 1) += 1;
  Matrix d3(n, n);
  for (std::size_t k = 0; k < g.order(); ++k) {
    const Matrix T = sym.matrix(static_cast<int>(k));
    la::axpy(d3, 1.0 / g.order(), la::gemm(T, true, la::gemm(X, false, T, false), false));
  }
  la::axpy(d3, -1.0, sym.average(X, 4));
  MESSAGE("e: idempotency " << la::maxabs(d1) << " dense " << la::maxabs(d2)
                              << " dense nonsymmetric " << la::maxabs(d3));
  CHECK(la::maxabs(d1) <= 1e-12);
  CHECK(la::maxabs(d2) <= 1e-12);
  CHECK(la::maxabs(d3) <= 1e-12);
}

TEST_CASE("symmetry: broken input is rejected") {
  Molecule m = tilted(nh3(), 40);
  auto ops = detect_symmetry(m);
  symmetrise(m, ops);
  const SymmetryGroup g(ops, m);

  Molecule off = m;
  off.atoms[1].position[0] += 1e-6;
  CHECK_THROWS_AS(SymmetryGroup(ops, off), std::invalid_argument);

  auto open = ops;
  open.pop_back();
  CHECK_THROWS_AS(SymmetryGroup(open, m), std::invalid_argument);
  Molecule copy = m;
  CHECK_THROWS_AS(symmetrise(copy, open), std::invalid_argument);

  const bite::Basis good = load_basis(m, "def2-svp");
  std::vector<bite::Shell> shells(good.input_shells().begin(), good.input_shells().end());
  CHECK_THROWS_AS(BasisSymmetry(g, bite::Basis(shells, bite::Angular::Cartesian)), std::invalid_argument);
  for (auto& s : shells)
    if (s.atom == 2) {
      s.exponents[0] *= 1.01;
      break;
    }
  CHECK_THROWS_AS(BasisSymmetry(g, bite::Basis(shells, bite::Angular::Spherical)), std::invalid_argument);
}

TEST_CASE("symmetry: nearly linear molecules and unusable input") {
  // a chain with a small bow, C2v: a fit quadratic in the covariance lost the rotation about the axis and found nothing
  std::size_t wrong = 0;
  for (const auto& [n, bow] : std::vector<std::pair<int, double>>{{6, 2e-3}, {10, 2e-3}, {10, 1e-2}, {30, 3e-3}})
    for (unsigned seed = 0; seed < 100; ++seed) {
      Molecule m;
      for (int i = 0; i < n; ++i) {
        const double u = 2.0 * i / (n - 1) - 1;
        m.atoms.push_back({6, {(i - 0.5 * (n - 1)) * 2.4, bow * u * u, 0}});
      }
      m = tilted(m, seed);
      auto ops = detect_symmetry(m, 1e-4);
      if (ops.size() != 4) ++wrong;
      else CHECK_NOTHROW(symmetrise(m, ops));
    }
  CHECK(wrong == 0);

  Molecule twice = make_mol({{6, {0, 0, 0}}, {1, {1, 0, 0}}, {1, {1, 0, 0}}, {8, {0, 1.2, 0.3}}});
  CHECK_THROWS_AS(detect_symmetry(twice), std::invalid_argument);

  Molecule m = nh3();
  const SymmetryGroup g = exact_group(m);
  const bite::Basis basis = load_basis(m, "def2-svp");
  Matrix X(basis.nbf(), basis.nbf());
  X(3, 3) = std::numeric_limits<double>::quiet_NaN();
  CHECK_FALSE(BasisSymmetry(g, basis).asymmetry(X, 1) <= 1e-6);
}

// ---- SCF with a symmetry (SCF::set_symmetry) ------------------------------------------------------------------------

namespace {

struct Sys {
  Molecule m;
  std::vector<SymmetryOperation> ops;
};
/// tilted, then exactly symmetric
Sys prepared(const Molecule& raw, unsigned seed) {
  Sys s{tilted(raw, seed), {}};
  s.ops = detect_symmetry(s.m);
  symmetrise(s.m, s.ops);
  return s;
}

struct Method {
  const char* name = "hf";
  JKMethod jk = JKMethod::Direct;
  SecondOrder so = SecondOrder::Auto;
  int grid = 0;  // 0: the default
};
Options options_for(const Method& x, bool uhf = false) {
  Options o = testing_dusk::tight(uhf);
  o.method = x.name;
  o.jk = x.jk;
  o.second_order = x.so;
  if (x.grid) o.grid_level = x.grid;
  return o;
}
SCF make_scf(const Molecule& m, const Options& o, const char* basis = "def2-svp") {
  SCF scf(m, load_basis(m, basis), o);
  if (o.jk == JKMethod::RI || o.jk == JKMethod::COSX) scf.set_aux_basis(load_basis(m, "def2-universal-jkfit"));
  scf.set_ecp(load_ecp(m, basis));
  return scf;
}
/// max |X - average(X)| over the spin densities (or Fock matrices) of the full group, computed from the SCF's molecule
double asymmetry_of(const SCF& scf, const std::vector<SymmetryOperation>& ops, const auto& X, bool uhf) {
  const SymmetryGroup g(ops, scf.molecule());
  const BasisSymmetry sym(g, scf.basis());
  return std::max(sym.asymmetry(X[0], 0), uhf ? sym.asymmetry(X[1], 0) : 0.0);
}
/// max |rho(r) - rho(W r + t)| at 200 random points near the molecule
double density_asymmetry(const SCF& scf, const std::vector<SymmetryOperation>& ops, const Result& r) {
  const Matrix D = r.wfn.total_density();
  const std::size_t n = D.rows, np = 200;
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> u(-3, 3);
  std::uniform_int_distribution<std::size_t> at(0, scf.molecule().atoms.size() - 1);
  std::vector<double> p(3 * np);
  for (std::size_t i = 0; i < np; ++i) {
    const auto c = scf.molecule().atoms[at(gen)].position;
    for (int k = 0; k < 3; ++k) p[3 * i + k] = c[k] + u(gen);
  }
  auto rho = [&](const std::vector<double>& pts) {
    std::vector<double> ao(np * n), out(np);
    bite::ao_values(scf.basis(), np, pts.data(), 0, ao.data());
    for (std::size_t i = 0; i < np; ++i)
      for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b) out[i] += ao[i * n + a] * D(a, b) * ao[i * n + b];
    return out;
  };
  const auto r0 = rho(p);
  double worst = 0;
  for (const auto& op : ops) {
    std::vector<double> q(3 * np);
    for (std::size_t i = 0; i < np; ++i)
      for (int k = 0; k < 3; ++k)
        q[3 * i + k] =
            op.W[3 * k] * p[3 * i] + op.W[3 * k + 1] * p[3 * i + 1] + op.W[3 * k + 2] * p[3 * i + 2] + op.t[k];
    const auto r1 = rho(q);
    for (std::size_t i = 0; i < np; ++i) worst = std::max(worst, std::abs(r1[i] - r0[i]));
  }
  return worst;
}

/// Converged with the full order, D and F invariant to 1e-9, rho invariant to 1e-9 e/bohr^3; HF: the energy of the run
/// without symmetry to 1e-9 Eh, DFT and COSX: within max(grid 4 - grid 5 of that run, 1e-6)
void check_symmetric_run(const std::string& label, const Sys& s, const Method& x, bool uhf = false, bool compare = true,
                         const char* basis = "def2-svp") {
  SCF scf = make_scf(s.m, options_for(x, uhf), basis);
  scf.set_symmetry(s.ops);
  const Result r = scf.run();
  const double dD = asymmetry_of(scf, s.ops, r.wfn.D, uhf), dF = asymmetry_of(scf, s.ops, r.wfn.F, uhf);
  const double rho = density_asymmetry(scf, s.ops, r);
  INFO(label);
  CHECK(r.converged);
  CHECK(r.symmetry_order == static_cast<int>(s.ops.size()));
  CHECK_FALSE(r.symmetry_broken);
  CHECK(dD <= 1e-9);
  CHECK(dF <= 1e-9);
  CHECK(rho <= 1e-9);
  if (!compare) {
    MESSAGE(label << ": order " << r.symmetry_order << ", D " << dD << ", F " << dF << ", rho " << rho);
    return;
  }
  SCF plain = make_scf(s.m, options_for(x, uhf), basis);
  const Result p = plain.run();
  CHECK(p.converged);
  const double dE = std::abs(r.energy - p.energy);
  double fine = dE;
  const bool quadrature = std::string(x.name) != "hf" || x.jk == JKMethod::COSX;  // COSX K is a grid quadrature as Vxc is
  if (quadrature) {
    // the two quadratures orient the atoms' grids differently, so they agree only where the grid error is below the limit
    Options o = options_for(x, uhf);
    o.grid_level = o.cosx_grid_level = 5;
    SCF a = make_scf(s.m, o, basis), b = make_scf(s.m, o, basis);
    a.set_symmetry(s.ops);
    fine = std::abs(a.run().energy - b.run().energy);
  }
  CHECK(fine <= (quadrature ? 1e-6 : 1e-9));
  MESSAGE(label << ": order " << r.symmetry_order << ", D " << dD << ", F " << dF << ", rho " << rho << " (without: "
                << density_asymmetry(plain, s.ops, p) << "), |dE| " << dE << ", on the finest grids " << fine
                << ", iterations " << r.iterations << "/" << p.iterations);
}

const Method kHf{"hf"}, kHfSo{"hf", JKMethod::Direct, SecondOrder::On}, kHfRi{"hf", JKMethod::RI};
}  // namespace

TEST_CASE("symmetry: the SCF density is invariant (NH3)") {
  const Sys s = prepared(nh3(), 21);
  check_symmetric_run("NH3 HF", s, kHf);
  check_symmetric_run("NH3 HF second order", s, kHfSo);
  check_symmetric_run("NH3 B3LYP COSX", s, {"b3lyp", JKMethod::COSX}, false, false);
  check_symmetric_run("NH3 PBE RI second order", s, {"pbe", JKMethod::RI, SecondOrder::On}, false, false);
}

TEST_CASE("slow-symmetry: the SCF density is invariant") {
  const Method pbe{"pbe", JKMethod::Direct}, pbeRi{"pbe", JKMethod::RI}, b3{"b3lyp", JKMethod::Direct},
      b3Cosx{"b3lyp", JKMethod::COSX}, hfCosx{"hf", JKMethod::COSX}, b3So{"b3lyp", JKMethod::RI, SecondOrder::On},
      hfCosxSo{"hf", JKMethod::COSX, SecondOrder::On};
  const Sys a = prepared(nh3(), 22), bz = prepared(benzene(), 23), mi = prepared(ch3i(), 24), me = prepared(ch4(), 25);
  check_symmetric_run("NH3 HF RI", a, kHfRi);
  check_symmetric_run("NH3 PBE", a, pbe);
  check_symmetric_run("NH3 B3LYP second order", a, b3So);
  check_symmetric_run("benzene HF", bz, kHf);
  check_symmetric_run("benzene PBE RI", bz, pbeRi);
  check_symmetric_run("benzene B3LYP COSX", bz, b3Cosx, false, false);
  check_symmetric_run("CH3I HF", mi, kHf);
  check_symmetric_run("CH3I PBE RI", mi, pbeRi);
  check_symmetric_run("CH3I HF COSX second order", mi, hfCosxSo);
  check_symmetric_run("CH4 HF second order", me, kHfSo);
  check_symmetric_run("CH4 HF COSX", me, hfCosx);
  check_symmetric_run("CH4 B3LYP", me, b3);
  check_symmetric_run("CH4 PBE", me, pbe);
}

TEST_CASE("symmetry: open shells keep an invariant spin density and drop the symmetry otherwise") {
  const Sys ch3 = prepared(testing_dusk::methyl(), 31);
  check_symmetric_run("CH3 UHF", ch3, kHf, true);
  auto dropped = [](const std::string& label, const Sys& s, const Method& x) {
    SCF scf = make_scf(s.m, options_for(x, true));
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    const Result p = make_scf(s.m, options_for(x, true)).run();
    INFO(label);
    CHECK(r.converged);
    CHECK(r.symmetry_broken);
    CHECK(r.symmetry_order == 1);
    CHECK(r.energy - p.energy <= 1e-7);
    MESSAGE(label << ": order " << s.ops.size() << " dropped, E - E(no symmetry) " << r.energy - p.energy);
  };
  const Sys c = prepared(make_mol({{6, {0, 0, 0}}}, 0, 3), 32);
  const Sys nh = prepared(make_mol({{7, {0, 0, 0}}, {1, {0, 0, 1.07}}}, 1, 2), 33);
  dropped("C atom triplet", c, kHf);
  dropped("NH+ doublet", nh, kHf);
  dropped("C atom triplet, second order", c, kHfSo);

  // antiferromagnetic: the inversion exchanges the alpha and beta sites of stretched H2
  const Sys h2 = prepared(make_mol({{1, {0, 0, 0}}, {1, {0, 0, 2.5}}}), 34);
  Options o = options_for(kHf, true);
  o.broken_symmetry = 45;
  SCF scf = make_scf(h2.m, o);
  const Result broken = scf.run();
  scf.options().broken_symmetry = 0;
  scf.set_symmetry(h2.ops);
  const Result r = scf.run();
  CHECK(r.converged);
  CHECK(r.symmetry_broken);
  CHECK(r.symmetry_order == 1);
  CHECK(r.s_squared > 0.5);
  CHECK(std::abs(r.energy - broken.energy) <= 1e-7);
  MESSAGE("H2 broken-symmetry read guess: dE " << r.energy - broken.energy << ", <S^2> " << r.s_squared);
}

TEST_CASE("slow-symmetry: perturbations reduce the group, per run") {
  const Sys s = prepared(benzene(), 41);
  // the 6-fold axis: the normal of the ring
  std::array<double, 3> c{}, n{};
  for (const auto& a : s.m.atoms)
    for (int k = 0; k < 3; ++k) c[k] += a.position[k] / s.m.atoms.size();
  std::array<double, 3> u, v;
  for (int k = 0; k < 3; ++k) u[k] = s.m.atoms[0].position[k] - c[k], v[k] = s.m.atoms[2].position[k] - c[k];
  for (int k = 0; k < 3; ++k) n[k] = u[(k + 1) % 3] * v[(k + 2) % 3] - u[(k + 2) % 3] * v[(k + 1) % 3];
  const double len = std::hypot(n[0], n[1], n[2]), field = 0.002;

  SCF scf = make_scf(s.m, options_for(kHf)), plain = make_scf(s.m, options_for(kHf));
  scf.set_symmetry(s.ops);
  auto compare = [&](const std::string& label, int order) {
    const Result r = scf.run(), p = plain.run();
    INFO(label);
    CHECK(r.converged);
    CHECK(r.symmetry_order == order);
    CHECK_FALSE(r.symmetry_broken);
    CHECK(std::abs(r.energy - p.energy) <= 1e-9);
    MESSAGE(label << ": order " << r.symmetry_order << ", |dE| " << std::abs(r.energy - p.energy));
  };
  compare("no perturbation", 24);
  for (SCF* x : {&scf, &plain})
    x->add_perturbation(electric_field(*x, {field * n[0] / len, field * n[1] / len, field * n[2] / len}), 1.0);
  compare("field along C6", 12);
  for (SCF* x : {&scf, &plain}) x->set_strength(0, 0.0);
  compare("field off", 12);
  for (SCF* x : {&scf, &plain}) x->add_perturbation(point_charges(*x, {{0.05, {c[0] + 4.1, c[1] - 5.3, c[2] + 3.7}}}), 1.0);
  compare("point charge", 1);
  for (SCF* x : {&scf, &plain}) x->set_strength(1, 0.0);
  compare("point charge off", 1);
}

TEST_CASE("symmetry: PCM, read guesses and the stability check") {
  const Sys s = prepared(testing_dusk::water(), 51);
  {
    Options o = options_for(kHf);
    o.solvent.name = "water";
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    const Result r = scf.run(), p = make_scf(s.m, o).run();
    const double dD = asymmetry_of(scf, s.ops, r.wfn.D, false);
    CHECK(r.converged);
    CHECK(r.symmetry_order == 4);
    CHECK(dD <= 1e-9);
    CHECK(std::abs(r.energy - p.energy) <= 1e-5);
    MESSAGE("PCM water: D " << dD << ", |dE| " << std::abs(r.energy - p.energy));
  }
  {
    SCF scf = make_scf(s.m, options_for({"pbe"}));
    const Result p = scf.run();
    const double before = asymmetry_of(scf, s.ops, p.wfn.D, false);
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == 4);
    CHECK(asymmetry_of(scf, s.ops, r.wfn.D, false) <= 1e-9);
    const Result again = scf.run();
    CHECK(again.converged);
    CHECK(again.symmetry_order == 4);
    CHECK(again.iterations <= 3);
    MESSAGE("PBE read guess: asymmetry " << before << ", " << r.iterations << " iterations; symmetric: "
                                         << again.iterations);
  }
  // further from invariance than 1e-6 (a run in a weak field): averaged density and DIIS, also with SecondOrder::On
  for (SecondOrder so : {SecondOrder::Auto, SecondOrder::On}) {
    SCF scf = make_scf(s.m, options_for(kHf)), in_field = make_scf(s.m, options_for(kHf));
    in_field.add_perturbation(electric_field(in_field, {1e-3, 2e-3, -1e-3}), 1.0);
    const Wavefunction guess = in_field.run().wfn;
    const double before = asymmetry_of(scf, s.ops, guess.D, false);
    CHECK(before > 1e-6);
    CHECK(before < 1e-2);
    scf.set_guess(guess);
    scf.set_symmetry(s.ops);
    scf.options().second_order = so;
    const Result r = scf.run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == 4);
    CHECK(asymmetry_of(scf, s.ops, r.wfn.D, false) <= 1e-9);
    CHECK(std::abs(r.energy - make_scf(s.m, options_for(kHf)).run().energy) <= 1e-9);
    MESSAGE("read guess averaged: asymmetry " << before << ", " << r.iterations << " iterations");
  }
  {
    Options o = options_for(kHf);
    o.stability_check = true;
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    const Result r = scf.run(), p = make_scf(s.m, o).run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == 4);
    CHECK(std::abs(r.lowest_hessian_eigenvalue - p.lowest_hessian_eigenvalue) <= 1e-5);
    MESSAGE("stability: " << r.lowest_hessian_eigenvalue << " against " << p.lowest_hessian_eigenvalue);
  }
}

TEST_CASE("symmetry: the gradient is projected") {
  const Sys s = prepared(nh3(), 61);
  const SymmetryGroup group(s.ops, s.m);
  auto not_invariant = [&](const Matrix& g) {
    Matrix d = group.project_gradient(g);
    la::axpy(d, -1.0, g);
    return la::maxabs(d);
  };
  SCF scf = make_scf(s.m, options_for(kHf)), plain = make_scf(s.m, options_for(kHf));
  scf.set_symmetry(s.ops);
  const Matrix g = scf.gradient(scf.run()), p = plain.gradient(plain.run());
  Matrix d = g;
  la::axpy(d, -1.0, p);
  CHECK(la::maxabs(d) <= 1e-8);
  CHECK(not_invariant(g) <= 1e-12);
  MESSAGE("HF gradient: |g_sym - g| " << la::maxabs(d) << ", invariance " << not_invariant(g));

  // PBE against a central difference along the breathing displacement, which keeps the symmetry
  std::array<double, 3> c{};
  for (const auto& a : s.m.atoms)
    for (int k = 0; k < 3; ++k) c[k] += a.position[k] / s.m.atoms.size();
  double len = 0;
  for (const auto& a : s.m.atoms)
    for (int k = 0; k < 3; ++k) len += std::pow(a.position[k] - c[k], 2);
  len = std::sqrt(len);
  auto energy = [&](double step) {
    Sys t = s;
    for (auto& a : t.m.atoms)
      for (int k = 0; k < 3; ++k) a.position[k] += step / len * (a.position[k] - c[k]);
    symmetrise(t.m, t.ops);
    SCF x = make_scf(t.m, options_for({"pbe"}));
    x.set_symmetry(t.ops);
    const Result r = x.run();
    CHECK(r.symmetry_order == 6);
    return r.energy;
  };
  SCF x = make_scf(s.m, options_for({"pbe"}));
  x.set_symmetry(s.ops);
  const Matrix gx = x.gradient(x.run(), true);
  double along = 0;
  for (std::size_t a = 0; a < s.m.atoms.size(); ++a)
    for (int k = 0; k < 3; ++k) along += gx(a, k) * (s.m.atoms[a].position[k] - c[k]) / len;
  const double h = 2e-3, fd = (energy(h) - energy(-h)) / (2 * h);
  CHECK(std::abs(along - fd) <= 1e-5);
  CHECK(not_invariant(gx) <= 1e-12);
  MESSAGE("PBE gradient: analytic " << along << ", difference " << fd << ", |diff| " << std::abs(along - fd));
}

TEST_CASE("symmetry: set_symmetry refuses what does not fit, set_ecp checks again") {
  const Sys s = prepared(nh3(), 71);
  SCF scf = make_scf(s.m, options_for(kHf), "def2-svp");
  auto wrong = s.ops;
  wrong[1].t[0] += 0.1;
  CHECK_THROWS_AS(scf.set_symmetry(wrong), std::invalid_argument);
  scf.set_symmetry(s.ops);
  const SymmetryGroup group(s.ops, s.m);
  Matrix bad(scf.basis().nbf(), scf.basis().nbf());
  bad(1, 2) = std::nan("");
  CHECK(std::isnan(BasisSymmetry(group, scf.basis()).residual(1, bad)));
  scf.set_symmetry({});
  CHECK(scf.run().symmetry_order == 1);
}

// ---- reduced quadratures (XC, VV10, COSX over the unique atoms) -----------------------------------------------------

namespace {

/// every image g(r) of the points of a reduced grid with weight w / h: the quadrature that the group average of the
/// reduced one stands for, evaluated through the ordinary code
dft::Grid images(const std::vector<double>& xyz, const std::vector<double>& w, const SymmetryGroup& g) {
  std::vector<double> p, q;
  for (const auto& op : g.ops())
    for (std::size_t i = 0; i < w.size(); ++i) {
      for (int c = 0; c < 3; ++c)
        p.push_back(op.W[3 * c] * xyz[3 * i] + op.W[3 * c + 1] * xyz[3 * i + 1] + op.W[3 * c + 2] * xyz[3 * i + 2] +
                    op.t[c]);
      q.push_back(w[i] / static_cast<double>(g.order()));
    }
  return dft::block_grid(p, q, std::vector<int>(q.size(), 0));
}

Sys water_dimer(unsigned seed) {  // Ci: the second water is the inversion image of the first
  Atoms a;
  for (const auto& [Z, p] : Atoms{{8, {0, 0, 0.12}}, {1, {0, 0.76, -0.47}}, {1, {0, -0.76, -0.47}}}) {
    const std::array<double, 3> q{p[0] + 1.3, p[1] + 0.6, p[2] + 0.8};
    a.push_back({Z, q}), a.push_back({Z, {-q[0], -q[1], -q[2]}});
  }
  return prepared(make_mol(a), seed);
}

/// two different invariant densities (alpha, beta)
std::vector<Matrix> invariant_densities(const Sys& s, const BasisSymmetry& sym) {
  std::vector<Matrix> D;
  for (const char* method : {"pbe", "hf"}) {
    Options o;
    o.method = method, o.jk = JKMethod::RI, o.verbosity = 0;
    D.push_back(sym.average(make_scf(s.m, o).run().wfn.D[0], 0));
  }
  return D;
}

double difference(Matrix a, const Matrix& b) {
  la::axpy(a, -1.0, b);
  return la::maxabs(a);
}

/// points per element: whole grid over reduced grid against atoms over unique atoms
double count_ratio_error(const Molecule& m, const SymmetryGroup& g, const dft::Grid& full, const dft::Grid& red) {
  std::map<int, std::array<double, 4>> z;
  for (int a : full.atom) z[m.atoms[a].Z][0] += 1;
  for (int a : red.atom) z[m.atoms[a].Z][1] += 1;
  for (const auto& a : m.atoms) z[a.Z][2] += 1;
  for (std::size_t u : g.unique_atoms()) z[m.atoms[u].Z][3] += 1;
  double worst = 0;
  for (const auto& [Z, c] : z) worst = std::max(worst, std::abs(c[0] / c[1] / (c[2] / c[3]) - 1));
  return worst;
}

/// E_xc, the electrons and the averaged Vxc of the reduced grid against the explicit images
void xc_against_images(const std::string& label, const Sys& s, const std::vector<const char*>& methods,
                       const char* basisname = "def2-svp") {
  const SymmetryGroup g(s.ops, s.m);
  const bite::Basis basis = load_basis(s.m, basisname);
  const BasisSymmetry sym(g, basis);
  const std::vector<Matrix> D = invariant_densities(s, sym);
  for (const char* method : methods)
    for (bool uhf : {false, true}) {
      if (uhf && std::string(method) != "pbe") continue;
      INFO(label << " " << std::string(method) << (uhf ? " UKS" : ""));
      auto make = [&](const dft::GridChoice& c) {
        return std::make_unique<dft::XC>(s.m, basis, method, 3, 0, 500.0, 0, 0, false, uhf, GridPruning::On, c);
      };
      const auto red = make({&g});
      const dft::Grid full = images(red->grid().xyz, red->grid().w, g);
      const bool vv10 = red->nl_grid().size() > 0;
      dft::Grid fullnl;
      bool reduced_nl = false;
      if (vv10) {
        const auto whole = make({});
        const std::size_t nall = whole->nl_grid().size(), nred = red->nl_grid().size();
        reduced_nl = nred < nall;
        const double r = static_cast<double>(nall) / nred;
        MESSAGE(label << " " << std::string(method) << ": VV10 " << nall << " -> " << nred
            << " points, r " << r << ", h " << g.order());
        if (!reduced_nl) continue;  // the whole grid is used: nothing to compare with
        CHECK(r * r > g.order());
        fullnl = images(red->nl_grid().xyz, red->nl_grid().w, g);
      }
      const auto ref = make({nullptr, &full, vv10 ? &fullnl : nullptr});
      const std::vector<Matrix> Ds(D.begin(), D.begin() + (uhf ? 2 : 1));
      std::vector<Matrix> V, W;
      const double E = red->evaluate(Ds, V), Er = ref->evaluate(Ds, W);
      double dv = 0;
      for (std::size_t i = 0; i < V.size(); ++i) dv = std::max(dv, difference(sym.average(V[i], 0), W[i]));
      CHECK(std::abs(E - Er) <= 3e-10);  // SF6 PBE 1.4e-10: AO values below 1e-9 are left out block by block, and the blocks differ
      CHECK(std::abs(red->electrons() - ref->electrons()) <= 1e-10);
      CHECK(dv <= 1e-10);
      MESSAGE(label << " " << std::string(method) << (uhf ? " UKS" : "") << ": |dE| " << std::abs(E - Er) << ", |dN| "
                    << std::abs(red->electrons() - ref->electrons()) << ", |dV| " << dv
                    << (vv10 ? ", |dE_nl| " + std::to_string(std::abs(red->nl_energy() - ref->nl_energy())) : ""));
      const auto whole = make({});
      const double r = static_cast<double>(whole->grid().size()) / red->grid().size();
      const double ce = count_ratio_error(s.m, g, whole->grid(), red->grid());
      CHECK(ce <= 0.02);
      MESSAGE(label << ": XC points " << whole->grid().size() << " -> " << red->grid().size() << ", r " << r
                    << ", per element off by " << ce);
    }
}

/// COSX K of the reduced grids (fine and coarse, with and without overlap fit) against the explicit images
void cosx_against_images(const std::string& label, const Sys& s, const char* basisname = "def2-svp") {
  const SymmetryGroup g(s.ops, s.m);
  const bite::Basis basis = load_basis(s.m, basisname), aux = load_basis(s.m, "def2-universal-jkfit");
  const BasisSymmetry sym(g, basis);
  const std::vector<Matrix> D = invariant_densities(s, sym);
  for (bool fit : {true, false}) {
    Options o = testing_dusk::tight();
    o.jk = JKMethod::COSX, o.cosx_overlap_fit = fit;
    // bite screens |A| |F| per point, and F carries the weights: the images' h times smaller ones screen more. At the
    // tests' usual 1e-14 the coarse grid's K differed by 2e-8 for that reason alone
    o.integral_threshold = 1e-17;
    const auto red = make_cosx(s.m, basis, &aux, o, 0.0, &g, &sym);
    auto* cx = static_cast<CosxBuilder*>(red.get());
    for (bool coarse : {false, true}) {
      const CosxBuilder* c = coarse ? cx->coarse() : cx;
      REQUIRE(c);
      const dft::Grid full = images(c->points(), c->weights(), g);
      CosxBuilder ref(basis, full.xyz, full.w, o, 0.0, nullptr);
      ref.set_k_threshold((coarse ? 1000 : 10) * o.integral_threshold);
      std::vector<Matrix> K, Kr;
      cx->set_low_precision(coarse);
      red->build({D[0]}, nullptr, &K);
      ref.build({D[0]}, nullptr, &Kr);
      const double d = difference(sym.average(K[0], 0), Kr[0]);
      INFO(label << " fit " << fit << " coarse " << coarse);
      // the coarse grid's products and pairs are in single precision (CosxBuilder::set_coarse), ref's are not
      CHECK(d <= (coarse ? 3e-6 * std::max(1.0, la::maxabs(Kr[0])) : 1e-9));
      if (coarse) {  // its points and weights in double precision
        CosxBuilder dbl(basis, c->points(), c->weights(), o, 0.0, nullptr, nullptr, &sym);
        dbl.set_k_threshold(1000 * o.integral_threshold);
        dbl.build({D[0]}, nullptr, &K);
        CHECK(difference(sym.average(K[0], 0), Kr[0]) <= 1e-9);
      }
      MESSAGE(label << ": COSX " << std::string(fit ? "with" : "without") << " fit, "
          << std::string(coarse ? "coarse" : "fine") << " grid, "
                    << c->points().size() / 3 << " points, |dK| " << d);
    }
  }
}

/// Vxc against the central difference of E_xc along an invariant density change, on the reduced grid
void directional(const std::string& label, const Sys& s, const char* method) {
  const SymmetryGroup g(s.ops, s.m);
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const BasisSymmetry sym(g, basis);
  const std::vector<Matrix> D = invariant_densities(s, sym);
  Matrix dD = D[1];
  la::axpy(dD, -0.7, D[0]);
  dft::XC xc(s.m, basis, method, 3, 0, 500.0, 0, 0, false, false, GridPruning::On, {&g});
  std::vector<Matrix> V, W;
  const double h = 1e-4;
  Matrix Dp = D[0], Dm = D[0];
  la::axpy(Dp, h, dD), la::axpy(Dm, -h, dD);
  const double fd = (xc.evaluate({Dp}, W) - xc.evaluate({Dm}, W)) / (2 * h);
  xc.evaluate({D[0]}, V);
  const double an = 2 * la::dot(sym.average(V[0], 0), dD);
  INFO(label << " " << std::string(method));
  CHECK(std::abs(an - fd) <= 1e-7 * std::abs(an));
  MESSAGE(label << " " << std::string(method) << ": dE_xc " << an
      << ", relative difference " << std::abs(an - fd) / std::abs(an));
}

using Displacement = std::function<void(Molecule&, double)>;
/// gradient with grid response of the symmetric energy against central differences along symmetric displacements
void gradient_against_differences(const std::string& label, const Sys& s, const Method& x, bool uhf,
                                  const std::vector<std::pair<const char*, Displacement>>& moves) {
  Options o = options_for(x, uhf);
  if (x.jk == JKMethod::COSX) o.cosx_overlap_fit = false;
  SCF scf = make_scf(s.m, o);
  scf.set_symmetry(s.ops);
  const Matrix g = scf.gradient(scf.run(), true);
  for (const auto& [name, move] : moves) {
    double along = 0;
    Molecule d = s.m;
    move(d, 1.0);
    for (std::size_t a = 0; a < s.m.atoms.size(); ++a)
      for (int k = 0; k < 3; ++k) along += g(a, k) * (d.atoms[a].position[k] - s.m.atoms[a].position[k]);
    auto energy = [&, &move = move](double step) {
      Sys t = s;
      move(t.m, step);
      symmetrise(t.m, t.ops);
      SCF y = make_scf(t.m, o);
      y.set_symmetry(t.ops);
      const Result r = y.run();
      CHECK(r.converged);
      CHECK(r.symmetry_order == static_cast<int>(s.ops.size()));
      return r.energy;
    };
    // 2e-3 leaves 7e-6 of difference-formula error on the N-H stretch
    const double h = 2.5e-4, fd = (energy(h) - energy(-h)) / (2 * h);
    INFO(label << " " << std::string(name));
    CHECK(std::abs(along - fd) <= 1e-5);
    MESSAGE(label << " " << std::string(name) << ": analytic " << along << ", difference " << fd
        << ", |diff| " << std::abs(along - fd));
  }
}

std::array<double, 3> centroid(const Molecule& m, int Z = 0) {
  std::array<double, 3> c{};
  double n = 0;
  for (const auto& a : m.atoms)
    if (!Z || a.Z == Z) {
      for (int k = 0; k < 3; ++k) c[k] += a.position[k];
      n += 1;
    }
  for (double& v : c) v /= n;
  return c;
}
/// the atoms of element Z (0: all) along their unit vector from the centroid
Displacement radial(int Z) {
  return [Z](Molecule& m, double step) {
    const auto c = centroid(m);
    for (auto& a : m.atoms) {
      if (Z && a.Z != Z) continue;
      std::array<double, 3> u;
      for (int k = 0; k < 3; ++k) u[k] = a.position[k] - c[k];
      const double len = std::hypot(u[0], u[1], u[2]);
      for (int k = 0; k < 3; ++k) a.position[k] += step * u[k] / len;
    }
  };
}
/// NH3: the hydrogens along the C3 axis, relative to N
void umbrella(Molecule& m, double step) {
  const auto h = centroid(m, 1), n = centroid(m, 7);
  std::array<double, 3> u;
  for (int k = 0; k < 3; ++k) u[k] = h[k] - n[k];
  const double len = std::hypot(u[0], u[1], u[2]);
  for (auto& a : m.atoms)
    if (a.Z == 1)
      for (int k = 0; k < 3; ++k) a.position[k] += step * u[k] / len;
}

struct Switch {  // FockModel::reduced_quadratures for a scope
  explicit Switch(bool on) { FockModel::reduced_quadratures = on; }
  ~Switch() { FockModel::reduced_quadratures = true; }
};

}  // namespace

TEST_CASE("symmetry: reduced quadratures equal the explicit images (NH3)") {
  const Sys s = prepared(nh3(), 81);
  xc_against_images("NH3", s, {"pbe"});
  cosx_against_images("NH3", s);
}

TEST_CASE("slow-symmetry: reduced quadratures equal the explicit images") {
  const Sys nh = prepared(nh3(), 82), bz = prepared(benzene(), 83), mi = prepared(ch3i(), 84),
            sf = prepared(octahedron(), 85), wd = water_dimer(86);
  xc_against_images("NH3", nh, {"lda", "r2scan", "r2scan-l", "wb97x-v"});
  xc_against_images("benzene", bz, {"pbe", "r2scan", "wb97x-v"});
  xc_against_images("CH3I ECP", mi, {"pbe", "r2scan"});
  xc_against_images("SF6", sf, {"pbe", "wb97x-v"});
  xc_against_images("water dimer Ci", wd, {"lda", "pbe", "wb97x-v"});
  cosx_against_images("benzene", bz);
  cosx_against_images("CH3I ECP", mi);
  cosx_against_images("SF6", sf);
  cosx_against_images("water dimer Ci", wd);
}

TEST_CASE("symmetry: Vxc of the reduced grid is the derivative of its E_xc") {
  directional("NH3", prepared(nh3(), 87), "pbe");
  directional("water dimer Ci", water_dimer(88), "wb97x-v");
}

TEST_CASE("slow-symmetry: reduced-grid derivative, more functionals") {
  const Sys bz = prepared(benzene(), 89);
  directional("benzene", bz, "r2scan");
  directional("benzene", bz, "wb97x-v");
}

TEST_CASE("slow-symmetry: energies of reduced quadratures against the run without symmetry") {
  const Sys nh = prepared(nh3(), 91), bz = prepared(benzene(), 92), wd = water_dimer(93);
  check_symmetric_run("NH3 r2SCAN", nh, {"r2scan", JKMethod::RI});
  check_symmetric_run("NH3 wB97X-V", nh, {"wb97x-v", JKMethod::RI});
  check_symmetric_run("water dimer wB97X-V", wd, {"wb97x-v", JKMethod::RI});
  check_symmetric_run("water dimer wB97X-V COSX", wd, {"wb97x-v", JKMethod::COSX});
  check_symmetric_run("benzene r2SCAN", bz, {"r2scan", JKMethod::RI}, false, false);
  check_symmetric_run("benzene wB97X-V", bz, {"wb97x-v", JKMethod::RI}, false, false);
}

TEST_CASE("slow-symmetry: gradient of the reduced quadratures (NH3)") {
  const Sys s = prepared(nh3(), 94);
  const std::vector<std::pair<const char*, Displacement>> moves{{"breathing", radial(0)}, {"umbrella", umbrella}};
  gradient_against_differences("NH3 PBE", s, {"pbe"}, false, moves);
  gradient_against_differences("NH3 HF COSX", s, {"hf", JKMethod::COSX}, false, moves);
  gradient_against_differences("NH3 B3LYP COSX", s, {"b3lyp", JKMethod::COSX}, false, moves);
  gradient_against_differences("NH3 r2SCAN", s, {"r2scan", JKMethod::RI}, false, moves);
  gradient_against_differences("NH3 wB97X-V", s, {"wb97x-v", JKMethod::RI}, false, moves);
  Sys cation = prepared(nh3(), 95);
  cation.m.charge = 1, cation.m.multiplicity = 2;
  gradient_against_differences("NH3+ UKS PBE", cation, {"pbe", JKMethod::RI}, true, moves);
}

TEST_CASE("slow-symmetry: gradient of the reduced quadratures (benzene, VV10 on the unique atoms)") {
  const Sys s = prepared(benzene(), 96);
  const std::vector<std::pair<const char*, Displacement>> moves{{"ring", radial(6)}, {"C-H", radial(1)}};
  gradient_against_differences("benzene PBE", s, {"pbe", JKMethod::RI}, false, moves);
  gradient_against_differences("benzene wB97X-V", s, {"wb97x-v", JKMethod::RI}, false, moves);
}

TEST_CASE("slow-symmetry: response, Hessian and TDDFT after a symmetric run take the whole grids") {
  const Sys s = prepared(nh3(), 97);
  struct Out {
    std::vector<Matrix> J, K, fxc;
    Matrix H;
    std::vector<double> w;
  };
  auto run = [&](bool reduced) {
    const Switch sw(reduced);
    Options o = options_for({"pbe", JKMethod::RI});
    // the two SCF solutions differ by the orientation error of the grid (level 3: TDDFT by 1.5e-6 Eh)
    o.grid_level = 5;
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    // a symmetric AO trial density without the molecule's symmetry
    Matrix X(r.wfn.nbf, r.wfn.nbf);
    for (std::size_t m = 0; m < X.rows; ++m)
      for (std::size_t n = 0; n < X.cols; ++n) X(m, n) = 0.01 * std::sin(1.0 + m + n);
    const std::vector<Matrix> trial{X};
    const ResponseProducts p = response_products(scf, r, trial, ResponseSpin::Singlet);
    TDOptions td;
    td.nroots = 4;
    const TDResult t = tddft(scf, r, td);
    Out out{p.J, p.K, p.fxc, hessian_analytic(scf, r).hessian, {}};
    for (const auto& x : t.states) out.w.push_back(x.energy);
    return out;
  };
  const Out a = run(true), b = run(false);
  const double dj = difference(a.J[0], b.J[0]), df = difference(a.fxc[0], b.fxc[0]), dh = difference(a.H, b.H);
  double dw = 0;
  REQUIRE(a.w.size() == b.w.size());
  for (std::size_t i = 0; i < a.w.size(); ++i) dw = std::max(dw, std::abs(a.w[i] - b.w[i]));
  CHECK(dj <= 1e-8);
  CHECK(df <= 1e-8);
  CHECK(dh <= 1e-8);
  CHECK(dw <= 1e-8);
  MESSAGE("against reduced quadratures off: J " << dj << ", fxc " << df << ", Hessian " << dh << ", TDDFT " << dw);
}

TEST_CASE("symmetry: an asymmetric density is built exactly as without a symmetry") {
  const Sys s = prepared(nh3(), 98);
  for (const Method& x : {Method{"pbe", JKMethod::RI}, Method{"b3lyp", JKMethod::COSX}}) {
    SCF scf = make_scf(s.m, options_for(x)), plain = make_scf(s.m, options_for(x));
    scf.set_symmetry(s.ops);
    const Result r = scf.run(), p = plain.run();
    FockModel& a = response_model(scf, r);
    FockModel& b = response_model(plain, p);
    CHECK_FALSE(a.made_full_objects());
    Matrix D = p.wfn.D[0];
    const std::size_t last = D.rows - 1;  // a hydrogen function: one of an orbit
    D(0, last) += 1e-3, D(last, 0) += 1e-3;
    const SymmetryGroup g(s.ops, scf.molecule());
    a.set_symmetry(std::make_shared<const BasisSymmetry>(g, scf.basis()), std::make_shared<const SymmetryGroup>(g));
    std::vector<Matrix> Fa, Fb;
    const double Ea = a.build({D}, true, Fa, nullptr, false), Eb = b.build({D}, true, Fb, nullptr, false);
    a.set_symmetry(nullptr);
    INFO(std::string(x.name));
    CHECK_FALSE(a.averaged);
    CHECK(Ea == Eb);
    CHECK(Fa[0].a == Fb[0].a);
    CHECK(a.made_full_objects());
  }
}

TEST_CASE("symmetry: second order, SOSCF and the stability check with the reduced quadratures") {
  const Sys s = prepared(nh3(), 99);
  for (const Method& x : {Method{"pbe", JKMethod::RI}, Method{"b3lyp", JKMethod::COSX}}) {
    auto energy = [&](SecondOrder so, bool soscf, bool stability, const char* what) {
      Options o = options_for(x);
      o.second_order = so, o.soscf = soscf, o.stability_check = stability;
      SCF scf = make_scf(s.m, o);
      scf.set_symmetry(s.ops);
      const Result r = scf.run();
      const bool full = response_model(scf, r).made_full_objects();
      CHECK(r.converged);
      CHECK(r.symmetry_order == 6);
      MESSAGE(std::string(x.name) << " " << std::string(what) << ": " << r.iterations
          << " iterations, whole-grid objects " << full);
      return std::pair{r.energy, full};
    };
    const auto diis = energy(SecondOrder::Off, false, false, "DIIS");
    const auto qn = energy(SecondOrder::Off, true, false, "SOSCF");
    const auto on = energy(SecondOrder::On, false, false, "second order");
    const auto automatic = energy(SecondOrder::Auto, false, false, "auto");
    const auto stab = energy(SecondOrder::Auto, false, true, "stability check");
    INFO(std::string(x.name));
    for (const auto& e : {qn, on, automatic, stab}) CHECK(std::abs(e.first - diis.first) <= 1e-9);
    CHECK_FALSE(diis.second);
    CHECK_FALSE(qn.second);
  }
}

TEST_CASE("slow-symmetry: a dropped symmetry and a field that leaves a subgroup") {
  auto fine = [](const Method& x, bool uhf) {  // see check_symmetric_run
    Options o = options_for(x, uhf);
    o.grid_level = 5;
    return o;
  };
  {
    const Sys c = prepared(make_mol({{6, {0, 0, 0}}}, 0, 3), 101);
    SCF scf = make_scf(c.m, fine({"pbe"}, true));
    scf.set_symmetry(c.ops);
    const Result r = scf.run(), p = make_scf(c.m, fine({"pbe"}, true)).run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == 1);
    CHECK(r.energy - p.energy <= 1e-6);
    MESSAGE("C atom PBE: broken " << r.symmetry_broken << ", E - E(no symmetry) " << r.energy - p.energy);
  }
  const Sys s = prepared(benzene(), 102);
  const auto c = centroid(s.m);
  std::array<double, 3> u, v, n;
  for (int k = 0; k < 3; ++k) u[k] = s.m.atoms[0].position[k] - c[k], v[k] = s.m.atoms[2].position[k] - c[k];
  for (int k = 0; k < 3; ++k) n[k] = u[(k + 1) % 3] * v[(k + 2) % 3] - u[(k + 2) % 3] * v[(k + 1) % 3];
  const double len = std::hypot(n[0], n[1], n[2]), field = 0.002;
  const Method x{"pbe", JKMethod::RI};
  SCF scf = make_scf(s.m, fine(x, false)), plain = make_scf(s.m, fine(x, false));
  for (SCF* y : {&scf, &plain})
    y->add_perturbation(electric_field(*y, {field * n[0] / len, field * n[1] / len, field * n[2] / len}), 1.0);
  scf.set_symmetry(s.ops);
  for (int order : {12, 12}) {
    const Result r = scf.run(), p = plain.run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == order);
    CHECK(std::abs(r.energy - p.energy) <= 1e-6);
    MESSAGE("benzene PBE, order " << r.symmetry_order << ": |dE| " << std::abs(r.energy - p.energy));
    for (SCF* y : {&scf, &plain}) y->set_strength(0, 0.0);
  }
}

TEST_CASE("symmetry: results do not depend on the thread count more than without symmetry") {
  const Sys s = prepared(nh3(), 103);
  for (const Method& x : {Method{"pbe", JKMethod::RI}, Method{"wb97x-v", JKMethod::COSX}}) {
    auto run = [&](int threads, bool symmetry) {
      Options o = options_for(x);
      o.threads = threads;
      SCF scf = make_scf(s.m, o);
      if (symmetry) scf.set_symmetry(s.ops);
      return scf.run();
    };
    const Result a = run(1, true), b = run(8, true), c = run(1, false), d = run(8, false);
    const double de = std::abs(a.energy - b.energy), plain = std::abs(c.energy - d.energy);
    INFO(std::string(x.name));
    CHECK(de <= std::max(plain, 1e-10));
    MESSAGE(std::string(x.name) << ": |E(1) - E(8)| " << de << " with symmetry, " << plain << " without; D "
                   << difference(a.wfn.D[0], b.wfn.D[0]) << " / " << difference(c.wfn.D[0], d.wfn.D[0]));
  }
}

// ---- perturbations, dropping and restoring, saddle points, factories -------------------------------------------------

TEST_CASE("symmetry: a perturbation is judged by strength times its operator, whatever the unit") {
  const Sys s = prepared(nh3(), 6);
  double E[2];
  int order[2];
  const double unit[2] = {1.0, 1e-9};
  for (int k = 0; k < 2; ++k) {
    const double u = unit[k];
    SCF x = make_scf(s.m, options_for(kHf)), p = make_scf(s.m, options_for(kHf));
    for (SCF* y : {&x, &p}) y->add_perturbation(electric_field(*y, {0.6 * u, -0.64 * u, 0.48 * u}), 0.01 / u);
    x.set_symmetry(s.ops);
    const Result r = x.run();
    E[k] = r.energy, order[k] = r.symmetry_order;
    CHECK(std::abs(r.energy - p.run().energy) <= 1e-9);
  }
  CHECK(order[0] == order[1]);
  MESSAGE("orders " << order[0] << " " << order[1] << ", E(1) - E(1e-9) " << E[0] - E[1]);
  // along an N-H bond (one mirror plane is left), at strength 0 and not: per V/m, in atomic units, and so large that
  // rounding noise is above the absolute limit
  std::array<double, 3> b{};
  for (int c = 0; c < 3; ++c) b[c] = s.m.atoms[1].position[c] - s.m.atoms[0].position[c];
  for (double u : {1.94469e-12, 1.0, 1e8})
    for (double strength : {0.0, 0.002 / u}) {
      SCF x = make_scf(s.m, options_for(kHf));
      x.add_perturbation(electric_field(x, {b[0] * u, b[1] * u, b[2] * u}), strength);
      x.set_symmetry(s.ops);
      INFO("unit " << u << ", strength " << strength);
      CHECK(x.run().symmetry_order == 2);
    }
}

TEST_CASE("symmetry: a followed instability is not averaged back to the saddle point") {
  struct Case {
    std::string name;
    Sys s;
    Reference ref;
  };
  const Case cases[] = {{"H2 2.0 A", prepared(make_mol({{1, {0, 0, 0}}, {1, {0, 0, 2.0}}}), 160), Reference::Unrestricted},
                        {"N2 1.4 A", prepared(make_mol({{7, {0, 0, 0}}, {7, {0, 0, 1.4}}}), 161), Reference::Unrestricted},
                        {"C2 RHF", prepared(make_mol({{6, {0, 0, 0}}, {6, {0, 0, 1.24}}}), 162), Reference::Restricted}};
  for (const Case& c : cases)
    for (SecondOrder second : {SecondOrder::Auto, SecondOrder::Off}) {
      INFO(c.name << ", second_order " << int(second));
      Options o = options_for(kHfRi);
      o.reference = c.ref, o.stability_check = true, o.second_order = second;
      SCF x = make_scf(c.s.m, o), p = make_scf(c.s.m, o);
      x.set_symmetry(c.s.ops);
      const Result r = x.run(), q = p.run();
      CHECK(r.converged);
      CHECK(r.energy <= q.energy + 1e-8);
      CHECK_FALSE(r.lowest_hessian_eigenvalue < -1e-4);
      MESSAGE(c.name << ": E " << r.energy << ", without symmetry " << q.energy << ", follows " << r.stability_follows
                     << ", order " << r.symmetry_order);
    }
}

TEST_CASE("symmetry: operations that set_symmetry takes are taken by run()") {
  const Sys s = prepared(nh3(), 6);
  for (double d : {5e-11, 5e-10, 5e-9}) {
    Molecule m = s.m;
    m.atoms[1].position[0] += d;
    SCF x = make_scf(m, options_for(kHf));
    INFO("displacement " << d);
    if (d > 1e-10) CHECK_THROWS_AS(x.set_symmetry(s.ops), std::invalid_argument);
    else {
      x.set_symmetry(s.ops);
      CHECK(x.run().symmetry_order == 6);
    }
  }
}

TEST_CASE("symmetry: the gradient of the user's perturbations is not projected") {
  const Sys s = prepared(make_mol({{2, {0, 0, 0}}, {1, {0, 0, 0.77}}}, 1), 15);
  std::array<double, 3> b{}, f{};
  for (int k = 0; k < 3; ++k) b[k] = s.m.atoms[1].position[k] - s.m.atoms[0].position[k];
  f = {b[1], -b[0], 0.0};
  const double len = std::hypot(f[0], f[1]);
  for (double& v : f) v *= 0.01 / len;
  SCF x = make_scf(s.m, options_for(kHf), "sto-3g"), p = make_scf(s.m, options_for(kHf), "sto-3g");
  for (SCF* y : {&x, &p}) y->add_perturbation(electric_field(*y, f), 1.0);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  Matrix d = x.gradient(r);
  la::axpy(d, -1.0, p.gradient(p.run()));
  CHECK(la::maxabs(d) <= 1e-6);
  MESSAGE("HeH+ in a perpendicular field: order " << r.symmetry_order << ", gradient difference " << la::maxabs(d));
}

TEST_CASE("symmetry: a density-dependent perturbation is tested again at convergence") {
  const Sys s = prepared(testing_dusk::water(), 25);
  const bite::Basis bs = load_basis(s.m, "def2-svp");
  const std::size_t n = bs.nbf();
  const std::array<double, 3> dir{0.3, 0.8, -0.52};
  const auto r = bite::multipole(bs, s.m.atoms[0].position, 1);
  Matrix V(n, n);
  for (int c = 0; c < 3; ++c)
    for (std::size_t k = 0; k < n * n; ++k) V.a[k] += dir[c] * r[c * n * n + k];
  std::vector<double> t;  // Tr DV from the guess to convergence
  {
    SCF x = make_scf(s.m, options_for(kHf));
    x.add_perturbation(callback_perturbation([&](const Matrix& D, Matrix&) {
      t.push_back(la::dot(D, V));
      return 0.0;
    }), 1.0);
    x.run();
  }
  // a one-sided wall that the guess density does not reach
  const double sgn = t.back() > t.front() ? 1 : -1, wall = t.front() + 0.3 * (t.back() - t.front());
  SCF x = make_scf(s.m, options_for(kHf)), p = make_scf(s.m, options_for(kHf));
  for (SCF* y : {&x, &p})
    y->add_perturbation(callback_perturbation([&](const Matrix& D, Matrix& F) {
      const double v = std::max(0.0, sgn * (la::dot(D, V) - wall));
      la::axpy(F, sgn * v * 2, V);
      return v * v;
    }), 1.0);
  x.set_symmetry(s.ops);
  const Result a = x.run(), b = p.run();
  CHECK(a.converged);
  CHECK(a.symmetry_order == 1);
  CHECK(std::abs(a.energy - b.energy) <= 1e-8);
  MESSAGE("wall: order " << a.symmetry_order << ", |dE| " << std::abs(a.energy - b.energy) << ", iterations "
                         << a.iterations << "/" << b.iterations);
}

TEST_CASE("symmetry: the residual of one operation by shell blocks equals the dense formula") {
  const Sys s = prepared(nh3(), 7);
  const SymmetryGroup g(s.ops, s.m);
  const bite::Basis basis = load_basis(s.m, "def2-tzvp");
  CHECK(basis.max_l() >= 3);
  const BasisSymmetry sym(g, basis);
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> u(-1, 1);
  Matrix X(basis.nbf(), basis.nbf());
  for (double& v : X.a) v = u(gen);
  double worst = 0;
  for (std::size_t k = 0; k < g.order(); ++k) {
    const Matrix T = sym.matrix(static_cast<int>(k));
    Matrix d = la::gemm(la::gemm(T, true, X, false), false, T, false);
    la::axpy(d, -1.0, X);
    worst = std::max(worst, std::abs(la::maxabs(d) - sym.residual(k, X)));
  }
  CHECK(worst <= 1e-13);
  MESSAGE("residual against dense: " << worst);
}

namespace {
Molecule tetrahedral(int centre, int Z, double d, int charge = 0, int mult = 1) {
  const double a = d / std::sqrt(3.0);
  return make_mol({{centre, {0, 0, 0}}, {Z, {a, a, a}}, {Z, {a, -a, -a}}, {Z, {-a, a, -a}}, {Z, {-a, -a, a}}}, charge, mult);
}
Molecule octahedral(int centre, int Z, double d, int charge = 0, int mult = 1) {
  return make_mol({{centre, {0, 0, 0}}, {Z, {d, 0, 0}}, {Z, {-d, 0, 0}}, {Z, {0, d, 0}},
                   {Z, {0, -d, 0}}, {Z, {0, 0, d}}, {Z, {0, 0, -d}}}, charge, mult);
}
/// a run with the symmetry that ends on the full group, and its distance from the run without
void check_kept(const std::string& label, const Sys& s, const Options& o, double tol, const char* basis = "def2-svp") {
  SCF x = make_scf(s.m, o, basis);
  x.set_symmetry(s.ops);
  const Result r = x.run(), p = make_scf(s.m, o, basis).run();
  const bool uhf = o.reference != Reference::Restricted;
  const double dD = asymmetry_of(x, s.ops, r.wfn.D, uhf);
  INFO(label);
  CHECK(r.converged);
  CHECK(r.symmetry_order == static_cast<int>(s.ops.size()));
  CHECK_FALSE(r.symmetry_broken);
  CHECK(dD <= 1e-9);
  CHECK(std::abs(r.energy - p.energy) <= tol);
  MESSAGE(label << ": order " << r.symmetry_order << " of " << s.ops.size() << ", D " << dD << ", E - E(plain) "
                << r.energy - p.energy << ", iterations " << r.iterations << "/" << p.iterations);
}
}  // namespace

TEST_CASE("symmetry: a plain run followed by a symmetric one on the same object is exactly invariant") {
  const Molecule ethylene = make_mol({{6, {0, 0, 0.67}}, {6, {0, 0, -0.67}}, {1, {0.93, 0, 1.23}}, {1, {-0.93, 0, 1.23}},
                                      {1, {0.93, 0, -1.23}}, {1, {-0.93, 0, -1.23}}});
  for (const Molecule& m : {nh3(), ethylene}) {
    const Sys s = prepared(m, 81);
    SCF x = make_scf(s.m, options_for({"pbe", JKMethod::Direct, SecondOrder::Auto, 4}));
    const double before = asymmetry_of(x, s.ops, x.run().wfn.D, false);
    x.set_symmetry(s.ops);
    const Result r = x.run();
    const double dD = asymmetry_of(x, s.ops, r.wfn.D, false);
    CHECK(r.converged);
    CHECK(r.symmetry_order == static_cast<int>(s.ops.size()));
    CHECK(dD <= 1e-11);
    MESSAGE("order " << r.symmetry_order << ": D " << before << " before, " << dD << " after, " << r.iterations
                     << " iterations");
  }
}

TEST_CASE("symmetry: a weakly broken-symmetry start stays broken") {
  const Sys s = prepared(make_mol({{1, {0, 0, 0}}, {1, {0, 0, 1.21}}}), 82);
  Options o = options_for(kHf, true);
  o.broken_symmetry = 45;
  SCF x = make_scf(s.m, o);
  const Result start = x.run();
  x.options().broken_symmetry = 0;
  const double a = asymmetry_of(x, s.ops, start.wfn.D, true);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  CHECK(r.converged);
  CHECK(r.energy - start.energy <= 1e-9);
  MESSAGE("H2 1.21 A: start asymmetry " << a << ", E - E(start) " << r.energy - start.energy << ", broken "
                                        << r.symmetry_broken << ", <S^2> " << r.s_squared);
}

TEST_CASE("slow-symmetry: a symmetry dropped for a passing density comes back") {
  check_kept("C2 PBE", prepared(make_mol({{6, {0, 0, 0}}, {6, {0, 0, 1.25}}}), 83), options_for({"pbe"}), 1e-6);
  Options core = options_for({"pbe", JKMethod::RI});
  core.guess = Guess::Core;
  // at the default grid the two quadratures differ by 4.7e-6 here: compared on the finest grid
  core.grid_level = 5;
  check_kept("TiCl4 core guess", prepared(tetrahedral(22, 17, 2.17), 84), core, 1e-6);
  Options stab = options_for(kHf, true);
  stab.stability_check = true;
  check_kept("LiH 4 A UHF stability", prepared(make_mol({{3, {0, 0, 0}}, {1, {0, 0, 4.0}}}), 85), stab, 1e-9);
}

TEST_CASE("symmetry: the symmetry comes back after a warm start from a run in a field") {
  const Sys s = prepared(ch4(), 86);
  SCF x = make_scf(s.m, options_for(kHf)), in_field = make_scf(s.m, options_for(kHf));
  in_field.add_perturbation(electric_field(in_field, {0.012, -0.0128, 0.0096}), 1.0);
  x.set_guess(in_field.run().wfn);
  x.set_symmetry(s.ops);
  const Result r = x.run(), p = make_scf(s.m, options_for(kHf)).run();
  const double dD = asymmetry_of(x, s.ops, r.wfn.D, false);
  CHECK(r.converged);
  CHECK(r.symmetry_order == 24);
  CHECK_FALSE(r.symmetry_broken);
  CHECK(dD <= 1e-9);
  CHECK(std::abs(r.energy - p.energy) <= 1e-9);
  MESSAGE("CH4 after a field: D " << dD << ", |dE| " << std::abs(r.energy - p.energy) << ", iterations " << r.iterations);
}

TEST_CASE("slow-symmetry: CrO4 2- does not lose the symmetry to the first iterations") {
  const Sys s = prepared(tetrahedral(24, 8, 1.65, -2), 87);
  const Options o = options_for({"pbe", JKMethod::RI});
  SCF x = make_scf(s.m, o);
  x.set_symmetry(s.ops);
  const Result r = x.run(), p = make_scf(s.m, o).run();
  CHECK(r.converged);
  CHECK(r.symmetry_order == 24);
  CHECK(r.iterations <= p.iterations + 3);
  MESSAGE("CrO4 2-: order " << r.symmetry_order << ", iterations " << r.iterations << "/" << p.iterations);
}

TEST_CASE("slow-symmetry: at a drop the plain Fock matrix orients the open level (CO2+)") {
  for (unsigned seed : {1u, 2u, 3u}) {
    const Sys s = prepared(make_mol({{6, {0, 0, 0}}, {8, {0, 0, 1.16}}, {8, {0, 0, -1.16}}}, 1, 2), seed);
    Options o = options_for({"pbe"}, true);
    o.convergence = Convergence{}, o.integral_threshold = Options{}.integral_threshold;  // as the review ran it
    SCF x = make_scf(s.m, o);
    x.set_symmetry(s.ops);
    const Result r = x.run();
    CHECK(r.converged);
    CHECK(r.iterations <= 15);
    MESSAGE("CO2+ orientation " << seed << ": " << r.iterations << " iterations, order " << r.symmetry_order);
  }
}

TEST_CASE("symmetry: ROHF ignores the symmetry") {
  const Sys s = prepared(testing_dusk::methyl(), 88);
  Options o = options_for(kHf, true);
  o.reference = Reference::RestrictedOpen;
  SCF x = make_scf(s.m, o);
  x.set_symmetry(s.ops);
  const Result r = x.run(), p = make_scf(s.m, o).run();
  CHECK(r.converged);
  CHECK(r.symmetry_order == 1);
  CHECK_FALSE(r.symmetry_broken);
  CHECK(r.energy == p.energy);
  CHECK(r.iterations == p.iterations);
  CHECK(r.wfn.D[0].a == p.wfn.D[0].a);
  CHECK(r.wfn.C[0].a == p.wfn.C[0].a);
  CHECK(r.wfn.F[0].a == p.wfn.F[0].a);
}

TEST_CASE("slow-symmetry: an open shell is not averaged past the third iteration (FeF6 4-)") {
  // the reference energy is that of a broken-symmetry solution, so of one orientation's grid (spread 2e-4 Eh): the
  // review's one, Euler angles from mt19937_64(1077), and its default thresholds
  Molecule m = octahedral(26, 9, 2.1, -4, 5);
  std::mt19937_64 gen(1077);
  std::uniform_real_distribution<double> u(0, 1);
  const double al = 2 * pi * u(gen), be = std::acos(2 * u(gen) - 1), ga = 2 * pi * u(gen);
  const double ca = std::cos(al), sa = std::sin(al), cb = std::cos(be), sb = std::sin(be), cg = std::cos(ga),
               sg = std::sin(ga);
  const Mat3 R{ca * cb * cg - sa * sg, -ca * cb * sg - sa * cg, ca * sb, sa * cb * cg + ca * sg,
               -sa * cb * sg + ca * cg, sa * sb, -sb * cg, sb * sg, cb};
  std::array<double, 3> t;
  t[0] = u(gen), t[1] = -u(gen), t[2] = 2 * u(gen);
  for (auto& a : m.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = R[3 * i] * p[0] + R[3 * i + 1] * p[1] + R[3 * i + 2] * p[2] + t[i];
  }
  Sys s{m, detect_symmetry(m)};
  symmetrise(s.m, s.ops);
  Options o = options_for({"pbe", JKMethod::RI}, true);
  o.convergence = Convergence{}, o.integral_threshold = Options{}.integral_threshold;
  SCF x = make_scf(s.m, o);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  CHECK(r.converged);
  CHECK(std::abs(r.energy + 1860.53839) <= 1e-5);
  MESSAGE("FeF6 4-: E " << std::setprecision(12) << r.energy << ", order " << r.symmetry_order << ", " << r.iterations
                        << " iterations");
}

TEST_CASE("symmetry: a field scan under second order keeps the symmetry") {
  const Sys s = prepared(make_mol({{9, {0, 0, 0}}, {1, {0, 0, 0.92}}}), 90);
  std::array<double, 3> axis{};
  for (int k = 0; k < 3; ++k) axis[k] = s.m.atoms[1].position[k] - s.m.atoms[0].position[k];
  const double len = std::hypot(axis[0], axis[1], axis[2]);
  for (double& v : axis) v /= len;
  for (bool stability : {false, true}) {
    Options o = options_for(kHfSo);
    o.stability_check = stability;
    SCF x = make_scf(s.m, o);
    const std::size_t f = x.add_perturbation(electric_field(x, axis), 0.0);
    x.set_symmetry(s.ops);
    for (double field : {0.0, 0.002, 0.004, 0.008}) {
      x.set_strength(f, field);
      const Result r = x.run();
      const double dD = asymmetry_of(x, s.ops, r.wfn.D, false);
      CHECK(r.converged);
      CHECK(r.symmetry_order == 8);
      CHECK(dD <= 1e-11);
      MESSAGE("HF field " << field << ", stability " << stability << ": order " << r.symmetry_order << ", D " << dD);
    }
  }
}

TEST_CASE("slow-symmetry: CO2+ under second order") {
  const Sys s = prepared(make_mol({{6, {0, 0, 0}}, {8, {0, 0, 1.16}}, {8, {0, 0, -1.16}}}, 1, 2), 1);
  Options o = options_for({"pbe", JKMethod::Direct, SecondOrder::On}, true);
  o.convergence = Convergence{}, o.integral_threshold = Options{}.integral_threshold;
  SCF x = make_scf(s.m, o);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  CHECK(r.converged);
  CHECK(r.iterations <= 15);
  MESSAGE("CO2+ second order: " << r.iterations << " iterations, order " << r.symmetry_order);
}

namespace {
/// a converged run with the symmetry of s, for its Result::lowest_hessian_eigenvalue
double lowest_with_symmetry(const Sys& s, const Options& o) {
  SCF x = make_scf(s.m, o);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  CHECK(r.converged);
  return r.lowest_hessian_eigenvalue;
}
}  // namespace

TEST_CASE("slow-symmetry: a symmetric saddle point is found (Ni atom, N2, N3)") {
  const double ni = lowest_with_symmetry(prepared(make_mol({{28, {0, 0, 0}}}), 91), options_for(kHf, true));
  CHECK(ni < -1e-4);
  MESSAGE("Ni atom singlet UHF: " << ni);
  for (unsigned seed = 1; seed <= 6; ++seed) {
    const double v = lowest_with_symmetry(prepared(make_mol({{7, {0, 0, 0}}, {7, {0, 0, 1.8}}}), seed),
                                          options_for({"pbe", JKMethod::Direct, SecondOrder::On}));
    CHECK(std::abs(v - 0.3213) <= 1e-3);
    MESSAGE("N2 1.8 A, orientation " << seed << ": " << v);
  }
  const double n3 = lowest_with_symmetry(
      prepared(make_mol({{7, {0, 0, 0}}, {7, {0, 0, 1.18}}, {7, {0, 0, -1.18}}}, 0, 2), 92), options_for(kHf, true));
  CHECK(std::abs(n3 + 0.0048) <= 1e-3);
  MESSAGE("N3 UHF: " << n3);
}

TEST_CASE("symmetry: a factory that moves the atoms is refused") {
  Molecule m = tilted(nh3(), 93);
  for (auto& a : m.atoms)
    for (double& x : a.position) x = std::round(x * 1e4) / 1e4;  // as read from a file: not exactly symmetric
  const Options o = options_for(kHf);
  const SCFFactory moving = [&](const Molecule& g) {
    Molecule t = g;
    auto ops = detect_symmetry(t);
    symmetrise(t, ops);
    return make_scf(t, o, "sto-3g");
  };
  const SCFFactory plain = [&](const Molecule& g) { return make_scf(g, o, "sto-3g"); };
  CHECK_THROWS_AS(hessian_fd_scf(m, moving), std::invalid_argument);
  CHECK_THROWS_AS(optimize_scf(m, moving), std::invalid_argument);
  CHECK_NOTHROW(hessian_fd_scf(m, plain));
  CHECK_NOTHROW(optimize_scf(m, plain));
}

// ---- one group for a scan, the preconditioner memory, lazy objects, order 1, the average, large orbits ---------------

namespace {
std::array<double, 3> unit_from(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  std::array<double, 3> u{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const double len = std::hypot(u[0], u[1], u[2]);
  for (double& v : u) v /= len;
  return u;
}
std::array<double, 3> times(const std::array<double, 3>& u, double f) { return {f * u[0], f * u[1], f * u[2]}; }

/// He at the images of one point under the rotations and reflections of the icosahedron (12 vertices) or of the cube
/// (48: a general position), closed shell
Molecule he_icosahedron(double r) {
  const double p = (1 + std::sqrt(5.0)) / 2, f = r / std::sqrt(1 + p * p);
  Atoms a;
  for (double s : {-1.0, 1.0})
    for (double t : {-1.0, 1.0})
      for (int k = 0; k < 3; ++k) {
        std::array<double, 3> x{};
        x[(k + 1) % 3] = s * f, x[(k + 2) % 3] = t * p * f;
        a.push_back({2, x});
      }
  return make_mol(a);
}
Molecule he48() {
  const std::array<double, 3> v{1.3, 2.9, 4.7};
  const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  Atoms a;
  for (const auto& q : perm)
    for (int s = 0; s < 8; ++s)
      a.push_back({2, {(s & 1 ? -1 : 1) * v[q[0]], (s & 2 ? -1 : 1) * v[q[1]], (s & 4 ? -1 : 1) * v[q[2]]}});
  return make_mol(a);
}
}  // namespace

TEST_CASE("symmetry: one group and one quadrature for a finite-field scan") {
  const Sys s = prepared(ch4(), 111);
  const auto u = unit_from(s.m.atoms[0].position, s.m.atoms[1].position);
  const double h = 2e-3;
  double alpha[2];
  int order[2][3];
  for (bool symmetry : {false, true}) {
    SCF x = make_scf(s.m, options_for({"hf", JKMethod::COSX}));
    const std::size_t f = x.add_perturbation(electric_field(x, times(u, h)), 1.0);
    if (symmetry) x.set_symmetry(s.ops);
    double E[3];
    for (int k = 0; k < 3; ++k) {
      x.set_strength(f, 1.0 - k);
      const Result r = x.run();
      CHECK(r.converged);
      E[k] = r.energy, order[symmetry][k] = r.symmetry_order;
    }
    alpha[symmetry] = -(E[0] - 2 * E[1] + E[2]) / (h * h);
  }
  CHECK(order[1][0] == 6);
  CHECK(order[1][1] == order[1][0]);
  CHECK(order[1][2] == order[1][0]);
  CHECK(std::abs(alpha[1] - alpha[0]) <= 0.05);
  MESSAGE("CH4 HF COSX along C-H: alpha " << alpha[1] << " with symmetry, " << alpha[0] << " without, orders "
                                          << order[1][0] << " " << order[1][1] << " " << order[1][2]);
}

TEST_CASE("symmetry: the preconditioner memory of another group does not enter a run") {
  const Sys s = prepared(nh3(), 777);
  const auto axis = unit_from(centroid(s.m, 1), centroid(s.m, 7));
  Options o = options_for({"hf", JKMethod::COSX});
  o.stability_check = true;
  SCF x = make_scf(s.m, o);
  const std::size_t f = x.add_perturbation(electric_field(x, times(axis, 1e-3)), 1.0);
  x.set_symmetry(s.ops);
  for (double strength : {1.0, 1.5, 2.0, 2.5}) {
    x.set_strength(f, strength);
    const Result r = x.run();
    INFO("strength " << strength);
    CHECK(r.converged);
    CHECK(r.symmetry_order == 6);
    CHECK_FALSE(r.symmetry_broken);
  }
  // plain run, set_symmetry, the same invariant guess again: only the memory differs from a fresh object
  SCF l = make_scf(s.m, options_for({"lda", JKMethod::RI}));
  l.set_symmetry(s.ops);
  const Wavefunction guess = l.run().wfn;
  o.cosx_overlap_fit = false, o.stability_check = false;
  SCF y = make_scf(s.m, o), fresh = make_scf(s.m, o);
  y.set_guess(guess);
  y.run();
  y.set_symmetry(s.ops);
  y.set_guess(guess);
  fresh.set_symmetry(s.ops);
  fresh.set_guess(guess);
  const Result r = y.run(), p = fresh.run();
  CHECK(r.symmetry_order == 6);
  CHECK(std::abs(r.energy - p.energy) <= 1e-9);
  // the memory of the plain run would change the steps: 12 response and 9 Fock builds instead of 9 and 5
  CHECK(r.response_builds == p.response_builds);
  CHECK(r.fock_builds == p.fock_builds);
  MESSAGE("plain then symmetric: E - E(fresh) " << r.energy - p.energy << ", response builds " << r.response_builds << "/"
                                                << p.response_builds << ", Fock builds " << r.fock_builds << "/" << p.fock_builds);
}

TEST_CASE("symmetry: a field that leaves a subgroup makes no new reduced object in the next run") {
  const Sys s = prepared(nh3(), 113);
  SCF x = make_scf(s.m, options_for({"b3lyp", JKMethod::COSX}));
  x.add_perturbation(electric_field(x, times(unit_from(s.m.atoms[0].position, s.m.atoms[1].position), 2e-3)), 1.0);
  x.set_symmetry(s.ops);
  const Result r = x.run();
  CHECK(r.symmetry_order == 2);
  const int first = response_model(x, r).reduced_setups;
  const Result again = x.run();
  CHECK(again.symmetry_order == 2);
  CHECK(response_model(x, again).reduced_setups == first);
  MESSAGE("reduced objects: " << first << " after the first run, " << response_model(x, again).reduced_setups
                              << " after the second");
}

TEST_CASE("symmetry: a group of order 1 is no symmetry") {
  const Sys s = prepared(nh3(), 114);
  for (const Method& m : {Method{"pbe", JKMethod::RI}, Method{"b3lyp", JKMethod::COSX}}) {
    SCF x = make_scf(s.m, options_for(m)), p = make_scf(s.m, options_for(m));
    x.set_symmetry({s.ops[0]});
    const Result a = x.run(), b = p.run();
    INFO(std::string(m.name));
    CHECK(a.energy == b.energy);
    CHECK(a.iterations == b.iterations);
    CHECK(a.symmetry_order == 1);
    CHECK(response_model(x, a).made_full_objects());
    CHECK(response_model(x, a).reduced_setups == 0);
  }
}

TEST_CASE("symmetry: the average equals the dense formula for several groups") {
  struct Case {
    const char* name;
    Molecule m;
    std::size_t keep;  // operations used: 0 all, 3 the rotations of C3v
  };
  for (const Case& c : {Case{"benzene", benzene(), 0}, Case{"NH3 C3v", nh3(), 0}, Case{"NH3 C3", nh3(), 3}, Case{"CH4", ch4(), 0}}) {
    Sys s = prepared(c.m, 115);
    if (c.keep) {
      std::vector<SymmetryOperation> rot;
      for (const auto& op : s.ops) {
        const Mat3& W = op.W;
        const double det = W[0] * (W[4] * W[8] - W[5] * W[7]) - W[1] * (W[3] * W[8] - W[5] * W[6]) + W[2] * (W[3] * W[7] - W[4] * W[6]);
        if (det > 0) rot.push_back(op);
      }
      s.ops = rot;
      REQUIRE(s.ops.size() == c.keep);
    }
    const SymmetryGroup g(s.ops, s.m);
    const bite::Basis basis = load_basis(s.m, "def2-svp");
    const BasisSymmetry sym(g, basis);
    const std::size_t n = basis.nbf();
    std::mt19937 gen(4);
    std::uniform_real_distribution<double> u(-1, 1);
    Matrix X(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = u(gen);
    for (bool symmetric : {true, false}) {
      if (!symmetric)
        for (std::size_t j = 1; j < n; ++j) X(0, j) += u(gen);
      const Matrix A = sym.average(X, 1), B = sym.average(X, 8);
      Matrix dense(n, n);
      for (std::size_t k = 0; k < g.order(); ++k) {
        const Matrix T = sym.matrix(static_cast<int>(k));
        la::axpy(dense, 1.0 / g.order(), la::gemm(T, true, la::gemm(X, false, T, false), false));
      }
      const std::string label = std::string(c.name) + (symmetric ? "" : ", not symmetric");
      INFO(label);
      CHECK(A.a == B.a);
      double skew = 0;
      for (std::size_t i = 0; symmetric && i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) skew = std::max(skew, std::abs(A(i, j) - A(j, i)));
      CHECK(skew == 0);
      CHECK(difference(A, dense) <= 1e-13);
      MESSAGE(label << ": against dense " << difference(A, dense));
    }
    // a NaN anywhere reaches the output
    for (const auto& [i, j] : std::vector<std::pair<std::size_t, std::size_t>>{{3, 3}, {0, n - 1}, {n - 1, 0}}) {
      Matrix Y(n, n);
      Y(i, j) = Y(j, i) = std::numeric_limits<double>::quiet_NaN();
      const Matrix A = sym.average(Y, 2);
      CHECK(std::any_of(A.a.begin(), A.a.end(), [](double v) { return std::isnan(v); }));
    }
  }
}

TEST_CASE("symmetry: large orbits take finer grids") {
  auto check = [](const std::string& label, const Sys& s, const char* method, int xc_level, int cosx_level, int level = 3) {
    Options o = options_for({method, JKMethod::COSX});
    o.grid_level = level;
    SCF x = make_scf(s.m, o, "sto-3g");
    x.set_symmetry(s.ops);
    const Result r = x.run();
    REQUIRE(r.converged);
    FockModel& model = response_model(x, r);
    const SymmetryGroup g(s.ops, x.molecule());
    const BasisSymmetry sym(g, x.basis());
    const auto grid = dft::make_grid(x.molecule(), xc_level, 0, 0, GridPruning::On, g.atom_weights());
    // the model holds the objects of the run's group; make_cosx here gives what the expected level holds
    dft::XC* xc = model.xc(true);
    auto* cx = static_cast<CosxBuilder*>(model.jk(true));
    o.cosx_grid_level = cosx_level;
    const bite::Basis aux = load_basis(x.molecule(), "def2-universal-jkfit");
    const auto ref = make_cosx(x.molecule(), x.basis(), &aux, o, 0.0, &g, &sym);
    const dft::XC three(x.molecule(), x.basis(), method, level, 0, 500.0, 0, 0, false, false, GridPruning::On, {&g});
    INFO(label);
    CHECK(xc->grid().size() == grid.size());
    CHECK(cx->npoints() == static_cast<CosxBuilder*>(ref.get())->npoints());
    CHECK(xc->nl_grid().size() == three.nl_grid().size());
    MESSAGE(label << ": XC " << xc->grid().size() << " points, COSX " << cx->npoints() << ", VV10 " << xc->nl_grid().size());
  };
  // hybrids: a functional without exact exchange has no COSX builder
  check("benzene (orbit 6)", prepared(benzene(), 116), "pbe0", 3, 1);
  check("He12 (orbit 12)", prepared(he_icosahedron(1.7), 117), "wb97x-v", 4, 2);
  check("He48 (orbit 48)", prepared(he48(), 118), "pbe0", 4, 3);
  // 2 of 13 atoms on level 5 have more points than all 13 on level 4
  Molecule m = he_icosahedron(1.7);
  m.atoms.push_back(testing_dusk::make_mol({{10, {0, 0, 0}}}).atoms[0]);
  check("NeHe12 on level 4", prepared(m, 120), "pbe0", 4, 2, 4);
}

TEST_CASE("slow-symmetry: gradient of a case with raised grid levels (He12)") {
  const Sys s = prepared(he_icosahedron(1.5), 119);
  const std::vector<std::pair<const char*, Displacement>> moves{{"breathing", radial(0)}};
  gradient_against_differences("He12 PBE", s, {"pbe", JKMethod::RI}, false, moves);
  gradient_against_differences("He12 HF COSX", s, {"hf", JKMethod::COSX}, false, moves);
}

TEST_CASE("symmetry: occupied-orbital K, a coarse XC grid and loose Hessian integrals meet the symmetry") {
  const Sys s = prepared(nh3(), 120);
  auto symmetric = [&](const Options& o, bool invariant = true) {
    SCF x = make_scf(s.m, o);
    x.set_symmetry(s.ops);
    const Result r = x.run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == 6);
    CHECK_FALSE(r.symmetry_broken);
    if (invariant) CHECK(asymmetry_of(x, s.ops, r.wfn.D, false) <= 1e-9);
    return r;
  };
  for (const char* method : {"hf", "b3lyp"}) {
    Options o = options_for({method, JKMethod::RI});
    o.ri_occ_k_from = 1;
    const Result r = symmetric(o);
    Options ref = options_for({method, JKMethod::RI});
    const bool hf = std::string(method) == "hf";
    const Result p = hf ? make_scf(s.m, o).run() : symmetric(ref);
    INFO(std::string(method));
    CHECK(std::abs(r.energy - p.energy) <= (hf ? 1e-9 : 1e-8));
    MESSAGE("ri_occ_k_from " << std::string(method) << ": dE " << r.energy - p.energy);
  }
  {
    Options o = options_for({"pbe", JKMethod::RI});
    const Result p = symmetric(o);
    o.xc_coarse_level = 1;
    const Result r = symmetric(o);
    CHECK(r.energy == p.energy);
    CHECK(r.iterations == p.iterations);
    CHECK(r.wfn.D[0].a == p.wfn.D[0].a);
  }
  {
    Options o = options_for({"hf", JKMethod::Direct, SecondOrder::On});
    o.hessian_threshold = 1e-8;
    const Result r = symmetric(o), p = make_scf(s.m, o).run();
    CHECK(std::abs(r.energy - p.energy) <= 1e-9);
    MESSAGE("hessian_threshold: dE " << r.energy - p.energy);
  }
}

// ---- RI-J and RI-K from the unique auxiliary shells ------------------------------------------------------------------

namespace {
Molecule ethylene() {
  return make_mol({{6, {0, 0, 0.67}}, {6, {0, 0, -0.67}}, {1, {0.93, 0, 1.23}}, {1, {-0.93, 0, 1.23}},
                   {1, {0.93, 0, -1.23}}, {1, {-0.93, 0, -1.23}}});
}
Molecule ptcl4() {
  const double d = 2.32;
  return make_mol({{78, {0, 0, 0}}, {17, {d, 0, 0}}, {17, {-d, 0, 0}}, {17, {0, d, 0}}, {17, {0, -d, 0}}}, -2);
}

struct JK {
  std::vector<Matrix> J, K;
};
/// the builder's J (and K) of D, averaged over the group
JK averaged(JKBuilder& b, const BasisSymmetry& sym, const std::vector<Matrix>& D, bool exchange) {
  JK x;
  b.build(D, &x.J, exchange ? &x.K : nullptr);
  for (auto* v : {&x.J, &x.K})
    for (Matrix& m : *v) m = sym.average(m, 0);
  return x;
}
double deviation(const std::vector<Matrix>& a, const std::vector<Matrix>& b) {
  REQUIRE(a.size() == b.size());
  double d = 0;
  for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, difference(a[i], b[i]));
  return d;
}

/// reduced (J only, and with K) against whole builder, both averaged, for invariant densities: the converged HF one
/// (not of a tilted ECP case) and an averaged random one, restricted and two spin densities; 1/r and erfc(0.3 r)/r
void ri_builders(const std::string& label, const Sys& s, const bite::Basis* even = nullptr, double tol = 1e-9,
                 bool converged = true) {
  INFO(label);
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const bite::Basis aux = even ? *even : load_basis(s.m, "def2-universal-jkfit");
  const SymmetryGroup g(s.ops, s.m);
  const BasisSymmetry sym(g, basis);
  const auto aux_sym = std::make_shared<const BasisSymmetry>(g, aux);
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  auto random = [&] {
    Matrix X(basis.nbf(), basis.nbf());
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = u(gen);
    return sym.average(X, 0);
  };
  std::vector<std::vector<Matrix>> densities{{random()}, {random(), random()}};
  if (converged) {
    SCF scf = make_scf(s.m, options_for(kHfRi));
    densities.push_back({sym.average(scf.run().wfn.D[0], 0)});
  }
  const RISymmetry j_only{aux_sym, false}, with_k{aux_sym, true};
  for (double omega : {0.0, -0.3})
    for (const auto& D : densities) {
      Options o;
      o.reference = D.size() == 2 ? Reference::Unrestricted : Reference::Restricted;
      RIBuilder whole(basis, aux, o, omega), whole32(basis, aux, o, omega, true);
      RIBuilder rj(basis, aux, o, omega, false, &j_only), rk(basis, aux, o, omega, false, &with_k),
          rk32(basis, aux, o, omega, true, &with_k), rj32(basis, aux, o, omega, true, &j_only);
      const JK w = averaged(whole, sym, D, true), w32 = averaged(whole32, sym, D, true);
      const JK a = averaged(rj, sym, D, false), b = averaged(rk, sym, D, true), c = averaged(rk32, sym, D, true),
               d = averaged(rj32, sym, D, false);
      const double single = std::max(deviation(w32.J, w.J), deviation(w32.K, w.K));
      const double dj = deviation(a.J, w.J), djk = deviation(b.J, w.J), dk = deviation(b.K, w.K),
                   ds = std::max({deviation(c.J, w.J), deviation(c.K, w.K), deviation(d.J, w.J)});
      CHECK(dj <= tol);
      CHECK(djk <= tol);
      CHECK(dk <= tol);
      CHECK(ds <= std::max(1e-5, single));
      std::vector<Matrix> K;
      CHECK_THROWS_AS(rj.build(D, nullptr, &K), std::logic_error);
      CHECK_THROWS_AS(rk.b(0, 0, 0), std::logic_error);
      CHECK_FALSE(rk.set_occupied_only(true));
      const double bytes = double(rk.columns()) / double(aux.nbf());
      MESSAGE(label << " omega " << omega << " spins " << D.size() << ": columns " << rk.columns() << "/" << aux.nbf()
                    << " (" << bytes << "), J " << dj << " / " << djk << ", K " << dk << ", single " << ds << " (whole "
                    << single << "), ndropped " << rk.fit_info().ndropped);
    }
}
}  // namespace

TEST_CASE("symmetry: RI-J and RI-K of the unique auxiliary shells, builders (H2O, NH3, C3)") {
  ri_builders("H2O", prepared(testing_dusk::water(), 130));
  Sys n = prepared(nh3(), 131);
  ri_builders("NH3", n);
  std::erase_if(n.ops, [](const SymmetryOperation& g) {
    const auto& W = g.W;
    return W[0] * (W[4] * W[8] - W[5] * W[7]) - W[1] * (W[3] * W[8] - W[5] * W[6]) + W[2] * (W[3] * W[7] - W[4] * W[6]) < 0;
  });
  REQUIRE(n.ops.size() == 3);
  ri_builders("NH3 C3", n);
}

TEST_CASE("slow-symmetry: RI-J and RI-K of the unique auxiliary shells, more builders") {
  ri_builders("benzene", prepared(benzene(), 132));
  ri_builders("CH4", prepared(ch4(), 133));
  ri_builders("SF6", prepared(octahedron(), 134));
  ri_builders("PtCl4 2-", prepared(ptcl4(), 135), nullptr, 1e-9, false);
  ri_builders("C2H4", prepared(ethylene(), 136));
}

TEST_CASE("symmetry: RI of the unique shells, the sub-basis integrals, an ill-conditioned metric, threads") {
  const Sys s = prepared(testing_dusk::water(), 137);
  const bite::Basis basis = load_basis(s.m, "def2-svp"), aux = load_basis(s.m, "def2-universal-jkfit");
  const SymmetryGroup g(s.ops, s.m);
  const auto aux_sym = std::make_shared<const BasisSymmetry>(g, aux);
  {  // the integrals of a basis made of the unique shells are the columns of the whole ones
    std::vector<bite::Shell> shells;
    for (std::size_t u : aux_sym->unique_shells()) shells.push_back(aux.input_shells()[u]);
    const bite::Basis sub(std::move(shells), aux.angular(), aux.normalization());
    const auto pairs = bite::coulomb_3c_significant_pairs(basis, aux, {});
    const std::size_t rows = bite::pair_blocks_size(basis, aux, pairs) / aux.nbf();
    std::vector<double> full(rows * aux.nbf()), part(rows * sub.nbf());
    bite::coulomb_3c_pairs(basis, aux, pairs, full.data(), {});
    bite::coulomb_3c_pairs(basis, sub, pairs, part.data(), {});
    double worst = 0, largest = 0;
    std::size_t c = 0;
    for (std::size_t u : aux_sym->unique_shells())
      for (int k = 0; k < aux.shell(u).nfunc; ++k, ++c)
        for (std::size_t r = 0; r < rows; ++r) {
          const double x = full[r * aux.nbf() + aux.offset(u) + k];
          worst = std::max(worst, std::abs(x - part[r * sub.nbf() + c])), largest = std::max(largest, std::abs(x));
        }
    REQUIRE(c == sub.nbf());
    CHECK(worst <= 1e-15 * largest);
    MESSAGE("sub-basis integrals: " << worst << " of " << largest);
  }
  {  // an uncontracted even-tempered auxiliary set, s to g: the metric has a condition above 1e12
    std::vector<bite::Shell> shells;
    for (std::size_t a = 0; a < s.m.atoms.size(); ++a)
      for (int l = 0; l <= (s.m.atoms[a].Z == 1 ? 2 : 4); ++l)
        for (double e = 0.15; e < (s.m.atoms[a].Z == 1 ? 40.0 : 2000.0); e *= 1.45)
          shells.push_back({l, s.m.atoms[a].position, {e}, {1.0}, 1, static_cast<int>(a)});
    const bite::Basis even(std::move(shells), bite::Angular::Spherical);
    Options o;
    const RIBuilder whole(basis, even, o, 0.0);
    CHECK(whole.fit_info().condition > 1e12);
    MESSAGE("even-tempered: condition " << whole.fit_info().condition << ", dropped " << whole.fit_info().ndropped);
    ri_builders("H2O even-tempered", s, &even, 1e-8, false);
  }
  {
    std::mt19937 gen(6);
    const BasisSymmetry sym(g, basis);
    Matrix X(basis.nbf(), basis.nbf());
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = std::uniform_real_distribution<double>(-0.5, 0.5)(gen);
    const std::vector<Matrix> D{sym.average(X, 0)};
    for (bool single : {false, true}) {
      std::vector<std::vector<Matrix>> J, K;
      for (int threads : {1, 4, 8}) {
        Options o;
        o.threads = threads;
        const RISymmetry j_only{aux_sym, false}, with_k{aux_sym, true};
        RIBuilder rj(basis, aux, o, 0.0, single, &j_only), rk(basis, aux, o, 0.0, single, &with_k);
        std::vector<Matrix> j, k, jk;
        rj.build(D, &j, nullptr);
        rk.build(D, &jk, &k);
        J.push_back(j), K.push_back(k);
      }
      for (int i : {1, 2}) {
        CHECK(J[i][0].a == J[0][0].a);
        CHECK(difference(K[i][0], K[0][0]) <= 1e-12);
      }
    }
  }
}

namespace {
struct WholeRi {  // FockModel::reduced_ri off for a scope
  explicit WholeRi(bool off) { FockModel::reduced_ri = !off; }
  ~WholeRi() { FockModel::reduced_ri = true; }
};

struct RiRun {
  Result r;
  Matrix g;
  bool reduced = false, full = false;  ///< the model's jk(true) is a reduced builder; whole-grid objects after run()
};
RiRun ri_run(const Sys& s, const Options& o, bool whole, bool gradient = false,
             const std::function<void(SCF&)>& setup = {}) {
  const WholeRi sw(whole);
  SCF scf = make_scf(s.m, o);
  scf.set_symmetry(s.ops);
  if (setup) setup(scf);
  RiRun x;
  x.r = scf.run();
  CHECK(x.r.converged);
  FockModel& model = response_model(scf, x.r);
  x.full = model.made_full_objects();
  if (gradient) x.g = scf.gradient(x.r);
  if (x.r.symmetry_order > 1) {
    JKBuilder* b = model.jk(true);
    if (const auto* cx = dynamic_cast<const CosxBuilder*>(b)) b = cx->j_builder();
    x.reduced = static_cast<RIBuilder*>(b)->reduced();
  }
  return x;
}
/// the run with the RI builders of the unique auxiliary shells against the run with the whole ones
void against_whole(const std::string& label, const Sys& s, const Options& o, bool gradient = false,
                   const std::function<void(SCF&)>& setup = {}) {
  INFO(label);
  const RiRun a = ri_run(s, o, false, gradient, setup), b = ri_run(s, o, true, gradient, setup);
  if (a.r.symmetry_order > 1) CHECK(a.reduced);
  CHECK_FALSE(b.reduced);
  CHECK(a.r.symmetry_order == b.r.symmetry_order);
  const double de = std::abs(a.r.energy - b.r.energy);
  CHECK(de <= 1e-9);
  CHECK(std::abs(a.r.iterations - b.r.iterations) <= 1);
  double dg = 0;
  if (gradient) {
    dg = difference(a.g, b.g);
    CHECK(dg <= 1e-7);
  }
  MESSAGE(label << ": order " << a.r.symmetry_order << ", dE " << de << ", dg " << dg << ", iterations " << a.r.iterations
                << "/" << b.r.iterations << ", whole objects " << a.full);
}
Sys cation_of(Sys s) {
  s.m.charge = 1, s.m.multiplicity = 2;
  return s;
}
}  // namespace

TEST_CASE("symmetry: SCF with the RI builders of the unique shells against the whole ones") {
  const Sys s = prepared(ethylene(), 140);
  against_whole("C2H4 HF", s, options_for(kHfRi), true);
  against_whole("C2H4 PBE", s, options_for({"pbe", JKMethod::RI}), true);
  against_whole("C2H4 wB97X-V", s, options_for({"wb97x-v", JKMethod::RI}), true);
  against_whole("C2H4 B3LYP COSX", s, options_for({"b3lyp", JKMethod::COSX}));
  against_whole("C2H4+ UHF", cation_of(s), options_for(kHfRi, true), true);
  Options o = options_for({"b3lyp", JKMethod::COSX});
  o.cosx_overlap_fit = false;  // the COSX gradient needs it off
  against_whole("C2H4 B3LYP COSX without the fit", s, o, true);
}

TEST_CASE("slow-symmetry: SCF with the RI builders of the unique shells, more molecules") {
  for (const auto& [name, s] : {std::pair<std::string, Sys>{"benzene", prepared(benzene(), 141)},
                               {"CH4", prepared(ch4(), 142)},
                               {"SF6", prepared(octahedron(), 143)},
                               {"PtCl4 2-", prepared(ptcl4(), 144)}}) {
    against_whole(name + " HF", s, options_for(kHfRi), true);
    against_whole(name + " B3LYP", s, options_for({"b3lyp", JKMethod::RI}));
    against_whole(name + " PBE", s, options_for({"pbe", JKMethod::RI}));
    against_whole(name + " wB97X-V", s, options_for({"wb97x-v", JKMethod::RI}));
    against_whole(name + " B3LYP COSX", s, options_for({"b3lyp", JKMethod::COSX}));
  }
}

TEST_CASE("symmetry: COSX without an auxiliary basis") {
  const Sys s = prepared(testing_dusk::water(), 145);
  const Options o = options_for({"hf", JKMethod::COSX});
  auto run = [&](bool whole) {
    const WholeRi sw(whole);
    SCF scf(s.m, load_basis(s.m, "def2-svp"), o);
    scf.set_symmetry(s.ops);
    return scf.run();
  };
  const Result a = run(false), b = run(true);
  CHECK(a.symmetry_order == 4);
  CHECK(std::abs(a.energy - b.energy) <= 1e-10);
}

TEST_CASE("symmetry: equal eigenvalues of the metric at the cut are dropped together") {
  // an E pair of this set lies at 1e-12 of the largest eigenvalue, and eigh splits it by more than 1e-6 relative; whether
  // the cut then falls between the two depends on the orientation
  for (unsigned seed : {150, 151, 152, 153, 154, 155}) {
    const Sys s = prepared(nh3(), seed);
    const bite::Basis basis = load_basis(s.m, "def2-svp");
    std::vector<bite::Shell> shells;
    for (std::size_t a = 0; a < s.m.atoms.size(); ++a)
      for (int l = 0; l <= (s.m.atoms[a].Z == 1 ? 2 : 3); ++l)
        for (double e = 0.052735890928338 * (1 + 0.1 * l); e < (s.m.atoms[a].Z == 1 ? 40.0 : 1500.0); e *= 1.5)
          shells.push_back({l, s.m.atoms[a].position, {e}, {1.0}, 1, static_cast<int>(a)});
    const bite::Basis aux(std::move(shells), bite::Angular::Spherical);
    const SymmetryGroup g(s.ops, s.m);
    const BasisSymmetry sym(g, basis);
    const RISymmetry with_k{std::make_shared<const BasisSymmetry>(g, aux), true};
    const Options o = options_for(kHfRi);
    RIBuilder whole(basis, aux, o, 0.0), reduced(basis, aux, o, 0.0, false, &with_k);
    const std::vector<Matrix> D{sym.average(make_scf(s.m, o).run().wfn.D[0], 0)};
    const JK w = averaged(whole, sym, D, true), r = averaged(reduced, sym, D, true);
    CHECK(deviation(r.J, w.J) <= 2e-8);
    CHECK(deviation(r.K, w.K) <= 2e-8);
    MESSAGE("dropped " << whole.fit_info().ndropped << ", J " << deviation(r.J, w.J) << ", K " << deviation(r.K, w.K));
  }
}

TEST_CASE("symmetry: J of the unique auxiliary shells does not amplify the rounding of the integrals") {
  // condition 1e11, Cholesky: with the symmetric root of the metric J was off by up to 7e-11 here
  double dj = 0, dk = 0;
  for (unsigned seed : {150, 151, 152, 153, 154, 155}) {
    const Sys s = prepared(nh3(), seed);
    const bite::Basis basis = load_basis(s.m, "def2-svp");
    std::vector<bite::Shell> shells;
    for (std::size_t a = 0; a < s.m.atoms.size(); ++a)
      for (int l = 0; l <= (s.m.atoms[a].Z == 1 ? 2 : 3); ++l)
        for (double e = 0.1 * (1 + 0.1 * l); e < (s.m.atoms[a].Z == 1 ? 40.0 : 1500.0); e *= 1.7)
          shells.push_back({l, s.m.atoms[a].position, {e}, {1.0}, 1, static_cast<int>(a)});
    const bite::Basis aux(std::move(shells), bite::Angular::Spherical);
    const SymmetryGroup g(s.ops, s.m);
    const BasisSymmetry sym(g, basis);
    const RISymmetry with_k{std::make_shared<const BasisSymmetry>(g, aux), true};
    const Options o = options_for(kHfRi);
    RIBuilder whole(basis, aux, o, 0.0), reduced(basis, aux, o, 0.0, false, &with_k);
    REQUIRE(whole.fit_info().method == bite::FitInfo::Method::Cholesky);
    const std::vector<Matrix> D{sym.average(make_scf(s.m, o).run().wfn.D[0], 0)};
    const JK w = averaged(whole, sym, D, true), r = averaged(reduced, sym, D, true);
    MESSAGE("J " << deviation(r.J, w.J) << ", K " << deviation(r.K, w.K));
    dj = std::max(dj, deviation(r.J, w.J)), dk = std::max(dk, deviation(r.K, w.K));
  }
  CHECK(dj <= 1e-11);
  CHECK(dk <= 1e-11);
}

TEST_CASE("symmetry: the rounding asymmetry of a symmetric step does not make the whole builders") {
  const Sys s = prepared(ethylene(), 146);
  for (const Method& x : {Method{"hf", JKMethod::RI}, Method{"pbe", JKMethod::RI}, Method{"b3lyp", JKMethod::COSX}}) {
    SCF scf = make_scf(s.m, options_for({x.name, x.jk, SecondOrder::Off}));
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    FockModel& model = response_model(scf, r);
    const SymmetryGroup g(s.ops, scf.molecule());
    const BasisSymmetry sym(g, scf.basis());
    model.set_symmetry(std::make_shared<const BasisSymmetry>(sym), std::make_shared<const SymmetryGroup>(g));
    model.symmetric_response = true;
    const std::vector<Matrix> D{sym.average(r.wfn.D[0], 0)};
    Matrix step(D[0].rows, D[0].cols);
    la::axpy(step, 1e-6, D[0]);
    step(0, 3) += 1e-9, step(3, 0) += 1e-9;  // 1e-3 of the step
    std::vector<Matrix> a, b;
    model.response(D, {step}, a, false);
    model.response(D, {sym.average(step, 0)}, b, false);
    model.symmetric_response = false;
    INFO(std::string(x.name));
    CHECK(sym.asymmetry(step, 0) > 1e-10);
    CHECK(difference(a[0], b[0]) <= 1e-16);
    CHECK_FALSE(model.made_full_objects());
    model.set_symmetry(nullptr);
  }
}

TEST_CASE("slow-symmetry: energies with the RI builders of the unique shells in def2-TZVP") {
  // with the eigenvectors of the metric these were off by up to 3e-9 (CCl4) and 1e-8 Eh, depending on the orientation
  const double a = 1.767 / std::sqrt(3.0), c = 1.915, d = 3.056;
  const Molecule ccl4 = make_mol({{6, {0, 0, 0}}, {17, {a, a, a}}, {17, {a, -a, -a}}, {17, {-a, a, -a}}, {17, {-a, -a, a}}});
  Atoms cr{{24, {0, 0, 0}}};
  for (int i = 0; i < 3; ++i)
    for (double t : {-1.0, 1.0})
      for (const auto& [Z, r] : {std::pair<int, double>{6, c}, {8, d}}) {
        std::array<double, 3> x{};
        x[i] = t * r;
        cr.push_back({Z, x});
      }
  for (const auto& [name, m] : {std::pair<std::string, Molecule>{"CCl4", ccl4}, {"Cr(CO)6", make_mol(cr)}})
    for (unsigned seed : {160, 161, 162, 163}) {
      const Sys s = prepared(m, seed);
      double E[2];
      for (int whole : {0, 1}) {
        const WholeRi sw(whole);
        SCF scf = make_scf(s.m, options_for(kHfRi), "def2-tzvp");
        scf.set_symmetry(s.ops);
        E[whole] = scf.run().energy;
      }
      INFO(name);
      CHECK(std::abs(E[0] - E[1]) <= 1e-9);
      MESSAGE(name << ": reduced - whole " << E[0] - E[1]);
    }
}

TEST_CASE("symmetry: HF with the RI builders of the unique shells against the run without symmetry") {
  for (const auto& [name, s] : {std::pair<std::string, Sys>{"C2H4", prepared(ethylene(), 145)},
                               {"benzene", prepared(benzene(), 146)}}) {
    INFO(name);
    const RiRun a = ri_run(s, options_for(kHfRi), false, true);
    CHECK(a.reduced);
    CHECK_FALSE(a.full);  // no whole builder in an ordinary symmetric run
    SCF plain = make_scf(s.m, options_for(kHfRi));
    const Result p = plain.run();
    const double de = std::abs(a.r.energy - p.energy), dg = difference(a.g, plain.gradient(p));
    CHECK(de <= 1e-9);
    CHECK(dg <= 1e-7);
    // the tensor's bytes follow the columns
    SCF scf = make_scf(s.m, options_for(kHfRi));
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    FockModel& model = response_model(scf, r);
    const auto* red = static_cast<const RIBuilder*>(model.jk(true));
    const std::size_t red_bytes = red->tensor_bytes(), nu = red->columns();
    const auto* whole = static_cast<const RIBuilder*>(model.jk());
    const double ratio = double(red_bytes) / double(whole->tensor_bytes()), aux = double(nu) / double(whole->columns());
    CHECK(std::abs(ratio - aux) <= 0.01 * aux);
    MESSAGE(name << ": dE " << de << ", dg " << dg << ", tensor " << ratio << " of the whole, naux_U/naux " << aux);
  }
}

TEST_CASE("symmetry: second order, SOSCF, PCM, fields and warm starts with the RI builders of the unique shells") {
  const Sys s = prepared(ethylene(), 147);
  Options o = options_for(kHfRi);
  o.second_order = SecondOrder::On;
  against_whole("second order", s, o);
  o.second_order = SecondOrder::Off, o.soscf = true;
  against_whole("SOSCF", s, o);
  o.soscf = false, o.stability_check = true;
  against_whole("stability check", s, o);
  o = options_for({"pbe", JKMethod::RI});
  o.solvent.name = "water";
  against_whole("PCM", s, o);
  // a field normal to the plane leaves a subgroup (C2v)
  const auto& a = s.m.atoms;
  std::array<double, 3> e1, e2, f;
  for (int k = 0; k < 3; ++k) e1[k] = a[0].position[k] - a[1].position[k], e2[k] = a[2].position[k] - a[0].position[k];
  for (int k = 0; k < 3; ++k) f[k] = e1[(k + 1) % 3] * e2[(k + 2) % 3] - e1[(k + 2) % 3] * e2[(k + 1) % 3];
  const double len = std::hypot(f[0], f[1], f[2]);
  for (double& x : f) x *= 0.002 / len;
  against_whole("field", s, options_for(kHfRi), false,
                [&](SCF& x) { x.add_perturbation(electric_field(x, f), 1.0); });
  against_whole("warm start", s, options_for(kHfRi), false, [](SCF& x) { x.run(); });
  // a plain run followed by a symmetric one on the same object: the whole builder is there already
  against_whole("plain then symmetric", s, options_for(kHfRi), false, [&](SCF& x) {
    x.set_symmetry({});
    x.run();
    x.set_symmetry(s.ops);
  });
  // a symmetry dropped on the way (the C atom: a partly filled level)
  const Sys c = prepared(make_mol({{6, {0, 0, 0}}}, 0, 3), 148);
  Options u = options_for(kHfRi, true);
  const RiRun x = ri_run(c, u, false), y = ri_run(c, u, true);
  CHECK(x.r.symmetry_broken == y.r.symmetry_broken);
  CHECK(std::abs(x.r.energy - y.r.energy) <= 1e-9);
  CHECK(std::abs(x.r.iterations - y.r.iterations) <= 1);
}

TEST_CASE("symmetry: RI builders of the unique shells and memory_mb") {
  const Sys s = prepared(ethylene(), 149);
  const Result p = ri_run(s, options_for(kHfRi), true).r;
  for (double mb : {1.0, 12.0}) {
    Options o = options_for(kHfRi);
    o.memory_mb = mb;
    const RiRun a = ri_run(s, o, false);
    CHECK(std::abs(a.r.energy - p.energy) <= 1e-9);
    MESSAGE("memory_mb " << mb << ": reduced " << a.reduced << ", dE " << a.r.energy - p.energy);
    if (mb == 1.0) CHECK_FALSE(a.reduced);  // B of the unique shells does not fit: the whole builder
  }
  // both kinds do not fit the J/K share together: one is freed for the other, a full build follows
  Options o = options_for(kHfRi);
  SCF scf = make_scf(s.m, o);
  const std::size_t all = RIBuilder::in_core_bytes(scf.basis(), load_basis(s.m, "def2-universal-jkfit"), o, 0.0);
  o.memory_mb = 1.1 * double(all) / 0.75 / 1048576.0;
  SCF tight = make_scf(s.m, o);
  tight.set_symmetry(s.ops);
  const Result r = tight.run();
  FockModel& model = response_model(tight, r);
  const SymmetryGroup g(s.ops, tight.molecule());
  model.set_symmetry(std::make_shared<const BasisSymmetry>(g, tight.basis()), std::make_shared<const SymmetryGroup>(g));
  std::vector<Matrix> F1, F2, F3;
  const std::vector<Matrix> D{r.wfn.D[0]};
  const double E1 = model.build(D, false, F1, nullptr, false);
  model.jk();  // the whole builder: the reduced one goes
  const double E2 = model.build(D, false, F2, nullptr, false);
  model.set_symmetry(nullptr);
  CHECK(std::abs(E1 - E2) <= 1e-10);
  CHECK(difference(F1[0], F2[0]) <= 1e-9);
  // with room for both: HF keeps the reduced builder, with a functional the XC object has the rest of memory_mb
  for (const char* method : {"hf", "pbe", "b3lyp"}) {
    SCF x = make_scf(s.m, options_for({method, JKMethod::RI}));
    x.set_symmetry(s.ops);
    FockModel& m = response_model(x, x.run());
    INFO(std::string(method));
    m.jk(true);
    CHECK(m.reduced_jk_bytes() > 0);
    m.jk();
    CHECK((m.reduced_jk_bytes() > 0) == (std::string(method) == "hf"));
  }
  // COSX: one J tensor
  SCF c = make_scf(s.m, options_for({"hf", JKMethod::COSX}));
  c.set_symmetry(s.ops);
  FockModel& m = response_model(c, c.run());
  const JKBuilder* j = static_cast<CosxBuilder*>(m.jk())->j_builder();
  CHECK_FALSE(static_cast<const RIBuilder*>(j)->reduced());
  CHECK(static_cast<CosxBuilder*>(m.jk(true))->j_builder() == j);
}

TEST_CASE("symmetry: build_response of the RI builder of the unique shells") {
  const Sys s = prepared(ethylene(), 150);
  SCF scf = make_scf(s.m, options_for(kHfRi));
  scf.set_symmetry(s.ops);
  const Result r = scf.run();
  const bite::Basis aux = load_basis(scf.molecule(), "def2-universal-jkfit");
  const SymmetryGroup g(s.ops, scf.molecule());
  const BasisSymmetry sym(g, scf.basis());
  const RISymmetry with_k{std::make_shared<const BasisSymmetry>(g, aux), true};
  Options o;
  RIBuilder whole(scf.basis(), aux, o, 0.0), red(scf.basis(), aux, o, 0.0, false, &with_k);
  // an invariant dD = Co Y^T + Y Co^T: Y = (I - ...) from an averaged random Fock-like matrix
  const std::size_t n = r.wfn.nbf, no = r.wfn.nalpha;
  Matrix Co(n, no), X(n, n);
  for (std::size_t m = 0; m < n; ++m)
    for (std::size_t i = 0; i < no; ++i) Co(m, i) = r.wfn.C[0](m, i);
  for (std::size_t m = 0; m < n; ++m)
    for (std::size_t k = 0; k <= m; ++k) X(m, k) = X(k, m) = 0.01 * std::sin(1.0 + m * 7 + k);
  const Matrix Y = la::gemm(sym.average(X, 0), false, Co, false);
  Matrix dD = la::gemm(Co, false, Y, true);
  la::axpy(dD, 1.0, la::gemm(Y, false, Co, true));
  CHECK(sym.asymmetry(dD, 0) <= 1e-10);
  std::vector<Matrix> Ja, Ka, Jb, Kb;
  for (int twice = 0; twice < 2; ++twice) {  // the second call uses the stored B Co
    red.build_response({Co}, {Y}, {dD}, &Ja, &Ka);
    whole.build_response({Co}, {Y}, {dD}, &Jb, &Kb);
    const double dj = difference(sym.average(Ja[0], 0), sym.average(Jb[0], 0)),
                 dk = difference(sym.average(Ka[0], 0), sym.average(Kb[0], 0));
    CHECK(dj <= 1e-9);
    CHECK(dk <= 1e-9);
    MESSAGE("build_response: J " << dj << ", K " << dk);
  }
}

namespace {
Molecule butane() {  // all-anti, C2h
  Atoms at{{6, {0.420, 0.637, 0}}, {6, {-0.420, -0.637, 0}}, {6, {-0.420, 1.906, 0}}, {6, {0.420, -1.906, 0}}};
  for (double z : {0.877, -0.877}) at.push_back({1, {1.069, 0.633, z}}), at.push_back({1, {-1.069, -0.633, z}});
  at.push_back({1, {0.198, 2.804, 0}}), at.push_back({1, {-0.198, -2.804, 0}});
  for (double z : {0.882, -0.882}) at.push_back({1, {-1.067, 1.944, z}}), at.push_back({1, {1.067, -1.944, z}});
  return make_mol(at);
}
Molecule feco5() {  // D3h
  Atoms at{{26, {0, 0, 0}}, {6, {0, 0, 1.81}}, {8, {0, 0, 2.96}}, {6, {0, 0, -1.81}}, {8, {0, 0, -2.96}}};
  for (double a : {0.0, 120.0, 240.0}) at.push_back({6, cyl(1.83, a, 0)}), at.push_back({8, cyl(2.97, a, 0)});
  return make_mol(at);
}
/// J of the whole RI builder that is not in core: from one shell pair per orbit (averaged) against all pairs
void pair_orbit_j_against_whole(const std::string& label, const Sys& s, bool proper_only = false) {
  Sys sub = s;
  if (proper_only)  // NH3: C3 alone
    std::erase_if(sub.ops, [](const SymmetryOperation& op) {
      const auto& W = op.W;
      return W[0] * (W[4] * W[8] - W[5] * W[7]) - W[1] * (W[3] * W[8] - W[5] * W[6]) + W[2] * (W[3] * W[7] - W[4] * W[6]) < 0;
    });
  const bite::Basis basis = load_basis(s.m, "def2-svp"), aux = load_basis(s.m, "def2-universal-jkfit");
  const SymmetryGroup g(sub.ops, s.m);
  const auto sym = std::make_shared<const BasisSymmetry>(g, basis);
  Options o;
  o.memory_mb = 0.1, o.verbosity = 0;  // water: 1 MB holds B
  const std::vector<Matrix> D = invariant_densities(sub, *sym);
  for (const std::size_t nd : {1u, 2u}) {
    const std::vector<Matrix> Ds(D.begin(), D.begin() + nd);
    RIBuilder ri(basis, aux, o, 0.0);
    REQUIRE_FALSE(ri.in_core());
    std::vector<Matrix> J, Js, again;
    ri.build(Ds, &J, nullptr);
    CHECK_FALSE(ri.set_invariant_density(true));  // no group given yet
    ri.set_symmetry(sym, std::make_shared<const BasisSymmetry>(g, aux));
    REQUIRE(ri.set_invariant_density(true));
    ri.build(Ds, &Js, nullptr);
    ri.set_invariant_density(false);
    ri.build(Ds, &again, nullptr);
    double dj = 0, skeleton = 0;
    for (std::size_t i = 0; i < nd; ++i) {
      CHECK(again[i].a == J[i].a);
      skeleton = std::max(skeleton, difference(Js[i], J[i]));
      dj = std::max(dj, difference(sym->average(Js[i], 0), J[i]));
    }
    INFO(label);
    CHECK(dj <= 1e-10);
    CHECK(skeleton > 1e-6);  // it was the other path
    MESSAGE(label << ": order " << g.order() << ", densities " << nd << ", J " << dj);
  }
}

struct DirectJ {  // FockModel::direct_ri_j for a scope
  explicit DirectJ(bool on) { FockModel::direct_ri_j = on; }
  ~DirectJ() { FockModel::direct_ri_j = true; }
};
/// the run with J from one shell pair per orbit against the same run with that path off; nothing in core
// mb > 1: the larger molecules, where K at 1 MB takes hours; their reduced tensor would fit, so it is switched off
void pair_orbits_against_off(const std::string& label, const Sys& s, Options o, bool gradient = false, double mb = 1) {
  o.memory_mb = mb;
  auto run = [&](bool on) {
    const DirectJ sw(on);
    const WholeRi whole(mb > 1);
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    RiRun x;
    x.r = scf.run();
    CHECK(x.r.converged);
    FockModel& model = response_model(scf, x.r);
    JKBuilder* b = model.jk(true);
    if (const auto* cx = dynamic_cast<const CosxBuilder*>(b)) b = cx->j_builder();
    auto* ri = static_cast<RIBuilder*>(b);
    CHECK_FALSE(ri->reduced());
    CHECK_FALSE(ri->in_core());
    CHECK(ri->set_invariant_density(true) == on);  // the run gave the builder its group
    ri->set_invariant_density(false);
    if (gradient) x.g = scf.gradient(x.r);
    return x;
  };
  INFO(label);
  const RiRun a = run(true), b = run(false);
  CHECK(a.r.symmetry_order == static_cast<int>(s.ops.size()));
  CHECK(a.r.symmetry_order == b.r.symmetry_order);
  const double de = std::abs(a.r.energy - b.r.energy);
  CHECK(de <= 1e-9);
  CHECK(std::abs(a.r.iterations - b.r.iterations) <= 1);
  double dg = 0;
  if (gradient) {
    dg = difference(a.g, b.g);
    CHECK(dg <= 1e-7);
  }
  MESSAGE(label << ": order " << a.r.symmetry_order << ", dE " << de << ", dg " << dg << ", iterations " << a.r.iterations
                << "/" << b.r.iterations);
}
void direct_j_methods(const std::string& name, const Sys& s, bool gradient, double mb = 1) {
  for (const SecondOrder so : {SecondOrder::On, SecondOrder::Off}) {
    const std::string how = so == SecondOrder::On ? " second order" : " DIIS";
    pair_orbits_against_off(name + " HF" + how, s, options_for({"hf", JKMethod::RI, so}), gradient, mb);
    pair_orbits_against_off(name + " PBE" + how, s, options_for({"pbe", JKMethod::RI, so}), gradient, mb);
    pair_orbits_against_off(name + " B3LYP" + how, s, options_for({"b3lyp", JKMethod::RI, so}), false, mb);
    pair_orbits_against_off(name + " B3LYP COSX" + how, s, options_for({"b3lyp", JKMethod::COSX, so}), false, mb);
  }
}
}  // namespace

TEST_CASE("symmetry: J not in core from the unique shell pairs equals J from all") {
  pair_orbit_j_against_whole("H2O", prepared(testing_dusk::water(), 160));
  pair_orbit_j_against_whole("NH3", prepared(nh3(), 161));
  pair_orbit_j_against_whole("NH3 C3", prepared(nh3(), 162), true);
}

TEST_CASE("slow-symmetry: J not in core from the unique shell pairs, more molecules") {
  pair_orbit_j_against_whole("C2H4", prepared(ethylene(), 163));
  pair_orbit_j_against_whole("butane", prepared(butane(), 164));
  pair_orbit_j_against_whole("benzene", prepared(benzene(), 165));
  pair_orbit_j_against_whole("PtCl4 2-", prepared(ptcl4(), 166));
  pair_orbit_j_against_whole("Fe(CO)5", prepared(feco5(), 167));
}

TEST_CASE("symmetry: SCF with J from the unique shell pairs against all pairs") {
  const Sys s = prepared(ethylene(), 170);
  direct_j_methods("C2H4", s, true);
  pair_orbits_against_off("C2H4+ UHF", cation_of(s), options_for(kHfRi, true), true);
  pair_orbits_against_off("C2H4+ UHF second order", cation_of(s), options_for({"hf", JKMethod::RI, SecondOrder::On}, true));
  pair_orbits_against_off("C2H4 wB97X-V", s, options_for({"wb97x-v", JKMethod::RI}), true);
  Options o = options_for({"b3lyp", JKMethod::COSX});
  o.cosx_overlap_fit = false;  // the COSX gradient needs it off
  pair_orbits_against_off("C2H4 B3LYP COSX without the fit", s, o, true);
}

TEST_CASE("slow-symmetry: SCF with J from the unique shell pairs, more molecules") {
  direct_j_methods("butane", prepared(butane(), 171), false, 12);
  direct_j_methods("benzene", prepared(benzene(), 172), false, 12);
  pair_orbits_against_off("butane PBE gradient", prepared(butane(), 171), options_for({"pbe", JKMethod::RI}), true, 12);
  pair_orbits_against_off("PtCl4 2- HF", prepared(ptcl4(), 173), options_for(kHfRi), true, 12);
  pair_orbits_against_off("PtCl4 2- B3LYP COSX", prepared(ptcl4(), 173), options_for({"b3lyp", JKMethod::COSX}), false, 12);
  pair_orbits_against_off("Fe(CO)5 PBE", prepared(feco5(), 174), options_for({"pbe", JKMethod::RI}), true, 12);
  pair_orbits_against_off("Fe(CO)5 B3LYP", prepared(feco5(), 174), options_for({"b3lyp", JKMethod::RI}), false, 12);
}

// ---- exact J/K from the unique shell quartets (docs/symmetry.md, "Exact J and K from the unique shell quartets")
namespace {
struct WholeExact {  // FockModel::reduced_exact off for a scope
  explicit WholeExact(bool off) { FockModel::reduced_exact = !off; }
  ~WholeExact() { FockModel::reduced_exact = true; }
};
/// a builder of the unique quartets refuses non-symmetric densities (not for the host callback)
bool from_unique_quartets(JKBuilder& b, std::size_t n) {
  std::vector<Matrix> J, K;
  try {
    b.build_nonsymmetric({Matrix(n, n)}, &J, &K);
  } catch (const std::logic_error&) {
    return true;
  }
  return false;
}
Molecule co2() { return make_mol({{6, {0, 0, 0}}, {8, {0, 0, 1.16}}, {8, {0, 0, -1.16}}}); }
Molecule n2() { return make_mol({{7, {0, 0, 0.55}}, {7, {0, 0, -0.55}}}); }

/// reduced against whole builder, both averaged, stored and integral-direct, for invariant densities
void exact_builders(const std::string& label, const Sys& s) {
  INFO(label);
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const SymmetryGroup g(s.ops, s.m);
  const auto sym = std::make_shared<const BasisSymmetry>(g, basis);
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  auto random = [&] {
    Matrix X(basis.nbf(), basis.nbf());
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = u(gen);
    return sym->average(X, 0);
  };
  const std::vector<std::vector<Matrix>> densities{{random()}, {random(), random()}};
  for (double omega : {0.0, -0.3}) {
    Options o;
    StoredJK whole(basis, o, omega), red(basis, o, omega, sym);
    const auto direct = make_direct_jk(basis, o, omega), direct_red = make_direct_jk(basis, o, omega, sym);
    const double ratio = double(red.bytes()) / double(whole.bytes());
    CHECK(red.bytes() == stored_jk_bytes(basis, o, omega, sym.get()));
    CHECK(ratio < 0.8);
    CHECK(from_unique_quartets(red, basis.nbf()));
    CHECK(from_unique_quartets(*direct_red, basis.nbf()));
    CHECK_FALSE(from_unique_quartets(whole, basis.nbf()));
    for (const auto& D : densities) {
      const JK ws = averaged(whole, *sym, D, true), rs = averaged(red, *sym, D, true);
      const JK wd = averaged(*direct, *sym, D, true), rd = averaged(*direct_red, *sym, D, true);
      const double js = deviation(rs.J, ws.J), ks = deviation(rs.K, ws.K), jd = deviation(rd.J, wd.J),
                   kd = deviation(rd.K, wd.K);
      CHECK(js <= 1e-10);
      CHECK(ks <= 1e-10);
      CHECK(jd <= 1e-10);
      CHECK(kd <= 1e-10);
      MESSAGE(label << " order " << g.order() << " omega " << omega << " spins " << D.size() << ": bytes " << ratio
                    << ", stored J " << js << " K " << ks << ", direct J " << jd << " K " << kd);
    }
  }
}

struct ExactRun {
  Result r;
  Matrix g;
  bool reduced = false, full = false;
};
ExactRun exact_run(const Sys& s, const Options& o, bool whole, bool gradient = false) {
  const WholeExact sw(whole);
  SCF scf = make_scf(s.m, o);
  scf.set_symmetry(s.ops);
  ExactRun x;
  x.r = scf.run();
  CHECK(x.r.converged);
  FockModel& model = response_model(scf, x.r);
  x.full = model.made_full_objects();
  if (gradient) x.g = scf.gradient(x.r);
  if (x.r.symmetry_order > 1) {
    JKBuilder* b = model.jk(true);
    if (const auto* cx = dynamic_cast<const CosxBuilder*>(b)) b = cx->j_builder();
    x.reduced = from_unique_quartets(*b, x.r.wfn.nbf);
    if (JKBuilder* sr = model.jk_short(true); sr && !dynamic_cast<const CosxBuilder*>(sr))
      CHECK(from_unique_quartets(*sr, x.r.wfn.nbf) == x.reduced);
  }
  return x;
}
void exact_against_whole(const std::string& label, const Sys& s, const Options& o, bool gradient = false) {
  INFO(label);
  const ExactRun a = exact_run(s, o, false, gradient), b = exact_run(s, o, true, gradient);
  CHECK(a.reduced);
  CHECK_FALSE(b.reduced);
  CHECK(a.r.symmetry_order > 1);
  CHECK(a.r.symmetry_order == b.r.symmetry_order);
  const double de = std::abs(a.r.energy - b.r.energy);
  CHECK(de <= 1e-9);
  CHECK(std::abs(a.r.iterations - b.r.iterations) <= 1);
  double dg = 0;
  if (gradient) {
    dg = difference(a.g, b.g);
    CHECK(dg <= 1e-7);
  }
  MESSAGE(label << ": order " << a.r.symmetry_order << ", dE " << de << ", dg " << dg << ", iterations " << a.r.iterations
                << "/" << b.r.iterations << ", whole tensor " << a.full);
}
void exact_hf_against_plain(const std::string& label, const Sys& s) {
  for (const JKMethod jk : {JKMethod::Direct, JKMethod::Stored}) {
    const std::string name = label + (jk == JKMethod::Direct ? " HF direct" : " HF stored");
    INFO(name);
    const Options o = options_for({"hf", jk});
    exact_against_whole(name, s, o, true);
    const ExactRun a = exact_run(s, o, false);
    const Result p = make_scf(s.m, o).run();
    CHECK(std::abs(a.r.energy - p.energy) <= 1e-9);
    CHECK_FALSE(a.full);  // a symmetric HF run does not make the whole stored builder
    MESSAGE(name << ": against no symmetry " << a.r.energy - p.energy);
  }
}
void exact_methods(const std::string& name, const Sys& s, bool open_shell = true) {
  exact_hf_against_plain(name, s);
  exact_against_whole(name + " PBE direct", s, options_for({"pbe", JKMethod::Direct}), true);
  exact_against_whole(name + " B3LYP", s, options_for({"b3lyp", JKMethod::Stored}), true);
  exact_against_whole(name + " wB97X-V", s, options_for({"wb97x-v", JKMethod::Stored}), true);
  exact_against_whole(name + " wB97X-V direct", s, options_for({"wb97x-v", JKMethod::Direct}));
  // not benzene+: its degenerate level drops the symmetry, and the run is then not one of these builders
  if (open_shell) exact_against_whole(name + "+ UHF", cation_of(s), options_for({"hf", JKMethod::Stored}, true), true);
  for (const SecondOrder so : {SecondOrder::On, SecondOrder::Auto}) {
    const std::string how = so == SecondOrder::On ? " second order" : " auto";
    exact_against_whole(name + " HF" + how, s, options_for({"hf", JKMethod::Stored, so}));
    exact_against_whole(name + " B3LYP direct" + how, s, options_for({"b3lyp", JKMethod::Direct, so}));
  }
  Options o = options_for({"b3lyp", JKMethod::COSX});
  {  // COSX without an auxiliary basis: its J from the unique quartets
    double E[2];
    int it[2];
    for (int whole : {0, 1}) {
      const WholeExact sw(whole);
      SCF scf(s.m, load_basis(s.m, "def2-svp"), o);
      scf.set_symmetry(s.ops);
      const Result r = scf.run();
      E[whole] = r.energy, it[whole] = r.iterations;
      auto* cx = static_cast<CosxBuilder*>(response_model(scf, r).jk(true));
      CHECK(from_unique_quartets(*cx->j_builder(), r.wfn.nbf) == !whole);
    }
    INFO(name);
    CHECK(std::abs(E[0] - E[1]) <= 1e-9);
    CHECK(std::abs(it[0] - it[1]) <= 1);
    MESSAGE(name << " COSX without an auxiliary basis: reduced - whole " << E[0] - E[1]);
  }
}
}  // namespace

TEST_CASE("symmetry: exact J and K from the unique shell quartets, builders") {
  exact_builders("H2O", prepared(testing_dusk::water(), 180));
  Sys n = prepared(nh3(), 181);
  exact_builders("NH3", n);
  std::erase_if(n.ops, [](const SymmetryOperation& g) {
    const auto& W = g.W;
    return W[0] * (W[4] * W[8] - W[5] * W[7]) - W[1] * (W[3] * W[8] - W[5] * W[6]) + W[2] * (W[3] * W[7] - W[4] * W[6]) < 0;
  });
  REQUIRE(n.ops.size() == 3);
  exact_builders("NH3 C3", n);
  exact_builders("C2H4", prepared(ethylene(), 182));
  exact_builders("CO2", prepared(co2(), 183));
  exact_builders("N2", prepared(n2(), 184));
}

TEST_CASE("slow-symmetry: exact J and K from the unique shell quartets, more builders") {
  exact_builders("benzene", prepared(benzene(), 185));
  exact_builders("CH4", prepared(ch4(), 186));
  exact_builders("SF6", prepared(octahedron(), 187));
  exact_builders("PtCl4 2-", prepared(ptcl4(), 188));
}

TEST_CASE("symmetry: SCF with the exact builders of the unique shell quartets") {
  exact_methods("C2H4", prepared(ethylene(), 189));
  exact_hf_against_plain("H2O", prepared(testing_dusk::water(), 190));
  exact_hf_against_plain("CO2", prepared(co2(), 191));
  exact_hf_against_plain("N2", prepared(n2(), 192));
}

TEST_CASE("slow-symmetry: SCF with the exact builders of the unique shell quartets, more molecules") {
  exact_methods("NH3", prepared(nh3(), 193));
  exact_methods("benzene", prepared(benzene(), 194), false);
  exact_hf_against_plain("CH4", prepared(ch4(), 195));
  exact_hf_against_plain("SF6", prepared(octahedron(), 196));
  exact_hf_against_plain("PtCl4 2-", prepared(ptcl4(), 197));
}

TEST_CASE("slow-symmetry: exact builders with a diffuse basis far from the origin (rounding asymmetry of D)") {
  // a density that is invariant to 1e-11 only gave -2e-8 Eh here before FockModel::build averaged it for the skeletons
  Molecule far = benzene();
  for (auto& a : far.atoms)
    for (double& x : a.position) x += 567.0;
  const Sys s = prepared(far, 199);
  const Options o = options_for({"hf", JKMethod::Direct});
  double e[2];
  for (int sym = 0; sym < 2; ++sym) {
    SCF scf = make_scf(s.m, o, "def2-svpd");
    if (sym) scf.set_symmetry(s.ops);
    const Result r = scf.run();
    CHECK(r.converged);
    CHECK(r.symmetry_order == (sym ? 24 : 1));
    e[sym] = r.energy;
  }
  MESSAGE("benzene def2-SVPD at 300 A: with - without symmetry " << e[1] - e[0]);
  CHECK(std::abs(e[1] - e[0]) <= 1e-9);
}

TEST_CASE("symmetry: exact builders of the unique shell quartets and memory_mb") {
  const Sys s = prepared(ethylene(), 198);
  const Options base = options_for({"hf", JKMethod::Auto});
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const SymmetryGroup g0(s.ops, s.m);
  const BasisSymmetry sym0(g0, basis);
  const double whole = double(stored_jk_bytes(basis, base)), reduced = double(stored_jk_bytes(basis, base, 0.0, &sym0));
  REQUIRE(reduced < 0.8 * whole);
  MESSAGE("stored bytes: reduced " << reduced << ", whole " << whole);
  const Result p = exact_run(s, base, false).r;
  // reduced stored fits and the whole one does not (on disk, or integral-direct with spill Never); both fit but not together
  struct Case {
    double mb;
    Spill spill;
  };
  for (const Case c : {Case{0.5 * (reduced + whole) / 1048576.0, Spill::Auto},
                       Case{0.5 * (reduced + whole) / 1048576.0, Spill::Never},
                       Case{1.1 * whole / 0.75 / 1048576.0, Spill::Auto}}) {
    INFO(c.mb);
    Options o = base;
    o.memory_mb = c.mb, o.spill = c.spill, o.verbosity = 0;
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    const Result r = scf.run();
    CHECK(std::abs(r.energy - p.energy) <= 1e-9);
    FockModel& model = response_model(scf, r);
    CHECK_FALSE(model.made_full_objects());
    CHECK(model.reduced_jk_bytes() == doctest::Approx(reduced));
    const SymmetryGroup g(s.ops, scf.molecule());
    model.set_symmetry(std::make_shared<const BasisSymmetry>(g, scf.basis()), std::make_shared<const SymmetryGroup>(g));
    const std::vector<Matrix> D{r.wfn.D[0]};
    Matrix X(r.wfn.nbf, r.wfn.nbf);
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j <= i; ++j) X(i, j) = X(j, i) = 0.01 * std::sin(1.0 + i * 7 + j);
    std::vector<Matrix> F1, F2, dF, dFw;
    const double E1 = model.build(D, false, F1, nullptr, false);
    model.response(D, {X}, dF);  // the whole builder: X is not invariant
    CHECK(model.made_full_objects() == (c.spill == Spill::Auto));
    const double E2 = model.build(D, false, F2, nullptr, false);
    model.response(D, {X}, dFw);
    model.set_symmetry(nullptr);
    CHECK(std::abs(E1 - E2) <= 1e-10);
    CHECK(difference(F1[0], F2[0]) <= 1e-9);
    CHECK(difference(dF[0], dFw[0]) <= 1e-10);
    StoredJK ref(scf.basis(), base);
    std::vector<Matrix> J, K;
    ref.build({X}, &J, &K);
    Matrix want = J[0];
    la::axpy(want, 1.0, J[0]);
    la::axpy(want, -1.0, K[0]);
    CHECK(difference(dF[0], want) <= 1e-9);
    MESSAGE("memory_mb " << c.mb << ": dE " << r.energy - p.energy << ", rebuilt " << E2 - E1 << ", response " << difference(dF[0], want));
  }
}

TEST_CASE("symmetry: range-separated hybrid when only one of the two reduced stored tensors fits") {
  // the two operators must take the same kind of builder: one kind frees the other's (was a use after free)
  const Sys s = prepared(testing_dusk::water(), 197);
  Options base = options_for({"wb97x", JKMethod::Stored});
  base.verbosity = 0;
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const SymmetryGroup g0(s.ops, s.m);
  const BasisSymmetry sym0(g0, basis);
  const double r0 = double(stored_jk_bytes(basis, base, 0.0, &sym0)) / 1048576.0;
  const Result p = exact_run(s, base, false).r;
  for (int k = 0; k < 10; ++k) {
    Options o = base;
    o.memory_mb = r0 * (0.98 + 0.0025 * k);
    INFO(o.memory_mb);
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    CHECK(std::abs(scf.run().energy - p.energy) <= 1e-9);
  }
}

TEST_CASE("symmetry: no exact builder of the unique quartets with eri_file, spill or a host callback") {
  const Sys s = prepared(testing_dusk::water(), 199);
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const std::filesystem::path file = std::filesystem::temp_directory_path() / "dusk_test_symmetry_199.eri";
  Options eri = options_for({"hf", JKMethod::Stored}), spill = eri;
  eri.eri_file = file.string();
  spill.memory_mb = 0.01, spill.verbosity = 0, spill.spill = Spill::Always;  // Auto decides by timing
  for (const Options& o : {eri, spill}) {
    double E[2];
    for (int whole : {0, 1}) {
      const WholeExact sw(whole);
      SCF scf = make_scf(s.m, o);
      scf.set_symmetry(s.ops);
      const Result r = scf.run();
      E[whole] = r.energy;
      FockModel& model = response_model(scf, r);
      JKBuilder* red = model.jk(true);
      CHECK(red == model.jk());
      CHECK_FALSE(from_unique_quartets(*red, r.wfn.nbf));
    }
    CHECK(E[0] == E[1]);
  }
  std::filesystem::remove(file);
  const Options o = options_for({"hf", JKMethod::Direct});
  StoredJK host(basis, o);
  SCF scf = make_scf(s.m, o);
  scf.set_jk_builder([&](const Matrix* D, int nd, Matrix* J, Matrix* K) {
    std::vector<Matrix> j, k;
    host.build(std::vector<Matrix>(D, D + nd), &j, K ? &k : nullptr);
    for (int i = 0; i < nd; ++i) {
      J[i] = j[i];
      if (K) K[i] = k[i];
    }
  });
  scf.set_symmetry(s.ops);
  const Result r = scf.run();
  CHECK(r.symmetry_order == 1);
  FockModel& model = response_model(scf, r);
  CHECK(model.jk(true) == model.jk());
}

// ---- the symmetry together with the solvers and builders of pull requests 49, 50, 55 and 56 ---------------------------

namespace {
struct Combined {
  Result r;
  int qn = 0;                ///< quasi-Newton iterations
  std::size_t store = 0;     ///< bytes of COSX potentials the builder of the unique atoms kept
  double worst = 0;          ///< largest asymmetry of the final density
};
Combined combined(const Sys& s, const Options& o, bool symmetric = true, const std::function<void(SCF&)>& setup = {}) {
  SCF scf = make_scf(s.m, o);
  if (symmetric) scf.set_symmetry(s.ops);
  if (setup) setup(scf);
  Combined x;
  scf.set_iteration_callback([&](const IterationInfo& i) { x.qn += i.soscf; });
  x.r = scf.run();
  CHECK(x.r.converged);
  if (symmetric) {
    CHECK(x.r.symmetry_order == static_cast<int>(s.ops.size()));
    CHECK_FALSE(x.r.symmetry_broken);
    x.worst = asymmetry_of(scf, s.ops, x.r.wfn.D, o.reference == Reference::Unrestricted);
    if (o.jk == JKMethod::COSX)
      if (const auto* cx = dynamic_cast<const CosxBuilder*>(response_model(scf, x.r).jk(true))) x.store = cx->store_bytes();
  }
  return x;
}
}  // namespace

// The model Hessian's products are in single precision: its steps have to be put back among the invariant densities
// (Trah::model_solve), for an energy from skeleton matrices is linear in the asymmetry of the density
TEST_CASE("symmetry: quasi-Newton steps with the model Hessian keep the densities invariant") {
  const Sys e = prepared(ethylene(), 301), n = prepared(nh3(), 302), b = prepared(benzene(), 303);
  struct Case {
    const char* what;
    Sys s;
    Options o;
  };
  Options mixed = options_for(kHfRi, true);
  mixed.ri_mixed_precision = true;
  const std::vector<Case> cases = {{"C2H4 HF RI", e, options_for(kHfRi)},
                                   {"C2H4+ UHF RI", cation_of(e), options_for(kHfRi, true)},
                                   {"NH3 PBE RI", n, options_for({"pbe", JKMethod::RI})},
                                   {"NH3 HF exact", n, options_for(kHf)},
                                   {"C2H4 B3LYP COSX", e, options_for({"b3lyp", JKMethod::COSX})},
                                   {"C2H4+ UHF RI, mixed precision", cation_of(e), mixed},
                                   {"benzene HF RI", b, options_for(kHfRi)}};
  for (const Case& c : cases) {
    INFO(std::string(c.what));
    Options off = c.o, damped = c.o, on = c.o;
    off.second_order = SecondOrder::Off, damped.damping = 0.4, damped.damping_off = 1e-2, on.second_order = SecondOrder::On;
    const Combined q = combined(c.s, c.o), d = combined(c.s, off), m = combined(c.s, damped), t = combined(c.s, on);
    CHECK(q.qn > 0);
    CHECK(d.qn == 0);
    for (const Combined* x : {&q, &d, &m, &t}) CHECK(x->worst <= 1e-9);
    for (const Combined* x : {&q, &m, &t}) CHECK(std::abs(x->r.energy - d.r.energy) <= 1e-9);
    MESSAGE(std::string(c.what) << ": " << q.r.iterations << " iterations (" << q.qn << " quasi-Newton), DIIS " << d.r.iterations
                                << ", damped " << m.r.iterations << ", second order " << t.r.iterations << "; dE " << q.r.energy - d.r.energy << " "
                                << m.r.energy - d.r.energy << " " << t.r.energy - d.r.energy << ", asymmetry " << q.worst);
  }
  // a warm start whose density has lost the symmetry a little: averaged, DIIS first
  const Result r0 = combined(e, options_for(kHfRi)).r;
  for (double kick : {1e-8, 1e-5}) {
    Wavefunction w = r0.wfn;
    for (std::size_t m = 0; m < w.nbf; ++m) w.C[0](m, 0) += kick * std::sin(1.0 + double(m));
    const Combined x = combined(e, options_for(kHfRi), true, [&](SCF& scf) { scf.set_guess(w); });
    CHECK(std::abs(x.r.energy - r0.energy) <= 1e-9);
    CHECK(x.worst <= 1e-9);
  }
}

// One K of the final grid and coarse-grid differences after it (loose thresholds: Options' own), with the coarse grid's
// potentials kept, against builds from the final grid alone; the schedule's error is that of a run without a symmetry
TEST_CASE("symmetry: COSX with the K of the final grid built once and stored potentials") {
  const Sys e = prepared(ethylene(), 311);
  for (const char* method : {"hf", "b3lyp"}) {
    INFO(std::string(method));
    Options o;
    o.method = method, o.jk = JKMethod::COSX, o.verbosity = 0;
    Options fine = o, small = o;
    fine.cosx_grid_schedule = false;
    fine.convergence = Convergence::tight();
    small.memory_mb = 12;  // no room for the potentials
    const Combined a = combined(e, o), f = combined(e, fine), c = combined(e, small);
    CHECK(a.store > 0);
    CHECK(a.store > c.store);
    CHECK(std::abs(a.r.energy - f.r.energy) <= 1e-7);
    CHECK(std::abs(c.r.energy - f.r.energy) <= 1e-7);
    const Combined pa = combined(e, o, false), pf = combined(e, fine, false);
    MESSAGE(std::string(method) << ": potentials " << a.store << " / " << c.store << " bytes; dE " << a.r.energy - f.r.energy << " / "
                                << c.r.energy - f.r.energy << ", without a symmetry " << pa.r.energy - pf.r.energy << "; iterations "
                                << a.r.iterations << "/" << pa.r.iterations);
    CHECK(std::abs(a.r.iterations - pa.r.iterations) <= 2);
  }
}

// Options::ri_rsh_one_tensor: the whole tensor, averaged. The grids of the two runs differ, so the fits are compared: one
// tensor against two, with and without a symmetry
TEST_CASE("symmetry: a range-separated hybrid with one RI tensor takes the whole builder") {
  const Sys e = prepared(ethylene(), 321);
  Options two = options_for({"wb97x", JKMethod::RI}), one = two, tiny = two;
  one.ri_rsh_one_tensor = true;
  tiny.ri_rsh_one_tensor = true, tiny.memory_mb = 2, tiny.spill = Spill::Never;  // the tensor not in core, J from one shell pair per orbit
  double E[2][3];
  Matrix g[2][2];
  for (bool sym : {false, true}) {
    int k = 0;
    for (const Options& o : {two, one, tiny}) {
      SCF scf = make_scf(e.m, o);
      if (sym) scf.set_symmetry(e.ops);
      const Result r = scf.run();
      CHECK(r.converged);
      CHECK(r.symmetry_order == (sym ? 8 : 1));
      E[sym][k] = r.energy;
      if (k < 2) g[sym][k] = scf.gradient(r);
      if (sym && k == 1) {
        FockModel& model = response_model(scf, r);
        CHECK(model.jk(true) == model.jk());
        CHECK(model.jk_short(true) == nullptr);
      }
      if (k == 2) CHECK_FALSE(static_cast<const RIBuilder*>(response_model(scf, r).jk())->in_core());
      ++k;
    }
  }
  SCF switched = make_scf(e.m, two);  // the option changed between two runs of one object
  switched.run();
  switched.options().ri_rsh_one_tensor = true;
  CHECK(std::abs(switched.run().energy - E[0][1]) <= 1e-8);
  const double de = (E[1][1] - E[1][0]) - (E[0][1] - E[0][0]), dt = E[1][2] - E[1][1];
  Matrix d[2];
  for (int s : {0, 1}) d[s] = g[s][1], la::axpy(d[s], -1.0, g[s][0]);
  MESSAGE("one tensor against two: " << E[0][1] - E[0][0] << " Eh, with the symmetry " << de << " more; gradient " << difference(d[0], d[1])
                                     << "; not in core " << dt);
  CHECK(std::abs(E[0][1] - E[0][0]) > 1e-6);
  CHECK(std::abs(de) <= 1e-8);
  CHECK(std::abs(dt) <= 1e-8);
  CHECK(difference(d[0], d[1]) <= 1e-7);
  const SymmetryGroup group(e.ops, e.m);
  const bite::Basis basis = load_basis(e.m, "def2-svp"), aux = load_basis(e.m, "def2-universal-jkfit");
  const RISymmetry ri{std::make_shared<const BasisSymmetry>(group, aux), true};
  CHECK_THROWS_AS(RIBuilder(basis, aux, two, 0.0, false, &ri, 0.5, -0.3), std::invalid_argument);
}

// The average completes the skeletons, then the host's projection acts. One that commutes with the group changes nothing; one that does
// not makes the densities asymmetric: the symmetry ends and the run is the one without it
TEST_CASE("symmetry: together with set_fock_projector") {
  const Sys s = prepared(nh3(), 331);
  // the rotations alone, as a host would average them
  std::vector<SymmetryOperation> rot;
  for (const auto& g : s.ops) {
    const auto& W = g.W;
    if (W[0] * (W[4] * W[8] - W[5] * W[7]) - W[1] * (W[3] * W[8] - W[5] * W[6]) + W[2] * (W[3] * W[7] - W[4] * W[6]) > 0) rot.push_back(g);
  }
  REQUIRE(rot.size() == 3);
  const bite::Basis basis = load_basis(s.m, "def2-svp");
  const auto host = std::make_shared<const BasisSymmetry>(SymmetryGroup(rot, s.m), basis);
  const auto commuting = [&](SCF& scf) {
    scf.set_fock_projector([host](std::vector<Matrix>& F) {
      for (Matrix& f : F) f = host->average(f, 0);
    });
  };
  Options loose;
  loose.jk = JKMethod::COSX, loose.verbosity = 0;  // with the exchange of the final grid added to F in one iteration
  for (const Options& o : {options_for(kHf), options_for({"pbe", JKMethod::RI}), options_for({"hf", JKMethod::RI, SecondOrder::On}), loose}) {
    const Combined a = combined(s, o), b = combined(s, o, true, commuting);
    CHECK(std::abs(a.r.energy - b.r.energy) <= 1e-9);
    CHECK(std::abs(a.r.iterations - b.r.iterations) <= 1);
    CHECK(b.worst <= 1e-9);
  }
  // the projection alone, with COSX: the change to the final grid's exchange is projected as well, in F and in the stored matrices
  {
    SCF scf = make_scf(s.m, loose);
    commuting(scf);
    const Result r = scf.run();
    CHECK(r.converged);
    const double a = asymmetry_of(scf, rot, r.wfn.D, false);
    MESSAGE("projection alone, COSX: asymmetry of the density " << a);
    CHECK(a <= 1e-9);  // 1.6e-6 without that
  }
  // H2 stretched, from the state with one spin on each atom; the projection keeps it: average over the inversion with the spins swapped
  const Molecule raw = make_mol({{1, {0, 0, -1}}, {1, {0, 0, 1}}});
  Molecule m = raw;
  auto ops = detect_symmetry(m);
  symmetrise(m, ops);
  Options o = options_for(kHf, true);
  const bite::Basis sto = load_basis(m, "sto-3g");
  const auto swapped = [](std::vector<Matrix>& F) {
    const std::vector<Matrix> A = F;
    for (std::size_t k = 0; k < 2; ++k)
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) F[k](i, j) = 0.5 * (A[k](i, j) + A[1 - k](1 - i, 1 - j));
  };
  Options bs = o;
  bs.broken_symmetry = 5;
  SCF start(m, sto, bs);
  const Result r0 = start.run();
  REQUIRE(r0.s_squared > 0.5);
  for (bool guess : {true, false}) {
    SCF scf(m, sto, o);
    scf.set_symmetry(ops);
    scf.set_fock_projector(swapped);
    if (guess) scf.set_guess(r0.wfn);
    const Result r = scf.run();
    CHECK(r.converged);
    CHECK(r.symmetry_broken == guess);  // from the SAD guess both densities are invariant and stay so
    CHECK((r.symmetry_order == 1) == guess);
    if (guess) CHECK(std::abs(r.energy - r0.energy) <= 1e-9);
    else CHECK(r.energy > r0.energy + 1e-2);
  }
}

// An averaged density is no mix of the last step's orbitals and the density before: the J and K of a damped step must not
// be made from them (SCF::Impl::run, last_damp). The orbitals of a partly filled level are not invariant, so a skeleton K from
// them is wrong, but the average of the whole K is right: the two have to give the same energies in the first iterations.
// CH4+, whose hole in t2 the operations take from atom to atom (one in a level of a single axis, as O2+'s, does no harm)
TEST_CASE("symmetry: a damped density that was averaged is not built from the orbitals of the step") {
  const Sys s = cation_of(prepared(ch4(), 343));
  Options o = options_for(kHfRi, true);
  o.damping = 0.5, o.max_iterations = 200;
  o.guess_rank_cut = 0;  // its single-precision K differs between the two builders by 1e-7
  std::vector<double> E[2];
  bool reduced = false;
  for (bool whole : {false, true}) {
    const WholeRi sw(whole);
    SCF scf = make_scf(s.m, o);
    scf.set_symmetry(s.ops);
    scf.set_iteration_callback([&](const IterationInfo& i) { E[whole].push_back(i.energy); });
    const Result r = scf.run();
    CHECK(r.symmetry_broken);  // after three averaged iterations
    if (!whole) reduced = response_model(scf, r).reduced_jk_bytes() > 0;
  }
  CHECK(reduced);
  double worst = 0;
  for (int k = 0; k < 3; ++k) worst = std::max(worst, std::abs(E[0][k] - E[1][k]));
  MESSAGE("CH4+: energies of the first three iterations, reduced - whole builder: " << worst << " (" << E[0][0] << " " << E[0][1] << " " << E[0][2] << ")");
  CHECK(worst <= 1e-8);
}

TEST_CASE("symmetry: densities averaged in the first iterations and damping") {
  // N2+ in the 2 Pi_u state of a cold start and the C atom: partly filled degenerate levels
  for (const auto& [name, s] : {std::pair<std::string, Sys>{"C atom", prepared(make_mol({{6, {0, 0, 0}}}, 0, 3), 341)},
                               {"NO", prepared(make_mol({{7, {0, 0, 0}}, {8, {0, 0, 1.15}}}, 0, 2), 342)}}) {
    INFO(name);
    Options o = options_for(kHfRi, true);
    o.max_iterations = 200;
    double E[2];
    for (int k : {0, 1}) {
      o.damping = k ? 0.5 : 0.0, o.damping_off = 1e-3;
      SCF scf = make_scf(s.m, o);
      scf.set_symmetry(s.ops);
      double worst = 0;
      const Result r = scf.run();
      CHECK(r.converged);
      // the energy belongs to the density: a full build at the end of the run gives it again
      std::vector<Matrix> F;
      FockModel& model = response_model(scf, r);
      E[k] = model.build({r.wfn.D[0], r.wfn.D[1]}, true, F);
      worst = std::abs(E[k] - r.energy);
      CHECK(worst <= 1e-9);
      MESSAGE(name << " damping " << o.damping << ": " << r.iterations << " iterations, order " << r.symmetry_order << ", E " << r.energy);
    }
  }
}
