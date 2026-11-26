#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <random>
#include <sstream>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "dft/xc.hpp"

using namespace molscf;
using namespace testing_molscf;

namespace {

Options ks(const char* method, int level, bool uhf = false) {
  Options o = tight(uhf);
  o.method = method;
  o.grid_level = level;
  return o;
}

// normalised s Gaussian (a/pi)^(3/2) exp(-a |r - c|^2) summed over the grid
double integrate_gaussian(const dft::Grid& g, double a, const std::array<double, 3>& c) {
  double s = 0;
  for (std::size_t i = 0; i < g.size(); ++i) {
    const double dx = g.xyz[3 * i] - c[0], dy = g.xyz[3 * i + 1] - c[1], dz = g.xyz[3 * i + 2] - c[2];
    s += g.w[i] * std::exp(-a * (dx * dx + dy * dy + dz * dz));
  }
  return s * std::pow(a / std::numbers::pi, 1.5);
}

Molecule rotated(const Molecule& mol) {
  const double ax[3] = {1.0 / 3, 2.0 / 3, 2.0 / 3}, th = 0.7, c = std::cos(th), s = std::sin(th), t[3] = {0.3, -0.2, 0.5};
  double R[3][3];  // Rodrigues
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const double cross = (i == j) ? 0 : ((j == (i + 1) % 3) ? -ax[3 - i - j] : ax[3 - i - j]);
      R[i][j] = c * (i == j) + (1 - c) * ax[i] * ax[j] + s * cross;
    }
  Molecule rot = mol;
  for (auto& a : rot.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = R[i][0] * p[0] + R[i][1] * p[1] + R[i][2] * p[2] + t[i];
  }
  return rot;
}

// value of "key" in a JSON object: quoted string or bare number
std::string field(const std::string& obj, const std::string& key) {
  const std::size_t k = obj.find("\"" + key + "\"");
  if (k == std::string::npos) return {};
  std::size_t i = obj.find(':', k) + 1;
  while (i < obj.size() && std::isspace((unsigned char)obj[i])) ++i;
  if (obj[i] == '"') return obj.substr(i + 1, obj.find('"', i + 1) - i - 1);
  return obj.substr(i, obj.find_first_of(",}", i) - i);
}

}  // namespace

TEST_CASE("dft: Lebedev rules and grid quadrature") {
  for (int n : {50, 110, 194, 302, 434, 1454}) {
    const auto L = dft::lebedev(n);
    REQUIRE(L.size() == 4u * n);
    double s = 0, x2 = 0, x4 = 0;
    for (int i = 0; i < n; ++i) s += L[4 * i + 3], x2 += L[4 * i + 3] * L[4 * i] * L[4 * i], x4 += L[4 * i + 3] * std::pow(L[4 * i + 2], 4);
    CHECK(std::abs(s - 1) < 1e-14);
    CHECK(std::abs(x2 - 1.0 / 3) < 1e-14);
    CHECK(std::abs(x4 - 0.2) < 1e-14);
  }
  const Molecule mol = water();
  const dft::Grid g = dft::make_grid(mol, 5);
  double wmin = 1e300;
  for (double w : g.w) wmin = std::min(wmin, w);
  CHECK(wmin > 0);
  double worst = std::abs(integrate_gaussian(g, 1.0, {0.3, 0.4, -0.2}) - 1);
  // atom-centred s Gaussians from diffuse to tighter than any def2-SVP density component
  for (const auto& a : mol.atoms)
    for (double e : {0.3, 3.0, 30.0, 300.0}) worst = std::max(worst, std::abs(integrate_gaussian(g, e, a.position) - 1));
  MESSAGE("level 5: ", g.size(), " points, ", g.nblocks(), " blocks, worst Gaussian error ", worst);
  CHECK(worst < 1e-8);
}

TEST_CASE("dft: grid integrates the HF density of water to N") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (int level : {3, 5}) {
    dft::XC xc(mol, basis, "lda", level, 0);
    std::vector<Matrix> V;
    xc.evaluate({r.wfn.D[0]}, V);
    MESSAGE("level ", level, ": ", xc.grid().size(), " points, N - 10 = ", xc.electrons() - 10);
    CHECK(std::abs(xc.electrons() - 10) < (level == 3 ? 1e-5 : 1e-7));
  }
  // same thread count: bit-identical; different thread count: rounding only
  std::vector<Matrix> V;
  dft::XC x4(mol, basis, "pbe", 2, 4), x1(mol, basis, "pbe", 2, 1);
  const double e4 = x4.evaluate({r.wfn.D[0]}, V);
  CHECK(x4.evaluate({r.wfn.D[0]}, V) == e4);
  CHECK(std::abs(x1.evaluate({r.wfn.D[0]}, V) - e4) < 1e-11);
}

TEST_CASE("dft: Vxc is the derivative of E_xc") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = basis.nbf();
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> u(-1, 1);
  auto random_sym = [&] {
    Matrix M(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = 0.01 * u(gen);
    return M;
  };
  for (const char* method : {"lda", "pbe", "r2scan"})
    for (int ns : {1, 2}) {
      dft::XC xc(mol, basis, method, 2, 0);
      std::vector<Matrix> D(ns, r.wfn.D[0]), dD;
      if (ns == 2) la::axpy(D[1], -0.1, r.wfn.D[0]);  // spin-polarised, so the alpha-beta terms count
      for (int s = 0; s < ns; ++s) dD.push_back(random_sym());
      std::vector<Matrix> V;
      xc.evaluate(D, V);
      double expect = 0;
      for (int s = 0; s < ns; ++s) expect += (ns == 1 ? 2.0 : 1.0) * la::dot(V[s], dD[s]);  // restricted: D is alpha
      auto E = [&](double h) {
        std::vector<Matrix> Dh = D, Vh;
        for (int s = 0; s < ns; ++s) la::axpy(Dh[s], h, dD[s]);
        return xc.evaluate(Dh, Vh);
      };
      const double h = 1e-3, fd = (8 * (E(h) - E(-h)) - (E(2 * h) - E(-2 * h))) / (12 * h);
      MESSAGE(std::string(method), " nspin ", ns, ": finite difference ", fd, ", Tr(Vxc dD) ", expect, ", relative ",
              std::abs(fd - expect) / std::abs(expect));
      CHECK(std::abs(fd - expect) < 1e-6 * std::abs(expect));
    }
}

TEST_CASE("dft: PBE energy invariant under rotation and translation") {
  const Molecule mol = water();
  const Result a = run(mol, "def2-svp", ks("pbe", 3)), b = run(rotated(mol), "def2-svp", ks("pbe", 3));
  REQUIRE(a.converged);
  REQUIRE(b.converged);
  MESSAGE("PBE/def2-SVP water level 3: E = ", a.energy, ", rotated + translated - original = ", b.energy - a.energy);
  CHECK(std::abs(b.energy - a.energy) < 1e-6);
}

TEST_CASE("dft: UKS on closed-shell water equals RKS") {
  const Result a = run(water(), "def2-svp", ks("pbe", 3)), b = run(water(), "def2-svp", ks("pbe", 3, true));
  REQUIRE(a.converged);
  REQUIRE(b.converged);
  MESSAGE("RKS ", a.energy, ", UKS - RKS = ", b.energy - a.energy, ", E_xc ", a.components.at("xc"));
  CHECK(std::abs(a.energy - b.energy) < 1e-8);
}

TEST_CASE("dft: B3LYP/def2-SVP methyl radical UKS converges") {
  const Result r = run(methyl(), "def2-svp", ks("b3lyp", 3, true));
  MESSAGE("methyl UB3LYP/def2-SVP E = ", r.energy, " in ", r.iterations, " iterations");
  CHECK(r.converged);
  CHECK(r.components.at("exchange") < 0);
}

TEST_CASE("dft: functional definitions") {
  const auto b3 = dft::parse_functional("B3LYP");
  CHECK(b3.ids == std::vector<int>{402});
  CHECK(b3.alpha == doctest::Approx(0.2));
  const auto wb = dft::parse_functional("wb97x");
  CHECK(wb.omega == doctest::Approx(0.3));
  CHECK(wb.alpha + wb.beta == doctest::Approx(0.157706));  // short-range exact exchange
  CHECK(dft::parse_functional("gga_x_pbe, gga_c_pbe").family == 1);
  CHECK(dft::parse_functional("r2scan").family == 2);
  CHECK_THROWS_AS(dft::parse_functional("no_such_functional"), std::invalid_argument);
  CHECK_THROWS_AS(dft::parse_functional("mgga_x_br89"), std::invalid_argument);  // needs the laplacian
}

TEST_CASE("slow-dft: wB97X water converges, range-separated exchange") {
  const Result r = run(water(), "def2-svp", ks("wb97x", 3));
  MESSAGE("water wB97X/def2-SVP E = ", r.energy, " in ", r.iterations, " iterations");
  CHECK(r.converged);
}

TEST_CASE("slow-dft: grid-level convergence of PBE/def2-SVP water (report only)") {
  const Molecule mol = water();
  for (int level = 1; level <= 5; ++level) {
    const Result r = run(mol, "def2-svp", ks("pbe", level));
    char line[96];
    std::snprintf(line, sizeof line, "level %d: E = %.10f%s", level, r.energy, r.converged ? "" : " NOT converged");
    MESSAGE(line);
  }
}
// occ energies at its "fine" grid (590..974 angular, LMG 1e-14) against level 5. MOLSCF_REF_DIR overrides tests/ref.
TEST_CASE("slow-dft: reference energies against occ_dft.json") {
  const char* env = std::getenv("MOLSCF_REF_DIR");
  const std::filesystem::path dir = env ? std::filesystem::path(env) : std::filesystem::path(MOLSCF_TEST_DIR) / "ref";
  const auto json = dir / "occ_dft.json";
  if (!std::filesystem::exists(json)) {
    MESSAGE(json.string(), " not present: reference comparison skipped");
    return;
  }
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  int checked = 0;
  // objects of the top-level list; nested objects ("components") are skipped by brace counting
  for (std::size_t b = text.find('{'); b != std::string::npos;) {
    std::size_t e = b;
    for (int depth = 0; e < text.size(); ++e) {
      depth += text[e] == '{' ? 1 : text[e] == '}' ? -1 : 0;
      if (depth == 0) break;
    }
    const std::string obj = text.substr(b, e - b + 1);
    b = text.find('{', e + 1);
    if (field(obj, "grid") != "fine") continue;
    std::string ref = field(obj, "reference");
    auto xyz = dir / "geom" / field(obj, "xyz");
    if (!std::filesystem::exists(xyz)) xyz += ".xyz";
    const Molecule mol = read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
    const double expected = std::stod(field(obj, "energy"));
    const bool uks = !ref.empty() && (ref[0] == 'u' || ref[0] == 'U');
    const std::string method = field(obj, "method");
    const Result r = run(mol, field(obj, "basis").c_str(), ks(method.c_str(), 5, uks));
    CAPTURE(field(obj, "name"));
    MESSAGE(field(obj, "name"), " ", method, " ", field(obj, "basis"), ": molscf ", r.energy, " occ ", expected,
            " diff ", r.energy - expected);
    CHECK(r.converged);
    // occ fits J (all functionals) and K (hybrids) with def2-universal-jkfit, molscf is exact: the fitting error
    // (1e-5 .. 1e-4 Eh) dominates, so only a loose bound here. Tighten to 1e-5 once compared with RI-J on both sides.
    CHECK(std::abs(r.energy - expected) < 3e-4);
    ++checked;
  }
  MESSAGE("reference entries compared: ", checked);
}
