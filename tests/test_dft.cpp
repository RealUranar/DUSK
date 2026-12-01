#include <chrono>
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
#include "dft/grid.hpp"
#include "dft/xc.hpp"

using namespace dusk;
using namespace testing_dusk;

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

constexpr std::size_t kSucrosePoints = 453746;
constexpr double kSucroseSumW = 1.237842418106797e+05, kSucroseSumG = 4.278503403973843e+02;

TEST_CASE("dft: Becke weights of sucrose equal those of the full O(N^2) cell products") {
  // the cell products skip the far atoms once they are below 1e-30 (nearest atoms first): pinned to the point count, the
  // weight sum and a smooth integral of the grid the full product gave (DUSK c1d4b75, 2026-11-27)
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR).parent_path() / "bench" / "geom" / "sucrose.xyz");
  const dft::Grid g = dft::make_grid(mol, 3, 0);
  double sw = 0, sg = 0;
  for (std::size_t k = 0; k < g.size(); ++k) {
    sw += g.w[k];
    for (const auto& a : mol.atoms) {
      double r2 = 0;
      for (int c = 0; c < 3; ++c) r2 += (g.xyz[3 * k + c] - a.position[c]) * (g.xyz[3 * k + c] - a.position[c]);
      sg += g.w[k] * std::exp(-0.7 * r2);
    }
  }
  char line[160];
  std::snprintf(line, sizeof line, "sucrose level 3: %zu points, sum w %.15e, sum w g %.15e", g.size(), sw, sg);
  MESSAGE(line);
  CHECK(g.size() == kSucrosePoints);
  CHECK(std::abs(sw / kSucroseSumW - 1) < 1e-12);
  CHECK(std::abs(sg / kSucroseSumG - 1) < 1e-12);
}

TEST_CASE("slow-dft: grid build time of gly15, 108 atoms (report only)") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR).parent_path() / "bench" / "geom" / "gly15.xyz");
  for (int level : {2, 3}) {
    const auto t0 = std::chrono::steady_clock::now();
    const dft::Grid g = dft::make_grid(mol, level, 0);
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    MESSAGE("gly15 grid level ", level, ": ", g.size(), " points in ", s, " s");
    CHECK(g.size() > 0);
  }
}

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

TEST_CASE("dft: weight cutoff is divided by Z^3 beyond Ar only") {
  // count check, not an energy: Kr level 5 has 284684 points with a flat 1e-15 cutoff (measured on main b7ad75b) and
  // 290800 with none; the Z^3 rule keeps the core points the flat cut dropped. H-Ar grids must stay what they were:
  // water level 5 has 636894 points on main.
  const dft::Grid kr = dft::make_grid(make_mol({{36, {0, 0, 0}}}), 5, 0);
  MESSAGE("Kr level 5: ", kr.size(), " points");
  CHECK(kr.size() > 284684);
  CHECK(kr.size() <= 290800);
  CHECK(dft::make_grid(water(), 5, 0).size() == 636894);
}

TEST_CASE("dft: grid_radial_points replaces the level's radial count") {
  const Molecule mol = water();
  const std::size_t n3 = dft::make_grid(mol, 3, 0).size();
  CHECK(n3 == 32054);
  CHECK(dft::make_grid(mol, 3, 0, 0).size() == n3);
  CHECK(dft::make_grid(mol, 3, 0, 90).size() > n3);
  Options o = ks("pbe", 3);
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  const double e0 = scf.run().energy;
  scf.options().grid_radial_points = 90;  // the cached grid must be rebuilt
  const double e1 = scf.run().energy;
  Options o2 = o;
  o2.grid_radial_points = 90;
  const double e2 = run(mol, "def2-svp", o2).energy;
  MESSAGE("water PBE level 3: ", e0, ", 90 radial points: ", e1);
  CHECK(std::abs(e1 - e0) < 1e-6);
  CHECK(e1 != e0);
  CHECK(std::abs(e1 - e2) < 1e-9);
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

TEST_CASE("dft: AO cache and thread count do not change E_xc, Vxc or the response") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (const char* method : {"lda", "pbe", "r2scan"})
    for (int ns : {1, 2}) {
      std::vector<Matrix> D(ns, r.wfn.D[0]), dD(ns, r.wfn.D[0]);
      if (ns == 2) la::axpy(D[1], -0.1, r.wfn.D[0]);
      la::axpy(dD[0], -0.5, la::gemm(r.wfn.D[0], false, r.wfn.D[0], false));  // any symmetric change
      double E[3], dmax = 0, rmax = 0;
      std::vector<Matrix> V[3], R[3];
      const int threads[3] = {8, 1, 8};
      const double cache[3] = {0, 0, 1000};
      for (int k = 0; k < 3; ++k) {
        dft::XC xc(mol, basis, method, 3, threads[k], cache[k]);
        CHECK((xc.ao_cache_bytes() > 0) == (cache[k] > 0));
        xc.evaluate(D, V[k]);  // a first call fills the cache, the second reads it
        E[k] = xc.evaluate(D, V[k]);
        xc.response(D, dD, R[k]);
      }
      for (int k = 1; k < 3; ++k)
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < V[0][s].a.size(); ++i)
            dmax = std::max(dmax, std::abs(V[k][s].a[i] - V[0][s].a[i])), rmax = std::max(rmax, std::abs(R[k][s].a[i] - R[0][s].a[i]));
      MESSAGE(std::string(method), " nspin ", ns, ": E(1 thread) - E(8) = ", E[1] - E[0], ", cached - uncached = ", E[2] - E[0], ", max |dVxc| ",
              dmax, ", max |d response| ", rmax);
      CHECK(std::abs(E[1] - E[0]) < 1e-10);
      CHECK(std::abs(E[2] - E[0]) < 1e-10);
      CHECK(dmax < 1e-10);
      CHECK(rmax < 1e-8);  // r2scan: central difference of two evaluations, rounding divided by 2h
    }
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

TEST_CASE("dft: double hybrids are rejected, ordinary hybrids are not") {
  for (const char* name : {"b2plyp", "B2GP-PLYP", "dsd-blyp", "hyb_gga_xc_pwpb95", "xyg3"})
    CHECK_THROWS_AS(dft::parse_functional(name), std::invalid_argument);
  CHECK_NOTHROW(dft::parse_functional("b3lyp"));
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
// occ energies (tests/ref/occ_dft.json, grid "fine" = 590..974 angular, LMG 1e-14) against dusk level 5.
// DUSK_REF_DIR overrides tests/ref. occ density-fits J for every functional (K too for hybrids) with
// def2-universal-jkfit; dusk does the same for J (JKMethod::RI) and keeps K exact, so for the pure functionals
// both sides run the same approximation and what remains is grid / functional only.
// `only_fast` selects the small subset of the "dft" entry (water, def2-svp, four pure functionals); the full
// set of 40 fine-grid entries is the slow-dft case.
static int compare_occ(bool only_fast) {
  const char* env = std::getenv("DUSK_REF_DIR");
  const std::filesystem::path dir = env ? std::filesystem::path(env) : std::filesystem::path(DUSK_TEST_DIR) / "ref";
  const auto json = dir / "occ_dft.json";
  if (!std::filesystem::exists(json)) {
    MESSAGE(json.string(), " not present: reference comparison skipped");
    return 0;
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
    const std::string method = field(obj, "method"), name = field(obj, "name"), basis_name = field(obj, "basis");
    const bool pure = method == "lda" || method == "pbe" || method == "blyp" || method == "tpss" || method == "r2scan";
    if (only_fast && !(name == "water" && basis_name == "def2-svp" && pure && method != "r2scan")) continue;
    const std::string ref = field(obj, "reference");
    auto xyz = dir / "geom" / field(obj, "xyz");
    if (!std::filesystem::exists(xyz)) xyz += ".xyz";
    const Molecule mol = read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
    const double expected = std::stod(field(obj, "energy"));
    Options o = ks(method.c_str(), 5, !ref.empty() && (ref[0] == 'u' || ref[0] == 'U'));
    o.jk = JKMethod::RI;
    SCF scf(mol, load_basis(mol, basis_name), o);
    scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result r = scf.run();
    // Measured dusk(RI-J, level 5) - occ(fine), 40 entries, 2026-11-26 (tools/examples dft_vs_occ):
    //  lda/pbe/blyp/tpss: |diff| <= 1.8e-6 Eh (largest: CH3F, +1.5e-6 for all four, a constant shift of one molecule);
    //  r2scan: -2.4e-6 .. +3.2e-5 (ethane +3.2e-5, CH3 +1.2e-5, CH3F +8.2e-6, water < 2.4e-6). dusk's r2scan
    //  is converged to < 2e-6 between grid levels 3 and 5 while occ's own default and fine grids differ by up to
    //  8e-5, so the r2scan offset is attributed to occ's grid, not asserted tighter than 5e-5.
    //  hybrids (exact K here, RI-K in occ): -3.7e-6 .. -3.5e-5 Eh (14 of 15 entries measured), the RI-K fitting error.
    double tol = 5e-6;
    if (method == "r2scan") tol = 5e-5;
    if (!pure) tol = 3e-4;  // fitting error of occ's RI-K; tighten to ~5e-6 once dusk has RI-K
    CAPTURE(name);
    CAPTURE(method);
    CAPTURE(basis_name);
    MESSAGE(name, " ", method, " ", basis_name, ": dusk ", r.energy, " occ ", expected, " diff ", r.energy - expected);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - expected) < tol);
    ++checked;
  }
  MESSAGE("reference entries compared: ", checked);
  return checked;
}

TEST_CASE("dft: occ reference energies, RI-J, water def2-SVP, lda/pbe/blyp/tpss") {
  CHECK(compare_occ(true) == 4);
}

TEST_CASE("slow-dft: reference energies against occ_dft.json, RI-J (all 40 fine-grid entries)") {
  CHECK(compare_occ(false) == 40);
}

TEST_CASE("dft: lebedev refuses a point count without a rule, with the count in the message") {
  for (int n : {0, 1, 51, 111, 1455, -50}) {
    CAPTURE(n);
    CHECK_THROWS_WITH_AS(dft::lebedev(n), ("lebedev: no rule with " + std::to_string(n) + " points").c_str(), std::invalid_argument);
  }
  CHECK(dft::lebedev(110).size() == 440);  // a valid one right after the failures
}

TEST_CASE("dft: XC response to a zero density change is exactly zero (meta-GGA shortcut) and bad spin counts are refused") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = r.wfn.D[0].rows;
  for (const char* method : {"r2scan", "tpss", "pbe"})  // the first two take the central-difference branch
    for (int ns : {1, 2}) {
      CAPTURE(method);
      CAPTURE(ns);
      std::vector<Matrix> D(ns, r.wfn.D[0]), dD(ns, Matrix(n, n)), dV(5, Matrix(2, 2));
      dft::XC xc(mol, basis, method, 2, 1, 0);
      std::vector<Matrix> V;
      xc.evaluate(D, V);
      const double nel = xc.electrons();
      xc.response(D, dD, dV);
      REQUIRE(dV.size() == (std::size_t)ns);  // the stale 5 matrices of the caller are replaced
      for (const Matrix& m : dV) {
        REQUIRE(m.rows == n);
        REQUIRE(m.cols == n);
        CHECK(la::maxabs(m) == 0.0);
      }
      CHECK(xc.electrons() == nel);
      // a nonzero change gives a nonzero response of the same shape
      dD[0](0, 0) = 1e-3;
      xc.response(D, dD, dV);
      REQUIRE(dV.size() == (std::size_t)ns);
      CHECK(la::maxabs(dV[0]) > 0.0);
    }
  dft::XC xc(mol, basis, "r2scan", 2, 1, 0);
  std::vector<Matrix> V, dV, D3(3, r.wfn.D[0]), D1(1, r.wfn.D[0]), D2(2, Matrix(n, n));
  xc.evaluate(D1, V);
  CHECK_THROWS_AS(xc.response(D3, D3, dV), std::invalid_argument);
  CHECK_THROWS_AS(xc.response(D1, D2, dV), std::invalid_argument);  // dD and D differ in spin count
}
