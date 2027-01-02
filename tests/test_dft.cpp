#include <chrono>
#include <cmath>
#include <cstdio>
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
#include "dusk/d3.hpp"
#include "dusk/ecp.hpp"
#include "guess/sad.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// steps of the cap test: kIncSteps random symmetric changes of D, each element up to kIncStep
constexpr int kIncSteps = 1000;  // the bound grows about 2e-12 per step on water: it passes 1e-9 after about 450
constexpr double kIncStep = 1e-7;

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

TEST_CASE("dft: grid_pruning: the default On is the pruned grid and energy bit for bit; Core and Off have more points; level 5 unpruned") {
  const Molecule mol = water();
  for (int level = 1; level <= 5; ++level) {
    CAPTURE(level);
    const dft::Grid on = dft::make_grid(mol, level, 0), off = dft::make_grid(mol, level, 0, 0, GridPruning::Off);
    const dft::Grid core = dft::make_grid(mol, level, 0, 0, GridPruning::Core);
    auto gauss = [&](const dft::Grid& g) {  // sum over the atoms of exp(-0.7 r^2), as the sucrose test above
      double s = 0;
      for (std::size_t k = 0; k < g.size(); ++k)
        for (const auto& a : mol.atoms) {
          double r2 = 0;
          for (int c = 0; c < 3; ++c) r2 += (g.xyz[3 * k + c] - a.position[c]) * (g.xyz[3 * k + c] - a.position[c]);
          s += g.w[k] * std::exp(-0.7 * r2);
        }
      return s;
    };
    const double son = gauss(on), soff = gauss(off), score = gauss(core);
    MESSAGE("water level " << level << ": " << on.size() << " points pruned, " << core.size() << " core, " << off.size()
                           << " unpruned; Gaussian integral relative difference " << soff / son - 1 << ", " << score / son - 1);
    if (level == 5) {
      CHECK(on.xyz == off.xyz);
      CHECK(on.w == off.w);
      CHECK(on.w == core.w);
    } else {
      CHECK(off.size() > on.size() * 5 / 4);
      if (level == 1) CHECK(core.w == on.w);  // the third region of level 1 has 50 points too
      else CHECK((core.size() > on.size() && core.size() < off.size()));
      CHECK(std::abs(score / son - 1) < 1e-4);
      CHECK(std::abs(soff / son - 1) < 1e-4);  // the same function on both grids
    }
  }
  Options o = tight();
  o.method = "pbe";
  const bite::Basis b = load_basis(mol, "def2-svp");
  CHECK(o.grid_pruning == GridPruning::On);
  double e[4];  // default, On, Off, Core
  const GridPruning modes[4] = {o.grid_pruning, GridPruning::On, GridPruning::Off, GridPruning::Core};
  for (int k = 0; k < 4; ++k) {
    Options ok = o;
    if (k) ok.grid_pruning = modes[k];
    SCF scf(mol, b, ok);
    e[k] = scf.run().energy;
  }
  CHECK(e[0] == e[1]);
  MESSAGE("water PBE/def2-SVP grid 3: E(unpruned) - E(pruned) = " << e[2] - e[1] << " Eh, E(core) - E(pruned) = " << e[3] - e[1]);
  CHECK(std::abs(e[2] - e[1]) > 1e-8);
  CHECK(std::abs(e[2] - e[1]) < 1e-4);
  // the near-nucleus density is nearly spherical: the finer rules there move the energy by rounding only (5e-13); that
  // the grids differ is checked by their sizes above
  CHECK(std::abs(e[3] - e[1]) < 1e-6);
  // a change of grid_pruning between two runs of one SCF rebuilds the grid
  o.grid_pruning = GridPruning::On;
  SCF scf(mol, b, o);
  CHECK(scf.run().energy == e[1]);
  scf.options().grid_pruning = GridPruning::Off;
  CHECK(std::abs(scf.run().energy - e[2]) < 1e-9);
}

TEST_CASE("dft: grid_pruning Light: fewer points than On at the error of On, XC and COSX, water def2-SVP") {
  const Molecule mol = water();
  const bite::Basis b = load_basis(mol, "def2-svp");
  for (int level = 1; level <= 4; ++level) {
    const dft::Grid on = dft::make_grid(mol, level), light = dft::make_grid(mol, level, 0, 0, GridPruning::Light);
    MESSAGE("water level " << level << ": " << on.size() << " points On, " << light.size() << " Light");
    if (level == 4) CHECK(light.w == on.w);
    else CHECK(light.size() < on.size() * 3 / 4);
  }
  for (const char* method : {"pbe", "tpss", "r2scan", "hf"}) {
    CAPTURE(std::string(method));
    Options o = tight();
    o.method = method;
    const bool hf = o.method == "hf";
    o.grid_level = 5;
    const double ref = SCF(mol, b, o).run().energy;  // for HF exact exchange
    o.grid_level = 3;
    if (hf) o.jk = JKMethod::COSX;
    double e[2];
    for (int k = 0; k < 2; ++k) {
      o.grid_pruning = k ? GridPruning::Light : GridPruning::On;
      e[k] = SCF(mol, b, o).run().energy;
    }
    MESSAGE(std::string(method) << ": error On " << e[0] - ref << ", Light " << e[1] - ref << " Eh");
    CHECK(e[0] != e[1]);
    CHECK(std::abs(e[1] - ref) < (hf ? 1e-4 : 1e-5));
  }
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
  for (int n : {14, 26, 50, 86, 110, 146, 194, 302, 434, 1454}) {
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

TEST_CASE("dft: weight cutoff is divided by Z^3 beyond Ne only") {
  // count check, not an energy: Kr level 5 has 284684 points with a flat 1e-15 cutoff (measured on main b7ad75b) and
  // 290800 with none; the Z^3 rule keeps the core points the flat cut dropped. Ar: the same 284684 flat and 290800 none (measured
  // 2026-12-04). H-Ne grids must stay what they were: water level 5 has 636894 points on main.
  const dft::Grid kr = dft::make_grid(make_mol({{36, {0, 0, 0}}}), 5, 0);
  const dft::Grid ar = dft::make_grid(make_mol({{18, {0, 0, 0}}}), 5, 0);
  MESSAGE("Kr level 5: ", kr.size(), " points, Ar: ", ar.size());
  CHECK(kr.size() > 284684);
  CHECK(kr.size() <= 290800);
  CHECK(ar.size() > 284684u);
  CHECK(ar.size() <= 290800u);
  CHECK(dft::make_grid(water(), 5, 0).size() == 636894);
}

TEST_CASE("dft: radial points per row and level") {
  // the level's radial count of one atom per row (docs/conventions.md): a grid with that count given explicitly is the
  // same grid (pruning goes by r, not by the count)
  const int Zs[7] = {1, 10, 18, 36, 54, 80, 90};
  const int nrad[5][7] = {{30, 40, 50, 50, 70, 90, 110}, {45, 60, 70, 70, 90, 110, 130}, {60, 75, 90, 90, 110, 130, 150},
                          {90, 110, 130, 130, 130, 150, 170}, {150, 150, 200, 200, 200, 200, 250}};
  for (int row = 0; row < 7; ++row) {
    const Molecule m = make_mol({{Zs[row], {0, 0, 0}}}, 0, Zs[row] % 2 + 1);
    for (int level = 1; level <= 5; ++level) {
      const std::size_t n = dft::make_grid(m, level, 0).size();
      CAPTURE(Zs[row]);
      CAPTURE(level);
      CHECK(n == dft::make_grid(m, level, 0, nrad[level - 1][row]).size());
      CHECK(n != dft::make_grid(m, level, 0, nrad[level - 1][row] + 10).size());
    }
  }
}

namespace {

// tests/ref/heavy_z.gbs: pyscf's dyall-v2z (uncontracted, all-electron) for Fr-Lr and def2-SVP for H;
// tests/ref/heavy_z_ecp.gbs: pyscf's CRENBL basis and ECP (78 core electrons) for Ra and Th and def2-SVP for H. Both
// written by tools/heavy_z_refs.py. The all-electron cases are run non-relativistically: they test the grid and the
// SAD guess beyond Rn, not actinide chemistry (that needs X2C).
std::string heavy_z_file(const char* name) {
  const char* env = std::getenv("DUSK_REF_DIR");
  return ((env ? std::filesystem::path(env) : std::filesystem::path(DUSK_TEST_DIR) / "ref") / name).string();
}
std::string heavy_z_gbs() { return heavy_z_file("heavy_z.gbs"); }

Molecule thh4() {  // Td, Th-H 2.03 A
  const double a = 2.03 / std::sqrt(3.0);
  return make_mol({{90, {0, 0, 0}}, {1, {a, a, a}}, {1, {a, -a, -a}}, {1, {-a, a, -a}}, {1, {-a, -a, a}}});
}

// PBE on grid `level` against pyscf (references: tools/heavy_z_refs.py pyscf, cases ra[_ecp]:L and thh4[_ecp]:L, which
// rebuild DUSK's grid of that level in pyscf: the same Mura-Knowles radial points, Lebedev rule per radial shell and
// Becke partition with the same Bragg radii and Treutler adjustment; only DUSK's weight cutoff, 1e-15 / Z^3, differs).
// Also: the SAD guess needs no fallback and has the electron count, the grid integrates the converged density to N.
void heavy_z_case(const std::string& name, const Molecule& mol, bool ecp, int level, double e_pyscf, double n_tol) {
  CAPTURE(name);
  CAPTURE(level);
  const std::string file = ecp ? heavy_z_file("heavy_z_ecp.gbs") : heavy_z_gbs();
  const auto basis = load_basis(mol, file);
  SCF scf(mol, basis, ks("pbe", level));
  std::vector<bite::EcpCenter> pot;
  if (ecp) scf.set_ecp(pot = load_ecp(mol, file));
  const int n = scf.molecule().nelectrons();
  std::vector<int> fallback;
  const Matrix D0 = sad_density(scf.molecule(), basis, scf.options(), pot, &fallback);
  CHECK(fallback.empty());
  CHECK(std::abs(la::dot(D0, scf.overlap()) - n) < 1e-9);
  const Result r = scf.run();
  REQUIRE(r.converged);
  dft::XC xc(scf.molecule(), basis, "pbe", level, 0);
  std::vector<Matrix> V;
  xc.evaluate({r.wfn.D[0]}, V);
  char line[200];
  std::snprintf(line, sizeof line, "E = %.10f, E - E(pyscf) = %.2e, N(grid) - N = %.2e, %zu points, %d iterations", r.energy,
                r.energy - e_pyscf, xc.electrons() - n, xc.grid().size(), r.iterations);
  MESSAGE(name, " PBE level ", level, ": ", line);
  CHECK(std::abs(r.energy - e_pyscf) < 1e-8);
  CHECK(std::abs(xc.electrons() - n) < n_tol);
}

}  // namespace

TEST_CASE("dft: grid and SAD for Z = 87-103, against pyscf") {
  // CRENBL ECP (Ra: 7s2 and the 6s 6p shells; Th: 6d2 7s2 by the SAD exceptions), level 3
  heavy_z_case("Ra, ECP", make_mol({{88, {0, 0, 0}}}), true, 3, -24.07086665920845, 1e-6);
  heavy_z_case("ThH4, ECP", thh4(), true, 3, -38.16759016817895, 1e-4);
}

TEST_CASE("slow-dft: all-electron Ra against pyscf on DUSK's grid, levels 3 and 5") {
  heavy_z_case("Ra", make_mol({{88, {0, 0, 0}}}), false, 3, -23098.165440718985, 1e-6);
  heavy_z_case("Ra", make_mol({{88, {0, 0, 0}}}), false, 5, -23098.165440644658, 1e-6);
}

// Fr (7s1), Th (6d2 7s2), Cm (5f7 6d1 7s2) and Lr (7p1): the Madelung start and three exceptions. All of Fr-Lr passed
// once (2026-12-18, 16 threads: |tr(DS) - Z| <= 1.2e-12, no fallback, 36-90 s per atom, 20 min in all: too long here)
TEST_CASE("slow-dft: SAD guess for Fr, Th, Cm, Lr, all-electron dyall-v2z (no fallback)") {
  for (int Z : {87, 90, 96, 103}) {
    const Molecule m = make_mol({{Z, {0, 0, 0}}}, 0, Z % 2 + 1);
    const auto basis = load_basis(m, heavy_z_gbs());
    std::vector<int> fallback;
    const auto t0 = std::chrono::steady_clock::now();
    const Matrix D = sad_density(m, basis, tight(), {}, &fallback);
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    SCF scf(m, basis, tight());
    const double tr = la::dot(D, scf.overlap());
    CAPTURE(Z);
    MESSAGE("Z = ", Z, ": tr(DS) - Z = ", tr - Z, ", fallback ", fallback.size(), ", ", s, " s");
    CHECK(std::abs(tr - Z) < 1e-9);
    CHECK(fallback.empty());
  }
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
  // k = 3: a budget of half the grid's AO values caches only some blocks (the others are recomputed in every call)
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
      double E[4], dmax = 0, rmax = 0;
      std::vector<Matrix> V[4], R[4];
      const std::size_t full = dft::XC(mol, basis, method, 3, 1, 1000).ao_cache_bytes();
      // the work scratch (8 threads) comes out of the budget before the cache: k = 3 gets it on top of half the grid
      const double work = (double)dft::XC(mol, basis, method, 3, 8, 0).work_bytes();
      const int threads[4] = {8, 1, 8, 8};
      const double cache[4] = {0, 0, 1000, (0.5 * (double)full + work) / 1048576.0};
      for (int k = 0; k < 4; ++k) {
        dft::XC xc(mol, basis, method, 3, threads[k], cache[k]);
        CHECK((xc.ao_cache_bytes() > 0) == (cache[k] > 0));
        if (k == 3) CHECK(xc.ao_cache_bytes() <= full / 2);
        if (k == 3) CHECK(xc.ao_cache_bytes() > full / 4);
        // the Vxc accumulation buffers are counted in the budget (water: one chunk, far below its 64 MB floor)
        if (k >= 2) CHECK(xc.buffer_bytes() > 0);
        if (k >= 2) CHECK((double)(xc.ao_cache_bytes() + xc.buffer_bytes() + xc.work_bytes()) <= cache[k] * 1048576.0);
        xc.evaluate(D, V[k]);  // a first call fills the cache, the second reads it
        E[k] = xc.evaluate(D, V[k]);
        xc.response(D, dD, R[k]);
        if (k == 2) {  // XC::suspend_ao_cache (hessian_analytic) frees the cache and changes nothing; switched on, it fills again
          const std::size_t kept = xc.ao_cache_bytes();
          std::vector<Matrix> Vs, Rs, Va, Ra;
          xc.suspend_ao_cache(true);
          CHECK(xc.ao_cache_bytes() == 0);
          const double es = xc.evaluate(D, Vs);
          xc.response(D, dD, Rs);
          xc.suspend_ao_cache(false);
          CHECK(xc.ao_cache_bytes() == kept);
          xc.evaluate(D, Va);  // fills the cache again, the next call reads it
          const double ea = xc.evaluate(D, Va);
          xc.response(D, dD, Ra);
          CHECK(std::abs(es - E[k]) < 1e-10);
          CHECK(std::abs(ea - E[k]) < 1e-10);
          double sv = 0, sr = 0;
          for (int s = 0; s < ns; ++s)
            for (std::size_t i = 0; i < V[k][s].a.size(); ++i)
              sv = std::max({sv, std::abs(Vs[s].a[i] - V[k][s].a[i]), std::abs(Va[s].a[i] - V[k][s].a[i])}),
              sr = std::max({sr, std::abs(Rs[s].a[i] - R[k][s].a[i]), std::abs(Ra[s].a[i] - R[k][s].a[i])});
          CHECK(sv < 1e-10);
          CHECK(sr < 1e-8);
        }
      }
      for (int k = 1; k < 4; ++k)
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < V[0][s].a.size(); ++i)
            dmax = std::max(dmax, std::abs(V[k][s].a[i] - V[0][s].a[i])), rmax = std::max(rmax, std::abs(R[k][s].a[i] - R[0][s].a[i]));
      MESSAGE(std::string(method), " nspin ", ns, ": E(1 thread) - E(8) = ", E[1] - E[0], ", cached - uncached = ", E[2] - E[0], ", max |dVxc| ",
              dmax, ", max |d response| ", rmax);
      CHECK(std::abs(E[1] - E[0]) < 1e-10);
      CHECK(std::abs(E[2] - E[0]) < 1e-10);
      CHECK(std::abs(E[3] - E[0]) < 1e-10);
      CHECK(dmax < 1e-10);
      CHECK(rmax < 1e-8);  // r2scan: central difference of two evaluations, rounding divided by 2h
    }
}

TEST_CASE("dft: incremental Vxc has the same E_xc and stays within its bound") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = basis.nbf();
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> u(-1, 1);
  auto random_sym = [&](double scale) {
    Matrix M(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = scale * u(gen);
    return M;
  };
  for (const char* method : {"lda", "pbe", "r2scan", "scan-l", "wb97x-v"})
    for (int ns : {1, 2}) {
      std::vector<Matrix> D(ns, r.wfn.D[0]);
      if (ns == 2) la::axpy(D[1], -0.1, r.wfn.D[0]);
      dft::XC inc(mol, basis, method, 3, 4, 1000, 0, 0, true), full(mol, basis, method, 3, 4, 1000);
      std::vector<Matrix> Vi, Vf;
      inc.evaluate(D, Vi);
      // SCF-like steps; the 1e-7 one is small enough that parts are left out (blocks skipped there are brought up to
      // date by the next 1e-4 step); scale 0 multiplies D by 1e-10, which takes the outer blocks below libxc's density
      // cutoff during an incremental pass (their potential drops to zero)
      for (double scale : {1e-4, 1e-7, 1e-4, 0.0}) {
        if (scale == 0)
          for (int s = 0; s < ns; ++s)
            for (double& x : D[s].a) x *= 1e-10;
        for (int s = 0; scale > 0 && s < ns; ++s) la::axpy(D[s], 1.0, random_sym(scale));
        const double Ei = inc.evaluate(D, Vi, true), Ef = full.evaluate(D, Vf);
        double dmax = 0;
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < Vf[s].a.size(); ++i) dmax = std::max(dmax, std::abs(Vi[s].a[i] - Vf[s].a[i]));
        MESSAGE(std::string(method), " nspin ", ns, " step ", scale, ": E_inc - E_full = ", Ei - Ef, ", max |Vinc - Vfull| ",
                dmax, ", bound ", inc.incremental_bound());
        // the density and E_xc are computed in full either way, but for VV10, whose potential a small step keeps
        const bool kept = inc.functional().vv10_b != 0 && scale > 0 && scale < 1e-6;
        CHECK(std::abs(Ei - Ef) <= (kept ? 1e-12 : 0.0));
        CHECK(dmax <= inc.incremental_bound() + (kept ? 1e-9 : 1e-13));  // + rounding of the sum of the changes
        CHECK(inc.incremental_bound() < 2e-9);
        if (scale > 0 && scale < 1e-6) CHECK(inc.incremental_bound() > 0);  // something was left out
      }
      // a full pass is the full result again
      inc.evaluate(D, Vi);
      CHECK(inc.incremental_bound() == 0);
      for (int s = 0; s < ns; ++s) CHECK(Vi[s].a == Vf[s].a);
      // an XC made without incremental keeps no state: evaluate(..., true) is a full pass
      full.evaluate(D, Vf, true);
      CHECK(full.incremental_bound() == 0);
      for (int s = 0; s < ns; ++s) CHECK(Vi[s].a == Vf[s].a);
    }
}

TEST_CASE("dft: densities from the low-rank factor of D equal the dense route") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-tzvp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = basis.nbf();
  for (const char* method : {"lda", "pbe", "r2scan", "b3lyp"})
    for (int ns : {1, 2}) {
      // an SCF density (rank 5), and with two spins a second one scaled by 0.9 (rank 5) or zero (rank 0)
      std::vector<Matrix> D(ns, r.wfn.D[0]);
      if (ns == 2) {
        if (std::string(method) == "b3lyp")
          D[1] = Matrix(n, n);
        else
          for (double& x : D[1].a) x *= 0.9;
      }
      dft::XC lr(mol, basis, method, 3, 4, 1000), dense(mol, basis, method, 3, 4, 1000);
      dense.set_low_rank(false);
      std::vector<Matrix> Vl, Vd;
      const double El = lr.evaluate(D, Vl), Ed = dense.evaluate(D, Vd);
      double dmax[2] = {0, 0};
      for (int s = 0; s < ns; ++s)
        for (std::size_t i = 0; i < Vd[s].a.size(); ++i) dmax[s] = std::max(dmax[s], std::abs(Vl[s].a[i] - Vd[s].a[i]));
      MESSAGE(std::string(method), " nspin ", ns, ": rank ", lr.low_rank(), ", E_lr - E_dense = ", El - Ed, ", max |dV| ",
              dmax[0], " ", dmax[1]);
      CHECK(lr.low_rank() == 5);
      CHECK(dense.low_rank() == 0);
      CHECK(std::abs(El - Ed) < 1e-12);
      CHECK(dmax[0] < 1e-12);
      // the potential of an empty spin (rho_b = 0: libxc's threshold region, where v_b is steep in rho_a) follows the
      // rounding of rho_a less tamely; no electron sees it
      CHECK(dmax[1] < (std::string(method) == "b3lyp" ? 1e-8 : 1e-12));
      CHECK(std::abs(lr.electrons() - dense.electrons()) < 1e-12);
    }
  // a D that is not positive semidefinite is not factored (dense route, the same numbers)
  std::vector<Matrix> D{r.wfn.D[0]};
  for (std::size_t i = 0; i < n; ++i) D[0](i, i) -= 1e-3;
  dft::XC lr(mol, basis, "pbe", 3, 4, 1000), dense(mol, basis, "pbe", 3, 4, 1000);
  dense.set_low_rank(false);
  std::vector<Matrix> Vl, Vd;
  CHECK(lr.evaluate(D, Vl) == dense.evaluate(D, Vd));
  CHECK(lr.low_rank() == 0);
  CHECK(Vl[0].a == Vd[0].a);
}

// AC2 review: densities that are not C_occ C_occ^T. Natural-orbital (CC-like) densities with a negative occupation,
// transition densities, a D that is not symmetric and the finite-step meta-GGA response either go the dense route
// (bit-identical) or, where the factor is kept, give the dense numbers to 1e-12; a diffuse, nearly linearly dependent
// basis keeps rank nocc and the dense numbers; 1 and 16 threads agree.
TEST_CASE("dft: low-rank XC densities of indefinite, non-symmetric and diffuse D") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const Matrix& C = r.wfn.C[0];
  const std::size_t n = C.rows;
  auto natural = [&](const std::vector<double>& occ) {  // sum_i occ_i c_i c_i^T
    Matrix D(n, n);
    for (std::size_t k = 0; k < occ.size(); ++k)
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) D(i, j) += occ[k] * C(i, k) * C(j, k);
    return D;
  };
  struct Out {
    double E;
    std::vector<Matrix> V;
    std::size_t rank;
  };
  auto run = [&](const char* method, const std::vector<Matrix>& D, bool low, int threads = 4) {
    dft::XC xc(mol, basis, method, 3, threads, 1000);
    xc.set_low_rank(low);
    Out o;
    o.E = xc.evaluate(D, o.V);
    o.rank = xc.low_rank();
    return o;
  };
  auto dvmax = [](const Out& a, const Out& b) {
    double m = 0;
    for (std::size_t s = 0; s < a.V.size(); ++s)
      for (std::size_t i = 0; i < a.V[s].a.size(); ++i) m = std::max(m, std::abs(a.V[s].a[i] - b.V[s].a[i]));
    return m;
  };
  const Matrix T = [&] {  // transition density c_0 c_5^T + c_5 c_0^T (indefinite)
    Matrix t(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) t(i, j) = C(i, 0) * C(j, 5) + C(i, 5) * C(j, 0);
    return t;
  }();
  Matrix DT = r.wfn.D[0];
  la::axpy(DT, 0.1, T);
  Matrix Dasym = r.wfn.D[0];
  Dasym(0, 1) += 1e-6;
  for (const char* method : {"lda", "pbe", "r2scan"}) {
    // dense route, bit-identical: negative natural occupation (CC relaxed density), transition density, not symmetric
    for (const Matrix& D : {natural({0.99, 0.99, 0.98, 0.98, 0.97, 0.02, 0.01, -1e-4}), DT, Dasym}) {
      const Out a = run(method, {D}, true), b = run(method, {D}, false);
      CHECK(a.rank == 0);
      CHECK(a.E == b.E);
      CHECK(a.V[0].a == b.V[0].a);
    }
    // a negative occupation below the factor's tolerance: kept (rank 7), the dense numbers to 1e-12
    {
      const std::vector<Matrix> D{natural({0.99, 0.99, 0.98, 0.98, 0.97, 0.02, 0.01, -1e-17})};
      const Out a = run(method, D, true), b = run(method, D, false);
      MESSAGE(std::string(method), " occupation -1e-17: rank ", a.rank, ", dE ", a.E - b.E, ", max |dV| ", dvmax(a, b));
      CHECK(a.rank == 7);
      CHECK(std::abs(a.E - b.E) < 1e-12);
      CHECK(dvmax(a, b) < 1e-12);
    }
    // two spins: alpha with fractional occupations (smearing), beta a negative-occupation density (dense for both)
    {
      const std::vector<Matrix> D{natural({1, 1, 1, 1, 0.6, 0.4}), natural({1, 1, 1, 1, 1, -1e-3})};
      const Out a = run(method, D, true), b = run(method, D, false);
      CHECK(a.rank == 0);
      CHECK(a.E == b.E);
      CHECK(dvmax(a, b) == 0);
      const std::vector<Matrix> Dp{natural({1, 1, 1, 1, 0.6, 0.4}), natural({1, 1, 1, 1, 0.5, 0.25, 1e-9})};
      const Out c = run(method, Dp, true), d = run(method, Dp, false);
      CHECK(c.rank == 7);
      CHECK(std::abs(c.E - d.E) < 1e-12);
      CHECK(dvmax(c, d) < 1e-12);
    }
  }
  // the finite-step meta-GGA response (evaluate at D +- h dD): along a transition density (D +- h dD indefinite: dense)
  // and along an occupation change (positive semidefinite: factored), the dense response to 1e-11
  for (const Matrix& dD : {T, natural({0, 0, 0, 0, -0.5, 0.5})}) {
    std::vector<Matrix> dl, dd;
    dft::XC lr(mol, basis, "r2scan", 3, 4, 1000), dense(mol, basis, "r2scan", 3, 4, 1000);
    dense.set_low_rank(false);
    lr.response({r.wfn.D[0]}, {dD}, dl, 0.05);
    dense.response({r.wfn.D[0]}, {dD}, dd, 0.05);
    double m = 0;
    for (std::size_t i = 0; i < dl[0].a.size(); ++i) m = std::max(m, std::abs(dl[0].a[i] - dd[0].a[i]));
    MESSAGE("r2scan secant response: max |d dV| ", m);
    CHECK(m < 1e-11);
  }
  // threads: 1 and 16 give the same factored numbers
  {
    const std::vector<Matrix> D{r.wfn.D[0]};
    const Out a = run("pbe", D, true, 1), b = run("pbe", D, true, 16);
    CHECK(a.rank == 5);
    CHECK(a.E == b.E);
    CHECK(dvmax(a, b) < 1e-14);
  }
  // diffuse and nearly linearly dependent: water aug-cc-pvtz, overlap eigenvalues below 1e-3 projected out (nmo < nbf)
  {
    const Molecule sq = water();
    const auto big = load_basis(sq, "aug-cc-pvtz");
    Options o = tight();
    o.method = "pbe";
    o.linear_dependence = 1e-3;
    SCF s2(sq, big, o);
    const Result r2 = s2.run();
    REQUIRE(r2.converged);
    const std::vector<Matrix> D{r2.wfn.D[0]};
    dft::XC lr(sq, big, "pbe", 3, 4, 1000), dense(sq, big, "pbe", 3, 4, 1000);
    dense.set_low_rank(false);
    std::vector<Matrix> Vl, Vd;
    const double El = lr.evaluate(D, Vl), Ed = dense.evaluate(D, Vd);
    double m = 0, vmax = 0;
    for (std::size_t i = 0; i < Vd[0].a.size(); ++i)
      m = std::max(m, std::abs(Vl[0].a[i] - Vd[0].a[i])), vmax = std::max(vmax, std::abs(Vd[0].a[i]));
    MESSAGE("aug-cc-pvtz: nbf ", r2.wfn.nbf, " nmo ", r2.wfn.nmo, " smallest kept ", r2.smallest_overlap_eigenvalue, " max D_ii ", la::maxabs(D[0]), " rank ",
            lr.low_rank(), " dE ", El - Ed, " max |dV| ", m, " (max |V| ", vmax, ") dN ", lr.electrons() - dense.electrons());
    CHECK(r2.wfn.nmo < r2.wfn.nbf);
    CHECK(lr.low_rank() == 5);
    CHECK(std::abs(El - Ed) < 1e-12);
    CHECK(m < 1e-11);
    CHECK(std::abs(lr.electrons() - dense.electrons()) < 1e-12);
  }
}

TEST_CASE("dft: incremental Vxc falls back to a full pass once its bound passes 1e-9") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = basis.nbf();
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> u(-1, 1);
  std::vector<Matrix> D{r.wfn.D[0]}, Vi, Vf;
  dft::XC inc(mol, basis, "pbe", 3, 4, 1000, 0, 0, true), full(mol, basis, "pbe", 3, 4, 1000);
  inc.evaluate(D, Vi);
  // small steps until the tracked bound passes 1e-9; the pass after that must be full (bound 0, Vxc exact)
  double last = 0;
  int steps = 0, over = -1;
  for (; steps < kIncSteps && over < 0; ++steps) {
    Matrix M(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = kIncStep * u(gen);
    la::axpy(D[0], 1.0, M);
    inc.evaluate(D, Vi, true);
    full.evaluate(D, Vf);
    double dmax = 0;
    for (std::size_t i = 0; i < Vf[0].a.size(); ++i) dmax = std::max(dmax, std::abs(Vi[0].a[i] - Vf[0].a[i]));
    const double b = inc.incremental_bound();
    CHECK(dmax <= b + 1e-13);
    if (last > 1e-9) {  // the previous pass ended above the cap: this one was full
      CHECK(b == 0);
      CHECK(Vi[0].a == Vf[0].a);
      over = steps;
    }
    last = b;
  }
  MESSAGE("pbe: the bound passed 1e-9 after ", over, " incremental steps of ", kIncStep);
  CHECK(over > 0);
}

TEST_CASE("dft: SCF energies with and without the incremental Fock build (J/K and Vxc) agree") {
  // RI: J/K are rebuilt from the orbitals in every iteration, so only Vxc is incremental and the iterations must agree;
  // stored J/K: the incremental J/K path takes part too, one iteration more or less is allowed
  for (bool ri : {true, false})
    for (bool uks : {false, true}) {
      const Molecule mol = uks ? methyl() : water();
      const auto basis = load_basis(mol, "def2-svp");
      Result res[2];
      for (int k = 0; k < 2; ++k) {
        Options o = ks(uks ? "r2scan" : "pbe", 3, uks);
        o.incremental_fock = k == 0;
        SCF scf(mol, basis, o);
        if (ri) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
        res[k] = scf.run();
        REQUIRE(res[k].converged);
      }
      const std::string what = std::string(ri ? "RI " : "stored ") + (uks ? "UKS r2scan methyl" : "RKS pbe water");
      MESSAGE(what, ": E(inc) - E(full) = ",
              res[0].energy - res[1].energy, ", iterations ", res[0].iterations, " / ", res[1].iterations);
      CHECK(std::abs(res[0].energy - res[1].energy) < 1e-9);
      if (ri) CHECK(res[0].iterations == res[1].iterations);
      else CHECK(std::abs(res[0].iterations - res[1].iterations) <= 1);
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

TEST_CASE("dft: functional names mean what pyscf 2.11 means by them, with and without '-' and '_'") {
  const std::vector<std::pair<std::string, std::vector<int>>> names = {
      {"PBE", {101, 130}}, {"BLYP", {106, 131}}, {"BP86", {106, 132}}, {"revPBE", {102, 130}}, {"RPBE", {117, 130}}, {"PW91", {109, 134}},
      {"PBEsol", {116, 133}}, {"OLYP", {110, 131}}, {"TPSS", {202, 231}}, {"revTPSS", {212, 241}}, {"SCAN", {263, 267}},
      {"rSCAN", {493, 494}}, {"r2SCAN", {497, 498}}, {"M06-L", {203, 233}}, {"M11-L", {226, 75}}, {"MN15-L", {260, 261}},
      {"PBE0", {406}}, {"B3PW91", {401}}, {"B3P86", {403}}, {"O3LYP", {404}}, {"X3LYP", {411}}, {"BHandHLYP", {436}}, {"B97-1", {408}},
      {"B97-2", {410}}, {"B97-3", {414}}, {"TPSSh", {457}}, {"SCAN0", {264, 267}}, {"r2SCANh", {659}}, {"r2SCAN0", {660}},
      {"r2SCAN50", {661}}, {"PW6B95", {451}}, {"M05", {438, 237}}, {"M05-2X", {439, 238}}, {"M06", {449, 235}}, {"M06-2X", {450, 236}},
      {"m062x", {450, 236}}, {"m06_2x", {450, 236}}, {"M06-HF", {444, 234}}, {"MN15", {268, 269}}, {"CAM-B3LYP", {433}},
      {"HSE03", {427}}, {"HSE06", {428}}, {"wB97", {463}}, {"wB97X", {464}}};
  for (const auto& [name, ids] : names) {
    CAPTURE(name);
    CHECK(dft::parse_functional(name).ids == ids);
  }
  CHECK(dft::parse_functional("M06-2X").alpha == doctest::Approx(0.54));
  CHECK(dft::parse_functional("M11").alpha == doctest::Approx(1.0));
  CHECK(dft::parse_functional("TPSS0").alpha == doctest::Approx(0.25));
  CHECK_THROWS_WITH_AS(dft::parse_functional("m06-3x"), doctest::Contains("m062x"), std::invalid_argument);
  CHECK_THROWS_AS(dft::parse_functional("wb97x-d"), std::invalid_argument);  // its dispersion would be missing
  for (const char* n : {"M06-2X", "m062x", "CAM-B3LYP", "TPSSh"}) CHECK_NOTHROW(d3_parameters(n, D3Damping::zero));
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
  // VV10: b and C are libxc's (xc_nlc_coef)
  const auto vv = dft::parse_functional("vv10"), wv = dft::parse_functional("wB97X-V"), wm = dft::parse_functional("wb97m-v"),
             bm = dft::parse_functional("b97m-v"), lc = dft::parse_functional("lc-vv10");
  CHECK(vv.vv10_b == doctest::Approx(5.9));
  CHECK(vv.vv10_C == doctest::Approx(0.0093));
  CHECK(vv.alpha + vv.beta == 0.0);
  CHECK(lc.vv10_b == doctest::Approx(6.3));
  CHECK(lc.vv10_C == doctest::Approx(0.0089));
  CHECK(lc.omega == doctest::Approx(0.45));
  for (const auto* f : {&wv, &wm, &bm}) {
    CHECK(f->vv10_b == doctest::Approx(6.0));
    CHECK(f->vv10_C == doctest::Approx(0.01));
    CHECK(!f->laplacian);
  }
  CHECK(wv.family == 1);
  CHECK(wv.omega == doctest::Approx(0.3));
  CHECK(wm.family == 2);
  CHECK(bm.family == 2);
  CHECK(bm.alpha + bm.beta == 0.0);
  CHECK(dft::parse_functional("pbe").vv10_b == 0.0);
  // the laplacian of the density: accepted since the AO second derivatives are evaluated
  CHECK(dft::parse_functional("mgga_x_br89").laplacian);
  CHECK(dft::parse_functional("r2scan-l").laplacian);
  CHECK(dft::parse_functional("scan-l").family == 2);
  CHECK(!dft::parse_functional("r2scan").laplacian);
  // still refused, with the reason in the message
  CHECK_THROWS_WITH_AS(dft::parse_functional("gga_xc_vv10,mgga_xc_b97m_v"), doctest::Contains("two VV10 components"), std::invalid_argument);
  CHECK_THROWS_WITH_AS(dft::parse_functional("hyb_gga_xc_camy_blyp"), doctest::Contains("Yukawa range separation not supported"),
                       std::invalid_argument);
  CHECK_THROWS_WITH_AS(dft::parse_functional("gga_x_lb"), doctest::Contains("not supported"), std::invalid_argument);  // no energy
  const Molecule mol = water();
  const auto basis = load_basis(mol, "sto-3g");
  CHECK_THROWS_WITH_AS(dft::XC(mol, basis, "vv10", 2, 1, 0, 0, 6), doctest::Contains("nl_grid_level"), std::invalid_argument);
  CHECK(dft::XC(mol, basis, "pbe", 2, 1).nl_grid().size() == 0);
  CHECK(dft::XC(mol, basis, "vv10", 4, 1).nl_grid().size() == dft::make_grid(mol, 2).size());  // default: two levels below
  CHECK(dft::XC(mol, basis, "vv10", 2, 1).nl_grid().size() == dft::make_grid(mol, 1).size());
  CHECK(dft::XC(mol, basis, "vv10", 2, 1, 0, 0, 3).nl_grid().size() == dft::make_grid(mol, 3).size());
}

TEST_CASE("dft: double hybrids outside dh_table are rejected, ordinary hybrids are not") {
  for (const char* name : {"dsd-blyp", "hyb_gga_xc_pwpb95", "xyg3"})
    CHECK_THROWS_AS(dft::parse_functional(name), std::invalid_argument);
  CHECK_NOTHROW(dft::parse_functional("b3lyp"));
  // since 2026-12-04 these are the SCF parts of double hybrids (tests/test_dh.cpp)
  for (const char* name : {"b2plyp", "B2GP-PLYP"}) CHECK(dft::parse_functional(name).double_hybrid());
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

// Issue #37: the SCF's first step takes the meta-GGA kernel as a secant from D to D + 0.1 step. Meta-GGA: response() with a
// secant is the central difference of evaluate() at D +- secant dD, forward the one between D + secant dD and D; LDA/GGA (libxc fxc) ignore it; < 0 is refused.
TEST_CASE("dft: XC response with a secant length (meta-GGA) and without effect for LDA/GGA") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = r.wfn.D[0].rows;
  Matrix dd(n, n);
  std::mt19937 rng(3);
  std::uniform_real_distribution<double> u(-1e-2, 1e-2);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) dd(i, j) = dd(j, i) = u(rng);
  const double t = 0.1;
  for (const char* method : {"r2scan", "pbe", "lda"}) {
    CAPTURE(method);
    dft::XC xc(mol, basis, method, 2, 1, 0);
    const std::vector<Matrix> D{r.wfn.D[0]}, dD{dd};
    std::vector<Matrix> local, sec, Vp, Vm;
    xc.response(D, dD, local);
    xc.response(D, dD, sec, t);
    if (std::string(method) == "r2scan") {
      std::vector<Matrix> Dp = D, Dm = D;
      la::axpy(Dp[0], t, dd), la::axpy(Dm[0], -t, dd);
      xc.evaluate(Dp, Vp);
      std::vector<Matrix> V0, fwd;
      for (const bool kept : {false, true}) {  // Vxc(D) evaluated, or kept from the last evaluate of an incremental object
        dft::XC x2(mol, basis, method, 2, 1, 100, 0, 0, kept);
        x2.evaluate(D, V0);
        x2.response(D, dD, fwd, t, nullptr, nullptr, nullptr, true);
        for (std::size_t i = 0; i < n * n; ++i) fwd[0].a[i] -= (Vp[0].a[i] - V0[0].a[i]) / t;
        CHECK(la::maxabs(fwd[0]) < 1e-11);
      }
      xc.evaluate(Dm, Vm);
      Matrix fd = Vp[0];
      la::axpy(fd, -1.0, Vm[0]);
      for (double& v : fd.a) v /= 2 * t;
      la::axpy(fd, -1.0, sec[0]);
      CHECK(la::maxabs(fd) < 1e-12);
      la::axpy(local[0], -1.0, sec[0]);
      CHECK(la::maxabs(local[0]) > 0.0);  // a different difference length is a different number
    } else {
      la::axpy(local[0], -1.0, sec[0]);
      CHECK(la::maxabs(local[0]) == 0.0);
    }
    CHECK_THROWS_AS(xc.response(D, dD, sec, -1.0), std::invalid_argument);
  }
}

// U10: the second-order solver passes dD = Co Y^T + Y Co^T with its factors; a meta-GGA then forms the density change on
// the grid from them (blocks wider than 2 no). Same response as from dD, restricted and for two spins of different width.
TEST_CASE("dft: meta-GGA XC response from orbital factors equals the response of their density change") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const Matrix& C = r.wfn.C[0];
  const std::size_t n = C.rows;
  std::mt19937 rng(5);
  std::uniform_real_distribution<double> u(-1e-2, 1e-2);
  auto factors = [&](std::size_t no, Matrix& Co, Matrix& Y) {
    Co = Matrix(n, no), Y = Matrix(n, no);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < no; ++j) Co(i, j) = C(i, j), Y(i, j) = u(rng);
    Matrix dD = la::gemm(Co, false, Y, true);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) dD(i, j) = dD(j, i) = dD(i, j) + dD(j, i);
    return dD;
  };
  for (const char* method : {"r2scan", "tpss"}) {
    CAPTURE(method);
    dft::XC xc(mol, basis, method, 2, 1, 0);
    REQUIRE(xc.analytic_kernel());
    for (int ns : {1, 2}) {
      CAPTURE(ns);
      std::vector<Matrix> D(ns, r.wfn.D[0]), Co(ns), Y(ns), dD(ns), full, fact;
      for (int s = 0; s < ns; ++s) dD[s] = factors(s == 0 ? 5 : 4, Co[s], Y[s]);
      xc.response(D, dD, full);
      xc.response(D, dD, fact, 0, &Co, &Y);
      for (int s = 0; s < ns; ++s) {
        const double scale = la::maxabs(full[s]);
        CHECK(scale > 1e-4);
        la::axpy(fact[s], -1.0, full[s]);
        CHECK(la::maxabs(fact[s]) < 1e-12 * scale);
      }
    }
  }
}

TEST_CASE("dft: XC response of many trials in occupied-orbital form equals the response of their density changes") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-tzvp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const Matrix& C = r.wfn.C[0];
  const std::size_t n = C.rows, nt = 11;
  std::vector<double> weight(n, 0.0);  // root of the diagonal of S^-1
  for (std::size_t g = 0; g < n; ++g) {
    for (std::size_t p = 0; p < C.cols; ++p) weight[g] += C(g, p) * C(g, p);
    weight[g] = std::sqrt(weight[g]);
  }
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(-1, 1);
  for (const char* method : {"svwn", "pbe", "b3lyp", "tpss", "r2scan"}) {
    CAPTURE(method);
    dft::XC xc(mol, basis, method, 1, 1, 0), xc4(mol, basis, method, 1, 4, 1000);
    for (std::size_t ns : {1, 2}) {
      CAPTURE(ns);
      std::vector<Matrix> D, Co, Y, dD(ns), dV, V, W;
      for (std::size_t s = 0; s < ns; ++s) {
        const std::size_t no = s == 0 ? 5 : 4;
        Co.emplace_back(n, no);
        for (std::size_t i = 0; i < n; ++i)
          for (std::size_t j = 0; j < no; ++j) Co[s](i, j) = C(i, j);
        D.push_back(la::gemm(Co[s], false, Co[s], true));
      }
      for (std::size_t t = 0; t < nt; ++t) {  // Y = C x random numbers up to 1; V in the MO basis
        for (std::size_t s = 0; s < ns; ++s) {
          Matrix x(C.cols, Co[s].cols);
          for (double& v : x.a) v = u(rng);
          Y.push_back(la::gemm(C, false, x, false));
          const Matrix d = la::gemm(Co[s], false, Y.back(), true);
          dD[s] = Matrix(n, n);
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) dD[s](i, j) = d(i, j) + d(j, i);
        }
        xc.response(D, dD, dV);
        for (std::size_t s = 0; s < ns; ++s) V.push_back(la::gemm(C, true, la::gemm(dV[s], false, Co[s], false), false));
      }
      double scale = 0;
      for (const Matrix& v : V) scale = std::max(scale, la::maxabs(v));
      CHECK(scale > 1e-3);
      const auto deviation = [&](const std::vector<Matrix>& A) {
        double d = 0;
        for (std::size_t q = 0; q < V.size(); ++q) {
          const Matrix a = la::gemm(C, true, A[q], false);
          for (std::size_t i = 0; i < V[q].a.size(); ++i) d = std::max(d, std::abs(a.a[i] - V[q].a[i]));
        }
        return d;
      };
      double dev[4];
      const double eps[4] = {0, 1e-10, 1e-8, 1e-6}, bound[4] = {1e-12 * scale, 1e-9, 1e-7, 1e-5};
      for (int e = 0; e < 4; ++e) {
        REQUIRE(xc.response_occ(D, Co, Y, W, eps[e], weight));
        REQUIRE(W.size() == nt * ns);
        dev[e] = deviation(W);
        CHECK(dev[e] < bound[e]);
        // the thread count, the kept AO values and the size of the buffers (one group of trials per pass) change no bit
        std::vector<Matrix> W4;
        for (double bytes : {256e6, 1.0}) {
          REQUIRE(xc4.response_occ(D, Co, Y, W4, eps[e], weight, bytes));
          for (std::size_t q = 0; q < W.size(); ++q) CHECK(W4[q].a == W[q].a);
        }
      }
      MESSAGE(std::string(method) << ", " << ns << " spin(s): largest element " << scale << ", deviation at eps 0 / 1e-10 / 1e-8 / 1e-6: "
                                  << dev[0] << " / " << dev[1] << " / " << dev[2] << " / " << dev[3]);
    }
  }
  // no analytic kernel: left to response(); inconsistent arguments
  std::vector<Matrix> W(1, Matrix(1, 1));
  const Matrix o(n, 5);
  CHECK_FALSE(dft::XC(mol, basis, "r2scan-l", 1, 1).response_occ({r.wfn.D[0]}, {o}, {o}, W));
  CHECK_FALSE(dft::XC(mol, basis, "vv10", 1, 1).response_occ({r.wfn.D[0]}, {o}, {o}, W));
  CHECK(W[0].rows == 1);
  dft::XC xc(mol, basis, "pbe", 1, 1);
  CHECK_THROWS_AS(xc.response_occ({r.wfn.D[0]}, {o}, {Matrix(n, 4)}, W), std::invalid_argument);
  CHECK_THROWS_AS(xc.response_occ({r.wfn.D[0]}, {o, o}, {o, o}, W), std::invalid_argument);
  CHECK_THROWS_AS(xc.response_occ({r.wfn.D[0]}, {o}, {o}, W, -1.0), std::invalid_argument);
  CHECK_THROWS_AS(xc.response_occ({r.wfn.D[0]}, {o}, {o}, W, 1e-8), std::invalid_argument);  // no scale
  // which route is estimated to be faster: many trials with few occupied orbitals, one trial, as many orbitals as functions
  CHECK(xc.response_occ_pays(20, 5, 1, 0, {}));
  CHECK_FALSE(xc.response_occ_pays(7, 5, 1, 0, {}));
  CHECK_FALSE(xc.response_occ_pays(8, n / 2, 1, 0, {}));
  CHECK_FALSE(xc.response_occ_pays(20, n, 1, 0, {}));
  CHECK_FALSE(dft::XC(mol, basis, "r2scan-l", 1, 1).response_occ_pays(20, 5, 1, 0, {}));
}

// ---- VV10 non-local correlation and laplacian-dependent meta-GGAs ----

namespace {

Options ks_nl(const char* method, int level, int nl) {
  Options o = ks(method, level);
  o.nl_grid_level = nl;
  return o;
}

Molecule argon(int n) {
  return n == 1 ? make_mol({{18, {0, 0, 0}}}) : make_mol({{18, {0, 0, 0}}, {18, {0, 0, 3.76}}});
}

double seconds_since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

}  // namespace

TEST_CASE("dft: VV10 and laplacian Vxc is the derivative of E_xc") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  const std::size_t n = basis.nbf();
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> u(-1, 1);
  auto random_sym = [&] {
    Matrix M(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = 0.01 * u(gen);
    return M;
  };
  // vv10: GGA + VV10; b97m-v: meta-GGA + VV10; r2scan-l, br89: the laplacian
  for (const char* method : {"vv10", "b97m-v", "r2scan-l", "mgga_x_br89,gga_c_pbe"})
    for (int ns : {1, 2}) {
      CAPTURE(method);
      CAPTURE(ns);
      dft::XC xc(mol, basis, method, 2, 0);
      std::vector<Matrix> D(ns, r.wfn.D[0]), dD;
      if (ns == 2) la::axpy(D[1], -0.1, r.wfn.D[0]);  // spin-polarised
      for (int s = 0; s < ns; ++s) dD.push_back(random_sym());
      std::vector<Matrix> V;
      const double E0 = xc.evaluate(D, V), Enl = xc.nl_energy();
      auto trace = [&](const std::vector<Matrix>& W) {
        double t = 0;
        for (int s = 0; s < ns; ++s) t += (ns == 1 ? 2.0 : 1.0) * la::dot(W[s], dD[s]);  // restricted: D is alpha
        return t;
      };
      // five-point derivative of f(h) at h = 0
      auto derivative = [&](auto&& f) {
        const double h = 1e-3;
        return (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h);
      };
      auto shifted = [&](double h) {
        std::vector<Matrix> Dh = D;
        for (int s = 0; s < ns; ++s) la::axpy(Dh[s], h, dD[s]);
        return Dh;
      };
      const double expect = trace(V), fd = derivative([&](double h) {
        std::vector<Matrix> Vh;
        return xc.evaluate(shifted(h), Vh);
      });
      MESSAGE(std::string(method), " nspin ", ns, ": E_xc ", E0, ", VV10 part ", Enl, ", finite difference ", fd, ", Tr(Vxc dD) ",
              expect, ", relative ", std::abs(fd - expect) / std::abs(expect));
      CHECK(std::abs(fd - expect) < 1e-6 * std::abs(expect));
      CHECK((Enl != 0.0) == (xc.functional().vv10_b != 0));
      if (std::string(method) != "vv10") continue;
      // The VV10 part alone, which is a small part of the sum above: libxc's gga_xc_vv10 is rPW86 exchange + PBE
      // correlation locally, so the difference to that functional on the same grid is the double integral.
      dft::XC local(mol, basis, "gga_x_rpw86,gga_c_pbe", 2, 0);
      std::vector<Matrix> Vl;
      const double El = local.evaluate(D, Vl);
      const double enl = trace(V) - trace(Vl), fnl = derivative([&](double h) {
        std::vector<Matrix> Vh;
        xc.evaluate(shifted(h), Vh);
        return xc.nl_energy();
      });
      MESSAGE("  VV10 alone: E - E(rPW86 + PBE) - E_nl = ", E0 - El - Enl, ", finite difference of E_nl ", fnl, ", Tr(V_nl dD) ", enl,
              ", relative ", std::abs(fnl - enl) / std::abs(enl));
      CHECK(std::abs(E0 - El - Enl) < 1e-12);
      CHECK(std::abs(fnl - enl) < 1e-6 * std::abs(enl));
    }
}

TEST_CASE("dft: VV10 does not depend on the thread count, and its response is the change of its potential") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (int ns : {1, 2}) {
    CAPTURE(ns);
    std::vector<Matrix> D(ns, r.wfn.D[0]), dD(ns, r.wfn.D[0]);
    if (ns == 2) la::axpy(D[1], -0.1, r.wfn.D[0]);
    la::axpy(dD[0], -0.5, la::gemm(r.wfn.D[0], false, r.wfn.D[0], false));  // any symmetric change
    dft::XC x1(mol, basis, "vv10", 2, 1), x8(mol, basis, "vv10", 2, 8);
    std::vector<Matrix> V1, V8, R1, Vp, Vm;
    const double e1 = x1.evaluate(D, V1), n1 = x1.nl_energy(), e8 = x8.evaluate(D, V8);
    double dv = 0, dr = 0, rmax = 0;
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < V1[s].a.size(); ++i) dv = std::max(dv, std::abs(V1[s].a[i] - V8[s].a[i]));
    x1.response(D, dD, R1);
    CHECK(x1.nl_energy() == n1);  // the response leaves the energy of the last evaluate in place
    // GGA + VV10 response (libxc kernel + central difference of the VV10 potential) against a central difference of Vxc
    const double h = 1e-4;
    std::vector<Matrix> Dp = D, Dm = D;
    for (int s = 0; s < ns; ++s) la::axpy(Dp[s], h, dD[s]), la::axpy(Dm[s], -h, dD[s]);
    x8.evaluate(Dp, Vp);
    x8.evaluate(Dm, Vm);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < V1[s].a.size(); ++i) {
        dr = std::max(dr, std::abs(R1[s].a[i] - (Vp[s].a[i] - Vm[s].a[i]) / (2 * h)));
        rmax = std::max(rmax, std::abs(R1[s].a[i]));
      }
    MESSAGE("nspin ", ns, ": E(1 thread) - E(8) = ", e1 - e8, ", max |dVxc| ", dv, ", response against the difference of Vxc ", dr,
            " of ", rmax);
    CHECK(std::abs(e1 - e8) < 1e-10);
    CHECK(dv < 1e-10);
    CHECK(dr < 1e-5 * rmax);
    // evaluate(.., incremental) keeps the VV10 potential for a small change of the density (energy to first order) and
    // makes a new one for a large one; without the VV10 part (nl_grid_level -1) the semi-local functional is left
    dft::XC xi(mol, basis, "vv10", 2, 8, 0, 0, 0, true), xl(mol, basis, "vv10", 2, 8, 0, 0, -1), loc(mol, basis, "gga_x_rpw86,gga_c_pbe", 2, 8);
    xi.evaluate(D, V8);
    double dmax = 0;
    for (const Matrix& d : dD) dmax = std::max(dmax, la::maxabs(d));
    for (const double step : {5e-6, 1e-3}) {
      std::vector<Matrix> Dn = D, Vn, Vi;
      for (int s = 0; s < ns; ++s) la::axpy(Dn[s], step / dmax, dD[s]);
      const double full = x8.evaluate(Dn, Vn), kept = xi.evaluate(Dn, Vi, true);
      double d = 0;
      for (int s = 0; s < ns; ++s)
        for (std::size_t i = 0; i < Vn[s].a.size(); ++i) d = std::max(d, std::abs(Vn[s].a[i] - Vi[s].a[i]));
      MESSAGE("step ", step, ": E ", kept - full, ", max |dVxc| ", d);
      CHECK(std::abs(kept - full) < 1e-10);
      CHECK(d < 1e-7);
      CHECK((d > 1e-10) == (step < 1e-5));
    }
    // the pairs in single precision, and a double evaluate that does not go on from them
    const double es = xi.evaluate(D, V8, true, true), ed = xi.evaluate(D, V8, true);
    MESSAGE("single precision: E ", es - e1);
    CHECK(es != ed);
    CHECK(std::abs(es - e1) < 1e-9);
    CHECK(std::abs(ed - e1) < 1e-12);
    CHECK(std::abs(xl.evaluate(D, V8) - loc.evaluate(D, V1)) < 1e-12);
  }
}

// pyscf 2.15.1 references of tools/gen_vv10_refs.py: RKS, exact J and K, XC grid (150, 974), VV10 grid (75, 302), both
// unpruned, conv_tol 1e-11. water: def2-SVP, the geometry of common.hpp; ar2, ar: def2-TZVP, Ar2 at 3.76 angstrom
// (0: not run). ar2_fine, ar_fine: the same on the XC grid (200, 1454), which tells grid error from the rest.
struct VvRef {
  const char* method;
  double water, ar2, ar, ar2_fine, ar_fine;
};
static const VvRef kVvRef[] = {{"vv10", -76.4497606585, -1055.7150305733, -527.8572342727, -1055.7150304831, -527.8572342725},
                               {"wb97x-v", -76.3289843693, -1054.9183009809, -527.4588744357, -1054.9183009336, -527.4588744357},
                               {"b97m-v", -76.3299902417, -1054.7959011949, -527.3977359775, -1054.7959011724, -527.3977359775},
                               {"wb97m-v", -76.3254790441, 0, 0, 0, 0},
                               {"lc-vv10", -76.2777766699, 0, 0, 0, 0}};

TEST_CASE("dft: VV10 water energies against pyscf, a pure functional and a range-separated hybrid") {
  // grid level 4, VV10 on level 2 (the default for level 4). Measured 2026-12-01: vv10 -1.3e-7, wb97x-v -1.2e-7 Eh;
  // on level 5 / VV10 level 3 (slow case below) -2.3e-8 and +4e-10: what is left here is the XC grid.
  for (const VvRef& ref : kVvRef) {
    if (std::string(ref.method) != "vv10" && std::string(ref.method) != "wb97x-v") continue;
    CAPTURE(ref.method);
    const Result r = run(water(), "def2-svp", ks(ref.method, 4));
    char line[160];
    std::snprintf(line, sizeof line, "water %s grid 4, VV10 grid 2: E = %.10f, - pyscf = %+.2e, E_xc %.8f, %d iterations", ref.method,
                  r.energy, r.energy - ref.water, r.components.at("xc"), r.iterations);
    MESSAGE(line);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - ref.water) < 5e-7);
  }
}

TEST_CASE("dft: VV10 energy of one density over the VV10 grid levels, against pyscf") {
  // pyscf, VV10 energy of its converged water/def2-SVP VV10 density (E = -76.4497606585) on unpruned VV10 grids:
  // (50, 194) 0.0436298679, (75, 302) 0.0436298980, (99, 590) 0.0436298898, (150, 974) 0.0436298954; SG1-pruned
  // (50, 194), pyscf's default, 0.0436298311. Both programs scatter by 1e-8 Eh on their finer grids.
  const double pyscf = 0.0436298954;
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, ks("vv10", 4));
  const Result r = scf.run();
  REQUIRE(r.converged);
  double e[4] = {0, 0, 0, 0};
  for (int nl = 1; nl <= 3; ++nl) {
    const auto t = std::chrono::steady_clock::now();
    dft::XC xc(mol, basis, "vv10", 1, 0, 0, 0, nl);  // the local part does not matter here: coarsest grid
    std::vector<Matrix> V;
    xc.evaluate({r.wfn.D[0]}, V);
    e[nl] = xc.nl_energy();
    char line[160];
    std::snprintf(line, sizeof line, "VV10 grid level %d (%zu points): E_nl = %.10f, - pyscf = %+.2e, %.2f s", nl, xc.nl_grid().size(),
                  e[nl], e[nl] - pyscf, seconds_since(t));
    MESSAGE(line);
  }
  // measured: +4.7e-7, -1.1e-8, -6.6e-9 (level 4, 67372 points, 2.5 s: -7.5e-9)
  CHECK(std::abs(e[1] - pyscf) < 2e-6);
  CHECK(std::abs(e[2] - pyscf) < 5e-8);
  CHECK(std::abs(e[3] - pyscf) < 5e-8);
}

TEST_CASE("dft: UKS equals RKS for VV10 and laplacian functionals") {
  for (const char* method : {"vv10", "b97m-v", "r2scan-l"}) {
    CAPTURE(method);
    const Result a = run(water(), "def2-svp", ks(method, 3)), b = run(water(), "def2-svp", ks(method, 3, true));
    CHECK(a.converged);
    CHECK(b.converged);
    char line[160];
    std::snprintf(line, sizeof line, "water %s grid 3: RKS %.10f in %d iterations, UKS - RKS = %+.2e", method, a.energy, a.iterations,
                  b.energy - a.energy);
    MESSAGE(line);
    CHECK(std::abs(a.energy - b.energy) < 1e-8);
  }
}

// E_xc of the HF density of water (def2-SVP, E = -75.9609698336 in both programs) from the libxc inside pyscf 2.15.1
// (7.1.2), called with pyscf's density, gradient, laplacian and tau on its unpruned grids (tools/gen_vv10_refs.py lapl;
// pyscf itself refuses laplacian-dependent functionals). (99, 590) | (150, 974):
//   r2scan-l  -9.3559021304 | -9.3558792249    scan-l  -9.3643189500 | -9.3642989804    mgga_x_br89  -9.1161418761 | -9.1161418005
// DUSK on levels 3 | 4 | 5 (2026-12-01):
//   r2scan-l  -9.3559138794 | -9.3558844541 | -9.3558818413     scan-l  -9.3635644306 | -9.3643783662 | -9.3642869138
//   mgga_x_br89  -9.1161418078 | -9.1161412891 | -9.1161417810
// Becke-Roussel agrees to 2e-8 Eh: the laplacian of the density and its use are right. r2SCAN-L (2.6e-6) and SCAN-L
// (1.2e-5) are limited by the grids of both sides: pyscf's own two grids differ by 2.3e-5 and 2.0e-5 for them.
struct LaplRef {
  const char* method;
  double exc, tol4, tol5;
};
static const LaplRef kLaplRef[] = {{"mgga_x_br89", -9.1161418005, 2e-6, 1e-7}, {"r2scan-l", -9.3558792249, 2e-5, 1e-5},
                                   {"scan-l", -9.3642989804, 3e-4, 5e-5}};

static void compare_laplacian(int level) {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  for (const LaplRef& ref : kLaplRef) {
    CAPTURE(ref.method);
    dft::XC xc(mol, basis, ref.method, level, 0), cached(mol, basis, ref.method, level, 0, 4000);
    std::vector<Matrix> V, Vc;
    const double e = xc.evaluate({hf.wfn.D[0]}, V);
    cached.evaluate({hf.wfn.D[0]}, Vc);  // fills the AO cache (values, gradients, laplacians)
    const double ec = cached.evaluate({hf.wfn.D[0]}, Vc);
    double dv = 0;
    for (std::size_t i = 0; i < V[0].a.size(); ++i) dv = std::max(dv, std::abs(V[0].a[i] - Vc[0].a[i]));
    char line[200];
    std::snprintf(line, sizeof line, "E_xc[%s](HF density), grid %d: %.10f, - libxc on pyscf's (150, 974) grid = %+.2e; cached - not = %.1e, max |dVxc| %.1e",
                  ref.method, level, e, e - ref.exc, ec - e, dv);
    MESSAGE(line);
    CHECK(cached.ao_cache_bytes() > 0);
    CHECK(std::abs(ec - e) < 1e-10);
    CHECK(dv < 1e-10);
    CHECK(std::abs(e - ref.exc) < (level == 5 ? ref.tol5 : ref.tol4));
  }
}

TEST_CASE("dft: laplacian meta-GGA E_xc of the HF density against libxc on pyscf's grid") { compare_laplacian(4); }
TEST_CASE("slow-dft: laplacian meta-GGA E_xc of the HF density against libxc on pyscf's grid, level 5") { compare_laplacian(5); }

// AG1: XC::hessian_displaced (five-point differences of the analytic gradient and Vxc in the shell centres; with the
// grid response the path of the laplacian meta-GGAs) on the fixed grid against the analytic second derivatives where
// both exist, restricted and unrestricted; for the laplacian functionals (grid response) the step dependence
TEST_CASE("dft: XC second derivatives by displaced shells equal the analytic ones (PBE, TPSS; restricted, unrestricted); laplacian step study") {
  const Molecule mol = water();
  const auto basis = load_basis(mol, "def2-svp");
  SCF scf(mol, basis, tight());
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const std::size_t n = basis.nbf();
  const Matrix Da = hf.wfn.D[0];
  Matrix Db = Da;
  for (double& v : Db.a) v *= 0.8;  // a spin-polarised density
  const auto mdiff = [](const std::vector<double>& a, const std::vector<double>& b) {
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
  };
  const auto vdiff = [&](const std::vector<Matrix>& a, const std::vector<Matrix>& b) {
    double d = 0;
    for (std::size_t k = 0; k < a.size(); ++k) d = std::max(d, mdiff(a[k].a, b[k].a));
    return d;
  };
  for (const char* method : {"pbe", "tpss"}) {
    CAPTURE(method);
    dft::XC xc(mol, basis, method, 2, 0, 200);
    std::vector<double> Ha(81, 0.0), Hd(81, 0.0), Hu(81, 0.0), Hud(81, 0.0);
    std::vector<Matrix> Va(9, Matrix(n, n)), Vd = Va, Wa = Va, Wb = Va, Ua = Va, Ub = Va;
    std::vector<Matrix> V0, V1;
    const double e0 = xc.evaluate({Da}, V0);
    xc.hessian(mol, Da, 1e9, Ha, Va);
    xc.hessian_displaced(mol, {Da}, Hd, Vd, nullptr, 1e-5);  // small step: TPSS's O(h^4) term on the oxygen is 3e-5 at 1e-4
    xc.hessian_unrestricted(mol, Da, Db, 1e9, Hu, Wa, Wb);
    xc.hessian_displaced(mol, {Da, Db}, Hud, Ua, &Ub, 1e-5);
    const double e1 = xc.evaluate({Da}, V1, true);  // the state after hessian_displaced is that of the undisplaced shells
    MESSAGE(std::string(method) << ": restricted max |dH| " << mdiff(Ha, Hd) << " (max |H| " << mdiff(Ha, std::vector<double>(81, 0.0)) << "), max |dVx| "
                   << vdiff(Va, Vd) << "; unrestricted " << mdiff(Hu, Hud) << ", " << vdiff(Wa, Ua) << ", " << vdiff(Wb, Ub)
                   << "; E_xc and Vxc after: " << std::abs(e1 - e0) << ", " << vdiff(V0, V1));
    CHECK(mdiff(Ha, Hd) < 1e-7);
    CHECK(vdiff(Va, Vd) < 1e-7);
    CHECK(mdiff(Hu, Hud) < 1e-7);
    CHECK(std::max(vdiff(Wa, Ua), vdiff(Wb, Ub)) < 1e-7);
    CHECK(std::abs(e1 - e0) < 1e-12);
    CHECK(vdiff(V0, V1) < 1e-10);
  }
  for (const char* method : {"mgga_x_br89,gga_c_pbe", "r2scan-l", "scan-l"}) {
    CAPTURE(method);
    dft::XC xc(mol, basis, method, 3, 0);
    std::vector<double> H[3];
    std::vector<Matrix> V[3];
    const double steps[3] = {1e-4, 5e-5, 2e-4};
    for (int k = 0; k < 3; ++k) {
      H[k].assign(81, 0.0), V[k].assign(9, Matrix(n, n));
      xc.hessian_displaced(mol, {Da}, H[k], V[k], nullptr, steps[k], true);
    }
    std::vector<double> Hr(81, 0.0);
    std::vector<Matrix> Vr(9, Matrix(n, n));
    xc.hessian(mol, Da, 1e9, Hr, Vr);  // the laplacian path of hessian(): hessian_displaced with the grid response, step 1e-4
    MESSAGE(std::string(method) << ": max |H(1e-4) - H(5e-5)| " << mdiff(H[0], H[1]) << ", - H(2e-4) " << mdiff(H[0], H[2]) << "; Vx "
                   << vdiff(V[0], V[1]) << ", " << vdiff(V[0], V[2]));
    CHECK(mdiff(H[0], Hr) == 0.0);
    CHECK(vdiff(V[0], Vr) == 0.0);
    // measured (grid 3): H 3.4e-9 (BR89), 3.9e-10 (r2SCAN-L), 9.1e-10 (SCAN-L) between 1e-4 and 5e-5, Vx <= 5.6e-8; the
    // step 2e-4 is 2.7e-6 / 5.4e-6 off for SCAN-L and r2SCAN-L. On the fixed grid the same study gave 1.2e-4 (r2SCAN-L,
    // SCAN-L): the grid moving with the atoms takes the steep core region along
    CHECK(mdiff(H[0], H[1]) < 1e-7);
    CHECK(vdiff(V[0], V[1]) < 1e-6);
  }
}

TEST_CASE("slow-dft: VV10 water energies against pyscf over the grid levels, five functionals") {
  // Measured 2026-12-01, DUSK - pyscf on (grid 3, VV10 1) | (4, 2) | (5, 3):
  //   vv10 +3.0e-7 | -1.3e-7 | -2.3e-8     wb97x-v +3.7e-7 | -1.2e-7 | +4e-10     wb97m-v +7.7e-8 | -9.1e-8 | -3.6e-9
  //   lc-vv10 +3.3e-7 | -1.1e-7 | +6.2e-9  b97m-v +4.2e-7 | -4.1e-7 | -1.3e-7
  // B97M-V is the one that moves with the XC grid on both sides: pyscf -76.3299895815 on (99, 590),
  // -76.3299902417 on (150, 974), -76.3299903630 on (200, 1454): DUSK level 5 is 4e-9 from the last.
  const std::pair<int, int> grids[] = {{3, 0}, {4, 0}, {5, 3}};
  const double tol[] = {2e-6, 1e-6, 5e-8};
  for (const VvRef& ref : kVvRef)
    for (int g = 0; g < 3; ++g) {
      CAPTURE(ref.method);
      CAPTURE(grids[g].first);
      const auto t = std::chrono::steady_clock::now();
      const Result r = run(water(), "def2-svp", ks_nl(ref.method, grids[g].first, grids[g].second));
      char line[200];
      std::snprintf(line, sizeof line, "water %-8s grid %d, VV10 grid %d: E = %.10f, - pyscf = %+.2e, %d iterations, %.1f s", ref.method,
                    grids[g].first, grids[g].second ? grids[g].second : dft::nl_grid_default(grids[g].first), r.energy,
                    r.energy - ref.water, r.iterations, seconds_since(t));
      MESSAGE(line);
      CHECK(r.converged);
      CHECK(std::abs(r.energy - ref.water) < (g == 2 && std::string(ref.method) == "b97m-v" ? 3e-7 : tol[g]));
    }
}

TEST_CASE("slow-dft: VV10 Ar2 interaction energy against pyscf over the grid levels") {
  const std::pair<int, int> grids[] = {{3, 0}, {4, 0}, {5, 3}};
  for (const VvRef& ref : kVvRef) {
    if (ref.ar2 == 0) continue;
    const double ie = ref.ar2 - 2 * ref.ar, ie_fine = ref.ar2_fine - 2 * ref.ar_fine;
    char head[200];
    std::snprintf(head, sizeof head, "Ar2 %s, pyscf: interaction %.10f on (150, 974), %.10f on (200, 1454)", ref.method, ie, ie_fine);
    MESSAGE(head);
    for (int g = 0; g < 3; ++g) {
      CAPTURE(ref.method);
      CAPTURE(grids[g].first);
      const auto t = std::chrono::steady_clock::now();
      const Options o = ks_nl(ref.method, grids[g].first, grids[g].second);
      const Result d = run(argon(2), "def2-tzvp", o), a = run(argon(1), "def2-tzvp", o);
      const double e = d.energy - 2 * a.energy;
      char line[260];
      std::snprintf(line, sizeof line,
                    "  grid %d, VV10 grid %d: E(Ar2) %.10f (%+.2e), E(Ar) %.10f (%+.2e), interaction %.10f (%+.2e; fine %+.2e), %.1f s",
                    grids[g].first, grids[g].second ? grids[g].second : dft::nl_grid_default(grids[g].first), d.energy,
                    d.energy - ref.ar2, a.energy, a.energy - ref.ar, e, e - ie, e - ie_fine, seconds_since(t));
      MESSAGE(line);
      CHECK(d.converged);
      CHECK(a.converged);
      if (g < 2) continue;
      CHECK(std::abs(a.energy - ref.ar_fine) < 1e-7);
      CHECK(std::abs(d.energy - ref.ar2_fine) < 2e-7);
      CHECK(std::abs(e - ie_fine) < 1e-7);
    }
  }
}
