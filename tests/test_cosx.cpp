// COSX (semi-numerical exchange, src/cosx): pyscf sgX on its own grid, the error against exact K, builder properties.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "cosx/cosx.hpp"
#include "dusk/ecp.hpp"
#include "dusk/mp2.hpp"
#include "dusk/tddft.hpp"
#include "dft/grid.hpp"
#include "integrals/jk.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

#include "ref/cosx_pyscf.inc"

struct PointSet {
  std::vector<double> xyz, w;
};

// tests/ref/cosx_water_grid.txt (tools/gen_cosx_refs.py): pyscf's sgX grid of water, x y z w in bohr
PointSet pyscf_grid() {
  std::ifstream in(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "cosx_water_grid.txt");
  REQUIRE(in.good());
  PointSet g;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream s(line);
    double x, y, z, w;
    s >> x >> y >> z >> w;
    REQUIRE(!s.fail());
    g.xyz.insert(g.xyz.end(), {x, y, z});
    g.w.push_back(w);
  }
  return g;
}

// SCF::set_jk_builder callback: COSX K on the given points, exact (integral-direct) J
JKCallback cosx_hook(const bite::Basis& basis, const Options& o, const PointSet& g) {
  Options e = o;
  e.jk = JKMethod::Direct;
  auto jk = std::make_shared<CosxBuilder>(basis, g.xyz, g.w, o, 0.0, make_jk(basis, nullptr, e));
  return [jk](const Matrix* D, int nd, Matrix* J, Matrix* K) {
    std::vector<Matrix> d(D, D + nd), j, k;
    jk->build(d, &j, K ? &k : nullptr);
    for (int s = 0; s < nd; ++s) {
      J[s] = j[s];
      if (K) K[s] = k[s];
    }
  };
}

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) m = std::max(m, std::abs(A.a[i] - B.a[i]));
  return m;
}

Matrix transpose(const Matrix& A) {
  Matrix t(A.cols, A.rows);
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < A.cols; ++j) t(j, i) = A(i, j);
  return t;
}

Matrix random_matrix(std::size_t n, std::mt19937& rng, bool symmetric) {
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  Matrix m(n, n);
  for (double& x : m.a) x = u(rng);
  if (symmetric)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) m(i, j) = m(j, i);
  return m;
}

}  // namespace

TEST_CASE("cosx: HF and B3LYP energies against pyscf sgx on its grid, water def2-SVP, overlap fit on and off") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  const PointSet g = pyscf_grid();
  REQUIRE(g.w.size() == 2158);
  Options o = tight();
  o.convergence.energy = 1e-10;
  Options ox = o;
  ox.jk = JKMethod::Direct;
  const double hf_exact = SCF(mol, basis, ox).run().energy;
  CHECK(std::abs(hf_exact - cosx_ref_hf_exact) <= 1e-9);  // same basis and geometry as pyscf
  ox.method = o.method = "b3lyp";
  const double b3_exact = SCF(mol, basis, ox).run().energy;
  for (bool fit : {true, false}) {
    o.cosx_overlap_fit = fit;
    o.method = "hf";
    SCF hf(mol, basis, o);
    hf.set_jk_builder(cosx_hook(basis, o, g));
    const Result r = hf.run();
    o.method = "b3lyp";
    SCF b3(mol, basis, o);
    b3.set_jk_builder(cosx_hook(basis, o, g));
    const Result rb = b3.run();
    const double ref_hf = fit ? cosx_ref_hf_fit : cosx_ref_hf_nofit, ref_b3 = fit ? cosx_ref_b3lyp_fit : cosx_ref_b3lyp_nofit;
    MESSAGE("overlap fit ", fit, ": HF ", r.energy, " - pyscf ", r.energy - ref_hf, " (COSX - exact ", r.energy - hf_exact,
            "); B3LYP COSX - exact ", rb.energy - b3_exact, " - pyscf's ", rb.energy - b3_exact - ref_b3);
    CHECK(r.converged);
    CHECK(rb.converged);
    CHECK(std::abs(r.energy - ref_hf) <= 1e-8);
    CHECK(std::abs(rb.energy - b3_exact - ref_b3) <= 1e-8);
  }
}

TEST_CASE("slow-cosx: error against exact K shrinks with the grid, water levels 1-5 HF and B3LYP, alanine levels 1-2 HF, def2-SVP") {
  // E(COSX) - E(exact K) is not monotonic in the level (water HF: level 4 above level 3; alanine HF: level 3, 4e-6,
  // above level 2, 2e-7; 2026-12-18), so the checks compare levels far apart. Alanine levels 3-5 take minutes, alanine
  // B3LYP (1.7e-5 / 4.0e-8 at levels 1 / 2) is left out: cfg B (GCC + OpenBLAS) took 470 s for this suite with it.
  const std::filesystem::path geom = std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom";
  for (const char* name : {"water", "alanine"}) {
    const Molecule mol = read_xyz(geom / (std::string(name) + ".xyz"));
    const bite::Basis basis = load_basis(mol, "def2-svp");
    const bool small = std::string(name) == "water";
    for (const char* method : {"hf", "b3lyp"}) {
      if (!small && std::string(method) != "hf") continue;
      Options o = tight();
      o.method = method;
      const double e0 = SCF(mol, basis, o).run().energy;
      o.jk = JKMethod::COSX;
      double err[6] = {};
      for (int level = 1; level <= (small ? 5 : 2); ++level) {
        o.cosx_grid_level = level;
        const Result r = SCF(mol, basis, o).run();
        CHECK(r.converged);
        err[level] = r.energy - e0;
        MESSAGE(std::string(name), " ", std::string(method), " level ", level, ": E(COSX) - E(exact) ", err[level]);
      }
      // measured: water HF 1.3e-6 / 2.5e-7 / 6.6e-8 / 1.0e-7 / 1.0e-10, B3LYP 4.7e-7 / 4.9e-8 / 1.3e-8 / 2.1e-8 / 4.9e-12;
      // alanine HF 8.6e-5 / 2.0e-7
      CHECK(std::abs(err[1]) <= (small ? 3e-6 : 2e-4));
      CHECK(std::abs(err[2]) <= (small ? 5e-7 : 5e-7));
      CHECK(std::abs(err[2]) < 0.25 * std::abs(err[1]));
      if (small) {
        CHECK(std::abs(err[3]) < 0.5 * std::abs(err[1]));
        CHECK(std::abs(err[5]) <= 1e-9);
      }
    }
  }
}

TEST_CASE("cosx: builder is linear, K symmetric, non-symmetric K transposes, J exact, UHF of a closed shell is RHF") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.jk = JKMethod::COSX;
  const std::size_t n = basis.nbf();
  const auto cx = make_jk(basis, nullptr, o, 0.0, &mol);
  REQUIRE(dynamic_cast<CosxBuilder*>(cx.get()));
  Options od = o;
  od.jk = JKMethod::Direct;
  const auto ex = make_jk(basis, nullptr, od);
  // without the molecule: the four-index builder
  CHECK(dynamic_cast<CosxBuilder*>(make_jk(basis, nullptr, o).get()) == nullptr);

  std::mt19937 rng(7);
  const Matrix D1 = random_matrix(n, rng, true), D2 = random_matrix(n, rng, true), N = random_matrix(n, rng, false);
  std::vector<Matrix> J, K, Jx, Kx, K12;
  cx->build({D1, D2}, &J, &K);
  ex->build({D1, D2}, &Jx, &Kx);
  CHECK(max_diff(J[0], Jx[0]) <= 1e-12);
  CHECK(max_diff(K[0], transpose(K[0])) == 0.0);
  MESSAGE("random density: max |K(COSX) - K(exact)| ", max_diff(K[0], Kx[0]), ", max |K| ", la::maxabs(Kx[0]));
  Matrix L = D1;
  for (std::size_t i = 0; i < L.a.size(); ++i) L.a[i] = 0.3 * D1.a[i] - 1.7 * D2.a[i];
  cx->build({L}, nullptr, &K12);
  Matrix Kl = K[0];
  for (std::size_t i = 0; i < Kl.a.size(); ++i) Kl.a[i] = 0.3 * K[0].a[i] - 1.7 * K[1].a[i];
  // linear up to the density screening of bite's contraction (|A| |F| < integral_threshold dropped): 5.7e-12 measured
  CHECK(max_diff(K12[0], Kl) <= 1e-10);
  // non-symmetric: K[N]^T = K[N^T]; a symmetric density gives build()'s K
  std::vector<Matrix> Kn, Knt, Ks;
  cx->build_nonsymmetric({N}, nullptr, &Kn);
  cx->build_nonsymmetric({transpose(N)}, nullptr, &Knt);
  cx->build_nonsymmetric({D1}, nullptr, &Ks);
  CHECK(max_diff(transpose(Kn[0]), Knt[0]) <= 1e-13 * la::maxabs(Kn[0]));
  CHECK(max_diff(Ks[0], K[0]) <= 1e-13 * la::maxabs(K[0]));

  const Result rhf = SCF(mol, basis, o).run();
  Options ou = o;
  ou.reference = Reference::Unrestricted;
  const Result ruhf = SCF(mol, basis, ou).run();
  CHECK(rhf.converged);
  CHECK(ruhf.converged);
  CHECK(std::abs(ruhf.energy - rhf.energy) <= 1e-9);
  // second-order steps (response products through the COSX builder) reach the DIIS energy
  Options o2 = o;
  o2.second_order = SecondOrder::On;
  const Result r2 = SCF(mol, basis, o2).run();
  CHECK(r2.converged);
  CHECK(std::abs(r2.energy - rhf.energy) <= 3e-9);  // the DIIS run takes its last density changes from the coarse grid
}

TEST_CASE("cosx: range-separated exchange (wB97X) and RI-J with COSX, water def2-SVP; refusals") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  for (const char* m : {"wb97x", "hyb_gga_xc_hse06"}) {  // both ranges, the short one alone
    o.method = m;
    o.jk = JKMethod::Auto;
    const double e0 = SCF(mol, basis, o).run().energy;
    o.jk = JKMethod::COSX;
    o.cosx_grid_level = 2;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    MESSAGE(m, " level 2: E(COSX) - E(exact) ", r.energy - e0);
    CHECK(r.converged);
    CHECK(std::abs(r.energy - e0) <= 1e-4);
    CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
    std::vector<Matrix> full, sr, both;  // one pass over the grid against two
    const std::vector<Matrix> D{r.wfn.D[0]};
    make_cosx(mol, basis, nullptr, o, 0.0)->build(D, nullptr, &full);
    make_cosx(mol, basis, nullptr, o, -0.3)->build(D, nullptr, &sr);
    make_cosx(mol, basis, nullptr, o, 0.0, nullptr, nullptr, nullptr, nullptr, {0.2, 0.8, 0.3})->build(D, nullptr, &both);
    la::axpy(both[0], -0.2, full[0]), la::axpy(both[0], -0.8, sr[0]);
    CHECK(la::maxabs(both[0]) <= 1e-9);
  }

  // RI-J + COSX K against RI-J + exact K is the COSX error alone: equal to the four-index-J case within the RI error
  Options h = tight();
  const double hf0 = SCF(mol, basis, h).run().energy;
  h.jk = JKMethod::COSX;
  h.cosx_grid_level = 2;
  SCF hf(mol, basis, h);
  const Result rh = hf.run();
  CHECK_THROWS_AS(mp2(hf, rh), std::invalid_argument);
  SCF hri(mol, basis, h);
  hri.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const Result rri = hri.run();
  MESSAGE("HF level 2: COSX ", rh.energy - hf0, ", RI-J + COSX ", rri.energy - hf0);
  CHECK(rri.converged);
  CHECK(std::abs(rri.energy - rh.energy) <= 1e-4);

  // a host J/K builder would bypass COSX: refused as for RI
  SCF hooked(mol, basis, h);
  hooked.set_jk_builder([](const Matrix*, int, Matrix*, Matrix*) {});
  CHECK_THROWS_AS(hooked.run(), std::invalid_argument);
  h.cosx_grid_level = 6;
  CHECK_THROWS_AS(SCF(mol, basis, h).run(), std::invalid_argument);
}

// TDDFT with exact K and with COSX K (default overlap fit) on water def2-SVP: Davidson TDA and RPA, 3 roots; `relaxed`
// adds the Z-vector solve to the RPA run
static void tddft_against_exact(const std::string& method, bool relaxed) {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options ox = tight();
  ox.method = method;
  Options o = ox;
  o.jk = JKMethod::COSX;
  SCF sx(mol, basis, ox), sc(mol, basis, o);
  const Result rx = sx.run(), rc = sc.run();
  REQUIRE(rc.converged);
  for (TDKind kind : {TDKind::TDA, TDKind::RPA}) {
    TDOptions t;
    t.nroots = 3;
    t.kind = kind;
    t.solver = TDSolver::Davidson;
    t.relaxed = relaxed && kind == TDKind::RPA;
    const TDResult ex = tddft(sx, rx, t);
    TDResult cr;
    REQUIRE_NOTHROW(cr = tddft(sc, rc, t));
    REQUIRE(cr.states.size() == 3);
    MESSAGE(method, (kind == TDKind::TDA ? " TDA" : " RPA"), ": Davidson iterations ", cr.iterations, " (exact K ",
            ex.iterations, "), w1 COSX - exact ", cr.states[0].energy - ex.states[0].energy);
    // measured 2026-12-18: |w(COSX) - w(exact)| <= 4.3e-6 Eh (level 1), iterations as with exact K
    for (int k = 0; k < 3; ++k) CHECK(std::abs(cr.states[k].energy - ex.states[k].energy) <= 5e-5);
    CHECK(cr.iterations <= ex.iterations + 3);
  }
}

TEST_CASE("cosx: response products are self-adjoint; TDDFT Davidson and Z-vector converge, water def2-SVP HF") {
  // The overlap-fitted K is not self-adjoint (sum D1 . K[D2] - sum D2 . K[D1] about 5e-4 of it on pyscf's water grid),
  // which left the Davidson unconverged after 100 iterations; response mode drops the fit (P = 1, exactly self-adjoint).
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.jk = JKMethod::COSX;
  const auto cx = make_jk(basis, nullptr, o, 0.0, &mol);
  std::mt19937 rng(11);
  const std::size_t n = basis.nbf();
  const Matrix D1 = random_matrix(n, rng, true), D2 = random_matrix(n, rng, true);
  auto asym = [&]() {
    std::vector<Matrix> K;
    cx->build({D1, D2}, nullptr, &K);
    return std::abs(la::dot(D1, K[1]) - la::dot(D2, K[0])) / std::abs(la::dot(D1, K[1]));
  };
  const double fitted = asym();
  double response = 0;
  {
    const ResponseModeScope rm{cx.get()};
    response = asym();
  }
  MESSAGE("relative asymmetry of K: fitted ", fitted, ", response mode ", response);
  CHECK(fitted > 1e-8);  // the reason for response mode
  CHECK(response <= 1e-12);
  CHECK(std::abs(asym() - fitted) == 0.0);  // the scope restores the fitted K
  tddft_against_exact("hf", true);
}

TEST_CASE("slow-cosx: TDDFT Davidson and Z-vector with COSX products, water def2-SVP B3LYP") {
  tddft_against_exact("b3lyp", true);
}

TEST_CASE("cosx: grid schedule ends on the final grid (energy and TDA roots of level 1 alone); coarse K only on request") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  o.jk = JKMethod::COSX;  // cosx_grid_schedule on by default
  Options off = o;
  off.cosx_grid_schedule = false;
  // the builder: K of the coarse grid while set_low_precision(true) holds, for build() only
  const auto cx = make_jk(basis, nullptr, o, 0.0, &mol);
  const auto* c = dynamic_cast<const CosxBuilder*>(cx.get());
  REQUIRE(c);
  REQUIRE(c->coarse());
  CHECK(c->coarse()->npoints() < c->npoints());
  MESSAGE("points: level 1 ", c->npoints(), ", coarse ", c->coarse()->npoints(), "; grid overlap eigenvalues relative to S ",
          c->fit_eigen()[0], " .. ", c->fit_eigen()[1]);
  CHECK(c->fit_eigen()[0] > 0.9);
  CHECK(c->fit_eigen()[1] < 1.1);
  std::mt19937 rng(5);
  const Matrix D = random_matrix(basis.nbf(), rng, true);
  std::vector<Matrix> K0, Kc, Kn, K1;
  cx->build({D}, nullptr, &K0);
  CHECK(cx->set_low_precision(true));
  cx->build({D}, nullptr, &Kc);
  cx->build_nonsymmetric({D}, nullptr, &Kn);
  CHECK_FALSE(cx->set_low_precision(false));
  cx->build({D}, nullptr, &K1);
  MESSAGE("random density: max |K(coarse) - K(level 1)| ", max_diff(Kc[0], K0[0]), ", max |K| ", la::maxabs(K0[0]));
  CHECK(max_diff(Kc[0], K0[0]) > 0);
  CHECK(max_diff(Kc[0], K0[0]) <= 1e-2 * la::maxabs(K0[0]));
  CHECK(max_diff(Kn[0], K0[0]) <= 1e-13 * la::maxabs(K0[0]));
  CHECK(max_diff(K1[0], K0[0]) == 0.0);
  CHECK_FALSE(make_jk(basis, nullptr, off, 0.0, &mol)->set_low_precision(true));

  // potentials of the coarse grid kept between builds: the K of builds without them, within the given memory
  for (std::size_t mb : {1000, 1}) {
    const auto kept = make_jk(basis, nullptr, o, 0.0, &mol);
    auto* ck = dynamic_cast<CosxBuilder*>(kept.get());
    REQUIRE(ck);
    ck->set_store(mb << 20);
    kept->set_low_precision(true);
    for (int call = 0; call < 4; ++call) {  // scale, store, use, use for a density change
      Matrix Dc = D;
      if (call == 3)
        for (double& v : Dc.a) v *= 1e-4;
      std::vector<Matrix> K, Kref;
      kept->build({Dc}, nullptr, &K);
      cx->set_low_precision(true);
      cx->build({Dc}, nullptr, &Kref);
      cx->set_low_precision(false);
      CHECK(max_diff(K[0], Kref[0]) <= 1.6e-5 * la::maxabs(Kref[0]));  // 16 bits
    }
    MESSAGE("kept potentials: ", ck->store_bytes(), " bytes of ", mb, " MB");
    CHECK(ck->store_bytes() > 0);
    CHECK(ck->store_bytes() <= mb << 20);
  }

  // the SCF: first iterations on the coarse grid, converged on level 1
  SCF son(mol, basis, o), soff(mol, basis, off);
  std::vector<double> eon, eoff;
  son.set_iteration_callback([&](const IterationInfo& i) { eon.push_back(i.energy); });
  soff.set_iteration_callback([&](const IterationInfo& i) { eoff.push_back(i.energy); });
  const Result ron = son.run(), roff = soff.run();
  REQUIRE(ron.converged);
  REQUIRE(roff.converged);
  MESSAGE("schedule: ", ron.iterations, " iterations (", roff.iterations, " without), E - E(level 1 alone) ",
          ron.energy - roff.energy, ", first iteration ", eon[0] - eoff[0]);
  CHECK(std::abs(eon[0] - eoff[0]) > 1e-6);  // the coarse grid was used
  CHECK(std::abs(ron.energy - roff.energy) <= 1e-8);
  TDOptions t;
  t.nroots = 3;
  t.kind = TDKind::TDA;
  t.solver = TDSolver::Davidson;
  const TDResult ton = tddft(son, ron, t), toff = tddft(soff, roff, t);
  REQUIRE(ton.states.size() == 3);
  REQUIRE(toff.states.size() == 3);
  for (int k = 0; k < 3; ++k) {
    MESSAGE("TDA root ", k, ": schedule - level 1 alone ", ton.states[k].energy - toff.states[k].energy);
    CHECK(std::abs(ton.states[k].energy - toff.states[k].energy) <= 1e-7);
  }
}

TEST_CASE("cosx: overlap fit refuses an ill-conditioned grid overlap, water def2-SVP") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  Options o = tight();
  const dft::Grid g = dft::make_grid(mol, 1);
  // fewer points than functions: S_n has rank <= npts (an LU in floating point need not meet a zero pivot)
  std::vector<double> xyz, w;
  for (std::size_t p = 0; p < g.w.size() && w.size() < basis.nbf() - 4; p += g.w.size() / (basis.nbf() - 4)) {
    xyz.insert(xyz.end(), {g.xyz[3 * p], g.xyz[3 * p + 1], g.xyz[3 * p + 2]});
    w.push_back(g.w[p]);
  }
  CHECK_THROWS_AS(CosxBuilder(basis, xyz, w, o, 0.0, nullptr), std::runtime_error);
  o.cosx_overlap_fit = false;
  CHECK_NOTHROW(CosxBuilder(basis, xyz, w, o, 0.0, nullptr));
}

TEST_CASE("cosx: a functional without exact exchange runs with density fitting alone, water PBE def2-SVP") {
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), aux = load_basis(mol, "def2-universal-jkfit");
  Result r[2];
  for (int k = 0; k < 2; ++k) {
    Options o = tight();
    o.method = "pbe", o.jk = k ? JKMethod::COSX : JKMethod::RI;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(aux);
    r[k] = scf.run();
  }
  CHECK(std::abs(r[1].energy - r[0].energy) < 1e-10);
  CHECK(r[1].iterations == r[0].iterations);
}

TEST_CASE("cosx: the solver does not take back steps over the error of the fitted exchange, CsF B3LYP def2-TZVP") {
  const Molecule mol = make_mol({{55, {0, 0, 0.210662}}, {9, {0, 0, 2.588638}}});
  Options o;
  o.method = "b3lyp5", o.jk = JKMethod::COSX, o.ri_mixed_precision = true;
  o.xc_coarse_level = 1, o.xc_grid_final = 1e-5;
  SCF scf(mol, load_basis(mol, "def2-tzvp"), o);
  scf.set_ecp(load_ecp(mol, "def2-tzvp"));
  scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const Result r = scf.run();
  CHECK(r.converged);
  CHECK(r.iterations < 30);  // 54 without convergence before
}
