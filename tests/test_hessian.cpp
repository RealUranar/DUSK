// Finite-difference and analytic Hessians, harmonic frequencies and RRHO thermochemistry (dusk/hessian.hpp) against pyscf's analytic
// Hessian and pyscf.hessian.thermo (tests/ref/hessian_pyscf.inc, tools/gen_hessian_refs.py); rotational symmetry
// numbers and quasi-RRHO against pyscf (tests/ref/thermo_pyscf.inc, tools/gen_thermo_refs.py).
#include <omp.h>

#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "common.hpp"
#include "dusk/ecp.hpp"
#include "dusk/hessian.hpp"
#include "dusk/perturbation.hpp"
#include "hessian/ri_exchange.hpp"

namespace {

struct HessRef {
  const char* id;
  const char* method;
  int grid_level;  // 0 for HF
  int sigma;       // rotational symmetry number
  std::vector<int> Z;
  std::vector<double> x;      // bohr, pyscf's minimum
  double e0;
  std::vector<double> H;      // 3N x 3N, hartree/bohr^2
  std::vector<double> freq;   // cm^-1
  std::vector<double> th298, th500;  // T, p, ZPE, E_tot, H_tot, S_tot, G_tot (298.15 K, 101325 Pa; 500 K, 2e5 Pa)
  int mult = 1;                      // spin multiplicity (> 1: unrestricted, S6)
  double s2 = 0;                     // <S^2> of pyscf's solution (open shells)
};
const HessRef kRefs[] = {
#include "ref/hessian_pyscf.inc"
};
const HessRef& ref(const std::string& id) {
  for (const auto& r : kRefs)
    if (id == r.id) return r;
  FAIL("no reference " << id);
  return kRefs[0];
}

dusk::Molecule molecule(const HessRef& r) {
  dusk::Molecule m;
  m.multiplicity = r.mult;
  for (std::size_t i = 0; i < r.Z.size(); ++i) m.atoms.push_back({r.Z[i], {r.x[3 * i], r.x[3 * i + 1], r.x[3 * i + 2]}});
  return m;
}
dusk::Matrix matrix(const std::vector<double>& v) {
  const auto n = static_cast<std::size_t>(std::lround(std::sqrt(static_cast<double>(v.size()))));
  dusk::Matrix H(n, n);
  H.a = v;
  return H;
}

// Convergence::tight() with the commutator and density converged 100x further: the gradients' SCF noise then lies
// below the step^2 error of the default step (docs/hessian.md, step study)
dusk::Options very_tight() {
  dusk::Options o = testing_dusk::tight();
  o.convergence.commutator = 1e-9, o.convergence.gradient = 1e-8;
  o.convergence.density_rms = 1e-10, o.convergence.density_max = 1e-9;
  return o;
}

dusk::Options scf_options(const HessRef& r) {
  dusk::Options o = very_tight();
  if (r.mult > 1) o.reference = dusk::Reference::Unrestricted;
  o.method = r.method;
  if (r.grid_level) o.grid_level = r.grid_level;
  return o;
}

// The pyscf numbers of r from a Hessian: frequencies (cm^-1), ZPE and the thermochemistry at both states (hartree)
void check_analysis(const HessRef& r, const dusk::Matrix& H, double e0, double tol_freq, double tol_e, double tol_s) {
  const dusk::Molecule m = molecule(r);
  const dusk::Frequencies f = dusk::frequencies(m, H);
  REQUIRE(f.frequencies.size() == r.freq.size());
  double dmax = 0;
  for (std::size_t k = 0; k < r.freq.size(); ++k) dmax = std::max(dmax, std::abs(f.frequencies[k] - r.freq[k]));
  for (const std::vector<double>* pth : {&r.th298, &r.th500}) {
    const std::vector<double>& th = *pth;
    const dusk::Thermo t = dusk::thermo(m, f, e0, th[0], th[1], r.sigma);
    MESSAGE(std::string(r.id) << " T = " << th[0] << ": max |dnu| = " << dmax << " cm^-1, dZPE = " << t.zpe - th[2] << ", dU = "
                 << t.u - th[3] << ", dH = " << t.h - th[4] << ", dS = " << t.s - th[5] << ", dG = " << t.g - th[6]);
    CHECK(std::abs(t.zpe - th[2]) < tol_e);
    CHECK(std::abs(t.u - th[3]) < tol_e);
    CHECK(std::abs(t.h - th[4]) < tol_e);
    CHECK(std::abs(t.s - th[5]) < tol_s);
    CHECK(std::abs(t.g - th[6]) < tol_e);
  }
  CHECK(dmax < tol_freq);
}

// DUSK's finite-difference Hessian at pyscf's minimum against pyscf's analytic one, then the analysis of it
void check_fd(const char* id) {
  const HessRef& r = ref(id);
  const dusk::HessianResult h = dusk::hessian_fd(molecule(r), "def2-svp", scf_options(r));
  const std::size_t n3 = 3 * r.Z.size();
  double dmax = 0, rowsum = 0;
  for (std::size_t i = 0; i < n3; ++i) {
    for (std::size_t j = 0; j < n3; ++j) dmax = std::max(dmax, std::abs(h.hessian(i, j) - r.H[i * n3 + j]));
    for (int k = 0; k < 3; ++k) {  // translational invariance: sum over the atoms of d2E/dx_i dx_(atom, k)
      double s = 0;
      for (std::size_t a = 0; a < r.Z.size(); ++a) s += h.hessian(i, 3 * a + k);
      rowsum = std::max(rowsum, std::abs(s));
    }
  }
  MESSAGE(std::string(id) << ": max |H - H_pyscf| = " << dmax << ", asymmetry " << h.asymmetry << ", translational residual "
             << rowsum << ", E - E_pyscf = " << h.energy - r.e0);
  CHECK(h.evaluations == static_cast<int>(2 * n3 + 1));
  REQUIRE(h.scf);
  CHECK(h.scf->energy == h.energy);
  CHECK(std::abs(h.energy - r.e0) < 1e-8);
  if (r.mult > 1) {
    MESSAGE(std::string(id) << ": <S^2> - pyscf's = " << h.scf->s_squared - r.s2);
    CHECK(std::abs(h.scf->s_squared - r.s2) < 1e-6);
  }
  CHECK(dmax < 1e-5);
  CHECK(h.asymmetry < 1e-5);
  CHECK(rowsum < 1e-5);
  check_analysis(r, h.hessian, h.energy, 0.5, 1e-6, 1e-8);
}

// An analytic Hessian (hessian_analytic) at pyscf's minimum against pyscf's analytic one
void compare_analytic(const HessRef& r, const dusk::HessianResult& h, double tol) {
  const std::size_t n3 = 3 * r.Z.size();
  double dmax = 0, rowsum = 0;
  for (std::size_t i = 0; i < n3; ++i) {
    for (std::size_t j = 0; j < n3; ++j) dmax = std::max(dmax, std::abs(h.hessian(i, j) - r.H[i * n3 + j]));
    for (int k = 0; k < 3; ++k) {
      double s = 0;
      for (std::size_t a = 0; a < r.Z.size(); ++a) s += h.hessian(i, 3 * a + k);
      rowsum = std::max(rowsum, std::abs(s));
    }
  }
  MESSAGE(std::string(r.id) << " analytic: max |H - H_pyscf| = " << dmax << ", asymmetry " << h.asymmetry
             << ", translational residual " << rowsum << ", " << h.cphf_iterations << " CPHF iterations, E - E_pyscf = "
             << h.energy - r.e0);
  CHECK(h.evaluations == 1);
  REQUIRE(h.scf);
  CHECK(h.scf->energy == h.energy);
  CHECK(std::abs(h.energy - r.e0) < 1e-8);
  CHECK(dmax < tol);
  CHECK(h.asymmetry < tol);
  if (r.grid_level == 0) CHECK(rowsum < tol);  // a fixed grid is not translationally invariant
}

// The SCF of a reference row; ids ending in _ri: density fitting with def2-universal-jkfit for J and K
dusk::SCF make_scf_of(const HessRef& r, const dusk::Molecule& m, const dusk::Options& o) {
  dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
  const std::string id = r.id;
  if (id.size() > 3 && id.compare(id.size() - 3, 3, "_ri") == 0) scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
  return scf;
}

dusk::HessianResult check_analytic(const char* id, double tol, const dusk::Options& o) {
  const HessRef& r = ref(id);
  dusk::SCF scf = make_scf_of(r, molecule(r), o);
  const dusk::Result res = scf.run();
  dusk::HessianAnalyticOptions ho;
  ho.grid_response = false;  // pyscf's is the Hessian of the fixed grid as it is
  const dusk::HessianResult h = dusk::hessian_analytic(scf, res, ho);
  compare_analytic(r, h, tol);
  return h;
}

// A model energy with known derivatives: Morse bonds between all pairs plus an external harmonic tether on atom 0
dusk::EnergyGradient model(const dusk::Molecule& m) {
  const std::size_t n = m.atoms.size();
  dusk::EnergyGradient r{0.0, dusk::Matrix(n, 3)};
  for (std::size_t a = 0; a < n; ++a)
    for (std::size_t b = a + 1; b < n; ++b) {
      double d[3], R = 0;
      for (int k = 0; k < 3; ++k) d[k] = m.atoms[a].position[k] - m.atoms[b].position[k], R += d[k] * d[k];
      R = std::sqrt(R);
      const double e = std::exp(-1.2 * (R - 2.0)), De = 0.2;
      r.energy += De * (1 - e) * (1 - e);
      const double dEdR = 2 * De * (1 - e) * 1.2 * e;
      for (int k = 0; k < 3; ++k) r.gradient(a, k) += dEdR * d[k] / R, r.gradient(b, k) -= dEdR * d[k] / R;
    }
  return r;
}

}  // namespace

TEST_CASE("hessian: frequencies and thermochemistry of pyscf's Hessians against pyscf.hessian.thermo") {
  // the same Hessian in, so only the analysis is compared. Constants: CODATA 2018 here, 2014 in pyscf; k_B differs by
  // 3.5e-7 relative, so S by ~3e-11 Eh/K and T S at 500 K by ~1.5e-8 Eh; the frequencies agree to 5e-6 cm^-1
  for (const auto& r : kRefs) check_analysis(r, matrix(r.H), r.e0, 1e-4, 5e-8, 1e-10);
  const dusk::Frequencies co2 = dusk::frequencies(molecule(ref("co2_svp_hf")), matrix(ref("co2_svp_hf").H));
  CHECK(co2.linear);
  CHECK(co2.n_external == 5);
  CHECK(co2.frequencies.size() == 4);
  const dusk::Frequencies w = dusk::frequencies(molecule(ref("water_svp_hf")), matrix(ref("water_svp_hf").H));
  CHECK(!w.linear);
  CHECK(w.n_external == 6);
  CHECK(w.imaginary == 0);
  for (std::size_t k = 0; k < w.frequencies.size(); ++k) {
    CHECK(w.reduced_masses[k] > 1.0);
    CHECK(w.reduced_masses[k] < 16.0);
    double n2 = 0;
    for (std::size_t i = 0; i < 9; ++i) n2 += w.modes(i, k) * w.modes(i, k);
    CHECK(std::abs(n2 - 1) < 1e-12);
  }
  // an atom: three translations, no vibration, no rotational entropy
  dusk::Molecule ar;
  ar.atoms.push_back({18, {0.1, 0.2, 0.3}});
  const dusk::Frequencies fa = dusk::frequencies(ar, dusk::Matrix(3, 3));
  CHECK(fa.n_external == 3);
  CHECK(fa.frequencies.empty());
  const dusk::Thermo ta = dusk::thermo(ar, fa, -527.0);
  CHECK(ta.s_rot == 0);
  CHECK(ta.zpe == 0);
  // Ar at 298.15 K, 1 bar: Sackur-Tetrode 154.85 J/(mol K) (NIST-JANAF 154.845); here at 101325 Pa: 154.73
  CHECK(ta.s * 4.3597447222071e-18 * 6.02214076e23 == doctest::Approx(154.73).epsilon(1e-4));
  // a negative eigenvalue is an imaginary (negative) frequency and is left out of the thermochemistry
  dusk::Matrix Hn = matrix(ref("water_svp_hf").H);
  const dusk::Frequencies f0 = dusk::frequencies(molecule(ref("water_svp_hf")), Hn);
  for (std::size_t i = 0; i < 9; ++i)
    for (std::size_t j = 0; j < 9; ++j) Hn(i, j) -= 2 * f0.force_constants[0] * f0.masses[i / 3] * f0.masses[j / 3] * f0.modes(i, 0) * f0.modes(j, 0) / f0.reduced_masses[0];
  const dusk::Frequencies fn = dusk::frequencies(molecule(ref("water_svp_hf")), Hn);
  CHECK(fn.imaginary == 1);
  CHECK(fn.frequencies[0] == doctest::Approx(-f0.frequencies[0]).epsilon(1e-8));
  CHECK(dusk::thermo(molecule(ref("water_svp_hf")), fn, 0.0).zpe ==
        doctest::Approx(dusk::thermo(molecule(ref("water_svp_hf")), f0, 0.0).zpe - 0.5 * f0.frequencies[0] / 219474.6313632).epsilon(1e-9));
  // input checks
  const dusk::Molecule wm = molecule(ref("water_svp_hf"));
  CHECK_THROWS_AS(dusk::frequencies(wm, dusk::Matrix(6, 6)), std::invalid_argument);
  CHECK_THROWS_AS(dusk::frequencies(wm, matrix(ref("water_svp_hf").H), {1.0, 2.0}), std::invalid_argument);
  CHECK_THROWS_AS(dusk::frequencies(wm, matrix(ref("water_svp_hf").H), {1.0, -2.0, 1.0}), std::invalid_argument);
  CHECK_THROWS_AS(dusk::thermo(wm, w, 0.0, -1.0), std::invalid_argument);
  CHECK_THROWS_AS(dusk::thermo(wm, w, 0.0, 298.15, 0.0), std::invalid_argument);
  CHECK_THROWS_AS(dusk::thermo(wm, w, 0.0, 298.15, 101325.0, -1), std::invalid_argument);  // 0 is 'detect'
  CHECK_THROWS_AS(dusk::thermo(ar, w, 0.0), std::invalid_argument);
  CHECK_THROWS_AS(dusk::atomic_mass(0), std::invalid_argument);
  CHECK_THROWS_AS(dusk::atomic_mass(119), std::invalid_argument);
  CHECK(dusk::atomic_mass(1) == 1.008);
}

TEST_CASE("hessian: finite differences of a model energy, and the input checks") {
  dusk::Molecule m;  // a distorted tetrahedron of Morse atoms
  m.atoms.push_back({6, {0.0, 0.0, 0.0}});
  m.atoms.push_back({6, {2.1, 0.1, 0.0}});
  m.atoms.push_back({6, {0.9, 1.9, 0.2}});
  m.atoms.push_back({6, {1.0, 0.7, 1.8}});
  dusk::HessianOptions ho;
  ho.step = 1e-3;
  int calls = 0;
  ho.on_evaluation = [&](int done, int total) { CHECK(done == ++calls); CHECK(total == 25); };
  const dusk::HessianResult h = dusk::hessian_fd(m, model, ho);
  CHECK(calls == 25);
  CHECK(h.evaluations == 25);
  CHECK(h.energy == model(m).energy);
  // against a finer step with Richardson extrapolation (error O(step^4)): the step^2 error of step 1e-3 is ~1e-7
  dusk::HessianOptions h2;
  h2.step = 5e-4;
  const dusk::HessianResult f = dusk::hessian_fd(m, model, h2);
  double dmax = 0;
  for (std::size_t k = 0; k < h.hessian.a.size(); ++k)
    dmax = std::max(dmax, std::abs(h.hessian.a[k] - (4 * f.hessian.a[k] - h.hessian.a[k]) / 3));
  CHECK(dmax < 1e-6);
  CHECK(h.asymmetry < 1e-6);  // the step^2 error is not symmetric
  for (std::size_t i = 0; i < 12; ++i)
    for (std::size_t j = 0; j < 12; ++j) CHECK(h.hessian(i, j) == h.hessian(j, i));
  // input checks
  dusk::HessianOptions bad;
  bad.step = 0;
  CHECK_THROWS_AS(dusk::hessian_fd(m, model, bad), std::invalid_argument);
  bad.step = NAN;
  CHECK_THROWS_AS(dusk::hessian_fd(m, model, bad), std::invalid_argument);
  CHECK_THROWS_AS(dusk::hessian_fd(dusk::Molecule{}, model), std::invalid_argument);
  CHECK_THROWS_AS(dusk::hessian_fd(m, dusk::EnergyGradientFunction{}), std::invalid_argument);
  CHECK_THROWS_AS(dusk::hessian_fd(m, [](const dusk::Molecule&) { return dusk::EnergyGradient{0.0, dusk::Matrix(1, 3)}; }), std::invalid_argument);
  CHECK_THROWS_AS(dusk::hessian_fd(m, [](const dusk::Molecule& x) { auto r = model(x); r.gradient(0, 0) = NAN; return r; }), std::invalid_argument);
}

TEST_CASE("hessian: water HF/def2-SVP finite-difference Hessian and frequencies against pyscf") { check_fd("water_svp_hf"); }

TEST_CASE("hessian: UHF Hessians and frequencies of NH2 (doublet) and CH2 (triplet) against pyscf") {
  check_fd("nh2_svp_uhf");
  check_fd("ch2_svp_uhf");
}

// max |A - B| over the elements
double max_diff(const dusk::Matrix& A, const dusk::Matrix& B) {
  REQUIRE(A.a.size() == B.a.size());
  double d = 0;
  for (std::size_t k = 0; k < A.a.size(); ++k) d = std::max(d, std::abs(A.a[k] - B.a[k]));
  return d;
}

TEST_CASE("hessian: analytic RHF Hessian against pyscf (water, NH3, CO2; exact and RI)") {
  // exact four-index integrals (pyscf hessian.rhf), and J and K fitted with def2-universal-jkfit (pyscf df.hessian
  // with auxbasis_response = 2: the exact second derivative of the fitted energy)
  for (const char* id : {"water_svp_hf", "nh3_svp_hf", "co2_svp_hf", "water_svp_hf_ri", "nh3_svp_hf_ri", "co2_svp_hf_ri"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
  // the Hessian is as converged as the SCF: Options' default convergence and Convergence::tight() (water)
  const HessRef& w = ref("water_svp_hf");
  for (int c = 0; c < 2; ++c) {
    dusk::Options o = c ? testing_dusk::tight() : dusk::Options{};
    o.verbosity = 0;
    const dusk::HessianResult h = dusk::hessian_analytic(molecule(w), "def2-svp", o);
    const double d = max_diff(h.hessian, matrix(w.H));
    MESSAGE(std::string("water HF, ") << std::string(c ? "Convergence::tight()" : "default convergence")
               << ": max |H - H_pyscf| = " << d << ", asymmetry " << h.asymmetry);
    CHECK(d < (c ? 1e-7 : 1e-5));  // measured 1.9e-9 and 3.1e-7
  }
}

TEST_CASE("hessian: analytic RKS PBE Hessian against pyscf") {
  // pyscf's RKS Hessian holds the grid fixed (no grid response), as hessian_analytic does; both on DUSK's grid
  for (const char* id : {"water_svp_pbe", "water_g3_svp_pbe", "water_svp_lda", "water_svp_b3lyp"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-6, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.05, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: the kernel of the coupled-perturbed equations from a coarser grid (water PBE, CH2 triplet PBE0)") {
  for (const auto& [Z, x, method, multiplicity] : {std::tuple{std::vector<int>{8, 1, 1}, std::vector<double>{0, 0, 0, 0, 1.43, 1.11, 0, -1.43, 1.11}, "pbe", 1},
                                                   std::tuple{std::vector<int>{6, 1, 1}, std::vector<double>{0, 0, 0, 0, 1.87, 0.65, 0, -1.87, 0.65}, "pbe0", 3}}) {
    dusk::Molecule m;
    for (std::size_t i = 0; i < Z.size(); ++i) m.atoms.push_back({Z[i], {x[3 * i], x[3 * i + 1], x[3 * i + 2]}});
    m.multiplicity = multiplicity;
    dusk::Options o;
    o.method = method, o.convergence = dusk::Convergence::tight();
    dusk::HessianAnalyticOptions coarse;
    if (multiplicity > 1) o.reference = dusk::Reference::Unrestricted;
    coarse.cphf_grid_level = 1, coarse.cphf_tolerance = 1e-6;
    const dusk::HessianResult full = dusk::hessian_analytic(m, "def2-svp", o), h = dusk::hessian_analytic(m, "def2-svp", o, coarse);
    double most = 0;
    for (std::size_t k = 0; k < h.hessian.a.size(); ++k) most = std::max(most, std::abs(h.hessian.a[k] - full.hessian.a[k]));
    INFO("largest change " << most << ", iterations " << h.cphf_iterations << " and " << full.cphf_iterations);
    CHECK(most > 0);  // it is another grid
    CHECK(most < 1e-4);
    CHECK(h.cphf_iterations < full.cphf_iterations);
  }
}

TEST_CASE("slow-hessian: analytic RKS Hessians against pyscf (NH3 PBE, water PBE with RI-J, water wB97X)") {
  for (const char* id : {"nh3_svp_pbe", "water_svp_pbe_ri", "water_svp_wb97x"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-6, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.05, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: analytic UHF Hessian against pyscf (NH2, CH2 triplet, CH3, allyl; exact and RI)") {
  // pyscf hessian.uhf (exact integrals) and df.hessian.uhf with auxbasis_response = 2 (J and K fitted with
  // def2-universal-jkfit), each at its own minimum
  for (const char* id : {"nh2_svp_uhf", "ch2_svp_uhf", "ch3_svp_uhf", "allyl_svp_uhf", "nh2_svp_uhf_ri", "ch2_svp_uhf_ri",
                         "allyl_svp_uhf_ri"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: analytic Hessian with a conjugate gradient iteration per right-hand side (cphf_block = false) against pyscf") {
  dusk::HessianAnalyticOptions ho;
  ho.cphf_block = false;  // the fallback of the block solver, which all other cases use
  ho.grid_response = false;  // pyscf's is the Hessian of the fixed grid
  for (const char* id : {"water_svp_hf", "co2_svp_hf_ri", "ch2_svp_uhf", "water_svp_b3lyp"}) {
    const HessRef& r = ref(id);
    const dusk::Molecule m = molecule(r);
    dusk::SCF scf = make_scf_of(r, m, scf_options(r));
    const dusk::HessianResult h = dusk::hessian_analytic(scf, scf.run(), ho);
    CHECK(!h.cphf_block);
    compare_analytic(r, h, r.grid_level == 0 ? 1e-7 : 1e-6);
  }
}

TEST_CASE("hessian: analytic RI-JK Hessian of range-separated hybrids against pyscf (wB97X, CAM-B3LYP; restricted, unrestricted)") {
  // DUSK fits the short-range exchange with erfc(omega r)/r in the three-index integrals and the metric (its own
  // fitter); pyscf.df.hessian with auxbasis_response = 2 made to fit the same (dusk_rsh in tools/gen_hessian_refs.py),
  // on DUSK's grid of level 3 without pyscf's points of weight < 1e-15
  for (const char* id : {"water_g3_svp_wb97x_ri", "nh3_g3_svp_wb97x_ri", "water_g3_svp_camb3lyp_ri", "ch2_g3_svp_uwb97x_ri",
                         "ch2_g3_svp_ucamb3lyp_ri"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: analytic Hessian of a range-separated hybrid with RI-K against finite differences (restricted, unrestricted)") {
  // The analytic Hessian holds the grid fixed, hessian_fd's gradients move it (grid response): they differ by the grid
  // error of the second derivative. That error nearly cancels in the difference between the density-fitted and the
  // exact-integral Hessian (the same functional on the same grids), which holds all of the fitted short-range exchange:
  // compared here, analytic against finite differences.
  for (const char* id : {"water_g3_svp_wb97x_ri", "ch2_g3_svp_uwb97x_ri"}) {
    const HessRef& r = ref(id);
    const dusk::Options o = scf_options(r);
    dusk::Matrix a[2], f[2];
    for (int fit = 0; fit < 2; ++fit) {
      const auto make = [&](const dusk::Molecule& g) {
        dusk::SCF scf(g, dusk::load_basis(g, "def2-svp"), o);
        if (fit) scf.set_aux_basis(dusk::load_basis(g, "def2-universal-jkfit"));
        return scf;
      };
      dusk::SCF scf = make(molecule(r));
      const dusk::Result res = scf.run();
      a[fit] = dusk::hessian_analytic(scf, res).hessian;
      f[fit] = dusk::hessian_fd_scf(molecule(r), make).hessian;
    }
    dusk::Matrix da = a[1], df = f[1];
    for (std::size_t i = 0; i < da.a.size(); ++i) da.a[i] -= a[0].a[i], df.a[i] -= f[0].a[i];
    const double d = max_diff(da, df);
    MESSAGE(std::string(id) << ": max |dH_analytic - dH_fd| = " << d << " (dH = H_RI - H_exact, max |dH| " << max_diff(da, dusk::Matrix(da.rows, da.cols))
                            << "); grid error max |H_analytic - H_fd| = " << max_diff(a[1], f[1]));
    CHECK(d < 2e-6);
  }
}

TEST_CASE("slow-hessian: RI-K range-separated Hessians against 5-point differences of DUSK's gradients (water, CH2 triplet; step study; grid 3 and 5)") {
  // Independent of pyscf (whose reference generator was made to fit as DUSK, dusk_rsh): five-point differences
  // (4 H(h) - H(2h)) / 3 of DUSK's own RI gradients (SCF::gradient, grid response) for h = 5e-4, 1e-3, 2e-3 bohr.
  // dH = H_RI - H_exact holds all of the fitted short-range exchange and cancels the grid error (fixed grid in the
  // analytic Hessian, moving grid in the differences); at grid level 5 the full RI Hessian is compared as well.
  const double steps[] = {5e-4, 1e-3, 2e-3, 4e-3};
  for (const char* id : {"water_g3_svp_wb97x_ri", "ch2_g3_svp_uwb97x_ri"}) {
    const HessRef& r = ref(id);
    for (int level : {3, 5}) {
      dusk::Options o = scf_options(r);
      o.grid_level = level;
      dusk::Matrix a[2], f[2][4];
      for (int fit = 0; fit < 2; ++fit) {
        const auto make = [&](const dusk::Molecule& g) {
          dusk::SCF scf(g, dusk::load_basis(g, "def2-svp"), o);
          if (fit) scf.set_aux_basis(dusk::load_basis(g, "def2-universal-jkfit"));
          return scf;
        };
        dusk::SCF scf = make(molecule(r));
        const dusk::Result res = scf.run();
        a[fit] = dusk::hessian_analytic(scf, res).hessian;
        for (int k = 0; k < 4; ++k) {
          dusk::HessianOptions ho;
          ho.step = steps[k];
          f[fit][k] = dusk::hessian_fd_scf(molecule(r), make, ho).hessian;
        }
      }
      double worst_d = 0, worst_full = 0;  // the largest over the three steps
      for (int k = 0; k < 3; ++k) {
        dusk::Matrix da = a[1], d5 = a[1], f5 = a[1];
        for (std::size_t i = 0; i < da.a.size(); ++i) {
          const double h5_ri = (4 * f[1][k].a[i] - f[1][k + 1].a[i]) / 3, h5_ex = (4 * f[0][k].a[i] - f[0][k + 1].a[i]) / 3;
          da.a[i] = a[1].a[i] - a[0].a[i], d5.a[i] = h5_ri - h5_ex, f5.a[i] = h5_ri;
        }
        const double d = max_diff(da, d5), full = max_diff(a[1], f5), d3 = [&] {
          dusk::Matrix t = a[1];
          for (std::size_t i = 0; i < t.a.size(); ++i) t.a[i] = f[1][k].a[i] - f[0][k].a[i];
          return max_diff(da, t);
        }();
        MESSAGE(std::string(id) << " grid " << level << ", h = " << steps[k] << ": max |dH_analytic - dH_5point| = " << d
                                << " (3-point " << d3 << "; max |dH| " << max_diff(da, dusk::Matrix(da.rows, da.cols))
                                << "), max |H_RI,analytic - H_RI,5point| = " << full);
        worst_d = std::max(worst_d, d), worst_full = std::max(worst_full, full);
      }
      // measured, every step: grid 3 9.6e-8 (water) / 1.5e-7 (CH2), grid 5 2.7e-9 / 1.8e-9: the residual does not move
      // with the step and falls with the grid (what is left is the grid error that does not cancel in dH)
      CHECK(worst_d < (level == 3 ? 1e-6 : 2e-8));
      // the fixed-grid error of the whole Hessian: grid 3 5.2e-4 / 9.1e-4, grid 5 9.9e-6 / 2.8e-6 (wB97X; PBE0 5.4e-7)
      CHECK(worst_full < (level == 3 ? 3e-3 : 3e-5));
    }
  }
}

TEST_CASE("hessian: analytic UKS Hessian against pyscf (PBE: CH2 triplet, NH2; B3LYP: CH2 triplet)") {
  // pyscf hessian.uks without grid response, both on DUSK's grid of level 3 (pyscf's points of weight < 1e-15
  // removed, as DUSK drops them: tools/gen_hessian_refs.py)
  for (const char* id : {"ch2_g3_svp_upbe", "nh2_g3_svp_upbe", "ch2_g3_svp_ub3lyp"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-6, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.05, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: analytic meta-GGA Hessian against pyscf (TPSS, r2SCAN)") {
  // pyscf hessian.rks with its MGGA terms (no grid response, as hessian_analytic) on DUSK's grid of level 3 without
  // pyscf's points of weight < 1e-15 (tools/gen_hessian_refs.py); level 5 in the slow case below
  for (const char* id : {"water_g3_svp_tpss", "water_g3_svp_r2scan"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: analytic UKS meta-GGA Hessian against pyscf (CH2 triplet: TPSS, r2SCAN)") {
  for (const char* id : {"ch2_g3_svp_utpss", "ch2_g3_svp_ur2scan"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
}

TEST_CASE("slow-hessian: analytic meta-GGA Hessians against pyscf at grid level 5 (TPSS, r2SCAN, M06-L; water, NH3, CH2 triplet) and finite differences") {
  for (const char* id : {"water_svp_tpss", "water_svp_r2scan", "nh3_svp_tpss", "nh3_svp_r2scan", "water_svp_m06l", "ch2_svp_utpss",
                         "ch2_svp_ur2scan", "ch2_svp_um06l"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
  // independent of pyscf: five-point differences (4 H(h) - H(2h)) / 3 of DUSK's own gradients (SCF::gradient with
  // grid response) at grid level 5; they differ from the fixed-grid analytic Hessian by the grid error
  for (const char* id : {"water_svp_tpss", "water_svp_r2scan", "ch2_svp_utpss", "ch2_svp_ur2scan"}) {
    const HessRef& r = ref(id);
    const dusk::Options o = scf_options(r);
    const auto make = [&](const dusk::Molecule& g) { return dusk::SCF(g, dusk::load_basis(g, "def2-svp"), o); };
    dusk::SCF scf = make(molecule(r));
    const dusk::Result res = scf.run();
    const dusk::HessianResult a = dusk::hessian_analytic(scf, res);
    dusk::Matrix f[2];
    for (int k = 0; k < 2; ++k) {
      dusk::HessianOptions ho;
      ho.step = k ? 2e-3 : 1e-3;
      f[k] = dusk::hessian_fd_scf(molecule(r), make, ho).hessian;
    }
    dusk::Matrix f5 = f[0];
    for (std::size_t i = 0; i < f5.a.size(); ++i) f5.a[i] = (4 * f[0].a[i] - f[1].a[i]) / 3;
    const dusk::Frequencies fa = dusk::frequencies(a.molecule, a.hessian), ff = dusk::frequencies(a.molecule, f5);
    double dn = 0;
    for (std::size_t k = 0; k < fa.frequencies.size(); ++k) dn = std::max(dn, std::abs(fa.frequencies[k] - ff.frequencies[k]));
    MESSAGE(std::string(id) << ": max |H_analytic(fixed grid) - H_5point(grid response)| = " << max_diff(a.hessian, f5) << " (3-point "
                            << max_diff(a.hessian, f[0]) << "), frequencies differ by " << dn << " cm^-1");
    // measured: the 3-point and 5-point differences agree to 2e-7 (the step error is gone); what is left is the grid
    // error of the fixed-grid Hessian, the size of its translational residual: TPSS 2.7e-5 (water) / 7.0e-5 (CH2),
    // r2SCAN 2.7e-3 / 1.5e-3 (grid-sensitive); frequencies 0.009 / 0.014 and 0.05 / 0.28 cm^-1
    const bool r2 = std::string(id).find("r2scan") != std::string::npos;
    CHECK(max_diff(a.hessian, f5) < (r2 ? 5e-3 : 2e-4));
    CHECK(max_diff(f[0], f5) < 1e-5);
    CHECK(dn < 0.5);
  }
}

TEST_CASE("slow-hessian: analytic RI-JK Hessian of a range-separated meta-GGA hybrid against pyscf (M11; restricted, unrestricted)") {
  // pyscf df.hessian with DUSK's short-range fit (dusk_rsh) and its MGGA terms, grid level 5 without pyscf's points
  // of weight < 1e-15 (tools/gen_hessian_refs.py)
  for (const char* id : {"water_svp_m11_ri", "ch2_svp_um11_ri"}) {
    const dusk::HessianResult h = check_analytic(id, 1e-7, scf_options(ref(id)));
    check_analysis(ref(id), h.hessian, h.energy, 0.01, 1e-7, 1e-9);
  }
}

TEST_CASE("hessian: unrestricted analytic Hessian of a closed shell equals the restricted one (HF, PBE, B3LYP, wB97X, TPSS; RI; ECP)") {
  // the unrestricted code paths (two spin densities in the K terms, the CPHF of both spins, XC::hessian_unrestricted,
  // the short-range exchange of a range-separated hybrid, ECPs, density fitting) against the restricted ones
  struct Case {
    const char* method;
    bool ri;
    bool hi;
  };
  for (const Case c : {Case{"hf", false, false}, Case{"pbe", false, false}, Case{"b3lyp", false, false}, Case{"wb97x", false, false},
                       Case{"hf", true, false}, Case{"wb97x", true, false}, Case{"hf", false, true}, Case{"tpss", false, false}}) {
    const dusk::Molecule m = c.hi ? testing_dusk::make_mol({{53, {0, 0, 0}}, {1, {0.02, -0.03, 1.62}}}) : testing_dusk::water();
    dusk::HessianResult h[2];
    for (int u = 0; u < 2; ++u) {
      dusk::Options o = testing_dusk::tight();
      o.method = c.method;
      o.grid_level = 2;
      if (u) o.reference = dusk::Reference::Unrestricted;
      dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
      if (c.hi) scf.set_ecp(dusk::load_ecp(m, "def2-svp"));
      if (c.ri) scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
      const dusk::Result r = scf.run();
      h[u] = dusk::hessian_analytic(scf, r);
    }
    const double d = max_diff(h[0].hessian, h[1].hessian);
    const std::string name = std::string(c.method) + (c.ri ? " RI" : "") + (c.hi ? " HI (ECP)" : " water");
    MESSAGE(name << ": max |H_UHF/UKS - H_RHF/RKS| = " << d
                                  << ", CPHF iterations " << h[0].cphf_iterations << " / " << h[1].cphf_iterations);
    CHECK(d < 1e-8);
  }
}

TEST_CASE("hessian: RI exchange second derivatives, one dense weight equals the loop over occupied pairs (1/r and erfc; one and two spins)") {
  // both routes sum the same terms; random orbitals and random c^ij = c^ji, so no symmetry of a real wavefunction hides an
  // index error. Molecule without symmetry, d functions, 1 to 9 occupied orbitals per spin
  const dusk::Molecule m = testing_dusk::make_mol({{8, {0.1, -0.2, 0.3}}, {1, {0.9, 0.3, -0.1}}, {6, {-0.8, 0.7, -0.6}}});
  const bite::Basis basis = dusk::load_basis(m, "def2-svp"), aux = dusk::load_basis(m, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf(), n3 = 3 * m.atoms.size();
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  for (const std::vector<std::size_t>& nocc : {std::vector<std::size_t>{9}, {5, 3}, {4, 0}, {1}}) {
    std::vector<dusk::Matrix> Co;
    std::vector<std::vector<double>> c;
    for (const std::size_t no : nocc) {
      Co.emplace_back(n, no);
      for (double& x : Co.back().a) x = 0.3 * u(rng);
      c.emplace_back(no * no * na);
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j <= i; ++j)
          for (std::size_t p = 0; p < na; ++p) c.back()[(i * no + j) * na + p] = c.back()[(j * no + i) * na + p] = 0.1 * u(rng);
    }
    std::vector<dusk::RIExchangeOrbitals> orbs;
    for (std::size_t s = 0; s < nocc.size(); ++s) orbs.push_back({&Co[s], c[s].data()});
    for (const double omega : {0.0, -0.3}) {
      bite::ExecOptions e;
      e.omega = omega;
      e.screening.threshold = 0;  // the routes skip different triples: compare the sums themselves
      dusk::Matrix H[3] = {dusk::Matrix(n3, n3), dusk::Matrix(n3, n3), dusk::Matrix(n3, n3)};
      const dusk::RIExchangeRoute routes[3] = {dusk::RIExchangeRoute::PerPair, dusk::RIExchangeRoute::Dense, dusk::RIExchangeRoute::Auto};
      for (int k = 0; k < 3; ++k)
        dusk::add_ri_exchange_second_derivatives(basis, aux, orbs, 0.4, static_cast<int>(m.atoms.size()), e, routes[k], H[k].a);
      double big = 0;
      for (const double x : H[0].a) big = std::max(big, std::abs(x));
      const double d = max_diff(H[0], H[1]);
      MESSAGE("nocc " << nocc[0] << " + " << (nocc.size() > 1 ? nocc[1] : 0) << ", omega " << omega << ": max |H_dense - H_pairs| = " << d
                      << ", max |H| = " << big);
      CHECK(big > 0.01);
      CHECK(d < 1e-11 * std::max(1.0, big));
      CHECK(max_diff(H[2], H[nocc[0] >= 4 ? 1 : 0]) < 1e-13 * std::max(1.0, big));
    }
  }
}

TEST_CASE("slow-hessian: analytic UKS PBE Hessians at grid level 5 against pyscf and finite differences (CH2 triplet, NH2)") {
  // the S6 references (pyscf keeps its points of weight < 1e-15 there: about 3e-7 at level 5, as for RKS), and DUSK's
  // finite differences of gradients with grid response (the fixed-grid error of the analytic Hessian)
  for (const char* id : {"ch2_svp_upbe", "nh2_svp_upbe"}) {
    const HessRef& r = ref(id);
    const dusk::HessianResult a = check_analytic(id, 1e-6, scf_options(r));
    const dusk::HessianResult f = dusk::hessian_fd(molecule(r), "def2-svp", scf_options(r));
    const dusk::Frequencies fa = dusk::frequencies(a.molecule, a.hessian), ff = dusk::frequencies(f.molecule, f.hessian);
    double dn = 0;
    for (std::size_t k = 0; k < fa.frequencies.size(); ++k) dn = std::max(dn, std::abs(fa.frequencies[k] - ff.frequencies[k]));
    MESSAGE(std::string(id) << ": max |H_analytic(fixed grid) - H_fd(grid response)| = " << max_diff(a.hessian, f.hessian)
                            << ", frequencies differ by " << dn << " cm^-1");
    CHECK(max_diff(a.hessian, f.hessian) < 5e-6);
    CHECK(dn < 0.1);
  }
}

TEST_CASE("hessian: analytic and finite-difference UHF Hessians agree (CH2 triplet; exact and RI)") {
  for (const char* id : {"ch2_svp_uhf", "ch2_svp_uhf_ri"}) {
    const HessRef& r = ref(id);
    const dusk::Options o = scf_options(r);
    dusk::SCF scf = make_scf_of(r, molecule(r), o);
    const dusk::Result res = scf.run();
    const dusk::HessianResult a = dusk::hessian_analytic(scf, res);
    const dusk::HessianResult f = dusk::hessian_fd_scf(molecule(r), [&](const dusk::Molecule& g) { return make_scf_of(r, g, o); });
    const double d = max_diff(a.hessian, f.hessian), dg = max_diff(a.gradient, f.gradient);
    MESSAGE(std::string(id) << ": max |H_analytic - H_fd| = " << d << ", gradients differ by " << dg << ", " << a.cphf_iterations
                            << " CPHF iterations");
    CHECK(d < 2e-6);
    CHECK(dg < 1e-10);
  }
}

// k point charges (bohr) on shells of radius 5.5 .. 6.5 bohr about the origin (golden-spiral directions), alternating
// signs, |q| 0.3 .. 0.45: an embedding of the kind QM/MM gives, none closer than ~4 bohr to an atom
std::vector<bite::PointCharge> test_charges(int k) {
  std::vector<bite::PointCharge> q;
  for (int i = 0; i < k; ++i) {
    const double z = 1 - (2 * i + 1.0) / k, rho = std::sqrt(1 - z * z), phi = 2.399963229728653 * i, rad = 5.5 + 0.5 * (i % 3);
    q.push_back({(i % 2 ? -1 : 1) * (0.3 + 0.05 * (i % 4)), {rad * rho * std::cos(phi), rad * rho * std::sin(phi), rad * z}});
  }
  return q;
}
// the SCF of r's method at g in charges q (held fixed in space) at strength s; none for an empty q
dusk::SCF make_charged(const dusk::Molecule& g, const dusk::Options& o, const std::vector<bite::PointCharge>& q, double s = 1.0) {
  dusk::SCF scf(g, dusk::load_basis(g, "def2-svp"), o);
  if (!q.empty()) scf.add_perturbation(dusk::point_charges(scf, q), s);
  return scf;
}
dusk::HessianResult analytic_charged(const HessRef& r, const dusk::Options& o, const std::vector<bite::PointCharge>& q, double s = 1.0) {
  dusk::SCF scf = make_charged(molecule(r), o, q, s);
  const dusk::Result res = scf.run();
  REQUIRE(res.converged);
  return dusk::hessian_analytic(scf, res);
}

TEST_CASE("hessian: analytic Hessian with point charges against finite differences (RHF water, UHF CH2 triplet); fields refused") {
  // the charges are held fixed (no derivatives with respect to their positions); hessian_fd_scf differentiates
  // SCF::gradient, which has the point-charge terms (Q7). CH2 at strength 0.5: the strength scales every term.
  for (const char* id : {"water_svp_hf", "ch2_svp_uhf"}) {
    const HessRef& r = ref(id);
    const dusk::Options o = scf_options(r);
    const std::vector<bite::PointCharge> q = test_charges(3);
    const double s = r.mult > 1 ? 0.5 : 1.0;
    const dusk::HessianResult a = analytic_charged(r, o, q, s), a0 = analytic_charged(r, o, {});
    const dusk::HessianResult f = dusk::hessian_fd_scf(molecule(r), [&](const dusk::Molecule& g) { return make_charged(g, o, q, s); });
    const double d = max_diff(a.hessian, f.hessian), dg = max_diff(a.gradient, f.gradient), effect = max_diff(a.hessian, a0.hessian);
    MESSAGE(std::string(id) << " in 3 charges: max |H_analytic - H_fd| = " << d << " (the charges change H by " << effect
                            << "), gradients differ by " << dg);
    CHECK(d < 2e-6);
    CHECK(effect > 1e-3);
    CHECK(dg < 1e-10);
  }
  // a uniform field has no analytic second derivative here (refused; strength 0 is no perturbation)
  const dusk::Molecule m = testing_dusk::water();
  dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), testing_dusk::tight());
  const std::size_t k = scf.add_perturbation(dusk::electric_field(scf, {0, 0, 0.01}), 1.0);
  const dusk::Result r = scf.run();
  CHECK_THROWS_AS(dusk::hessian_analytic(scf, r), std::invalid_argument);
  scf.set_strength(k, 0.0);
  const dusk::Result r0 = scf.run();
  CHECK_NOTHROW(dusk::hessian_analytic(scf, r0));
}

TEST_CASE("hessian: analytic Hessian with a point charge 0.5 Angstrom from an atom (water RHF; exact and RI-JK) against 5-point differences") {
  // a charge of +0.4 on the extension of an O-H bond, 0.5 Angstrom beyond the H (steep 1/r of the nucleus-charge pair and
  // of the attraction integrals), and the three test charges; five-point differences (4 H(h) - H(2h)) / 3 of
  // SCF::gradient at h = 1e-3 / 2e-3 bohr. RI-JK: the charge terms are one-electron, the CPHF response is fitted.
  // Tolerance fixed before the run: 5e-7 hartree/bohr^2.
  const HessRef& r = ref("water_svp_hf");
  const dusk::Molecule m = molecule(r);
  std::vector<bite::PointCharge> q = test_charges(3);
  {
    const auto& o = m.atoms[0].position;
    const auto& h = m.atoms[1].position;
    double u[3], len = 0;
    for (int c = 0; c < 3; ++c) u[c] = h[c] - o[c], len += u[c] * u[c];
    len = std::sqrt(len);
    const double d = 0.5 * bite::bohr_per_angstrom;  // bohr
    q.push_back({0.4, {h[0] + d * u[0] / len, h[1] + d * u[1] / len, h[2] + d * u[2] / len}});
  }
  const dusk::Options o = scf_options(r);
  for (const bool ri : {false, true}) {
    auto make = [&](const dusk::Molecule& g, const std::vector<bite::PointCharge>& qq) {
      dusk::SCF scf = make_charged(g, o, qq);
      if (ri) scf.set_aux_basis(dusk::load_basis(g, "def2-universal-jkfit"));
      return scf;
    };
    dusk::SCF scf = make(m, q), scf0 = make(m, {});
    const dusk::Result res = scf.run(), res0 = scf0.run();
    REQUIRE(res.converged);
    REQUIRE(res0.converged);
    dusk::HessianAnalyticOptions raw;
    raw.grid_response = false;  // faster; the error of the fixed grid cancels in H(q) - H(0)
    const dusk::HessianResult a = dusk::hessian_analytic(scf, res, raw), a0 = dusk::hessian_analytic(scf0, res0, raw);
    const double steps[] = {5e-4, 1e-3, 2e-3};
    dusk::Matrix f[3];
    for (int k = 0; k < 3; ++k) {
      dusk::HessianOptions ho;
      ho.step = steps[k];
      f[k] = dusk::hessian_fd_scf(m, [&](const dusk::Molecule& g) { return make(g, q); }, ho).hessian;
    }
    const double effect = max_diff(a.hessian, a0.hessian);
    double best = 1;
    for (int k = 0; k < 2; ++k) {
      dusk::Matrix h5 = f[k];
      for (std::size_t i = 0; i < h5.a.size(); ++i) h5.a[i] = (4 * f[k].a[i] - f[k + 1].a[i]) / 3;
      const double d = max_diff(a.hessian, h5), d3 = max_diff(a.hessian, f[k]);
      MESSAGE(std::string(ri ? "water RHF RI-JK" : "water RHF") << ", charge 0.5 A from H, h = " << steps[k]
                                       << ": max |H_analytic - H_5point| = " << d << " (3-point " << d3
                                       << "), the charges change H by " << effect);
      best = std::min(best, d);
    }
    CHECK(best < 5e-7);
    CHECK(effect > 1e-2);
  }
}

TEST_CASE("slow-hessian: analytic Hessians in 2-20 point charges against 5-point differences of DUSK's gradients (water, NH3: RHF, PBE; CH2 triplet UKS PBE; grid 5; step study)") {
  // Five-point differences (4 H(h) - H(2h)) / 3 of SCF::gradient (grid response) at h = 2e-3 and 4e-3 bohr. HF: the
  // whole Hessian. PBE: the analytic Hessian holds the grid fixed, so the charges' part dH = H(q) - H(no charges) is
  // compared (the grid error of the second derivative cancels in it), and the whole Hessian is reported.
  struct Case {
    const char* id;
    const char* method;
    int ncharge;
  };
  const Case cases[] = {{"water_svp_hf", "hf", 2}, {"nh3_svp_hf", "hf", 20}, {"water_svp_hf", "pbe", 20},
                        {"nh3_svp_hf", "pbe", 2}, {"ch2_svp_upbe", "pbe", 8}};
  const double steps[] = {2e-3, 4e-3, 8e-3};
  for (const Case& c : cases) {
    const HessRef& r = ref(c.id);
    dusk::Options o = scf_options(r);
    o.method = c.method;
    const bool dft = std::string(c.method) != "hf";
    if (dft) o.grid_level = 5;
    const std::vector<bite::PointCharge> q = test_charges(c.ncharge);
    const dusk::HessianResult a = analytic_charged(r, o, q), a0 = analytic_charged(r, o, {});
    dusk::Matrix f[3], f0[3];
    for (int k = 0; k < 3; ++k) {
      dusk::HessianOptions ho;
      ho.step = steps[k];
      f[k] = dusk::hessian_fd_scf(molecule(r), [&](const dusk::Molecule& g) { return make_charged(g, o, q); }, ho).hessian;
      if (dft) f0[k] = dusk::hessian_fd_scf(molecule(r), [&](const dusk::Molecule& g) { return make_charged(g, o, {}); }, ho).hessian;
    }
    double worst = 0, best = 1;  // over the two steps
    for (int k = 0; k < 2; ++k) {
      dusk::Matrix h5 = a.hessian, d5 = a.hessian, da = a.hessian;
      for (std::size_t i = 0; i < h5.a.size(); ++i) {
        h5.a[i] = (4 * f[k].a[i] - f[k + 1].a[i]) / 3;
        if (dft) d5.a[i] = h5.a[i] - (4 * f0[k].a[i] - f0[k + 1].a[i]) / 3, da.a[i] = a.hessian.a[i] - a0.hessian.a[i];
      }
      const double full = max_diff(a.hessian, h5), three = max_diff(a.hessian, f[k]), part = dft ? max_diff(da, d5) : full;
      MESSAGE((std::string(c.id) + " " + c.method + (r.mult > 1 ? " (UKS)" : "")) << " in " << c.ncharge << " charges, h = " << steps[k]
                   << ": max |H_analytic - H_5point| = " << full << " (3-point " << three << ")"
                   << ", charges' part max |dH_analytic - dH_5point| = " << part
                   << ", the charges change H by " << max_diff(a.hessian, a0.hessian));
      worst = std::max(worst, part), best = std::min(best, part);
    }
    // measured (HF whole Hessian, PBE the charges' part): h = 2e-3 4e-8 .. 1.8e-7, h = 4e-3 4e-9 .. 8.6e-8. It is the noise of
    // the differences (forces to 1e-10 whatever the SCF solver, whose analytic Hessians agree to 3e-10);
    // the PBE whole Hessians 3.6e-7 .. 5.0e-7 (the fixed grid's error at level 5, as without charges)
    CHECK(best < 1e-7);
    CHECK(worst < 3e-7);
  }
}

TEST_CASE("hessian: analytic and finite-difference Hessians agree (with ECP: HI)") {
  // F6's central differences of analytic gradients: 4e-7 hartree/bohr^2 at step 1e-3 with this convergence (step study)
  {
    const HessRef& r = ref("water_svp_hf");
    const dusk::HessianResult a = dusk::hessian_analytic(molecule(r), "def2-svp", scf_options(r));
    const dusk::HessianResult f = dusk::hessian_fd(molecule(r), "def2-svp", scf_options(r));
    const double d = max_diff(a.hessian, f.hessian), dg = max_diff(a.gradient, f.gradient);
    MESSAGE("water HF: max |H_analytic - H_fd| = " << d << ", gradients differ by " << dg);
    CHECK(d < 2e-6);
    CHECK(dg < 1e-10);
    CHECK(a.energy == f.energy);
  }
  {  // density fitting: both differentiate the fitted energy
    const HessRef& r = ref("water_svp_hf_ri");
    const dusk::Options o = scf_options(r);
    dusk::SCF scf = make_scf_of(r, molecule(r), o);
    const dusk::Result res = scf.run();
    const dusk::HessianResult a = dusk::hessian_analytic(scf, res);
    const dusk::HessianResult f = dusk::hessian_fd_scf(molecule(r), [&](const dusk::Molecule& g) { return make_scf_of(r, g, o); });
    const double d = max_diff(a.hessian, f.hessian);
    MESSAGE("water HF, RI-JK: max |H_analytic - H_fd| = " << d);
    CHECK(d < 2e-6);
  }
  {  // iodine: def2-ECP (28 core electrons), the ECP second derivatives and derivative matrices of bite
    const dusk::Molecule hi = testing_dusk::make_mol({{53, {0, 0, 0}}, {1, {0.02, -0.03, 1.62}}});
    const dusk::Options o = very_tight();
    const dusk::HessianResult a = dusk::hessian_analytic(hi, "def2-svp", o);
    const dusk::HessianResult f = dusk::hessian_fd(hi, "def2-svp", o);
    const double d = max_diff(a.hessian, f.hessian);
    MESSAGE("HI HF (ECP): max |H_analytic - H_fd| = " << d << ", asymmetry " << a.asymmetry << " / " << f.asymmetry
               << ", H(z_I, z_I) = " << a.hessian(2, 2));
    CHECK(a.molecule.ncore.at(0) == 28);
    CHECK(d < 2e-6);
    CHECK(a.asymmetry < 1e-7);
    const dusk::Frequencies fa = dusk::frequencies(a.molecule, a.hessian), ff = dusk::frequencies(f.molecule, f.hessian);
    REQUIRE(fa.frequencies.size() == 1);
    MESSAGE("HI stretch: " << fa.frequencies[0] << " cm^-1 (analytic), " << ff.frequencies[0] << " (finite differences)");
    CHECK(std::abs(fa.frequencies[0] - ff.frequencies[0]) < 0.1);
  }
}

TEST_CASE("slow-hessian: analytic (fixed grid) and finite-difference (grid response) PBE0 Hessians, grid levels 3 and 5") {
  // the analytic Hessian holds the grid fixed, the differences of gradients move it with the atoms (grid_response):
  // they differ by the grid error of the second derivative, which the grid level controls
  const dusk::Molecule m = molecule(ref("water_svp_pbe"));
  for (int level : {3, 5}) {
    dusk::Options o = very_tight();
    o.method = "pbe0", o.grid_level = level;
    const dusk::HessianResult a = dusk::hessian_analytic(m, "def2-svp", o);
    const dusk::HessianResult f = dusk::hessian_fd(m, "def2-svp", o);
    const dusk::Frequencies fa = dusk::frequencies(m, a.hessian), ff = dusk::frequencies(m, f.hessian);
    double dn = 0;
    for (std::size_t k = 0; k < fa.frequencies.size(); ++k) dn = std::max(dn, std::abs(fa.frequencies[k] - ff.frequencies[k]));
    const double d = max_diff(a.hessian, f.hessian);
    MESSAGE("water PBE0 grid " << level << ": max |H_analytic(fixed grid) - H_fd(grid response)| = " << d
               << ", frequencies differ by " << dn << " cm^-1");
    if (level == 5) {
      CHECK(d < 5e-6);  // measured 5.4e-7
      CHECK(dn < 0.1);  // measured 0.003 cm^-1
    } else {
      CHECK(d < 1e-3);  // measured 2.9e-4, mostly in the translations and rotations that frequencies() projects out
      CHECK(dn < 1.0);  // measured 0.09 cm^-1
    }
  }
}

// W2: the pruned grid (levels 1-4: Lebedev 50 / 110 near the nucleus) puts its error into the grid-response term that the
// analytic Hessian leaves out; for this open-shell meta-GGA finer rules there (Core) or none pruned (Off) bring the
// analytic and finite-difference frequencies closer (docs/user-guide.md "Angular pruning and frequencies"; alanine's
// gaps do not depend on the pruning).
TEST_CASE("hessian: analytic DFT Hessian where tight functions move against a fixed grid (Br2 PBE/def2-TZVP)") {
  // on a fixed grid the stretching mode is 794i cm^-1; experiment 325
  dusk::Molecule m;
  m.atoms = {{35, {0, 0, 0}}, {35, {0, 0, 2.2813 / 0.529177210903}}};
  dusk::Options o;
  o.method = "pbe";
  o.verbosity = 0;
  o.convergence = dusk::Convergence::tight();
  const dusk::HessianResult a = dusk::hessian_analytic(m, "def2-tzvp", o), f = dusk::hessian_fd(m, "def2-tzvp", o);
  dusk::HessianAnalyticOptions raw;
  raw.grid_response = false;
  const dusk::HessianResult b = dusk::hessian_analytic(m, "def2-tzvp", o, raw);
  const double wa = dusk::frequencies(m, a.hessian).frequencies.back(), wf = dusk::frequencies(m, f.hessian).frequencies.back(),
               wb = dusk::frequencies(m, b.hessian).frequencies.front();
  MESSAGE("Br2: analytic " << wa << ", differences " << wf << ", fixed grid as it is " << wb << " cm^-1");
  CHECK(std::abs(wa - wf) < 0.1);
  CHECK(wb < -500);
  for (int x = 0; x < 3; ++x)
    for (int y = 0; y < 3; ++y) CHECK(std::abs(a.hessian(x, y) + a.hessian(x, 3 + y)) < 3e-7);  // rounding of the gradient over the step of the grid difference (1e-5)
}

TEST_CASE("hessian: grid_pruning Core and Off shrink the analytic / finite-difference frequency gap of the pruned grid (CH2 triplet TPSS, grid 3)") {
  const HessRef& r = ref("ch2_g3_svp_utpss");
  const dusk::Molecule m = molecule(r);
  dusk::Options o = scf_options(r);
  auto gap = [&](const dusk::HessianResult& a, const dusk::HessianResult& f) {
    const dusk::Frequencies fa = dusk::frequencies(m, a.hessian), ff = dusk::frequencies(m, f.hessian);
    double dn = 0;
    for (std::size_t k = 0; k < fa.frequencies.size(); ++k) dn = std::max(dn, std::abs(fa.frequencies[k] - ff.frequencies[k]));
    return dn;
  };
  REQUIRE(o.grid_pruning == dusk::GridPruning::On);
  dusk::HessianAnalyticOptions fixed;
  fixed.grid_response = false;
  o.grid_pruning = dusk::GridPruning::Core;
  const dusk::HessianResult a_core = dusk::hessian_analytic(m, "def2-svp", o, fixed), f_core = dusk::hessian_fd(m, "def2-svp", o);
  CHECK(f_core.energy == a_core.energy);
  o.grid_pruning = dusk::GridPruning::On;
  const dusk::HessianResult a_on = dusk::hessian_analytic(m, "def2-svp", o, fixed), f_on = dusk::hessian_fd(m, "def2-svp", o);
  o.grid_pruning = dusk::GridPruning::Off;
  const dusk::HessianResult a_off = dusk::hessian_analytic(m, "def2-svp", o, fixed), f_off = dusk::hessian_fd(m, "def2-svp", o);
  const double g_on = gap(a_on, f_on), g_core = gap(a_core, f_core), g_off = gap(a_off, f_off);
  MESSAGE("CH2 triplet TPSS/def2-SVP grid 3: analytic - finite-difference frequencies, pruned " << g_on << " cm^-1, core "
          << g_core << ", unpruned " << g_off << "; E(core) - E(pruned) " << a_core.energy - a_on.energy << " Eh");
  CHECK(gap(dusk::hessian_analytic(m, "def2-svp", o), f_off) < 0.01);  // with the grid response
  CHECK(g_on > 5);     // measured 6.57 cm^-1 (CLI runs at another geometry: 14.5 at grid 3, docs/user-guide.md)
  CHECK(g_core < 4.5);  // measured 3.91
  CHECK(g_off < 3.5);   // measured 2.92
}

// AG1: laplacian meta-GGAs. The fixed-density second derivatives of E_xc are five-point differences of the analytic
// first derivatives with one atom, its shells and its grid points moved (XC::hessian_displaced with the grid response,
// unlike the fixed grid of the other functionals), the response the central difference of Vxc along the trial density
// (as in the solver and TDDFT). Reference: differences of DUSK's own SCF gradients (with grid response; pyscf has no
// laplacian functionals), 5-point (4 H(h) - H(2h)) / 3 when `five`: the same quantity, so only the difference errors
// remain. Returns max |H_a - H_fd| and the largest frequency difference (cm^-1).
static std::pair<double, double> laplacian_vs_fd(const char* method, const dusk::Molecule& m, bool unr, int level,
                                                 dusk::GridPruning prune, bool five) {
  dusk::Options o = very_tight();
  o.method = method, o.grid_level = level, o.grid_pruning = prune;
  if (unr) o.reference = dusk::Reference::Unrestricted;
  const auto make = [&](const dusk::Molecule& g) { return dusk::SCF(g, dusk::load_basis(g, "def2-svp"), o); };
  dusk::SCF scf = make(m);
  const dusk::Result res = scf.run();
  REQUIRE(res.converged);
  const dusk::HessianResult a = dusk::hessian_analytic(scf, res);
  dusk::HessianOptions ho;
  ho.step = 1e-3;
  dusk::Matrix f = dusk::hessian_fd_scf(m, make, ho).hessian;
  double d35 = 0;
  if (five) {
    ho.step = 2e-3;
    const dusk::Matrix f2 = dusk::hessian_fd_scf(m, make, ho).hessian;
    dusk::Matrix f5 = f;
    for (std::size_t i = 0; i < f5.a.size(); ++i) f5.a[i] = (4 * f.a[i] - f2.a[i]) / 3;
    d35 = max_diff(f, f5), f = f5;
  }
  double tsum = 0;  // translation sums of the analytic Hessian: zero up to the differences (the grid moves with the atoms)
  const std::size_t na = m.atoms.size();
  for (std::size_t i = 0; i < 3 * na; ++i)
    for (std::size_t x = 0; x < 3; ++x) {
      double s = 0;
      for (std::size_t b = 0; b < na; ++b) s += a.hessian(i, 3 * b + x);
      tsum = std::max(tsum, std::abs(s));
    }
  const dusk::Frequencies fa = dusk::frequencies(a.molecule, a.hessian), ff = dusk::frequencies(a.molecule, f);
  double dn = 0;
  for (std::size_t k = 0; k < fa.frequencies.size(); ++k) dn = std::max(dn, std::abs(fa.frequencies[k] - ff.frequencies[k]));
  const double d = max_diff(a.hessian, f);
  MESSAGE(std::string(method) << (unr ? " UKS" : " RKS") << " grid " << level << std::string(prune == dusk::GridPruning::Core ? " Core" : "")
                 << ": max |H_analytic - H_fd" << (five ? "5" : "3") << "| = " << d << " (3- vs 5-point " << d35 << "), asymmetry "
                 << a.asymmetry << ", translation sums " << tsum << ", frequencies differ by " << dn << " cm^-1 (highest "
                 << fa.frequencies.back() << "), " << a.cphf_iterations << " CPHF iterations");
  CHECK(a.asymmetry < 1e-5);
  CHECK(tsum < 5e-6);
  return {d, dn};
}

TEST_CASE("hessian: analytic Hessian of laplacian meta-GGAs against differences of DUSK's gradients (water BR89 and r2SCAN-L, CH2 triplet UKS r2SCAN-L; grid 3)") {
  const dusk::Molecule w = testing_dusk::water(), ch2 = molecule(ref("ch2_g3_svp_utpss"));
  // measured: BR89 3.6e-7, r2SCAN-L 2.9e-6, CH2 UKS r2SCAN-L 4.8e-6 Eh/bohr^2 (the O(h^2) error of the 3-point
  // differences at 1e-3 bohr), frequencies <= 0.012 cm^-1, translation sums <= 6.1e-7
  for (const char* method : {"mgga_x_br89,gga_c_pbe", "r2scan-l"}) {
    const auto [d, dn] = laplacian_vs_fd(method, w, false, 3, dusk::GridPruning::Core, false);
    CHECK(d < 2e-5);
    CHECK(dn < 0.05);
  }
  const auto [d, dn] = laplacian_vs_fd("r2scan-l", ch2, true, 3, dusk::GridPruning::Core, false);
  CHECK(d < 2e-5);
  CHECK(dn < 0.05);
  // a closed shell: the unrestricted Hessian equals the restricted one
  dusk::Options o = very_tight();
  o.method = "r2scan-l", o.grid_level = 2;
  const dusk::HessianResult r = dusk::hessian_analytic(w, "def2-svp", o);
  o.reference = dusk::Reference::Unrestricted;
  const dusk::HessianResult u = dusk::hessian_analytic(w, "def2-svp", o);
  MESSAGE("water r2SCAN-L grid 2: max |H_UKS - H_RKS| = " << max_diff(r.hessian, u.hessian));
  CHECK(max_diff(r.hessian, u.hessian) < 1e-6);
}

TEST_CASE("slow-hessian: analytic Hessians of laplacian meta-GGAs against 5-point differences of DUSK's gradients (water BR89, r2SCAN-L, SCAN-L; CH2 triplet UKS BR89, r2SCAN-L; grids 4 and 5, Core pruning)") {
  const dusk::Molecule w = testing_dusk::water(), ch2 = molecule(ref("ch2_g3_svp_utpss"));
  for (int level : {4, 5})
    for (int c = 0; c < 5; ++c) {
      const char* method = c == 0 || c == 3 ? "mgga_x_br89,gga_c_pbe" : c == 1 || c == 4 ? "r2scan-l" : "scan-l";
      CAPTURE(level);
      CAPTURE(method);
      const auto [d, dn] = laplacian_vs_fd(method, c < 3 ? w : ch2, c >= 3, level, dusk::GridPruning::Core, true);
      // measured: <= 9.0e-6 (SCAN-L grid 4), 7.5e-6 (r2SCAN-L), 8.5e-8 (BR89) Eh/bohr^2; frequencies <= 0.019 cm^-1
      CHECK(d < 3e-5);
      CHECK(dn < 0.1);
    }
}

TEST_CASE("hessian: analytic CPHF converges with integral-direct J/K at a loose threshold; same bits every run") {
  // the J/K builders screen with an absolute threshold on |D| x bound: the response products of the small late CG
  // directions are computed on unit-scaled trials (src/hessian/analytic.cpp, mo_response). Before that, water
  // def2-SVP HF with jk = Direct stalled at integral_threshold 1e-10 and 1e-8 (60 iterations, std::runtime_error),
  // as did alanine def2-TZVP with recomputed integrals (memory_mb 1000) at the default 1e-12
  const dusk::Molecule m = testing_dusk::water();
  dusk::Options o = testing_dusk::tight();
  o.jk = dusk::JKMethod::Direct;
  const dusk::HessianResult ref = dusk::hessian_analytic(m, "def2-svp", o);
  for (const double thr : {1e-10, 1e-8}) {
    o.integral_threshold = thr;
    dusk::HessianResult h;
    REQUIRE_NOTHROW(h = dusk::hessian_analytic(m, "def2-svp", o));
    MESSAGE("water HF def2-SVP, jk = Direct, integral_threshold " << thr << ": " << h.cphf_iterations
            << " CPHF iterations (1e-14: " << ref.cphf_iterations << "), max |dH| = " << max_diff(h.hessian, ref.hessian));
    CHECK(h.cphf_iterations <= ref.cphf_iterations + 3);
    CHECK(max_diff(h.hessian, ref.hessian) < 1e-5);
  }
  // per-thread sums over a fixed block / shell-pair -> thread map: two runs give the same bits (PBE: XC and exact J)
  dusk::Options k = testing_dusk::tight();
  k.method = "pbe";
  dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), k);
  const dusk::Result r = scf.run();
  const dusk::HessianResult a = dusk::hessian_analytic(scf, r), b = dusk::hessian_analytic(scf, r);
  CHECK(a.hessian.a == b.hessian.a);
}

TEST_CASE("hessian: analytic Hessian called inside a parallel region (team of one thread, four requested)") {
  // the per-thread sums are sized for Options::threads; the threads that the inner region does not get leave theirs empty
  // (it was a segmentation fault). Restricted and unrestricted XC, exact J and K. Tolerance fixed before the run
  for (const bool open : {false, true}) {
    const dusk::Molecule m = open ? molecule(ref("nh2_svp_uhf")) : testing_dusk::water();
    dusk::Options o = testing_dusk::tight(open);
    o.method = open ? "b3lyp" : "pbe", o.grid_level = 1, o.threads = 4;
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
    const dusk::Result r = scf.run();
    const dusk::HessianResult a = dusk::hessian_analytic(scf, r);
    dusk::HessianResult b;
    std::string error;
    const int levels = omp_get_max_active_levels();
    omp_set_max_active_levels(1);
#pragma omp parallel num_threads(2)
#pragma omp master
    try {
      b = dusk::hessian_analytic(scf, r);
    } catch (const std::exception& e) {
      error = e.what();
    }
    omp_set_max_active_levels(levels);
    REQUIRE(error == "");
    MESSAGE(o.method << ": max |dH| inside a parallel region = " << max_diff(a.hessian, b.hessian));
    CHECK(max_diff(a.hessian, b.hessian) < 1e-10);
  }
}

TEST_CASE("hessian: analytic CPHF in batches (memory_mb) gives the unbatched Hessian; refusals name the Hessian") {
  // U11: the right-hand sides go through the response products in batches that fit 1/4 of memory_mb
  // (HessianAnalyticOptions::cphf_batch forces the size); only the J/K screening maxima of a call change
  const dusk::Molecule m = testing_dusk::water();
  for (const char* method : {"hf", "pbe", "wb97x"}) {  // wB97X: RI-J/K and the fitted short-range exchange (V8)
    dusk::Options o = testing_dusk::tight();
    o.method = method;
    const bool rsh = std::string(method) == "wb97x";
    if (rsh) o.grid_level = 1;
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
    if (rsh) scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    dusk::HessianAnalyticOptions ho;
    const dusk::HessianResult a = dusk::hessian_analytic(scf, r, ho);
    for (int b : {1, 4}) {
      ho.cphf_batch = b;
      const dusk::HessianResult h = dusk::hessian_analytic(scf, r, ho);
      MESSAGE("water " << std::string(method) << ": CPHF batches of " << b << " of 9: max |H - H_unbatched| = " << max_diff(h.hessian, a.hessian)
                       << ", " << h.cphf_iterations << " / " << a.cphf_iterations << " iterations");
      CHECK(max_diff(h.hessian, a.hessian) < 1e-12);
      CHECK(h.cphf_iterations == a.cphf_iterations);
    }
    ho.cphf_batch = -1;
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r, ho), std::invalid_argument);
  }
  const auto message = [&](const dusk::Options& o) {
    dusk::Molecule t = m;
    if (o.reference == dusk::Reference::RestrictedOpen) t.multiplicity = 3;
    try {
      dusk::hessian_analytic(t, "def2-svp", o);
    } catch (const std::invalid_argument& e) {
      return std::string(e.what());
    }
    return std::string("no exception");
  };
  dusk::Options rohf = testing_dusk::tight(), cosx = rohf;
  rohf.reference = dusk::Reference::RestrictedOpen;
  cosx.jk = dusk::JKMethod::COSX;
  for (const std::string& w : {message(rohf), message(cosx)}) {
    MESSAGE(w);
    CHECK(w.rfind("hessian_analytic: ", 0) == 0);
    CHECK(w.find("Hessian", 18) != std::string::npos);
    CHECK(w.find("gradient") == std::string::npos);
  }
}

namespace {
// The XC response of the CPHF from occupied-orbital factors, which the program takes only where the grid is much work, against the full
// density changes; and the block solver against a tight reference
struct XcResponse {
  const char *method, *basis;
  bool open;
  int grid, batch;
  double screening;  // HessianAnalyticOptions::cphf_xc_screening
  int restarts;      // at least
  int kernel = 0;    // HessianAnalyticOptions::cphf_grid_level
};

void check_xc_response(std::initializer_list<XcResponse> cases) {
  for (const XcResponse c : cases) {
    const dusk::Molecule m = c.open ? molecule(ref("ch2_svp_uhf")) : testing_dusk::water();
    dusk::Options o = testing_dusk::tight();
    o.method = c.method, o.grid_level = c.grid;
    if (c.open) o.reference = dusk::Reference::Unrestricted;
    dusk::SCF scf(m, dusk::load_basis(m, c.basis), o);
    scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    dusk::HessianAnalyticOptions ho;
    ho.cphf_tolerance = 1e-9, ho.cphf_batch = c.batch, ho.cphf_xc_screening = c.screening;
    ho.cphf_grid_level = c.kernel;
    ho.grid_response = false;  // the same in all of them, and most of the time on grid 5
    ho.cphf_block = false;  // the conjugate gradients first
    const dusk::HessianResult occ = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_block = true;  // the block solver tightens the screening itself, up to none
    const dusk::HessianResult block = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_block = false;
    ho.cphf_xc_occupied = false;
    const dusk::HessianResult full = dusk::hessian_analytic(scf, r, ho);
    const double d = max_diff(occ.hessian, full.hessian);
    const std::string name = std::string(c.method) + "/" + c.basis + (c.open ? " UKS CH2" : " RKS water") + ", grid " + std::to_string(c.grid) + ", kernel " + std::to_string(c.kernel);
    MESSAGE(name << ", batch " << c.batch << ", screening " << c.screening << ": max |dH| = " << d << ", iterations " << occ.cphf_iterations
                 << " / " << full.cphf_iterations << ", restarts " << occ.cphf_restarts);
    CHECK(d < (c.screening <= 1 ? 1e-10 : 1e-9));
    if (c.screening == 0 || c.screening >= 1e5) {  // the last solution is the exact one, with its number of iterations
      CHECK(d < 1e-12);
      CHECK(occ.cphf_iterations == full.cphf_iterations);
    }
    CHECK(occ.cphf_restarts >= c.restarts);
    CHECK(full.cphf_restarts == 0);
    // The error of `full` itself (linear in its residual) is about 1e-10, that of the block solver far less: a tight reference
    ho.cphf_tolerance = 1e-12;
    const dusk::HessianResult tight = dusk::hessian_analytic(scf, r, ho);
    const double e = max_diff(block.hessian, tight.hessian);
    MESSAGE("against 1e-12: block solver max |dH| = " << e << ", conjugate gradients " << max_diff(full.hessian, tight.hessian) << "; rounds "
                                                      << block.cphf_iterations << ", restarts " << block.cphf_restarts);
    CHECK(block.cphf_block);
    CHECK(e < (c.screening <= 1 ? 1e-10 : 1e-9));
    CHECK(block.cphf_restarts >= c.restarts);
  }
}
}  // namespace

TEST_CASE("hessian: XC response of the CPHF from occupied-orbital factors against the full density changes (fine grid, fallback)") {
  check_xc_response({// diffuse functions; the coarse grid is little work and takes the full density changes, the fine ones do not
                     {"pbe", "def2-svpd", false, 2, 0, 1, 0}, {"pbe", "def2-svpd", false, 5, 0, 1, 0},
                     // a screening far too loose: the check finds it and the iterations go on
                     {"pbe", "def2-svpd", false, 5, 0, 1e4, 1}, {"b3lyp", "def2-svpd", true, 5, 0, 1e3, 1}});
}

TEST_CASE("slow-hessian: XC response of the CPHF from occupied-orbital factors: LDA, meta-GGA, open shells, small batches, coarser kernel, breakdown") {
  check_xc_response({{"svwn", "def2-svpd", false, 5, 0, 1, 0}, {"b3lyp", "def2-tzvp", false, 5, 0, 1, 0},
                     {"r2scan", "def2-svpd", true, 5, 0, 1, 0}, {"tpss", "def2-svpd", true, 5, 0, 1, 0},
                     // one trial per J/K batch; nothing left out
                     {"pbe", "def2-svpd", false, 5, 1, 1, 0}, {"pbe", "def2-svpd", false, 5, 0, 0, 0},
                     // so loose that the CG itself breaks down: solved again without a screening
                     {"b3lyp", "def2-svpd", true, 5, 0, 1e5, 1}, {"pbe", "def2-svpd", false, 5, 0, 1e9, 1},
                     // the kernel from a coarser grid
                     {"pbe", "def2-svpd", false, 5, 0, 1, 0, 4}, {"b3lyp", "def2-svpd", true, 5, 0, 1, 0, 4},
                     {"tpss", "def2-svpd", true, 5, 0, 1, 0, 4}});
}

TEST_CASE("hessian: analytic Hessian, what is refused and the options") {
  const dusk::Molecule m = testing_dusk::water();
  dusk::Options o = testing_dusk::tight();
  {
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
    const dusk::Result r = scf.run();
    dusk::HessianAnalyticOptions ho;
    ho.cphf_tolerance = 0;
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r, ho), std::invalid_argument);
    ho = {};
    ho.cphf_max_iterations = 0;
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r, ho), std::invalid_argument);
    ho.cphf_max_iterations = 2;  // not enough
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r, ho), std::runtime_error);
    // a loose CPHF tolerance shows in cphf_residual, not in the asymmetry (that sees only errors of the response products)
    ho = {};
    const dusk::HessianResult tight = dusk::hessian_analytic(scf, r, ho);
    ho.cphf_tolerance = 1e-4;
    const dusk::HessianResult loose = dusk::hessian_analytic(scf, r, ho);
    MESSAGE("water HF, tight SCF: CPHF 1e-9 " << tight.cphf_iterations << " iterations, asymmetry " << tight.asymmetry
               << "; CPHF 1e-4 " << loose.cphf_iterations << " iterations, asymmetry " << loose.asymmetry
               << ", max |dH| = " << max_diff(tight.hessian, loose.hessian));
    CHECK(loose.cphf_iterations < tight.cphf_iterations);
    CHECK(tight.cphf_residual < 1e-9);
    CHECK(loose.cphf_residual < 1e-4);
    CHECK(loose.cphf_residual > 1e-9);
    CHECK(max_diff(tight.hessian, loose.hessian) < 1e-4);
    // another object's Result
    dusk::SCF other(m, dusk::load_basis(m, "def2-svp"), o);
    CHECK_THROWS_AS(dusk::hessian_analytic(other, r), std::logic_error);
    const dusk::Result r2 = other.run();
    CHECK_THROWS_AS(dusk::hessian_analytic(other, r), std::invalid_argument);
    CHECK_NOTHROW(dusk::hessian_analytic(other, r2));
  }
  dusk::Options u = o;  // an unrestricted laplacian meta-GGA: refused before AG1, covered now
  u.reference = dusk::Reference::Unrestricted;
  u.method = "r2scan-l";
  u.grid_level = 1;
  CHECK_NOTHROW(dusk::hessian_analytic(m, "sto-3g", u));
  dusk::Options x2c = o;
  x2c.relativity = dusk::Relativity::X2C;
  CHECK_THROWS_AS(dusk::hessian_analytic(m, "def2-svp", x2c), std::invalid_argument);
  for (const char* method : {"wb97x-v", "b2plyp"}) {  // VV10, double hybrid (laplacian meta-GGAs covered since AG1)
    dusk::Options k = o;
    k.method = method;
    k.grid_level = 1;
    CHECK_THROWS_AS(dusk::hessian_analytic(m, "sto-3g", k), std::invalid_argument);
  }
  dusk::Options solv = o;
  solv.solvent.name = "water";
  CHECK_THROWS_AS(dusk::hessian_analytic(m, "def2-svp", solv), std::invalid_argument);
  for (int c = 0; c < 3; ++c) {  // unrestricted references refuse the same: VV10, C-PCM, COSX
    dusk::Options k = o;
    k.reference = dusk::Reference::Unrestricted;
    k.grid_level = 1;
    if (c == 0) k.method = "wb97x-v";
    if (c == 1) k.solvent.name = "water";
    if (c == 2) k.jk = dusk::JKMethod::COSX;
    CAPTURE(c);
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), k);
    const dusk::Result r = scf.run();
    REQUIRE(r.converged);
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r), std::invalid_argument);
  }
  // range-separated hybrids that stay refused now that RI-K is covered (V8), restricted and unrestricted, with an
  // auxiliary basis: VV10 (wB97X-V), COSX exchange of wB97X (the range-separated meta-GGA M11 is covered since V9:
  // "slow-hessian: analytic RI-JK Hessian of a range-separated meta-GGA hybrid against pyscf (M11; restricted, unrestricted)")
  for (int c = 0; c < 4; ++c) {
    dusk::Options k = o;
    k.grid_level = 1;
    if (c % 2) k.reference = dusk::Reference::Unrestricted;
    k.method = c < 2 ? "wb97x-v" : "wb97x";
    if (c >= 2) k.jk = dusk::JKMethod::COSX;
    CAPTURE(c);
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), k);
    scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    REQUIRE(r.converged);
    CHECK_THROWS_AS(dusk::hessian_analytic(scf, r), std::invalid_argument);
  }
}

// Message of the std::invalid_argument that f() throws ("" if it throws none)
template <class F>
static std::string refusal(F&& f) {
  try {
    f();
  } catch (const std::invalid_argument& e) {
    return e.what();
  }
  return {};
}

// The fitting basis with its first shell repeated: an exactly singular metric, inverted as a pseudo-inverse
static bite::Basis dependent_aux(const dusk::Molecule& m) {
  const bite::Basis aux = dusk::load_basis(m, "def2-universal-jkfit");
  std::vector<bite::Shell> shells(aux.input_shells().begin(), aux.input_shells().end());
  shells.push_back(shells.front());
  return bite::Basis(shells, aux.angular(), aux.normalization());
}

TEST_CASE("hessian: analytic Hessian refusals (dependent fit) and meta-GGA FD") {
  const dusk::Molecule m = testing_dusk::water();
  {  // a linearly dependent fitting metric: Coulomb (RHF, UHF with RI-JK) and wB97X (its erfc metric is better conditioned than the Coulomb one in every basis tried, so the Coulomb
    // check fires first and the erfc-worded branch of add_ri_parts is defensive)
    for (int c = 0; c < 3; ++c) {
      dusk::Options o = testing_dusk::tight();
      o.grid_level = 1;
      if (c == 1) o.reference = dusk::Reference::Unrestricted;
      if (c == 2) o.method = "wb97x";
      CAPTURE(c);
      dusk::SCF scf(m, dusk::load_basis(m, "sto-3g"), o);
      scf.set_aux_basis(dependent_aux(m));
      const dusk::Result r = scf.run();
      REQUIRE(r.converged);
      const std::string what = refusal([&] { dusk::hessian_analytic(scf, r); });
      MESSAGE("c = ", c, ": ", what);
      CHECK(what.find("hessian_analytic:") != std::string::npos);
      CHECK(what.find("linearly dependent") != std::string::npos);
      CHECK_THROWS_AS(dusk::hessian_analytic(scf, r), std::invalid_argument);
    }
  }
  {  // hessian_fd with a tau meta-GGA (TPSS, r2SCAN): symmetric, translation invariant (rows sum to zero over the atoms),
     // three zero rotational modes plus three translations in the frequencies
    for (const char* method : {"tpss", "r2scan"}) {
      dusk::Options o = very_tight();
      o.method = method;
      o.grid_level = 2;
      CAPTURE(method);
      const dusk::HessianResult h = dusk::hessian_fd(m, "sto-3g", o);
      double asum = 0, big = 0;
      for (std::size_t i = 0; i < 9; ++i)
        for (std::size_t x = 0; x < 3; ++x) {
          double s = 0;
          for (std::size_t a = 0; a < 3; ++a) s += h.hessian(i, 3 * a + x);
          asum = std::max(asum, std::abs(s));
          big = std::max(big, std::abs(h.hessian(i, i)));
        }
      MESSAGE(method, ": asymmetry ", h.asymmetry, ", max |translation sum| ", asum, " (max diagonal ", big, ")");
      CHECK(h.asymmetry < 1e-5);
      CHECK(asum < 1e-5);
    }
  }
}

TEST_CASE("hessian: methods without gradients throw at the reference geometry") {
  const dusk::Molecule m = testing_dusk::water();
  int calls = 0;
  dusk::HessianOptions ho;
  ho.on_evaluation = [&](int, int) { ++calls; };
  // (X2C has a gradient and an FD Hessian since V6, 2026-12-19: test_x2c "slow-x2c: finite-difference Hessian ...")
  dusk::Options cosx = testing_dusk::tight();
  cosx.jk = dusk::JKMethod::COSX;
  CHECK_THROWS_AS(dusk::hessian_fd(m, "def2-svp", cosx, ho), std::invalid_argument);
  CHECK(calls == 0);
}

TEST_CASE("slow-hessian: NH3 HF, CO2 HF (linear), water and NH3 PBE (grid 5) against pyscf") {
  check_fd("nh3_svp_hf");
  check_fd("co2_svp_hf");
  check_fd("water_svp_pbe");
  check_fd("nh3_svp_pbe");
}

TEST_CASE("slow-hessian: UKS-PBE (grid 5) Hessians and frequencies of NH2 and triplet CH2 against pyscf") {
  check_fd("nh2_svp_upbe");
  check_fd("ch2_svp_upbe");
}

TEST_CASE("slow-hessian: step study, water HF and PBE/def2-SVP, two SCF convergences") {
  // max |H - H_pyscf| against the step: the step^2 truncation error (1e-5 at 5e-3 bohr) against the noise of the
  // gradients, which grows as 1/step (Convergence::tight(): ~4e-6 at 1e-3; very_tight(): ~5e-7). docs/hessian.md
  for (const char* id : {"water_svp_hf", "water_svp_pbe"}) {
    const HessRef& r = ref(id);
    for (int conv = 0; conv < 2; ++conv) {
      dusk::Options o = conv ? scf_options(r) : testing_dusk::tight();
      o.method = r.method;
      if (r.grid_level) o.grid_level = r.grid_level;
      for (double step : {2e-2, 1e-2, 5e-3, 2.5e-3, 1e-3, 5e-4, 2e-4}) {
        dusk::HessianOptions ho;
        ho.step = step;
        const dusk::HessianResult h = dusk::hessian_fd(molecule(r), "def2-svp", o, ho);
        double dmax = 0;
        for (std::size_t k = 0; k < h.hessian.a.size(); ++k) dmax = std::max(dmax, std::abs(h.hessian.a[k] - r.H[k]));
        const dusk::Frequencies f = dusk::frequencies(molecule(r), h.hessian);
        double dn = 0;
        for (std::size_t k = 0; k < f.frequencies.size(); ++k) dn = std::max(dn, std::abs(f.frequencies[k] - r.freq[k]));
        const std::string name = std::string(id) + (conv ? " very tight" : " tight");
        MESSAGE(name << ", step " << step << ": max |dH| " << dmax
                                << ", asymmetry " << h.asymmetry << ", max |dnu| " << dn << " cm^-1");
        if (step >= 1e-3 && step <= 2.5e-3) CHECK(dmax < 1e-5);  // tight, PBE, 5e-4: 2.5e-5 (noise)
        if (step >= 1e-2) CHECK(dmax > 1e-5);  // the truncation error is visible: the reference is sensitive
      }
    }
  }
}

namespace {

struct SymRef {
  const char* id;
  int sigma;
  std::vector<int> Z;
  std::vector<double> x;  // bohr, turned, shifted and displaced by up to 1e-5 bohr per coordinate
};
const SymRef kSymRefs[] = {
#define DUSK_THERMO_SYM
#include "ref/thermo_pyscf.inc"
#undef DUSK_THERMO_SYM
};
struct QrrhoRef {
  const char* id;
  int qrrho, enthalpy;
  double freq0, bav, T, p;
  std::vector<double> v;  // pyscf's S_vib, E_vib, S_tot, H_tot, G_tot; S_vib, E_vib of the papers' formulas (CODATA 2018)
};
const QrrhoRef kQrrhoRefs[] = {
#define DUSK_THERMO_QRRHO
#include "ref/thermo_pyscf.inc"
#undef DUSK_THERMO_QRRHO
};

dusk::Molecule molecule(const SymRef& r) {
  dusk::Molecule m;
  for (std::size_t i = 0; i < r.Z.size(); ++i) m.atoms.push_back({r.Z[i], {r.x[3 * i], r.x[3 * i + 1], r.x[3 * i + 2]}});
  return m;
}

// every coordinate displaced by a uniform amount in [-amp, amp] (a fixed linear congruential sequence)
dusk::Molecule shaken(dusk::Molecule m, double amp, unsigned seed) {
  unsigned long long s = seed;
  for (auto& a : m.atoms)
    for (double& x : a.position) {
      s = s * 6364136223846793005ULL + 1442695040888963407ULL;
      x += amp * (2.0 * static_cast<double>(s >> 11) / 9007199254740992.0 - 1.0);
    }
  return m;
}

}  // namespace

TEST_CASE("hessian: rotational symmetry numbers against pyscf (15 molecules, perturbed)") {
  // pyscf's value of the undisplaced geometry (its detect_symm, tolerance 1e-5, already loses the symmetry of most of
  // the displaced ones); the same with a further 1e-3 bohr of noise; a tolerance below the noise finds only the identity
  REQUIRE(std::size(kSymRefs) == 15);
  for (const auto& r : kSymRefs) {
    const dusk::Molecule m = molecule(r);
    const int s = dusk::rotational_symmetry_number(m);
    const int s3 = dusk::rotational_symmetry_number(shaken(m, 1e-3, 7));
    const int tight = dusk::rotational_symmetry_number(m, 1e-7);
    MESSAGE(std::string(r.id) << ": sigma " << s << " (pyscf " << r.sigma << "), +1e-3 bohr noise " << s3 << ", tolerance 1e-7 " << tight);
    CHECK(s == r.sigma);
    CHECK(s3 == r.sigma);
    CHECK(tight == (std::string(r.id) == "h2" ? 2 : 1));  // two atoms are always on a line through their centre
  }
  // the atoms in another order
  dusk::Molecule sf6 = molecule(kSymRefs[7]);
  REQUIRE(std::string(kSymRefs[7].id) == "sf6");
  std::reverse(sf6.atoms.begin(), sf6.atoms.end());
  CHECK(dusk::rotational_symmetry_number(sf6) == 24);
  // masses: HDO has no C2; 18O2-free water stays 2 with explicit isotope-averaged masses
  const dusk::Molecule h2o = molecule(kSymRefs[0]);
  CHECK(dusk::rotational_symmetry_number(h2o, dusk::kSymmetryTolerance, {15.999, 2.014, 1.008}) == 1);
  CHECK(dusk::rotational_symmetry_number(h2o, dusk::kSymmetryTolerance, {15.999, 1.008, 1.008}) == 2);
  // a real distortion (one O-H bond 0.05 bohr longer) lowers the symmetry
  dusk::Molecule bent = h2o;
  for (int k = 0; k < 3; ++k) bent.atoms[1].position[k] += 0.05 * (bent.atoms[1].position[k] - bent.atoms[0].position[k]);
  CHECK(dusk::rotational_symmetry_number(bent) == 1);
  // an atom
  dusk::Molecule ar;
  ar.atoms.push_back({18, {0.1, 0.2, 0.3}});
  CHECK(dusk::rotational_symmetry_number(ar) == 1);
  // geomeTRIC minima of the Hessian references: thermo detects the symmetry number gen_hessian_refs.py gave pyscf
  for (const auto& r : kRefs) {
    const dusk::Molecule m = molecule(r);
    const dusk::Frequencies f = dusk::frequencies(m, matrix(r.H));
    const dusk::Thermo t = dusk::thermo(m, f, r.e0);
    CHECK(t.symmetry_detected);
    CHECK(t.symmetry_number == r.sigma);
    CHECK(t.g == dusk::thermo(m, f, r.e0, 298.15, 101325.0, r.sigma).g);
    CHECK(!dusk::thermo(m, f, r.e0, 298.15, 101325.0, 1).symmetry_detected);
  }
  CHECK_THROWS_AS(dusk::rotational_symmetry_number(dusk::Molecule{}), std::invalid_argument);
  CHECK_THROWS_AS(dusk::rotational_symmetry_number(h2o, 0.0), std::invalid_argument);
  CHECK_THROWS_AS(dusk::rotational_symmetry_number(h2o, dusk::kSymmetryTolerance, {1.0}), std::invalid_argument);
}

TEST_CASE("hessian: quasi-RRHO thermochemistry against pyscf.hessian.thermo (Grimme entropy, Head-Gordon energy)") {
  // ethanol with fixed frequencies (tools/gen_thermo_refs.py FREQS: one imaginary, low modes from 12 cm^-1); pyscf
  // itself was checked there against the published formulas. Constants: CODATA 2018 here, 2014 in pyscf (S_vib
  // differs by 5e-7 relative, E_vib by 3e-8); the generator's formulas use CODATA 2018 (to 1e-12 relative)
  const std::vector<double> freqs = {-35.0, 12.0, 48.0, 95.0, 160.0, 250.0, 410.0, 800.0, 880.0, 1030.0, 1090.0,
                                     1150.0, 1270.0, 1380.0, 1410.0, 1460.0, 1500.0, 2950.0, 3000.0, 3050.0, 3700.0};
  const SymRef& eth = kSymRefs[14];
  REQUIRE(std::string(eth.id) == "ethanol");
  const dusk::Molecule m = molecule(eth);
  dusk::Frequencies f;
  f.frequencies = freqs;
  for (const auto& a : m.atoms) f.masses.push_back(dusk::atomic_mass(a.Z));
  REQUIRE(std::size(kQrrhoRefs) == 12);
  for (const auto& r : kQrrhoRefs) {
    dusk::ThermoOptions o;
    o.temperature = r.T, o.pressure = r.p;
    o.qrrho_entropy = r.qrrho != 0, o.qrrho_enthalpy = r.enthalpy != 0;
    o.qrrho_freq0 = r.freq0, o.qrrho_bav = r.bav;
    const dusk::Thermo t = dusk::thermo(m, f, -154.0, o);
    MESSAGE(std::string(r.id) << " T = " << r.T << ": dS_vib " << t.s_vib - r.v[0] << ", dE_vib " << t.e_vib - r.v[1] << ", dS "
                 << t.s - r.v[2] << ", dH " << t.h - r.v[3] << ", dG " << t.g - r.v[4]);
    CHECK(t.symmetry_number == 1);
    CHECK(std::abs(t.s_vib - r.v[0]) < 5e-11);
    CHECK(std::abs(t.e_vib - r.v[1]) < 5e-9);
    CHECK(std::abs(t.s - r.v[2]) < 1e-10);
    CHECK(std::abs(t.h - r.v[3]) < 5e-9);
    CHECK(std::abs(t.g - r.v[4]) < 5e-8);
    // the same constants: the generator's own implementation of the published formulas
    CHECK(std::abs(t.s_vib - r.v[5]) < 1e-12 * r.v[5]);
    CHECK(std::abs(t.e_vib - r.v[6]) < 1e-12 * r.v[6]);
    CHECK(t.qrrho_entropy == o.qrrho_entropy);
    CHECK(t.qrrho_enthalpy == o.qrrho_enthalpy);
    if (!r.qrrho && !r.enthalpy) CHECK(t.g == dusk::thermo(m, f, -154.0, r.T, r.p).g);  // RRHO is the default
    if (r.qrrho && r.bav == 0) CHECK(t.qrrho_bav > 1e-46);  // the molecule's mean moment, resolved
  }
  // the low modes lower S (the free rotor of a 12 cm^-1 mode has far less entropy than its oscillator), the energy
  // tends to RT/2 per low mode; the harmonic ZPE is unchanged
  dusk::ThermoOptions q;
  q.qrrho_entropy = q.qrrho_enthalpy = true;
  const dusk::Thermo tq = dusk::thermo(m, f, 0.0, q), th = dusk::thermo(m, f, 0.0);
  CHECK(tq.s_vib < th.s_vib);
  CHECK(tq.zpe == th.zpe);
  CHECK(tq.cv == th.cv);
  // input checks
  dusk::ThermoOptions bad;
  bad.qrrho_freq0 = 0;
  CHECK_THROWS_AS(dusk::thermo(m, f, 0.0, bad), std::invalid_argument);
  bad = {};
  bad.qrrho_bav = -1e-44;
  CHECK_THROWS_AS(dusk::thermo(m, f, 0.0, bad), std::invalid_argument);
  bad = {};
  bad.symmetry_tolerance = 0;
  CHECK_THROWS_AS(dusk::thermo(m, f, 0.0, bad), std::invalid_argument);
}
