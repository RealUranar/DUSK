// CASCI / full CI (dusk/ci.hpp) against pyscf mcscf.CASCI + fci.direct_spin1 (tools/gen_ci_refs.py, tests/ref/ci_pyscf.inc)
// and internal checks: traces, partial traces of the 2-RDM, energy from the RDMs, single-determinant limits.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/grid.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/ci.hpp"
#include "dusk/ecp.hpp"
#include "dusk/perturbation.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances fixed before the comparison was run (issue #42): energies 1e-9 Eh, RDM elements 1e-8
constexpr double kEnergyTol = 1e-9;
constexpr double kRdmTol = 1e-8;     // RDM elements, <S^2>, natural occupations
constexpr double kPointTol = 1e-8;   // densities and pair densities at points, relative to max(1, |value|)
constexpr double kPhiTol = 1e-6;     // |phi_t(R0)|, relative: the orbitals are the same
constexpr double kSumTol = 1e-9;     // traces and sum rules
constexpr double kCumulantTol = 1e-12;

struct RootRef {
  double e, s2;
  std::vector<double> nocc, rho_a, rho_b, pair, pair_ab, dm1a, dm1b, dm2aa, dm2ab, dm2bb;
};
struct CaseRef {
  const char* name;
  double e_scf;
  std::vector<double> abs_phi0;
  std::vector<RootRef> roots;
};
const std::vector<CaseRef>& refs() {
  static const std::vector<CaseRef> r = {
#include "ref/ci_pyscf.inc"
  };
  return r;
}
const CaseRef& ref(const std::string& name) {
  for (const CaseRef& r : refs())
    if (name == r.name) return r;
  throw std::runtime_error("no CI reference " + name);
}

// as tools/gen_ci_refs.py
constexpr double kR0[3] = {0.41, 0.27, 0.13};
constexpr double kPoints[3][3] = {{0.1, 0.2, 0.3}, {0.5, -0.4, 1.0}, {-0.7, 0.9, -0.6}};
constexpr int kPairs[4][2] = {{0, 1}, {1, 2}, {2, 2}, {0, 0}};

Molecule lih() { return make_mol({{3, {0, 0, 0}}, {1, {0, 0, 1.6}}}); }
Molecule ch2(int mult) { return make_mol({{6, {0, 0, 0}}, {1, {0, 0.99231, -0.42121}}, {1, {0, -0.99231, -0.42121}}}, 0, mult); }

struct Run {
  Molecule mol;
  bite::Basis basis;
  std::unique_ptr<SCF> scf;
  Result hf;
  Run(Molecule m, const char* b, bool rohf) : mol(std::move(m)), basis(load_basis(mol, b)) {
    Options o = tight();
    o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
    if (rohf) o.reference = Reference::RestrictedOpen;
    scf = std::make_unique<SCF>(mol, basis, o);
    hf = scf->run();
    REQUIRE(hf.converged);
  }
};

std::vector<double> ao_at(const bite::Basis& b, const double* p) {
  std::vector<double> ao(b.nbf());
  bite::ao_values(b, 1, p, 0, ao.data());
  return ao;
}
// active orbital values at p
std::vector<double> phi_at(const Run& R, const CIResult& r, const double* p) {
  const std::vector<double> ao = ao_at(R.basis, p);
  const Matrix& C = R.hf.wfn.C[0];
  std::vector<double> phi(r.active_orbitals, 0.0);
  for (int t = 0; t < r.active_orbitals; ++t)
    for (std::size_t mu = 0; mu < ao.size(); ++mu) phi[t] += C(mu, r.frozen_core + t) * ao[mu];
  return phi;
}

double pair_density(const Matrix& d2, const std::vector<double>& a, const std::vector<double>& b) {
  const std::size_t n = a.size();
  double s = 0;
  for (std::size_t t = 0; t < n; ++t)
    for (std::size_t u = 0; u < n; ++u)
      for (std::size_t v = 0; v < n; ++v)
        for (std::size_t w = 0; w < n; ++w) s += d2(t * n + u, v * n + w) * a[t] * a[u] * b[v] * b[w];
  return s;
}

// worst deviations of one case, printed for the record
void compare(const char* name, const Run& R, const CIOptions& o) {
  const CaseRef& c = ref(name);
  const std::string label = name;
  CAPTURE(label);
  CHECK(std::abs(R.hf.energy - c.e_scf) < 1e-8);
  const CIResult r = ci(*R.scf, R.hf, o);
  REQUIRE(r.roots.size() == c.roots.size());
  const int n = r.active_orbitals;
  const std::vector<double> phi0 = phi_at(R, r, kR0);
  REQUIRE(phi0.size() == c.abs_phi0.size());
  // the same orbitals: only where they are unique (the cases with MO-basis RDMs; LiH has degenerate pi orbitals,
  // ROHF orbitals depend on the canonicalisation)
  if (!c.roots[0].dm1a.empty())
    for (int t = 0; t < n; ++t) CHECK(std::abs(std::abs(phi0[t]) - c.abs_phi0[t]) < kPhiTol * std::max(1.0, c.abs_phi0[t]));
  std::vector<std::vector<double>> phi(3);
  for (int i = 0; i < 3; ++i) phi[i] = phi_at(R, r, kPoints[i]);
  double de = 0, ds2 = 0, docc = 0, dpt = 0, drdm = 0;
  for (std::size_t k = 0; k < r.roots.size(); ++k) {
    const CIRoot& x = r.roots[k];
    const RootRef& y = c.roots[k];
    CAPTURE(k);
    de = std::max(de, std::abs(x.energy - y.e));
    ds2 = std::max(ds2, std::abs(x.s_squared - y.s2));
    CHECK(std::abs(x.energy - y.e) < kEnergyTol);
    CHECK(std::abs(x.s_squared - y.s2) < kRdmTol);
    for (int t = 0; t < n; ++t) {
      docc = std::max(docc, std::abs(x.occupations[r.frozen_core + t] - y.nocc[t]));
      CHECK(std::abs(x.occupations[r.frozen_core + t] - y.nocc[t]) < kRdmTol);
    }
    auto point = [&](double got, double want) {
      dpt = std::max(dpt, std::abs(got - want) / std::max(1.0, std::abs(want)));
      CHECK(std::abs(got - want) < kPointTol * std::max(1.0, std::abs(want)));
    };
    for (int i = 0; i < 3; ++i) {
      const std::vector<double> ao = ao_at(R.basis, kPoints[i]);
      for (int s = 0; s < 2; ++s) {
        double rho = 0;
        for (std::size_t a = 0; a < ao.size(); ++a)
          for (std::size_t b = 0; b < ao.size(); ++b) rho += x.D[s](a, b) * ao[a] * ao[b];
        point(rho, (s == 0 ? y.rho_a : y.rho_b)[i]);
      }
    }
    for (int j = 0; j < 4; ++j) {
      point(pair_density(x.dm2_total, phi[kPairs[j][0]], phi[kPairs[j][1]]), y.pair[j]);
      point(pair_density(x.dm2[1], phi[kPairs[j][0]], phi[kPairs[j][1]]), y.pair_ab[j]);
    }
    if (y.dm1a.empty()) continue;
    // MO-basis RDMs with the orbital signs fixed by phi_t(R0) > 0, as in the generator
    std::vector<double> sg(n);
    for (int t = 0; t < n; ++t) sg[t] = phi0[t] < 0 ? -1.0 : 1.0;
    auto el = [&](double got, double want) {
      drdm = std::max(drdm, std::abs(got - want));
      return std::abs(got - want) < kRdmTol;
    };
    bool ok = true;
    for (int s = 0; s < 2; ++s)
      for (int t = 0; t < n; ++t)
        for (int u = 0; u < n; ++u) ok &= el(sg[t] * sg[u] * x.dm1[s](t, u), (s == 0 ? y.dm1a : y.dm1b)[t * n + u]);
    const std::vector<double>* d2ref[3] = {&y.dm2aa, &y.dm2ab, &y.dm2bb};
    for (int b = 0; b < 3; ++b)
      for (int t = 0; t < n; ++t)
        for (int u = 0; u < n; ++u)
          for (int v = 0; v < n; ++v)
            for (int w = 0; w < n; ++w)
              ok &= el(sg[t] * sg[u] * sg[v] * sg[w] * x.dm2[b](t * n + u, v * n + w), (*d2ref[b])[((t * n + u) * n + v) * n + w]);
    CHECK(ok);
  }
  MESSAGE(label, ": ", r.determinants, " determinants, ", r.iterations, " Davidson iterations; max |dE| ", de, ", |dS2| ", ds2,
          ", |docc| ", docc, ", points (rel) ", dpt, ", MO RDM elements ", drdm);
}

CIOptions cas(int nfc, int n, int nel, int spin, int nroots) {
  CIOptions o;
  o.frozen_core = nfc, o.active_orbitals = n, o.active_electrons = nel, o.spin = spin, o.nroots = nroots;
  return o;
}

// traces, partial traces, symmetry, energy from the RDMs, natural orbitals, AO density
void internal(SCF& scf, const Result& hf, const CIResult& r) {
  const int n = r.active_orbitals, na = r.nalpha, nb = r.nbeta, N = na + nb;
  const Matrix& S = scf.overlap();
  for (const CIRoot& x : r.roots) {
    double tr[2] = {0, 0}, tr2 = 0, e = r.e_core, dev = 0, sym = 0;
    for (int t = 0; t < n; ++t) tr[0] += x.dm1[0](t, t), tr[1] += x.dm1[1](t, t);
    CHECK(std::abs(tr[0] - na) < kSumTol);
    CHECK(std::abs(tr[1] - nb) < kSumTol);
    for (int t = 0; t < n; ++t)
      for (int v = 0; v < n; ++v) tr2 += x.dm2_total(t * n + t, v * n + v);
    CHECK(std::abs(tr2 - N * (N - 1.0)) < kSumTol);
    for (int t = 0; t < n; ++t)
      for (int u = 0; u < n; ++u) {
        double s[5] = {0, 0, 0, 0, 0};  // aa, ab (over beta), ab (over alpha), bb, total
        for (int v = 0; v < n; ++v) {
          s[0] += x.dm2[0](t * n + u, v * n + v);
          s[1] += x.dm2[1](t * n + u, v * n + v);
          s[2] += x.dm2[1](v * n + v, t * n + u);
          s[3] += x.dm2[2](t * n + u, v * n + v);
          s[4] += x.dm2_total(t * n + u, v * n + v);
        }
        dev = std::max({dev, std::abs(s[0] - (na - 1) * x.dm1[0](t, u)), std::abs(s[1] - nb * x.dm1[0](t, u)),
                        std::abs(s[2] - na * x.dm1[1](t, u)), std::abs(s[3] - (nb - 1) * x.dm1[1](t, u)),
                        std::abs(s[4] - (N - 1) * x.dm1_total(t, u))});
        e += r.Fc(t, u) * x.dm1_total(t, u);
        for (int v = 0; v < n; ++v)
          for (int w = 0; w < n; ++w) {
            e += 0.5 * r.eri[((static_cast<std::size_t>(t) * n + u) * n + v) * n + w] * x.dm2_total(t * n + u, v * n + w);
            sym = std::max({sym, std::abs(x.dm2_total(t * n + u, v * n + w) - x.dm2_total(v * n + w, t * n + u)),
                            std::abs(x.dm2_total(t * n + u, v * n + w) - x.dm2_total(u * n + t, w * n + v))});
          }
      }
    CHECK(dev < kSumTol);
    CHECK(sym < 1e-10);
    CHECK(std::abs(e - x.energy) < kEnergyTol);
    // natural orbitals: rotate_rdms with U diagonalises dm1_total, the occupations on the diagonal, traces kept
    const CIRoot y = rotate_rdms(x, x.U);
    double offd = 0, tr2y = 0;
    for (int t = 0; t < n; ++t) {
      for (int u = 0; u < n; ++u)
        offd = std::max(offd, std::abs(y.dm1_total(t, u) - (t == u ? x.occupations[r.frozen_core + t] : 0.0)));
      for (int v = 0; v < n; ++v) tr2y += y.dm2_total(t * n + t, v * n + v);
    }
    CHECK(offd < 1e-10);
    CHECK(std::abs(tr2y - N * (N - 1.0)) < kSumTol);
    for (int k = 1; k < n; ++k) CHECK(x.occupations[r.frozen_core + k] <= x.occupations[r.frozen_core + k - 1] + 1e-14);
    // AO density: Tr(D_s S) = electrons of spin s, core included
    for (int s = 0; s < 2; ++s) CHECK(std::abs(la::dot(x.D[s], S) - ((s == 0 ? na : nb) + r.frozen_core)) < kSumTol);
  }
  (void)hf;
}

}  // namespace

TEST_CASE("ci: water CAS(6,6) singlet (Ms = 0) and triplet (Ms = 1) roots against pyscf, internal checks") {
  Run R(water(), "cc-pvdz", false);
  compare("water_cas66", R, cas(2, 6, 6, 0, 3));
  compare("water_cas66_triplet", R, cas(2, 6, 6, 2, 2));
  internal(*R.scf, R.hf, ci(*R.scf, R.hf, cas(2, 6, 6, 0, 3)));
  internal(*R.scf, R.hf, ci(*R.scf, R.hf, cas(2, 6, 6, 2, 2)));
}

TEST_CASE("ci: full CI of water and CH2 (sto-3g), RHF and ROHF orbitals, against pyscf") {
  Run W(water(), "sto-3g", false);
  compare("water_fci_sto3g", W, cas(0, -1, -1, 0, 4));
  internal(*W.scf, W.hf, ci(*W.scf, W.hf, cas(0, -1, -1, 0, 4)));
  Run S(ch2(1), "sto-3g", false);
  compare("ch2_fci_rhf_triplet", S, cas(0, -1, -1, 2, 2));
  Run T(ch2(3), "sto-3g", true);
  compare("ch2_fci_rohf_triplet", T, {.nroots = 2});  // the spin of the ROHF reference
  internal(*T.scf, T.hf, ci(*T.scf, T.hf, {.nroots = 2}));
}

TEST_CASE("ci: full CI of LiH (cc-pVDZ, 29241 determinants) against pyscf") {
  Run R(lih(), "cc-pvdz", false);
  compare("lih_fci", R, {.nroots = 2});
}

TEST_CASE("slow-ci: water CAS(8,12) with one frozen core orbital (245025 determinants) against pyscf") {
  Run R(water(), "cc-pvdz", false);
  compare("water_cas812", R, cas(1, 12, 8, 0, 2));
}

TEST_CASE("ci: a single determinant gives the SCF energy and a zero cumulant") {
  auto single = [](SCF& scf, const Result& hf, const CIOptions& o) {
    const CIResult r = ci(scf, hf, o);
    REQUIRE(r.determinants == 1);
    CHECK(std::abs(r.roots[0].energy - hf.energy) < kEnergyTol);
    const CIRoot& x = r.roots[0];
    const int n = r.active_orbitals;
    double cum = 0;
    for (int p = 0; p < n; ++p)
      for (int q = 0; q < n; ++q)
        for (int s = 0; s < n; ++s)
          for (int t = 0; t < n; ++t) {
            const std::size_t i = p * n + q, j = s * n + t;
            for (int b : {0, 2}) {
              const Matrix& d = x.dm1[b / 2];
              cum = std::max(cum, std::abs(x.dm2[b](i, j) - (d(p, q) * d(s, t) - d(p, t) * d(s, q))));
            }
            cum = std::max(cum, std::abs(x.dm2[1](i, j) - x.dm1[0](p, q) * x.dm1[1](s, t)));
          }
    CHECK(cum < kCumulantTol);
    CHECK(std::abs(x.s_squared - 0.25 * (r.nalpha - r.nbeta) * (r.nalpha - r.nbeta + 2)) < kSumTol);
  };
  Run W(water(), "cc-pvdz", false);
  single(*W.scf, W.hf, cas(2, 3, 6, 0, 1));  // the three valence orbitals doubly occupied: RHF
  Run T(ch2(3), "sto-3g", true);
  single(*T.scf, T.hf, cas(3, 2, 2, 2, 1));  // the two open-shell orbitals, both alpha: ROHF
  // HI with the def2 ECP on iodine (26 valence electrons): the core energy carries the ECP and the reduced charges
  const Molecule hi = make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}});
  SCF e(hi, load_basis(hi, "def2-svp"), tight());
  e.set_ecp(load_ecp(hi, "def2-svp"));
  const Result eh = e.run();
  REQUIRE(eh.converged);
  single(e, eh, cas(10, 3, 6, 0, 1));
}

TEST_CASE("ci: sigma in blocks of alpha strings and a smaller Davidson space (small memory_mb) give the same numbers") {
  Run W(water(), "sto-3g", false);
  const CIResult a = ci(*W.scf, W.hf, cas(0, -1, -1, 0, 4));
  // 0.63 MB: T and G for 3 of the 21 alpha strings at a time; 0.53 MB: one string at a time and a Davidson space of 11
  // instead of 20 (the budget rule in src/post/ci.cpp)
  for (double mb : {0.63, 0.53}) {
    W.scf->options().memory_mb = mb;
    const CIResult b = ci(*W.scf, W.hf, cas(0, -1, -1, 0, 4));
    double d = 0;
    for (std::size_t k = 0; k < a.roots.size(); ++k) {
      CHECK(std::abs(a.roots[k].energy - b.roots[k].energy) < 1e-11);
      for (int s = 0; s < 3; ++s)
        for (std::size_t i = 0; i < a.roots[k].dm2[s].size(); ++i) d = std::max(d, std::abs(a.roots[k].dm2[s].a[i] - b.roots[k].dm2[s].a[i]));
    }
    MESSAGE("memory_mb ", mb, ": ", b.iterations, " Davidson iterations, max |d dm2| ", d);
    CHECK(d < kRdmTol);
  }
}

// review of #42: with the Davidson space at its floor (memory_mb just enough) the roots must still be the lowest ones;
// at 2 nroots without the pseudo-random start vector a replica of the solver missed states (5e-4 to 4e-2 Eh)
TEST_CASE("ci: the smallest Davidson space (2 nroots + 1, smallest memory_mb) finds the lowest roots") {
  Run W(water(), "sto-3g", false);
  const double mb0 = W.scf->options().memory_mb;
  const CIResult all = ci(*W.scf, W.hf, cas(0, -1, -1, 0, 8));  // default memory: Davidson space 32
  REQUIRE(all.davidson_space == 32);
  for (int nr : {1, 2, 4, 5, 7, 8}) {
    CAPTURE(nr);
    // bisect memory_mb for the smallest budget ci accepts (below it: std::runtime_error before any integral)
    double lo = 0.01, hi = 4.0;
    W.scf->options().memory_mb = lo;
    CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(0, -1, -1, 0, nr)), std::runtime_error);
    for (int it = 0; it < 30; ++it) {
      const double mid = 0.5 * (lo + hi);
      W.scf->options().memory_mb = mid;
      try {
        (void)ci(*W.scf, W.hf, cas(0, -1, -1, 0, nr));
        hi = mid;
      } catch (const std::runtime_error&) {
        lo = mid;
      }
    }
    W.scf->options().memory_mb = hi;
    const CIResult r = ci(*W.scf, W.hf, cas(0, -1, -1, 0, nr));
    CHECK(r.davidson_space == 2 * nr + 1);
    double de = 0;
    for (int k = 0; k < nr; ++k) de = std::max(de, std::abs(r.roots[k].energy - all.roots[k].energy));
    MESSAGE("nroots ", nr, ": memory_mb ", hi, ", Davidson space ", r.davidson_space, ", ", r.iterations, " iterations, max |dE| ", de);
    CHECK(de < kEnergyTol);
    if (nr == 4) compare("water_fci_sto3g", W, cas(0, -1, -1, 0, 4));  // RDMs too, against pyscf
  }
  W.scf->options().memory_mb = mb0;
}

TEST_CASE("ci: refused inputs") {
  Run W(water(), "sto-3g", false);
  CHECK_THROWS_AS(ci(*W.scf, W.hf, {.nroots = 0}), std::invalid_argument);
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(2, 6, 6, 0, 1)), std::invalid_argument);   // 2 + 6 > 7 orbitals
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(0, 7, 10, 1, 1)), std::invalid_argument);  // parity
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(1, 3, 8, 0, 1)), std::invalid_argument);   // 4 alpha in 3 orbitals
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(2, 5, 8, 0, 1)), std::invalid_argument);   // 4 + 8 electrons: not water's 10
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(0, 6, 8, 0, 1)), std::invalid_argument);   // 8 electrons, no core
  {
    Run T(ch2(3), "sto-3g", true);  // ROHF: 3 doubly occupied, 2 open shells
    CHECK_THROWS_AS(ci(*T.scf, T.hf, cas(4, 3, 0, 0, 1)), std::invalid_argument);  // the core takes an open shell
  }
  CHECK_THROWS_AS(ci(*W.scf, W.hf, cas(0, 7, 10, 0, 442)), std::invalid_argument);  // 441 determinants
  Options u = tight(true);
  SCF us(water(), load_basis(water(), "sto-3g"), u);
  const Result ur = us.run();
  CHECK_THROWS_AS(ci(us, ur, {}), std::invalid_argument);
  SCF fs(water(), load_basis(water(), "sto-3g"), tight());
  fs.add_perturbation(electric_field(fs, {0, 0, 0.01}, {0, 0, 0}));
  const Result fr = fs.run();
  CHECK_THROWS_AS(ci(fs, fr, {}), std::invalid_argument);
  // a term with zero energy that still polarises the orbitals (only F): refused by its strength
  SCF zs(water(), load_basis(water(), "sto-3g"), tight());
  zs.add_perturbation(callback_perturbation([](const Matrix&, Matrix& F) {
    F(0, 1) += 0.01, F(1, 0) += 0.01;
    return 0.0;
  }));
  const Result zr = zs.run();
  REQUIRE(zr.converged);
  CHECK_THROWS_AS(ci(zs, zr, {}), std::invalid_argument);
  zs.set_strength(0, 0.0);
  const Result z0 = zs.run();
  CHECK_NOTHROW(ci(zs, z0, {}));
  // full CI of water in cc-pVDZ: 1.8e9 determinants do not fit memory_mb
  Run B(water(), "cc-pvdz", false);
  CHECK_THROWS_AS(ci(*B.scf, B.hf, {}), std::runtime_error);
}

namespace {
// a fixed one-electron operator over n active orbitals, not symmetric
Matrix probe(int n, double scale) {
  Matrix d(n, n);
  for (int t = 0; t < n; ++t)
    for (int u = 0; u < n; ++u) d(t, u) = scale * std::sin(1.0 + 1.3 * t + 0.7 * u * u);
  return d;
}
double dot(const std::vector<double>& a, const std::vector<double>& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}
double maxdiff(const Matrix& a, const Matrix& b) {
  double d = 0;
  for (std::size_t i = 0; i < a.a.size(); ++i) d = std::max(d, std::abs(a.a[i] - b.a[i]));
  return d;
}
}  // namespace

TEST_CASE("ci: CIOperator gives the roots, RDMs and strings of ci(), and its one-electron term is the derivative of E") {
  Run R(water(), "cc-pvdz", false);
  const CIOptions o = cas(3, 4, 4, 0, 3);
  const CIResult r = ci(*R.scf, R.hf, o);
  CIOperator op(*R.scf, R.hf, o);
  const int n = op.active_orbitals();
  REQUIRE(op.determinants() == r.determinants);
  REQUIRE(op.alpha_strings().size() * op.beta_strings().size() == op.determinants());
  CHECK(r.alpha_strings == op.alpha_strings());
  for (std::size_t i = 0; i < op.alpha_strings().size(); ++i) {
    CHECK(std::popcount(op.alpha_strings()[i]) == op.nalpha());
    if (i) CHECK(op.alpha_strings()[i] > op.alpha_strings()[i - 1]);
  }
  CHECK(std::abs(op.e_core() - r.e_core) < 1e-14);
  const std::vector<CIRoot> roots = op.solve(3);
  double drdm = 0, dres = 0;
  for (int k = 0; k < 3; ++k) {
    const std::vector<double>& c = r.roots[k].c;
    REQUIRE(c.size() == op.determinants());
    CHECK(std::abs(dot(c, c) - 1) < 1e-12);
    CHECK(std::abs(roots[k].energy - r.roots[k].energy) < 1e-11);
    CHECK(std::abs(op.energy(c) - r.roots[k].energy) < kEnergyTol);
    const std::vector<double> s = op.sigma(c);
    for (std::size_t i = 0; i < c.size(); ++i) dres = std::max(dres, std::abs(s[i] - (r.roots[k].energy - r.e_core) * c[i]));
    const CIRoot x = op.state(c);
    CHECK(std::abs(x.s_squared - r.roots[k].s_squared) < 1e-10);
    CHECK(std::abs(op.s_squared(c) - r.roots[k].s_squared) < 1e-10);
    drdm = std::max({drdm, maxdiff(x.dm1_total, r.roots[k].dm1_total), maxdiff(x.dm2_total, r.roots[k].dm2_total), maxdiff(x.dm2[1], r.roots[k].dm2[1]),
                     maxdiff(op.transition_dm1(c, c), r.roots[k].dm1_total)});
  }
  CHECK(dres < 1e-8);
  CHECK(drdm < 1e-10);
  // sigma with dh is H c plus the one-electron term; its expectation value and matrix elements are dh . transition 1-RDM
  const Matrix dh = probe(n, 0.01);
  const std::vector<double>&c0 = r.roots[0].c, &c1 = r.roots[1].c;
  const std::vector<double> s0 = op.sigma(c0), sd = op.sigma(c0, &dh), e0 = op.one_electron(dh, c0);
  double dlin = 0;
  for (std::size_t i = 0; i < c0.size(); ++i) dlin = std::max(dlin, std::abs(sd[i] - s0[i] - e0[i]));
  CHECK(dlin < 1e-14);
  const Matrix T00 = op.transition_dm1(c0, c0), T10 = op.transition_dm1(c1, c0), T01 = op.transition_dm1(c0, c1);
  CHECK(std::abs(dot(c0, e0) - la::dot(dh, T00)) < 1e-13);
  CHECK(std::abs(dot(c1, e0) - la::dot(dh, T10)) < 1e-13);
  double dtr = 0, tr = 0;
  for (int t = 0; t < n; ++t) {
    tr += T10(t, t);
    for (int u = 0; u < n; ++u) dtr = std::max(dtr, std::abs(T10(t, u) - T01(u, t)));
  }
  CHECK(dtr < 1e-14);
  CHECK(std::abs(tr) < 1e-12);  // orthogonal states: no trace
  // set_Fc(Fc + dh) is the same Hamiltonian as sigma with dh; dE/deps of the lowest root along a symmetric dh is
  // tr(dh dm1_total) (Hellmann-Feynman), central differences at eps = 1e-4
  {
    Matrix F = op.Fc();
    la::axpy(F, 1.0, dh);
    CIOperator shifted(*R.scf, R.hf, o);
    shifted.set_Fc(F);
    const std::vector<double> sf = shifted.sigma(c0);
    double d = 0;
    for (std::size_t i = 0; i < c0.size(); ++i) d = std::max(d, std::abs(sf[i] - sd[i]));
    CHECK(d < 1e-14);
  }
  Matrix hs = dh;
  for (int t = 0; t < n; ++t)
    for (int u = 0; u < n; ++u) hs(t, u) = 0.5 * (dh(t, u) + dh(u, t));
  const double eps = 1e-4;
  double e[2];
  for (int sgn = 0; sgn < 2; ++sgn) {
    CIOperator p(*R.scf, R.hf, cas(3, 4, 4, 0, 1));
    Matrix F = p.Fc();
    la::axpy(F, sgn ? -eps : eps, hs);
    p.set_Fc(F);
    e[sgn] = p.solve(1)[0].energy;
  }
  const double fd = (e[0] - e[1]) / (2 * eps), hf = la::dot(hs, r.roots[0].dm1_total);
  MESSAGE("dE/deps ", fd, " vs tr(dh dm1) ", hf, ": ", std::abs(fd - hf));
  CHECK(std::abs(fd - hf) < 1e-7);
  // a warm start from the converged vector converges at once
  CIOperator w(*R.scf, R.hf, cas(3, 4, 4, 0, 1));
  const double cold = w.solve(1)[0].energy;
  const int cold_it = w.iterations();
  const double warm = w.solve(1, {c0})[0].energy;
  MESSAGE("Davidson iterations cold ", cold_it, ", warm ", w.iterations());
  CHECK(std::abs(warm - cold) < 1e-11);
  CHECK(w.iterations() <= 2);
  CHECK(w.iterations() < cold_it);
  CHECK_THROWS_AS(op.sigma(std::vector<double>(3, 1.0)), std::invalid_argument);
  CHECK_THROWS_AS(op.one_electron(Matrix(n + 1, n + 1), c0), std::invalid_argument);
}

TEST_CASE("ci: multiplicity keeps the roots of one S, at Ms = 0 the same states as at Ms = S") {
  Run R(water(), "cc-pvdz", false);
  const CIResult all = ci(*R.scf, R.hf, cas(2, 6, 6, 0, 12));
  std::vector<double> singlets, triplets;
  for (const CIRoot& x : all.roots) {
    if (std::abs(x.s_squared) < 1e-6) singlets.push_back(x.energy);
    if (std::abs(x.s_squared - 2) < 1e-6) triplets.push_back(x.energy);
  }
  REQUIRE(singlets.size() >= 3);
  REQUIRE(triplets.size() >= 2);
  CIOptions s = cas(2, 6, 6, 0, 3);
  s.multiplicity = 1;
  const CIResult rs = ci(*R.scf, R.hf, s);
  REQUIRE(rs.roots.size() == 3);
  for (int k = 0; k < 3; ++k) {
    CHECK(std::abs(rs.roots[k].s_squared) < 1e-8);
    CHECK(std::abs(rs.roots[k].energy - singlets[k]) < kEnergyTol);
  }
  CIOptions t = cas(2, 6, 6, 0, 2);
  t.multiplicity = 3;
  const CIResult rt = ci(*R.scf, R.hf, t), ms1 = ci(*R.scf, R.hf, cas(2, 6, 6, 2, 2));
  for (int k = 0; k < 2; ++k) {
    CHECK(std::abs(rt.roots[k].s_squared - 2) < 1e-8);
    CHECK(std::abs(rt.roots[k].energy - triplets[k]) < kEnergyTol);
    CHECK(std::abs(rt.roots[k].energy - ms1.roots[k].energy) < kEnergyTol);
  }
  CIOptions bad = cas(2, 6, 6, 0, 1);
  bad.multiplicity = 2;  // Ms = 0 has no doublets
  CHECK_THROWS_AS(ci(*R.scf, R.hf, bad), std::invalid_argument);
  bad = cas(2, 6, 6, 2, 1);
  bad.multiplicity = 1;  // Ms = 1 has no singlets
  CHECK_THROWS_AS(ci(*R.scf, R.hf, bad), std::invalid_argument);
  CIOptions few = cas(4, 2, 2, 0, 2);
  few.multiplicity = 3;  // CAS(2,2): 4 determinants, one triplet
  CHECK_THROWS_AS(ci(*R.scf, R.hf, few), std::runtime_error);
}
