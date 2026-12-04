// Unrelaxed CCSD(T) one-particle density (CCOptions::triples_density) against pyscf and against a finite difference
// of the CCSD(T) energy. References and tolerances: tests/ref/README.md, tools/gen_cc_t_refs.py (written before the
// implementation). Definition: tools/gen_cc_t_refs.py docstring and include/dusk/cc.hpp.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/cc.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances of tests/ref/README.md, fixed with the reference file
constexpr double kEnergyTol = 1e-7;  // Eh, CCSD and (T) against pyscf
constexpr double kDipoleTol = 1e-6;  // a.u., against pyscf
constexpr double kOccTol = 1e-6;     // natural occupation numbers and MO-basis density elements against pyscf
constexpr double kTraceTol = 1e-9;   // electron count
constexpr double kSymmTol = 1e-12;   // density symmetry
constexpr double kFdTol = 1e-6;      // a.u., Tr(D V) against the finite-difference dE/dx of H + x V at fixed orbitals

struct Ref {
  const char* mol;
  const char* basis;
  int nfc;
  double e_hf, e_ccsd, e_t;
  std::array<double, 3> mu;
  std::vector<double> occ_a, occ_b, abs_mo;
};
const std::vector<Ref>& refs() {
  static const std::vector<Ref> r = {
#include "ref/cc_t_density.inc"
  };
  return r;
}
const Ref& ref(const std::string& mol, const std::string& basis, int nfc) {
  for (const Ref& r : refs())
    if (mol == r.mol && basis == r.basis && nfc == r.nfc) return r;
  throw std::runtime_error("no CCSD(T) density reference for " + mol + " " + basis);
}

Options conv(bool uhf) {
  Options o = tight(uhf);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  return o;
}

// one converged SCF, kept for the several cc runs on it (stable addresses: SCF refers to the basis)
struct Sys {
  std::string name, basis_name;
  Molecule mol;
  bite::Basis basis;
  SCF scf;
  Result hf;
  Sys(const std::string& nm, const std::string& bs, Molecule m, bool uhf)
      : name(nm), basis_name(bs), mol(std::move(m)), basis(load_basis(mol, bs.c_str())), scf(mol, basis, conv(uhf)), hf(scf.run()) {
    REQUIRE(hf.converged);
  }
};
Sys& water_svp() {
  static const std::unique_ptr<Sys> s(new Sys("water", "def2-svp", read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1), false));
  return *s;
}
Sys& oh_svp() {
  static const std::unique_ptr<Sys> s(new Sys("oh", "def2-svp", make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2), true));
  return *s;
}

// AO matrix of the position operator component x (origin 0)
Matrix position(const bite::Basis& b, int x) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  Matrix M(n, n);
  std::copy(m.begin() + x * n * n, m.begin() + (x + 1) * n * n, M.a.begin());
  return M;
}

// largest deviations from pyscf, collected over the cases of one process and printed per case
void compare(Sys& sys, int nfc) {
  const Ref& rf = ref(sys.name, sys.basis_name, nfc);
  const CCResult r = cc(sys.scf, sys.hf, {.frozen_core = nfc, .triples_density = true});
  const Wavefunction& w = sys.hf.wfn;
  const std::size_t nbf = sys.basis.nbf();
  std::printf("cc PRINT CCSD(T) density %s %s, %d frozen (%d amplitude, %d Lambda iterations)\n", rf.mol, rf.basis, nfc, r.iterations,
              r.iterations_lambda);
  std::printf("cc PRINT   E_HF %.10f (diff %.2e)  E_CCSD,c %.10f (diff %.2e)  E_(T) %.10f (diff %.2e)\n", r.e_hf, r.e_hf - rf.e_hf,
              r.e_ccsd_corr, r.e_ccsd_corr - rf.e_ccsd, r.e_triples, r.e_triples - rf.e_t);
  CHECK(std::abs(r.e_hf - rf.e_hf) < kEnergyTol);
  CHECK(std::abs(r.e_ccsd_corr - rf.e_ccsd) < kEnergyTol);
  CHECK(std::abs(r.e_triples - rf.e_t) < kEnergyTol);
  CHECK(std::abs(r.e_total - (r.e_hf + r.e_ccsd_corr + r.e_triples)) < 1e-12);

  double dmu = 0;
  for (int x = 0; x < 3; ++x) {
    const Matrix M = position(sys.basis, x);
    double mu = 0;
    for (int s = 0; s < 2; ++s) mu -= la::dot(r.D[s], M);
    for (const auto& a : sys.mol.atoms) mu += a.Z * a.position[x];
    std::printf("cc PRINT   dipole[%d] %.10f  pyscf %.10f  diff %.2e\n", x, mu, rf.mu[x], mu - rf.mu[x]);
    dmu = std::max(dmu, std::abs(mu - rf.mu[x]));
  }
  CHECK(dmu < kDipoleTol);

  const Matrix& S = sys.scf.overlap();
  for (int s = 0; s < 2; ++s) {
    const Matrix& D = r.D[s];
    REQUIRE(D.rows == nbf);
    double asym = 0;
    for (std::size_t i = 0; i < nbf; ++i)
      for (std::size_t j = 0; j < i; ++j) asym = std::max(asym, std::abs(D(i, j) - D(j, i)));
    const double tr = la::dot(D, S);
    const int ne = s == 0 ? w.nalpha : w.nbeta;
    // MO basis: gamma = C^T S D S C
    const Matrix SC = la::gemm(S, false, w.C[w.unrestricted ? s : 0], false);
    const Matrix G = la::gemm(la::gemm(SC, true, D, false), false, SC, false);
    std::vector<double> occ;
    la::eigh(G, occ);
    const std::vector<double>& ro = s == 0 ? rf.occ_a : rf.occ_b;
    REQUIRE(occ.size() == ro.size());
    double docc = 0, dmo = 0;
    for (std::size_t k = 0; k < occ.size(); ++k) docc = std::max(docc, std::abs(occ[k] - ro[k]));
    CHECK(docc < kOccTol);
    if (s == 0 && !rf.abs_mo.empty()) {
      REQUIRE(rf.abs_mo.size() == G.size());
      for (std::size_t k = 0; k < G.size(); ++k) dmo = std::max(dmo, std::abs(std::abs(G.a[k]) - rf.abs_mo[k]));
      CHECK(dmo < kOccTol);
    }
    std::printf("cc PRINT   spin %d: asymmetry %.2e, trace - N %.2e, max occupation diff %.2e, max |gamma_MO| diff %.2e%s\n", s, asym, tr - ne,
                docc, dmo, s == 0 && !rf.abs_mo.empty() ? "" : " (not compared)");
    CHECK(asym < kSymmTol);
    CHECK(std::abs(tr - ne) < kTraceTol);
  }
}

// AO matrix of an operator whose alpha MO matrix couples only active occupied with active occupied and virtual with
// virtual orbitals (off-diagonal elements in [-0.2, 0.2], fixed pseudo-random; nothing on the diagonal, nothing between
// occupied and virtual or with the frozen core): V_AO = S C V_MO C^T S. Such a V is what separates the (T) densities
// of issue #46: the canonical (T) formula does not see it at all.
Matrix oo_vv_coupling(Sys& sys, int nfc) {
  const Wavefunction& w = sys.hf.wfn;
  const std::size_t n = w.nmo, nocc = w.nalpha;
  // The sign of each eigenvector is arbitrary and differs between LAPACK builds; a V fixed in the MO basis would then be
  // a different operator on each platform (CI Linux saw a (T)-definition gap of 6.3e-6 where Windows and macOS saw more).
  // Fix the phase: the largest AO coefficient of each orbital is positive.
  Matrix C = w.C[0];
  for (std::size_t p = 0; p < n; ++p) {
    std::size_t big = 0;
    for (std::size_t mu = 1; mu < C.rows; ++mu)
      if (std::abs(C(mu, p)) > std::abs(C(big, p)) + 1e-10) big = mu;
    if (C(big, p) < 0)
      for (std::size_t mu = 0; mu < C.rows; ++mu) C(mu, p) = -C(mu, p);
  }
  Matrix Vmo(n, n);
  for (std::size_t p = nfc; p < n; ++p)
    for (std::size_t q = nfc; q < p; ++q)
      if ((p < nocc) == (q < nocc)) Vmo(p, q) = Vmo(q, p) = 0.2 * std::sin(1.7 * double(p * n + q) + 0.3);
  const Matrix SC = la::gemm(sys.scf.overlap(), false, C, false);
  return la::gemm(la::gemm(SC, false, Vmo, false), false, SC, true);
}

// H(x) = H + x V with the orbitals of x = 0 (CCOptions::frozen_orbital_perturbation), V = z + x/2 + y/4 unless given.
// The unrelaxed densities are the derivatives of the energies at fixed orbitals: dE_CCSD(T)/dx = Tr(D_CCSD(T) V) and,
// as a control that needs no (T) code, dE_CCSD/dx = Tr(D_CCSD V). Central differences at two steps, Richardson. With
// `semicanonical` (the default definition, CCOptions::triples_semicanonical) the perturbed (T) is evaluated in the
// semicanonical basis of f + x V, otherwise with the diagonal of f + x V; each density must match its own energy, and
// Tr(D V) of the two must differ by more than `apart`. This is NOT a physical field: a field through the SCF also
// relaxes the orbitals, which the unrelaxed density does not contain.
void finite_difference(Sys& sys, int nfc, bool ccsd_control, const Matrix* Vgiven = nullptr, bool semicanonical = true,
                       double apart = 0, double h = 4e-3) {
  Matrix V = position(sys.basis, 2);
  la::axpy(V, 0.5, position(sys.basis, 0));
  la::axpy(V, 0.25, position(sys.basis, 1));
  if (Vgiven) V = *Vgiven;
  CCOptions tight_cc{.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-11};
  tight_cc.triples_semicanonical = semicanonical;
  auto expect = [&](const CCResult& r) { return la::dot(r.D[0], V) + la::dot(r.D[1], V); };
  CCOptions od = tight_cc;
  od.triples_density = true;
  const double an_t = expect(cc(sys.scf, sys.hf, od));
  if (apart > 0) {
    od.triples_semicanonical = !semicanonical;
    const double other = expect(cc(sys.scf, sys.hf, od));
    std::printf("cc PRINT   Tr(D V) of the %s (T) density %.10f, of the other definition %.10f, diff %.2e\n",
                semicanonical ? "invariant" : "canonical-formula", an_t, other, an_t - other);
    CHECK(std::abs(an_t - other) > apart);
  }
  auto energies = [&](double x) {
    Matrix xV = V;
    for (double& e : xV.a) e *= x;
    CCOptions o = tight_cc;
    o.density = false;
    o.frozen_orbital_perturbation = &xV;
    const CCResult r = cc(sys.scf, sys.hf, o);
    return std::array<double, 2>{r.e_ccsd, r.e_total};
  };
  const auto p1 = energies(h), m1 = energies(-h), p2 = energies(h / 2), m2 = energies(-h / 2);
  double fd[2];
  for (int k = 0; k < 2; ++k) {
    const double d1 = (p1[k] - m1[k]) / (2 * h), d2 = (p2[k] - m2[k]) / h;
    fd[k] = (4 * d2 - d1) / 3;
    std::printf("cc PRINT CCSD(T) density FD %s %d frozen, %s (T) %s: FD(h=%.0e) %.10f, FD(h/2) %.10f, Richardson %.10f\n", sys.name.c_str(),
                nfc, semicanonical ? "semicanonical" : "diagonal", k == 0 ? "E_CCSD" : "E_CCSD(T)", h, d1, d2, fd[k]);
  }
  std::printf("cc PRINT   Tr(D_CCSD(T) V) %.10f, dE_CCSD(T)/dx %.10f, diff %.2e; (T) part of the derivative %.3e\n", an_t, fd[1], an_t - fd[1],
              fd[1] - fd[0]);
  CHECK(std::abs(an_t - fd[1]) < kFdTol);
  CHECK(std::abs(fd[1] - fd[0]) > (Vgiven ? 10 : 100) * kFdTol);  // the (T) part is far above the tolerance: the check sees it
  if (ccsd_control) {
    const double an = expect(cc(sys.scf, sys.hf, tight_cc));
    std::printf("cc PRINT   Tr(D_CCSD V) %.10f, dE_CCSD/dx %.10f, diff %.2e\n", an, fd[0], an - fd[0]);
    CHECK(std::abs(an - fd[0]) < kFdTol);
  }
}

// spin-summed natural occupations of an RHF CCSD(T) density, descending
std::vector<double> occupations(Sys& sys, const CCResult& r) {
  const Matrix SC = la::gemm(sys.scf.overlap(), false, sys.hf.wfn.C[0], false);
  Matrix G = la::gemm(la::gemm(SC, true, r.D[0], false), false, SC, false);
  la::axpy(G, 1.0, la::gemm(la::gemm(SC, true, r.D[1], false), false, SC, false));
  std::vector<double> occ;
  la::eigh(G, occ);
  std::reverse(occ.begin(), occ.end());
  return occ;
}

}  // namespace

// Issue #46. NoSpherA2's water (tests/ccsd_water) in cc-pVDZ, all electrons: the default (orbital-invariant) CCSD(T)
// density against pyscf for_grad=True (cc_t_density.inc) and against ORCA 6.1 AUTOCI-CCSD(T)'s unrelaxed density
// (cc_t_orca_autoci.inc, natural occupations from tools/check_cc_t_invariance.py; pyscf and ORCA agree to 5.8e-7).
// The canonical-formula density (triples_semicanonical = false) must be off ORCA by far more (1.05e-4 in pyscf).
TEST_CASE("cc: triples density water cc-pVDZ against pyscf and ORCA AUTOCI") {
  constexpr double kOrcaOccTol = 1e-5;  // fixed before the run: ORCA's own convergence (TightSCF), pyscf-ORCA 5.8e-7
  static const std::vector<double> orca =
#include "ref/cc_t_orca_autoci.inc"
      ;
  Sys s("water_orca", "cc-pvdz", read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water_orca.xyz", 0, 1), false);
  compare(s, 0);
  for (bool semicanonical : {true, false}) {
    const CCResult r = cc(s.scf, s.hf, {.triples_density = true, .triples_semicanonical = semicanonical});
    const std::vector<double> occ = occupations(s, r);
    REQUIRE(occ.size() == orca.size());
    std::size_t worst = 0;
    for (std::size_t k = 0; k < occ.size(); ++k)
      if (std::abs(occ[k] - orca[k]) > std::abs(occ[worst] - orca[worst])) worst = k;
    const double d = std::abs(occ[worst] - orca[worst]);
    std::printf("cc PRINT triples density %s vs ORCA AUTOCI: max occupation diff %.2e (orbital %zu: %.6e vs %.6e); smallest %.4e vs %.4e\n",
                semicanonical ? "invariant (default)" : "canonical formula", d, worst + 1, occ[worst], orca[worst], occ.back(), orca.back());
    if (semicanonical)
      CHECK(d < kOrcaOccTol);
    else
      CHECK(d > 5 * kOrcaOccTol);
  }
}

// V couples only occupied-occupied and virtual-virtual orbitals: the finite difference with the (T) of the
// semicanonical basis of f + x V is Tr(D V) of the default density, and differs from the canonical-formula density's.
// RHF water, where V is oo/vv-only in both spins. (Tried on UHF OH frozen core with an O(1) alpha-orbital V, which
// also couples beta occupied and virtual orbitals: both definitions missed their own finite difference by the same
// 7.6e-6 at h = 1e-4 while FD(h) and FD(h/2) of the (T) energy differed by 1.7e-4, i.e. E(x) far from linear there;
// the position-operator case of OH below agrees to 3e-9.)
TEST_CASE("cc: triples density water RHF is the derivative of the semicanonical (T) for an oo/vv coupling") {
  const Matrix V = oo_vv_coupling(water_svp(), 0);
  finite_difference(water_svp(), 0, false, &V, true, 10 * kFdTol, 1e-3);
}

// The old definition (triples_semicanonical = false) stays consistent with its own energy: the canonical formula with
// the diagonal of f + x V.
TEST_CASE("cc: triples density canonical formula is the derivative of the diagonal (T)") {
  const Matrix V = oo_vv_coupling(water_svp(), 0);
  finite_difference(water_svp(), 0, false, &V, false, 10 * kFdTol, 1e-3);
}

// The occupied block of the invariant (T) density reads t and z of every triple kept from the energy loop, or recomputes
// them when they do not fit what memory_mb leaves (TriplesGrad::keep_bytes, set in cc()): both routes give the same
// density and energy to rounding. memory_mb at half of what the kept triples need forces the recomputation
// (CCResult::triples_kept says which ran) and stays far above the AO route of the MO integrals (three nbf^4 at most),
// so the integrals are the same in both runs.
TEST_CASE("cc: triples density with the triples kept equals the recomputed one") {
  constexpr double kSameTol = 1e-12;  // fixed before the run: same arithmetic up to the order of the sums
  for (Sys* s : {&water_svp(), &oh_svp()}) {
    const std::size_t nso = 2 * s->hf.wfn.nmo, o = s->hf.wfn.nalpha + s->hf.wfn.nbeta, v = nso - o;
    const double keep = 16.0 * double(o * (o - 1) * (o - 2) / 6) * double(v * v * v), nbf4 = 8.0 * std::pow(double(s->hf.wfn.nbf), 4);
    const double small_mb = 0.5 * keep / 1048576.0;
    REQUIRE(6 * nbf4 < 0.5 * keep);  // the AO route of the MO integrals with room to spare
    const CCResult a = cc(s->scf, s->hf, {.triples_density = true});
    CCResult b;
    {
      struct Restore {  // memory_mb back even if cc() throws: the systems are shared by later tests
        double& mb;
        double old;
        ~Restore() { mb = old; }
      } restore{s->scf.options().memory_mb, s->scf.options().memory_mb};
      s->scf.options().memory_mb = small_mb;
      b = cc(s->scf, s->hf, {.triples_density = true});
    }
    CHECK(a.triples_kept);
    CHECK_FALSE(b.triples_kept);
    double dd = 0;
    for (int sp = 0; sp < 2; ++sp)
      for (std::size_t m = 0; m < a.D[sp].a.size(); ++m) dd = std::max(dd, std::abs(a.D[sp].a[m] - b.D[sp].a[m]));
    std::printf("cc PRINT triples kept / recomputed %s (memory_mb %.1f): E diff %.2e, max density diff %.2e\n", s->name.c_str(), small_mb,
                a.e_total - b.e_total, dd);
    CHECK(std::abs(a.e_total - b.e_total) < kSameTol);
    CHECK(dd < kSameTol);
  }
}

TEST_CASE("cc: ccsdt-density water RHF against pyscf") { compare(water_svp(), 0); }

TEST_CASE("cc: ccsdt-density OH UHF against pyscf") { compare(oh_svp(), 0); }

TEST_CASE("cc: ccsdt-density OH UHF frozen core against pyscf") { compare(oh_svp(), 1); }

TEST_CASE("cc: ccsdt-density OH UHF frozen core is the fixed-orbital derivative of the CCSD(T) energy") {
  finite_difference(oh_svp(), 1, false);
}

TEST_CASE("cc: ccsdt-density options that do not fit are refused") {
  Sys& s = oh_svp();
  CHECK_THROWS_AS(cc(s.scf, s.hf, {.triples = false, .triples_density = true}), std::invalid_argument);
  CHECK_THROWS_AS(cc(s.scf, s.hf, {.density = false, .triples_density = true}), std::invalid_argument);
  const Matrix small(2, 2);
  CHECK_THROWS_AS(cc(s.scf, s.hf, {.density = false, .frozen_orbital_perturbation = &small}), std::invalid_argument);
  Matrix skew = position(s.basis, 2);
  skew(0, 1) += 1e-3;
  CHECK_THROWS_AS(cc(s.scf, s.hf, {.density = false, .frozen_orbital_perturbation = &skew}), std::invalid_argument);
}

TEST_CASE("slow-cc: ccsdt-density water RHF frozen core against pyscf") { compare(water_svp(), 1); }

TEST_CASE("slow-cc: ccsdt-density water RHF def2-SVPD frozen core against pyscf") {
  Sys s("water", "def2-svpd", read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1), false);
  compare(s, 1);
}

TEST_CASE("slow-cc: ccsdt-density CH3 UHF frozen core against pyscf") {
  Sys s("ch3", "def2-svp", methyl(), true);
  compare(s, 1);
}

TEST_CASE("slow-cc: ccsdt-density water RHF and OH UHF are the fixed-orbital derivatives of the energy") {
  finite_difference(water_svp(), 0, true);
  finite_difference(oh_svp(), 0, true);
}
