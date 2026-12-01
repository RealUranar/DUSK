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

// H(x) = H + x V with the orbitals of x = 0 (CCOptions::frozen_orbital_perturbation), V = z + x/2 + y/4. The unrelaxed
// densities are the derivatives of the energies at fixed orbitals: dE_CCSD(T)/dx = Tr(D_CCSD(T) V) and, as a control
// that needs no (T) code, dE_CCSD/dx = Tr(D_CCSD V). Central differences at two steps, Richardson. This is NOT a
// physical field: a field through the SCF also relaxes the orbitals, which the unrelaxed density does not contain.
void finite_difference(Sys& sys, int nfc, bool ccsd_control) {
  Matrix V = position(sys.basis, 2);
  la::axpy(V, 0.5, position(sys.basis, 0));
  la::axpy(V, 0.25, position(sys.basis, 1));
  const CCOptions tight_cc{.frozen_core = nfc, .conv_energy = 1e-13, .conv_residual = 1e-11};
  auto expect = [&](const CCResult& r) { return la::dot(r.D[0], V) + la::dot(r.D[1], V); };
  CCOptions od = tight_cc;
  od.triples_density = true;
  const double an_t = expect(cc(sys.scf, sys.hf, od));
  auto energies = [&](double x) {
    Matrix xV = V;
    for (double& e : xV.a) e *= x;
    CCOptions o = tight_cc;
    o.density = false;
    o.frozen_orbital_perturbation = &xV;
    const CCResult r = cc(sys.scf, sys.hf, o);
    return std::array<double, 2>{r.e_ccsd, r.e_total};
  };
  const double h = 4e-3;
  const auto p1 = energies(h), m1 = energies(-h), p2 = energies(h / 2), m2 = energies(-h / 2);
  double fd[2];
  for (int k = 0; k < 2; ++k) {
    const double d1 = (p1[k] - m1[k]) / (2 * h), d2 = (p2[k] - m2[k]) / h;
    fd[k] = (4 * d2 - d1) / 3;
    std::printf("cc PRINT CCSD(T) density FD %s %d frozen, %s: FD(h=%.0e) %.10f, FD(h/2) %.10f, Richardson %.10f\n", sys.name.c_str(), nfc,
                k == 0 ? "E_CCSD" : "E_CCSD(T)", h, d1, d2, fd[k]);
  }
  std::printf("cc PRINT   Tr(D_CCSD(T) V) %.10f, dE_CCSD(T)/dx %.10f, diff %.2e; (T) part of the derivative %.3e\n", an_t, fd[1], an_t - fd[1],
              fd[1] - fd[0]);
  CHECK(std::abs(an_t - fd[1]) < kFdTol);
  CHECK(std::abs(fd[1] - fd[0]) > 100 * kFdTol);  // the (T) part is far above the tolerance: the check sees it
  if (ccsd_control) {
    const double an = expect(cc(sys.scf, sys.hf, tight_cc));
    std::printf("cc PRINT   Tr(D_CCSD V) %.10f, dE_CCSD/dx %.10f, diff %.2e\n", an, fd[0], an - fd[0]);
    CHECK(std::abs(an - fd[0]) < kFdTol);
  }
}

}  // namespace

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
