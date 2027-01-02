// The density-fitted terms of the analytic Hessian in batches (src/hessian/ri_batched.hpp): the batched sums against the plain
// formulas, the sizes of the batches, and Hessians at a small memory_mb against those with the dense tensors.
#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <bite/derivatives.hpp>

#include "common.hpp"
#include "dusk/hessian.hpp"
#include "hessian/ri_batched.hpp"

namespace {

double max_diff(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double d = 0;
  for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
  return d;
}

std::vector<int> atoms_of(const bite::Basis& b) {
  std::vector<int> a;
  for (std::size_t s = 0; s < b.nshell(); ++s) a.insert(a.end(), static_cast<std::size_t>(b.shell(s).nfunc), b.shell(s).atom);
  return a;
}

struct Terms {
  std::vector<double> H, rJ;
  std::vector<std::vector<dusk::Matrix>> F;
};
double max_diff(const Terms& a, const Terms& b) {
  double d = std::max(max_diff(a.H, b.H), max_diff(a.rJ, b.rJ));
  for (std::size_t s = 0; s < a.F.size(); ++s)
    for (std::size_t k = 0; k < a.F[s].size(); ++k) d = std::max(d, max_diff(a.F[s][k].a, b.F[s][k].a));
  return d;
}

}  // namespace

TEST_CASE("hessian: density-fitted derivative terms in batches equal the plain sums (1/r and erfc; one and two spins)") {
  // random orbitals and coefficients c^ij = c^ji: no symmetry of a wavefunction hides an index error
  const dusk::Molecule m = testing_dusk::make_mol({{8, {0.1, -0.2, 0.3}}, {1, {0.9, 0.3, -0.1}}, {1, {-0.8, 0.7, -0.6}}});
  const bite::Basis basis = dusk::load_basis(m, "def2-svp"), aux = dusk::load_basis(m, "def2-universal-jkfit");
  const std::size_t n = basis.nbf(), na = aux.nbf(), nat = m.atoms.size(), n3 = 3 * nat;
  const std::vector<int> ao = atoms_of(basis), ax_atom = atoms_of(aux);
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  for (const double omega : {0.0, -0.3}) {
    bite::FitOptions fo;
    fo.exec.omega = omega, fo.exec.screening.threshold = 0;
    const bite::DensityFitter fit(aux, fo);
    const std::span<const double> X = fit.inverse_root();
    const std::vector<double> dM = bite::coulomb_2c_deriv(aux, fo.exec), dO = bite::coulomb_3c_deriv_orb(basis, aux, fo.exec),
                              dA = bite::coulomb_3c_deriv_aux(basis, aux, fo.exec);
    for (const std::vector<std::size_t>& nocc : {std::vector<std::size_t>{4}, {3, 1}, {2, 0}}) {
      const std::size_t ns = nocc.size();
      const double occ = ns == 1 ? 2.0 : 1.0, fac = 0.4;
      std::vector<dusk::Matrix> C, Co;
      std::vector<std::vector<double>> cpi;
      std::vector<double> c(na);
      for (double& v : c) v = 0.1 * u(rng);
      for (const std::size_t no : nocc) {
        C.emplace_back(n, n), Co.emplace_back(n, no);
        for (double& v : C.back().a) v = 0.3 * u(rng);
        for (std::size_t mu = 0; mu < n; ++mu)
          for (std::size_t i = 0; i < no; ++i) Co.back()(mu, i) = C.back()(mu, i);
        cpi.emplace_back(n * no * na);
        for (double& v : cpi.back()) v = 0.1 * u(rng);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t j = 0; j < i; ++j) std::copy_n(&cpi.back()[(j * no + i) * na], na, &cpi.back()[(i * no + j) * na]);
      }
      const auto zero = [&] {
        Terms t{std::vector<double>(n3 * n3, 0.0), std::vector<double>(n3 * na, 0.0), {}};
        for (const std::size_t no : nocc) t.F.emplace_back(n3, dusk::Matrix(n, no));
        return t;
      };
      // the formulas of docs/hessian-analytic.md, term by term
      Terms ref = zero();
      for (std::size_t s = 0; s < ns; ++s) {
        const std::size_t no = nocc[s];
        std::vector<std::vector<double>> rx;
        for (std::size_t k = 0; k < n3; ++k) {
          const int a = static_cast<int>(k / 3);
          const std::size_t x = k % 3;
          std::vector<double> half(n * no * na, 0.0), b(n * no * na, 0.0), r(no * no * na, 0.0);
          for (std::size_t mu = 0; mu < n; ++mu)
            for (std::size_t nu = 0; nu < n; ++nu)
              for (std::size_t P = 0; P < na; ++P) {
                const double d = (ao[mu] == a ? dO[((x * n + mu) * n + nu) * na + P] : 0.0) + (ao[nu] == a ? dO[((x * n + nu) * n + mu) * na + P] : 0.0) +
                                 (ax_atom[P] == a ? dA[((x * n + mu) * n + nu) * na + P] : 0.0);
                for (std::size_t i = 0; i < no; ++i) half[(mu * no + i) * na + P] += d * Co[s](nu, i);
              }
          for (std::size_t p = 0; p < n; ++p)
            for (std::size_t mu = 0; mu < n; ++mu)
              for (std::size_t iP = 0; iP < no * na; ++iP) b[p * no * na + iP] += C[s](mu, p) * half[mu * no * na + iP];
          for (std::size_t ij = 0; ij < no * no; ++ij)
            for (std::size_t P = 0; P < na; ++P) {
              double v = b[ij * na + P];
              for (std::size_t Q = 0; Q < na; ++Q) {
                if (ax_atom[P] == a) v -= dM[(x * na + P) * na + Q] * cpi[s][ij * na + Q];
                if (ax_atom[Q] == a) v -= dM[(x * na + Q) * na + P] * cpi[s][ij * na + Q];
              }
              r[ij * na + P] = v;
            }
          for (std::size_t i = 0; i < no; ++i)
            for (std::size_t P = 0; P < na; ++P) ref.rJ[k * na + P] += occ * r[(i * no + i) * na + P];
          for (std::size_t p = 0; p < n; ++p)
            for (std::size_t j = 0; j < no; ++j)
              for (std::size_t P = 0; P < na; ++P) {
                double v = b[(p * no + j) * na + P] * c[P];
                for (std::size_t i = 0; i < no; ++i)
                  v -= fac * (b[(p * no + i) * na + P] * cpi[s][(j * no + i) * na + P] + cpi[s][(p * no + i) * na + P] * r[(j * no + i) * na + P]);
                ref.F[s][k](p, j) += v;
              }
          std::vector<double> rX(no * no * na, 0.0);
          for (std::size_t ij = 0; ij < no * no; ++ij)
            for (std::size_t P = 0; P < na; ++P)
              for (std::size_t Q = 0; Q < na; ++Q) rX[ij * na + Q] += r[ij * na + P] * X[P * na + Q];
          rx.push_back(std::move(rX));
        }
        for (std::size_t k = 0; k < n3; ++k)
          for (std::size_t l = 0; l < n3; ++l)
            for (std::size_t q = 0; q < rx[k].size(); ++q) ref.H[k * n3 + l] -= fac * occ * rx[k][q] * rx[l][q];
      }
      double big = 0;
      for (const double v : ref.H) big = std::max(big, std::abs(v));
      std::vector<dusk::RIBatchOrbitals> orbs;
      for (std::size_t s = 0; s < ns; ++s) orbs.push_back({&C[s], &Co[s]});
      for (const auto& [block, pairs] : {std::pair<std::size_t, std::size_t>{na, 100}, {40, 3}, {1, 1}}) {
        dusk::RIBatchPlan plan;
        plan.block = block, plan.pairs = pairs;
        Terms t = zero();
        dusk::add_ri_first_derivatives_batched(basis, fit, orbs, cpi, c, dM, fac, true, true, 0, plan, t.H, t.F, t.rJ);
        const double d = max_diff(t, ref);
        MESSAGE("nocc " << nocc[0] << " + " << (ns > 1 ? nocc[1] : 0) << ", omega " << omega << ", blocks of " << block << ", " << pairs
                        << " pairs: largest difference " << d << ", largest |H| " << big);
        CHECK(big > 0.01);
        CHECK(d < 1e-11 * std::max(1.0, big));
      }
    }
  }
}

TEST_CASE("hessian: sizes of the density-fitting batches keep the budget") {
  const std::size_t n = 455, na = 2200, n3 = 135, shell = 9;  // about sucrose def2-SVP
  for (const std::vector<std::size_t>& nocc : {std::vector<std::size_t>{91}, {91, 90}})
    for (const bool k : {false, true}) {
      const double least = dusk::plan_ri_batches(n, na, shell, n3, nocc, k, 0.0).smallest_bytes;
      std::size_t before = 1000000;
      for (const double f : {1.0, 1.2, 2.0, 5.0, 20.0, 100.0}) {
        const dusk::RIBatchPlan p = dusk::plan_ri_batches(n, na, shell, n3, nocc, k, f * least);
        CHECK(p.smallest_bytes == least);
        CHECK(p.bytes <= f * least * (1 + 1e-12));
        CHECK(p.block >= shell);
        CHECK(p.block <= na);
        CHECK((k ? p.pairs * p.passes >= 91 * 92 / 2 : p.passes == 1));
        CHECK(p.passes <= before);
        before = p.passes;
      }
      CHECK(before == 1);
    }
}

TEST_CASE("hessian: RI Hessians at a small memory_mb (batches) equal those with the dense tensors; too small is refused") {
  const auto hessian = [](const dusk::Molecule& m, const char* method, double mb) {
    dusk::Options o = testing_dusk::tight();
    o.method = method, o.memory_mb = mb, o.grid_level = 1, o.threads = 2;
    o.convergence.commutator = 1e-9;
    if (m.multiplicity > 1) o.reference = dusk::Reference::Unrestricted;
    dusk::SCF scf(m, dusk::load_basis(m, "def2-tzvp"), o);
    scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
    const dusk::Result r = scf.run();
    return dusk::hessian_analytic(scf, r);
  };
  dusk::Molecule ch2 = testing_dusk::make_mol({{6, {0.0, 0.0, 0.19}}, {1, {0.0, 1.87, -0.57}}, {1, {0.0, -1.87, -0.57}}});
  ch2.multiplicity = 3;
  for (const dusk::Molecule& m : {testing_dusk::water(), ch2})
    for (const char* method : {"hf", "pbe", "b3lyp", "wb97x"}) {
      const double small = 10.0;
      const std::size_t n = dusk::load_basis(m, "def2-tzvp").nbf(), na = dusk::load_basis(m, "def2-universal-jkfit").nbf();
      REQUIRE(8.0 * 6 * n * n * na > 0.75 * small * 1048576);  // more than the largest possible share: the batches are used
      const dusk::HessianResult a = hessian(m, method, 2000), b = hessian(m, method, small);
      const double d = max_diff(a.hessian.a, b.hessian.a);
      MESSAGE(std::string(m.multiplicity > 1 ? "CH2 triplet " : "water ") << std::string(method) << ": max |H_batches - H_dense| = " << d);
      CHECK(d < 1e-8);
    }
  std::string what;
  try {
    hessian(testing_dusk::water(), "hf", 2.0);
  } catch (const std::invalid_argument& e) {
    what = e.what();
  }
  MESSAGE(what);
  CHECK(what.rfind("hessian_analytic: ", 0) == 0);
  CHECK(what.find("smallest batches") != std::string::npos);
  CHECK(what.find("memory_mb") != std::string::npos);
}
