// The tensor kernels of the coupled-cluster code (src/post/tape.hpp) against their first versions, which stay in the
// library behind tn::reference_kernels (issue #12).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "dusk/cc.hpp"
#include "post/tape.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kKernelTol = 1e-13;   // one einsum on numbers of size 1
constexpr double kEnergyTol = 1e-10;   // CCSD correlation energy and (T), new kernels minus first version
constexpr double kDensityTol = 1e-9;   // largest element of the density difference

struct ReferenceKernels {  // switches the first versions on for its scope
  ReferenceKernels() { tn::reference_kernels = true; }
  ~ReferenceKernels() { tn::reference_kernels = false; }
};

tn::Tensor random_tensor(const std::string& labels, unsigned& seed) {
  std::vector<std::size_t> dim;
  for (char ch : labels) dim.push_back(ch >= 'i' ? 3 + (ch - 'i') % 2 : 5 + (ch - 'a') % 3);  // i.. occupied-like, a.. virtual-like
  tn::Tensor t = tn::make(dim);
  for (double& x : t.d) {
    seed = seed * 1664525u + 1013904223u;
    x = (seed >> 8) / 16777216.0 - 0.5;
  }
  return t;
}

double max_diff(const tn::Tensor& a, const tn::Tensor& b) {
  REQUIRE(a.dim == b.dim);
  double m = 0;
  for (std::size_t i = 0; i < a.d.size(); ++i) m = std::max(m, std::abs(a.d[i] - b.d[i]));
  return m;
}

}  // namespace

TEST_CASE("cc: einsum and the tape reproduce their first versions on random tensors") {
  // every shape of contraction in cc.cpp and cc_rhf.cpp: operands usable as they are, transposed, or only after a
  // permutation; output in product order or not; outer products, full contractions, plain permutations
  const char* specs[] = {"ijef,abef->ijab", "mnab,mnef->abef", "mb,amef->abef", "ijef,ijab->abef", "abef,amef->mb",
                         "abcd,ijcd->ijab", "ijab,abcd->ijcd", "kdac,ijcd->kaij", "akic,kjcb->ijab", "bkci,kjac->ijab",
                         "imae,mbej->ijab", "kcld,ilcd->ki", "kcld,klad->ac", "kc,ikac->ia", "ia,jb->ijab",
                         "id,la->ilda", "ia,ia->", "iajb,ijab->", "ijab,ijab->", "kc,ka->ac",
                         "klij,klab->ijab", "ma,mbij->ijab", "ie,abej->ijab", "jb,ia->ijab", "ijab,ia->jb"};
  unsigned seed = 12345u;
  double worst = 0;
  for (const char* spec : specs) {
    const std::string s = spec, sa = s.substr(0, s.find(',')), sb = s.substr(s.find(',') + 1, s.find("->") - s.find(',') - 1);
    const tn::Tensor A = random_tensor(sa, seed), B = random_tensor(sb, seed);
    const tn::Tensor fast = tn::einsum(s, A, &B, -0.5);
    const tn::Tensor ref = tn::einsum_reference(s, A, &B, -0.5);
    const double d = max_diff(fast, ref);
    INFO(s << ": " << d);
    CHECK(d < kKernelTol);
    worst = std::max(worst, d);
  }
  for (const char* spec : {"ijab->jiba", "abef->baef", "kcai->akic", "iajm->ijam", "ijab->ijab", "ijkabc->kjicba"}) {
    const std::string s = spec, from = s.substr(0, s.find("->")), to = s.substr(s.find("->") + 2);
    const tn::Tensor A = random_tensor(from, seed);
    const tn::Tensor fast = tn::permute(A, from, to);
    tn::Tensor ref;
    {
      ReferenceKernels on;
      ref = tn::permute(A, from, to);
    }
    CHECK(max_diff(fast, ref) == 0.0);
  }
  // a recorded function of two variables and its gradient, both ways
  auto run = [&](std::vector<tn::Tensor>& grad) {
    unsigned sd = 777u;
    tn::Tape T;
    // o = 3, v = 5 for every label ('i' and 'a' are the labels of those sizes)
    const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("aaaa", sd), false);
    const int tau = T.add({{y, 1}, {T.ein("ia,jb->ijab", x, x), 0.5}});
    const int z = T.add({{T.ein("abcd,ijcd->ijab", w, tau), 0.5}, {T.perm("ijab->jiba", tau), -2}, {y, 0.25}});
    const int f = T.add({{T.ein("ijab,ijab->", z, tau), 1}, {T.ein("ia,ia->", T.ein("ijab,jb->ia", z, x), x), 3}});
    T.backward(f);
    grad = {T.g[x], T.g[y]};
    return T.v[f].d[0];
  };
  std::vector<tn::Tensor> g_fast, g_ref;
  const double f_fast = run(g_fast);
  double f_ref;
  {
    ReferenceKernels on;
    f_ref = run(g_ref);
  }
  CHECK(std::abs(f_fast - f_ref) < 1e-11 * std::max(1.0, std::abs(f_ref)));
  for (int k = 0; k < 2; ++k) CHECK(max_diff(g_fast[k], g_ref[k]) < 1e-11);
  std::printf("cc PRINT einsum vs first version: largest element difference %.2e over %zu contractions; tape value %.12f (diff %.2e)\n",
              worst, sizeof specs / sizeof specs[0], f_fast, f_fast - f_ref);
}

TEST_CASE("cc: the tensor kernels reproduce their first versions, OH UHF with a frozen core") {
  const Molecule mol = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2);
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight(true);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  SCF scf(mol, basis, o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCOptions co{.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-12};
  const CCResult a = cc(scf, hf, co);
  CCResult b;
  {
    ReferenceKernels on;
    b = cc(scf, hf, co);
  }
  double dd = 0;
  for (int s = 0; s < 2; ++s)
    for (std::size_t i = 0; i < a.D[s].size(); ++i) dd = std::max(dd, std::abs(a.D[s].a[i] - b.D[s].a[i]));
  std::printf("cc PRINT new kernels vs first version, OH UHF def2-svp, 1 frozen: E_CCSD,c %.12f (diff %.2e), E_(T) %.12f (diff %.2e), "
              "density max diff %.2e\n", a.e_ccsd_corr, a.e_ccsd_corr - b.e_ccsd_corr, a.e_triples, a.e_triples - b.e_triples, dd);
  CHECK(std::abs(a.e_ccsd_corr - b.e_ccsd_corr) < kEnergyTol);
  CHECK(std::abs(a.e_triples - b.e_triples) < kEnergyTol);
  CHECK(dd < kDensityTol);
}
