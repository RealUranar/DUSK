// Internal: chemists' integrals over an alpha and a beta set of spatial orbitals and the antisymmetrised spin-orbital
// integrals built from them (issue #10: open-shell local correlation, density-fitted UHF correlation).
#pragma once

#include <cstddef>
#include <vector>

#include "core/linalg.hpp"
#include "dusk/matrix.hpp"

namespace dusk {

/// A spin orbital: spin 0 (alpha) or 1 (beta) and its column in the orbital set of that spin.
struct SpinOrbital {
  int spin;
  std::size_t idx;
};

/// (pr|qs) with pr of spin s1 and qs of spin s2 over n[0] alpha and n[1] beta orbitals: g[0] = (aa|aa) and g[1] =
/// (bb|bb) row-major n_s^4, g[2] = (aa|bb) [p][r][q][s] with p, r alpha and q, s beta (n0^2 n1^2). Empty blocks for an
/// empty spin.
struct SpinIntegrals {
  std::size_t n[2] = {0, 0};
  std::vector<double> g[3];
  double operator()(int s1, int s2, std::size_t p, std::size_t r, std::size_t q, std::size_t s) const {
    if (s1 == s2) {
      const std::size_t m = n[s1];
      return g[s1][((p * m + r) * m + q) * m + s];
    }
    if (s1 == 0) return g[2][((p * n[0] + r) * n[1] + q) * n[1] + s];
    return g[2][((q * n[0] + s) * n[1] + p) * n[1] + r];
  }
};

/// The blocks from fitted three-index tensors B_s [p][q][P] (n_s x n_s x naux): (pq|rs) = sum_P B_pq^P B_rs^P.
inline SpinIntegrals spin_integrals_from_b(const std::vector<double>& B0, std::size_t n0, const std::vector<double>& B1, std::size_t n1,
                                           std::size_t naux) {
  SpinIntegrals si;
  si.n[0] = n0, si.n[1] = n1;
  Matrix M0, M1;
  M0.rows = n0 * n0, M0.cols = naux, M0.a = B0;
  M1.rows = n1 * n1, M1.cols = naux, M1.a = B1;
  if (n0) si.g[0] = std::move(la::gemm(M0, false, M0, true).a);
  if (n1) si.g[1] = std::move(la::gemm(M1, false, M1, true).a);
  if (n0 && n1) si.g[2] = std::move(la::gemm(M0, false, M1, true).a);
  return si;
}

/// <pq||rs> = (pr|qs) - (ps|qr) (each term only where the spins match) over the spin orbitals `so`, row-major n^4.
inline std::vector<double> antisymmetrized(const SpinIntegrals& si, const std::vector<SpinOrbital>& so) {
  const std::size_t n = so.size();
  std::vector<double> G(n * n * n * n);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q)
      for (std::size_t r = 0; r < n; ++r)
        for (std::size_t s = 0; s < n; ++s) {
          double x = 0;
          if (so[p].spin == so[r].spin && so[q].spin == so[s].spin) x += si(so[p].spin, so[q].spin, so[p].idx, so[r].idx, so[q].idx, so[s].idx);
          if (so[p].spin == so[s].spin && so[q].spin == so[r].spin) x -= si(so[p].spin, so[q].spin, so[p].idx, so[s].idx, so[q].idx, so[r].idx);
          G[((p * n + q) * n + r) * n + s] = x;
        }
  return G;
}

}  // namespace dusk
