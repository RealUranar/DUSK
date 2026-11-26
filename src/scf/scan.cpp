#include <cmath>
#include <stdexcept>

#include "core/linalg.hpp"
#include "molscf/scf.hpp"

namespace molscf {
namespace {

// M^(-1/2) of a symmetric positive-definite matrix
Matrix inv_sqrt(const Matrix& M) {
  std::vector<double> w;
  const Matrix U = la::eigh(M, w);
  Matrix Us = U;
  for (std::size_t i = 0; i < Us.rows; ++i)
    for (std::size_t j = 0; j < Us.cols; ++j) Us(i, j) /= std::sqrt(w[j]);
  return la::gemm(Us, false, U, true);
}

Matrix leading_columns(const Matrix& C, std::size_t k) {
  Matrix A(C.rows, k);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (std::size_t j = 0; j < k; ++j) A(i, j) = C(i, j);
  return A;
}

// Occupied orbitals C_n + t (C_n - C_n-1) with C_n-1 first rotated onto C_n (orthogonal Procrustes in the S metric:
// R = polar factor of C_n-1^T S C_n), then Loewdin-orthonormalised. Virtuals and energies stay those of `cur`.
Wavefunction extrapolate(const Wavefunction& cur, const Wavefunction& prev, const Matrix& S, double t) {
  Wavefunction g = cur;
  for (int s = 0; s < (cur.unrestricted ? 2 : 1); ++s) {
    const std::size_t k = s ? cur.nbeta : cur.nalpha;
    if (k == 0) continue;
    const Matrix B = leading_columns(cur.C[s], k), A = leading_columns(prev.C[s], k);
    const Matrix M = la::gemm(la::gemm(A, true, S, false), false, B, false);
    const Matrix R = la::gemm(M, false, inv_sqrt(la::gemm(M, true, M, false)), false);
    Matrix E = B;
    la::axpy(E, t, B);
    la::axpy(E, -t, la::gemm(A, false, R, false));
    E = la::gemm(E, false, inv_sqrt(la::gemm(la::gemm(E, true, S, false), false, E, false)), false);
    for (std::size_t i = 0; i < E.rows; ++i)
      for (std::size_t j = 0; j < k; ++j) g.C[s](i, j) = E(i, j);
  }
  return g;
}

}  // namespace

std::vector<ScanPoint> scan(SCF& scf, std::size_t perturbation, double start, double step,
                            const std::function<bool(const ScanPoint&)>& keep_going, int max_halvings) {
  if (step == 0.0) throw std::invalid_argument("scan: step must not be zero");
  std::vector<ScanPoint> pts;
  double l = start;
  int halvings = 0;  // net number of step halvings in force; a converged point takes one back
  for (;;) {
    scf.set_strength(perturbation, l);
    // a failed run leaves its own orbitals behind, so the guess is always set from the converged points
    if (pts.size() >= 2) {
      const ScanPoint &a = pts[pts.size() - 2], &b = pts.back();
      scf.set_guess(extrapolate(b.result.wfn, a.result.wfn, scf.overlap(), (l - b.strength) / (b.strength - a.strength)));
    } else if (pts.size() == 1)
      scf.set_guess(pts.back().result.wfn);
    Result r = scf.run();
    if (r.converged) {
      pts.push_back({l, std::move(r)});
      if (!keep_going(pts.back())) break;
      if (halvings > 0) --halvings;
      l += step * std::ldexp(1.0, -halvings);
    } else {
      if (pts.empty() || ++halvings > max_halvings) break;
      l = pts.back().strength + step * std::ldexp(1.0, -halvings);
    }
  }
  return pts;
}

}  // namespace molscf
