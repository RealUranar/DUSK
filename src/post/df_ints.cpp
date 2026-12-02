#include "post/df_ints.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk {

Matrix df_metric_inv_sqrt(const bite::Basis& aux) {
  Timer tm("df_metric");
  const std::size_t n = aux.nbf();
  Matrix J(n, n);
  J.a = bite::coulomb_2c(aux);
  std::vector<double> w;
  const Matrix U = la::eigh(J, w);
  if (w.empty() || w.front() < 1e-12)
    throw std::runtime_error("density fitting: the auxiliary Coulomb metric is (nearly) singular, smallest eigenvalue " +
                             std::to_string(w.empty() ? 0.0 : w.front()));
  Matrix Us = U;  // U diag(w^-1/4): Us Us^T = J^-1/2
  for (std::size_t r = 0; r < n; ++r)
    for (std::size_t k = 0; k < n; ++k) Us(r, k) *= 1.0 / std::sqrt(std::sqrt(w[k]));
  return la::gemm(Us, false, Us, true);
}

std::vector<double> df_b_tensor(const bite::Basis& orb, const bite::Basis& aux, const Matrix& C1, const Matrix& C2,
                                const Matrix& Jm12) {
  Timer tm("df_b_tensor");
  const std::size_t nbf = orb.nbf(), naux = aux.nbf(), n1 = C1.cols, n2 = C2.cols;
  if (C1.rows != nbf || C2.rows != nbf || Jm12.rows != naux) throw std::invalid_argument("df_b_tensor: dimensions do not match");
  std::vector<double> t3 = bite::coulomb_3c(orb, aux);  // [mu][nu][P]
  // second index: X [mu][q][P] = sum_nu C2_nu,q (mu nu|P)
  Matrix X(nbf * n2, naux);
  {
    Matrix blk(nbf, naux);
    for (std::size_t mu = 0; mu < nbf; ++mu) {
      std::copy(t3.begin() + mu * nbf * naux, t3.begin() + (mu + 1) * nbf * naux, blk.a.begin());
      const Matrix Y = la::gemm(C2, true, blk, false);  // n2 x naux
      std::copy(Y.a.begin(), Y.a.end(), X.a.begin() + mu * n2 * naux);
    }
  }
  t3 = {};
  t3.shrink_to_fit();
  // first index: Z [p][q P] = sum_mu C1_mu,p X [mu][q P]
  Matrix Xv;
  Xv.rows = nbf, Xv.cols = n2 * naux, Xv.a = std::move(X.a);
  Matrix Z = la::gemm(C1, true, Xv, false);  // n1 x (n2 naux)
  Xv = Matrix();
  // fitting: B [pq][P] = Z [pq][Q] Jm12 [Q][P]
  Matrix Zr;
  Zr.rows = n1 * n2, Zr.cols = naux, Zr.a = std::move(Z.a);
  return std::move(la::gemm(Zr, false, Jm12, false).a);
}

std::vector<double> df_four_index(const std::vector<double>& B, std::size_t n, std::size_t naux) {
  Timer tm("df_four_index");
  Matrix M;
  M.rows = n * n, M.cols = naux, M.a = B;
  return std::move(la::gemm(M, false, M, true).a);
}

}  // namespace dusk
