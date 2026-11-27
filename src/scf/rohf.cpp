// WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET: read the warning at the top of src/scf/rohf.hpp before touching any
// ROHF code.
#include "scf/rohf.hpp"

#include <algorithm>

#include "core/linalg.hpp"

namespace dusk::rohf {
namespace {

// eigenvalues of the diagonal block [f, f + l) of the symmetric A
std::vector<double> block_eigenvalues(const Matrix& A, std::size_t f, std::size_t l) {
  Matrix B(l, l);
  for (std::size_t i = 0; i < l; ++i)
    for (std::size_t j = 0; j < l; ++j) B(i, j) = A(f + i, f + j);
  std::vector<double> w;
  la::eigh(std::move(B), w);
  return w;
}

}  // namespace

Matrix effective_fock(const std::vector<Matrix>& F, const Matrix& C, const Matrix& S, int nalpha, int nbeta) {
  const std::size_t m = C.cols, nc = std::min(nalpha, nbeta), nM = std::max(nalpha, nbeta);
  const int mi = nalpha <= nbeta ? 0 : 1;  // the minority spin
  const Matrix Fm = la::gemm(la::gemm(C, true, F[mi], false), false, C, false);
  const Matrix FM = la::gemm(la::gemm(C, true, F[1 - mi], false), false, C, false);
  Matrix Fe = Fm;
  for (std::size_t k = 0; k < Fe.a.size(); ++k) Fe.a[k] = 0.5 * (Fm.a[k] + FM.a[k]);
  for (std::size_t o = nc; o < nM; ++o) {
    for (std::size_t c = 0; c < nc; ++c) Fe(o, c) = Fe(c, o) = Fm(o, c);
    for (std::size_t v = nM; v < m; ++v) Fe(v, o) = Fe(o, v) = FM(v, o);
  }
  if (nM > nc && nc > 0 && m > nM) {
    auto mx = [](const std::vector<double>& w) { return *std::max_element(w.begin(), w.end()); };
    auto mn = [](const std::vector<double>& w) { return *std::min_element(w.begin(), w.end()); };
    const std::vector<double> ec = block_eigenvalues(Fe, 0, nc), eo = block_eigenvalues(Fe, nc, nM - nc),
                              ev = block_eigenvalues(Fe, nM, m - nM);
    const double so = std::max(0.0, mx(ec) - mn(eo) + 0.1), sv = std::max(0.0, mx(eo) + so - mn(ev) + 0.1);
    for (std::size_t k = nc; k < nM; ++k) Fe(k, k) += so;
    for (std::size_t k = nM; k < m; ++k) Fe(k, k) += sv;
  }
  const Matrix SC = la::gemm(S, false, C, false);
  return la::gemm(la::gemm(SC, false, Fe, false), false, SC, true);
}

std::size_t size(int nalpha, int nbeta, std::size_t nmo) {
  const std::size_t nc = std::min(nalpha, nbeta), nM = std::max(nalpha, nbeta);
  return nc * (nmo - nc) + (nM - nc) * (nmo - nM);
}

std::vector<std::size_t> index(int nalpha, int nbeta, std::size_t n) {
  const std::size_t nc = std::min(nalpha, nbeta), nM = std::max(nalpha, nbeta);
  const int mi = nalpha <= nbeta ? 0 : 1;
  std::vector<std::size_t> idx;
  for (int s = 0; s < 2; ++s) {
    const std::size_t nocc = s ? nbeta : nalpha;
    for (std::size_t i = 0; i < nocc; ++i)
      for (std::size_t a = 0; a < n - nocc; ++a)
        idx.push_back(s == mi ? i * (n - nc) + a : i < nc ? i * (n - nc) + nM - nc + a : nc * (n - nc) + (i - nc) * (n - nM) + a);
  }
  return idx;
}

std::vector<double> project(const std::vector<double>& u, int nalpha, int nbeta, std::size_t nmo) {
  const std::vector<std::size_t> idx = index(nalpha, nbeta, nmo);
  std::vector<double> r(size(nalpha, nbeta, nmo), 0.0);
  for (std::size_t k = 0; k < idx.size(); ++k) r[idx[k]] += u[k];
  return r;
}

Matrix rotation(const std::vector<double>& p, int nalpha, int nbeta, std::size_t n) {
  const std::size_t nc = std::min(nalpha, nbeta), nM = std::max(nalpha, nbeta);
  Matrix K(n, n);
  std::size_t at = 0;
  for (std::size_t i = 0; i < nM; ++i)
    for (std::size_t a = i < nc ? nc : nM; a < n; ++a, ++at) K(a, i) = p[at], K(i, a) = -p[at];
  return K;
}

void canonicalise(Matrix& C, const Matrix& F, int nalpha, int nbeta, std::vector<double>& eps) {
  const std::size_t bounds[4] = {0, (std::size_t)std::min(nalpha, nbeta), (std::size_t)std::max(nalpha, nbeta), C.cols};
  eps.clear();
  Matrix out(C.rows, C.cols);
  for (int b = 0; b < 3; ++b) {
    const std::size_t j0 = bounds[b], j1 = bounds[b + 1];
    if (j1 == j0) continue;
    Matrix B(C.rows, j1 - j0);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) B(i, j - j0) = C(i, j);
    std::vector<double> w;
    const Matrix R = la::gemm(B, false, la::eigh(la::gemm(la::gemm(B, true, F, false), false, B, false), w), false);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) out(i, j) = R(i, j - j0);
    eps.insert(eps.end(), w.begin(), w.end());
  }
  C = std::move(out);
}

}  // namespace dusk::rohf
