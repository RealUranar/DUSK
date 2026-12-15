// CASCI / full CI: determinant CI over alpha and beta strings, direct sigma, block Davidson, RDMs (dusk/ci.hpp).
//
// Strings: k electrons in n orbitals as bit strings in ascending integer order; the address of a string is its rank
// in that order, sum_j binom(o_j, j + 1) over its occupied orbitals o_0 < o_1 < ... (combinatorial number system).
// A determinant |Ia Ib> = (alpha creators of Ia)(beta creators of Ib)|0>; E^beta_pq is even, so the two spins carry
// their own signs. Links of string I: every J = E_pq I != 0 with its sign, <J|E_pq|I> = sign.
// Sigma (Knowles-Handy): H = sum_rs h'_rs E_rs + 1/2 sum (rs|pq) E_rs E_pq, h'_rs = Fc_rs - 1/2 sum_p (rp|ps):
//   T_pq = E_pq c, G_rs = 1/2 sum_pq (rs|pq) T_pq + h'_rs c (one GEMM), sigma = sum_rs E_rs G_rs; in blocks of alpha
//   strings so that T and G fit the memory left beside the Davidson vectors.
// RDMs: <E_pq E_rs> = sum_I (E_qp c)_I (E_rs c)_I per spin pair, a GEMM of the same T blocks.
// CIOperator holds the strings, integrals and blocks; ci() is one CIOperator::solve.
#include "dusk/ci.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "post/mo_integrals.hpp"

namespace dusk {
namespace {

using u64 = std::uint64_t;
constexpr double kMB = 1048576.0;

double binom(int n, int k) {
  if (k < 0 || k > n) return 0;
  double r = 1;
  for (int j = 1; j <= k; ++j) r = r * (n - k + j) / j;
  return std::round(r);
}

struct Strings {
  int n = 0, k = 0;
  std::size_t count = 0, nlink = 0;
  std::vector<u64> s;
  std::vector<int> pq, qp, J;  // per link (string-major, nlink each): p n + q, q n + p, target string
  std::vector<signed char> sg;

  Strings(int norb, int nel) : n(norb), k(nel) {
    count = static_cast<std::size_t>(binom(n, k));
    nlink = static_cast<std::size_t>(k) * (n - k + 1);
    std::vector<std::vector<std::size_t>> bin(n + 1, std::vector<std::size_t>(k + 2, 0));
    for (int o = 0; o <= n; ++o)
      for (int j = 0; j <= k + 1; ++j) bin[o][j] = static_cast<std::size_t>(binom(o, j));
    auto addr = [&](u64 x) {
      std::size_t a = 0;
      for (int j = 0, o = 0; x; ++o, x >>= 1)
        if (x & 1) a += bin[o][++j];
      return a;
    };
    s.resize(count);
    u64 x = k == 0 ? 0 : (~0ull >> (64 - k));
    for (std::size_t i = 0; i < count; ++i) {
      s[i] = x;
      if (i + 1 < count) {  // Gosper: next larger integer with k bits
        const u64 c = x & (~x + 1), r = x + c;
        x = (((r ^ x) >> 2) / c) | r;
      }
    }
    pq.resize(count * nlink), qp.resize(count * nlink), J.resize(count * nlink), sg.resize(count * nlink);
    for (std::size_t i = 0; i < count; ++i) {
      std::size_t l = i * nlink;
      for (int q = 0; q < n; ++q) {
        if (!(s[i] >> q & 1)) continue;
        const u64 removed = s[i] & ~(1ull << q);
        for (int p = 0; p < n; ++p) {
          if (p != q && (removed >> p & 1)) continue;
          const int lo = std::min(p, q), hi = std::max(p, q);
          const u64 between = hi - lo > 1 ? ((1ull << hi) - 1) & ~((2ull << lo) - 1) : 0;  // orbitals lo+1 .. hi-1
          pq[l] = p * n + q, qp[l] = q * n + p;
          J[l] = static_cast<int>(addr(removed | (1ull << p)));
          sg[l] = std::popcount(removed & between) & 1 ? -1 : 1;
          ++l;
        }
      }
    }
  }
  std::vector<int> occ(std::size_t i) const {
    std::vector<int> o;
    for (int p = 0; p < n; ++p)
      if (s[i] >> p & 1) o.push_back(p);
    return o;
  }
};

struct Space {
  int n;
  const Strings &A, &B;
  std::size_t size() const { return A.count * B.count; }
  // enough work in m alpha strings for a parallel region (small spaces stay serial: no thread wake-ups per block)
  bool big(std::size_t m) const { return m * B.count * (A.nlink + B.nlink) >= 65536; }

  // T[pq][(Ia - a0) nb + Ib] = (E_pq c) for alpha strings a0 .. a0 + m - 1, the alpha part into Ta, the beta part into
  // Tb (Tb == Ta: the spin sum)
  void apply_E(const double* c, std::size_t a0, std::size_t m, double* Ta, double* Tb) const {
    const std::size_t nb = B.count, ld = m * nb, n2 = static_cast<std::size_t>(n) * n;
    std::fill(Ta, Ta + n2 * ld, 0.0);
    if (Tb != Ta) std::fill(Tb, Tb + n2 * ld, 0.0);
#pragma omp parallel for schedule(dynamic) if (big(m))
    for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(m); ++ii) {
      const std::size_t i = static_cast<std::size_t>(ii), Ia = a0 + i;
      // <Ia|E_qp|Ja> = <Ja|E_pq|Ia>: the links of Ia, transposed
      for (std::size_t l = Ia * A.nlink; l < (Ia + 1) * A.nlink; ++l) {
        double* t = Ta + A.qp[l] * ld + i * nb;
        const double* cj = c + static_cast<std::size_t>(A.J[l]) * nb;
        const double f = A.sg[l];
        for (std::size_t b = 0; b < nb; ++b) t[b] += f * cj[b];
      }
      const double* ci = c + Ia * nb;
      for (std::size_t Ib = 0; Ib < nb; ++Ib)
        for (std::size_t l = Ib * B.nlink; l < (Ib + 1) * B.nlink; ++l) Tb[B.qp[l] * ld + i * nb + Ib] += B.sg[l] * ci[B.J[l]];
    }
  }
};

}  // namespace

CIRoot rotate_rdms(const CIRoot& root, const Matrix& U) {
  const std::size_t n = root.dm1[0].rows;
  if (U.rows != n || U.cols != n) throw std::invalid_argument("rotate_rdms: U must be n x n (active orbitals)");
  CIRoot r = root;
  auto one = [&](const Matrix& d) { return la::gemm(la::gemm(U, true, d, false), false, U, false); };
  // dm2' = (U x U)^T dm2 (U x U): the pair index tu transforms with the Kronecker product
  Matrix UU(n * n, n * n);
  for (std::size_t t = 0; t < n; ++t)
    for (std::size_t u = 0; u < n; ++u)
      for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b) UU(t * n + u, a * n + b) = U(t, a) * U(u, b);
  auto two = [&](const Matrix& d) { return la::gemm(la::gemm(UU, true, d, false), false, UU, false); };
  for (int s = 0; s < 2; ++s) r.dm1[s] = one(root.dm1[s]);
  r.dm1_total = one(root.dm1_total);
  for (int s = 0; s < 3; ++s) r.dm2[s] = two(root.dm2[s]);
  r.dm2_total = two(root.dm2_total);
  return r;
}

struct CIOperator::Impl {
  int nfc = 0, n = 0, nel = 0, na = 0, nb = 0, multiplicity = 0, max_iter = 300, verbosity = 0, maxs = 0, iterations = 0;
  double e_core = 0, budget = 0, conv = 1e-9;
  std::size_t n2 = 0, N = 0, nbc = 0, mblk = 1;
  Matrix Fc, C, Ca, Dcore;
  std::vector<double> eri, V2, hp, hd;
  std::unique_ptr<Strings> A, B;
  mutable std::vector<double> T, G;  // the E_pq c and G_rs blocks of the sigma build, also the RDM products

  Space space() const { return Space{n, *A, *B}; }
  double g(int p, int q, int r, int s) const { return eri[((static_cast<std::size_t>(p) * n + q) * n + r) * n + s]; }

  // ---- memory: Davidson vectors and S = H V (2 maxs), Ritz vectors, H X, corrections (3 k), the diagonal and c;
  //      n^4 arrays (integrals twice, three RDM products, four RDM2 per root); the T and G blocks of the sigma build get
  //      the rest (at least one alpha string). The MO integral transformation follows its own rule (mo_integrals.hpp). ----
  void plan(int k) {
    const double ndet = binom(n, na) * binom(n, nb), vec = 8.0 * ndet, nbs = binom(n, nb);
    const double block_min = 2.0 * 8.0 * n2 * nbs;  // T and G for one alpha string
    // the string link tables: per link three ints and a sign; the strings themselves
    const double links = (13.0 * na * (n - na + 1) + 8.0) * binom(n, na) + (13.0 * nb * (n - nb + 1) + 8.0) * nbs;
    const double fixed = 8.0 * n2 * n2 * (5.0 + 4.0 * k) + links;
    int ms = static_cast<int>(std::min(ndet, std::max(20.0, 4.0 * k)));
    auto need = [&](int s) { return vec * (2.0 * s + 3.0 * k + 2.0) + block_min + fixed; };
    // at least 2 k + 1: the k + 1 start vectors (the random one included) and a thick restart that keeps one vector
    // more than k; with 2 k and no random vector a missing symmetry gave wrong roots (review of #42)
    while (ms > std::min<double>(ndet, 2 * k + 1) && need(ms) > budget) --ms;
    if (need(ms) > budget)
      throw std::runtime_error("ci: " + std::to_string(static_cast<long long>(ndet)) + " determinants (CAS(" + std::to_string(nel) + "," +
                               std::to_string(n) + ")) need at least " + std::to_string(static_cast<long long>(need(ms) / kMB)) +
                               " MB for the CI vectors, memory_mb is " + std::to_string(static_cast<long long>(budget / kMB)));
    maxs = ms;
    // alpha strings per block: T and G (2 n^2 m nb doubles) in what the vectors leave
    mblk = std::clamp<std::size_t>(static_cast<std::size_t>((budget - need(ms) + block_min) / block_min), 1,
                                   static_cast<std::size_t>(binom(n, na)));
  }
  void allocate() {
    T.assign(n2 * mblk * nbc, 0.0);
    G.assign(n2 * mblk * nbc, 0.0);
  }

  // h' = Fc - 1/2 sum_p (rp|ps) and the diagonal of H
  void set_one_electron(const Matrix& F) {
    Fc = F;
    hp.assign(n2, 0.0);
    for (int r = 0; r < n; ++r)
      for (int s = 0; s < n; ++s) {
        double x = Fc(r, s);
        for (int p = 0; p < n; ++p) x -= 0.5 * g(r, p, p, s);
        hp[r * n + s] = x;
      }
    hd.assign(N, 0.0);
    auto own = [&](const Strings& S, std::size_t i, double& e, std::vector<double>* wj) {
      const std::vector<int> o = S.occ(i);
      e = 0;
      for (int p : o) {
        e += Fc(p, p);
        for (int q : o) e += 0.5 * (g(p, p, q, q) - g(p, q, q, p));
      }
      if (wj) {
        wj->assign(n, 0.0);
        for (int p : o)
          for (int q = 0; q < n; ++q) (*wj)[q] += g(p, p, q, q);
      }
    };
    std::vector<double> eb(nbc);
    std::vector<std::vector<int>> ob(nbc);
    for (std::size_t j = 0; j < nbc; ++j) own(*B, j, eb[j], nullptr), ob[j] = B->occ(j);
    const Space sp = space();
#pragma omp parallel for schedule(dynamic) if (sp.big(A->count))
    for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(A->count); ++ii) {
      double ea;
      std::vector<double> wj;
      own(*A, static_cast<std::size_t>(ii), ea, &wj);
      for (std::size_t j = 0; j < nbc; ++j) {
        double x = ea + eb[j];
        for (int q : ob[j]) x += wj[q];
        hd[static_cast<std::size_t>(ii) * nbc + j] = x;
      }
    }
  }

  // out = (sum_rs h1_rs E_rs + [two] 1/2 sum (rs|pq) E_rs E_pq) c
  void apply(const double* c, double* out, const double* h1, bool two) const {
    Timer ts("ci_sigma");
    const Space sp = space();
    std::fill(out, out + N, 0.0);
    for (std::size_t a0 = 0; a0 < A->count; a0 += mblk) {
      const std::size_t m = std::min(mblk, A->count - a0), ld = m * nbc;
      const double* cb = c + a0 * nbc;
      if (two) {
        sp.apply_E(c, a0, m, T.data(), T.data());
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)n2, (int)ld, (int)n2, 1.0, V2.data(), (int)n2, T.data(),
                    (int)ld, 0.0, G.data(), (int)ld);
        for (std::size_t rs = 0; rs < n2; ++rs)
          for (std::size_t x = 0; x < ld; ++x) G[rs * ld + x] += h1[rs] * cb[x];
      } else {
        for (std::size_t rs = 0; rs < n2; ++rs)
          for (std::size_t x = 0; x < ld; ++x) G[rs * ld + x] = h1[rs] * cb[x];
      }
      // beta: sigma[Ia][Jb] += <Jb|E_pq|Ib> G_pq[Ia][Ib]; rows of this block only
#pragma omp parallel for schedule(dynamic) if (sp.big(m))
      for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(m); ++ii) {
        double* o = out + (a0 + static_cast<std::size_t>(ii)) * nbc;
        for (std::size_t Ib = 0; Ib < nbc; ++Ib)
          for (std::size_t l = Ib * B->nlink; l < (Ib + 1) * B->nlink; ++l) o[B->J[l]] += B->sg[l] * G[B->pq[l] * ld + static_cast<std::size_t>(ii) * nbc + Ib];
      }
      // alpha: sigma[Ja][:] += <Ja|E_pq|Ia> G_pq[Ia][:]; any Ja, so threads own column ranges
      const std::size_t chunk = std::max<std::size_t>(64, (nbc + 63) / 64);
#pragma omp parallel for schedule(dynamic) if (sp.big(m))
      for (std::ptrdiff_t b0 = 0; b0 < static_cast<std::ptrdiff_t>(nbc); b0 += chunk) {
        const std::size_t b1 = std::min(nbc, static_cast<std::size_t>(b0) + chunk);
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t l = (a0 + i) * A->nlink; l < (a0 + i + 1) * A->nlink; ++l) {
            double* o = out + static_cast<std::size_t>(A->J[l]) * nbc;
            const double* gi = G.data() + A->pq[l] * ld + i * nbc;
            const double f = A->sg[l];
            for (std::size_t b = b0; b < b1; ++b) o[b] += f * gi[b];
          }
      }
    }
  }

  // spin-summed <bra|E_tu|ket>
  Matrix transition(const double* bra, const double* ket) const {
    const Space sp = space();
    Matrix d(n, n);
    for (std::size_t a0 = 0; a0 < A->count; a0 += mblk) {
      const std::size_t m = std::min(mblk, A->count - a0), ld = m * nbc;
      sp.apply_E(ket, a0, m, T.data(), T.data());
      for (std::size_t pq = 0; pq < n2; ++pq) d.a[pq] += cblas_ddot((int)ld, bra + a0 * nbc, 1, T.data() + pq * ld, 1);
    }
    return d;
  }

  // <S^2> = Ms^2 + (na + nb) / 2 - sum_pq <E^alpha_pq E^beta_qp> (c normalised)
  double s_squared(const double* c) const {
    const Space sp = space();
    double sab = 0;
    for (std::size_t a0 = 0; a0 < A->count; a0 += mblk) {
      const std::size_t m = std::min(mblk, A->count - a0), ld = m * nbc;
      sp.apply_E(c, a0, m, T.data(), G.data());
      sab += cblas_ddot((int)(n2 * ld), T.data(), 1, G.data(), 1);
    }
    const double ms = 0.5 * (na - nb);
    return ms * ms + 0.5 * (na + nb) - sab;
  }

  // RDMs, <S^2>, AO densities and natural orbitals of the normalised c
  CIRoot state(const double* c, double energy) const {
    Timer tr("ci_rdm");
    const Space sp = space();
    CIRoot root;
    root.energy = energy;
    root.c.assign(c, c + N);
    std::vector<double>& Ta = T;
    std::vector<double>& Tb = G;
    Matrix M[3] = {Matrix(n2, n2), Matrix(n2, n2), Matrix(n2, n2)};  // <E_qp E_rs> per spin pair, at [(q p), (r s)]
    for (int s = 0; s < 2; ++s) root.dm1[s] = Matrix(n, n);
    for (std::size_t a0 = 0; a0 < A->count; a0 += mblk) {
      const std::size_t mm = std::min(mblk, A->count - a0), ld = mm * nbc;
      sp.apply_E(c, a0, mm, Ta.data(), Tb.data());
      const double* cb = c + a0 * nbc;
      for (std::size_t pq = 0; pq < n2; ++pq) {
        root.dm1[0].a[pq] += cblas_ddot((int)ld, cb, 1, Ta.data() + pq * ld, 1);
        root.dm1[1].a[pq] += cblas_ddot((int)ld, cb, 1, Tb.data() + pq * ld, 1);
      }
      const double* P[3][2] = {{Ta.data(), Ta.data()}, {Ta.data(), Tb.data()}, {Tb.data(), Tb.data()}};
      for (int b = 0; b < 3; ++b)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n2, (int)n2, (int)ld, 1.0, P[b][0], (int)ld, P[b][1], (int)ld,
                    1.0, M[b].data(), (int)n2);
    }
    // dm2[p q r s] = <E_pq E_rs> - delta_qr dm1_ps (same spin) = M[(q p), (r s)] - ...
    for (int b = 0; b < 3; ++b) {
      Matrix& d = root.dm2[b];
      d = Matrix(n2, n2);
      for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q)
          for (int r = 0; r < n; ++r)
            for (int s = 0; s < n; ++s) {
              double x = M[b](q * n + p, r * n + s);
              if (b != 1 && q == r) x -= root.dm1[b / 2](p, s);
              d(p * n + q, r * n + s) = x;
            }
    }
    root.dm1_total = root.dm1[0];
    la::axpy(root.dm1_total, 1.0, root.dm1[1]);
    root.dm2_total = root.dm2[0];
    la::axpy(root.dm2_total, 1.0, root.dm2[2]);
    double sab = 0;
    for (std::size_t i = 0; i < n2; ++i)
      for (std::size_t j = 0; j < n2; ++j) root.dm2_total(i, j) += root.dm2[1](i, j) + root.dm2[1](j, i);
    for (int p = 0; p < n; ++p)
      for (int q = 0; q < n; ++q) sab += root.dm2[1](p * n + q, q * n + p);
    const double ms = 0.5 * (na - nb);
    root.s_squared = ms * ms + 0.5 * (na + nb) - sab;
    for (int s = 0; s < 2; ++s) {
      root.D[s] = la::gemm(la::gemm(Ca, false, root.dm1[s], false), false, Ca, true);
      if (nfc > 0) la::axpy(root.D[s], 1.0, Dcore);
    }
    std::vector<double> occ;
    const Matrix Uasc = la::eigh(root.dm1_total, occ);
    root.U = Matrix(n, n);
    for (int t = 0; t < n; ++t)
      for (int j = 0; j < n; ++j) root.U(t, j) = Uasc(t, n - 1 - j);
    const Matrix CaU = la::gemm(Ca, false, root.U, false);
    root.natural_orbitals = C;
    root.occupations.assign(C.cols, 0.0);
    for (int i = 0; i < nfc; ++i) root.occupations[i] = 2;
    for (int j = 0; j < n; ++j) {
      root.occupations[nfc + j] = occ[n - 1 - j];
      for (std::size_t mu = 0; mu < C.rows; ++mu) root.natural_orbitals(mu, nfc + j) = CaU(mu, j);
    }
    return root;
  }

  // ---- block Davidson (Liu): lowest k roots of the active Hamiltonian; the guess vectors start the subspace ----
  void davidson(int k, const std::vector<std::vector<double>>& guess, std::vector<double>& theta, std::vector<double>& X) {
    const int nroots = k;
    std::vector<double> V(static_cast<std::size_t>(maxs) * N), S(static_cast<std::size_t>(maxs) * N);
    std::vector<double> SX(nroots * N), R(nroots * N);
    X.assign(nroots * N, 0.0);
    std::vector<double> Am(static_cast<std::size_t>(maxs) * maxs, 0.0);
    int m = 0, known = 0;  // vectors in V; Am is filled for the first `known`
    auto dot = [&](const double* a, const double* b) { return cblas_ddot((int)N, a, 1, b, 1); };
    // orthonormalise v against V[0 .. m) (two passes); true when it was added
    auto add = [&](double* v) {
      if (m >= maxs) return false;
      double nrm = std::sqrt(dot(v, v));
      if (nrm == 0) return false;
      cblas_dscal((int)N, 1 / nrm, v, 1);
      for (int pass = 0; pass < 2 && m > 0; ++pass) {
        std::vector<double> ov(m);
        cblas_dgemv(CblasRowMajor, CblasNoTrans, m, (int)N, 1.0, V.data(), (int)N, v, 1, 0.0, ov.data(), 1);
        cblas_dgemv(CblasRowMajor, CblasTrans, m, (int)N, -1.0, V.data(), (int)N, ov.data(), 1, 1.0, v, 1);
      }
      nrm = std::sqrt(dot(v, v));
      if (nrm < 1e-8) return false;
      double* dst = V.data() + static_cast<std::size_t>(m) * N;
      for (std::size_t i = 0; i < N; ++i) dst[i] = v[i] / nrm;
      ++m;
      return true;
    };
    {
      std::vector<double> v(N);
      for (std::size_t j = 0; j < guess.size() && j < static_cast<std::size_t>(nroots); ++j) {
        if (guess[j].size() != N) throw std::invalid_argument("ci: a guess vector does not have one element per determinant");
        v = guess[j];
        add(v.data());
      }
      std::vector<std::size_t> order(N);
      for (std::size_t i = 0; i < N; ++i) order[i] = i;
      const std::size_t nunit = N <= static_cast<std::size_t>(maxs) ? N : static_cast<std::size_t>(nroots);
      std::partial_sort(order.begin(), order.begin() + nunit, order.end(),
                        [&](std::size_t a, std::size_t b) { return hd[a] < hd[b] || (hd[a] == hd[b] && a < b); });
      for (std::size_t j = 0; j < nunit; ++j) {
        std::fill(v.begin(), v.end(), 0.0);
        v[order[j]] = 1;
        add(v.data());
      }
      if (nunit < N) {  // N > maxs >= 2 nroots + 1: there is room
        // one deterministic pseudo-random vector: a component in every symmetry, so no low state is missed because
        // the lowest diagonal determinants all belong to other irreducible representations
        u64 st = 0x9E3779B97F4A7C15ull;
        for (std::size_t i = 0; i < N; ++i) {
          st ^= st << 13, st ^= st >> 7, st ^= st << 17;
          v[i] = static_cast<double>(st >> 11) / 9007199254740992.0 - 0.5;
        }
        add(v.data());
      }
    }
    int done = 0;  // vectors of V with S computed
    Matrix Y;
    for (int it = 1;; ++it) {
      for (; done < m; ++done) apply(V.data() + static_cast<std::size_t>(done) * N, S.data() + static_cast<std::size_t>(done) * N, hp.data(), true);
      Matrix Asub(m, m);
      for (int i = 0; i < m; ++i)
        for (int j = i < known ? known : 0; j < m; ++j)
          Am[i * maxs + j] = dot(V.data() + static_cast<std::size_t>(i) * N, S.data() + static_cast<std::size_t>(j) * N);
      known = m;
      for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) Asub(i, j) = 0.5 * (Am[i * maxs + j] + Am[j * maxs + i]);
      Y = la::eigh(Asub, theta);
      // Ritz vectors X = V^T y, H X = S^T y, residuals
      double worst = 0;
      std::vector<double> rn(nroots);
      for (int r = 0; r < nroots; ++r) {
        std::vector<double> y(m);
        for (int i = 0; i < m; ++i) y[i] = Y(i, r);
        cblas_dgemv(CblasRowMajor, CblasTrans, m, (int)N, 1.0, V.data(), (int)N, y.data(), 1, 0.0, X.data() + r * N, 1);
        cblas_dgemv(CblasRowMajor, CblasTrans, m, (int)N, 1.0, S.data(), (int)N, y.data(), 1, 0.0, SX.data() + r * N, 1);
        double* res = R.data() + r * N;
        for (std::size_t i = 0; i < N; ++i) res[i] = SX[r * N + i] - theta[r] * X[r * N + i];
        rn[r] = std::sqrt(dot(res, res));
        worst = std::max(worst, rn[r]);
      }
      if (verbosity >= 2) std::printf("     CI Davidson %3d: subspace %3d, E0 %.12f, max residual %.2e\n", it, m, theta[0] + e_core, worst);
      iterations = it;
      if (worst < conv) break;
      if (it >= max_iter)
        throw std::runtime_error("ci: Davidson not converged in " + std::to_string(max_iter) + " iterations (residual " + std::to_string(worst) + ")");
      int nnew = 0;
      for (int r = 0; r < nroots; ++r) nnew += rn[r] >= conv;
      if (m + nnew > maxs) {
        // thick restart: V, S <- the lowest `keep` Ritz vectors (more than nroots: keeping only those stalled the higher
        // roots in a small space), in place in column blocks
        const int keep = std::min({m, std::max(2 * nroots, maxs / 2), maxs - nroots});
        const std::size_t bw = 4096;
        std::vector<double> tmp(static_cast<std::size_t>(keep) * bw), Yk(static_cast<std::size_t>(m) * keep);
        for (int i = 0; i < m; ++i)
          for (int r = 0; r < keep; ++r) Yk[static_cast<std::size_t>(i) * keep + r] = Y(i, r);
        for (double* M : {V.data(), S.data()})
          for (std::size_t c0 = 0; c0 < N; c0 += bw) {
            const std::size_t w = std::min(bw, N - c0);
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, keep, (int)w, m, 1.0, Yk.data(), keep, M + c0, (int)N, 0.0,
                        tmp.data(), (int)w);
            for (int r = 0; r < keep; ++r) std::copy(tmp.begin() + r * w, tmp.begin() + (r + 1) * w, M + static_cast<std::size_t>(r) * N + c0);
          }
        m = done = keep;
        known = 0;
      }
      const int m0 = m;
      for (int r = 0; r < nroots; ++r) {
        if (rn[r] < conv) continue;
        double* res = R.data() + r * N;
        for (std::size_t i = 0; i < N; ++i) {
          double d = theta[r] - hd[i];
          if (std::abs(d) < 1e-8) d = d < 0 ? -1e-8 : 1e-8;
          res[i] /= d;
        }
        add(res);
      }
      if (m == m0) throw std::runtime_error("ci: Davidson stalled (no new direction) at residual " + std::to_string(worst));
    }
    theta.resize(nroots);
  }
};

CIOperator::CIOperator(SCF& scf, const Result& ref, const CIOptions& opt) : p_(std::make_unique<Impl>()) {
  Impl& I = *p_;
  const Wavefunction& w = ref.wfn;
  const Options& so = scf.options();
  if (!ref.converged) throw std::invalid_argument("ci: the reference SCF did not converge");
  if (w.unrestricted && !w.restricted_open) throw std::invalid_argument("ci: the reference must be restricted (RHF, ROHF, RKS), not unrestricted");
  // the strengths (as SCF::gradient checks them): a term with zero energy can still have polarised the orbitals
  bool perturbed = false;
  if (auto it = ref.components.find("perturbation"); it != ref.components.end() && it->second != 0.0) perturbed = true;
  for (std::size_t i = 0; i < scf.perturbation_count(); ++i) perturbed = perturbed || scf.strength(i) != 0.0;
  if (perturbed) throw std::invalid_argument("ci: the reference has perturbations of non-zero strength; the CI Hamiltonian cannot carry them");
  const int nmo = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > nmo) throw std::invalid_argument("ci: frozen_core outside the orbitals");
  const int n = opt.active_orbitals < 0 ? nmo - nfc : opt.active_orbitals;
  if (n < 1 || nfc + n > nmo) throw std::invalid_argument("ci: the active space (frozen_core + active_orbitals) is outside the " + std::to_string(nmo) + " orbitals");
  if (n > 63) throw std::invalid_argument("ci: more than 63 active orbitals");
  const int nel = opt.active_electrons < 0 ? w.nalpha + w.nbeta - 2 * nfc : opt.active_electrons;
  const int spin = opt.spin == -1 ? w.nalpha - w.nbeta : opt.spin;
  if (spin < 0 || nel < 0 || (nel + spin) % 2 != 0)
    throw std::invalid_argument("ci: " + std::to_string(nel) + " active electrons and spin " + std::to_string(spin) + " (na - nb) do not give integer na, nb >= 0");
  const int na = (nel + spin) / 2, nb = (nel - spin) / 2;
  if (nb < 0 || na > n) throw std::invalid_argument("ci: " + std::to_string(na) + " alpha electrons do not fit " + std::to_string(n) + " active orbitals");
  // the core holds doubly occupied orbitals of the reference and the CI the molecule's own electrons (as in pyscf)
  if (2 * nfc + nel != w.nalpha + w.nbeta || nfc > std::min(w.nalpha, w.nbeta))
    throw std::invalid_argument("ci: 2 x " + std::to_string(nfc) + " core + " + std::to_string(nel) + " active electrons are not the " +
                                std::to_string(w.nalpha + w.nbeta) + " electrons of the reference, or the core reaches into its open shells");
  if (opt.multiplicity < 0 || (opt.multiplicity > 0 && (opt.multiplicity - 1 < spin || (opt.multiplicity - 1 - spin) % 2 != 0)))
    throw std::invalid_argument("ci: multiplicity " + std::to_string(opt.multiplicity) + " has no states at spin " + std::to_string(spin) + " (na - nb)");
  const double ndet_d = binom(n, na) * binom(n, nb);
  if (ndet_d > static_cast<double>(std::numeric_limits<int>::max()))  // the BLAS calls take the vector length as int
    throw std::runtime_error("ci: " + std::to_string(static_cast<long long>(ndet_d)) + " determinants: more than 2^31 - 1 per CI vector");
  if (opt.nroots < 1 || opt.nroots > ndet_d) throw std::invalid_argument("ci: nroots must be between 1 and the number of determinants");
  I.nfc = nfc, I.n = n, I.nel = nel, I.na = na, I.nb = nb, I.multiplicity = opt.multiplicity;
  I.conv = opt.conv_residual, I.max_iter = opt.max_iter, I.verbosity = so.verbosity;
  I.n2 = static_cast<std::size_t>(n) * n;
  I.budget = so.memory_mb * kMB;
  I.plan(opt.nroots);

  // ---- integrals: active (tu|vw), core Fock Fc and core energy from (xx|cc) and (xc|cx), x = core + active ----
  const Matrix& C = w.C[0];
  auto cols = [&](int c0, int nc) {
    Matrix M(C.rows, nc);
    for (std::size_t r = 0; r < C.rows; ++r)
      for (int c = 0; c < nc; ++c) M(r, c) = C(r, c0 + c);
    return M;
  };
  const int nx = nfc + n;
  const Matrix Cc = cols(0, nfc), Cx = cols(0, nx);
  I.C = C, I.Ca = cols(nfc, n);
  Matrix Fc(n, n);
  {
    const double blocks = 8.0 * (static_cast<double>(I.n2) * I.n2 + 2.0 * nx * nx * nfc * nfc);
    MOSource src(scf.basis(), so, blocks);
    I.eri = src(I.Ca, I.Ca, I.Ca, I.Ca);
    const Matrix hx = la::gemm(la::gemm(Cx, true, scf.core_hamiltonian(), false), false, Cx, false);
    Matrix Fx = hx;
    if (nfc > 0) {
      const std::vector<double> Jb = src(Cx, Cx, Cc, Cc), Kb = src(Cx, Cc, Cc, Cx);
      for (int p = 0; p < nx; ++p)
        for (int q = 0; q < nx; ++q)
          for (int c = 0; c < nfc; ++c)
            Fx(p, q) += 2 * Jb[((static_cast<std::size_t>(p) * nx + q) * nfc + c) * nfc + c] -
                        Kb[((static_cast<std::size_t>(p) * nfc + c) * nfc + c) * nx + q];
    }
    I.e_core = scf.molecule().nuclear_repulsion();
    for (int c = 0; c < nfc; ++c) I.e_core += hx(c, c) + Fx(c, c);
    for (int t = 0; t < n; ++t)
      for (int u = 0; u < n; ++u) Fc(t, u) = 0.5 * (Fx(nfc + t, nfc + u) + Fx(nfc + u, nfc + t));
  }
  I.Dcore = Matrix(C.rows, C.rows);
  if (nfc > 0) I.Dcore = la::gemm(Cc, false, Cc, true);
  I.A = std::make_unique<Strings>(n, na);
  I.B = std::make_unique<Strings>(n, nb);
  I.N = I.A->count * I.B->count, I.nbc = I.B->count;
  I.V2.resize(I.n2 * I.n2);
  for (std::size_t i = 0; i < I.n2 * I.n2; ++i) I.V2[i] = 0.5 * I.eri[i];
  I.set_one_electron(Fc);
  I.allocate();
  if (so.verbosity >= 1)
    std::printf("     CI: CAS(%d,%d), %d core, %d alpha x %d beta electrons, %zu determinants, %d roots; Davidson space %d, "
                "sigma in blocks of %zu of %zu alpha strings\n", nel, n, nfc, na, nb, I.N, opt.nroots, I.maxs, I.mblk, I.A->count);
}

CIOperator::~CIOperator() = default;
CIOperator::CIOperator(CIOperator&&) noexcept = default;
CIOperator& CIOperator::operator=(CIOperator&&) noexcept = default;

int CIOperator::frozen_core() const { return p_->nfc; }
int CIOperator::active_orbitals() const { return p_->n; }
int CIOperator::active_electrons() const { return p_->nel; }
int CIOperator::nalpha() const { return p_->na; }
int CIOperator::nbeta() const { return p_->nb; }
std::size_t CIOperator::determinants() const { return p_->N; }
double CIOperator::e_core() const { return p_->e_core; }
const Matrix& CIOperator::Fc() const { return p_->Fc; }
const std::vector<double>& CIOperator::eri() const { return p_->eri; }
const std::vector<std::uint64_t>& CIOperator::alpha_strings() const { return p_->A->s; }
const std::vector<std::uint64_t>& CIOperator::beta_strings() const { return p_->B->s; }
int CIOperator::iterations() const { return p_->iterations; }
int CIOperator::davidson_space() const { return p_->maxs; }

void CIOperator::set_Fc(const Matrix& Fc) {
  if (Fc.rows != static_cast<std::size_t>(p_->n) || Fc.cols != Fc.rows) throw std::invalid_argument("CIOperator::set_Fc: Fc must be n x n (active orbitals)");
  p_->set_one_electron(Fc);
}

namespace {
void check_vector(const std::vector<double>& c, std::size_t N, const char* what) {
  if (c.size() != N) throw std::invalid_argument(std::string("CIOperator::") + what + ": the vector does not have one element per determinant");
}
}  // namespace

std::vector<double> CIOperator::sigma(const std::vector<double>& c, const Matrix* dh) const {
  const Impl& I = *p_;
  check_vector(c, I.N, "sigma");
  std::vector<double> h = I.hp, out(I.N);
  if (dh) {
    if (dh->rows != static_cast<std::size_t>(I.n) || dh->cols != dh->rows) throw std::invalid_argument("CIOperator::sigma: dh must be n x n (active orbitals)");
    for (std::size_t i = 0; i < I.n2; ++i) h[i] += dh->a[i];
  }
  I.apply(c.data(), out.data(), h.data(), true);
  return out;
}

std::vector<double> CIOperator::one_electron(const Matrix& dh, const std::vector<double>& c) const {
  const Impl& I = *p_;
  check_vector(c, I.N, "one_electron");
  if (dh.rows != static_cast<std::size_t>(I.n) || dh.cols != dh.rows) throw std::invalid_argument("CIOperator::one_electron: dh must be n x n (active orbitals)");
  std::vector<double> out(I.N);
  I.apply(c.data(), out.data(), dh.data(), false);
  return out;
}

double CIOperator::energy(const std::vector<double>& c) const {
  const std::vector<double> s = sigma(c);
  const int N = static_cast<int>(p_->N);
  return cblas_ddot(N, c.data(), 1, s.data(), 1) / cblas_ddot(N, c.data(), 1, c.data(), 1) + p_->e_core;
}

Matrix CIOperator::transition_dm1(const std::vector<double>& bra, const std::vector<double>& ket) const {
  check_vector(bra, p_->N, "transition_dm1");
  check_vector(ket, p_->N, "transition_dm1");
  return p_->transition(bra.data(), ket.data());
}

double CIOperator::s_squared(const std::vector<double>& c) const {
  check_vector(c, p_->N, "s_squared");
  const double nrm = cblas_ddot(static_cast<int>(p_->N), c.data(), 1, c.data(), 1);
  if (!(nrm > 0)) throw std::invalid_argument("CIOperator::s_squared: zero vector");
  std::vector<double> x = c;
  for (double& v : x) v /= std::sqrt(nrm);
  return p_->s_squared(x.data());
}

CIRoot CIOperator::state(const std::vector<double>& c) const {
  check_vector(c, p_->N, "state");
  const double nrm = cblas_ddot(static_cast<int>(p_->N), c.data(), 1, c.data(), 1);
  if (!(nrm > 0)) throw std::invalid_argument("CIOperator::state: zero vector");
  std::vector<double> x = c;
  for (double& v : x) v /= std::sqrt(nrm);
  return p_->state(x.data(), energy(x));
}

std::vector<CIRoot> CIOperator::solve(int nroots, const std::vector<std::vector<double>>& guess) {
  Impl& I = *p_;
  if (nroots < 1 || static_cast<std::size_t>(nroots) > I.N) throw std::invalid_argument("ci: nroots must be between 1 and the number of determinants");
  const double S = 0.5 * (I.multiplicity - 1), s2 = S * (S + 1);
  std::vector<std::vector<double>> start = guess;
  for (int k = nroots;;) {
    const std::size_t mb = I.mblk;
    I.plan(k);
    if (I.mblk != mb) I.allocate();
    std::vector<double> theta, X;
    I.davidson(k, start, theta, X);
    std::vector<int> keep;
    for (int r = 0; r < k; ++r)
      if (I.multiplicity == 0 || std::abs(I.s_squared(X.data() + r * I.N) - s2) < 1e-3) keep.push_back(r);
    if (static_cast<int>(keep.size()) >= nroots) {
      std::vector<CIRoot> roots;
      for (int j = 0; j < nroots; ++j) roots.push_back(I.state(X.data() + keep[j] * I.N, theta[keep[j]] + I.e_core));
      return roots;
    }
    if (static_cast<std::size_t>(k) == I.N)
      throw std::runtime_error("ci: only " + std::to_string(keep.size()) + " states of multiplicity " + std::to_string(I.multiplicity) +
                               " among all " + std::to_string(I.N) + " determinants, " + std::to_string(nroots) + " asked for");
    // roots of other spin below: twice as many, from the vectors found so far
    start.clear();
    for (int r = 0; r < k; ++r) start.emplace_back(X.begin() + r * I.N, X.begin() + (r + 1) * I.N);
    k = static_cast<int>(std::min<std::size_t>(2 * static_cast<std::size_t>(k), I.N));
  }
}

CIResult ci(SCF& scf, const Result& ref, const CIOptions& opt) {
  Timer tm("ci");
  CIOperator op(scf, ref, opt);
  CIResult res;
  res.e_ref = ref.energy;
  res.e_core = op.e_core();
  res.frozen_core = op.frozen_core(), res.active_orbitals = op.active_orbitals(), res.active_electrons = op.active_electrons();
  res.nalpha = op.nalpha(), res.nbeta = op.nbeta();
  res.determinants = op.determinants();
  res.Fc = op.Fc();
  res.eri = op.eri();
  res.alpha_strings = op.alpha_strings();
  res.beta_strings = op.beta_strings();
  res.roots = op.solve(opt.nroots);
  res.iterations = op.iterations();
  res.davidson_space = op.davidson_space();
  if (scf.options().verbosity >= 1)
    for (std::size_t k = 0; k < res.roots.size(); ++k)
      std::printf("     CI root %zu: E = %.10f  <S^2> = %.6f\n", k, res.roots[k].energy, res.roots[k].s_squared);
  return res;
}

}  // namespace dusk
