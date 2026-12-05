// MP2 energy, unrelaxed and relaxed density, spin-unrestricted (alpha/beta blocks, RHF = equal spins).
//
// Orbitals: 0..nfc-1 frozen core, nfc..no-1 active occupied (i, j, k), no..n-1 virtual (a, b, c); s is the spin, o the other.
// Amplitudes (spin-orbital t_ij^ab = <ij||ab> / (e_i + e_j - e_a - e_b)):
//   tSS[s][i j a b]  same spin, antisymmetrised;   tos(s, i, j, a, b)  i, a of spin s, j, b of the other: (ia|jb) / D.
// Relaxed density: the Hylleraas functional J = sum (ia|jb) t_ij^ab + sum_pq P_pq f_pq is stationary in t, so for a
// one-electron perturbation h' only its orbital dependence is needed. dJ/dh' = P.h' + g.kappa (kappa = orbital rotations).
// HF stationarity gives A kappa = -h' (A = orbital Hessian), hence kappa = -A^-1 h' and dJ/dh' = (P - z/2 at ov).h' with
// A z = g. With a frozen core the active-core rotations are fixed by f_ic = 0 and add a term s_ic to P and to g.
#include "dusk/mp2.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "dft/xc.hpp"
#include "dusk/d4.hpp"
#include "dusk/df_corr.hpp"
#include "integrals/jk.hpp"
#include "post/mo_integrals.hpp"
#include "post/rohf_semicanonical.hpp"

namespace dusk {
namespace {

using Vec = std::vector<double>;

struct Spin {
  int no = 0, nact = 0, nv = 0;
  const std::vector<double>* eps = nullptr;
  const Matrix* C = nullptr;
};

}  // namespace

MP2Result mp2(SCF& scf, const Result& hf, const MP2Options& opt) {
  const Wavefunction& w = hf.wfn;
  // a double hybrid's SCF part is a reference for the energy (its KS orbitals and eigenvalues, no singles term)
  const bool dh = scf.options().method != "hf" && dft::is_double_hybrid_method(scf.options().method);
  if (scf.options().method != "hf" && !dh)
    throw std::invalid_argument("mp2: the reference must be Hartree-Fock (or a double hybrid, energy only)");
  // shortcut: no relaxed density of a double hybrid (its Z-vector needs the XC kernel and the DFT orbital Hessian),
  // add it with double-hybrid gradients
  if (dh && opt.relaxed) throw std::invalid_argument("mp2: no relaxed density on a double-hybrid reference (set relaxed = false)");
  if (!opt.density && opt.relaxed) throw std::invalid_argument("mp2: density = false (energies only) needs relaxed = false");
  if (!dh && scf.options().jk == JKMethod::RI) throw std::invalid_argument("mp2: the reference must use exact integrals, not RI");
  if (dh && w.restricted_open) throw std::invalid_argument("mp2: a double hybrid on a restricted open-shell reference is not supported");
  if (!hf.converged) throw std::invalid_argument("mp2: the SCF did not converge");
  const int n = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("mp2: bad number of frozen core orbitals");
  if (w.restricted_open) {  // semicanonical ROHF-MP2 (post/rohf_semicanonical.hpp): UMP2 doubles + singles
    if (opt.relaxed) throw std::invalid_argument("mp2: an ROHF reference gives the energy only: set MP2Options::relaxed = false");
    double e_singles = 0;
    MP2Options o = opt;
    o.density = false;  // energy only: a doubles-only density would lack the singles terms
    MP2Result r = mp2(scf, rohf_semicanonical(hf, nfc, e_singles, "mp2"), o);
    r.e_singles = e_singles;
    r.e_corr += e_singles;
    r.e_total += e_singles;
    return r;
  }

  Spin sp[2];
  for (int s = 0; s < 2; ++s) {
    const int k = w.unrestricted ? s : 0;
    sp[s].no = s == 0 ? w.nalpha : w.nbeta;
    sp[s].nact = sp[s].no - nfc;
    sp[s].nv = n - sp[s].no;
    sp[s].eps = &w.eps[k];
    sp[s].C = &w.C[k];
  }
  auto eps = [&](int s, int p) { return (*sp[s].eps)[p]; };

  // ---- MO integral blocks K[s][o] = (p q | j b): p, q any orbital of spin s, j active occupied and b virtual of spin o;
  //      n^2 o v doubles each (one block for RHF, four for UHF), in memory or on disk (MOBlock) within memory_mb ----
  std::array<std::size_t, 2> nss{};
  for (int s = 0; s < 2; ++s) nss[s] = static_cast<std::size_t>(sp[s].nact) * sp[s].nact * sp[s].nv * sp[s].nv;
  const std::size_t nos = static_cast<std::size_t>(sp[0].nact) * sp[1].nact * sp[0].nv * sp[1].nv;
  const int nblk = w.unrestricted ? 4 : 1;
  // what MP2 holds besides the blocks: amplitudes, a few n^2 matrices and for the relaxed density one reordered copy of
  // the largest amplitude block (Lagrangian); the rest is shared by the blocks and one read buffer
  const double reordered = opt.relaxed ? double(std::max({nss[0], nss[1], nos})) : 0.0;
  const double share = std::max(0.0, scf.options().memory_mb * 1048576.0 -
                                         8.0 * ((opt.density ? nss[0] + nss[1] + nos : 0) + reordered + 16.0 * n * n)) / (nblk + 1);
  auto cols = [](const Matrix& C, int c0, int nc) {
    Matrix M(C.rows, nc);
    for (std::size_t r = 0; r < C.rows; ++r)
      for (int c = 0; c < nc; ++c) M(r, c) = C(r, c0 + c);
    return M;
  };
  std::vector<MOBlock> store;
  store.reserve(nblk);  // no reallocation: K points into it
  MOBlock* K[2][2];
  for (int s = 0; s < 2; ++s)
    for (int o = 0; o < 2; ++o) {
      if (!w.unrestricted && !store.empty()) {
        K[s][o] = &store[0];
        continue;
      }
      store.emplace_back(scf.basis(), scf.options(), share, *sp[s].C, *sp[s].C, cols(*sp[o].C, nfc, sp[o].nact),
                         cols(*sp[o].C, sp[o].no, sp[o].nv));
      K[s][o] = &store.back();
    }
  // element (p q | j b) of block K[.][o] within the row of p
  auto el = [&](int o, int q, int j, int b) { return (static_cast<std::size_t>(q) * sp[o].nact + j) * sp[o].nv + b; };
  // f(first p, count, rows) for rows p0 .. p0 + np - 1 of a block, read in batches that fit the share
  auto batches = [&](MOBlock& B, int p0, int np, auto&& f) {
    const int nb = static_cast<int>(B.batch(share));
    for (int b0 = 0; b0 < np; b0 += nb) {
      const int m = std::min(nb, np - b0);
      f(p0 + b0, m, B.rows_at(static_cast<std::size_t>(p0 + b0), static_cast<std::size_t>(m)));
    }
  };
  // f(p, row of p), row by row
  auto rows = [&](MOBlock& B, int p0, int np, auto&& f) {
    batches(B, p0, np, [&](int q0, int m, const double* R) {
      for (int r = 0; r < m; ++r) f(q0 + r, R + static_cast<std::size_t>(r) * B.row_size());
    });
  };

  std::optional<Timer> tm(std::in_place, "mp2_amplitudes");  // the stages of mp2(), for bench/bench_post.cpp
  // ---- amplitudes and energy: 1/4 sum <ij||ab> t (same spin), sum (ia|jb) t (opposite spin) ----
  // shortcut: all amplitudes stored (o^2 v^2 per spin pair), upgrade with batching for larger systems
  double e_ss = 0, e_os = 0;
  std::array<Vec, 2> tSS;
  for (int s = 0; s < 2; ++s) {
    const Spin& S = sp[s];
    if (s == 1 && !w.unrestricted) {  // RHF: the beta amplitudes and energy equal the alpha ones (x + x = 2 x exactly)
      tSS[1] = tSS[0];
      e_ss *= 2;
      break;
    }
    if (opt.density) tSS[s].assign(nss[s], 0.0);
    rows(*K[s][s], nfc, S.nact, [&](int pi, const double* row) {
      std::size_t idx = static_cast<std::size_t>(pi - nfc) * S.nact * S.nv * S.nv;
      for (int j = 0; j < S.nact; ++j)
        for (int a = 0; a < S.nv; ++a)
          for (int b = 0; b < S.nv; ++b, ++idx) {
            const int pj = nfc + j, pa = S.no + a, pb = S.no + b;
            const double d = eps(s, pi) + eps(s, pj) - eps(s, pa) - eps(s, pb);
            const double g = row[el(s, pa, j, b)] - row[el(s, pb, j, a)];  // (ia|jb) - (ib|ja)
            const double t = g / d;
            if (opt.density) tSS[s][idx] = t;
            e_ss += 0.25 * g * t;
          }
    });
  }
  Vec tOS(opt.density ? nos : 0, 0.0);
  rows(*K[0][1], nfc, sp[0].nact, [&](int pi, const double* row) {
    std::size_t idx = static_cast<std::size_t>(pi - nfc) * sp[1].nact * sp[0].nv * sp[1].nv;
    for (int j = 0; j < sp[1].nact; ++j)
      for (int a = 0; a < sp[0].nv; ++a)
        for (int b = 0; b < sp[1].nv; ++b, ++idx) {
          const int pj = nfc + j, pa = sp[0].no + a, pb = sp[1].no + b;
          const double d = eps(0, pi) + eps(1, pj) - eps(0, pa) - eps(1, pb);
          const double g = row[el(1, pa, j, b)];
          const double t = g / d;
          if (opt.density) tOS[idx] = t;
          e_os += g * t;
        }
  });
  auto tss = [&](int s, int i, int j, int a, int b) {
    return tSS[s][((static_cast<std::size_t>(i) * sp[s].nact + j) * sp[s].nv + a) * sp[s].nv + b];
  };
  auto tos = [&](int s, int i, int j, int a, int b) {  // i, a of spin s; j, b of the other spin
    const std::size_t x = s == 0 ? i : j, y = s == 0 ? j : i, u = s == 0 ? a : b, v = s == 0 ? b : a;
    return tOS[((x * sp[1].nact + y) * sp[0].nv + u) * sp[1].nv + v];
  };

  MP2Result res;
  res.e_hf = hf.energy;
  res.e_same_spin = e_ss;
  res.e_opposite_spin = e_os;
  res.e_corr = res.e_same_spin + res.e_opposite_spin;
  res.e_total = res.e_hf + res.e_corr;
  if (!opt.density) return res;

  tm.emplace("mp2_density");
  // ---- unrelaxed correlation density in the MO basis (n x n per spin) ----
  // P_ij = -sum t_ikab t_jkab and P_ab = sum t_ijac t_ijbc as dgemm over contiguous slices of the stored amplitudes
  std::array<Vec, 2> P;
  for (int s = 0; s < 2; ++s) {
    if (s == 1 && !w.unrestricted) {  // RHF: both spins alike
      P[1] = P[0];
      break;
    }
    const Spin& S = sp[s];
    const int ni = S.nact, va = S.nv;
    P[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    Matrix Poo(ni, ni), Pvv(va, va);
    auto gemm = [](bool ta, bool tb, int m, int nn, int k, double alpha, const double* A, int lda, const double* B, int ldb, Matrix& C) {
      cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, m, nn, k, alpha, A, lda, B, ldb, 1.0,
                  C.a.data(), static_cast<int>(C.cols));
    };
    const double* ts = tSS[s].data();  // [i][k][a][b]
    const int kab = ni * va * va;
    if (kab > 0) gemm(false, true, ni, ni, kab, 0.5, ts, kab, ts, kab, Poo);
    for (int ij = 0; ij < ni * ni; ++ij)
      gemm(false, true, va, va, va, 0.5, ts + static_cast<std::size_t>(ij) * va * va, va, ts + static_cast<std::size_t>(ij) * va * va, va, Pvv);
    const double* to = tOS.data();  // [i alpha][j beta][a alpha][b beta]
    const int n0 = sp[0].nact, n1 = sp[1].nact, v0 = sp[0].nv, v1 = sp[1].nv;
    if (s == 0) {
      const int row = n1 * v0 * v1;
      if (row > 0) gemm(false, true, n0, n0, row, 1.0, to, row, to, row, Poo);
      for (int ij = 0; ij < n0 * n1; ++ij)
        gemm(false, true, v0, v0, v1, 1.0, to + static_cast<std::size_t>(ij) * v0 * v1, v1, to + static_cast<std::size_t>(ij) * v0 * v1, v1, Pvv);
    } else {
      const int row = v0 * v1;
      for (int k = 0; k < n0; ++k)
        gemm(false, true, n1, n1, row, 1.0, to + static_cast<std::size_t>(k) * n1 * row, row, to + static_cast<std::size_t>(k) * n1 * row,
             row, Poo);
      for (int ij = 0; ij < n0 * n1; ++ij)
        gemm(true, false, v1, v1, v0, 1.0, to + static_cast<std::size_t>(ij) * v0 * v1, v1, to + static_cast<std::size_t>(ij) * v0 * v1, v1, Pvv);
    }
    for (int i = 0; i < ni; ++i)
      for (int j = 0; j < ni; ++j) P[s][static_cast<std::size_t>(nfc + i) * n + nfc + j] = -Poo(i, j);
    for (int a = 0; a < va; ++a)
      for (int b = 0; b < va; ++b) P[s][static_cast<std::size_t>(S.no + a) * n + S.no + b] = Pvv(a, b);
  }

  // MO density (HF occupations + X) to an AO spin density
  auto to_ao = [&](int s, const Vec& X) {
    Matrix M(n, n);
    for (int p = 0; p < n; ++p)
      for (int q = 0; q < n; ++q) M(p, q) = X[static_cast<std::size_t>(p) * n + q] + (p == q && p < sp[s].no ? 1.0 : 0.0);
    return la::gemm(la::gemm(*sp[s].C, false, M, false), false, *sp[s].C, true);
  };
  for (int s = 0; s < 2; ++s) res.D_unrelaxed[s] = to_ao(s, P[s]);
  if (!opt.relaxed) return res;

  tm.emplace("mp2_lagrangian");
  // ---- Lagrangian L[s][q][p]: derivative of sum (ia|jb) t with respect to orbital p (active occupied or virtual),
  //      projected on orbital q (any) ----
  std::array<Vec, 2> L;
  for (int s = 0; s < 2; ++s) {
    const Spin& S = sp[s];
    if (s == 1 && !w.unrestricted) {  // RHF: both spins alike
      L[1] = L[0];
      break;
    }
    L[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    // same-spin then opposite-spin block, one pass each; RHF: one block, so one pass with both amplitudes (on disk the
    // block is read once instead of twice)
    const bool fused = !w.unrestricted;
    for (const int o : {s, 1 - s}) {
      if (fused && o != s) break;
      const Spin& O = sp[o];
      const bool same = o == s;
      auto t = [&](int i, int j, int a, int b) {
        return fused ? tss(s, i, j, a, b) + tos(s, i, j, a, b) : same ? tss(s, i, j, a, b) : tos(s, i, j, a, b);
      };
      // L[q][i] = 2 sum (q a|j b) t_ij^ab and L[q][a] = 2 sum (q i|j b) t_ij^ab ((i q|j b) = (q i|j b)): the amplitudes
      // reordered once to [i][a j b] (one copy, counted in `share`), then per batch of rows q one dgemm with the virtual
      // part of the rows and one per i with the occupied part
      const std::size_t jb = static_cast<std::size_t>(O.nact) * O.nv, ajb = S.nv * jb;
      Vec Ti(S.nact * ajb);
      for (int i = 0; i < S.nact; ++i)
        for (int j = 0; j < O.nact; ++j)
          for (int a = 0; a < S.nv; ++a)
            for (int b = 0; b < O.nv; ++b) Ti[((static_cast<std::size_t>(i) * S.nv + a) * O.nact + j) * O.nv + b] = t(i, j, a, b);
      if (ajb == 0 || S.nact == 0) continue;
      batches(*K[s][o], 0, n, [&](int q0, int m, const double* R) {
        const int ld = static_cast<int>(K[s][o]->row_size());
        Matrix Li(m, S.nact), La(m, S.nv);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, m, S.nact, static_cast<int>(ajb), 2.0, R + el(o, S.no, 0, 0), ld, Ti.data(),
                    static_cast<int>(ajb), 0.0, Li.a.data(), S.nact);
        for (int i = 0; i < S.nact; ++i)  // La += 2 R[:, i, jb] Ti[i][a][jb]^T
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, m, S.nv, static_cast<int>(jb), 2.0, R + el(o, nfc + i, 0, 0), ld,
                      Ti.data() + i * ajb, static_cast<int>(jb), i ? 1.0 : 0.0, La.a.data(), S.nv);
        for (int r = 0; r < m; ++r) {
          double* Lq = &L[s][static_cast<std::size_t>(q0 + r) * n];
          for (int i = 0; i < S.nact; ++i) Lq[nfc + i] += Li(r, i);
          for (int a = 0; a < S.nv; ++a) Lq[S.no + a] += La(r, a);
        }
      });
    }
  }
  store.clear();  // the integrals are not needed any more

  // ---- frozen core: active-core rotations are fixed by f_ic = 0; s_ic enters P (symmetric) and g ----
  std::array<Vec, 2> Pp = P;  // P': P plus the active-core block
  for (int s = 0; s < 2; ++s)
    for (int c = 0; c < nfc; ++c)
      for (int i = nfc; i < sp[s].no; ++i) {
        const double wic = -L[s][static_cast<std::size_t>(c) * n + i];
        const double sic = wic / (eps(s, c) - eps(s, i));
        Pp[s][static_cast<std::size_t>(i) * n + c] = sic / 2;
        Pp[s][static_cast<std::size_t>(c) * n + i] = sic / 2;
      }

  // G^s_ai[X] = sum_s' (ai|rs)_{ss'} X^s'_rs - (ar|is)_ss X^s_rs for symmetric MO matrices X (ov elements used), from AO
  // J/K builds: with D^s = C_s X^s C_s^T, G^s = C_s^T (J[D^0] + J[D^1] - K[D^s]) C_s. The builder is an exact one for the
  // SCF's options (Options::jk, memory_mb, spill), so its memory follows the same limit as the SCF's.
  const std::unique_ptr<JKBuilder> jk = make_jk(scf.basis(), nullptr, scf.options());
  // The builders screen by |D| times integral bounds against an absolute threshold: a trial vector of the late CG
  // iterations (elements far below 1) would lose most of its contributions and A would no longer be exact. J and K are
  // linear, so X is scaled to max |X| = 1 for the build and the result scaled back: the screening becomes relative.
  auto Gov = [&](const std::array<Vec, 2>& X, std::array<Vec, 2>& out) {
    double xmax = 0;
    for (int s = 0; s < 2; ++s)
      for (double x : X[s]) xmax = std::max(xmax, std::abs(x));
    if (xmax == 0) {
      for (int s = 0; s < 2; ++s) out[s].assign(static_cast<std::size_t>(n) * n, 0.0);
      return;
    }
    std::vector<Matrix> D(2), J, Kx;
    for (int s = 0; s < 2; ++s) {
      Matrix Xs(n, n);
      Xs.a = X[s];
      for (double& x : Xs.a) x /= xmax;
      D[s] = la::gemm(la::gemm(*sp[s].C, false, Xs, false), false, *sp[s].C, true);
    }
    jk->build(D, &J, &Kx);
    for (int s = 0; s < 2; ++s) {
      Matrix F = J[0];
      la::axpy(F, 1.0, J[1]);
      la::axpy(F, -1.0, Kx[s]);
      out[s] = la::gemm(la::gemm(*sp[s].C, true, F, false), false, *sp[s].C, false).a;
      for (double& x : out[s]) x *= xmax;
    }
  };

  tm.emplace("mp2_zvector");
  // ---- Z-vector: unknowns z^s_ai (all occupied i incl. core), A z = g ----
  std::array<std::size_t, 2> off{0, static_cast<std::size_t>(sp[0].nv) * sp[0].no};
  const std::size_t N = off[1] + static_cast<std::size_t>(sp[1].nv) * sp[1].no;
  auto at = [&](int s, int a, int i) { return off[s] + static_cast<std::size_t>(a) * sp[s].no + i; };
  Vec g(N), diag(N);
  {
    std::array<Vec, 2> GP;
    Gov(Pp, GP);
    for (int s = 0; s < 2; ++s)
      for (int a = 0; a < sp[s].nv; ++a)
        for (int i = 0; i < sp[s].no; ++i) {
          const int pa = sp[s].no + a;
          g[at(s, a, i)] = L[s][static_cast<std::size_t>(pa) * n + i] - L[s][static_cast<std::size_t>(i) * n + pa] +
                           2 * GP[s][static_cast<std::size_t>(pa) * n + i];
          diag[at(s, a, i)] = eps(s, pa) - eps(s, i);
        }
  }
  auto apply_A = [&](const Vec& k) {
    std::array<Vec, 2> X, GX;
    for (int s = 0; s < 2; ++s) {
      X[s].assign(static_cast<std::size_t>(n) * n, 0.0);
      for (int a = 0; a < sp[s].nv; ++a)
        for (int i = 0; i < sp[s].no; ++i) {
          const int pa = sp[s].no + a;
          X[s][static_cast<std::size_t>(pa) * n + i] = X[s][static_cast<std::size_t>(i) * n + pa] = k[at(s, a, i)];
        }
    }
    Gov(X, GX);
    Vec y(N);
    for (int s = 0; s < 2; ++s)
      for (int a = 0; a < sp[s].nv; ++a)
        for (int i = 0; i < sp[s].no; ++i)
          y[at(s, a, i)] = diag[at(s, a, i)] * k[at(s, a, i)] + GX[s][static_cast<std::size_t>(sp[s].no + a) * n + i];
    return y;
  };
  auto dot = [&](const Vec& x, const Vec& y) {
    double d = 0;
    for (std::size_t m = 0; m < N; ++m) d += x[m] * y[m];
    return d;
  };
  // preconditioned conjugate gradients (A is symmetric positive definite for a stable HF solution)
  Vec z(N, 0.0), r = g, pr(N), dir(N);
  for (std::size_t m = 0; m < N; ++m) pr[m] = r[m] / diag[m];
  dir = pr;
  double rz = dot(r, pr);
  const double gnorm = std::sqrt(dot(g, g));
  bool ok = gnorm == 0.0;
  for (int it = 0; it < 200 && !ok; ++it) {
    const Vec Ad = apply_A(dir);
    const double alpha = rz / dot(dir, Ad);
    for (std::size_t m = 0; m < N; ++m) {
      z[m] += alpha * dir[m];
      r[m] -= alpha * Ad[m];
    }
    if (std::sqrt(dot(r, r)) < 1e-11 * std::max(gnorm, 1e-3)) {
      ok = true;
      break;
    }
    for (std::size_t m = 0; m < N; ++m) pr[m] = r[m] / diag[m];
    const double rz_new = dot(r, pr);
    for (std::size_t m = 0; m < N; ++m) dir[m] = pr[m] + rz_new / rz * dir[m];
    rz = rz_new;
  }
  if (!ok) throw std::runtime_error("mp2: the Z-vector (CPHF) equations did not converge");

  for (int s = 0; s < 2; ++s) {
    Vec X = Pp[s];
    for (int a = 0; a < sp[s].nv; ++a)
      for (int i = 0; i < sp[s].no; ++i) {
        const int pa = sp[s].no + a;
        X[static_cast<std::size_t>(pa) * n + i] -= z[at(s, a, i)] / 2;
        X[static_cast<std::size_t>(i) * n + pa] -= z[at(s, a, i)] / 2;
      }
    res.D_relaxed[s] = to_ao(s, X);
  }
  return res;
}

bool is_double_hybrid(const std::string& method) { return dft::is_double_hybrid_method(method); }

DoubleHybridResult double_hybrid(SCF& scf, const Result& r, const DoubleHybridOptions& opt) {
  const std::string& method = scf.options().method;
  if (!dft::is_double_hybrid_method(method))
    throw std::invalid_argument("double_hybrid: Options::method '" + method + "' is not a double hybrid");
  const dft::Functional f = dft::parse_functional(method);
  DoubleHybridResult res;
  res.frozen_core = opt.frozen_core;
  if (res.frozen_core < 0) {
    res.frozen_core = 0;
    for (const bite::Atom& a : scf.molecule().atoms) {
      // shortcut: the chemical core of H-Ar only; add ORCA's rows (and the ECP cores) when heavier atoms need it
      if (a.Z > 18) throw std::invalid_argument("double_hybrid: no automatic frozen core beyond Ar; set frozen_core");
      res.frozen_core += a.Z > 10 ? 5 : a.Z > 2 ? 1 : 0;
    }
  }
  if (opt.aux_basis != nullptr) {
    const DFCorrelationResult x = df_correlation(
        scf, r, {.aux_basis = opt.aux_basis, .frozen_core = res.frozen_core, .open_shell = r.wfn.unrestricted});
    res.e_mp2_os = x.e_mp2_os, res.e_mp2_ss = x.e_mp2_ss;
  } else {
    const MP2Result x = mp2(scf, r, {.frozen_core = res.frozen_core, .relaxed = false, .density = false});
    res.e_mp2_os = x.e_opposite_spin, res.e_mp2_ss = x.e_same_spin;
  }
  res.e_scf = r.energy;
  res.c_os = f.pt2_os, res.c_ss = f.pt2_ss;
  res.e_pt2 = res.c_os * res.e_mp2_os + res.c_ss * res.e_mp2_ss;
  if (f.d4[0] != 0)
    res.e_dispersion = d4_dispersion(scf.molecule(), {.s6 = f.d4[0], .s8 = f.d4[1], .a1 = f.d4[2], .a2 = f.d4[3], .s9 = f.d4[4]}).energy;
  res.e_total = res.e_scf + res.e_pt2 + res.e_dispersion;
  return res;
}

}  // namespace dusk
