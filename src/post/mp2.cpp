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

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/linalg.hpp"
#include "post/mo_integrals.hpp"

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
  if (scf.options().method != "hf") throw std::invalid_argument("mp2: the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument("mp2: the reference must use exact integrals, not RI");
  if (w.restricted_open) throw std::invalid_argument("mp2: restricted open-shell references are not supported");
  if (!hf.converged) throw std::invalid_argument("mp2: the SCF did not converge");
  const int n = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("mp2: bad number of frozen core orbitals");

  Spin sp[2];
  for (int s = 0; s < 2; ++s) {
    const int k = w.unrestricted ? s : 0;
    sp[s].no = s == 0 ? w.nalpha : w.nbeta;
    sp[s].nact = sp[s].no - nfc;
    sp[s].nv = n - sp[s].no;
    sp[s].eps = &w.eps[k];
    sp[s].C = &w.C[k];
  }
  // shortcut: all three nmo^4 MO integral blocks in memory, upgrade to occupied/virtual blocks or DF when nmo passes about 100
  const MOIntegrals mo = mo_integrals(scf.basis(), w);
  auto V = [&](int s1, int s2, int p, int q, int r, int s) { return mo(s1, s2, p, q, r, s); };
  auto eps = [&](int s, int p) { return (*sp[s].eps)[p]; };

  // ---- amplitudes ----
  // shortcut: all amplitudes stored (o^2 v^2 per spin pair) and plain loops, O(N^5) time, upgrade with batching and gemm for larger systems
  std::array<Vec, 2> tSS;
  for (int s = 0; s < 2; ++s) {
    const Spin& S = sp[s];
    tSS[s].assign(static_cast<std::size_t>(S.nact) * S.nact * S.nv * S.nv, 0.0);
    std::size_t idx = 0;
    for (int i = 0; i < S.nact; ++i)
      for (int j = 0; j < S.nact; ++j)
        for (int a = 0; a < S.nv; ++a)
          for (int b = 0; b < S.nv; ++b, ++idx) {
            const int pi = nfc + i, pj = nfc + j, pa = S.no + a, pb = S.no + b;
            const double d = eps(s, pi) + eps(s, pj) - eps(s, pa) - eps(s, pb);
            tSS[s][idx] = (V(s, s, pi, pa, pj, pb) - V(s, s, pi, pb, pj, pa)) / d;
          }
  }
  Vec tOS(static_cast<std::size_t>(sp[0].nact) * sp[1].nact * sp[0].nv * sp[1].nv, 0.0);
  {
    std::size_t idx = 0;
    for (int i = 0; i < sp[0].nact; ++i)
      for (int j = 0; j < sp[1].nact; ++j)
        for (int a = 0; a < sp[0].nv; ++a)
          for (int b = 0; b < sp[1].nv; ++b, ++idx) {
            const int pi = nfc + i, pj = nfc + j, pa = sp[0].no + a, pb = sp[1].no + b;
            const double d = eps(0, pi) + eps(1, pj) - eps(0, pa) - eps(1, pb);
            tOS[idx] = V(0, 1, pi, pa, pj, pb) / d;
          }
  }
  auto tss = [&](int s, int i, int j, int a, int b) {
    return tSS[s][((static_cast<std::size_t>(i) * sp[s].nact + j) * sp[s].nv + a) * sp[s].nv + b];
  };
  auto tos = [&](int s, int i, int j, int a, int b) {  // i, a of spin s; j, b of the other spin
    const std::size_t x = s == 0 ? i : j, y = s == 0 ? j : i, u = s == 0 ? a : b, v = s == 0 ? b : a;
    return tOS[((x * sp[1].nact + y) * sp[0].nv + u) * sp[1].nv + v];
  };

  MP2Result res;
  res.e_hf = hf.energy;

  // ---- energy: 1/4 sum <ij||ab> t (same spin), sum (ia|jb) t (opposite spin) ----
  for (int s = 0; s < 2; ++s)
    for (int i = 0; i < sp[s].nact; ++i)
      for (int j = 0; j < sp[s].nact; ++j)
        for (int a = 0; a < sp[s].nv; ++a)
          for (int b = 0; b < sp[s].nv; ++b) {
            const int pi = nfc + i, pj = nfc + j, pa = sp[s].no + a, pb = sp[s].no + b;
            res.e_same_spin += 0.25 * (V(s, s, pi, pa, pj, pb) - V(s, s, pi, pb, pj, pa)) * tss(s, i, j, a, b);
          }
  for (int i = 0; i < sp[0].nact; ++i)
    for (int j = 0; j < sp[1].nact; ++j)
      for (int a = 0; a < sp[0].nv; ++a)
        for (int b = 0; b < sp[1].nv; ++b)
          res.e_opposite_spin += V(0, 1, nfc + i, sp[0].no + a, nfc + j, sp[1].no + b) * tos(0, i, j, a, b);
  res.e_corr = res.e_same_spin + res.e_opposite_spin;
  res.e_total = res.e_hf + res.e_corr;

  // ---- unrelaxed correlation density in the MO basis (n x n per spin) ----
  std::array<Vec, 2> P;
  for (int s = 0; s < 2; ++s) {
    const Spin& S = sp[s];
    const int o = 1 - s;
    P[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    for (int i = 0; i < S.nact; ++i)
      for (int j = 0; j < S.nact; ++j) {
        double v = 0;
        for (int k = 0; k < S.nact; ++k)
          for (int a = 0; a < S.nv; ++a)
            for (int b = 0; b < S.nv; ++b) v += 0.5 * tss(s, i, k, a, b) * tss(s, j, k, a, b);
        for (int k = 0; k < sp[o].nact; ++k)
          for (int a = 0; a < S.nv; ++a)
            for (int b = 0; b < sp[o].nv; ++b) v += tos(s, i, k, a, b) * tos(s, j, k, a, b);
        P[s][static_cast<std::size_t>(nfc + i) * n + nfc + j] = -v;
      }
    for (int a = 0; a < S.nv; ++a)
      for (int b = 0; b < S.nv; ++b) {
        double v = 0;
        for (int i = 0; i < S.nact; ++i)
          for (int j = 0; j < S.nact; ++j)
            for (int c = 0; c < S.nv; ++c) v += 0.5 * tss(s, i, j, a, c) * tss(s, i, j, b, c);
        for (int i = 0; i < S.nact; ++i)
          for (int j = 0; j < sp[o].nact; ++j)
            for (int c = 0; c < sp[o].nv; ++c) v += tos(s, i, j, a, c) * tos(s, i, j, b, c);
        P[s][static_cast<std::size_t>(S.no + a) * n + S.no + b] = v;
      }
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

  // ---- Lagrangian L[s][q][p]: derivative of sum (ia|jb) t with respect to orbital p (active occupied or virtual),
  //      projected on orbital q (any) ----
  std::array<Vec, 2> L;
  for (int s = 0; s < 2; ++s) {
    const Spin& S = sp[s];
    const int o = 1 - s;
    L[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    for (int q = 0; q < n; ++q) {
      for (int i = 0; i < S.nact; ++i) {
        double v = 0;
        for (int j = 0; j < S.nact; ++j)
          for (int a = 0; a < S.nv; ++a)
            for (int b = 0; b < S.nv; ++b) v += V(s, s, q, S.no + a, nfc + j, S.no + b) * tss(s, i, j, a, b);
        for (int j = 0; j < sp[o].nact; ++j)
          for (int a = 0; a < S.nv; ++a)
            for (int b = 0; b < sp[o].nv; ++b) v += V(s, o, q, S.no + a, nfc + j, sp[o].no + b) * tos(s, i, j, a, b);
        L[s][static_cast<std::size_t>(q) * n + nfc + i] = 2 * v;
      }
      for (int a = 0; a < S.nv; ++a) {
        double v = 0;
        for (int i = 0; i < S.nact; ++i)
          for (int j = 0; j < S.nact; ++j)
            for (int b = 0; b < S.nv; ++b) v += V(s, s, nfc + i, q, nfc + j, S.no + b) * tss(s, i, j, a, b);
        for (int i = 0; i < S.nact; ++i)
          for (int j = 0; j < sp[o].nact; ++j)
            for (int b = 0; b < sp[o].nv; ++b) v += V(s, o, nfc + i, q, nfc + j, sp[o].no + b) * tos(s, i, j, a, b);
        L[s][static_cast<std::size_t>(q) * n + S.no + a] = 2 * v;
      }
    }
  }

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

  // shortcut: G is contracted from the stored MO integrals over all nmo^2 elements of X, O(o v N^2) per CPHF iteration, upgrade to bite J/K builds on AO densities when N^4 memory hurts
  // G^s_ai[X] = sum_s' (ai|rs)_{ss'} X^s'_rs - (ar|is)_ss X^s_rs for symmetric MO matrices X (ov elements out)
  auto Gov = [&](const std::array<Vec, 2>& X, std::array<Vec, 2>& out) {
    for (int s = 0; s < 2; ++s) {
      out[s].assign(static_cast<std::size_t>(n) * n, 0.0);
      for (int a = sp[s].no; a < n; ++a)
        for (int i = 0; i < sp[s].no; ++i) {
          double v = 0;
          for (int r = 0; r < n; ++r)
            for (int t = 0; t < n; ++t) {
              const double xs = X[s][static_cast<std::size_t>(r) * n + t], xo = X[1 - s][static_cast<std::size_t>(r) * n + t];
              if (xs != 0.0) v += xs * V(s, s, a, i, r, t) - xs * V(s, s, a, r, i, t);
              if (xo != 0.0) v += xo * V(s, 1 - s, a, i, r, t);
            }
          out[s][static_cast<std::size_t>(a) * n + i] = v;
        }
    }
  };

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
  // shortcut: plain loops for the Lagrangian above, O(N^5), upgrade together with the amplitude loops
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

}  // namespace dusk
