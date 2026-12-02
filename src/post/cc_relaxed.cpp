// Orbital-relaxed coupled-cluster density: Tr(D V) = dE/dx for a one-electron perturbation x V switched on before the SCF.
//
// cc() gives L(f, g) = E + lam * Omega (+ E_(T)), stationary in the amplitudes and in lam, as a function of the Fock
// matrix f and of the antisymmetrised integrals g = <pq||rs> over the active spin orbitals, and its derivatives
//   gamma_pq = dL/df_pq,   Gamma_pqrs = dL/dg_pqrs      (every element independent).
// The orbitals depend on x. With d|p> = sum_t |t> U_tp (t: every spin orbital, frozen core included):
//   dg_pqrs = sum_t U_tp g_tqrs + U_tq g_ptrs + U_tr g_pqts + U_ts g_pqrt
//   df_pq   = sum_t U_tp f_tq + U_tq f_pt + sum_{k occupied} sum_t U_tk (<pt||qk> + <pk||qt>)
// so dL = sum_tp U_tp Y_tp with (gs = gamma + gamma^T, e = orbital energies, R[M]_tp = sum_rs M_rs <rt||sp>)
//   Y_tp = e_t gs_tp + [p occupied] R[gs]_tp + W_tp,   W_tp = sum_qrs g_tqrs Gs_pqrs  (p active, else 0),
//   Gs_pqrs = Gamma_pqrs + Gamma_qpsr + Gamma_rspq + Gamma_srqp   (the four index positions brought to the first).
// The orbitals are fixed by f_pq = 0 for the pairs (p, q) L is not invariant to: virtual-occupied (Brillouin),
// frozen core-active occupied, and, when L holds the (T) energy (canonical orbitals only), active occupied-occupied
// and virtual-virtual. Lagrangian: L + 1/2 sum_pq Z_pq f_pq, Z symmetric; its derivative with respect to U is Y with
// gs replaced by Z. Stationarity for every rotation (U antisymmetric: the perturbation does not change the overlap):
//   pairs of two occupied or two virtual orbitals: (e_t - e_p) (gs + Z)_tp + W_tp - W_pt = 0        (direct)
//   virtual a, occupied i (core included):  (e_a - e_i) T_ai + R[T_ov]_ai = -(R[B]_ai + W_ai - W_ia)   (Z-vector)
// with B = gs + Z in the occupied-occupied and virtual-virtual blocks and T = gs + Z in the occupied-virtual block.
// Then dE/dx = dE_HF/dx + 1/2 sum (B + T)_pq V_pq: the relaxed density is the HF one plus (B + T)/2.
// The same equations as the relaxed MP2 density in mp2.cpp (there P' = B/2, L = W, z = -T).
#include "post/cc_relaxed.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"

namespace dusk::ccrelax {
namespace {

using Vec = std::vector<double>;

constexpr double kDegenerate = 1e-6;   // Eh: orbital-energy difference below which a rotation cannot be resolved
constexpr double kStationary = 1e-7;   // largest gradient of L for the rotation of such a pair that still counts as zero

}  // namespace

std::array<Matrix, 2> relaxed_density(const Input& in) {
  const Wavefunction& w = *in.w;
  const MOIntegrals& mo = *in.mo;
  const std::size_t n = w.nmo, nso = in.spin.size(), no = in.no, nfc = static_cast<std::size_t>(in.nfc);
  const std::size_t nocc[2] = {static_cast<std::size_t>(w.nalpha), static_cast<std::size_t>(w.nbeta)};
  const std::size_t n3 = nso * nso * nso;
  auto eps = [&](int s, std::size_t p) { return w.eps[w.unrestricted ? s : 0][p]; };

  // ---- Gs: the two-particle derivative with the four index positions brought to the first one ----
  // shortcut: Gs and the integrals with one general index are dense (2 nmo)^4 arrays next to the tape of cc(), upgrade together with the spin blocking of cc.cpp
  Matrix Gs(nso, n3);
  for (const auto& [types, t] : in.gamma2) {
    if (t->d.empty()) continue;
    std::size_t off[4], dim[4];
    for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? 0 : no, dim[k] = types[k] == 'o' ? no : nso - no;
    if (t->d.size() != dim[0] * dim[1] * dim[2] * dim[3]) throw std::logic_error("ccrelax: block size mismatch");
    std::size_t idx = 0;
    for (std::size_t a = 0; a < dim[0]; ++a)
      for (std::size_t b = 0; b < dim[1]; ++b)
        for (std::size_t c = 0; c < dim[2]; ++c)
          for (std::size_t d = 0; d < dim[3]; ++d) {
            const double x = t->d[idx++];
            const std::size_t p = off[0] + a, q = off[1] + b, r = off[2] + c, s = off[3] + d;
            Gs.a[((p * nso + q) * nso + r) * nso + s] += x;
            Gs.a[((q * nso + p) * nso + s) * nso + r] += x;
            Gs.a[((r * nso + s) * nso + p) * nso + q] += x;
            Gs.a[((s * nso + r) * nso + q) * nso + p] += x;
          }
  }

  // ---- W_tp = sum_qrs <tq||rs> Gs_pqrs; t: the active spin orbitals, then the frozen core (alpha, beta) ----
  std::vector<int> gspin = in.spin, gorb = in.orb;
  for (int s = 0; s < 2; ++s)
    for (std::size_t c = 0; c < nfc; ++c) gspin.push_back(s), gorb.push_back(static_cast<int>(c));
  const std::size_t ng = gspin.size();
  Matrix W;
  {
    Matrix G1(ng, n3);
    for (std::size_t t = 0; t < ng; ++t)
      for (std::size_t q = 0; q < nso; ++q)
        for (std::size_t r = 0; r < nso; ++r)
          for (std::size_t s = 0; s < nso; ++s) {
            double x = 0;
            if (gspin[t] == in.spin[r] && in.spin[q] == in.spin[s]) x += mo(gspin[t], in.spin[q], gorb[t], in.orb[r], in.orb[q], in.orb[s]);
            if (gspin[t] == in.spin[s] && in.spin[q] == in.spin[r]) x -= mo(gspin[t], in.spin[q], gorb[t], in.orb[s], in.orb[q], in.orb[r]);
            G1.a[((t * nso + q) * nso + r) * nso + s] = x;
          }
    W = la::gemm(G1, false, Gs, true);  // [t][p]
  }
  Gs = Matrix();

  // per spin, MO indices: Wm(t, p), gs = gamma + gamma^T
  std::array<Matrix, 2> Wm, B;
  for (int s = 0; s < 2; ++s) Wm[s] = Matrix(n, n), B[s] = Matrix(n, n);
  for (std::size_t t = 0; t < ng; ++t)
    for (std::size_t p = 0; p < nso; ++p)
      if (gspin[t] == in.spin[p]) Wm[gspin[t]](gorb[t], in.orb[p]) = W(t, p);
  for (std::size_t p = 0; p < nso; ++p)
    for (std::size_t q = 0; q < nso; ++q)
      if (in.spin[p] == in.spin[q] && (p < no) == (q < no)) B[in.spin[p]](in.orb[p], in.orb[q]) = (*in.gam)(p, q) + (*in.gam)(q, p);

  // ---- rotations that are fixed directly: frozen core-active, and for canonical orbitals active oo and vv ----
  for (int s = 0; s < 2; ++s) {
    for (std::size_t c = 0; c < nfc; ++c)
      for (std::size_t i = nfc; i < nocc[s]; ++i) B[s](c, i) = B[s](i, c) = -Wm[s](c, i) / (eps(s, c) - eps(s, i));
    if (!in.canonical) continue;
    auto pairs = [&](std::size_t lo, std::size_t hi) {
      for (std::size_t p = lo; p < hi; ++p)
        for (std::size_t q = lo; q < p; ++q) {
          const double de = eps(s, p) - eps(s, q), a = Wm[s](p, q) - Wm[s](q, p);
          if (std::abs(de) < kDegenerate) {
            // nothing to do if L is stationary for this rotation (orbitals degenerate by symmetry); B keeps gs
            if (std::abs(de * B[s](p, q) + a) > kStationary)
              throw std::runtime_error("cc: relaxed CCSD(T) density: orbitals " + std::to_string(q) + " and " + std::to_string(p) +
                                       " are degenerate and the (T) energy is not stationary for their rotation");
            continue;
          }
          B[s](p, q) = B[s](q, p) = -a / de;
        }
    };
    pairs(nfc, nocc[s]);
    pairs(nocc[s], n);
  }

  // shortcut: R is contracted from the stored MO integrals over all nmo^2 elements, O(o v N^2) per Z-vector iteration as in mp2.cpp, upgrade to J/K builds on AO densities together with it
  // R^s_ai[X] = sum_s' (ai|rt)_ss' X^s'_rt - (ar|it)_ss X^s_rt for symmetric MO matrices X
  auto Rov = [&](const std::array<Matrix, 2>& X, std::array<Matrix, 2>& out) {
    for (int s = 0; s < 2; ++s) {
      out[s] = Matrix(n, n);
      for (std::size_t a = nocc[s]; a < n; ++a)
        for (std::size_t i = 0; i < nocc[s]; ++i) {
          double v = 0;
          for (std::size_t r = 0; r < n; ++r)
            for (std::size_t t = 0; t < n; ++t) {
              const double xs = X[s](r, t), xo = X[1 - s](r, t);
              if (xs != 0.0) v += xs * (mo(s, s, a, i, r, t) - mo(s, s, a, r, i, t));
              if (xo != 0.0) v += xo * mo(s, 1 - s, a, i, r, t);
            }
          out[s](a, i) = v;
        }
    }
  };

  // ---- Z-vector: unknowns T^s_ai (i: every occupied orbital), A T = rhs ----
  const std::size_t nvir[2] = {n - nocc[0], n - nocc[1]};
  const std::array<std::size_t, 2> off{0, nvir[0] * nocc[0]};
  const std::size_t N = off[1] + nvir[1] * nocc[1];
  auto at = [&](int s, std::size_t a, std::size_t i) { return off[s] + a * nocc[s] + i; };
  Vec rhs(N), diag(N);
  {
    std::array<Matrix, 2> RB;
    Rov(B, RB);
    for (int s = 0; s < 2; ++s)
      for (std::size_t a = 0; a < nvir[s]; ++a)
        for (std::size_t i = 0; i < nocc[s]; ++i) {
          const std::size_t pa = nocc[s] + a;
          rhs[at(s, a, i)] = -(RB[s](pa, i) + Wm[s](pa, i) - Wm[s](i, pa));
          diag[at(s, a, i)] = eps(s, pa) - eps(s, i);
        }
  }
  auto apply_A = [&](const Vec& k) {
    std::array<Matrix, 2> X, RX;
    for (int s = 0; s < 2; ++s) {
      X[s] = Matrix(n, n);
      for (std::size_t a = 0; a < nvir[s]; ++a)
        for (std::size_t i = 0; i < nocc[s]; ++i) X[s](nocc[s] + a, i) = X[s](i, nocc[s] + a) = k[at(s, a, i)];
    }
    Rov(X, RX);
    Vec y(N);
    for (int s = 0; s < 2; ++s)
      for (std::size_t a = 0; a < nvir[s]; ++a)
        for (std::size_t i = 0; i < nocc[s]; ++i) y[at(s, a, i)] = diag[at(s, a, i)] * k[at(s, a, i)] + RX[s](nocc[s] + a, i);
    return y;
  };
  auto dot = [&](const Vec& x, const Vec& y) {
    double d = 0;
    for (std::size_t m = 0; m < N; ++m) d += x[m] * y[m];
    return d;
  };
  // preconditioned conjugate gradients (A is symmetric positive definite for a stable HF solution)
  Vec z(N, 0.0), r = rhs, pr(N), dir(N);
  for (std::size_t m = 0; m < N; ++m) pr[m] = r[m] / diag[m];
  dir = pr;
  double rz = dot(r, pr);
  const double gnorm = std::sqrt(dot(rhs, rhs));
  bool ok = gnorm == 0.0;
  for (int it = 0; it < 200 && !ok; ++it) {
    const Vec Ad = apply_A(dir);
    const double alpha = rz / dot(dir, Ad);
    for (std::size_t m = 0; m < N; ++m) {
      z[m] += alpha * dir[m];
      r[m] -= alpha * Ad[m];
    }
    if (std::sqrt(dot(r, r)) < 1e-12 * std::max(gnorm, 1e-3)) {
      ok = true;
      break;
    }
    for (std::size_t m = 0; m < N; ++m) pr[m] = r[m] / diag[m];
    const double rz_new = dot(r, pr);
    for (std::size_t m = 0; m < N; ++m) dir[m] = pr[m] + rz_new / rz * dir[m];
    rz = rz_new;
  }
  if (!ok) throw std::runtime_error("cc: the Z-vector (CPHF) equations of the relaxed density did not converge");

  std::array<Matrix, 2> D;
  for (int s = 0; s < 2; ++s) {
    Matrix M(n, n);
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = 0; q < n; ++q) M(p, q) = 0.5 * B[s](p, q) + (p == q && p < nocc[s] ? 1.0 : 0.0);
    for (std::size_t a = 0; a < nvir[s]; ++a)
      for (std::size_t i = 0; i < nocc[s]; ++i) {
        M(nocc[s] + a, i) += 0.5 * z[at(s, a, i)];
        M(i, nocc[s] + a) += 0.5 * z[at(s, a, i)];
      }
    const Matrix& C = w.C[w.unrestricted ? s : 0];
    D[s] = la::gemm(la::gemm(C, false, M, false), false, C, true);
  }
  return D;
}

}  // namespace dusk::ccrelax
