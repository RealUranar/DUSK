// MP3, MP4(SDQ), MP4 energies and the unrelaxed density of ORCA's AutoCI, in spin orbitals (layout of cc.cpp).
//
// Amplitudes of canonical orbitals, D2 = e_i + e_j - e_a - e_b, D1 = e_i - e_a, <pq||rs> blocks as in cc.cpp:
//   t  = <ij||ab> / D2                     first-order doubles
//   u  = L(t) / D2                         second-order doubles, L = the terms of the CCD residual linear in t
//   s  = S(t) / D1                         second-order singles, S = the singles residual of CCSD at t1 = 0
// E2 = 1/4 <ij||ab> t, E3 = 1/4 t L(t), E4(SDQ) = sum S(t) s + 1/4 L(t) u + 1/4 t Q(t, t) (Q the quadratic CCD
// terms), E4(T) = the (T) energy with t1 = 0 and t2 = t (triples_energy in cc.cpp).
// Density: L = E + 1/4 l1 (<ij||ab> + Fd t) + 1/4 l2 (L(t) + Fd u) + ls (S(t) + F1 s), with Fd, F1 the Fock part of the
// residuals (full f_oo, f_vv blocks, = -D2, -D1 for canonical orbitals). Its derivative with respect to f_oo, f_vv
// at stationary l (a triangular system, solved by the Jacobi sweeps of cc.cpp) plus the explicit triples part
// 1/12 sum t3 t3 is dE/df at fixed orbitals. That is the derivative of the orbital-invariant MPn energy (the canonical
// formulae in the semicanonical basis of f, as the invariant (T) of cc.cpp, issue #46): the t3 t3 part has full oo and
// vv blocks, -1/12 sum t3_ikl t3_jkl and +1/12 sum t3^acd t3^bcd, not only the diagonal of the canonical denominator.
// Checked by finite differences of the rotated-orbital energy in tests/test_mpn.cpp (2026-12-04: 6e-13; keeping only
// the diagonal of the t3 t3 part misses that by 4.7e-5 and ORCA's occupations by 4.6e-5). ORCA's AutoCI density
// (tests/ref/orca_mpn.json) is that in the oo and vv blocks, and in the ov block (found by fitting its density, 2026-12-01; not a derivative of the energy):
//   MP4(SDQ): D_ia = D_ai = 1/2 sum_me u_imae s_me;   MP4 adds 1/8 sum_ijab u_ijab t3_ijkabc to D_kc.
// MP3 has no ov block.
#include "dusk/mpn.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "post/cc_internal.hpp"
#include "post/tape.hpp"

namespace dusk {

using tn::Tape;
using tn::Tensor;
using Vec = std::vector<double>;

MPnResult mpn(SCF& scf, const Result& hf, const MPnOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (!hf.converged) throw std::invalid_argument("mpn: the SCF did not converge");
  const tn::PoolScope pool;  // the tape's tensors reuse their buffers
  ccdetail::SOIntegrals ints = ccdetail::so_integrals(scf, w, opt.frozen_core, "mpn");
  const bool mp4 = opt.method != MPnMethod::MP3, tri = opt.method == MPnMethod::MP4;
  const int n = static_cast<int>(w.nmo), nocc[2] = {w.nalpha, w.nbeta};
  const auto& so = ints.so;
  const std::size_t no = ints.no, nv = ints.nv, nso = no + nv;
  Vec eo(no), ev(nv);
  for (std::size_t p = 0; p < nso; ++p) (p < no ? eo[p] : ev[p - no]) = w.eps[w.unrestricted ? so[p].spin : 0][so[p].mo];
  Vec D1(no * nv), D2(no * no * nv * nv);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      D1[i * nv + a] = eo[i] - ev[a];
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t b = 0; b < nv; ++b) D2[((i * no + j) * nv + a) * nv + b] = eo[i] + eo[j] - ev[a] - ev[b];
    }
  auto divided = [](Tensor x, const Vec& d) {
    for (std::size_t m = 0; m < x.d.size(); ++m) x.d[m] /= d[m];
    return x;
  };

  Tape T;
  Tensor foo = tn::make({no, no}), fvv = tn::make({nv, nv});
  for (std::size_t i = 0; i < no; ++i) foo.d[i * no + i] = eo[i];
  for (std::size_t a = 0; a < nv; ++a) fvv.d[a * nv + a] = ev[a];
  const int cfoo = T.leaf(std::move(foo)), cfvv = T.leaf(std::move(fvv));
  const Tensor t1 = divided(ints.oovv, D2);
  const int oovv = T.leaf(std::move(ints.oovv), false), vvvv = T.leaf(std::move(ints.vvvv), false);
  const int oooo = T.leaf(std::move(ints.oooo), false), ovvo = T.leaf(std::move(ints.ovvo), false);
  const int ovvv = T.leaf(std::move(ints.ovvv), false), oovo = T.leaf(std::move(ints.oovo), false);
  auto ei = [&](const char* s, int a, int b, double al = 1.0) { return T.ein(s, a, b, al); };
  auto pm = [&](const char* s, int a) { return T.perm(s, a); };
  auto ad = [&](std::initializer_list<std::pair<int, double>> l) { return T.add(l); };
  auto antisym = [&](int B0) {  // P(ij) P(ab)
    const int B1 = ad({{B0, 1}, {pm("ijab->jiab", B0), -1}});
    return ad({{B1, 1}, {pm("ijab->ijba", B1), -1}});
  };
  auto fock2 = [&](int x) {  // P(ab) x_ijae f_be - P(ij) x_imab f_mj
    const int A1 = ei("ijae,be->ijab", x, cfvv), A2 = ei("imab,mj->ijab", x, cfoo);
    return ad({{A1, 1}, {pm("ijab->ijba", A1), -1}, {A2, -1}, {pm("ijab->jiab", A2), 1}});
  };
  auto lin2 = [&](int x) {
    return ad({{ei("ijef,abef->ijab", x, vvvv), 0.5}, {ei("mnab,mnij->ijab", x, oooo), 0.5},
               {antisym(ei("imae,mbej->ijab", x, ovvo)), 1}});
  };

  MPnResult res;
  res.e_hf = hf.energy;
  const int a = T.leaf(t1), r2 = lin2(a);
  const int E2 = ei("ijab,ijab->", oovv, a, 0.25), E3 = ei("ijab,ijab->", a, r2, 0.25);
  const int l1 = T.leaf(tn::make(t1.dim), false);
  std::vector<std::pair<int, double>> lag = {{E2, 1}, {E3, 1}, {ei("ijab,ijab->", l1, ad({{oovv, 1}, {fock2(a), 1}}), 0.25), 1}};
  int b = -1, s = -1, l2 = -1, ls = -1, E4 = -1;
  if (mp4) {
    b = T.leaf(divided(T.v[r2], D2));
    const int rs = ad({{ei("imef,maef->ia", a, ovvv), -0.5}, {ei("mnae,nmei->ia", a, oovo), -0.5}});
    s = T.leaf(divided(T.v[rs], D1));
    // quadratic CCD terms at t1 = 0 (cc.cpp's residual with tau = t2)
    const int Fae = ei("mnaf,mnef->ae", a, oovv, -0.5), Fmi = ei("inef,mnef->mi", a, oovv, 0.5);
    const int Wmnij = ei("ijef,mnef->mnij", a, oovv, 0.5), Wmbej = ei("jnfb,mnef->mbej", a, oovv, -0.5);
    const int A1 = ei("ijae,be->ijab", a, Fae), A2 = ei("imab,mj->ijab", a, Fmi);
    const int Q = ad({{A1, 1}, {pm("ijab->ijba", A1), -1}, {A2, -1}, {pm("ijab->jiab", A2), 1},
                      {ei("mnab,mnij->ijab", a, Wmnij), 0.5}, {antisym(ei("imae,mbej->ijab", a, Wmbej)), 1}});
    E4 = ad({{ei("ia,ia->", rs, s), 1}, {ei("ijab,ijab->", r2, b), 0.25}, {ei("ijab,ijab->", a, Q), 0.25}});
    l2 = T.leaf(tn::make(t1.dim), false), ls = T.leaf(tn::make({no, nv}), false);
    const int F1 = ad({{ei("ie,ae->ia", s, cfvv), 1}, {ei("ma,mi->ia", s, cfoo), -1}});
    lag.push_back({E4, 1});
    lag.push_back({ei("ijab,ijab->", l2, ad({{r2, 1}, {fock2(b), 1}}), 0.25), 1});
    lag.push_back({ei("ia,ia->", ls, ad({{rs, 1}, {F1, 1}})), 1});
  }
  res.e2 = T.v[E2].d[0], res.e3 = T.v[E3].d[0];
  if (mp4) res.e4_sdq = T.v[E4].d[0];

  ccdetail::TriplesGrad tg;
  std::vector<Vec> t3;
  if (tri) {
    const Tensor zero = tn::make({no, nv}), vovv = std::move(ints.vovv), ovoo = std::move(ints.ovoo);
    // shortcut: all connected triples of i<j<k kept for the density, o^3 v^3 / 6 doubles, upgrade to per-triple accumulation with pair intermediates when molecules grow
    res.e4_t = ccdetail::triples_energy(zero, t1, vovv, ovoo, T.v[oovv], zero, eo, ev, opt.density ? &tg : nullptr,
                                        opt.density ? &t3 : nullptr);
  }
  res.e_corr = res.e2 + res.e3 + res.e4_sdq + res.e4_t;
  res.e_total = res.e_hf + res.e_corr;
  if (!opt.density) return res;

  // ---- multipliers: dL/d(t, u, s) = 0, Jacobi sweeps as in cc.cpp (exact after one sweep per level) ----
  int L = lag[0].first;
  for (std::size_t k = 1; k < lag.size(); ++k) L = ad({{L, 1}, lag[k]});
  auto as4 = [&](const Tensor& g) {  // 4 * antisymmetrised g
    Tensor r = tn::make(g.dim);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t x = 0; x < nv; ++x)
          for (std::size_t y = 0; y < nv; ++y)
            r.d[((i * no + j) * nv + x) * nv + y] = g.d[((i * no + j) * nv + x) * nv + y] - g.d[((j * no + i) * nv + x) * nv + y] -
                                                    g.d[((i * no + j) * nv + y) * nv + x] + g.d[((j * no + i) * nv + y) * nv + x];
    return r;
  };
  bool ok = false;
  for (int it = 0; it < 10 && !ok; ++it) {
    T.backward(L);
    if (tri)
      for (std::size_t m = 0; m < tg.t2.d.size(); ++m) T.g[a].d[m] += tg.t2.d[m];
    std::vector<std::pair<int, Tensor>> r = {{l1, as4(T.g[a])}};
    if (mp4) r.push_back({l2, as4(T.g[b])}), r.push_back({ls, T.g[s]});
    double big = 0;
    for (const auto& [lam, x] : r)
      for (double e : x.d) big = std::max(big, std::abs(e));
    ok = big < 1e-10;  // CCOptions::conv_residual; then T.g holds dL/df at these multipliers
    if (ok) break;
    for (const auto& [lam, x] : r) {
      const Vec& d = lam == ls ? D1 : D2;
      for (std::size_t m = 0; m < x.d.size(); ++m) T.v[lam].d[m] += x.d[m] / d[m];
    }
  }
  if (!ok) throw std::runtime_error("mpn: the multiplier equations did not converge");

  Matrix gam(nso, nso);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t j = 0; j < no; ++j) gam(i, j) = T.g[cfoo].d[i * no + j];
  for (std::size_t x = 0; x < nv; ++x)
    for (std::size_t y = 0; y < nv; ++y) gam(no + x, no + y) = T.g[cfvv].d[x * nv + y];
  if (mp4) {
    const Tensor &u = T.v[b], &sv = T.v[s];
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t x = 0; x < nv; ++x) {
        double acc = 0;
        for (std::size_t m = 0; m < no; ++m)
          for (std::size_t e = 0; e < nv; ++e) acc += u.d[((i * no + m) * nv + x) * nv + e] * sv.d[m * nv + e];
        gam(i, no + x) = gam(no + x, i) = 0.5 * acc;
      }
  }
  if (tri) {
    // the explicit denominator part of E4(T): D_ab += 1/12 sum t3_ijkacd t3_ijkbcd, D_ij -= 1/12 sum t3_iklabc t3_jklabc
    const std::size_t v3 = nv * nv * nv;
    std::vector<int> id(no * no * no, -1);
    int cnt = 0;
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = i + 1; j < no; ++j)
        for (std::size_t k = j + 1; k < no; ++k) id[(i * no + j) * no + k] = cnt++;
    auto get = [&](std::size_t x, std::size_t y, std::size_t z, double& sign) -> const Vec* {  // t3 of any order
      if (x == y || y == z || x == z) return nullptr;
      std::size_t q[3] = {x, y, z};
      sign = 1;
      for (int p = 0; p < 3; ++p)
        for (int r = 0; r < 2 - p; ++r)
          if (q[r] > q[r + 1]) std::swap(q[r], q[r + 1]), sign = -sign;
      return &t3[id[(q[0] * no + q[1]) * no + q[2]]];
    };
    {  // vv: sum over the triples of [a][bc] x [bc][d], one dgemm each straight into G
      Matrix G(nv, nv);
      for (const Vec& t : t3)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)nv, (int)nv, (int)(nv * nv), 1.0, t.data(), (int)(nv * nv), t.data(),
                    (int)(nv * nv), 1.0, G.a.data(), (int)nv);
      for (std::size_t x = 0; x < nv; ++x)
        for (std::size_t y = 0; y < nv; ++y) gam(no + x, no + y) += 0.5 * G(x, y);  // 6 orders of ijk / 12
    }
    // oo and ov per pair k < l: R[i] = t3_ikl (with the sign of the order; rows k and l zero), then one dgemm R R^T
    const Tensor& u = T.v[b];
    Matrix R(no, v3), out(no, nv);
    for (std::size_t k = 0; k < no; ++k)
      for (std::size_t l = k + 1; l < no; ++l) {
        for (std::size_t i = 0; i < no; ++i) {
          double si = 0;
          const Vec* ti = get(i, k, l, si);
          double* r = R.a.data() + i * v3;
          if (!ti) std::fill_n(r, v3, 0.0);
          else
            for (std::size_t m = 0; m < v3; ++m) r[m] = si * (*ti)[m];
          // ov: 1/8 sum over ordered (k, l) of u_klab t3_klicab... = 1/4 sum_{k<l} sum_ab u_klab t3_kli,abc to D_ic;
          // t3_kli = t3_ikl (an even order)
          cblas_dgemv(CblasRowMajor, CblasTrans, (int)(nv * nv), (int)nv, 1.0, r, (int)nv, u.d.data() + (k * no + l) * nv * nv, 1, 0.0,
                      out.a.data() + i * nv, 1);
        }
        const Matrix G = la::gemm(R, false, R, true);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t j = 0; j < no; ++j) gam(i, j) -= G(i, j) / 6;  // ordered (k, l) and (l, k): 2 / 12
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t c = 0; c < nv; ++c) {
            gam(i, no + c) += 0.25 * out(i, c);
            gam(no + c, i) += 0.25 * out(i, c);
          }
      }
  }
  for (int sp = 0; sp < 2; ++sp) {
    Matrix M(n, n);
    for (int p = 0; p < nocc[sp]; ++p) M(p, p) = 1.0;  // HF occupations, frozen core included
    for (std::size_t p = 0; p < nso; ++p)
      for (std::size_t q = 0; q < nso; ++q)
        if (so[p].spin == sp && so[q].spin == sp) M(so[p].mo, so[q].mo) += 0.5 * (gam(p, q) + gam(q, p));
    const Matrix& C = w.C[w.unrestricted ? sp : 0];
    res.D[sp] = la::gemm(la::gemm(C, false, M, false), false, C, true);
  }
  return res;
}

}  // namespace dusk
