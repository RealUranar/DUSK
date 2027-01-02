// Closed-shell (restricted reference) CCSD, (T) and the unrelaxed CCSD density with spin-adapted equations.
//
// Spatial orbitals: active occupied i, j, k, l (o of them), virtual a, b, c, d (v). Integrals are (pq|rs), named by
// their o/v pattern. Amplitudes t1 [i][a], t2 [i][j][a][b] = t2 [j][i][b][a] (alpha-beta amplitudes).
// Amplitude equations: Hirata, Podeszwa, Tobita, Bartlett, J. Chem. Phys. 120, 2581 (2004), in the form of pyscf's
// rccsd (pyscf/cc/rccsd.py, rintermediates.py), with the full Fock matrix in the intermediates so that the residual
// is Omega = RHS - D t as in cc.cpp. The t1 contributions to W_vvvv are contracted with tau first (o^3 v^3) instead
// of being added to an o v^4 intermediate.
// Lagrangian L = E(t) + sum lam_ia Omega_ia + sum lam_ijab Omega_ijab with lam_ijab = lam_jiba. As in cc.cpp the
// Lambda equations (dL/dt = 0) and the density (dL/df, summed over both spins) come from one reverse pass over the
// recorded residual (tape.hpp). The tape treats t2 as free; formulae that use t2 [i][j][a][b] = t2 [j][i][b][a] are
// still right for it because only the symmetric part of dL/dt2 is used.
// Perturbative triples: Rendell, Lee, Komornicki, Chem. Phys. Lett. 178, 462 (1991), canonical orbitals:
//   E = 1/3 sum_ijk sum_abc (4 W_abc + W_bca + W_cab - 2 W_acb - 2 W_cba - 2 W_bac) (W_abc + V_abc) / D
//   W_abc = P [ sum_d (ia|bd) t_kj^cd - sum_l (ia|jl) t_lk^bc ],  P: the six simultaneous permutations of (ia)(jb)(kc)
//   V_abc = (ia|jb) t_k^c + (ia|kc) t_j^b + (jb|kc) t_i^a.
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "post/cc_internal.hpp"
#include "post/cc_ladder.hpp"
#include "post/cc_relaxed.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {
namespace {

using namespace ladder;
using tn::Streamed;
using tn::Tape;
using tn::Tensor;
using Vec = std::vector<double>;
using Pair = std::pair<int, double>;

struct Consts {  // tape variables of the constants
  int foo, fvv, fov, f1;  // Fock blocks f_ki, f_ac, f_kc and f_ai (stored [i][a]: the source of the T1 equation)
  int ovov, oovv, ovvo, ovvv, ovoo;  // (ia|jb), (ij|ab), (ia|bj), (ia|bc), (ia|jk)
  int oooo;                          // [k][l][i][j] = (ki|lj)
  std::function<Tensor(const Tensor&)> vvvv;  // X [i][j][c][d] -> sum_cd (ac|bd) X_ijcd (symmetric: its own adjoint)
  int voov, vovo, src;               // [a][k][i][c] = (ai|kc), [a][k][c][i] = (ki|ac), [i][j][a][b] = (ia|jb)
  int wovov, wovvv, wovoo;           // 2 (kc|ld) - (kd|lc), [k][d][a][c] = 2 (kd|ac) - (kc|ad), [l][c][k][i] = 2 (lc|ki) - (kc|li)
  // ovvv packed in memory or on disk: the two leaves above are streamed (Tape::stream_leaf), made in slices of their
  // first (occupied) index
  std::shared_ptr<const Streamed> s_ovvv;
  // relaxed density (relaxed_pieces): called in the reverse pass with dL/d(vvvv applied to tau) and tau, the two
  // factors of dL/d(ac|bd), which is never formed
  std::function<void(const Tensor& g, const Tensor& tau)> vvvv_grad;
  // bytes of (ac|bd) and of the packed (ia|bc) in memory (no tape variables, so not in Tape::bytes()); 0 as rows or on disk
  double vvvv_bytes = 0, ovvv_bytes = 0;
};
struct Res {
  int E, Om1, Om2;
};

// Omega_ia, Omega_ijab and the energy for amplitudes t1 [i][a], t2 [i][j][a][b] (variables of the tape).
Res residual(Tape& T, const Consts& c, int t1, int t2) {
  auto ei = [&](const char* s, int a, int b) { return T.ein(s, a, b, 1.0); };
  auto pm = [&](const char* s, int a) { return T.perm(s, a); };
  auto ad = [&](std::initializer_list<Pair> l) { return T.add(l); };

  const int tau = ad({{t2, 1}, {ei("ia,jb->ijab", t1, t1), 1}});
  const int theta = ad({{t2, 2}, {pm("ijab->ijba", t2), -1}});
  // the six products with (ia|bc): one pass through it when it is on disk (benchmark: six passes were 15 % of CCSD)
  const std::vector<int> s = T.ein_streamed({{c.wovvv, "kdac,ikcd->ia", tau},
                                             {c.wovvv, "kdac,kd->ac", t1},
                                             {c.ovvv, "kcad,id->akic", t1},
                                             {c.ovvv, "kdac,id->akci", t1},
                                             {c.ovvv, "kdac,ijcd->kaij", tau},
                                             {c.ovvv, "iacb,jc->ijab", t1}});

  const int Foo = ad({{c.foo, 1}, {ei("kcld,ilcd->ki", c.wovov, tau), 1}});
  const int Fvv = ad({{c.fvv, 1}, {ei("kcld,klad->ac", c.wovov, tau), -1}});
  const int Fov = ad({{c.fov, 1}, {ei("kcld,ld->kc", c.wovov, t1), 1}});

  Res r;
  const int X1 = ad({{ei("kc,ic->ki", Fov, t1), 1}, {ei("kc,ic->ki", c.fov, t1), -2}});
  r.Om1 = ad({{c.f1, 1}, {ei("ki,ka->ia", X1, t1), 1}, {ei("ic,ac->ia", t1, Fvv), 1}, {ei("ka,ki->ia", t1, Foo), -1},
              {ei("kc,ikac->ia", Fov, theta), 1}, {ei("kcai,kc->ia", c.ovvo, t1), 2}, {ei("kiac,kc->ia", c.oovv, t1), -1},
              {s[0], 1}, {ei("lcki,klac->ia", c.wovoo, tau), -1}});

  const int Loo = ad({{Foo, 1}, {ei("kc,ic->ki", c.fov, t1), 1}, {ei("lcki,lc->ki", c.wovoo, t1), 1}});
  const int Lvv = ad({{Fvv, 1}, {ei("kc,ka->ac", c.fov, t1), -1}, {s[1], 1}});
  const int Woooo = ad({{c.oooo, 1}, {ei("lcki,jc->klij", c.ovoo, t1), 1}, {ei("kclj,ic->klij", c.ovoo, t1), 1},
                        {ei("kcld,ijcd->klij", c.ovov, tau), 1}});
  const int Z = ad({{t2, 0.5}, {ei("id,la->ilda", t1, t1), 1}});
  const int Wvoov = ad({{c.voov, 1}, {s[2], 1}, {ei("kcli,la->akic", c.ovoo, t1), -1},
                        {ei("ldkc,ilda->akic", c.ovov, Z), -1}, {ei("ldkc,ilad->akic", c.wovov, t2), 0.5}});
  const int Wvovo = ad({{c.vovo, 1}, {s[3], 1}, {ei("lcki,la->akci", c.ovoo, t1), -1},
                        {ei("lckd,ilda->akci", c.ovov, Z), -1}});

  // the terms that enter as X_ijab + X_jiba
  const int Q = ei("kibc,jc->kijb", c.oovv, t1);
  // (kc|ai) t_jc from the T1-dressed (ia|jk), and sum_cd (kd|ac) tau_ijcd: the t1 part of W_vvvv
  const int M = ad({{ei("kcai,jc->kaij", c.ovvo, t1), 1}, {s[4], 1}});
  const int X2 = ad({{s[5], 1}, {ei("kijb,ka->ijab", Q, t1), -1},
                     {ei("iajk,kb->ijab", c.ovoo, t1), -1}, {ei("kaij,kb->ijab", M, t1), -1},
                     {ei("ac,ijcb->ijab", Lvv, t2), 1}, {ei("ki,kjab->ijab", Loo, t2), -1},
                     {ei("akic,kjcb->ijab", Wvoov, theta), 1}, {ei("akci,kjcb->ijab", Wvovo, t2), -1},
                     {ei("bkci,kjac->ijab", Wvovo, t2), -1}});
  const int Vt = c.vvvv_grad ? T.lin(tau, c.vvvv, [&T, tau, F = c.vvvv, h = c.vvvv_grad](const Tensor& g) {
    h(g, T.v[tau]);
    return F(g);
  })
                             : T.lin(tau, c.vvvv, c.vvvv);
  r.Om2 = ad({{c.src, 1}, {ei("klij,klab->ijab", Woooo, tau), 1}, {Vt, 1}, {X2, 1},
              {pm("ijab->jiba", X2), 1}});

  r.E = ad({{ei("ia,ia->", c.fov, t1), 2}, {ei("iajb,ijab->", c.wovov, tau), 1}});
  return r;
}

// The solvers' element loops over amplitude-sized vectors, threaded in chunks (each element is computed as in the serial
// loop, so the results do not depend on the thread count; local CCSD runs many small clusters, where these loops on
// one thread were about a tenth of the run, U5): f(k0, k1) for [k0, k1) of [0, n).
template <class F>
void for_chunks(std::size_t n, F&& f) {
  constexpr std::size_t chunk = 32768;
  const std::ptrdiff_t nch = (std::ptrdiff_t)((n + chunk - 1) / chunk);
#pragma omp parallel for schedule(static) if (n >= 262144)
  for (std::ptrdiff_t c = 0; c < nch; ++c) f(std::size_t(c) * chunk, std::min(n, (std::size_t(c) + 1) * chunk));
}
double max_abs(const Tensor& t) {
  double m = 0;
  const double* d = t.d.data();
  const std::ptrdiff_t n = (std::ptrdiff_t)t.d.size();
#pragma omp parallel for reduction(max : m) schedule(static) if (n >= 262144)
  for (std::ptrdiff_t k = 0; k < n; ++k) m = std::max(m, std::abs(d[k]));
  return m;
}
// The Jacobi step of the amplitudes (a, b) with residuals (Oa, Ob) and denominators (Da, Db): err = O / D and
// x = (a, b) + err, flat, in buffers of the tape pool (both are written whole)
void jacobi_step(const Tensor& a, const Tensor& b, const Tensor& Oa, const Tensor& Ob, const Vec& Da, const Vec& Db, Vec& x, Vec& err) {
  const std::size_t na = a.d.size(), n = na + b.d.size();
  x = tn::take(n, false), err = tn::take(n, false);
  for_chunks(n, [&](std::size_t k0, std::size_t k1) {
    for (std::size_t k = k0; k < k1; ++k) {
      err[k] = k < na ? Oa.d[k] / Da[k] : Ob.d[k - na] / Db[k - na];
      x[k] = (k < na ? a.d[k] : b.d[k - na]) + err[k];
    }
  });
}
// (a, b) = v; v goes back to the tape pool
void unflat(Vec&& v, Tensor& a, Tensor& b) {
  const std::size_t na = a.d.size();
  for_chunks(v.size(), [&](std::size_t k0, std::size_t k1) {
    for (std::size_t k = k0; k < k1; ++k) (k < na ? a.d[k] : b.d[k - na]) = v[k];
  });
  tn::give(std::move(v));
}

// Loops over (a, b, c) that read or write v^3 arrays in permuted orders run in tiles of kTile^3: inside a tile every
// cache line touched is used whole and the tiles of the six orders stay in cache (untiled, five of the six orders read
// one element per cache line of a v^3 array that does not fit in L2). f(a, b, c0, c1) does the c of one (a, b) row.
constexpr std::size_t kTile = 16;
template <class F>
inline void for_abc_tiled(std::size_t v, F&& f) {
  for (std::size_t a0 = 0; a0 < v; a0 += kTile)
    for (std::size_t b0 = 0; b0 < v; b0 += kTile)
      for (std::size_t c0 = 0; c0 < v; c0 += kTile) {
        const std::size_t a1 = std::min(v, a0 + kTile), b1 = std::min(v, b0 + kTile), c1 = std::min(v, c0 + kTile);
        for (std::size_t a = a0; a < a1; ++a)
          for (std::size_t b = b0; b < b1; ++b) f(a, b, c0, c1);
      }
}

// W_abc of the occupied triple (i, j, k) into W (v^3; S scratch of v^3): six terms, each two dgemm (v^2 x v x v and
// v x v^2 x o) straight from slices of the stored tensors. ooov [i][j][a][m] = (ia|jm).
// For the permutation (x, y, z) of (i, j, k) and the same permutation (p, q, r) of (a, b, c) a term is
//   sum_f (xp|qf) t2[y][z][f][r]  -  sum_m (xp|ym) t2[m][z][q][r]      (t2[z][m][r][q] = t2[m][z][q][r]),
// the first product written with its axes as (p, q, r) or (r, p, q), the second as (p, q, r) or (q, r, p) (transposed
// operands). With the choices kFirstT / kSecondT the twelve products land in four orders of (a, b, c): abc, acb, bac,
// bca; the products of one order accumulate in one buffer (beta = 1), abc in W itself, each other order in S and then
// added to W in tiles. No product is added back with a strided inner loop.
void triples_w(std::size_t i, std::size_t j, std::size_t k, const Tensor& t2, const double* const* ovvv, const Tensor& ooov,
               std::size_t o, std::size_t v, Vec& S, Vec& W) {
  const std::size_t vv = v * v, ovv = o * vv;
  const std::size_t ijk[3] = {i, j, k};
  using Order = std::array<int, 3>;  // the letters (0 = a, 1 = b, 2 = c) on the axes of a v^3 buffer, slowest first
  static const Order perm[6] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  static const bool kFirstT[6] = {false, false, false, true, true, true}, kSecondT[6] = {false, false, true, false, true, true};
  static const Order orders[4] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}};
  int placed = 0;
  for (const Order& L : orders) {
    double* dst = L == orders[0] ? W.data() : S.data();
    double beta = 0.0;  // the first product into a buffer overwrites it
    for (int n = 0; n < 6; ++n) {
      const Order& p = perm[n];
      const std::size_t x = ijk[p[0]], y = ijk[p[1]], z = ijk[p[2]];
      const Order of = kFirstT[n] ? Order{p[2], p[0], p[1]} : p, os = kSecondT[n] ? Order{p[1], p[2], p[0]} : p;
      if (of == L) {
        const double* tyz = &t2.d[(y * o + z) * vv];  // [f][r]
        if (!kFirstT[n])  // [p q][r] = sum_f (xp|qf) t2[y][z][f][r]
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)vv, (int)v, (int)v, 1.0, ovvv[x], (int)v, tyz, (int)v,
                      beta, dst, (int)v);
        else  // [r][p q]
          cblas_dgemm(CblasRowMajor, CblasTrans, CblasTrans, (int)v, (int)vv, (int)v, 1.0, tyz, (int)v, ovvv[x], (int)v, beta,
                      dst, (int)vv);
        beta = 1.0, ++placed;
      }
      if (os == L) {
        const double* xy = &ooov.d[(x * o + y) * v * o];  // [p][m]
        const double* tz = &t2.d[z * vv];                 // row m: t2[m][z][q][r], leading dimension o v^2
        if (!kSecondT[n])  // [p][q r] -= sum_m (xp|ym) t2[m][z][q][r]
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)v, (int)vv, (int)o, -1.0, xy, (int)o, tz, (int)ovv, beta,
                      dst, (int)vv);
        else  // [q r][p]
          cblas_dgemm(CblasRowMajor, CblasTrans, CblasTrans, (int)vv, (int)v, (int)o, -1.0, tz, (int)ovv, xy, (int)o, beta, dst,
                      (int)v);
        beta = 1.0, ++placed;
      }
    }
    if (dst == W.data()) continue;
    std::size_t s[3];  // strides of a, b, c in S
    s[L[0]] = vv, s[L[1]] = v, s[L[2]] = 1;
    for_abc_tiled(v, [&](std::size_t a, std::size_t b, std::size_t c0, std::size_t c1) {
      const double* src = &S[a * s[0] + b * s[1]];
      double* w = &W[(a * v + b) * v];
      for (std::size_t c = c0; c < c1; ++c) w[c] += src[c * s[2]];
    });
  }
  if (placed != 12) throw std::logic_error("triples_w: product orders do not cover all terms");
}

// (T) with the first occupied index turned to the orbital sum_i c_i |i> (issue #10, local correlation):
//   E_c = 1/3 sum_jk sum_abc (sum_i c_i R_ijk^abc) (sum_i c_i Y_ijk^abc),
//   R = 4 W_abc + W_bca + W_cab - 2 W_acb - 2 W_cba - 2 W_bac,  Y = (W_abc + V_abc) / D_ijk^abc,
// the same summand as triples() below (which sums it over all ordered (i, j, k), using its symmetry). For the rows c
// of an orthogonal matrix the E_c add up to the canonical (T) energy. R and Y are unchanged under the simultaneous swap
// (j b)(k c), so the (k, j) term equals the (j, k) one: j <= k only, j < k counted twice; o^3 / 2 W evaluations.
double triples_central(const Tensor& t1, const Tensor& t2, const Tensor& ovvv, const Tensor& ovoo, const Tensor& ovov,
                       const Vec& eo, const Vec& ev, const Vec& coef, int threads) {
  const std::size_t o = eo.size(), v = ev.size(), vvv = v * v * v;
  const Tensor ooov = tn::permute(ovoo, "iajm", "ijam");
  std::vector<const double*> sl(o);
  for (std::size_t x = 0; x < o; ++x) sl[x] = ovvv.d.data() + x * vvv;
  std::vector<std::pair<std::size_t, std::size_t>> jk;
  for (std::size_t j = 0; j < o; ++j)
    for (std::size_t k = j; k < o; ++k) jk.emplace_back(j, k);
  Vec ejk(jk.size(), 0.0);
  OmpExceptions ex;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    Vec S, W, Rt, Yt;
    ex.run([&] { S.resize(vvv), W.resize(vvv), Rt.resize(vvv), Yt.resize(vvv); });
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t n = 0; n < (std::ptrdiff_t)jk.size(); ++n)
      ex.run([&] {
        const std::size_t j = jk[n].first, k = jk[n].second;
        std::fill(Rt.begin(), Rt.end(), 0.0);
        std::fill(Yt.begin(), Yt.end(), 0.0);
        auto g = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ovov.d[((p * v + a) * o + q) * v + b]; };
        for (std::size_t i = 0; i < o; ++i) {
          const double ci = coef[i];
          if (ci == 0.0) continue;
          triples_w(i, j, k, t2, sl.data(), ooov, o, v, S, W);
          const double dijk = eo[i] + eo[j] + eo[k];
          for_abc_tiled(v, [&](std::size_t a, std::size_t b, std::size_t c0, std::size_t c1) {
            const double gab = g(i, a, j, b), tjb = t1.d[j * v + b], tia = t1.d[i * v + a];
            for (std::size_t c = c0; c < c1; ++c) {
              const double wabc = W[(a * v + b) * v + c];
              const double V = wabc + gab * t1.d[k * v + c] + g(i, a, k, c) * tjb + g(j, b, k, c) * tia;
              const double R = 4 * wabc + W[(b * v + c) * v + a] + W[(c * v + a) * v + b] -
                               2 * (W[(a * v + c) * v + b] + W[(c * v + b) * v + a] + W[(b * v + a) * v + c]);
              Rt[(a * v + b) * v + c] += ci * R;
              Yt[(a * v + b) * v + c] += ci * V / (dijk - ev[a] - ev[b] - ev[c]);
            }
          });
        }
        double e = 0;
        for (std::size_t m = 0; m < vvv; ++m) e += Rt[m] * Yt[m];
        ejk[n] = (j == k ? 1.0 : 2.0) * e;
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  double e = 0;
  for (double x : ejk) e += x;
  return e / 3.0;
}

// (T), see the top of the file. One (i <= j <= k) triple per task: W from triples_w, then the v^3 sum.
// ovvv for (T): the tensor in memory (`mem`), or read from disk, `block` rows of the occupied index at a time
// (`rows(k0, nk, dst)` writes rows k0 .. k0+nk-1, nk v^3 doubles).
struct OvvvRows {
  const Tensor* mem = nullptr;
  std::function<void(std::size_t, std::size_t, double*)> rows;
  std::size_t block = 1;
};

double triples(const Tensor& t1, const Tensor& t2, const OvvvRows& ovvv, const Tensor& ovoo, const Tensor& ovov,
               const Vec& eo, const Vec& ev, int threads) {
  const std::size_t o = eo.size(), v = ev.size(), vvv = v * v * v;
  const Tensor ooov = tn::permute(ovoo, "iajm", "ijam");  // [i][j][a][m] = (ia|jm)
  struct Triple {
    std::size_t i, j, k;
  };
  // the sum over the given triples, each weighted by its number of distinct orderings; sl[x]: the ovvv row of x
  auto run = [&](const std::vector<Triple>& tr, const double* const* sl) {
    Vec et(tr.size(), 0.0);  // per triple, summed in a fixed order afterwards
    OmpExceptions ex;
    const int nt = threads > 0 ? threads : omp_get_max_threads();
    blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
    {
      const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
      Vec S, W;
      ex.run([&] { S.resize(vvv), W.resize(vvv); });
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t n = 0; n < (std::ptrdiff_t)tr.size(); ++n)
        ex.run([&] {
          const std::size_t i = tr[n].i, j = tr[n].j, k = tr[n].k;
          triples_w(i, j, k, t2, sl, ooov, o, v, S, W);
          const double dijk = eo[i] + eo[j] + eo[k];
          auto g = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ovov.d[((p * v + a) * o + q) * v + b]; };
          double e = 0;
          for_abc_tiled(v, [&](std::size_t a, std::size_t b, std::size_t c0, std::size_t c1) {
            const double gab = g(i, a, j, b), tjb = t1.d[j * v + b], tia = t1.d[i * v + a];
            for (std::size_t c = c0; c < c1; ++c) {
              const double wabc = W[(a * v + b) * v + c];
              const double V = wabc + gab * t1.d[k * v + c] + g(i, a, k, c) * tjb + g(j, b, k, c) * tia;
              const double R = 4 * wabc + W[(b * v + c) * v + a] + W[(c * v + a) * v + b] -
                               2 * (W[(a * v + c) * v + b] + W[(c * v + b) * v + a] + W[(b * v + a) * v + c]);
              e += R * V / (dijk - ev[a] - ev[b] - ev[c]);
            }
          });
          et[n] = (i == k ? 1.0 : (i == j || j == k) ? 3.0 : 6.0) * e;  // number of distinct orderings of (i, j, k)
        });
      blas::set_num_threads_local(saved);
    }
    ex.rethrow();
    double e = 0;
    for (double x : et) e += x;
    return e;
  };
  if (ovvv.mem) {
    std::vector<const double*> sl(o);
    for (std::size_t x = 0; x < o; ++x) sl[x] = ovvv.mem->d.data() + x * vvv;
    std::vector<Triple> tr;
    for (std::size_t i = 0; i < o; ++i)
      for (std::size_t j = i; j < o; ++j)
        for (std::size_t k = j; k < o; ++k) tr.push_back({i, j, k});
    return run(tr, sl.data()) / 3.0;
  }
  // on disk: occupied blocks I <= J <= K, their rows loaded, the triples i <= j <= k with i in I, j in J, k in K
  // blocks of at least (24 threads)^(1/3) orbitals, so that a block triple has a few triples per thread (benchmark: one
  // or two orbitals per block left most threads idle); this may take more than the budget asked for
  const int nthr = threads > 0 ? threads : omp_get_max_threads();
  const std::size_t busy = static_cast<std::size_t>(std::ceil(std::cbrt(24.0 * nthr)));
  const std::size_t b = std::clamp<std::size_t>(std::max(ovvv.block, busy), 1, std::max<std::size_t>(o, 1)), nb = (o + b - 1) / b;
  std::array<Vec, 3> buf;
  double e = 0;
  for (std::size_t I = 0; I < nb; ++I)
    for (std::size_t J = I; J < nb; ++J)
      for (std::size_t K = J; K < nb; ++K) {
        std::vector<const double*> sl(o, nullptr);
        const std::size_t blk[3] = {I, J, K};
        for (int s = 0; s < 3; ++s) {
          const std::size_t k0 = blk[s] * b, nk = std::min(b, o - k0);
          if (sl[k0]) continue;  // the same block as an earlier slot
          buf[s].resize(nk * vvv);
          {
            Timer tm("cc_triples_read");
            ovvv.rows(k0, nk, buf[s].data());
          }
          for (std::size_t x = 0; x < nk; ++x) sl[k0 + x] = buf[s].data() + x * vvv;
        }
        std::vector<Triple> tr;
        for (std::size_t i = I * b; i < std::min(o, (I + 1) * b); ++i)
          for (std::size_t j = std::max(i, J * b); j < std::min(o, (J + 1) * b); ++j)
            for (std::size_t k = std::max(j, K * b); k < std::min(o, (K + 1) * b); ++k) tr.push_back({i, j, k});
        if (!tr.empty()) e += run(tr, sl.data());
      }
  return e / 3.0;
}

// ---- CCSD(T) density: derivatives of the (T) energy above ----
// Over all ordered (i, j, k): E = 1/3 sum_ijk <P(W), Y>, Y = (W + V)/D, with P(X)_abc = 4 X_abc + X_bca + X_cab
// - 2 X_acb - 2 X_cba - 2 X_bac (R above; self-adjoint over abc). With t~ = P(W)/D:
//   dE = <dW, X> + 1/3 <dV, t~>,   X = (P(Y) + t~)/3,
// W, V, t~, Y and X unchanged under the simultaneous permutations of (ia)(jb)(kc), so the functional of an ordered
// triple is the same for all its orderings: the sums run over i <= j <= k, weighted by the number of distinct
// orderings (as triples()). dW is the adjoint of triples_w; dV = (ia|jb) dt_kc + (ia|kc) dt_jb + (jb|kc) dt_ia plus
// the disconnected f_ov term of the spin-orbital formula, f_kc t_ij^ab + f_jb t_ik^ac + f_ia t_jk^bc (f_ov is zero
// here: its derivative only). Fock blocks (cc.cpp above triples_energy): the orbital-invariant (T) is
// 1/3 <P(W)| Dt^-1 |W + V>, so with the three slots equal by the symmetry
//   dE/df_il = - sum_{jk abc} t~^{ijk}_abc Y^{ljk}_abc,   dE/df_ad = + sum_{ijk bc} t~^{ijk}_abc Y^{ijk}_dbc,
// whose diagonals are the derivatives of the canonical formula with respect to e_i and e_a. The vv block comes with
// the loop over i <= j <= k; the oo block pairs the triples (i, j, k), (l, j, k) and takes a second loop over (j <= k,
// every i): over t~ and Y kept from the first loop (2 v^3 doubles per triple) when they fit keep_bytes, else recomputed
// there, and then the first loop's work is done in that loop too (at i <= j), so each triple is built three times.

// t~ = P(W)/D into Tt and Y = (W + V)/D into Yt of the ordered triple (i, j, k) (W from triples_w, S scratch); returns
// the summand of triples(), sum_abc R V / D with its arithmetic
double triple_tY(std::size_t i, std::size_t j, std::size_t k, const Tensor& t1, const Tensor& t2, const double* const* sl,
                 const Tensor& ooov, const Tensor& ovov, const Vec& eo, const Vec& ev, Vec& S, Vec& W, double* Tt, double* Yt) {
  const std::size_t o = eo.size(), v = ev.size();
  triples_w(i, j, k, t2, sl, ooov, o, v, S, W);
  const double dijk = eo[i] + eo[j] + eo[k];
  auto g = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ovov.d[((p * v + a) * o + q) * v + b]; };
  double e = 0;
  for_abc_tiled(v, [&](std::size_t a, std::size_t b, std::size_t c0, std::size_t c1) {
    const double gab = g(i, a, j, b), tjb = t1.d[j * v + b], tia = t1.d[i * v + a];
    for (std::size_t c = c0; c < c1; ++c) {
      const double wabc = W[(a * v + b) * v + c];
      const double V = wabc + gab * t1.d[k * v + c] + g(i, a, k, c) * tjb + g(j, b, k, c) * tia;
      const double R = 4 * wabc + W[(b * v + c) * v + a] + W[(c * v + a) * v + b] -
                       2 * (W[(a * v + c) * v + b] + W[(c * v + b) * v + a] + W[(b * v + a) * v + c]);
      const double d = dijk - ev[a] - ev[b] - ev[c];
      e += R * V / d;
      Tt[(a * v + b) * v + c] = R / d;
      Yt[(a * v + b) * v + c] = V / d;
    }
  });
  return e;
}

// G2 += (dW/dt2)^T X for the ordered triple (i, j, k): the adjoint of triples_w in t2 (every element independent, as
// the tape takes t2). Per term of triples_w (permutation n: (x, y, z) of (i, j, k), the same (p, q, r) of (a, b, c)),
// Xp [p][q][r] = X in that letter order, then
//   G2 [y][z][f][r] += sum_pq (xp|qf) Xp [p q][r],   G2 [m][z][q][r] -= sum_p (xp|ym) Xp [p][q r].
// With Gvvv / Gooov (relaxed density) also the adjoint in the integrals (ovvv [x][p][q][f] = (xp|qf), ooov [x][y][p][m]
// = (xp|ym)):
//   Gvvv [x][p q][f] += sum_r Xp [p q][r] t2[y][z][f][r],   Gooov [x][y][p][m] -= sum_qr Xp [p][q r] t2[m][z][q][r].
void triples_w_adjoint(std::size_t i, std::size_t j, std::size_t k, const Vec& X, const double* const* ovvv, const Tensor& ooov,
                       std::size_t o, std::size_t v, Vec& Xp, double* G2, const Tensor* t2 = nullptr, double* Gvvv = nullptr,
                       double* Gooov = nullptr) {
  const std::size_t vv = v * v;
  const std::size_t ijk[3] = {i, j, k}, stride[3] = {vv, v, 1};
  static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  for (const auto& p : perm) {
    const std::size_t x = ijk[p[0]], y = ijk[p[1]], z = ijk[p[2]];
    const std::size_t s0 = stride[p[0]], s1 = stride[p[1]], s2 = stride[p[2]];
    for (std::size_t u = 0; u < v; ++u)
      for (std::size_t w = 0; w < v; ++w) {
        const double* src = &X[u * s0 + w * s1];
        double* dst = &Xp[(u * v + w) * v];
        for (std::size_t r = 0; r < v; ++r) dst[r] = src[r * s2];
      }
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)v, (int)v, (int)vv, 1.0, ovvv[x], (int)v, Xp.data(), (int)v, 1.0,
                G2 + (y * o + z) * vv, (int)v);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)o, (int)vv, (int)v, -1.0, &ooov.d[(x * o + y) * v * o], (int)o, Xp.data(),
                (int)vv, 1.0, G2 + z * vv, (int)(o * vv));
    if (Gvvv)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)vv, (int)v, (int)v, 1.0, Xp.data(), (int)v, &t2->d[(y * o + z) * vv],
                  (int)v, 1.0, Gvvv + x * vv * v, (int)v);
    if (Gooov)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)v, (int)o, (int)vv, -1.0, Xp.data(), (int)vv, &t2->d[z * vv],
                  (int)(o * vv), 1.0, Gooov + (x * o + y) * v * o, (int)o);
  }
}

}  // namespace

namespace ccdetail {

double triples_closed_shell_grad(const Tensor& t1, const Tensor& t2, const Tensor& ovvv, const Tensor& ovoo, const Tensor& ovov,
                                 const Vec& eo, const Vec& ev, int threads, ClosedShellTriplesGrad& grad) {
  const std::size_t o = eo.size(), v = ev.size(), vv = v * v, vvv = v * vv;
  const Tensor ooov = tn::permute(ovoo, "iajm", "ijam");  // [i][j][a][m] = (ia|jm)
  std::vector<const double*> sl(o);
  for (std::size_t x = 0; x < o; ++x) sl[x] = ovvv.d.data() + x * vvv;
  const bool blocks = grad.fock_blocks, ints = grad.ints;
  grad.t1 = tn::make(t1.dim), grad.t2 = tn::make(t2.dim), grad.fov = tn::make(t1.dim);
  grad.foo = tn::make({o, o}), grad.fvv = tn::make({v, v});
  // relaxed density: dE/d(ia|bc) and dE/d(ia|jb) in place, dE/d(ia|jm) in the layout of ooov (turned at the end)
  Tensor gooov;
  grad.ovvv = ints ? tn::make(ovvv.dim) : Tensor{}, grad.ovov = ints ? tn::make(ovov.dim) : Tensor{}, grad.ovoo = Tensor{};
  if (ints) gooov = tn::make(ooov.dim);

  struct Triple {
    std::size_t i, j, k;
  };
  std::vector<Triple> tr;
  std::vector<std::size_t> id(o * o * o, 0);  // position of the triple i <= j <= k in tr (and among the kept ones)
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = i; j < o; ++j)
      for (std::size_t k = j; k < o; ++k) id[(i * o + j) * o + k] = tr.size(), tr.push_back({i, j, k});
  const std::size_t ntri = tr.size();

  // t~ and Y of every triple kept for the oo pass when they fit keep_bytes less this function's own buffers (ooov,
  // the derivative tensors, the rows of one pair of the oo pass and the first thread's scratch); otherwise the oo pass
  // recomputes them and does the work of the first loop as well, at the triples i <= j <= k it meets (fused: one W
  // build per triple fewer)
  const double scratch = 8.0 * 6 * double(vvv);  // S, W, Tt, Yt, X, Xp
  const double acc = 8.0 * double(t2.d.size() + 2 * t1.d.size() + vv + o) +
                     (ints ? 8.0 * double(ovvv.d.size() + ooov.d.size() + ovov.d.size()) : 0.0);
  const double pair_bytes = 16.0 * double(o * vvv);
  const double own = 8.0 * double(ooov.d.size()) + acc + scratch + (blocks ? pair_bytes : 0.0);
  const double need = 16.0 * double(ntri) * double(vvv);
  const bool keep = blocks && need + own <= grad.keep_bytes, fused = blocks && !keep;
  const double rest = grad.keep_bytes - own - (keep ? need : 0.0);
  grad.kept = keep;
  if (blocks && !keep && grad.verbose)
    std::printf("     (T) density: the triples need %.0f MB, more than memory_mb leaves: recomputed for the occupied block\n",
                need / 1048576.0);
  Vec Tk(keep ? ntri * vvv : 0), Yk(keep ? ntri * vvv : 0);

  // The derivative sums of the first loop's work: one set per thread (as many threads as keep_bytes leaves room for),
  // added in thread order at the end; the first thread's are grad's own tensors. Threads take the tasks in static round
  // robin, so the sums do not depend on timing.
  const int nt_all = threads > 0 ? threads : omp_get_max_threads();
  int nt = nt_all;
  if (std::isfinite(grad.keep_bytes)) nt = static_cast<int>(std::clamp(1.0 + std::floor(std::max(rest, 0.0) / (acc + scratch)), 1.0, double(nt)));
  grad.threads_used = nt;
  if (nt < nt_all && grad.verbose)
    std::printf("     (T) density: memory_mb leaves room for %d of %d threads (each further one holds %.0f MB)\n", nt, nt_all,
                (acc + scratch) / 1048576.0);
  struct Sums {
    Tensor t1, t2, fov, fvv, ovvv, ooov, ovov;
    Vec eo;
  };
  std::vector<Sums> extra(static_cast<std::size_t>(nt > 1 ? nt - 1 : 0));
  Vec geo(o, 0.0);  // dE/de_i (canonical formula, without the oo pass)
  Vec et(ntri, 0.0);
  struct Out {  // where a thread adds (the integral ones null without grad.ints)
    Tensor *t1, *t2, *fov, *fvv, *ovvv, *ooov, *ovov;
    Vec* eo;
  };
  auto out_of = [&](int me) {
    if (me == 0) return Out{&grad.t1, &grad.t2, &grad.fov, &grad.fvv, ints ? &grad.ovvv : nullptr, ints ? &gooov : nullptr,
                            ints ? &grad.ovov : nullptr, &geo};
    Sums& a = extra[static_cast<std::size_t>(me - 1)];
    if (a.t1.d.empty()) {
      a.t1 = tn::make(t1.dim), a.t2 = tn::make(t2.dim), a.fov = tn::make(t1.dim), a.fvv = tn::make({v, v}), a.eo.assign(o, 0.0);
      if (ints) a.ovvv = tn::make(ovvv.dim), a.ooov = tn::make(ooov.dim), a.ovov = tn::make(ovov.dim);
    }
    return Out{&a.t1, &a.t2, &a.fov, &a.fvv, ints ? &a.ovvv : nullptr, ints ? &a.ooov : nullptr, ints ? &a.ovov : nullptr, &a.eo};
  };
  // the first loop's work for the triple n = (i <= j <= k) from its t~ (Tt) and Y (Yt): the energy summand e, the
  // derivatives in t1, t2, f_ia, the vv block and the oo diagonal; X, Xp scratch of v^3
  auto unique_work = [&](std::size_t n, double e, const double* Tt, const double* Yt, Vec& X, Vec& Xp, const Out& g) {
    const std::size_t i = tr[n].i, j = tr[n].j, k = tr[n].k;
    const double mult = i == k ? 1.0 : (i == j || j == k) ? 3.0 : 6.0, f3 = mult / 3.0;
    et[n] = mult * e;
    // X = mult (P(Y) + t~)/3 into the adjoint of triples_w
    for_abc_tiled(v, [&](std::size_t a, std::size_t b, std::size_t c0, std::size_t c1) {
      for (std::size_t c = c0; c < c1; ++c) {
        const double P = 4 * Yt[(a * v + b) * v + c] + Yt[(b * v + c) * v + a] + Yt[(c * v + a) * v + b] -
                         2 * (Yt[(a * v + c) * v + b] + Yt[(c * v + b) * v + a] + Yt[(b * v + a) * v + c]);
        X[(a * v + b) * v + c] = f3 * (P + Tt[(a * v + b) * v + c]);
      }
    });
    triples_w_adjoint(i, j, k, X, sl.data(), ooov, o, v, Xp, g.t2->d.data(), &t2, g.ovvv ? g.ovvv->d.data() : nullptr,
                      g.ooov ? g.ooov->d.data() : nullptr);
    // V: t1 and f_ia; relaxed density also (ia|jb), (ia|kc), (jb|kc)
    auto gi = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ovov.d[((p * v + a) * o + q) * v + b]; };
    auto at = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ((p * v + a) * o + q) * v + b; };
    const double* tij = &t2.d[(i * o + j) * vv];
    const double* tik = &t2.d[(i * o + k) * vv];
    const double* tjk = &t2.d[(j * o + k) * vv];
    double* g1 = g.t1->d.data();
    double* gf = g.fov->d.data();
    double* gg = g.ovov ? g.ovov->d.data() : nullptr;
    const double* u1 = t1.d.data();
    double s = 0;
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) {
        const double gab = gi(i, a, j, b);
        double sa = 0, sa_f = 0, sb = 0, sb_f = 0, sg = 0;
        for (std::size_t c = 0; c < v; ++c) {
          const double tt = f3 * Tt[(a * v + b) * v + c];
          s += Tt[(a * v + b) * v + c] * Yt[(a * v + b) * v + c];
          g1[k * v + c] += tt * gab;
          gf[k * v + c] += tt * tij[a * v + b];
          sb += tt * gi(i, a, k, c), sb_f += tt * tik[a * v + c];
          sa += tt * gi(j, b, k, c), sa_f += tt * tjk[b * v + c];
          if (gg) {
            sg += tt * u1[k * v + c];
            gg[at(i, a, k, c)] += tt * u1[j * v + b];
            gg[at(j, b, k, c)] += tt * u1[i * v + a];
          }
        }
        g1[j * v + b] += sb, gf[j * v + b] += sb_f;
        g1[i * v + a] += sa, gf[i * v + a] += sa_f;
        if (gg) gg[at(i, a, j, b)] += sg;
      }
    // vv block: the three slots, sum_bc t~_abc Y_dbc + sum_bc t~_bac Y_bdc + sum_bc t~_bca Y_bcd
    double* gv = g.fvv->d.data();
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)v, (int)v, (int)vv, f3, Tt, (int)vv, Yt, (int)vv, 1.0, gv, (int)v);
    for (std::size_t b = 0; b < v; ++b)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)v, (int)v, (int)v, f3, Tt + b * vv, (int)v, Yt + b * vv, (int)v, 1.0, gv,
                  (int)v);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)v, (int)v, (int)vv, f3, Tt, (int)v, Yt, (int)v, 1.0, gv, (int)v);
    // oo diagonal (canonical formula): - <t~, Y> for each slot
    Vec& ge = *g.eo;
    ge[i] -= f3 * s, ge[j] -= f3 * s, ge[k] -= f3 * s;
  };

  auto reduce = [&] {  // the further threads' sums into grad's, in thread order
    for (Sums& a : extra) {
      if (a.t1.d.empty()) continue;
      for (std::size_t m = 0; m < a.t1.d.size(); ++m) grad.t1.d[m] += a.t1.d[m], grad.fov.d[m] += a.fov.d[m];
      for (std::size_t m = 0; m < a.t2.d.size(); ++m) grad.t2.d[m] += a.t2.d[m];
      for (std::size_t m = 0; m < a.fvv.d.size(); ++m) grad.fvv.d[m] += a.fvv.d[m];
      for (std::size_t m = 0; m < o; ++m) geo[m] += a.eo[m];
      if (ints) {
        for (std::size_t m = 0; m < a.ovvv.d.size(); ++m) grad.ovvv.d[m] += a.ovvv.d[m];
        for (std::size_t m = 0; m < a.ooov.d.size(); ++m) gooov.d[m] += a.ooov.d[m];
        for (std::size_t m = 0; m < a.ovov.d.size(); ++m) grad.ovov.d[m] += a.ovov.d[m];
      }
      a = Sums{};  // each further thread's copies go as soon as they are added
    }
    std::vector<Sums>().swap(extra);
  };

  if (!fused) {  // first loop: one triple per task
    OmpExceptions ex;
    blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
    {
      const int saved = blas::set_num_threads_local(1);
      Out g{};
      Vec S, W, Tt, Yt, X, Xp;
      ex.run([&] {
        g = out_of(omp_get_thread_num());
        S.resize(vvv), W.resize(vvv), Tt.resize(vvv), Yt.resize(vvv), X.resize(vvv), Xp.resize(vvv);
      });
#pragma omp for schedule(static, 1)
      for (std::ptrdiff_t n = 0; n < (std::ptrdiff_t)ntri; ++n)
        ex.run([&] {
          const std::size_t i = tr[n].i, j = tr[n].j, k = tr[n].k;
          const double e = triple_tY(i, j, k, t1, t2, sl.data(), ooov, ovov, eo, ev, S, W, Tt.data(), Yt.data());
          if (keep) {
            std::copy(Tt.begin(), Tt.end(), Tk.begin() + n * vvv);
            std::copy(Yt.begin(), Yt.end(), Yk.begin() + n * vvv);
          }
          unique_work(static_cast<std::size_t>(n), e, Tt.data(), Yt.data(), X, Xp, g);
        });
      blas::set_num_threads_local(saved);
    }
    ex.rethrow();
    reduce();
    // the threads' sums and scratch went back to their malloc arenas, which glibc keeps: the oo pass's rows are planned
    // within keep_bytes without them (measured: CH3CHO def2-TZVP, memory_mb 8000, 0.6 GB more at that pass)
    ccrelax::trim_heap();
  }

  if (blocks) {
    // oo block: per pair j <= k (the pair (k, j) gives the same), t~ and Y of (i, j, k) for every i, kept or recomputed
    // (fused: and the first loop's work where i <= j). Pairs in batches, so that the tasks (pair, i) outnumber the
    // threads (o alone may not): twice the threads (fused, in static round robin over tasks of two sizes: eight times),
    // as many as keep_bytes leaves (one pair counted in `own`); every task writes its own rows, the products are added
    // pair by pair in order.
    Timer tm("cc_triples_oo");
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t k = j; k < o; ++k) pairs.emplace_back(j, k);
    const int ntoo = fused ? nt : nt_all;
    std::size_t nb = std::max<std::size_t>(1, ((fused ? 8 : 2) * static_cast<std::size_t>(ntoo) + o - 1) / o);
    if (std::isfinite(grad.keep_bytes)) {  // fused: the further threads' sums are held during this pass
      const double left = rest - (fused ? double(nt - 1) * (acc + scratch) : 0.0);
      nb = std::min<std::size_t>(nb, 1 + static_cast<std::size_t>(std::max(left, 0.0) / pair_bytes));
    }
    nb = std::min(nb, pairs.size());
    Vec TT(nb * o * vvv), YY(nb * o * vvv);
    for (std::size_t p0 = 0; p0 < pairs.size(); p0 += nb) {
      const std::size_t np = std::min(nb, pairs.size() - p0);
      OmpExceptions ex;
      {
        blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(ntoo)
        {
          const int saved = blas::set_num_threads_local(1);
          Out g{};
          Vec S, W, X, Xp;
          if (fused)
            ex.run([&] {
              g = out_of(omp_get_thread_num());
              S.resize(vvv), W.resize(vvv), X.resize(vvv), Xp.resize(vvv);
            });
          auto task = [&](std::size_t t) {
            const std::size_t q = t / o, i = t % o;
            const std::size_t j = pairs[p0 + q].first, k = pairs[p0 + q].second;
            double *tt = &TT[(q * o + i) * vvv], *yy = &YY[(q * o + i) * vvv];
            if (fused) {
              const double e = triple_tY(i, j, k, t1, t2, sl.data(), ooov, ovov, eo, ev, S, W, tt, yy);
              if (i <= j) unique_work(id[(i * o + j) * o + k], e, tt, yy, X, Xp, g);
              return;
            }
            // the kept triple, sorted; its slot m holds the slot s[m].second of (i, j, k)
            std::array<std::pair<std::size_t, int>, 3> s = {{{i, 0}, {j, 1}, {k, 2}}};
            std::sort(s.begin(), s.end());
            std::size_t st[3];
            const std::size_t stride[3] = {vv, v, 1};
            for (int m = 0; m < 3; ++m) st[s[m].second] = stride[m];
            const std::size_t at = id[(s[0].first * o + s[1].first) * o + s[2].first] * vvv;
            for (std::size_t a = 0; a < v; ++a)
              for (std::size_t b = 0; b < v; ++b) {
                const std::size_t base = at + a * st[0] + b * st[1];
                for (std::size_t c = 0; c < v; ++c) {
                  tt[(a * v + b) * v + c] = Tk[base + c * st[2]];
                  yy[(a * v + b) * v + c] = Yk[base + c * st[2]];
                }
              }
          };
          if (fused) {
#pragma omp for schedule(static, 1)
            for (std::ptrdiff_t t = 0; t < (std::ptrdiff_t)(np * o); ++t) ex.run([&] { task(static_cast<std::size_t>(t)); });
          } else {
#pragma omp for schedule(dynamic, 1)
            for (std::ptrdiff_t t = 0; t < (std::ptrdiff_t)(np * o); ++t) ex.run([&] { task(static_cast<std::size_t>(t)); });
          }
          blas::set_num_threads_local(saved);
        }
      }
      ex.rethrow();
      for (std::size_t q = 0; q < np; ++q)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)o, (int)o, (int)vvv,
                    pairs[p0 + q].first < pairs[p0 + q].second ? -2.0 : -1.0, &TT[q * o * vvv], (int)vvv, &YY[q * o * vvv], (int)vvv,
                    1.0, grad.foo.d.data(), (int)o);
    }
  }

  reduce();  // fused (the others did it after the first loop)
  double e = 0;
  for (double x : et) e += x;
  if (!blocks) {  // the canonical formula: diagonal elements (denominator) only
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t d = 0; d < v; ++d)
        if (a != d) grad.fvv.d[a * v + d] = 0.0;
    for (std::size_t m = 0; m < o; ++m) grad.foo.d[m * o + m] = geo[m];
  }
  if (ints) grad.ovoo = tn::permute(gooov, "ijam", "iajm");  // [i][a][j][m] = dE/d(ia|jm)
  return e / 3.0;
}

}  // namespace ccdetail

namespace {

// The tape constants from the integral blocks: block("ovvo") etc. gives (pq|rs) with p, q, r, s in the active occupied
// ('o', no of them) or virtual ('v', nv) orbitals as a tensor [p][q][r][s]; vvvv applies (ac|bd) (see Consts). foo
// (no x no) and fvv (nv x nv) are the Fock blocks, f_ov is zero.
// s_ovvv: (ia|bc) in slices of i, not held whole (then block("ovvv") is not called).
Consts load_constants(Tape& T, const std::function<Tensor(const char*)>& block, std::function<Tensor(const Tensor&)> vvvv,
                      std::size_t no, std::size_t nv, Tensor foo, Tensor fvv, std::shared_ptr<const Streamed> s_ovvv = nullptr) {
  Consts c;
  // 2 A - A with two axes swapped
  auto two_minus = [](const Tensor& A, const char* from, const char* to) {
    Tensor X = tn::permute(A, from, to);
    const std::ptrdiff_t n = (std::ptrdiff_t)X.d.size();  // threaded: made again for every slice of a streamed (ia|bc)
#pragma omp parallel for schedule(static) if (n >= 262144)
    for (std::ptrdiff_t m = 0; m < n; ++m) X.d[m] = 2 * A.d[m] - X.d[m];
    return X;
  };
  c.foo = T.leaf(std::move(foo));
  c.fvv = T.leaf(std::move(fvv));
  c.fov = T.leaf(tn::make({no, nv}));
  c.f1 = T.leaf(tn::make({no, nv}));
  {
    const Tensor ovov = block("ovov"), oovv = block("oovv"), ovvo = block("ovvo"), ovoo = block("ovoo");
    c.wovov = T.leaf(two_minus(ovov, "kdlc", "kcld"), false);
    if (s_ovvv) {  // both in slices of k; wovvv made per slice
      c.s_ovvv = s_ovvv;
      c.ovvv = T.stream_leaf(s_ovvv);
      c.wovvv = T.stream_leaf(std::make_shared<const Streamed>(Streamed{
          s_ovvv->dim, {}, s_ovvv->batch, s_ovvv, [two_minus](const Tensor& s) { return two_minus(s, "kcad", "kdac"); }}));
    } else {
      const Tensor ovvv = block("ovvv");
      c.wovvv = T.leaf(two_minus(ovvv, "kcad", "kdac"), false);
      c.ovvv = T.leaf(ovvv, false);
    }
    c.wovoo = T.leaf(two_minus(ovoo, "kcli", "lcki"), false);
    c.voov = T.leaf(tn::permute(ovvo, "kcai", "akic"), false);
    c.vovo = T.leaf(tn::permute(oovv, "kiac", "akci"), false);
    c.src = T.leaf(tn::permute(ovov, "iajb", "ijab"), false);
    c.ovov = T.leaf(ovov, false), c.oovv = T.leaf(oovv, false), c.ovvo = T.leaf(ovvo, false);
    c.ovoo = T.leaf(ovoo, false);
  }
  c.oooo = T.leaf(tn::permute(block("oooo"), "kilj", "klij"), false);
  c.vvvv = std::move(vvvv);
  return c;
}

// The same from all (pq|rs) over n orbitals (row-major n^4): active occupied orbitals off_o .. off_o+no-1, virtual
// orbitals off_v .. off_v+nv-1; vvvv held in memory.
Consts load_constants(Tape& T, const Vec& g, std::size_t n, std::size_t off_o, std::size_t no, std::size_t off_v, std::size_t nv,
                      Tensor foo, Tensor fvv) {
  auto block = [&](const char* types) {
    std::size_t off[4], dim[4];
    for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? off_o : off_v, dim[k] = types[k] == 'o' ? no : nv;
    Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
    std::size_t idx = 0;
    for (std::size_t p = 0; p < dim[0]; ++p)
      for (std::size_t q = 0; q < dim[1]; ++q)
        for (std::size_t r = 0; r < dim[2]; ++r) {
          const double* row = &g[(((off[0] + p) * n + off[1] + q) * n + off[2] + r) * n + off[3]];
          for (std::size_t s = 0; s < dim[3]; ++s) t.d[idx++] = row[s];
        }
    return t;
  };
  auto U = std::make_shared<UniqueVvvv>(nv);
  U->fill([&](std::size_t p, std::size_t q) { return &g[(((off_v + p) * n + off_v + q) * n + off_v) * n + off_v]; }, n);
  Consts c = load_constants(T, block, unique_map(std::move(U), true), no, nv, std::move(foo), std::move(fvv));
  c.vvvv_bytes = ladder::kept_bytes(nv);
  return c;
}

// (ia|bc) packed in memory: [i][a][b <= c], the pairs in the order tri(c) + b; o v^3 / 2 doubles
double ovvv_packed_bytes(std::size_t no, std::size_t nv) {
  return 8 * static_cast<double>(no) * static_cast<double>(nv) * static_cast<double>(tri(nv));
}
// what a pass through the packed (ia|bc) holds per row i, in v^3: the row, its 2A - A form and the products' permuted copies
constexpr double kOvvvSlices = 4;

std::shared_ptr<const Streamed> ovvv_stream(std::shared_ptr<const Vec> packed, std::size_t no, std::size_t nv, std::size_t batch) {
  auto slices = [packed = std::move(packed), nv](std::size_t k0, std::size_t nk) {
    Tensor t{{nk, nv, nv, nv}, tn::take(nk * nv * nv * nv, false)};
    const std::size_t np = tri(nv);
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t ka = 0; ka < (std::ptrdiff_t)(nk * nv); ++ka) {
      unpack_pairs(packed->data() + (k0 * nv + (std::size_t)ka) * np, nv, t.d.data() + (std::size_t)ka * nv * nv, nv);
    }
    return t;
  };
  return std::make_shared<const Streamed>(Streamed{{no, nv, nv, nv}, slices, batch, nullptr, {}});
}

// (ij|ab) and, where asked for, the packed (ia|bc) and the unique (ac|bd) from one half transform (half_packed)
struct VVBlocks {
  Tensor oovv;
  std::shared_ptr<Vec> ovvv;
  std::shared_ptr<UniqueVvvv> vvvv;
};
VVBlocks vv_blocks(const MOSource& source, const Matrix& Co, const Matrix& Cv, const Matrix& Ca, bool ovvv, bool vvvv, double stage_bytes) {
  const std::size_t no = Co.cols, nv = Cv.cols, np = tri(nv);
  VVBlocks out;
  Vec oo(no * no * np, 0.0);  // [i][j][a <= b]
  if (ovvv) out.ovvv = std::make_shared<Vec>(no * nv * np, 0.0);
  std::vector<HalfTarget> to(no);
  for (std::size_t i = 0; i < no; ++i) {
    to[i] = {nv, {{&Co, no, oo.data() + i * no * np}}};
    if (ovvv) to[i].to.push_back({&Cv, nv, out.ovvv->data() + i * nv * np});
  }
  if (vvvv) {
    out.vvvv = std::make_shared<UniqueVvvv>(nv);
    for (const HalfTarget& t : out.vvvv->targets(Cv)) to.push_back(t);
  }
  half_packed(source, vvvv ? Ca : Co, Cv, to, stage_bytes);
  out.oovv = tn::make({no, no, nv, nv});
  for (std::size_t ij = 0; ij < no * no; ++ij) unpack_pairs(oo.data() + ij * np, nv, out.oovv.d.data() + ij * nv * nv, nv);
  return out;
}

// Jacobi denominators from the diagonal orbital energies eo (no) and ev (nv).
void denominators(const Vec& eo, const Vec& ev, Vec& D1, Vec& D2) {
  const std::size_t no = eo.size(), nv = ev.size();
  D1.assign(no * nv, 0.0), D2.assign(no * no * nv * nv, 0.0);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      D1[i * nv + a] = eo[i] - ev[a];
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t b = 0; b < nv; ++b) D2[((i * no + j) * nv + a) * nv + b] = eo[i] + eo[j] - ev[a] - ev[b];
    }
}

struct Amplitudes {
  Tensor t1, t2;
  int a1 = 0, a2 = 0;  // their tape variables in the last recorded residual
  Res out{};
  double e = 0;
  int iterations = 0;
};

// Jacobi + DIIS on the amplitude equations, starting from t1 = 0, t2 = MP2. Every residual is a tape pass that gives
// each intermediate back after its last read (Tape::begin_pass), so an iteration holds a few intermediates at a time
// instead of all of them. record (Lambda follows): the passes are recorded and keep the values a backward step reads,
// so the tape ends with the residual at the converged amplitudes, as release_unread_values would leave it.
// diis_dir: the DIIS history on disk there (Diis::disk_dir). planned: called before the first pass with the most bytes
// of intermediates a pass holds at once (Tape::planned_peak_bytes; for the pool's cap)
Amplitudes solve_amplitudes(Tape& T, const Consts& c, std::size_t base, const Vec& D1, const Vec& D2, std::size_t no,
                            std::size_t nv, const CCOptions& opt, bool record, std::optional<std::string> diis_dir = std::nullopt,
                            const std::function<void(double)>& planned = {}) {
  Amplitudes r;
  r.t1 = tn::make({no, nv}), r.t2 = T.v[c.src];
  Tensor &t1 = r.t1, &t2 = r.t2;
  for (std::size_t m = 0; m < t2.d.size(); ++m) t2.d[m] /= D2[m];
  Timer tm("cc_amplitudes");
  ccdetail::Diis diis;
  diis.disk_dir = diis_dir;
  double eprev = 0;
  bool ok = false;
  // the residual's structure once, nothing computed: how often each intermediate is read
  T.reset(base);
  T.begin_plan();
  {
    const int p1 = T.leaf(Tensor{t1.dim, {}}), p2 = T.leaf(Tensor{t2.dim, {}});
    const Res p = residual(T, c, p1, p2);
    T.end_plan({p.E, p.Om1, p.Om2});
  }
  const Tape::Pass mode = record ? Tape::Pass::Lean : Tape::Pass::Forward;
  if (planned) planned(T.planned_peak_bytes(mode));
  for (int it = 1; it <= opt.max_iter && !ok; ++it) {
    T.reset(base);
    T.begin_pass(mode);
    r.a1 = T.leaf(t1), r.a2 = T.leaf(t2);
    r.out = residual(T, c, r.a1, r.a2);
    T.end_pass();
    const double e = T.v[r.out.E].d[0];
    const Tensor &O1 = T.v[r.out.Om1], &O2 = T.v[r.out.Om2];
    r.iterations = it;
    r.e = e;
    if (std::max(max_abs(O1), max_abs(O2)) < opt.conv_residual && std::abs(e - eprev) < opt.conv_energy) {
      ok = true;
      break;
    }
    eprev = e;
    Vec x, err;
    jacobi_step(t1, t2, O1, O2, D1, D2, x, err);
    unflat(diis.next(std::move(x), std::move(err)), t1, t2);
  }
  if (!ok) throw std::runtime_error("cc: the CCSD amplitude equations did not converge");
  return r;
}

struct Lambda {
  Tensor l1, l2;
  int vl1 = 0, vl2 = 0;  // tape variables of lam
  int Llam = 0;          // tape node lam . Omega
  int L = 0;             // tape node E + lam . Omega
  int iterations = 0;
};

// Lambda: stationarity of L = E + lam . Omega in t, Jacobi + DIIS on lam = lam + sym(dL/dt) / D. Afterwards T.g holds
// dL/d(everything) at the converged lam (the last backward pass). tg (CCSD(T) density, else nullptr): L gets E_(T)
// added, its t derivatives a constant source of the equations.
Lambda solve_lambda(Tape& T, const Amplitudes& amp, const Vec& D1, const Vec& D2, std::size_t no, std::size_t nv, const CCOptions& opt,
                    std::optional<std::string> diis_dir = std::nullopt, const ccdetail::ClosedShellTriplesGrad* tg = nullptr) {
  const Tensor &t1 = amp.t1, &t2 = amp.t2;
  auto swap_pairs = [&](const Tensor& A, std::size_t i, std::size_t j, std::size_t a, std::size_t b) {
    return A.d[((j * no + i) * nv + b) * nv + a];
  };
  Lambda r;
  Tensor &l1 = r.l1, &l2 = r.l2;
  l1 = t1, l2 = t2;  // start: the first-order values 2 t1 and 2 t_ijab - t_ijba
  for (double& x : l1.d) x *= 2;
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t j = 0; j < no; ++j)
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b)
          l2.d[((i * no + j) * nv + a) * nv + b] = 2 * t2.d[((i * no + j) * nv + a) * nv + b] - t2.d[((i * no + j) * nv + b) * nv + a];
  r.vl1 = T.leaf(l1, false), r.vl2 = T.leaf(l2, false);
  r.Llam = T.add({{T.ein("ia,ia->", r.vl1, amp.out.Om1), 1}, {T.ein("ijab,ijab->", r.vl2, amp.out.Om2), 1}});
  r.L = T.add({{amp.out.E, 1}, {r.Llam, 1}});
  T.release_unread_values();  // the tape is only differentiated from here on
  Timer tm("cc_lambda");
  ccdetail::Diis diis;
  diis.disk_dir = diis_dir;
  bool ok = false;
  for (int it = 1; it <= opt.max_iter; ++it) {
    T.v[r.vl1] = l1, T.v[r.vl2] = l2;
    T.backward(r.L);
    if (tg) {  // L = E_CCSD + E_(T) + lam . Omega: dE_(T)/dt is a constant source
      for (std::size_t m = 0; m < tg->t1.d.size(); ++m) T.g[amp.a1].d[m] += tg->t1.d[m];
      for (std::size_t m = 0; m < tg->t2.d.size(); ++m) T.g[amp.a2].d[m] += tg->t2.d[m];
    }
    const Tensor &g1 = T.g[amp.a1], &g2 = T.g[amp.a2];
    Tensor r1 = g1, r2{t2.dim, tn::take(t2.d.size(), false)};  // r2: the part of g2 with the symmetry of t2
#pragma omp parallel for collapse(2) schedule(static) if (no * no * nv * nv >= 262144)
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t b = 0; b < nv; ++b)
            r2.d[((i * no + j) * nv + a) * nv + b] = 0.5 * (g2.d[((i * no + j) * nv + a) * nv + b] + swap_pairs(g2, i, j, a, b));
    r.iterations = it;
    if (std::max(max_abs(r1), max_abs(r2)) < opt.conv_residual) {
      ok = true;
      break;
    }
    Vec x, err;
    jacobi_step(l1, l2, r1, r2, D1, D2, x, err);
    tn::give(std::move(r2.d));
    unflat(diis.next(std::move(x), std::move(err)), l1, l2);
  }
  if (!ok) throw std::runtime_error("cc: the CCSD Lambda equations did not converge");
  return r;
}

// Spin-summed correlation density gamma_pq = sym(dL/df_pq) over the no + nv orbitals from the gradients of the last
// backward pass (T.g). An empty gradient (no path from the node to that block) counts as zero.
Matrix density_from_gradients(const Tape& T, const Consts& c, std::size_t no, std::size_t nv) {
  const std::size_t n = no + nv;
  auto at = [&](int var, std::size_t k) { return T.g[var].d.empty() ? 0.0 : T.g[var].d[k]; };
  Matrix M(n, n);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t j = 0; j < no; ++j) M(i, j) = 0.5 * (at(c.foo, i * no + j) + at(c.foo, j * no + i));
  for (std::size_t a = 0; a < nv; ++a)
    for (std::size_t b = 0; b < nv; ++b) M(no + a, no + b) = 0.5 * (at(c.fvv, a * nv + b) + at(c.fvv, b * nv + a));
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) M(i, no + a) = M(no + a, i) = 0.5 * (at(c.fov, i * nv + a) + at(c.f1, i * nv + a));
  return M;
}

// The per-block route of the constants: the blocks with active occupied columns Co and virtual columns Cv (of `basis`)
// straight from the AO tensor or bite, never all (no + nv)^4; (ac|bd) and (ia|bc) packed in memory when they fit what
// opt.memory_mb leaves, else on disk (MOBlock), applied in blocks / slices. `given`: the source of the in-memory blocks
// (null: one of its own, kept while the blocks are made). read_buffers: bytes the blocks on disk may take for their
// read buffers. foo, fvv as load_constants.
Consts block_constants(Tape& T, const bite::Basis& basis, const Options& opt, const MOSource* given, const Matrix& Co,
                       const Matrix& Cv, Tensor foo, Tensor fvv, double& read_buffers) {
  const std::size_t no = Co.cols, nv = Cv.cols;
  const double nb = static_cast<double>(basis.nbf());
  const double o = static_cast<double>(no), v = static_cast<double>(nv);
  const bool ovvv_disk = ccdetail::ccsd_ovvv_on_disk(no, nv, opt);
  const double vvvv_bytes = UniqueVvvv::bytes(nv);
  // with room for both forms of (ac|bd) the ladder keeps its blocks instead of the unique values
  const bool keep = !ovvv_disk && vvvv_bytes + ladder::kept_bytes(nv) <= ccdetail::ccsd_vvvv_budget(no, nv, opt);
  const double ladder_bytes = keep ? ladder::kept_bytes(nv) : vvvv_bytes;
  // (ia|bc) and its 2A - A form whole on the tape while they fit beside (ac|bd) and the packed (ia|bc) they are made from:
  // the residual's products with it are then a little faster than from slices
  const bool ovvv_dense = !ovvv_disk && 16 * o * v * v * v + ovvv_packed_bytes(no, nv) + ladder_bytes <=
                                            ccdetail::ccsd_vvvv_budget(no, nv, opt) + ccdetail::ccsd_ovvv_bytes(no, nv);
  const double ovvv_bytes = ovvv_disk ? 0 : ovvv_dense ? 16 * o * v * v * v : ccdetail::ccsd_ovvv_bytes(no, nv);
  const double others = ovvv_bytes + 8 * (7 * o * o * v * v + o * o * o * o + 2 * o * o * o * v);
  // with ovvv on disk the whole rest is the disk budget (read buffers of both)
  const double vvvv_budget = ovvv_disk ? std::max(0.0, ccdetail::ccsd_vvvv_budget(no, nv, opt) + ccdetail::ccsd_ovvv_bytes(no, nv)) / 2
                                       : ccdetail::ccsd_vvvv_budget(no, nv, opt);
  const bool vvvv_in_memory = vvvv_bytes <= vvvv_budget || opt.spill == Spill::Never;
  read_buffers = 0;
  if (!vvvv_in_memory || ovvv_disk) read_buffers = std::max(vvvv_budget, 0.0);
  std::optional<MOSource> own;
  if (!given) own.emplace(basis, opt, others + (vvvv_in_memory ? ladder_bytes : 0.0));
  const MOSource& source = given ? *given : *own;
  Matrix Ca(Co.rows, no + nv);  // all active orbitals, occupied first
  for (std::size_t r = 0; r < Ca.rows; ++r) {
    for (std::size_t k = 0; k < no; ++k) Ca(r, k) = Co(r, k);
    for (std::size_t a = 0; a < nv; ++a) Ca(r, no + a) = Cv(r, a);
  }
  // block types: 'o' active occupied, 'v' virtual, 'a' both ('o' then 'v')
  auto mat = [&](char t) -> const Matrix& { return t == 'o' ? Co : t == 'v' ? Cv : Ca; };
  auto len = [&](char t) { return t == 'o' ? no : t == 'v' ? nv : no + nv; };
  auto bytes = [&](const std::string& b) { return 8.0 * len(b[0]) * len(b[1]) * len(b[2]) * len(b[3]); };
  std::map<std::string, Tensor> made;  // the blocks for load_constants, each handed out once
  double held = 0;                      // bytes of the blocks made so far
  const double steady = others + (vvvv_in_memory ? ladder_bytes : 0.0) + 8 * 30 * o * o * v * v;
  // Several blocks from ONE integral pass (bite::mo_eri or one transform of the AO tensor) over the union of their
  // columns, `pass` (e.g. "oaoa" for ovov, ovoo, oooo): one pass instead of one per block. Each block is cut from
  // the result, the largest last and in place (a block's elements only move down). While the pass and the cut, with
  // what is held, fit memory_mb or stay below the iterations' own need (`steady`: the blocks and the working set of the budget above); else one pass per block.
  auto grouped = [&](std::string pass, std::vector<std::string> names) {
    std::sort(names.begin(), names.end(), [&](const std::string& x, const std::string& y) { return bytes(x) < bytes(y); });
    double sum = 0;
    for (const std::string& b : names) sum += bytes(b);
    const double all = bytes(pass), nbf4 = 8 * nb * nb * nb * nb;
    // bite::mo_eri's row buffers about half its output; the AO route keeps the tensor, and transform_eri the
    // result and its transpose
    const double pass_peak = source.ao_route() ? 3 * nbf4 + 2 * all : 1.5 * all;
    const double need = held + std::max(pass_peak, all + sum - bytes(names.back()));
    if (names.size() > 1 && need > std::max(opt.memory_mb * 1048576.0, steady)) {
      for (const std::string& b : names) {
        std::vector<double> g = source(mat(b[0]), mat(b[1]), mat(b[2]), mat(b[3]));
        made[b] = Tensor{{len(b[0]), len(b[1]), len(b[2]), len(b[3])}, std::move(g)};
        held += bytes(b);
      }
      return;
    }
    std::vector<double> g = source(mat(pass[0]), mat(pass[1]), mat(pass[2]), mat(pass[3]));
    const std::size_t L1 = len(pass[1]), L2 = len(pass[2]), L3 = len(pass[3]);
    for (std::size_t k = 0; k < names.size(); ++k) {
      const std::string& b = names[k];
      const bool last = k + 1 == names.size();
      std::size_t n[4], off[4];
      for (int x = 0; x < 4; ++x) n[x] = len(b[x]), off[x] = pass[x] == 'a' && b[x] == 'v' ? no : 0;
      std::vector<double> out;
      if (!last) out.resize(n[0] * n[1] * n[2] * n[3]);
      double* dst = last ? g.data() : out.data();
      const double* src = g.data();
      auto row = [&](std::size_t p, std::size_t q, std::size_t r) {
        std::memmove(dst + ((p * n[1] + q) * n[2] + r) * n[3], src + (((off[0] + p) * L1 + off[1] + q) * L2 + off[2] + r) * L3 + off[3],
                     n[3] * sizeof(double));
      };
      if (last) {  // in place, in order: every row goes to or below where it is, never onto one not yet moved
        for (std::size_t p = 0; p < n[0]; ++p)
          for (std::size_t q = 0; q < n[1]; ++q)
            for (std::size_t r = 0; r < n[2]; ++r) row(p, q, r);
        g.resize(n[0] * n[1] * n[2] * n[3]);
        out = std::move(g);
      } else {
#pragma omp parallel for schedule(static)
        for (std::ptrdiff_t p = 0; p < static_cast<std::ptrdiff_t>(n[0]); ++p)
          for (std::size_t q = 0; q < n[1]; ++q)
            for (std::size_t r = 0; r < n[2]; ++r) row(static_cast<std::size_t>(p), q, r);
      }
      made[b] = Tensor{{n[0], n[1], n[2], n[3]}, std::move(out)};
      held += bytes(b);
    }
  };
  auto take = [&](const std::string& b) {
    auto it = made.find(b);
    if (it == made.end()) throw std::logic_error("cc: integral block " + b + " was not made");
    Tensor t = std::move(it->second);
    made.erase(it);
    return t;
  };
  // The blocks with (C3 C4) = (v v): oovv always in memory, (ia|bc) and (ac|bd) packed in memory or as rows on disk
  // (MOBlock). Those in memory from one half transform (vv_blocks), those on disk from another (MOBlock::on_disk), which
  // then also makes oovv when it is the only one left in memory.
  std::function<Tensor(const Tensor&)> vvvv;
  std::shared_ptr<const Streamed> s_ovvv;
  if (vvvv_in_memory || !ovvv_disk) {
    const double packed = (ovvv_disk ? 0 : ovvv_packed_bytes(no, nv)) + (vvvv_in_memory ? vvvv_bytes : 0) + 8 * 2 * o * o * v * v;
    const double ao = source.ao_route() ? 8 * nb * nb * nb * nb : 0;
    VVBlocks B = vv_blocks(source, Co, Cv, Ca, !ovvv_disk, vvvv_in_memory, std::max(opt.memory_mb * 1048576.0, steady) - packed - ao);
    made["oovv"] = std::move(B.oovv);
    held = packed - 8 * o * o * v * v;  // without the packed copy of oovv
    if (vvvv_in_memory) vvvv = unique_map(std::move(B.vvvv), keep), held += ladder_bytes - vvvv_bytes;
    if (ovvv_dense) {
      made["ovvv"] = tn::read(*ovvv_stream(std::move(B.ovvv), no, nv, 1), 0, no);
      held += 8 * o * v * v * v - ovvv_packed_bytes(no, nv);
    } else if (!ovvv_disk) {  // slices of as many rows as the estimate has room for, at most an eighth of them (none kept between passes)
      const double room = vvvv_budget - (vvvv_in_memory ? ladder_bytes : 0);
      const std::size_t more = static_cast<std::size_t>(std::max(room, 0.0) / (8 * kOvvvSlices * v * v * v));
      s_ovvv = ovvv_stream(std::move(B.ovvv), no, nv, std::clamp<std::size_t>(1 + more, 1, std::max<std::size_t>(no / 8, 1)));
    }
  }
  std::vector<std::string> to_disk;
  if (!made.count("oovv")) to_disk.push_back("oovv");
  if (ovvv_disk) to_disk.push_back("ovvv");
  if (!vvvv_in_memory) to_disk.push_back("vvvv");
  if (!vvvv_in_memory || ovvv_disk) {
    std::vector<std::array<const Matrix*, 2>> c12;
    for (const std::string& b : to_disk) c12.push_back({&mat(b[0]), &mat(b[1])});
    std::vector<MOBlock> blocks = MOBlock::on_disk(basis, opt, vvvv_budget, c12, Cv, Cv);
    for (std::size_t k = 0; k < to_disk.size(); ++k) {
      auto B = std::make_shared<MOBlock>(std::move(blocks[k]));
      if (to_disk[k] == "oovv") {
        Tensor t = tn::make({no, no, nv, nv});
        std::copy_n(B->rows_at(0, no), t.d.size(), t.d.begin());
        made["oovv"] = std::move(t);
      } else if (to_disk[k] == "ovvv") {
        auto rows = [B, nv](std::size_t k0, std::size_t nk) {
          Tensor t = tn::make({nk, nv, nv, nv});
          std::copy_n(B->rows_at(k0, nk), t.d.size(), t.d.begin());
          return t;
        };
        s_ovvv = std::make_shared<const Streamed>(Streamed{{no, nv, nv, nv}, rows, B->batch(vvvv_budget / 3), nullptr, {}});
      } else {
        vvvv = rows_map(std::move(B), nv, std::max(vvvv_budget, 0.0), opt.scratch_dir);
      }
    }
  }
  // (C1 C3) = (o o): ovov, ovoo and oooo from one pass; ovvo is ovov with its last pair swapped, (ia|bj) = (ia|jb)
  grouped("oaoa", {"ovov", "ovoo", "oooo"});
  made["ovvo"] = tn::permute(made.at("ovov"), "iajb", "iabj");
  Consts c = load_constants(T, [&](const char* b) { return take(b); }, std::move(vvvv), no, nv, std::move(foo), std::move(fvv), s_ovvv);
  if (vvvv_in_memory) c.vvvv_bytes = ladder_bytes;
  if (!ovvv_disk && !ovvv_dense) c.ovvv_bytes = ovvv_bytes;
  return c;
}

}  // namespace

namespace ccdetail {

namespace {
// memory_mb less the blocks that always stay in memory (seven o^2 v^2; oooo; ovoo, wovoo) and the working set
double ccsd_base_budget(std::size_t no, std::size_t nv, const Options& opt) {
  const double o = static_cast<double>(no), v = static_cast<double>(nv);
  return opt.memory_mb * 1048576.0 - 8 * (7 * o * o * v * v + o * o * o * o + 2 * o * o * o * v) - 8 * 30 * o * o * v * v;
}
}  // namespace

double ccsd_vvvv_bytes(std::size_t nv) { return UniqueVvvv::bytes(nv); }

double ccsd_ovvv_bytes(std::size_t no, std::size_t nv) {
  const double v = static_cast<double>(nv);
  return ovvv_packed_bytes(no, nv) + 8 * kOvvvSlices * v * v * v;
}

double ccsd_vvvv_budget(std::size_t no, std::size_t nv, const Options& opt) {
  return ccsd_base_budget(no, nv, opt) - ccsd_ovvv_bytes(no, nv);
}

bool ccsd_ovvv_on_disk(std::size_t no, std::size_t nv, const Options& opt) {
  return opt.spill != Spill::Never && ccsd_ovvv_bytes(no, nv) > ccsd_base_budget(no, nv, opt);
}

namespace {

// ccsd_closed_shell_amplitudes once the constants are on the tape (T.v.size() = base): eo, ev the diagonals of foo,
// fvv; held: what the caller holds besides the tape, read_buffers included (for the pool's budget); diis_dir: the DIIS
// history on disk there
ClosedShellAmplitudes closed_shell_solve(Tape& T, const Consts& c, const Vec& eo, const Vec& ev, const CCOptions& opt,
                                         const std::vector<double>* central, bool want_density, const PoolBudget& budget,
                                         double held_extra, const std::optional<std::string>& diis_dir) {
  const std::size_t no = eo.size(), nv = ev.size();
  const bool capped = budget.memory_bytes > 0, want_t = opt.triples;
  const std::size_t base = T.v.size();
  Vec D1, D2;
  denominators(eo, ev, D1, D2);
  // the tape's buffer pool: half of what memory_mb leaves after the caller's holdings, the constants and denominators
  // and the residual's intermediates held at once
  const double held = budget.held_bytes + held_extra + T.bytes() + c.vvvv_bytes + c.ovvv_bytes + 8.0 * double(D1.size() + D2.size());
  std::function<void(double)> planned;
  if (capped) planned = [&](double live) { tn::pool_budget(budget.memory_bytes, held + live); };
  Amplitudes a = solve_amplitudes(T, c, base, D1, D2, no, nv, opt, want_density, diis_dir, planned);
  ClosedShellAmplitudes r;
  if (want_t) tn::pool_trim();  // (T) does not use the tape
  if (want_t) {
    // (ia|bc) packed or on disk (per-block route): whole for (T)
    const Tensor ovvv_read = c.s_ovvv ? tn::read(*c.s_ovvv, 0, no) : Tensor{};
    const Tensor& ovvv = c.s_ovvv ? ovvv_read : T.v[c.ovvv];
    if (central) {
      Timer tm("cc_triples_central");
      r.e_triples_central = triples_central(a.t1, a.t2, ovvv, T.v[c.ovoo], T.v[c.ovov], eo, ev, *central, 0);
    } else {
      Timer tm("cc_triples");
      r.e_triples = triples(a.t1, a.t2, OvvvRows{&ovvv, {}, 1}, T.v[c.ovoo], T.v[c.ovov], eo, ev, 0);
    }
  }
  if (want_density) {
    Lambda lam = solve_lambda(T, a, D1, D2, no, nv, opt, diis_dir);
    r.iterations_lambda = lam.iterations;
    // projector on the central orbital acting on the first occupied index (identity without `central`)
    Tensor pt1 = a.t1;
    if (central) {
      const Vec& cv = *central;
      auto project = [&](Tensor& X) {
        const std::size_t rest = X.d.size() / no;
        Vec s(rest, 0.0);
        for (std::size_t k = 0; k < no; ++k)
          for (std::size_t m = 0; m < rest; ++m) s[m] += cv[k] * X.d[k * rest + m];
        for (std::size_t k = 0; k < no; ++k)
          for (std::size_t m = 0; m < rest; ++m) X.d[k * rest + m] = cv[k] * s[m];
      };
      project(lam.l1), project(lam.l2), project(pt1);
    }
    T.v[lam.vl1] = lam.l1, T.v[lam.vl2] = lam.l2;
    T.backward(lam.Llam);
    r.gamma = density_from_gradients(T, c, no, nv);
    // E = 2 f_ia t_ia + ...: its f_ov derivative 2 t1 (projected) contributes t1 to the spin-summed ov and vo blocks
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t b = 0; b < nv; ++b) {
        r.gamma(i, no + b) += pt1.d[i * nv + b];
        r.gamma(no + b, i) += pt1.d[i * nv + b];
      }
  }
  r.t1 = std::move(a.t1.d), r.t2 = std::move(a.t2.d);
  r.e = a.e;
  r.iterations = a.iterations;
  return r;
}

void check_closed_shell(std::size_t no, std::size_t nv, const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                        const std::vector<double>* central) {
  if (no == 0 || nv == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  if (central && central->size() != no) throw std::invalid_argument("cc: the central-orbital coefficients do not match the occupied count");
  if (foo.rows != no || foo.cols != no || fvv.rows != nv || fvv.cols != nv)
    throw std::invalid_argument("cc: integral or Fock block sizes do not match the orbital counts");
  if (opt.triples)
    for (const Matrix* F : {&foo, &fvv})
      for (std::size_t p = 0; p < F->rows; ++p)
        for (std::size_t q = 0; q < F->cols; ++q)
          if (p != q && (*F)(p, q) != 0.0) throw std::invalid_argument("cc: partitioned (T) needs diagonal Fock blocks");
}

// the Fock blocks as tape tensors and their diagonals
void fock_tensors(const Matrix& foo, const Matrix& fvv, Tensor& to, Tensor& tv, Vec& eo, Vec& ev) {
  const std::size_t no = foo.rows, nv = fvv.rows;
  to = tn::make({no, no}), tv = tn::make({nv, nv});
  to.d = foo.a, tv.d = fvv.a;
  eo.resize(no), ev.resize(nv);
  for (std::size_t i = 0; i < no; ++i) eo[i] = foo(i, i);
  for (std::size_t a = 0; a < nv; ++a) ev[a] = fvv(a, a);
}

// both forms of ccsd_closed_shell_amplitudes with all (pq|rs) in memory; owned: g itself, freed once the constants
// are cut from it
ClosedShellAmplitudes closed_shell_dense(const std::vector<double>& g, std::vector<double>* owned, std::size_t no, std::size_t nv,
                                         const Matrix& foo, const Matrix& fvv, const CCOptions& opt, const std::vector<double>* central,
                                         bool want_density, const PoolBudget& budget) {
  check_closed_shell(no, nv, foo, fvv, opt, central);
  const std::size_t n = no + nv;
  if (g.size() != n * n * n * n) throw std::invalid_argument("cc: integral or Fock block sizes do not match the orbital counts");
  // the tape's tensors reuse their buffers from one iteration to the next; with a budget none are kept until
  // pool_budget (after the constants) knows what memory_mb leaves
  const tn::PoolScope pool(budget.verbosity, budget.memory_bytes > 0 ? 0.0 : tn::kNoCap);
  Tensor to, tv;
  Vec eo, ev;
  fock_tensors(foo, fvv, to, tv, eo, ev);
  Tape T;
  const Consts c = load_constants(T, g, n, 0, no, no, nv, std::move(to), std::move(tv));
  if (owned) std::vector<double>().swap(*owned);
  return closed_shell_solve(T, c, eo, ev, opt, central, want_density, budget, 0.0, std::nullopt);
}

}  // namespace

ClosedShellAmplitudes ccsd_closed_shell_amplitudes(const std::vector<double>& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central, bool want_density,
                                                   const PoolBudget& budget) {
  return closed_shell_dense(g, nullptr, no, nv, foo, fvv, opt, central, want_density, budget);
}

ClosedShellAmplitudes ccsd_closed_shell_amplitudes(std::vector<double>&& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central, bool want_density,
                                                   const PoolBudget& budget) {
  return closed_shell_dense(g, &g, no, nv, foo, fvv, opt, central, want_density, budget);
}

ClosedShellAmplitudes ccsd_closed_shell_amplitudes_blocks(const bite::Basis& basis, const Options& block_opt, const MOSource& source,
                                                          const Matrix& Co, const Matrix& Cv, const Matrix& foo, const Matrix& fvv,
                                                          const CCOptions& opt, const std::vector<double>* central,
                                                          bool want_density, const PoolBudget& budget) {
  const std::size_t no = Co.cols, nv = Cv.cols;
  check_closed_shell(no, nv, foo, fvv, opt, central);
  if (Co.rows != basis.nbf() || Cv.rows != basis.nbf()) throw std::invalid_argument("cc: orbital coefficients do not match the basis");
  const tn::PoolScope pool(budget.verbosity, budget.memory_bytes > 0 ? 0.0 : tn::kNoCap);
  Tensor to, tv;
  Vec eo, ev;
  fock_tensors(foo, fvv, to, tv, eo, ev);
  Tape T;
  double read_buffers = 0;
  Consts c;
  {
    Timer tm("cc_integrals");
    c = block_constants(T, basis, block_opt, &source, Co, Cv, std::move(to), std::move(tv), read_buffers);
  }
  // memory this tight (the blocks with one occupied index on disk): the DIIS history on disk too, as cc()
  const std::optional<std::string> diis_dir =
      ccsd_ovvv_on_disk(no, nv, block_opt) ? std::optional<std::string>(block_opt.scratch_dir) : std::nullopt;
  return closed_shell_solve(T, c, eo, ev, opt, central, want_density, budget, read_buffers, diis_dir);
}

}  // namespace ccdetail

namespace {

// The Lagrangian derivatives of the orbital-relaxed density (ccrelax::Pieces) at the converged t and lam: one more
// reverse pass over a recorded residual with the integral leaves differentiable (the Lambda passes leave their values
// out), dL/d(pq|rs) per block from those leaves (chemists' blocks, cc_relaxed.hpp ClosedShellGamma), dL/d(ac|bd) as its
// two factors from the vvvv map's adjoint, then W from the integrals (q t|r s) with one general index t (MOBlock, on
// disk when it does not fit what memory_mb leaves). (ia|bc) packed or on disk is made whole for this pass (as for (T)).
// shortcut: the pass holds every intermediate of one residual and the o v^3 derivatives of (ia|bc), upgrade with a
// stream_leaf gradient callback when (ia|bc) on disk is the regime that matters
// tg (CCSD(T), AA4): L also holds E_(T); its derivatives with respect to the Fock blocks and the integrals (tg->ints)
// are added to gamma and to the blocks (the integral ones are moved out of tg).
ccrelax::Pieces relaxed_pieces(Tape& T, const Consts& c, std::size_t base, const Tensor& t1, const Tensor& t2, const Tensor& l1,
                               const Tensor& l2, SCF& scf, const Wavefunction& w, std::size_t nfc, double held,
                               ccdetail::ClosedShellTriplesGrad* tg = nullptr) {
  Timer tm("cc_relaxed_pieces");
  const std::size_t n = w.nmo, no = t1.dim[0], nv = t1.dim[1], na = no + nv;
  T.reset(base);
  ccrelax::trim_heap();  // what the Lambda iterations freed: the pass below is planned within memory_mb without it
  Consts cr = c;
  if (c.s_ovvv) {
    const Tensor ovvv = tn::read(*c.s_ovvv, 0, no);
    Tensor wo = tn::permute(ovvv, "kcad", "kdac");
    for (std::size_t m = 0; m < wo.d.size(); ++m) wo.d[m] = 2 * ovvv.d[m] - wo.d[m];
    cr.wovvv = T.leaf(std::move(wo));
    cr.ovvv = T.leaf(ovvv);
    cr.s_ovvv = nullptr;
  }
  const int ints[] = {cr.ovov, cr.oovv, cr.ovvo, cr.ovvv, cr.ovoo, cr.oooo, cr.voov, cr.vovo, cr.src, cr.wovov, cr.wovvv, cr.wovoo};
  for (int var : ints) T.nograd[var] = 0;
  Tensor Y, tau;
  cr.vvvv_grad = [&](const Tensor& g, const Tensor& x) { Y = g, tau = x; };
  // t needs a derivative so that the vvvv map's adjoint runs (it is only called for an operand that has one)
  const int a1 = T.leaf(t1), a2 = T.leaf(t2);
  const Res out = residual(T, cr, a1, a2);
  const int vl1 = T.leaf(l1, false), vl2 = T.leaf(l2, false);
  const int L = T.add({{out.E, 1}, {T.ein("ia,ia->", vl1, out.Om1), 1}, {T.ein("ijab,ijab->", vl2, out.Om2), 1}});
  T.backward(L);

  ccrelax::Pieces pc;
  pc.gamma = Matrix(n, n);
  {
    Matrix gam = density_from_gradients(T, cr, no, nv);  // spin-summed, E's f_ov term included (L holds E)
    if (tg) {  // + dE_(T)/df symmetrised, as for the unrelaxed CCSD(T) density
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j < no; ++j) gam(i, j) += 0.5 * (tg->foo.d[i * no + j] + tg->foo.d[j * no + i]);
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) gam(no + a, no + b) += 0.5 * (tg->fvv.d[a * nv + b] + tg->fvv.d[b * nv + a]);
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t a = 0; a < nv; ++a) gam(i, no + a) += 0.5 * tg->fov.d[i * nv + a], gam(no + a, i) += 0.5 * tg->fov.d[i * nv + a];
    }
    for (std::size_t p = 0; p < na; ++p)
      for (std::size_t q = 0; q < na; ++q) pc.gamma(nfc + p, nfc + q) = gam(p, q);
  }
  // dL/d(pq|rs) per chemists' block from the leaves (load_constants: what each leaf holds); with (T) its derivatives
  // with respect to (ia|bc), (ia|jk) and (ia|jb) are the starting values of those blocks
  auto g = [&](int var) -> const Tensor& { return T.g[var]; };
  auto blk = [&](std::size_t d0, std::size_t d1, std::size_t d2, std::size_t d3) { return tn::make({d0, d1, d2, d3}); };
  auto from_tg = [&](Tensor* x, std::size_t d0, std::size_t d1, std::size_t d2, std::size_t d3) {
    if (tg && tg->ints && x && !x->d.empty()) return std::move(*x);
    return blk(d0, d1, d2, d3);
  };
  Tensor Gov = from_tg(tg ? &tg->ovov : nullptr, no, nv, no, nv), Goovv = blk(no, no, nv, nv), Govvo = blk(no, nv, nv, no),
         Govvv = from_tg(tg ? &tg->ovvv : nullptr, no, nv, nv, nv), Govoo = from_tg(tg ? &tg->ovoo : nullptr, no, nv, no, no),
         Goooo = blk(no, no, no, no);
  if (tg && !tg->ints) throw std::logic_error("cc: relaxed CCSD(T) pieces without the (T) integral derivatives");
  auto add4 = [](Tensor& dst, const Tensor& src, double f, auto idx) {  // dst[idx(i, j, k, l)] += f src[i][j][k][l]
    if (src.d.empty()) return;
    const std::size_t d0 = src.dim[0], d1 = src.dim[1], d2 = src.dim[2], d3 = src.dim[3];
    std::size_t m = 0;
    for (std::size_t i = 0; i < d0; ++i)
      for (std::size_t j = 0; j < d1; ++j)
        for (std::size_t k = 0; k < d2; ++k)
          for (std::size_t l = 0; l < d3; ++l) dst.d[idx(i, j, k, l)] += f * src.d[m++];
  };
  auto I4 = [](const Tensor& t) {
    return [d1 = t.dim[1], d2 = t.dim[2], d3 = t.dim[3]](std::size_t i, std::size_t j, std::size_t k, std::size_t l) {
      return ((i * d1 + j) * d2 + k) * d3 + l;
    };
  };
  const auto ov = I4(Gov), oovv = I4(Goovv), ovvo = I4(Govvo), ovvv = I4(Govvv), ovoo = I4(Govoo), oooo = I4(Goooo);
  add4(Gov, g(cr.ovov), 1, ov);                                                                    // (ia|jb)
  add4(Gov, g(cr.src), 1, [&](auto i, auto j, auto a, auto b) { return ov(i, a, j, b); });         // [i][j][a][b] = (ia|jb)
  add4(Gov, g(cr.wovov), 2, ov);                                                                   // 2 (kc|ld)
  add4(Gov, g(cr.wovov), -1, [&](auto k, auto c, auto l, auto d) { return ov(k, d, l, c); });     // - (kd|lc)
  add4(Goovv, g(cr.oovv), 1, oovv);                                                                // (ij|ab)
  add4(Goovv, g(cr.vovo), 1, [&](auto a, auto k, auto c, auto i) { return oovv(k, i, a, c); });   // [a][k][c][i] = (ki|ac)
  add4(Govvo, g(cr.ovvo), 1, ovvo);                                                                // (ia|bj)
  add4(Govvo, g(cr.voov), 1, [&](auto a, auto k, auto i, auto c) { return ovvo(k, c, a, i); });   // [a][k][i][c] = (kc|ai)
  add4(Govvv, g(cr.ovvv), 1, ovvv);                                                                // (ia|bc)
  add4(Govvv, g(cr.wovvv), 2, ovvv);                                                               // 2 (kd|ac)
  add4(Govvv, g(cr.wovvv), -1, [&](auto k, auto d, auto a, auto c) { return ovvv(k, c, a, d); }); // - (kc|ad)
  add4(Govoo, g(cr.ovoo), 1, ovoo);                                                                // (ia|jk)
  add4(Govoo, g(cr.wovoo), 2, ovoo);                                                               // 2 (lc|ki)
  add4(Govoo, g(cr.wovoo), -1, [&](auto l, auto c, auto k, auto i) { return ovoo(k, c, l, i); }); // - (kc|li)
  add4(Goooo, g(cr.oooo), 1, [&](auto k, auto l, auto i, auto j) { return oooo(k, i, l, j); });   // [k][l][i][j] = (ki|lj)
  T.reset(base);  // the residual's intermediates and gradients are not needed any more
  tn::pool_trim();  // W does not use the tape: the integral rows get what memory_mb leaves, not the pool's buffers
  ccrelax::trim_heap();  // nor the heap pages the reverse pass freed (measured: benzene def2-SVP at memory_mb = estimate)
  ccrelax::ClosedShellGamma in;
  in.no = no, in.nv = nv;
  in.blocks = {{"ovov", &Gov}, {"oovv", &Goovv}, {"ovvo", &Govvo}, {"ovvv", &Govvv}, {"ovoo", &Govoo}, {"oooo", &Goooo}};
  in.Y = &Y, in.tau = &tau;
  // (q t|r s): q active, t every orbital, r s active; in memory when it fits what memory_mb leaves
  Matrix Ca(w.C[0].rows, na);
  for (std::size_t r = 0; r < Ca.rows; ++r)
    for (std::size_t p = 0; p < na; ++p) Ca(r, p) = w.C[0](r, nfc + p);
  double left = scf.options().memory_mb * 1048576.0 - held - ccrelax::closed_shell_w_chunk_bytes(n, na);
  for (const Tensor* x : {&Gov, &Goovv, &Govvo, &Govvv, &Govoo, &Goooo, &Y, &tau}) left -= 8.0 * double(x->d.size()) * (x == &Y || x == &tau ? 2 : 1);
  // the integral route (AO tensor or bite::mo_eri) is chosen within what is left, not within all of memory_mb
  Options iopt = scf.options();
  iopt.memory_mb = std::max(left, 0.0) / 1048576.0;
  std::optional<MOBlock> rows;
  {
    Timer ti("cc_relaxed_ints");
    rows.emplace(scf.basis(), iopt, std::max(left, 0.0), Ca, w.C[0], Ca, Ca);
  }
  Timer tw("cc_relaxed_w");
  const Matrix Wa = ccrelax::closed_shell_w(in, *rows);
  pc.W = Matrix(n, n);
  for (std::size_t t = 0; t < n; ++t)
    for (std::size_t p = 0; p < na; ++p) pc.W(t, nfc + p) = Wa(t, p);
  return pc;
}

}  // namespace

CCResult cc_closed_shell(SCF& scf, const Result& hf, const CCOptions& opt, ccrelax::Pieces* pieces) {
  const Wavefunction& w = hf.wfn;
  const std::size_t n = w.nmo, nfc = static_cast<std::size_t>(opt.frozen_core), nocc = static_cast<std::size_t>(w.nalpha);
  const std::size_t no = nocc - nfc, nv = n - nocc;
  if (no == 0 || nv == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  const Vec& eps = w.eps[0];
  // with the relaxed density (pieces) its pass runs after the iterations, beside the blocks they keep: the CCSD part
  // plans its integral route, (ac|bd) and (ia|bc) in memory or on disk and the tape's pool within memory_mb less what that
  // pass adds to the solver's own blocks (closed_shell_relaxed_bytes less the 37 o^2 v^2 + o^4 + 2 o^3 v of
  // ccsd_base_budget), as the spin-orbital route's pool takes only what memory_mb leaves above its estimate (Y1). Without
  // this, memory_mb = the estimate gave peaks 1.2-1.7 GB above it ((ac|bd) and the pool kept for the pass).
  Options copt = scf.options();
  if (pieces) {
    const double o = static_cast<double>(no), v = static_cast<double>(nv);
    const double own = 8 * (37 * o * o * v * v + o * o * o * o + 2 * o * o * o * v);
    copt.memory_mb =
        std::max(0.0, copt.memory_mb - (ccrelax::closed_shell_relaxed_bytes(n, no, nv, opt.triples_density, copt.spill == Spill::Never) - own) / 1048576.0);
  }

  Tape T;
  Consts c;
  double read_buffers = 0;  // bytes the blocks on disk may take for their read buffers
  {
    Timer tm("cc_integrals");
    // While it fits memory_mb with everything else (AO tensor and first quarter transform, all nmo^4 twice while the
    // blocks are cut, the blocks, about 30 o^2 v^2 of working set): main's route, one transform of all nmo^4. Otherwise
    // the blocks with occupied / virtual columns straight from the AO tensor or bite, never all nmo^4; (ac|bd) and
    // (ia|bc) packed in memory when they fit what memory_mb leaves, else on disk (MOBlock), applied in blocks / slices.
    const double nb = static_cast<double>(scf.basis().nbf()), nn = static_cast<double>(n);
    const double od = static_cast<double>(no), vd = static_cast<double>(nv);
    const double full_route = 8 * (2 * nb * nb * nb * nb + 2 * nn * nn * nn * nn + vd * vd * vd * vd + 2 * od * vd * vd * vd +
                                   37 * od * od * vd * vd);
    if (full_route <= copt.memory_mb * 1048576.0) {
      const Vec g = transform_eri(ao_eri(scf.basis()), scf.basis().nbf(), w.C[0], w.C[0], w.C[0], w.C[0]);
      Tensor foo = tn::make({no, no}), fvv = tn::make({nv, nv});
      for (std::size_t i = 0; i < no; ++i) foo.d[i * no + i] = eps[nfc + i];
      for (std::size_t a = 0; a < nv; ++a) fvv.d[a * nv + a] = eps[nocc + a];
      c = load_constants(T, g, n, nfc, no, nocc, nv, std::move(foo), std::move(fvv));
    } else {
      auto cols = [&](std::size_t c0, std::size_t nc) {
        Matrix M(w.C[0].rows, nc);
        for (std::size_t r = 0; r < M.rows; ++r)
          for (std::size_t k = 0; k < nc; ++k) M(r, k) = w.C[0](r, c0 + k);
        return M;
      };
      Tensor foo = tn::make({no, no}), fvv = tn::make({nv, nv});
      for (std::size_t i = 0; i < no; ++i) foo.d[i * no + i] = eps[nfc + i];
      for (std::size_t a = 0; a < nv; ++a) fvv.d[a * nv + a] = eps[nocc + a];
      c = block_constants(T, scf.basis(), copt, nullptr, cols(nfc, no), cols(nocc, nv), std::move(foo), std::move(fvv),
                          read_buffers);
    }
  }
  const std::size_t base = T.v.size();

  Vec D1, D2;
  denominators(Vec(eps.begin() + nfc, eps.begin() + nocc), Vec(eps.begin() + nocc, eps.begin() + n), D1, D2);
  // the tape's buffer pool: half of what memory_mb leaves after the blocks, the read buffers, the denominators and the
  // residual's intermediates held at once (set when solve_amplitudes has planned the residual)
  const double held = T.bytes() + c.ovvv_bytes + read_buffers + 8.0 * double(D1.size() + D2.size());

  CCResult res;
  res.e_hf = hf.energy;

  // ---- amplitudes ----
  // memory this tight (the blocks with one occupied index on disk): the DIIS history on disk too
  const std::optional<std::string> diis_dir =
      ccdetail::ccsd_ovvv_on_disk(no, nv, copt) ? std::optional<std::string>(copt.scratch_dir) : std::nullopt;
  Amplitudes amp = solve_amplitudes(T, c, base, D1, D2, no, nv, opt, opt.density, diis_dir,
                                    [&](double live) { tn::pool_budget(copt.memory_mb * 1048576.0, held + c.vvvv_bytes + live); });
  Tensor &t1 = amp.t1, &t2 = amp.t2;
  res.iterations = amp.iterations;
  res.e_ccsd_corr = amp.e;
  res.e_ccsd = res.e_hf + res.e_ccsd_corr;
  res.e_total = res.e_ccsd;

  ccdetail::ClosedShellTriplesGrad tg;  // dE_(T)/d(t1, t2, f); filled for the CCSD(T) density only
  if (opt.triples && opt.triples_density) {
    Timer tm("cc_triples");
    tn::pool_trim();  // (T) does not use the tape: its memory is what memory_mb leaves, not the pool's
    // nor the heap pages the pool and the iterations freed (glibc keeps them): the triples are planned within memory_mb
    // without them (measured: CH3CHO def2-TZVP, memory_mb 8000, kept triples: peak 9.8 GB without the trim)
    ccrelax::trim_heap();
    const Vec eo(eps.begin() + nfc, eps.begin() + nocc), ev(eps.begin() + nocc, eps.end());
    // (ia|bc) packed or on disk (per-block route): whole for the derivatives, as for the relaxed pieces
    const Tensor ovvv_read = c.s_ovvv ? tn::read(*c.s_ovvv, 0, no) : Tensor{};
    const Tensor& ovvv = c.s_ovvv ? ovvv_read : T.v[c.ovvv];
    tg.fock_blocks = opt.triples_semicanonical;
    tg.ints = pieces != nullptr;  // relaxed density: also dE_(T)/d(ia|bc), d(ia|jk), d(ia|jb)
    tg.verbose = scf.options().verbosity >= 1;
    // memory_mb less what this path holds while the triples run (the function subtracts its own buffers)
    // shortcut: the SCF's own holdings (stored integrals) are not counted, as in cc()
    auto bytes = [](const Tensor& x) { return 8.0 * double(x.d.size()); };
    // (the converged amplitudes t1, t2 are held beside the tape, as the DIIS solver returns them)
    tg.keep_bytes = scf.options().memory_mb * 1048576.0 - (T.bytes() + c.vvvv_bytes + c.ovvv_bytes + read_buffers + 8.0 * double(D1.size() + D2.size()) +
                                                           bytes(ovvv_read) + bytes(t1) + bytes(t2));
    res.e_triples = ccdetail::triples_closed_shell_grad(t1, t2, ovvv, T.v[c.ovoo], T.v[c.ovov], eo, ev, scf.options().threads, tg);
    res.e_total += res.e_triples;
    res.triples_kept = tg.kept;
  } else if (opt.triples) {
    Timer tm("cc_triples");
    if (!opt.density) T.reset(base), c.vvvv = nullptr, c.vvvv_bytes = 0;  // the iterations' data and (ac|bd) are done with
    tn::pool_trim();  // (T) does not use the tape: its memory is what memory_mb leaves, not the pool's
    const Vec eo(eps.begin() + nfc, eps.begin() + nocc), ev(eps.begin() + nocc, eps.end());
    Tensor whole;
    OvvvRows rows{c.s_ovvv ? nullptr : &T.v[c.ovvv], {}, c.s_ovvv ? c.s_ovvv->batch : 1};
    if (c.s_ovvv)
      rows.rows = [s = c.s_ovvv](std::size_t k0, std::size_t nk, double* dst) {
        const Tensor t = s->slices(k0, nk);
        std::copy(t.d.begin(), t.d.end(), dst);
      };
    if (c.ovvv_bytes > 0) {  // packed in memory: unpacked whole when that fits, else three blocks of rows at a time
      const double o = static_cast<double>(no), v = static_cast<double>(nv), row = 8 * v * v * v;
      const double nt = scf.options().threads > 0 ? scf.options().threads : omp_get_max_threads();
      const double left = copt.memory_mb * 1048576.0 - held - c.vvvv_bytes - 8 * (2 * o * v + 2 * o * o * v * v + o * o * o * v) - 2 * nt * row;
      if (o * row <= left || scf.options().spill == Spill::Never) {
        whole = tn::read(*c.s_ovvv, 0, no);
        rows.mem = &whole;
      } else {
        rows.block = std::clamp<std::size_t>(static_cast<std::size_t>(std::max(left, 0.0) / (3 * row)), 1, no);
      }
    }
    res.e_triples = triples(t1, t2, rows, T.v[c.ovoo], T.v[c.ovov], eo, ev, scf.options().threads);
    res.e_total += res.e_triples;
  }
  if (!opt.density) return res;

  // ---- Lambda: stationarity of L in t ----
  const Lambda lam = solve_lambda(T, amp, D1, D2, no, nv, opt, diis_dir, opt.triples_density ? &tg : nullptr);
  res.iterations_lambda = lam.iterations;
  tg.t1 = Tensor{}, tg.t2 = Tensor{};  // the Lambda source is not needed any more

  // ---- density: dL/df_pq at the converged t and lam is the spin-summed gamma_pq (T.g holds it from the last pass) ----
  Timer tm_density("cc_density");
  Matrix M(n, n);
  {
    Matrix gam = density_from_gradients(T, c, no, nv);  // spin-summed, active orbitals; M is the alpha density
    if (opt.triples_density) {  // + dE_(T)/df, symmetrised as the rest: oo and vv blocks, f_ia (disconnected triples)
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j < no; ++j) gam(i, j) += 0.5 * (tg.foo.d[i * no + j] + tg.foo.d[j * no + i]);
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) gam(no + a, no + b) += 0.5 * (tg.fvv.d[a * nv + b] + tg.fvv.d[b * nv + a]);
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t a = 0; a < nv; ++a) gam(i, no + a) += 0.5 * tg.fov.d[i * nv + a], gam(no + a, i) += 0.5 * tg.fov.d[i * nv + a];
    }
    for (std::size_t p = 0; p < no + nv; ++p)
      for (std::size_t q = 0; q < no + nv; ++q) M(nfc + p, nfc + q) = 0.5 * gam(p, q);
  }
  for (std::size_t p = 0; p < nocc; ++p) M(p, p) += 1.0;  // HF occupations, frozen core included
  res.D[0] = la::gemm(la::gemm(w.C[0], false, M, false), false, w.C[0], true);
  res.D[1] = res.D[0];
  // the packed (ac|bd) is held by the vvvv functor through the pass, outside Tape::bytes() (as the (T) plan counts it)
  if (pieces)
    *pieces = relaxed_pieces(T, c, base, t1, t2, lam.l1, lam.l2, scf, w, nfc, held + c.vvvv_bytes, opt.triples_density ? &tg : nullptr);
  return res;
}

namespace ccdetail {
ccrelax::Pieces closed_shell_relaxed_pieces(SCF& scf, const Result& hf, const CCOptions& opt, CCResult* res) {
  if (hf.wfn.unrestricted) throw std::invalid_argument("cc: closed-shell relaxed pieces need a restricted reference");
  CCOptions o = opt;
  o.density = true, o.relaxed_density = false, o.triples_density = opt.triples_density && opt.triples;
  ccrelax::Pieces p;
  CCResult r = cc_closed_shell(scf, hf, o, &p);
  if (res) *res = std::move(r);
  return p;
}
}  // namespace ccdetail

}  // namespace dusk
