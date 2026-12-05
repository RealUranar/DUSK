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
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "post/cc_internal.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {
namespace {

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
  // ovvv on disk: the two leaves above are streamed (Tape::stream_leaf), read in slices of their first (occupied) index
  std::shared_ptr<const Streamed> s_ovvv;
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
  r.Om2 = ad({{c.src, 1}, {ei("klij,klab->ijab", Woooo, tau), 1}, {T.lin(tau, c.vvvv, c.vvvv), 1}, {X2, 1},
              {pm("ijab->jiba", X2), 1}});

  r.E = ad({{ei("ia,ia->", c.fov, t1), 2}, {ei("iajb,ijab->", c.wovov, tau), 1}});
  return r;
}

double max_abs(const Tensor& t) {
  double m = 0;
  for (double x : t.d) m = std::max(m, std::abs(x));
  return m;
}
Vec flat(const Tensor& a, const Tensor& b) {
  Vec v(a.d);
  v.insert(v.end(), b.d.begin(), b.d.end());
  return v;
}
void unflat(const Vec& v, Tensor& a, Tensor& b) {
  std::copy(v.begin(), v.begin() + a.d.size(), a.d.begin());
  std::copy(v.begin() + a.d.size(), v.end(), b.d.begin());
}

// W_abc of the occupied triple (i, j, k) into W (v^3; A, B scratch of v^3): six pairs of dgemm (v^2 x v x v and
// v x v^2 x o) straight from slices of the stored tensors. ooov [i][j][a][m] = (ia|jm).
void triples_w(std::size_t i, std::size_t j, std::size_t k, const Tensor& t2, const double* const* ovvv, const Tensor& ooov,
               std::size_t o, std::size_t v, Vec& A, Vec& B, Vec& W) {
  const std::size_t vv = v * v;
  const std::size_t ijk[3] = {i, j, k};
  std::fill(W.begin(), W.end(), 0.0);
  static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  for (const auto& p : perm) {
    // (x, y, z) and (p, q, r) are the same permutation of (i, j, k) and (a, b, c)
    const std::size_t x = ijk[p[0]], y = ijk[p[1]], z = ijk[p[2]];
    // A[p][q][r] = sum_f (xp|qf) t2[y][z][f][r]
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)vv, (int)v, (int)v, 1.0, ovvv[x], (int)v,
                &t2.d[(y * o + z) * vv], (int)v, 0.0, A.data(), (int)v);
    // B[p][r][q] = sum_m (xp|ym) t2[z][m][r][q]
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)v, (int)vv, (int)o, 1.0, &ooov.d[(x * o + y) * v * o],
                (int)o, &t2.d[z * o * vv], (int)vv, 0.0, B.data(), (int)vv);
    std::size_t sa[3], sb[3];  // strides of a, b, c in A and in B
    sa[p[0]] = vv, sa[p[1]] = v, sa[p[2]] = 1;
    sb[p[0]] = vv, sb[p[2]] = v, sb[p[1]] = 1;
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) {
        const double* pa = &A[a * sa[0] + b * sa[1]];
        const double* pb = &B[a * sb[0] + b * sb[1]];
        double* w = &W[(a * v + b) * v];
        for (std::size_t c = 0; c < v; ++c) w[c] += pa[c * sa[2]] - pb[c * sb[2]];
      }
  }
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
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    Vec A, B, W, Rt, Yt;
    ex.run([&] { A.resize(vvv), B.resize(vvv), W.resize(vvv), Rt.resize(vvv), Yt.resize(vvv); });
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
          triples_w(i, j, k, t2, sl.data(), ooov, o, v, A, B, W);
          const double dijk = eo[i] + eo[j] + eo[k];
          for (std::size_t a = 0; a < v; ++a)
            for (std::size_t b = 0; b < v; ++b) {
              const double gab = g(i, a, j, b), tjb = t1.d[j * v + b], tia = t1.d[i * v + a];
              for (std::size_t c = 0; c < v; ++c) {
                const double wabc = W[(a * v + b) * v + c];
                const double V = wabc + gab * t1.d[k * v + c] + g(i, a, k, c) * tjb + g(j, b, k, c) * tia;
                const double R = 4 * wabc + W[(b * v + c) * v + a] + W[(c * v + a) * v + b] -
                                 2 * (W[(a * v + c) * v + b] + W[(c * v + b) * v + a] + W[(b * v + a) * v + c]);
                Rt[(a * v + b) * v + c] += ci * R;
                Yt[(a * v + b) * v + c] += ci * V / (dijk - ev[a] - ev[b] - ev[c]);
              }
            }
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
#pragma omp parallel num_threads(nt)
    {
      const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
      Vec A, B, W;
      ex.run([&] { A.resize(vvv), B.resize(vvv), W.resize(vvv); });
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t n = 0; n < (std::ptrdiff_t)tr.size(); ++n)
        ex.run([&] {
          const std::size_t i = tr[n].i, j = tr[n].j, k = tr[n].k;
          triples_w(i, j, k, t2, sl, ooov, o, v, A, B, W);
          const double dijk = eo[i] + eo[j] + eo[k];
          auto g = [&](std::size_t p, std::size_t a, std::size_t q, std::size_t b) { return ovov.d[((p * v + a) * o + q) * v + b]; };
          double e = 0;
          for (std::size_t a = 0; a < v; ++a)
            for (std::size_t b = 0; b < v; ++b) {
              const double gab = g(i, a, j, b), tjb = t1.d[j * v + b], tia = t1.d[i * v + a];
              for (std::size_t c = 0; c < v; ++c) {
                const double wabc = W[(a * v + b) * v + c];
                const double V = wabc + gab * t1.d[k * v + c] + g(i, a, k, c) * tjb + g(j, b, k, c) * tia;
                const double R = 4 * wabc + W[(b * v + c) * v + a] + W[(c * v + a) * v + b] -
                                 2 * (W[(a * v + c) * v + b] + W[(c * v + b) * v + a] + W[(b * v + a) * v + c]);
                e += R * V / (dijk - ev[a] - ev[b] - ev[c]);
              }
            }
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

// The tape constants from the integral blocks: block("ovvo") etc. gives (pq|rs) with p, q, r, s in the active occupied
// ('o', no of them) or virtual ('v', nv) orbitals as a tensor [p][q][r][s]; vvvv applies (ac|bd) (see Consts). foo
// (no x no) and fvv (nv x nv) are the Fock blocks, f_ov is zero.
// ovvv_disk: (ia|bc) rows of i on disk (then block("ovvv") is not called), read `batch` rows at a time.
Consts load_constants(Tape& T, const std::function<Tensor(const char*)>& block, std::function<Tensor(const Tensor&)> vvvv,
                      std::size_t no, std::size_t nv, Tensor foo, Tensor fvv, std::shared_ptr<MOBlock> ovvv_disk = nullptr,
                      std::size_t batch = 1) {
  Consts c;
  // 2 A - A with two axes swapped
  auto two_minus = [](const Tensor& A, const char* from, const char* to) {
    Tensor X = tn::permute(A, from, to);
    for (std::size_t m = 0; m < X.d.size(); ++m) X.d[m] = 2 * A.d[m] - X.d[m];
    return X;
  };
  c.foo = T.leaf(std::move(foo));
  c.fvv = T.leaf(std::move(fvv));
  c.fov = T.leaf(tn::make({no, nv}));
  c.f1 = T.leaf(tn::make({no, nv}));
  {
    const Tensor ovov = block("ovov"), oovv = block("oovv"), ovvo = block("ovvo"), ovoo = block("ovoo");
    c.wovov = T.leaf(two_minus(ovov, "kdlc", "kcld"), false);
    if (ovvv_disk) {  // both read in slices of k; wovvv made per slice
      auto rows = [ovvv_disk, nv](std::size_t k0, std::size_t nk) {
        Tensor t = tn::make({nk, nv, nv, nv});
        std::copy_n(ovvv_disk->rows_at(k0, nk), t.d.size(), t.d.begin());
        return t;
      };
      c.s_ovvv = std::make_shared<const Streamed>(Streamed{{no, nv, nv, nv}, rows, batch, nullptr, {}});
      c.ovvv = T.stream_leaf(c.s_ovvv);
      c.wovvv = T.stream_leaf(std::make_shared<const Streamed>(Streamed{
          {no, nv, nv, nv}, {}, batch, c.s_ovvv, [two_minus](const Tensor& s) { return two_minus(s, "kcad", "kdac"); }}));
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

// X [i][j][c][d] -> sum_cd (ac|bd) X_ijcd from the block g = (ac|bd) as [a][c][b][d] (v^4), kept as its parts symmetric
// and antisymmetric in (c, d), which are the same in (a, b):
//   S[a<=b][c<=d] = ((ac|bd) + (ad|bc)) / 2 (c < d), (ac|bc) (c = d);   A[a<b][c<d] = ((ac|bd) - (ad|bc)) / 2,
//   out_ab = sum_{c<=d} S x+_cd + sum_{c<d} A x-_cd, x+_cd = x_cd + x_dc (x_cc for c = d), x-_cd = x_cd - x_dc,
// so that out_ba = (S part) - (A part). Half the memory and half the flops of the one dgemm with the whole block
// (benchmark 2026-12-05: that dgemm was the largest single cost of the CCSD iterations).
std::function<Tensor(const Tensor&)> vvvv_packed(const Tensor& g, std::size_t v) {
  struct Packed {
    std::size_t v, np, nm;
    std::vector<std::pair<std::size_t, std::size_t>> p, m;  // the pairs c <= d and c < d
    Vec S, A;
  };
  auto P = std::make_shared<Packed>();
  P->v = v;
  for (std::size_t c = 0; c < v; ++c)
    for (std::size_t d = c; d < v; ++d) {
      P->p.emplace_back(c, d);
      if (d > c) P->m.emplace_back(c, d);
    }
  const std::size_t np = P->np = P->p.size(), nm = P->m.size();
  P->nm = nm;
  auto G = [&](std::size_t a, std::size_t c, std::size_t b, std::size_t d) { return g.d[((a * v + c) * v + b) * v + d]; };
  P->S.resize(np * np), P->A.resize(nm * nm);
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t x = 0; x < (std::ptrdiff_t)np; ++x) {
    const auto [a, b] = P->p[x];
    for (std::size_t y = 0; y < np; ++y) {
      const auto [c, d] = P->p[y];
      P->S[x * np + y] = c == d ? G(a, c, b, c) : 0.5 * (G(a, c, b, d) + G(a, d, b, c));
    }
  }
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t x = 0; x < (std::ptrdiff_t)nm; ++x) {
    const auto [a, b] = P->m[x];
    for (std::size_t y = 0; y < nm; ++y) {
      const auto [c, d] = P->m[y];
      P->A[x * nm + y] = 0.5 * (G(a, c, b, d) - G(a, d, b, c));
    }
  }
  return [P](const Tensor& x) {
    Timer tm("cc_vvvv");
    const std::size_t v = P->v, np = P->np, nm = P->nm, vv = v * v, oo = x.d.size() / vv;
    std::vector<double> xp = tn::take(oo * np, false), xm = tn::take(oo * nm, false);
#pragma omp parallel for schedule(static) if (oo * vv >= 262144)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)oo; ++ij) {
      const double* r = x.d.data() + ij * vv;
      for (std::size_t q = 0; q < np; ++q) {
        const auto [c, d] = P->p[q];
        xp[ij * np + q] = c == d ? r[c * v + c] : r[c * v + d] + r[d * v + c];
      }
      for (std::size_t q = 0; q < nm; ++q) {
        const auto [c, d] = P->m[q];
        xm[ij * nm + q] = r[c * v + d] - r[d * v + c];
      }
    }
    std::vector<double> yp = tn::take(oo * np, false), ym = tn::take(oo * nm, false);
    if (oo > 0) {
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)np, (int)np, 1.0, xp.data(), (int)np, P->S.data(), (int)np,
                  0.0, yp.data(), (int)np);
      if (nm > 0)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)nm, (int)nm, 1.0, xm.data(), (int)nm, P->A.data(), (int)nm,
                    0.0, ym.data(), (int)nm);
    }
    Tensor out{x.dim, tn::take(x.d.size(), false)};
#pragma omp parallel for schedule(static) if (oo * vv >= 262144)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)oo; ++ij) {
      double* r = out.d.data() + ij * vv;
      for (std::size_t q = 0; q < np; ++q) {
        const auto [a, b] = P->p[q];
        r[a * v + b] = r[b * v + a] = yp[ij * np + q];
      }
      for (std::size_t q = 0; q < nm; ++q) {
        const auto [a, b] = P->m[q];
        r[a * v + b] += ym[ij * nm + q];
        r[b * v + a] -= ym[ij * nm + q];
      }
    }
    tn::give(std::move(xp)), tn::give(std::move(xm)), tn::give(std::move(yp)), tn::give(std::move(ym));
    return out;
  };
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
  return load_constants(T, block, vvvv_packed(block("vvvv"), nv), no, nv, std::move(foo), std::move(fvv));
}

// X [i][j][c][d] -> sum_cd (ac|bd) X_ijcd from the rows of B = (ac|bd) [a][c][b][d] (in memory or on disk), read in
// batches within budget_bytes: per a one dgemm (o^2 x v^2) x (v^2 x v) after the row is reordered to [b][c][d].
std::function<Tensor(const Tensor&)> vvvv_from_rows(std::shared_ptr<MOBlock> B, std::size_t no, std::size_t nv, double budget_bytes,
                                                   const std::string& scratch_dir) {
  const std::size_t v = nv, vv = v * v, vvv = vv * v;
  const std::size_t nb = B->batch(budget_bytes);
  // Reorder the rows once to [a][b][c][d] in a scratch file of their own: then every application is one dgemm per
  // batch of rows, straight into the output, with no copies (benchmark: the per-row reordering was most of the time).
  std::shared_ptr<ScratchFile> ordered;
  try {
    ordered = std::make_shared<ScratchFile>(scratch_dir, v * vvv * sizeof(double));
    Vec M(nb * vvv);
    for (std::size_t a0 = 0; a0 < v; a0 += nb) {
      const std::size_t na = std::min(nb, v - a0);
      const double* R = B->rows_at(a0, na);
      for (std::size_t a = 0; a < na; ++a)
        for (std::size_t c = 0; c < v; ++c)
          for (std::size_t b = 0; b < v; ++b)
            std::copy_n(R + a * vvv + c * vv + b * v, v, M.data() + a * vvv + b * vv + c * v);
      ordered->append(M.data(), na * vvv);
    }
    B.reset();  // its file is removed
  } catch (const std::runtime_error&) {  // no room for the second file: reorder each row on every application
    ordered.reset();
  }
  return [B, ordered, no, nv, nb](const Tensor& x) {
    Timer tm("cc_vvvv");
    const std::size_t v = nv, vv = v * v, vvv = vv * v, oo = no * no;
    Tensor out = tn::make({no, no, nv, nv});
    Vec M(ordered ? nb * vvv : vvv);
    for (std::size_t a0 = 0; a0 < v; a0 += nb) {
      const std::size_t na = std::min(nb, v - a0);
      if (ordered) {  // rows [a][b][c][d]: out[ij][a0..][b] = x[ij][cd] M[a b][cd]^T, one dgemm
        ordered->read(a0 * vvv, M.data(), na * vvv);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)(na * v), (int)vv, 1.0, x.d.data(), (int)vv,
                    M.data(), (int)vv, 0.0, out.d.data() + a0 * v, (int)vv);
        continue;
      }
      const double* R = B->rows_at(a0, na);
      for (std::size_t a = a0; a < a0 + na; ++a) {
        const double* Ra = R + (a - a0) * vvv;  // [c][b][d]
        for (std::size_t c = 0; c < v; ++c)
          for (std::size_t b = 0; b < v; ++b) std::copy_n(Ra + c * vv + b * v, v, M.data() + b * vv + c * v);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)v, (int)vv, 1.0, x.d.data(), (int)vv, M.data(),
                    (int)vv, 0.0, out.d.data() + a * v, (int)vv);
      }
    }
    return out;
  };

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

// Jacobi + DIIS on the amplitude equations, starting from t1 = 0, t2 = MP2. The tape keeps the last residual.
// diis_dir: the DIIS history on disk there (Diis::disk_dir)
Amplitudes solve_amplitudes(Tape& T, const Consts& c, std::size_t base, const Vec& D1, const Vec& D2, std::size_t no,
                            std::size_t nv, const CCOptions& opt, std::optional<std::string> diis_dir = std::nullopt) {
  Amplitudes r;
  r.t1 = tn::make({no, nv}), r.t2 = T.v[c.src];
  Tensor &t1 = r.t1, &t2 = r.t2;
  for (std::size_t m = 0; m < t2.d.size(); ++m) t2.d[m] /= D2[m];
  Timer tm("cc_amplitudes");
  ccdetail::Diis diis;
  diis.disk_dir = diis_dir;
  double eprev = 0;
  bool ok = false;
  for (int it = 1; it <= opt.max_iter && !ok; ++it) {
    T.reset(base);
    r.a1 = T.leaf(t1), r.a2 = T.leaf(t2);
    r.out = residual(T, c, r.a1, r.a2);
    const double e = T.v[r.out.E].d[0];
    const Tensor &O1 = T.v[r.out.Om1], &O2 = T.v[r.out.Om2];
    r.iterations = it;
    r.e = e;
    if (std::max(max_abs(O1), max_abs(O2)) < opt.conv_residual && std::abs(e - eprev) < opt.conv_energy) {
      ok = true;
      break;
    }
    eprev = e;
    Vec x = flat(t1, t2), err(x.size());
    for (std::size_t m = 0; m < O1.d.size(); ++m) err[m] = O1.d[m] / D1[m];
    for (std::size_t m = 0; m < O2.d.size(); ++m) err[O1.d.size() + m] = O2.d[m] / D2[m];
    for (std::size_t m = 0; m < x.size(); ++m) x[m] += err[m];
    unflat(diis.next(x, err), t1, t2);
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
// dL/d(everything) at the converged lam (the last backward pass).
Lambda solve_lambda(Tape& T, const Amplitudes& amp, const Vec& D1, const Vec& D2, std::size_t no, std::size_t nv, const CCOptions& opt,
                    std::optional<std::string> diis_dir = std::nullopt) {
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
  Timer tm("cc_lambda");
  ccdetail::Diis diis;
  diis.disk_dir = diis_dir;
  bool ok = false;
  for (int it = 1; it <= opt.max_iter; ++it) {
    T.v[r.vl1] = l1, T.v[r.vl2] = l2;
    T.backward(r.L);
    const Tensor &g1 = T.g[amp.a1], &g2 = T.g[amp.a2];
    Tensor r1 = g1, r2 = tn::make(t2.dim);  // r2: the part of g2 with the symmetry of t2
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
    Vec x = flat(l1, l2), err(x.size());
    for (std::size_t m = 0; m < r1.d.size(); ++m) err[m] = r1.d[m] / D1[m];
    for (std::size_t m = 0; m < r2.d.size(); ++m) err[r1.d.size() + m] = r2.d[m] / D2[m];
    for (std::size_t m = 0; m < x.size(); ++m) x[m] += err[m];
    unflat(diis.next(x, err), l1, l2);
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

}  // namespace

namespace ccdetail {

namespace {
// memory_mb less the blocks that always stay in memory (seven o^2 v^2; oooo; ovoo, wovoo) and the working set
double ccsd_base_budget(std::size_t no, std::size_t nv, const Options& opt) {
  const double o = static_cast<double>(no), v = static_cast<double>(nv);
  return opt.memory_mb * 1048576.0 - 8 * (7 * o * o * v * v + o * o * o * o + 2 * o * o * o * v) - 8 * 30 * o * o * v * v;
}
}  // namespace

double ccsd_vvvv_budget(std::size_t no, std::size_t nv, const Options& opt) {
  const double o = static_cast<double>(no), v = static_cast<double>(nv);
  return ccsd_base_budget(no, nv, opt) - 16 * o * v * v * v;  // less ovvv and wovvv
}

bool ccsd_ovvv_on_disk(std::size_t no, std::size_t nv, const Options& opt) {
  const double o = static_cast<double>(no), v = static_cast<double>(nv);
  return opt.spill != Spill::Never && 16 * o * v * v * v > ccsd_base_budget(no, nv, opt);
}

ClosedShellAmplitudes ccsd_closed_shell_amplitudes(const std::vector<double>& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central, bool want_density) {
  if (no == 0 || nv == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  if (central && central->size() != no) throw std::invalid_argument("cc: the central-orbital coefficients do not match the occupied count");
  const tn::PoolScope pool;  // the tape's tensors reuse their buffers from one iteration to the next
  const std::size_t n = no + nv;
  if (g.size() != n * n * n * n || foo.rows != no || foo.cols != no || fvv.rows != nv || fvv.cols != nv)
    throw std::invalid_argument("cc: integral or Fock block sizes do not match the orbital counts");
  const bool want_t = opt.triples;
  if (want_t) {
    if (central && central->size() != no) throw std::invalid_argument("cc: the central-orbital coefficients do not match the occupied count");
    for (const Matrix* F : {&foo, &fvv})
      for (std::size_t p = 0; p < F->rows; ++p)
        for (std::size_t q = 0; q < F->cols; ++q)
          if (p != q && (*F)(p, q) != 0.0) throw std::invalid_argument("cc: partitioned (T) needs diagonal Fock blocks");
  }
  Tensor to = tn::make({no, no}), tv = tn::make({nv, nv});
  to.d = foo.a, tv.d = fvv.a;
  Vec eo(no), ev(nv);
  for (std::size_t i = 0; i < no; ++i) eo[i] = foo(i, i);
  for (std::size_t a = 0; a < nv; ++a) ev[a] = fvv(a, a);
  Tape T;
  const Consts c = load_constants(T, g, n, 0, no, no, nv, std::move(to), std::move(tv));
  const std::size_t base = T.v.size();
  Vec D1, D2;
  denominators(eo, ev, D1, D2);
  Amplitudes a = solve_amplitudes(T, c, base, D1, D2, no, nv, opt);
  ClosedShellAmplitudes r;
  if (want_t && central) {
    Timer tm("cc_triples_central");
    r.e_triples_central = triples_central(a.t1, a.t2, T.v[c.ovvv], T.v[c.ovoo], T.v[c.ovov], eo, ev, *central, 0);
  } else if (want_t) {
    Timer tm("cc_triples");
    r.e_triples = triples(a.t1, a.t2, OvvvRows{&T.v[c.ovvv], {}, 1}, T.v[c.ovoo], T.v[c.ovov], eo, ev, 0);
  }
  if (want_density) {
    Lambda lam = solve_lambda(T, a, D1, D2, no, nv, opt);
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

}  // namespace ccdetail

CCResult cc_closed_shell(SCF& scf, const Result& hf, const CCOptions& opt) {
  const Wavefunction& w = hf.wfn;
  const std::size_t n = w.nmo, nfc = static_cast<std::size_t>(opt.frozen_core), nocc = static_cast<std::size_t>(w.nalpha);
  const std::size_t no = nocc - nfc, nv = n - nocc;
  if (no == 0 || nv == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  const Vec& eps = w.eps[0];

  Tape T;
  Consts c;
  {
    Timer tm("cc_integrals");
    // While it fits memory_mb with everything else (AO tensor and first quarter transform, all nmo^4 twice while the
    // blocks are cut, the blocks, about 30 o^2 v^2 of working set): main's route, one transform of all nmo^4. Otherwise
    // the blocks with occupied / virtual columns straight from the AO tensor or bite::mo_eri, never all nmo^4; (ac|bd)
    // and (ia|bc) in memory when they fit what memory_mb leaves, else on disk (MOBlock), applied in rows / slices.
    const double nb = static_cast<double>(scf.basis().nbf()), nn = static_cast<double>(n);
    const double od = static_cast<double>(no), vd = static_cast<double>(nv);
    const double full_route = 8 * (2 * nb * nb * nb * nb + 2 * nn * nn * nn * nn + vd * vd * vd * vd + 2 * od * vd * vd * vd +
                                   37 * od * od * vd * vd);
    if (full_route <= scf.options().memory_mb * 1048576.0) {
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
    const Matrix Co = cols(nfc, no), Cv = cols(nocc, nv);
    const double o = static_cast<double>(no), v = static_cast<double>(nv);
    const bool ovvv_disk = ccdetail::ccsd_ovvv_on_disk(no, nv, scf.options());
    const double others = 8 * ((ovvv_disk ? 0 : 2 * o * v * v * v) + 7 * o * o * v * v + o * o * o * o + 2 * o * o * o * v);
    const double vvvv_bytes = 8 * v * v * v * v;
    // with ovvv on disk the whole rest is the disk budget (read buffers of both)
    const double vvvv_budget =
        ovvv_disk ? std::max(0.0, ccdetail::ccsd_vvvv_budget(no, nv, scf.options()) + 16 * o * v * v * v) / 2
                  : ccdetail::ccsd_vvvv_budget(no, nv, scf.options());
    const bool vvvv_in_memory = vvvv_bytes <= vvvv_budget || scf.options().spill == Spill::Never;
    std::shared_ptr<MOBlock> ovvv_block;
    std::size_t ovvv_batch = 1;
    {
      const MOSource source(scf.basis(), scf.options(), others + (vvvv_in_memory ? vvvv_bytes : 0.0));
      auto block = [&](const char* types) {
        const Matrix* C[4];
        std::size_t dim[4];
        for (int k = 0; k < 4; ++k) C[k] = types[k] == 'o' ? &Co : &Cv, dim[k] = types[k] == 'o' ? no : nv;
        Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
        t.d = source(*C[0], *C[1], *C[2], *C[3]);
        return t;
      };
      // in memory: packed by the symmetry in (c, d) (vvvv_packed); on disk: row by row
      std::function<Tensor(const Tensor&)> vvvv;
      if (vvvv_in_memory) {
        vvvv = vvvv_packed(block("vvvv"), nv);
      } else {
        vvvv = vvvv_from_rows(std::make_shared<MOBlock>(scf.basis(), scf.options(), vvvv_budget, Cv, Cv, Cv, Cv), no, nv,
                              std::max(vvvv_budget, 0.0), scf.options().scratch_dir);
      }
      Tensor foo = tn::make({no, no}), fvv = tn::make({nv, nv});
      for (std::size_t i = 0; i < no; ++i) foo.d[i * no + i] = eps[nfc + i];
      for (std::size_t a = 0; a < nv; ++a) fvv.d[a * nv + a] = eps[nocc + a];
      if (ovvv_disk) {
        ovvv_block = std::make_shared<MOBlock>(scf.basis(), scf.options(), vvvv_budget, Co, Cv, Cv, Cv);
        ovvv_batch = ovvv_block->batch(vvvv_budget / 3);
      }
      c = load_constants(T, block, std::move(vvvv), no, nv, std::move(foo), std::move(fvv), ovvv_block, ovvv_batch);
    }
    }
  }
  const std::size_t base = T.v.size();

  Vec D1, D2;
  denominators(Vec(eps.begin() + nfc, eps.begin() + nocc), Vec(eps.begin() + nocc, eps.begin() + n), D1, D2);

  CCResult res;
  res.e_hf = hf.energy;

  // ---- amplitudes ----
  // memory this tight (the blocks with one occupied index on disk): the DIIS history on disk too
  const std::optional<std::string> diis_dir =
      ccdetail::ccsd_ovvv_on_disk(no, nv, scf.options()) ? std::optional<std::string>(scf.options().scratch_dir) : std::nullopt;
  Amplitudes amp = solve_amplitudes(T, c, base, D1, D2, no, nv, opt, diis_dir);
  Tensor &t1 = amp.t1, &t2 = amp.t2;
  res.iterations = amp.iterations;
  res.e_ccsd_corr = amp.e;
  res.e_ccsd = res.e_hf + res.e_ccsd_corr;
  res.e_total = res.e_ccsd;

  if (opt.triples) {
    Timer tm("cc_triples");
    const Vec eo(eps.begin() + nfc, eps.begin() + nocc), ev(eps.begin() + nocc, eps.end());
    OvvvRows rows{c.s_ovvv ? nullptr : &T.v[c.ovvv], {}, c.s_ovvv ? c.s_ovvv->batch : 1};
    if (c.s_ovvv)
      rows.rows = [s = c.s_ovvv](std::size_t k0, std::size_t nk, double* dst) {
        const Tensor t = s->slices(k0, nk);
        std::copy(t.d.begin(), t.d.end(), dst);
      };
    res.e_triples = triples(t1, t2, rows, T.v[c.ovoo], T.v[c.ovov], eo, ev, scf.options().threads);
    res.e_total += res.e_triples;
  }
  if (!opt.density) return res;

  // ---- Lambda: stationarity of L in t ----
  const Lambda lam = solve_lambda(T, amp, D1, D2, no, nv, opt, diis_dir);
  res.iterations_lambda = lam.iterations;

  // ---- density: dL/df_pq at the converged t and lam is the spin-summed gamma_pq (T.g holds it from the last pass) ----
  Timer tm_density("cc_density");
  Matrix M(n, n);
  {
    const Matrix gam = density_from_gradients(T, c, no, nv);  // spin-summed, active orbitals; M is the alpha density
    for (std::size_t p = 0; p < no + nv; ++p)
      for (std::size_t q = 0; q < no + nv; ++q) M(nfc + p, nfc + q) = 0.5 * gam(p, q);
  }
  for (std::size_t p = 0; p < nocc; ++p) M(p, p) += 1.0;  // HF occupations, frozen core included
  res.D[0] = la::gemm(la::gemm(w.C[0], false, M, false), false, w.C[0], true);
  res.D[1] = res.D[0];
  return res;
}

}  // namespace dusk
