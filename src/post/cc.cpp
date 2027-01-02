// CCSD, (T) and the unrelaxed CCSD and CCSD(T) densities in the spin-orbital basis.
//
// Spin orbitals: all active occupied (alpha, then beta), then all virtual (alpha, then beta); o, v are their counts.
// Amplitude equations: Stanton, Gauss, Watts, Bartlett, J. Chem. Phys. 94, 4334 (1991), with the full Fock matrix
// in the F_ae and F_mi intermediates so that the residual is Omega = RHS - D t and no diagonal is split off.
// Lagrangian L = E(t) + sum lam_ia Omega_ia + 1/4 sum lam_ijab Omega_ijab. dL/dt = 0 gives the Lambda equations,
// dL/df_pq (f the Fock matrix, integrals fixed) is the one-particle density: gamma_pq = <0|(1+Lam) e^-T p^+q e^T|0>.
// Both come from one reverse pass over the recorded residual (tape.hpp). Perturbative triples: Crawford's
// spin-orbital formulae for canonical orbitals. CCSD(T) density: L gets E_(T) added, whose derivatives with respect
// to t (source of the Lambda equations) and to f (density) are typed by hand in triples_energy: the rank-6
// intermediates exist per occupied triple only and never go on the tape.
#include "dusk/cc.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "post/cc_internal.hpp"
#include "post/cc_relaxed.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {
namespace {

using ccdetail::Diis;
using tn::Tape;
using tn::Tensor;
using Vec = std::vector<double>;
using Pair = std::pair<int, double>;

struct Consts {  // tape variables of the constants; the integral blocks are <pq||rs>, named by their o/v pattern
  int foo, fvv, fov, f1;  // Fock blocks f_mi, f_ae, f_me and f_ai (stored [i][a]: the excitation block of the T1 source)
  int oovv, ooov, ovvv, vovv, vvvv, ovvo, oovo, ovov, vvvo, ovoo, oooo;
};
struct Res {
  int E, Om1, Om2;
};

// Omega_ia, Omega_ijab and the energy for amplitudes t1 [i][a], t2 [i][j][a][b] (variables of the tape).
Res residual(Tape& T, const Consts& c, int t1, int t2) {
  auto ei = [&](const char* s, int a, int b, double al = 1.0) { return T.ein(s, a, b, al); };
  auto pm = [&](const char* s, int a) { return T.perm(s, a); };
  auto ad = [&](std::initializer_list<Pair> l) { return T.add(l); };

  const int tta = [&] {
    const int tt = ei("ia,jb->ijab", t1, t1);
    return ad({{tt, 1}, {pm("ijab->ijba", tt), -1}});
  }();
  const int taut = ad({{t2, 1}, {tta, 0.5}}), tau = ad({{t2, 1}, {tta, 1}});

  const int Fae = ad({{c.fvv, 1}, {ei("me,ma->ae", c.fov, t1), -0.5}, {ei("mf,mafe->ae", t1, c.ovvv), 1},
                      {ei("mnaf,mnef->ae", taut, c.oovv), -0.5}});
  const int Fmi = ad({{c.foo, 1}, {ei("ie,me->mi", t1, c.fov), 0.5}, {ei("ne,mnie->mi", t1, c.ooov), 1},
                      {ei("inef,mnef->mi", taut, c.oovv), 0.5}});
  const int Fme = ad({{c.fov, 1}, {ei("nf,mnef->me", t1, c.oovv), 1}});
  const bool ref = tn::reference_kernels;
  const int Wmnij = [&] {
    const int X = ei("je,mnie->mnij", t1, c.ooov);
    return ad({{c.oooo, 1}, {X, 1}, {pm("mnij->mnji", X), -1}, {ei("ijef,mnef->mnij", tau, c.oovv), ref ? 0.25 : 0.5}});
  }();
  // 1/2 sum_ef tau_ijef W_abef. First version (ref): W_abef as a v^4 intermediate. Now its parts meet tau one by one:
  // <ab||ef> in one o^2 v^4 dgemm, the t1 part through sum_ef tau_ijef <am||ef> (o^3 v^3), and the tau part is the
  // same number as the tau part of W_mnij, which therefore counts twice above. Nothing of size v^4 is built or
  // differentiated.
  const int ladder = [&] {
    if (ref) {
      const int Y = ei("mb,amef->abef", t1, c.vovv);
      const int Wabef = ad({{c.vvvv, 1}, {Y, -1}, {pm("abef->baef", Y), 1}, {ei("mnab,mnef->abef", tau, c.oovv), 0.25}});
      return ei("ijef,abef->ijab", tau, Wabef, 0.5);
    }
    const int N = ei("mb,amij->ijab", t1, ei("ijef,amef->amij", tau, c.vovv));
    return ad({{ei("ijef,abef->ijab", tau, c.vvvv), 0.5}, {N, -0.5}, {pm("ijab->ijba", N), 0.5}});
  }();
  const int Wmbej = [&] {
    const int Z = ad({{ei("jf,nb->jnfb", t1, t1), 1}, {t2, 0.5}});
    return ad({{c.ovvo, 1}, {ei("jf,mbef->mbej", t1, c.ovvv), 1}, {ei("nb,mnej->mbej", t1, c.oovo), -1},
               {ei("jnfb,mnef->mbej", Z, c.oovv), -1}});
  }();

  Res r;
  r.Om1 = ad({{c.f1, 1}, {ei("ie,ae->ia", t1, Fae), 1}, {ei("ma,mi->ia", t1, Fmi), -1}, {ei("imae,me->ia", t2, Fme), 1},
              {ei("nf,naif->ia", t1, c.ovov), -1}, {ei("imef,maef->ia", t2, c.ovvv), -0.5},
              {ei("mnae,nmei->ia", t2, c.oovo), -0.5}});

  const int Fbe = ad({{Fae, 1}, {ei("mb,me->be", t1, Fme), -0.5}});
  const int Fmj = ad({{Fmi, 1}, {ei("je,me->mj", t1, Fme), 0.5}});
  const int A1 = ei("ijae,be->ijab", t2, Fbe), A2 = ei("imab,mj->ijab", t2, Fmj);
  const int U = ei("ie,mbej->ibmj", t1, c.ovvo);
  const int B0 = ad({{ei("imae,mbej->ijab", t2, Wmbej), 1}, {ei("ma,ibmj->ijab", t1, U), -1}});
  const int B1 = ad({{B0, 1}, {pm("ijab->jiab", B0), -1}});
  const int B2 = ad({{B1, 1}, {pm("ijab->ijba", B1), -1}});
  const int C0 = ei("ie,abej->ijab", t1, c.vvvo), D0 = ei("ma,mbij->ijab", t1, c.ovoo);
  r.Om2 = ad({{c.oovv, 1}, {A1, 1}, {pm("ijab->ijba", A1), -1}, {A2, -1}, {pm("ijab->jiab", A2), 1},
              {ei("mnab,mnij->ijab", tau, Wmnij), 0.5}, {ladder, 1}, {B2, 1},
              {C0, 1}, {pm("ijab->jiab", C0), -1}, {D0, -1}, {pm("ijab->ijba", D0), 1}});

  r.E = ad({{ei("ia,ia->", c.fov, t1), 1}, {ei("ijab,ijab->", c.oovv, t2), 0.25},
            {ei("jb,jb->", ei("ijab,ia->jb", c.oovv, t1), t1), 0.5}});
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

// The tape constants from the antisymmetrised <pq||rs> over nso spin orbitals (row-major nso^4, the first no of them
// active occupied, the rest virtual) and the Fock blocks; f1 (the T1 source f_ai) is a copy of fov.
Consts load_constants(Tape& T, const Vec& G, std::size_t nso, std::size_t no, Tensor foo, Tensor fvv, Tensor fov) {
  const std::size_t nv = nso - no;
  auto block = [&](const char* types) {
    std::size_t off[4], dim[4];
    for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? 0 : no, dim[k] = types[k] == 'o' ? no : nv;
    Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
    std::size_t idx = 0;
    for (std::size_t p = 0; p < dim[0]; ++p)
      for (std::size_t q = 0; q < dim[1]; ++q)
        for (std::size_t r = 0; r < dim[2]; ++r)
          for (std::size_t s = 0; s < dim[3]; ++s)
            t.d[idx++] = G[(((off[0] + p) * nso + off[1] + q) * nso + off[2] + r) * nso + off[3] + s];
    return t;
  };
  Consts c;
  c.foo = T.leaf(std::move(foo));
  c.fvv = T.leaf(std::move(fvv));
  c.f1 = T.leaf(fov);  // f_ai = f_ia
  c.fov = T.leaf(std::move(fov));
  c.oovv = T.leaf(block("oovv"), false), c.ooov = T.leaf(block("ooov"), false), c.ovvv = T.leaf(block("ovvv"), false);
  c.vovv = T.leaf(block("vovv"), false), c.vvvv = T.leaf(block("vvvv"), false), c.ovvo = T.leaf(block("ovvo"), false);
  c.oovo = T.leaf(block("oovo"), false), c.ovov = T.leaf(block("ovov"), false), c.vvvo = T.leaf(block("vvvo"), false);
  c.ovoo = T.leaf(block("ovoo"), false), c.oooo = T.leaf(block("oooo"), false);
  return c;
}

struct Amplitudes {
  Tensor t1, t2;
  int a1 = 0, a2 = 0;  // their tape variables in the last recorded residual
  Res out{};
  double e = 0;
  int iterations = 0;
};

// Jacobi + DIIS on the amplitude equations from t1 = 0, t2 = MP2 (D1, D2 the Jacobi denominators). The tape keeps the
// last recorded residual.
Amplitudes solve_amplitudes(Tape& T, const Consts& c, std::size_t base, const Vec& D1, const Vec& D2, std::size_t no,
                            std::size_t nv, const CCOptions& opt) {
  Timer tm("cc_amplitudes");  // stage timer of the spin-blocked work (#12)
  Amplitudes r;
  r.t1 = tn::make({no, nv}), r.t2 = T.v[c.oovv];
  Tensor &t1 = r.t1, &t2 = r.t2;
  for (std::size_t m = 0; m < t2.d.size(); ++m) t2.d[m] /= D2[m];
  Diis diis;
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

Matrix gamma_from_tape(const Tape& T, const Consts& c, std::size_t no, std::size_t nv, const CCOptions& opt,
                       const ccdetail::TriplesGrad* tg);

struct LambdaDensity {
  int L = 0;           // tape variable of the Lagrangian L = E + lam1 . Om1 + 1/4 lam2 . Om2 (its last reverse pass is in T.g)
  int iterations = 0;  // Lambda iterations
  Matrix gam;          // gamma_pq = dL/df_pq over the no + nv spin orbitals (not symmetrised)
};

// Lambda: stationarity of L in t by Jacobi + DIIS on lam = lam + dL/dt / D from lam = t, at the converged amplitudes of
// solve_amplitudes; then gamma = dL/df from the last reverse pass. `tg` (CCSD(T) density, else nullptr): dE_(T)/dt is a
// constant source of the Lambda equations and dE_(T)/df adds to gamma (full occupied-occupied and virtual-virtual blocks
// with opt.triples_semicanonical, else the diagonal denominators only; and f_ia).
LambdaDensity solve_lambda_density(Tape& T, const Consts& c, const Amplitudes& amp, const Vec& D1, const Vec& D2, std::size_t no,
                                   std::size_t nv, const CCOptions& opt, const ccdetail::TriplesGrad* tg) {
  const Tensor &t1 = amp.t1, &t2 = amp.t2;
  const int a1 = amp.a1, a2 = amp.a2;
  const Res& out = amp.out;
  LambdaDensity r;
  Tensor l1 = t1, l2 = t2;
  const int vl1 = T.leaf(l1, false), vl2 = T.leaf(l2, false);
  r.L = T.add({{out.E, 1}, {T.ein("ia,ia->", vl1, out.Om1), 1}, {T.ein("ijab,ijab->", vl2, out.Om2), 0.25}});
  {
    Timer tm("cc_lambda");
    Diis diis;
    bool ok = false;
    for (int it = 1; it <= opt.max_iter; ++it) {
      T.v[vl1] = l1, T.v[vl2] = l2;
      T.backward(r.L);
      if (tg) {  // L = E_CCSD + E_(T) + lam * Omega: dE_(T)/dt is a constant source
        for (std::size_t m = 0; m < tg->t1.d.size(); ++m) T.g[a1].d[m] += tg->t1.d[m];
        for (std::size_t m = 0; m < tg->t2.d.size(); ++m) T.g[a2].d[m] += tg->t2.d[m];
      }
      const Tensor &g1 = T.g[a1], &g2 = T.g[a2];
      Tensor r1 = g1, r2 = tn::make(t2.dim);  // r2 = 4 * antisymmetrised g2
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j < no; ++j)
          for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t b = 0; b < nv; ++b)
              r2.d[((i * no + j) * nv + a) * nv + b] = g2.d[((i * no + j) * nv + a) * nv + b] - g2.d[((j * no + i) * nv + a) * nv + b] -
                                                       g2.d[((i * no + j) * nv + b) * nv + a] + g2.d[((j * no + i) * nv + b) * nv + a];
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
  }

  r.gam = gamma_from_tape(T, c, no, nv, opt, tg);
  return r;
}

// gamma_pq = dL/df_pq over the no + nv spin orbitals (not symmetrised) from the last reverse pass of L (in T.g), plus
// dE_(T)/df with `tg` (CCSD(T) density)
Matrix gamma_from_tape(const Tape& T, const Consts& c, std::size_t no, std::size_t nv, const CCOptions& opt,
                       const ccdetail::TriplesGrad* tg) {
  Timer tm_density("cc_density");
  Matrix gam(no + nv, no + nv);
  const Tensor &goo = T.g[c.foo], &gvv = T.g[c.fvv], &gov = T.g[c.fov], &gvo = T.g[c.f1];
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t j = 0; j < no; ++j) gam(i, j) = goo.d[i * no + j];
  for (std::size_t a = 0; a < nv; ++a)
    for (std::size_t b = 0; b < nv; ++b) gam(no + a, no + b) = gvv.d[a * nv + b];
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      gam(i, no + a) = gov.d[i * nv + a];
      gam(no + a, i) = gvo.d[i * nv + a];
    }
  if (tg && opt.triples_semicanonical) {  // dE_(T)/df: full occupied-occupied and virtual-virtual blocks
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j) gam(i, j) += tg->foo.d[i * no + j];
    for (std::size_t a = 0; a < nv; ++a)
      for (std::size_t b = 0; b < nv; ++b) gam(no + a, no + b) += tg->fvv.d[a * nv + b];
  } else if (tg) {  // canonical formula: diagonal elements (denominator) only
    for (std::size_t i = 0; i < no; ++i) gam(i, i) += tg->eo[i];
    for (std::size_t a = 0; a < nv; ++a) gam(no + a, no + a) += tg->ev[a];
  }
  if (tg) {  // and f_ia (disconnected triples)
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = 0; a < nv; ++a) gam(i, no + a) += tg->fov.d[i * nv + a];
  }
  return gam;
}

// Slices of the (T) inputs, cut once (ccdetail::TriplesSlices)
using ccdetail::TriplesSlices;
TriplesSlices triples_slices(const Tensor& t2, const Tensor& gvovv, const Tensor& govoo, std::size_t o, std::size_t v) {
  const std::size_t vv = v * v;
  TriplesSlices s;
  s.Vi.resize(o), s.Ti.resize(o), s.Y.resize(o * o);
  for (std::size_t i = 0; i < o; ++i) {
    s.Vi[i] = Matrix(v, vv);
    for (std::size_t e = 0; e < v; ++e)
      for (std::size_t bc = 0; bc < vv; ++bc) s.Vi[i](e, bc) = gvovv.d[(e * o + i) * vv + bc];
    s.Ti[i] = Matrix(o, vv);
    std::copy(t2.d.begin() + i * o * vv, t2.d.begin() + (i + 1) * o * vv, s.Ti[i].a.begin());
  }
  for (std::size_t j = 0; j < o; ++j)
    for (std::size_t k = 0; k < o; ++k) {
      s.Y[j * o + k] = Matrix(o, v);
      for (std::size_t m = 0; m < o; ++m)
        for (std::size_t a = 0; a < v; ++a) s.Y[j * o + k](m, a) = govoo.d[((m * v + a) * o + j) * o + k];
    }
  return s;
}

// Spin orbitals in spin order (TriplesSlices::sectors): the first oa occupied and the first va virtual ones alpha.
// C, V and every (T) derivative of a triple with S beta occupied spin orbitals vanish outside the boxes of abc with
// s_a + s_b + s_c = S; in a box, the summed e of t_yz^ae <ex||bc> and m of <ma||yz> t_xm^bc have the spin
// s_b + s_c - s_x (none when that is not 0 or 1).
struct SpinRanges {
  struct Box {
    std::size_t a0, na, b0, nb, c0, nc, e0, ne, m0, nm;
    int sb, se;  // spins of b and of the summed e (se: -1 if none)
  };
  std::size_t oa, va, o, v;
  bool sectors;
  SpinRanges(const TriplesSlices& s, std::size_t o_, std::size_t v_) : oa(s.oa), va(s.va), o(o_), v(v_), sectors(s.sectors) {}
  int occ_spin(std::size_t p) const { return p < oa ? 0 : 1; }
  std::size_t v0(int t) const { return t ? va : 0; }
  std::size_t vn(int t) const { return t ? v - va : va; }
  // f(Box) for every box of a triple with S beta spin orbitals, sx: spin of the x of the term (e, m: none if sx = -1)
  template <class F>
  void boxes(int S, int sx, F f) const {
    for (int sa = 0; sa < 2; ++sa)
      for (int sb = 0; sb < 2; ++sb) {
        const int sc = S - sa - sb, se = sb + sc - sx;
        if (sc < 0 || sc > 1) continue;
        Box q{v0(sa), vn(sa), v0(sb), vn(sb), v0(sc), vn(sc), 0, 0, 0, 0, sb, -1};
        if (sx >= 0 && (se == 0 || se == 1)) q.e0 = v0(se), q.ne = vn(se), q.m0 = se ? oa : 0, q.nm = se ? o - oa : oa, q.se = se;
        if (q.na && q.nb && q.nc) f(q);
      }
  }
  // f(Box) for the boxes where a triple with S beta spin orbitals can be non-zero: with sectors those of boxes(S, -1),
  // else one box of all abc. nnz(S): their elements, the length of a triple stored by its boxes (box after box, each
  // [a][b][c])
  template <class F>
  void support(int S, F f) const {
    if (sectors) return boxes(S, -1, f);
    f(Box{0, v, 0, v, 0, v, 0, 0, 0, 0, 0, -1});
  }
  std::size_t nnz(int S) const {
    std::size_t n = 0;
    support(S, [&](const Box& q) { n += q.na * q.nb * q.nc; });
    return n;
  }
  // the <ex||bc> slice of x (spin sx) at row b of a box with a summed e (TriplesSlices::sectors: its block, else the
  // dense slice) and the stride of its rows e
  const double* vi(const TriplesSlices& s, std::size_t x, const Box& q, std::size_t b, std::size_t& ld) const {
    if (!sectors) return ld = v * v, s.Vi[x].a.data() + q.e0 * v * v + b * v + q.c0;
    ld = q.nb * q.nc;
    return s.Vi[x].a.data() + ccdetail::vovv_block_offset(occ_spin(x), q.se, q.sb, va, v - va) + (b - q.b0) * q.nc;
  }
};

// C = D t_c (conn) and V = D t_d (disc) of the triple (i, j, k) of distinct occupied spin orbitals in this order, all
// abc (formulae above triples_energy); h and hd are scratch of v^3. P(a/bc) is linear, so the three P(i/jk) terms are
// summed first (two dgemm each, straight into h) and P(a/bc) is applied once to each sum.
void triples_cv(std::size_t i, std::size_t j, std::size_t k, const Tensor& t1, const Tensor& t2, const Tensor& goovv,
                const Tensor& fov, const TriplesSlices& s, std::size_t o, std::size_t v, Vec& conn, Vec& disc, Vec& h, Vec& hd) {
  const std::size_t vv = v * v;
  // out = P(a/bc) x = x(abc) - x(bac) - x(cba); the last term in tiles of a and c (its reads run along a)
  auto pabc = [&](const Vec& x, Vec& out) {
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) {
        const double *xab = &x[(a * v + b) * v], *xba = &x[(b * v + a) * v];
        double* y = &out[(a * v + b) * v];
        for (std::size_t c = 0; c < v; ++c) y[c] = xab[c] - xba[c];
      }
    constexpr std::size_t T = 16;
    for (std::size_t b = 0; b < v; ++b)
      for (std::size_t a0 = 0; a0 < v; a0 += T)
        for (std::size_t c0 = 0; c0 < v; c0 += T)
          for (std::size_t c = c0; c < std::min(v, c0 + T); ++c) {
            const double* xc = &x[(c * v + b) * v];
            for (std::size_t a = a0; a < std::min(v, a0 + T); ++a) out[(a * v + b) * v + c] -= xc[a];
          }
  };
  std::fill(h.begin(), h.end(), 0.0);
  std::fill(hd.begin(), hd.end(), 0.0);
  const std::size_t perm[3][3] = {{i, j, k}, {j, i, k}, {k, j, i}};
  const SpinRanges sr(s, o, v);
  for (int p = 0; p < 3; ++p) {
    const std::size_t x = perm[p][0], y = perm[p][1], z = perm[p][2];
    const double w = p == 0 ? 1.0 : -1.0;
    const double* tyz = t2.d.data() + (y * o + z) * vv;
    // h[a][bc] += w (sum_e t_yz^ae <ex||bc> - sum_m <ma||yz> t_xm^bc)
    if (s.sectors) {  // per spin box of abc, row b at a time; e and m have the spin s_b + s_c - s_x
      sr.boxes(sr.occ_spin(i) + sr.occ_spin(j) + sr.occ_spin(k), sr.occ_spin(x), [&](const SpinRanges::Box& q) {
        for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b) {
          double* hb = h.data() + q.a0 * vv + b * v + q.c0;
          std::size_t ld = 0;
          const double* vb = q.ne ? sr.vi(s, x, q, b, ld) : nullptr;  // sets ld: not in the argument list below
          if (q.ne)
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)q.na, (int)q.nc, (int)q.ne, w, tyz + q.a0 * v + q.e0, (int)v,
                        vb, (int)ld, 1.0, hb, (int)vv);
          if (q.nm)
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)q.na, (int)q.nc, (int)q.nm, -w, s.Y[y * o + z].a.data() + q.m0 * v + q.a0,
                        (int)v, s.Ti[x].a.data() + q.m0 * vv + b * v + q.c0, (int)vv, 1.0, hb, (int)vv);
        }
      });
    } else {
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)v, (int)vv, (int)v, w, tyz, (int)v, s.Vi[x].a.data(), (int)vv,
                  1.0, h.data(), (int)vv);
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)v, (int)vv, (int)o, -w, s.Y[y * o + z].a.data(), (int)v,
                  s.Ti[x].a.data(), (int)vv, 1.0, h.data(), (int)vv);
    }
    const double* gyz = goovv.d.data() + (y * o + z) * vv;
    for (std::size_t a = 0; a < v; ++a) {
      const double ta = w * t1.d[x * v + a], fa = w * fov.d[x * v + a];
      if (ta == 0.0 && fa == 0.0) continue;
      double* r = &hd[a * vv];
      for (std::size_t bc = 0; bc < vv; ++bc) r[bc] += ta * gyz[bc] + fa * tyz[bc];
    }
  }
  pabc(h, conn);
  pabc(hd, disc);
}

// (T) with the first occupied index turned to the spin orbital sum_i coef_i |i> (issue #10, local correlation):
//   E_c = 1/36 sum_jk sum_abc (sum_i coef_i C_ijk^abc) (sum_i coef_i (C + V)_ijk^abc / d_ijk^abc),
// the summand of triples_energy over all ordered (i, j, k); for the rows coef of an orthogonal matrix the E_c add up to
// the canonical (T). Both factors are antisymmetric in (j, k): j < k only, counted twice. Diagonal Fock blocks.
double triples_central(const Tensor& t1, const Tensor& t2, const Tensor& gvovv, const Tensor& govoo, const Tensor& goovv,
                       const Tensor& fov, const Vec& eo, const Vec& ev, const Vec& coef) {
  const std::size_t o = eo.size(), v = ev.size(), vvv = v * v * v;
  const TriplesSlices s = triples_slices(t2, gvovv, govoo, o, v);
  Vec conn(vvv), disc(vvv), h(vvv), hd(vvv), Cr(vvv), Yr(vvv);
  double e = 0;
  for (std::size_t j = 0; j < o; ++j)
    for (std::size_t k = j + 1; k < o; ++k) {
      std::fill(Cr.begin(), Cr.end(), 0.0);
      std::fill(Yr.begin(), Yr.end(), 0.0);
      bool any = false;
      for (std::size_t i = 0; i < o; ++i) {
        const double ci = coef[i];
        if (ci == 0.0 || i == j || i == k) continue;
        any = true;
        triples_cv(i, j, k, t1, t2, goovv, fov, s, o, v, conn, disc, h, hd);
        for (std::size_t a = 0; a < v; ++a)
          for (std::size_t b = 0; b < v; ++b)
            for (std::size_t c = 0; c < v; ++c) {
              const std::size_t n = (a * v + b) * v + c;
              const double d = eo[i] + eo[j] + eo[k] - ev[a] - ev[b] - ev[c];
              Cr[n] += ci * conn[n];
              Yr[n] += ci * (conn[n] + disc[n]) / d;
            }
      }
      if (!any) continue;
      double x = 0;
      for (std::size_t n = 0; n < vvv; ++n) x += Cr[n] * Yr[n];
      e += 2 * x;
    }
  return e / 36.0;
}

}  // namespace

namespace ccdetail {

// (T): E = 1/36 sum t_c D (t_c + t_d) over all ijkabc = 1/6 sum over i<j<k and all abc = 1/6 sum C (C + V) / d with
//   C = D t_c = P(i/jk) P(a/bc) [ sum_e t_jk^ae <ei||bc> - sum_m t_im^bc <ma||jk> ],
//   V = D t_d = P(i/jk) P(a/bc) [ t_i^a <jk||bc> + f_ia t_jk^bc ],   d = e_i + e_j + e_k - e_a - e_b - e_c,
// e the diagonal Fock elements (f_ia = 0 and e the orbital energies for a Hartree-Fock reference).
// With `grad`: X = dE/dC = (2C + V)/d and Y = dE/dV = C/d are antisymmetric like C, so over all ordered ijk
//   dE = 1/4 sum X_ijkabc [ sum_e dt_jk^ae <ei||bc> - sum_m dt_im^bc <ma||jk> ] + 1/4 sum Y_ijkabc [ dt_i^a <jk||bc> + df_ia t_jk^bc ]
// and dE/de_i = -1/6 sum over the triples with i of sum_abc C (C + V)/d^2, dE/de_a = +1/2 sum_{i<j<k} sum_bc of the same.
// Off-diagonal Fock elements (grad->fock_blocks; issue #46). The orbital-invariant (T) energy is the semicanonical one,
// for any f: E = 1/36 <C| Dt^-1 |C + V> with (Dt x)_ijk^abc = sum_l (f_il x_ljk + f_jl x_ilk + f_kl x_ijl) - sum_d
// (f_ad x_ijk^dbc + ...), C and V independent of f_oo and f_vv. With t = Dt^-1 C, z = Dt^-1 (C + V) (= C/d and
// (C + V)/d where the blocks are diagonal) dE = -1/36 <t| dDt |z>, so
//   dE/df_il = -1/12 sum_{jk abc} t_ijk^abc z_ljk^abc = -1/6 sum_{j<k} sum_abc t_ijk z_ljk,
//   dE/df_ad = +1/12 sum_{ijk bc} t_ijk^abc z_ijk^dbc = +1/2 sum_{i<j<k} sum_bc t_ijk^abc z_ijk^dbc,
// whose diagonals are dE/de_i and dE/de_a above. The vv block comes with the loop over i<j<k; the oo block pairs two
// triples that share j<k and takes a second loop over (j<k, every i): over the t and z kept from the first loop (2 v^3
// doubles per triple, TriplesGrad::keep_bytes), else recomputed there, three times per triple.
double triples_energy(const Tensor& t1, const Tensor& t2, const Tensor& gvovv, const Tensor& govoo, const Tensor& goovv,
                      const Tensor& fov, const Vec& eo, const Vec& ev, TriplesGrad* grad, std::vector<Vec>* t3) {
  return triples_energy(triples_slices(t2, gvovv, govoo, eo.size(), ev.size()), t1, t2, goovv, fov, eo, ev, grad, t3);
}

double triples_energy(const TriplesSlices& sl, const Tensor& t1, const Tensor& t2, const Tensor& goovv, const Tensor& fov,
                      const Vec& eo, const Vec& ev, TriplesGrad* grad, std::vector<Vec>* t3) {
  const std::size_t o = eo.size(), v = ev.size(), vv = v * v;
  const std::vector<Matrix>& Vi = sl.Vi;
  const std::vector<Matrix>& Y = sl.Y;
  const std::vector<std::size_t> dim_vovv = {v, o, v, v}, dim_ovoo = {o, v, o, o};  // of <ei||bc> and <ma||jk>
  const SpinRanges sr(sl, o, v);
  // with sectors the <ex||bc> slices and dE/d<ex||bc> are stored by spin blocks (vovv_block_offset), else dense
  const std::size_t vovv_size = sl.sectors ? vovv_slices_size(sl.oa, o, sl.va, v) : o * v * vv;
  const std::vector<std::size_t> dim_gvovv = sl.sectors ? std::vector<std::size_t>{vovv_size} : dim_vovv;
  if (grad) {
    grad->t1 = tn::make(t1.dim), grad->t2 = tn::make(t2.dim), grad->fov = tn::make(t1.dim);
    grad->eo.assign(o, 0.0), grad->ev.assign(v, 0.0);
    if (grad->ints) grad->gvovv = tn::make(dim_gvovv), grad->govoo = tn::make(dim_ovoo), grad->goovv = tn::make(goovv.dim);
    if (grad->fock_blocks) grad->foo = tn::make({o, o}), grad->fvv = tn::make({v, v});
  }
  const bool blocks = grad && grad->fock_blocks;
  const std::size_t vvv = v * vv, ntri = o * (o - 1) * (o - 2) / 6;
  // a triple with S beta spin orbitals is stored (kept, rows of the oo pass) by the boxes of abc where it can be
  // non-zero, nnz[S] elements (all v^3 without sectors); a row of the oo pass is at most `row` long
  std::size_t nnz[4], row = 0;
  for (int S = 0; S < 4; ++S) nnz[S] = sr.nnz(S), row = std::max(row, nnz[S]);
  std::vector<std::size_t> id(o * o * o, 0);  // position of the triple i<j<k in the loop order (and in t3)
  std::vector<std::array<std::size_t, 3>> tri;
  std::vector<std::size_t> kat;  // start of the triple in Tk, Zk
  tri.reserve(ntri), kat.reserve(ntri + 1), kat.push_back(0);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = i + 1; j < o; ++j)
      for (std::size_t k = j + 1; k < o; ++k) {
        id[(i * o + j) * o + k] = tri.size(), tri.push_back({i, j, k});
        kat.push_back(kat.back() + nnz[sr.occ_spin(i) + sr.occ_spin(j) + sr.occ_spin(k)]);
      }
  // t and z of every triple kept for the oo pass when they fit grad->keep_bytes less this function's own buffers (the
  // slices, the derivative tensors and the rows of the oo pass); otherwise that pass recomputes them
  bool keep = false;
  double rest = 0;  // what keep_bytes leaves after that, for the buffers of the threads after the first
  if (grad) {
    // (2 o v^3 covers the rows of the oo pass, or without blocks the first thread's scratch; with sectors the rows are
    // 2 o `row`, and the first thread's scratch 7 v^3)
    const std::size_t rows = sl.sectors && blocks ? std::max(2 * o * row, 7 * vvv) : 2 * o * vvv;
    double own = 8.0 * double(vovv_size + o * o * vv + o * o * o * v + rows + o * o * o);
    for (const Tensor* x : {&grad->t1, &grad->t2, &grad->fov, &grad->gvovv, &grad->govoo, &grad->goovv}) own += 8.0 * double(x->d.size());
    const double need = 16.0 * double(kat.back());
    keep = blocks && need + own <= grad->keep_bytes;
    rest = grad->keep_bytes - own - (keep ? need : 0.0);
    if (blocks && !keep && grad->verbose)
      std::printf("     (T) density: the triples need %.0f MB, more than memory_mb leaves: recomputed for the occupied block\n",
                  need / 1048576.0);
  }
  if (grad) grad->kept = keep;
  Vec Tk(keep ? kat.back() : 0), Zk(keep ? kat.back() : 0);
  const std::size_t t3base = t3 ? t3->size() : 0;
  if (t3) t3->resize(t3base + ntri);

  // One triple per iteration, threads over the triples (static round robin, so the sums below do not depend on timing).
  // Each thread keeps its own derivative sums, added in thread order at the end; the first thread's sums are grad's own
  // tensors (they start at zero), so one thread holds nothing extra.
  // shortcut: each further thread holds its own copies of the derivative tensors (o^2 v^2, with grad->ints also o v^3),
  // as many threads as keep_bytes leaves room for (keep_bytes is infinite for mpn, which has no memory limit), upgrade
  // to shared sums with per-block locks when that memory hurts
  struct Acc {
    Tensor t1, t2, fov, gvovv, govoo, goovv, fvv;
    Vec eo, ev;
  };
  int nt = omp_get_max_threads();
  if (grad && std::isfinite(grad->keep_bytes)) {
    double per = 8.0 * double(7 * vvv + t2.d.size() + 2 * t1.d.size() + o + v + (blocks ? vv : 0));
    if (grad->ints) per += 8.0 * double(vovv_size + o * o * o * v + goovv.d.size() + o * v);
    nt = static_cast<int>(std::clamp(1.0 + std::floor(std::max(rest, 0.0) / per), 1.0, double(nt)));
  }
  nt = std::max(1, std::min<int>(nt, static_cast<int>(std::max<std::size_t>(ntri, 1))));
  std::vector<Acc> acc(grad ? nt : 0);
  if (grad) {  // the first thread sums into grad's tensors (moved back below)
    Acc& a = acc[0];
    a.t1 = std::move(grad->t1), a.t2 = std::move(grad->t2), a.fov = std::move(grad->fov), a.eo = std::move(grad->eo);
    a.ev = std::move(grad->ev), a.gvovv = std::move(grad->gvovv), a.govoo = std::move(grad->govoo), a.goovv = std::move(grad->goovv);
    a.fvv = std::move(grad->fvv);
  }
  Vec et(ntri, 0.0);
  OmpExceptions ex;
  std::optional<Timer> tm_first(std::in_place, "t3_first");
  std::optional<blas::ThreadScope> serial_blas(std::in_place, 1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    const int me = omp_get_thread_num();
    Vec conn, disc, h, hd, Xm, Ym, Zm, B2;
    Acc* A = grad ? &acc[me] : nullptr;
    ex.run([&] {
      conn.resize(vvv), disc.resize(vvv), h.resize(vvv), hd.resize(vvv);
      if (grad) {
        Xm.resize(vvv), Ym.resize(vvv), B2.resize(o * v);
        if (blocks) Zm.resize(vvv);
        if (me == 0) return;
        A->t1 = tn::make(t1.dim), A->t2 = tn::make(t2.dim), A->fov = tn::make(t1.dim);
        A->eo.assign(o, 0.0), A->ev.assign(v, 0.0);
        if (grad->ints) A->gvovv = tn::make(dim_gvovv), A->govoo = tn::make(dim_ovoo), A->goovv = tn::make(goovv.dim);
        if (blocks) A->fvv = tn::make({v, v});
      }
    });
#pragma omp for schedule(static, 1)
    for (std::ptrdiff_t nn = 0; nn < (std::ptrdiff_t)ntri; ++nn)
      ex.run([&] {
        const std::size_t n = (std::size_t)nn, i = tri[n][0], j = tri[n][1], k = tri[n][2];
        triples_cv(i, j, k, t1, t2, goovv, fov, sl, o, v, conn, disc, h, hd);
        double* t3n = nullptr;
        if (t3) (*t3)[t3base + n].assign(vvv, 0.0), t3n = (*t3)[t3base + n].data();
        double e = 0, q = 0;  // q = sum_abc C (C + V) / d^2
        for (std::size_t a = 0; a < v; ++a) {
          double qa = 0;
          for (std::size_t b = 0; b < v; ++b)
            for (std::size_t c = 0; c < v; ++c) {
              const std::size_t m = (a * v + b) * v + c;
              const double d = eo[i] + eo[j] + eo[k] - ev[a] - ev[b] - ev[c];
              e += conn[m] * (conn[m] + disc[m]) / d;
              if (t3n) t3n[m] = conn[m] / d;
              if (grad) {
                qa += conn[m] * (conn[m] + disc[m]) / (d * d);
                Xm[m] = (2 * conn[m] + disc[m]) / d;
                Ym[m] = conn[m] / d;
                if (blocks) Zm[m] = (conn[m] + disc[m]) / d;
              }
            }
          if (grad) A->ev[a] += 0.5 * qa;
          q += qa;
        }
        et[n] = e;
        if (!grad) return;
        A->eo[i] -= q / 6, A->eo[j] -= q / 6, A->eo[k] -= q / 6;
        const int S = sr.occ_spin(i) + sr.occ_spin(j) + sr.occ_spin(k);  // beta spin orbitals of the triple (sectors)
        if (keep) {  // by the boxes of the triple (all of t and z: zero outside them)
          double *tk = Tk.data() + kat[n], *zk = Zk.data() + kat[n];
          sr.support(S, [&](const SpinRanges::Box& q) {
            for (std::size_t a = q.a0; a < q.a0 + q.na; ++a)
              for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b, tk += q.nc, zk += q.nc) {
                std::copy_n(Ym.data() + (a * v + b) * v + q.c0, q.nc, tk);
                std::copy_n(Zm.data() + (a * v + b) * v + q.c0, q.nc, zk);
              }
          });
        }
        if (blocks && sl.sectors)  // dE/df_ad += 1/2 sum_bc t^abc z^dbc: d has the spin of a
          sr.boxes(S, -1, [&](const SpinRanges::Box& q) {
            for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b) {
              const std::size_t at = q.a0 * vv + b * v + q.c0;
              cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)q.na, (int)q.na, (int)q.nc, 0.5, Ym.data() + at, (int)vv,
                          Zm.data() + at, (int)vv, 1.0, A->fvv.d.data() + q.a0 * v + q.a0, (int)v);
            }
          });
        else if (blocks)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)v, (int)v, (int)vv, 0.5, Ym.data(), (int)vv, Zm.data(), (int)vv, 1.0,
                      A->fvv.d.data(), (int)v);
        // all six orders (x, y, z) of the triple, X and Y carrying the sign of the permutation
        const std::size_t all[6][3] = {{i, j, k}, {j, k, i}, {k, i, j}, {j, i, k}, {k, j, i}, {i, k, j}};
        for (int p = 0; p < 6; ++p) {
          const std::size_t x = all[p][0], y = all[p][1], z = all[p][2];
          const double w = p < 3 ? 0.25 : -0.25;
          // t2[yz][a][e] += w sum_bc X_abc <ex||bc>;  t2[x][m][bc] -= w sum_a <ma||yz> X_abc
          if (sl.sectors) {  // per spin box of abc, row b at a time (e, m: spin s_b + s_c - s_x)
            sr.boxes(S, sr.occ_spin(x), [&](const SpinRanges::Box& q) {
              for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b) {
                const double* xb = Xm.data() + q.a0 * vv + b * v + q.c0;
                std::size_t ld = 0;
                const double* vb = q.ne ? sr.vi(sl, x, q, b, ld) : nullptr;  // sets ld: not in the argument list below
                if (q.ne)
                  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)q.na, (int)q.ne, (int)q.nc, w, xb, (int)vv, vb, (int)ld, 1.0,
                              A->t2.d.data() + (y * o + z) * vv + q.a0 * v + q.e0, (int)v);
                if (q.nm)
                  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)q.nm, (int)q.nc, (int)q.na, -w,
                              Y[y * o + z].a.data() + q.m0 * v + q.a0, (int)v, xb, (int)vv, 1.0,
                              A->t2.d.data() + (x * o + q.m0) * vv + b * v + q.c0, (int)vv);
              }
            });
          } else {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)v, (int)v, (int)vv, w, Xm.data(), (int)vv, Vi[x].a.data(), (int)vv,
                        1.0, A->t2.d.data() + (y * o + z) * vv, (int)v);
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)o, (int)vv, (int)v, -w, Y[y * o + z].a.data(), (int)v, Xm.data(),
                        (int)vv, 1.0, A->t2.d.data() + x * o * vv, (int)vv);
          }
          for (std::size_t a = 0; a < v; ++a) {
            double s1 = 0, sf = 0;
            for (std::size_t bc = 0; bc < vv; ++bc) {
              s1 += Ym[a * vv + bc] * goovv.d[(y * o + z) * vv + bc];
              sf += Ym[a * vv + bc] * t2.d[(y * o + z) * vv + bc];
            }
            A->t1.d[x * v + a] += w * s1;
            A->fov.d[x * v + a] += w * sf;
          }
          if (grad->ints) {  // the same terms differentiated with respect to <ex||bc>, <ma||yz> and <yz||bc>
            // gvovv[e][x][bc] += w sum_a t_yz^ae X_abc (rows e of stride o v^2; with sectors the spin block (e, b) of
            // x, row b at a time: e has the spin s_b + s_c - s_x, X and t are zero outside the boxes)
            if (sl.sectors) {
              double* gx = A->gvovv.d.data() + vovv_slice_offset(x, sl.oa, sl.va, v);
              sr.boxes(S, sr.occ_spin(x), [&](const SpinRanges::Box& q) {
                if (!q.ne) return;
                double* gb = gx + vovv_block_offset(sr.occ_spin(x), q.se, q.sb, sl.va, v - sl.va);
                for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b)
                  cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)q.ne, (int)q.nc, (int)q.na, w,
                              t2.d.data() + (y * o + z) * vv + q.a0 * v + q.e0, (int)v, Xm.data() + q.a0 * vv + b * v + q.c0, (int)vv,
                              1.0, gb + (b - q.b0) * q.nc, (int)(q.nb * q.nc));
              });
            } else {
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)v, (int)vv, (int)v, w, t2.d.data() + (y * o + z) * vv, (int)v,
                          Xm.data(), (int)vv, 1.0, A->gvovv.d.data() + x * vv, (int)(o * vv));
            }
            // B2[m][a] = sum_bc t_xm^bc X_abc
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)o, (int)v, (int)vv, 1.0, sl.Ti[x].a.data(), (int)vv, Xm.data(),
                        (int)vv, 0.0, B2.data(), (int)v);
            for (std::size_t m = 0; m < o; ++m)
              for (std::size_t a = 0; a < v; ++a) A->govoo.d[((m * v + a) * o + y) * o + z] -= w * B2[m * v + a];
            // goovv[yz][bc] += w sum_a t_x^a Y_abc
            cblas_dgemv(CblasRowMajor, CblasTrans, (int)v, (int)vv, w, Ym.data(), (int)vv, t1.d.data() + x * v, 1, 1.0,
                        A->goovv.d.data() + (y * o + z) * vv, 1);
          }
        }
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  serial_blas.reset();
  tm_first.reset();
  double e = 0;
  for (double x : et) e += x;
  if (grad) {  // the threads' sums in thread order
    auto add = [](Tensor& to, const Tensor& from) {
      for (std::size_t m = 0; m < from.d.size(); ++m) to.d[m] += from.d[m];
    };
    Acc& a0 = acc[0];
    grad->t1 = std::move(a0.t1), grad->t2 = std::move(a0.t2), grad->fov = std::move(a0.fov), grad->eo = std::move(a0.eo);
    grad->ev = std::move(a0.ev), grad->gvovv = std::move(a0.gvovv), grad->govoo = std::move(a0.govoo), grad->goovv = std::move(a0.goovv);
    grad->fvv = std::move(a0.fvv);
    for (std::size_t th = 1; th < acc.size(); ++th) {
      const Acc& a = acc[th];
      if (a.eo.empty()) continue;  // a smaller team than nt (nested call, OMP_THREAD_LIMIT, OMP_DYNAMIC)
      add(grad->t1, a.t1), add(grad->t2, a.t2), add(grad->fov, a.fov);
      for (std::size_t m = 0; m < o; ++m) grad->eo[m] += a.eo[m];
      for (std::size_t m = 0; m < v; ++m) grad->ev[m] += a.ev[m];
      if (grad->ints) add(grad->gvovv, a.gvovv), add(grad->govoo, a.govoo), add(grad->goovv, a.goovv);
      if (blocks) add(grad->fvv, a.fvv);
    }
    acc.clear();
  }
  if (blocks) {  // dE/df_il = -1/6 sum_{j<k} sum_abc t_ijk z_ljk: rows i of t and z per pair j<k (rows j, k zero)
    // shortcut: when t and z of all triples (o^3 v^3 / 3 doubles) do not fit keep_bytes, the C and V of every triple are
    // computed again here, three times per triple, upgrade with blocks of kept triples when such jobs take long
    // Rows stored by the boxes of their triple (SpinRanges::support; all v^3 without sectors): with sectors the rows i of
    // one spin share the boxes, and t_ijk z_ljk vanishes for i, l of different spins (disjoint boxes), so G is summed per
    // spin block of rows
    Matrix Tr(o, row), Zr(o, row);
    std::vector<std::array<Vec, 4>> scratch(keep ? 0 : nt);  // conn, disc, h, hd of each thread
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t k = j + 1; k < o; ++k) {
        const int Sjk = sr.occ_spin(j) + sr.occ_spin(k);
        auto len = [&](std::size_t i) { return nnz[sr.occ_spin(i) + Sjk]; };  // of row i
        for (std::size_t r : {j, k}) {
          std::fill_n(Tr.a.begin() + r * row, row, 0.0);
          std::fill_n(Zr.a.begin() + r * row, row, 0.0);
        }
        {
          Timer tm_rows("t3_oo_rows");
          OmpExceptions ex2;
          blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel for schedule(static, 1) num_threads(nt)
          for (std::ptrdiff_t ii = 0; ii < (std::ptrdiff_t)o; ++ii)
            ex2.run([&] {
              const std::size_t i = (std::size_t)ii;
              if (i == j || i == k) return;
              if (keep) {  // the kept triple of {i, j, k} in ascending order; (j, i, k) is odd, (j, k, i) even
                const std::size_t at = id[i < j ? (i * o + j) * o + k : i < k ? (j * o + i) * o + k : (j * o + k) * o + i];
                const double sg = j < i && i < k ? -1.0 : 1.0;
                const std::size_t nl = len(i);
                for (std::size_t n = 0; n < nl; ++n) Tr(i, n) = sg * Tk[kat[at] + n], Zr(i, n) = sg * Zk[kat[at] + n];
                return;
              }
              const int saved = blas::set_num_threads_local(1);
              std::array<Vec, 4>& s = scratch[omp_get_thread_num()];
              for (Vec& x : s) x.resize(vvv);
              triples_cv(i, j, k, t1, t2, goovv, fov, sl, o, v, s[0], s[1], s[2], s[3]);
              double *tr = &Tr(i, 0), *zr = &Zr(i, 0);
              sr.support(sr.occ_spin(i) + Sjk, [&](const SpinRanges::Box& q) {
                for (std::size_t a = q.a0; a < q.a0 + q.na; ++a)
                  for (std::size_t b = q.b0; b < q.b0 + q.nb; ++b) {
                    const double dab = eo[i] + eo[j] + eo[k] - ev[a] - ev[b];
                    const std::size_t n0 = (a * v + b) * v;
                    for (std::size_t c = q.c0; c < q.c0 + q.nc; ++c) {
                      const double d = dab - ev[c];
                      *tr++ = s[0][n0 + c] / d;
                      *zr++ = (s[0][n0 + c] + s[1][n0 + c]) / d;
                    }
                  }
              });
              blas::set_num_threads_local(saved);
            });
          ex2.rethrow();
        }
        {
          // G = Tr Zr^T (o x o, summed over v^3): a threaded dgemm of this shape is slow on a pthreads OpenBLAS (thread
          // hand-over per call, 6x slower than MKL on allyl), so fixed chunks of the summed index (independent of the
          // thread count), each a sequential dgemm into its own o x o buffer, added in chunk order
          Timer tm_gemm("t3_oo_gemm");
          // rows [r0, r0 + nr) of length L: with sectors per spin of i, else all rows (length v^3)
          const std::size_t span[2][2] = {{0, sl.sectors ? sl.oa : o}, {sl.sectors ? sl.oa : o, o}};
          for (const auto& sp : span) {
            const std::size_t r0 = sp[0], nr = sp[1] - sp[0];
            if (nr == 0) continue;
            const std::size_t L = len(r0);
            const std::size_t nch = std::max<std::size_t>(1, std::min<std::size_t>(L, 16)), cl = (L + nch - 1) / nch;
            std::vector<double> part(nch * nr * nr, 0.0);
            OmpExceptions ex3;
            blas::ThreadScope serial_blas(1);  // set before the region (OpenBLAS: one global count)
#pragma omp parallel for schedule(static, 1) num_threads(nt)
            for (std::ptrdiff_t cc = 0; cc < (std::ptrdiff_t)nch; ++cc)
              ex3.run([&] {
                const std::size_t c0 = (std::size_t)cc * cl, c1 = std::min(L, c0 + cl);
                if (c0 >= c1) return;
                const int saved = blas::set_num_threads_local(1);
                cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)nr, (int)nr, (int)(c1 - c0), 1.0, Tr.data() + r0 * row + c0,
                            (int)row, Zr.data() + r0 * row + c0, (int)row, 0.0, part.data() + (std::size_t)cc * nr * nr, (int)nr);
                blas::set_num_threads_local(saved);
              });
            ex3.rethrow();
            for (std::size_t c = 0; c < nch; ++c)
              for (std::size_t a = 0; a < nr; ++a)
                for (std::size_t b = 0; b < nr; ++b) grad->foo.d[(r0 + a) * o + r0 + b] -= part[(c * nr + a) * nr + b] / 6;
          }
        }
      }
  }
  return e / 6.0;
}

SOIntegrals so_integrals(SCF& scf, const Wavefunction& w, int nfc, const char* who, MOIntegrals* keep_mo) {
  if (scf.options().method != "hf") throw std::invalid_argument(std::string(who) + ": the reference must be Hartree-Fock");
  if ((scf.density_fitted() || scf.options().jk == JKMethod::COSX)) throw std::invalid_argument(std::string(who) + ": the reference must use exact integrals, not RI or COSX");
  if (w.restricted_open) throw std::invalid_argument(std::string(who) + ": restricted open-shell references are not supported");
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument(std::string(who) + ": bad number of frozen core orbitals");
  const int n = static_cast<int>(w.nmo);
  const int nocc[2] = {w.nalpha, w.nbeta};
  SOIntegrals r;
  auto& so = r.so;
  for (int s = 0; s < 2; ++s)
    for (int i = nfc; i < nocc[s]; ++i) so.push_back({s, i});
  const std::size_t no = r.no = so.size();
  for (int s = 0; s < 2; ++s)
    for (int a = nocc[s]; a < n; ++a) so.push_back({s, a});
  const std::size_t nso = so.size(), nv = r.nv = nso - no;
  if (no == 0 || nv == 0) throw std::invalid_argument(std::string(who) + ": no correlated electrons or no virtual orbitals");

  // the blocks of <pq||rs> straight from the spin-pair MO integrals (no (2 nmo)^4 tensor): <pq||rs> = (pr|qs) - (ps|qr),
  // each term where the spins allow it
  // shortcut: the three nmo^4 spin-pair blocks of mo_integrals in memory, upgrade to per-block integrals (MOSource) as
  // in cc_uhf.cpp when they do not fit memory_mb
  MOIntegrals mo = mo_integrals(scf.basis(), w, scf.options());
  auto block = [&](const char* types) {
    std::size_t off[4], dim[4];
    for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? 0 : no, dim[k] = types[k] == 'o' ? no : nv;
    Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
    const std::size_t slab = dim[1] * dim[2] * dim[3];
    OmpExceptions exb;
#pragma omp parallel for schedule(static) if (t.d.size() >= 262144)
    for (std::ptrdiff_t pp = 0; pp < (std::ptrdiff_t)dim[0]; ++pp) exb.run([&] {
      omp_fault_point(11);
      const SpinOrbital& P = so[off[0] + (std::size_t)pp];
      double* out = t.d.data() + (std::size_t)pp * slab;
      for (std::size_t q = 0; q < dim[1]; ++q)
        for (std::size_t r_ = 0; r_ < dim[2]; ++r_)
          for (std::size_t s = 0; s < dim[3]; ++s) {
            const SpinOrbital &Q = so[off[1] + q], &R = so[off[2] + r_], &S = so[off[3] + s];
            double x = 0;
            if (P.spin == R.spin && Q.spin == S.spin) x += mo(P.spin, Q.spin, P.mo, R.mo, Q.mo, S.mo);
            if (P.spin == S.spin && Q.spin == R.spin) x -= mo(P.spin, Q.spin, P.mo, S.mo, Q.mo, R.mo);
            *out++ = x;
          }
    });
    exb.rethrow();
    return t;
  };
  r.oovv = block("oovv"), r.ooov = block("ooov"), r.ovvv = block("ovvv"), r.vovv = block("vovv"), r.vvvv = block("vvvv");
  r.ovvo = block("ovvo"), r.oovo = block("oovo"), r.ovov = block("ovov"), r.vvvo = block("vvvo"), r.ovoo = block("ovoo");
  r.oooo = block("oooo");
  if (keep_mo) *keep_mo = std::move(mo);
  return r;
}

}  // namespace ccdetail

namespace {
using ccdetail::TriplesGrad;
using ccdetail::triples_energy;

// x with index `axis` turned by the orthogonal U: x'[..q..] = sum_p U(p, q) x[..p..]; back: x[..p..] = sum_q U(p, q) x'[..q..]
Tensor turn(const Tensor& x, std::size_t axis, const Matrix& U, bool back = false) {
  std::size_t outer = 1, inner = 1;
  for (std::size_t k = 0; k < axis; ++k) outer *= x.dim[k];
  for (std::size_t k = axis + 1; k < x.dim.size(); ++k) inner *= x.dim[k];
  const std::size_t n = x.dim[axis];
  Tensor y = tn::make(x.dim);
  for (std::size_t o = 0; o < outer; ++o)
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = 0; q < n; ++q) {
        const double u = back ? U(q, p) : U(p, q);  // y[q] += u x[p]
        if (u == 0.0) continue;
        const double* src = x.d.data() + (o * n + p) * inner;
        double* dst = y.d.data() + (o * n + q) * inner;
        for (std::size_t m = 0; m < inner; ++m) dst[m] += u * src[m];
      }
  return y;
}
// turn every axis of x: `kinds` names them ('o' with Uo, 'v' with Uv)
Tensor turn_all(Tensor x, const char* kinds, const Matrix& Uo, const Matrix& Uv, bool back = false) {
  for (std::size_t k = 0; kinds[k]; ++k) x = turn(x, k, kinds[k] == 'o' ? Uo : Uv, back);
  return x;
}
// U (columns: eigenvectors) diagonalising the symmetric block f (n x n) per spin (spin[p] of each row), e its diagonal
Matrix semicanonical(const Tensor& f, const std::vector<int>& spin, Vec& e) {
  const std::size_t n = spin.size();
  Matrix U(n, n);
  e.assign(n, 0.0);
  for (int s = 0; s < 2; ++s) {
    std::vector<std::size_t> idx;
    for (std::size_t p = 0; p < n; ++p)
      if (spin[p] == s) idx.push_back(p);
    if (idx.empty()) continue;
    Matrix F(idx.size(), idx.size());
    for (std::size_t p = 0; p < idx.size(); ++p)
      for (std::size_t q = 0; q < idx.size(); ++q) F(p, q) = 0.5 * (f.d[idx[p] * n + idx[q]] + f.d[idx[q] * n + idx[p]]);
    Vec w;
    const Matrix X = la::eigh(F, w);
    for (std::size_t p = 0; p < idx.size(); ++p) {
      e[idx[p]] = w[p];
      for (std::size_t q = 0; q < idx.size(); ++q) U(idx[q], idx[p]) = X(q, p);
    }
  }
  return U;
}
}  // namespace

CCResult cc(SCF& scf, const Result& hf, const CCOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (scf.options().method != "hf") throw std::invalid_argument("cc: the reference must be Hartree-Fock");
  if ((scf.density_fitted() || scf.options().jk == JKMethod::COSX)) throw std::invalid_argument("cc: the reference must use exact integrals, not RI or COSX");
  if (w.restricted_open) throw std::invalid_argument("cc: restricted open-shell references are not supported");
  if (!hf.converged) throw std::invalid_argument("cc: the SCF did not converge");
  // the tape's tensors reuse their buffers from one iteration to the next; none kept until pool_budget (after the
  // integrals) knows what memory_mb leaves
  const tn::PoolScope pool(scf.options().verbosity, 0.0);
  const int n = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("cc: bad number of frozen core orbitals");
  if (opt.triples_density && !(opt.triples && opt.density))
    throw std::invalid_argument("cc: triples_density needs triples and density");
  if (opt.relaxed_density && !opt.density) throw std::invalid_argument("cc: relaxed_density needs density");
  if (opt.relaxed_density && opt.frozen_orbital_perturbation)
    throw std::invalid_argument("cc: relaxed_density cannot be combined with frozen_orbital_perturbation");
  // the relaxed CCSD or CCSD(T) density of a restricted reference takes the closed-shell route (spin-adapted equations,
  // Z-vector from AO J/K builds; (T) since AA4); the others the spin-orbital one. Either is checked before any integral
  // against kRelaxedOverMemory memory_mb.
  const bool closed_relaxed = opt.relaxed_density && opt.spin_adapted && !w.unrestricted;
  // the relaxed density of an unrestricted reference (AE1): the spin blocks of cc_uhf.cpp throughout
  const bool blocked_relaxed = opt.relaxed_density && opt.spin_adapted && w.unrestricted && !opt.frozen_orbital_perturbation;
  double relaxed_need = 0;
  if (opt.relaxed_density) {
    const std::size_t o = static_cast<std::size_t>(w.nalpha + w.nbeta - 2 * nfc), v = 2 * w.nmo - static_cast<std::size_t>(w.nalpha + w.nbeta);
    const std::size_t ob[2] = {static_cast<std::size_t>(w.nalpha - nfc), static_cast<std::size_t>(w.nbeta - nfc)};
    const std::size_t vb[2] = {w.nmo - static_cast<std::size_t>(w.nalpha), w.nmo - static_cast<std::size_t>(w.nbeta)};
    relaxed_need = closed_relaxed ? ccrelax::closed_shell_relaxed_bytes(w.nmo, o / 2, v / 2, opt.triples_density, scf.options().spill == Spill::Never)
                   : blocked_relaxed ? ccrelax::uhf_relaxed_bytes(w.nmo, ob, vb, opt.triples_density, opt.triples_semicanonical)
                                     : ccrelax::relaxed_bytes(w.nmo, w.unrestricted, o, v, static_cast<std::size_t>(nfc), opt.triples_density);
    const double mb = scf.options().memory_mb, need_mb = std::ceil(relaxed_need / 1048576.0);
    if (relaxed_need > ccrelax::kRelaxedOverMemory * mb * 1048576.0) {
      char msg[512];
      if (closed_relaxed)
        std::snprintf(msg, sizeof msg,
                      "cc: the orbital-relaxed density needs about %.0f MB (closed-shell equations: %zu occupied and %zu virtual "
                      "orbitals, the blocks with three virtual indices and their derivatives in memory), more than %g times "
                      "memory_mb = %g; it runs with memory_mb >= %.0f (over memory_mb, with a note) and within memory_mb >= %.0f, "
                      "or use the unrelaxed density",
                      need_mb, o / 2, v / 2, ccrelax::kRelaxedOverMemory, mb, std::ceil(need_mb / ccrelax::kRelaxedOverMemory), need_mb);
      else if (blocked_relaxed)
        std::snprintf(msg, sizeof msg,
                      "cc: the orbital-relaxed density needs about %.0f MB (spin-blocked equations: %zu occupied and %zu virtual "
                      "spin orbitals, the MO integrals, the integral blocks and their derivatives in memory), more than %g times "
                      "memory_mb = %g; it runs with memory_mb >= %.0f (over memory_mb, with a note) and within memory_mb >= %.0f, "
                      "or use the unrelaxed density",
                      need_mb, o, v, ccrelax::kRelaxedOverMemory, mb, std::ceil(need_mb / ccrelax::kRelaxedOverMemory), need_mb);
      else
        std::snprintf(msg, sizeof msg,
                      "cc: the orbital-relaxed density needs about %.0f MB (spin-orbital equations: %zu occupied and %zu virtual "
                      "spin orbitals, integrals and their derivatives in memory), more than %g times memory_mb = %g; it runs "
                      "with memory_mb >= %.0f (over memory_mb, with a note) and within memory_mb >= %.0f, or use the unrelaxed density",
                      need_mb, o, v, ccrelax::kRelaxedOverMemory, mb, std::ceil(need_mb / ccrelax::kRelaxedOverMemory), need_mb);
      throw std::runtime_error(msg);
    }
    if (relaxed_need > mb * 1048576.0 && scf.options().verbosity >= 1)
      std::printf("     cc: the orbital-relaxed density needs about %.0f MB, more than memory_mb = %g: runs over the limit "
                  "(refused above %g times memory_mb)\n",
                  need_mb, mb, ccrelax::kRelaxedOverMemory);
  }
  // V in the MO basis of each spin; the orbitals are not relaxed
  std::array<Matrix, 2> vmo;
  if (const Matrix* V = opt.frozen_orbital_perturbation) {
    const std::size_t nbf = w.C[0].rows;
    if (V->rows != nbf || V->cols != nbf) throw std::invalid_argument("cc: frozen_orbital_perturbation must be nbf x nbf");
    double asym = 0, big = 0;
    for (std::size_t i = 0; i < nbf; ++i)
      for (std::size_t j = 0; j < nbf; ++j) asym = std::max(asym, std::abs((*V)(i, j) - (*V)(j, i))), big = std::max(big, std::abs((*V)(i, j)));
    if (asym > 1e-10 * std::max(big, 1.0)) throw std::invalid_argument("cc: frozen_orbital_perturbation must be symmetric");
    for (int s = 0; s < 2; ++s) {
      const Matrix& C = w.C[w.unrestricted ? s : 0];
      vmo[s] = la::gemm(la::gemm(C, true, *V, false), false, C, false);
    }
  }

  // the closed-shell path has the unrelaxed and relaxed (T) densities, the spin-blocked one the unrelaxed (T) density
  // but no relaxed density; neither has a frozen-orbital perturbation: such jobs take the spin orbitals
  if (closed_relaxed) {
    ccrelax::Pieces pc;
    CCResult res = cc_closed_shell(scf, hf, opt, &pc);
    tn::pool_trim();  // the Z-vector's J/K builder does not use the tape: it gets memory_mb, not the pool's free buffers
    ccrelax::trim_heap();
    // the canonical (T) formula is not invariant to occupied-occupied and virtual-virtual rotations (as below)
    res.D_relaxed = ccrelax::closed_shell_relaxed_density(scf, w, static_cast<std::size_t>(nfc), pc,
                                                          opt.triples_density && !opt.triples_semicanonical);
    return res;
  }
  if (opt.spin_adapted && !opt.frozen_orbital_perturbation && !opt.relaxed_density) {
    if (!w.unrestricted) return cc_closed_shell(scf, hf, opt);
    return cc_spin_blocked(scf, hf, opt);
  }
  // the relaxed CCSD or CCSD(T) density of an unrestricted reference (AE1): CCSD, (T), Lambda and the pieces of the
  // orbital response (gamma, and W from one spin-blocked reverse pass with the integral leaves on and from the (T)
  // step's integral derivatives) from the spin blocks (cc_uhf.cpp); the Z-vector here
  if (blocked_relaxed) {
    ccdetail::SpinBlockedAmplitudes sb;
    CCOptions o1 = opt;
    o1.relaxed_density = false;
    CCResult res = cc_spin_blocked(scf, hf, o1, &sb);
    tn::pool_trim();  // the spin blocks' tape is gone
    ccrelax::trim_heap();
    // the active spin orbitals: occupied alpha, then beta; virtual alpha, then beta
    const std::size_t nocc[2] = {static_cast<std::size_t>(w.nalpha), static_cast<std::size_t>(w.nbeta)};
    ccrelax::Input in;
    in.w = &w, in.mo = &sb.mo, in.nfc = nfc;
    for (int s = 0; s < 2; ++s)
      for (std::size_t p = static_cast<std::size_t>(nfc); p < nocc[s]; ++p) in.spin.push_back(s), in.orb.push_back(static_cast<int>(p));
    in.no = in.spin.size();
    for (int s = 0; s < 2; ++s)
      for (std::size_t p = nocc[s]; p < w.nmo; ++p) in.spin.push_back(s), in.orb.push_back(static_cast<int>(p));
    const std::size_t nso = in.spin.size();
    Matrix gam(nso, nso);  // relaxed_density reads gamma + gamma^T only: the symmetric correlation density of each spin
    for (std::size_t p = 0; p < nso; ++p)
      for (std::size_t q = 0; q < nso; ++q)
        if (in.spin[p] == in.spin[q]) gam(p, q) = sb.gamma[in.spin[p]](in.orb[p], in.orb[q]);
    in.gam = &gam;
    in.w_add = &sb.W;  // gamma2 stays empty: W is complete
    in.canonical = opt.triples_density && !opt.triples_semicanonical;  // as below
    std::array<Matrix, 2> Wso;
    ccrelax::Pieces* sink = ccrelax::pieces_sink();
    if (sink) in.w_out = &Wso;
    res.D_relaxed = ccrelax::relaxed_density(in);
    if (sink) {  // spin-summed, as the closed-shell route gives them
      sink->gamma = Matrix(n, n), sink->W = Matrix(n, n);
      for (std::size_t m = 0; m < sink->W.a.size(); ++m) {
        sink->gamma.a[m] = sb.gamma[0].a[m] + sb.gamma[1].a[m];
        sink->W.a[m] = Wso[0].a[m] + Wso[1].a[m];
      }
    }
    return res;
  }
  // spin orbitals: occupied first, then virtual; each is (spin, MO index)
  std::optional<Timer> tm_integrals(std::in_place, "cc_integrals");  // the stage names of cc_rhf.cpp and cc_uhf.cpp
  MOIntegrals mo;  // kept for the relaxed density only
  ccdetail::SOIntegrals ints = ccdetail::so_integrals(scf, w, nfc, "cc", opt.relaxed_density ? &mo : nullptr);
  const int nocc[2] = {w.nalpha, w.nbeta};
  const auto& so = ints.so;
  const std::size_t no = ints.no, nv = ints.nv, nso = no + nv;
  auto eps = [&](std::size_t p) { return w.eps[w.unrestricted ? so[p].spin : 0][so[p].mo]; };
  // Fock matrix over the active spin orbitals: orbital energies, plus V if there is one
  auto fock = [&](std::size_t p, std::size_t q) {
    double f = p == q ? eps(p) : 0.0;
    if (!vmo[0].a.empty() && so[p].spin == so[q].spin) f += vmo[so[p].spin](so[p].mo, so[q].mo);
    return f;
  };

  Tape T;
  Consts c;
  {
    Tensor foo = tn::make({no, no}), fvv = tn::make({nv, nv}), fov = tn::make({no, nv});
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j) foo.d[i * no + j] = fock(i, j);
    for (std::size_t a = 0; a < nv; ++a)
      for (std::size_t b = 0; b < nv; ++b) fvv.d[a * nv + b] = fock(no + a, no + b);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = 0; a < nv; ++a) fov.d[i * nv + a] = fock(i, no + a);
    c.foo = T.leaf(std::move(foo));
    c.fvv = T.leaf(std::move(fvv));
    c.f1 = T.leaf(fov);  // f_ai = f_ia
    c.fov = T.leaf(std::move(fov));
  }
  c.oovv = T.leaf(std::move(ints.oovv), false), c.ooov = T.leaf(std::move(ints.ooov), false), c.ovvv = T.leaf(std::move(ints.ovvv), false);
  c.vovv = T.leaf(std::move(ints.vovv), false), c.vvvv = T.leaf(std::move(ints.vvvv), false), c.ovvo = T.leaf(std::move(ints.ovvo), false);
  c.oovo = T.leaf(std::move(ints.oovo), false), c.ovov = T.leaf(std::move(ints.ovov), false), c.vvvo = T.leaf(std::move(ints.vvvo), false);
  c.ovoo = T.leaf(std::move(ints.ovoo), false), c.oooo = T.leaf(std::move(ints.oooo), false);
  tm_integrals.reset();
  const std::size_t base = T.v.size();

  Vec D1(no * nv), D2(no * no * nv * nv);  // the Jacobi denominators
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      D1[i * nv + a] = eps(i) - eps(no + a);
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t b = 0; b < nv; ++b) D2[((i * no + j) * nv + a) * nv + b] = eps(i) + eps(j) - eps(no + a) - eps(no + b);
    }
  {  // the tape's buffer pool: half of what memory_mb leaves after the blocks, the denominators and mo (relaxed density)
    double held = T.bytes() + 8.0 * double(D1.size() + D2.size());
    for (const auto& x : mo.v) held += 8.0 * double(x.size());
    // relaxed: the last reverse pass adds the integrals' derivatives (as large as the blocks), then relaxed_density's chunks
    // and the pool gets only what memory_mb leaves above the estimate, so the peak stays near max(estimate, memory_mb)
    if (opt.relaxed_density)
      held = std::max(held + T.bytes() + ccrelax::relaxed_slice_bytes(nso, nso + 2 * static_cast<std::size_t>(nfc)), relaxed_need);
    tn::pool_budget(scf.options().memory_mb * 1048576.0, held);
  }

  CCResult res;
  res.e_hf = hf.energy;
  if (!vmo[0].a.empty())
    for (int s = 0; s < 2; ++s)
      for (int i = 0; i < nocc[s]; ++i) res.e_hf += vmo[s](i, i);  // <HF|V|HF>, frozen core included

  // ---- amplitudes ----
  Amplitudes amp = solve_amplitudes(T, c, base, D1, D2, no, nv, opt);
  res.iterations = amp.iterations;
  res.e_ccsd_corr = amp.e;
  res.e_ccsd = res.e_hf + res.e_ccsd_corr;
  res.e_total = res.e_ccsd;
  Tensor &t1 = amp.t1, &t2 = amp.t2;

  TriplesGrad tg;  // dE_(T)/d(t1, t2, f); filled for the CCSD(T) density only
  tg.ints = opt.relaxed_density;
  tg.fock_blocks = opt.triples_semicanonical;
  tg.verbose = scf.options().verbosity >= 1;
  {  // memory_mb less what this path holds while the triples run (triples_energy subtracts its own buffers)
    // shortcut: the SCF's own holdings (stored integrals) are not counted, upgrade when SCF reports what it keeps
    auto bytes = [](const Tensor& x) { return 8.0 * double(x.d.size()); };
    double held = 8.0 * double(D1.size() + D2.size()) + bytes(t1) + bytes(t2);
    for (const Tensor& x : T.v) held += bytes(x);
    for (const Tensor& x : T.g) held += bytes(x);
    for (const auto& x : mo.v) held += 8.0 * double(x.size());
    if (opt.triples_semicanonical && !vmo[0].a.empty())  // the turned copies passed to triples_energy
      held += bytes(t1) + bytes(t2) + bytes(T.v[c.vovv]) + bytes(T.v[c.ovoo]) + bytes(T.v[c.oovv]) + bytes(T.v[c.fov]);
    tg.keep_bytes = scf.options().memory_mb * 1048576.0 - held;
  }
  if (opt.triples) {
    Timer tm("cc_triples");
    tn::pool_trim();  // (T) does not use the tape: keep_bytes above is what memory_mb leaves, the pool not counted
    Vec eo(no), ev(nv);
    for (std::size_t i = 0; i < no; ++i) eo[i] = fock(i, i);
    for (std::size_t a = 0; a < nv; ++a) ev[a] = fock(no + a, no + a);
    TriplesGrad* g = opt.triples_density ? &tg : nullptr;
    // shortcut: the (T) numerator is built per i<j<k from gemm with v^2 x v^2 slices of dense spin-orbital tensors, O(o^3 v^4), upgrade with spin blocking when it costs minutes
    if (opt.triples_semicanonical && !vmo[0].a.empty()) {
      // f + V has occupied-occupied and virtual-virtual off-diagonal elements: (T) in the basis that diagonalises
      // those blocks (orbital-invariant (T), see CCOptions::triples_semicanonical); its derivatives turned back
      std::vector<int> spo(no), spv(nv);
      for (std::size_t p = 0; p < no; ++p) spo[p] = so[p].spin;
      for (std::size_t a = 0; a < nv; ++a) spv[a] = so[no + a].spin;
      const Matrix Uo = semicanonical(T.v[c.foo], spo, eo), Uv = semicanonical(T.v[c.fvv], spv, ev);
      res.e_triples = triples_energy(turn_all(t1, "ov", Uo, Uv), turn_all(t2, "oovv", Uo, Uv), turn_all(T.v[c.vovv], "vovv", Uo, Uv),
                                     turn_all(T.v[c.ovoo], "ovoo", Uo, Uv), turn_all(T.v[c.oovv], "oovv", Uo, Uv),
                                     turn_all(T.v[c.fov], "ov", Uo, Uv), eo, ev, g);
      if (g) {
        tg.t1 = turn_all(tg.t1, "ov", Uo, Uv, true), tg.t2 = turn_all(tg.t2, "oovv", Uo, Uv, true);
        tg.fov = turn_all(tg.fov, "ov", Uo, Uv, true);
        tg.foo = turn_all(tg.foo, "oo", Uo, Uv, true), tg.fvv = turn_all(tg.fvv, "vv", Uo, Uv, true);
      }
    } else {
      res.e_triples = triples_energy(t1, t2, T.v[c.vovv], T.v[c.ovoo], T.v[c.oovv], T.v[c.fov], eo, ev, g);
    }
    res.e_total += res.e_triples;
    res.triples_kept = tg.kept;
  }
  if (!opt.density) return res;

  // ---- Lambda and the density gamma_pq = dL/df_pq (spin orbitals) ----
  const std::pair<const char*, int> blocks[] = {{"oovv", c.oovv}, {"ooov", c.ooov}, {"ovvv", c.ovvv}, {"vovv", c.vovv},
                                                {"vvvv", c.vvvv}, {"ovvo", c.ovvo}, {"oovo", c.oovo}, {"ovov", c.ovov},
                                                {"vvvo", c.vvvo}, {"ovoo", c.ovoo}, {"oooo", c.oooo}};
  LambdaDensity ld = solve_lambda_density(T, c, amp, D1, D2, no, nv, opt, opt.triples_density ? &tg : nullptr);
  res.iterations_lambda = ld.iterations;
  const int L = ld.L;
  const Matrix& gam = ld.gam;
  for (int s = 0; s < 2; ++s) {
    Matrix M(n, n);
    for (int p = 0; p < nocc[s]; ++p) M(p, p) = 1.0;  // HF occupations, frozen core included
    for (std::size_t p = 0; p < nso; ++p)
      for (std::size_t q = 0; q < nso; ++q)
        if (so[p].spin == s && so[q].spin == s) M(so[p].mo, so[q].mo) += 0.5 * (gam(p, q) + gam(q, p));
    const Matrix& C = w.C[w.unrestricted ? s : 0];
    res.D[s] = la::gemm(la::gemm(C, false, M, false), false, C, true);
  }

  // ---- orbital-relaxed density (cc_relaxed.cpp): needs dL/d<pq||rs>, one more reverse pass with the integral leaves on ----
  if (opt.relaxed_density) {
    for (const auto& [types, var] : blocks) T.nograd[var] = 0;
    T.backward(L);
    ccrelax::Input in;
    in.w = &w, in.mo = &mo, in.nfc = nfc, in.no = no, in.gam = &gam;
    for (const auto& p : so) in.spin.push_back(p.spin), in.orb.push_back(p.mo);
    for (const auto& [types, var] : blocks) in.gamma2.push_back({types, &T.g[var]});
    if (opt.triples_density) {
      in.gamma2.push_back({"vovv", &tg.gvovv}), in.gamma2.push_back({"ovoo", &tg.govoo}), in.gamma2.push_back({"oovv", &tg.goovv});
      // the invariant (T) leaves L invariant to occupied-occupied and virtual-virtual rotations: the off-diagonal
      // density blocks already make it stationary there (the same B as the canonical conditions, without degeneracy
      // limits); the canonical formula needs those rotations fixed by f_pq = 0
      in.canonical = !opt.triples_semicanonical;
    }
    std::array<Matrix, 2> Wso;
    ccrelax::Pieces* sink = ccrelax::pieces_sink();
    if (sink) in.w_out = &Wso;
    res.D_relaxed = ccrelax::relaxed_density(in);
    if (sink) {  // spin-summed, as the closed-shell route gives them
      sink->gamma = Matrix(n, n), sink->W = Matrix(n, n);
      for (std::size_t p = 0; p < nso; ++p)
        for (std::size_t q = 0; q < nso; ++q)
          if (so[p].spin == so[q].spin) sink->gamma(so[p].mo, so[q].mo) += 0.5 * (gam(p, q) + gam(q, p));
      for (std::size_t m = 0; m < sink->W.a.size(); ++m) sink->W.a[m] = Wso[0].a[m] + Wso[1].a[m];
    }
  }
  return res;
}

namespace ccdetail {

SpinOrbitalAmplitudes ccsd_spin_orbital_amplitudes(const std::vector<double>& G, std::size_t no, std::size_t nv, const Matrix& foo,
                                                   const Matrix& fvv, const CCOptions& opt, const std::vector<double>* central,
                                                   bool want_density) {
  if (no == 0 || nv == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  const std::size_t n = no + nv;
  if (G.size() != n * n * n * n || foo.rows != no || foo.cols != no || fvv.rows != nv || fvv.cols != nv)
    throw std::invalid_argument("cc: integral or Fock block sizes do not match the orbital counts");
  if (opt.triples) {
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
  const Consts c = load_constants(T, G, n, no, std::move(to), std::move(tv), tn::make({no, nv}));
  const std::size_t base = T.v.size();
  Vec D1(no * nv), D2(no * no * nv * nv);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      D1[i * nv + a] = eo[i] - ev[a];
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t b = 0; b < nv; ++b) D2[((i * no + j) * nv + a) * nv + b] = eo[i] + eo[j] - ev[a] - ev[b];
    }
  Amplitudes a = solve_amplitudes(T, c, base, D1, D2, no, nv, opt);
  SpinOrbitalAmplitudes r;
  if (opt.triples && central)
    r.e_triples_central = triples_central(a.t1, a.t2, T.v[c.vovv], T.v[c.ovoo], T.v[c.oovv], T.v[c.fov], eo, ev, *central);
  else if (opt.triples)
    r.e_triples = triples_energy(a.t1, a.t2, T.v[c.vovv], T.v[c.ovoo], T.v[c.oovv], T.v[c.fov], eo, ev);
  if (want_density) {
    LambdaDensity ld = solve_lambda_density(T, c, a, D1, D2, no, nv, opt, nullptr);
    r.iterations_lambda = ld.iterations;
    r.gamma = std::move(ld.gam);
    for (std::size_t p = 0; p < no + nv; ++p)  // symmetrise
      for (std::size_t q = 0; q < p; ++q) r.gamma(p, q) = r.gamma(q, p) = 0.5 * (r.gamma(p, q) + r.gamma(q, p));
  }
  r.t1 = std::move(a.t1.d), r.t2 = std::move(a.t2.d);
  r.e = a.e;
  r.iterations = a.iterations;
  return r;
}

}  // namespace ccdetail

}  // namespace dusk
