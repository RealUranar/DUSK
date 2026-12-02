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

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/linalg.hpp"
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

}  // namespace

namespace ccdetail {

// (T): E = 1/36 sum t_c D (t_c + t_d) over all ijkabc = 1/6 sum over i<j<k and all abc = 1/6 sum C (C + V) / d with
//   C = D t_c = P(i/jk) P(a/bc) [ sum_e t_jk^ae <ei||bc> - sum_m t_im^bc <ma||jk> ],
//   V = D t_d = P(i/jk) P(a/bc) [ t_i^a <jk||bc> + f_ia t_jk^bc ],   d = e_i + e_j + e_k - e_a - e_b - e_c,
// e the diagonal Fock elements (f_ia = 0 and e the orbital energies for a Hartree-Fock reference).
// With `grad`: X = dE/dC = (2C + V)/d and Y = dE/dV = C/d are antisymmetric like C, so over all ordered ijk
//   dE = 1/4 sum X_ijkabc [ sum_e dt_jk^ae <ei||bc> - sum_m dt_im^bc <ma||jk> ] + 1/4 sum Y_ijkabc [ dt_i^a <jk||bc> + df_ia t_jk^bc ]
// and dE/de_i = -1/6 sum over the triples with i of sum_abc C (C + V)/d^2, dE/de_a = +1/2 sum_{i<j<k} sum_bc of the same.
double triples_energy(const Tensor& t1, const Tensor& t2, const Tensor& gvovv, const Tensor& govoo, const Tensor& goovv,
                      const Tensor& fov, const Vec& eo, const Vec& ev, TriplesGrad* grad, std::vector<Vec>* t3) {
  const std::size_t o = eo.size(), v = ev.size(), vv = v * v;
  std::vector<Matrix> Vi(o), Ti(o), Y(o * o);
  for (std::size_t i = 0; i < o; ++i) {
    Vi[i] = Matrix(v, vv);
    for (std::size_t e = 0; e < v; ++e)
      for (std::size_t bc = 0; bc < vv; ++bc) Vi[i](e, bc) = gvovv.d[(e * o + i) * vv + bc];
    Ti[i] = Matrix(o, vv);
    std::copy(t2.d.begin() + i * o * vv, t2.d.begin() + (i + 1) * o * vv, Ti[i].a.begin());
  }
  for (std::size_t j = 0; j < o; ++j)
    for (std::size_t k = 0; k < o; ++k) {
      Y[j * o + k] = Matrix(o, v);
      for (std::size_t m = 0; m < o; ++m)
        for (std::size_t a = 0; a < v; ++a) Y[j * o + k](m, a) = govoo.d[((m * v + a) * o + j) * o + k];
    }
  if (grad) {
    grad->t1 = tn::make(t1.dim), grad->t2 = tn::make(t2.dim), grad->fov = tn::make(t1.dim);
    grad->eo.assign(o, 0.0), grad->ev.assign(v, 0.0);
    if (grad->ints) grad->gvovv = tn::make(gvovv.dim), grad->govoo = tn::make(govoo.dim), grad->goovv = tn::make(goovv.dim);
  }
  // P(a/bc) h = h(abc) - h(bac) - h(cba), added into `out` with weight w
  auto pabc = [&](const Vec& h, Vec& out, double w) {
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b)
        for (std::size_t c = 0; c < v; ++c)
          out[(a * v + b) * v + c] += w * (h[(a * v + b) * v + c] - h[(b * v + a) * v + c] - h[(c * v + b) * v + a]);
  };
  Vec conn(v * v * v), disc(v * v * v), h(v * v * v);
  Matrix Xm(v, vv), Ym(v, vv);
  double e = 0;
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = i + 1; j < o; ++j)
      for (std::size_t k = j + 1; k < o; ++k) {
        std::fill(conn.begin(), conn.end(), 0.0);
        std::fill(disc.begin(), disc.end(), 0.0);
        const std::size_t perm[3][3] = {{i, j, k}, {j, i, k}, {k, j, i}};
        for (int p = 0; p < 3; ++p) {
          const std::size_t x = perm[p][0], y = perm[p][1], z = perm[p][2];
          const double w = p == 0 ? 1.0 : -1.0;
          Matrix Tyz(v, v);
          std::copy(t2.d.begin() + (y * o + z) * vv, t2.d.begin() + (y * o + z + 1) * vv, Tyz.a.begin());
          const Matrix h1 = la::gemm(Tyz, false, Vi[x], false);       // [a][bc]
          const Matrix h2 = la::gemm(Ti[x], true, Y[y * o + z], false);  // [bc][a]
          for (std::size_t a = 0; a < v; ++a)
            for (std::size_t bc = 0; bc < vv; ++bc) h[a * vv + bc] = h1(a, bc) - h2(bc, a);
          pabc(h, conn, w);
          for (std::size_t a = 0; a < v; ++a)
            for (std::size_t bc = 0; bc < vv; ++bc)
              h[a * vv + bc] = t1.d[x * v + a] * goovv.d[(y * o + z) * vv + bc] + fov.d[x * v + a] * t2.d[(y * o + z) * vv + bc];
          pabc(h, disc, w);
        }
        if (t3) t3->emplace_back(v * v * v);
        double q = 0;  // sum_abc C (C + V) / d^2
        for (std::size_t a = 0; a < v; ++a) {
          double qa = 0;
          for (std::size_t b = 0; b < v; ++b)
            for (std::size_t c = 0; c < v; ++c) {
              const std::size_t n = (a * v + b) * v + c;
              const double d = eo[i] + eo[j] + eo[k] - ev[a] - ev[b] - ev[c];
              e += conn[n] * (conn[n] + disc[n]) / d;
              if (t3) t3->back()[n] = conn[n] / d;
              if (grad) {
                qa += conn[n] * (conn[n] + disc[n]) / (d * d);
                Xm.a[n] = (2 * conn[n] + disc[n]) / d;
                Ym.a[n] = conn[n] / d;
              }
            }
          if (grad) grad->ev[a] += 0.5 * qa;
          q += qa;
        }
        if (!grad) continue;
        grad->eo[i] -= q / 6, grad->eo[j] -= q / 6, grad->eo[k] -= q / 6;
        // all six orders (x, y, z) of the triple, X and Y carrying the sign of the permutation
        const std::size_t all[6][3] = {{i, j, k}, {j, k, i}, {k, i, j}, {j, i, k}, {k, j, i}, {i, k, j}};
        for (int p = 0; p < 6; ++p) {
          const std::size_t x = all[p][0], y = all[p][1], z = all[p][2];
          const double w = p < 3 ? 0.25 : -0.25;
          const Matrix A = la::gemm(Xm, false, Vi[x], true);         // [a][e]: sum_bc X_abc <ex||bc>
          const Matrix B = la::gemm(Y[y * o + z], false, Xm, false);  // [m][bc]: sum_a <ma||yz> X_abc
          for (std::size_t n = 0; n < vv; ++n) grad->t2.d[(y * o + z) * vv + n] += w * A.a[n];
          for (std::size_t n = 0; n < o * vv; ++n) grad->t2.d[x * o * vv + n] -= w * B.a[n];
          for (std::size_t a = 0; a < v; ++a) {
            double s1 = 0, sf = 0;
            for (std::size_t bc = 0; bc < vv; ++bc) {
              s1 += Ym(a, bc) * goovv.d[(y * o + z) * vv + bc];
              sf += Ym(a, bc) * t2.d[(y * o + z) * vv + bc];
            }
            grad->t1.d[x * v + a] += w * s1;
            grad->fov.d[x * v + a] += w * sf;
          }
          if (grad->ints) {  // the same terms differentiated with respect to <ex||bc>, <ma||yz> and <yz||bc>
            Matrix Tyz(v, v);
            std::copy(t2.d.begin() + (y * o + z) * vv, t2.d.begin() + (y * o + z + 1) * vv, Tyz.a.begin());
            const Matrix A2 = la::gemm(Tyz, true, Xm, false);    // [e][bc]: sum_a t_yz^ae X_abc
            const Matrix B2 = la::gemm(Ti[x], false, Xm, true);  // [m][a]: sum_bc t_xm^bc X_abc
            for (std::size_t e2 = 0; e2 < v; ++e2)
              for (std::size_t bc = 0; bc < vv; ++bc) grad->gvovv.d[(e2 * o + x) * vv + bc] += w * A2(e2, bc);
            for (std::size_t m = 0; m < o; ++m)
              for (std::size_t a = 0; a < v; ++a) grad->govoo.d[((m * v + a) * o + y) * o + z] -= w * B2(m, a);
            for (std::size_t a = 0; a < v; ++a)
              for (std::size_t bc = 0; bc < vv; ++bc) grad->goovv.d[(y * o + z) * vv + bc] += w * Ym(a, bc) * t1.d[x * v + a];
          }
        }
      }
  return e / 6.0;
}

SOIntegrals so_integrals(SCF& scf, const Wavefunction& w, int nfc, const char* who, MOIntegrals* keep_mo) {
  if (scf.options().method != "hf") throw std::invalid_argument(std::string(who) + ": the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument(std::string(who) + ": the reference must use exact integrals, not RI");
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

  // shortcut: the full antisymmetrised <pq||rs> over all spin orbitals (2 nmo)^4 and its blocks in memory, upgrade to spin-blocked or DF integrals beyond about 60 spatial orbitals
  MOIntegrals mo = mo_integrals(scf.basis(), w);
  Vec G(nso * nso * nso * nso);
  for (std::size_t p = 0; p < nso; ++p)
    for (std::size_t q = 0; q < nso; ++q)
      for (std::size_t r_ = 0; r_ < nso; ++r_)
        for (std::size_t s = 0; s < nso; ++s) {
          double x = 0;
          if (so[p].spin == so[r_].spin && so[q].spin == so[s].spin)
            x += mo(so[p].spin, so[q].spin, so[p].mo, so[r_].mo, so[q].mo, so[s].mo);
          if (so[p].spin == so[s].spin && so[q].spin == so[r_].spin)
            x -= mo(so[p].spin, so[q].spin, so[p].mo, so[s].mo, so[q].mo, so[r_].mo);
          G[((p * nso + q) * nso + r_) * nso + s] = x;
        }
  auto block = [&](const char* types) {
    std::size_t off[4], dim[4];
    for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? 0 : no, dim[k] = types[k] == 'o' ? no : nv;
    Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
    std::size_t idx = 0;
    for (std::size_t p = 0; p < dim[0]; ++p)
      for (std::size_t q = 0; q < dim[1]; ++q)
        for (std::size_t r_ = 0; r_ < dim[2]; ++r_)
          for (std::size_t s = 0; s < dim[3]; ++s)
            t.d[idx++] = G[(((off[0] + p) * nso + off[1] + q) * nso + off[2] + r_) * nso + off[3] + s];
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
}  // namespace

CCResult cc(SCF& scf, const Result& hf, const CCOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (scf.options().method != "hf") throw std::invalid_argument("cc: the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument("cc: the reference must use exact integrals, not RI");
  if (w.restricted_open) throw std::invalid_argument("cc: restricted open-shell references are not supported");
  if (!hf.converged) throw std::invalid_argument("cc: the SCF did not converge");
  const int n = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("cc: bad number of frozen core orbitals");
  if (opt.triples_density && !(opt.triples && opt.density))
    throw std::invalid_argument("cc: triples_density needs triples and density");
  if (opt.relaxed_density && !opt.density) throw std::invalid_argument("cc: relaxed_density needs density");
  if (opt.relaxed_density && opt.frozen_orbital_perturbation)
    throw std::invalid_argument("cc: relaxed_density cannot be combined with frozen_orbital_perturbation");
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

  // the closed-shell and the spin-blocked paths have no (T) density, no frozen-orbital perturbation and no relaxed
  // density: such jobs take the spin orbitals
  if (opt.spin_adapted && !opt.triples_density && !opt.frozen_orbital_perturbation && !opt.relaxed_density)
    return w.unrestricted ? cc_spin_blocked(scf, hf, opt) : cc_closed_shell(scf, hf, opt);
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

  Vec D1(no * nv), D2(no * no * nv * nv);
  for (std::size_t i = 0; i < no; ++i)
    for (std::size_t a = 0; a < nv; ++a) {
      D1[i * nv + a] = eps(i) - eps(no + a);
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t b = 0; b < nv; ++b) D2[((i * no + j) * nv + a) * nv + b] = eps(i) + eps(j) - eps(no + a) - eps(no + b);
    }

  CCResult res;
  res.e_hf = hf.energy;
  if (!vmo[0].a.empty())
    for (int s = 0; s < 2; ++s)
      for (int i = 0; i < nocc[s]; ++i) res.e_hf += vmo[s](i, i);  // <HF|V|HF>, frozen core included

  // ---- amplitudes ----
  Tensor t1 = tn::make({no, nv}), t2 = T.v[c.oovv];
  for (std::size_t m = 0; m < t2.d.size(); ++m) t2.d[m] /= D2[m];
  int a1 = 0, a2 = 0;
  Res out{};
  {
    Timer tm("cc_amplitudes");
    Diis diis;
    double eprev = 0;
    bool ok = false;
    for (int it = 1; it <= opt.max_iter && !ok; ++it) {
      T.reset(base);
      a1 = T.leaf(t1), a2 = T.leaf(t2);
      out = residual(T, c, a1, a2);
      const double e = T.v[out.E].d[0];
      const Tensor &O1 = T.v[out.Om1], &O2 = T.v[out.Om2];
      res.iterations = it;
      res.e_ccsd_corr = e;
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
  }
  res.e_ccsd = res.e_hf + res.e_ccsd_corr;
  res.e_total = res.e_ccsd;

  TriplesGrad tg;  // dE_(T)/d(t1, t2, f); filled for the CCSD(T) density only
  tg.ints = opt.relaxed_density;
  if (opt.triples) {
    Timer tm("cc_triples");
    Vec eo(no), ev(nv);
    for (std::size_t i = 0; i < no; ++i) eo[i] = fock(i, i);
    for (std::size_t a = 0; a < nv; ++a) ev[a] = fock(no + a, no + a);
    // shortcut: the (T) numerator is built per i<j<k from gemm with v^2 x v^2 slices of dense spin-orbital tensors, O(o^3 v^4), upgrade with spin blocking when it costs minutes
    res.e_triples = triples_energy(t1, t2, T.v[c.vovv], T.v[c.ovoo], T.v[c.oovv], T.v[c.fov], eo, ev, opt.triples_density ? &tg : nullptr);
    res.e_total += res.e_triples;
  }
  if (!opt.density) return res;

  // ---- Lambda: stationarity of L in t, Jacobi + DIIS on lam = lam + dL/dt / D ----
  Tensor l1 = t1, l2 = t2;
  const int vl1 = T.leaf(l1, false), vl2 = T.leaf(l2, false);
  const int L = T.add({{out.E, 1}, {T.ein("ia,ia->", vl1, out.Om1), 1}, {T.ein("ijab,ijab->", vl2, out.Om2), 0.25}});
  {
    Timer tm("cc_lambda");
    Diis diis;
    bool ok = false;
    for (int it = 1; it <= opt.max_iter; ++it) {
      T.v[vl1] = l1, T.v[vl2] = l2;
      T.backward(L);
      if (opt.triples_density) {  // L = E_CCSD + E_(T) + lam * Omega: dE_(T)/dt is a constant source
        for (std::size_t m = 0; m < tg.t1.d.size(); ++m) T.g[a1].d[m] += tg.t1.d[m];
        for (std::size_t m = 0; m < tg.t2.d.size(); ++m) T.g[a2].d[m] += tg.t2.d[m];
      }
      const Tensor &g1 = T.g[a1], &g2 = T.g[a2];
      Tensor r1 = g1, r2 = tn::make(t2.dim);  // r2 = 4 * antisymmetrised g2
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j < no; ++j)
          for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t b = 0; b < nv; ++b)
              r2.d[((i * no + j) * nv + a) * nv + b] = g2.d[((i * no + j) * nv + a) * nv + b] - g2.d[((j * no + i) * nv + a) * nv + b] -
                                                       g2.d[((i * no + j) * nv + b) * nv + a] + g2.d[((j * no + i) * nv + b) * nv + a];
      res.iterations_lambda = it;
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

  // ---- density: gamma_pq = dL/df_pq at the converged t and lam (T.g holds it from the last backward pass) ----
  Timer tm_density("cc_density");
  Matrix gam(nso, nso);
  {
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
    if (opt.triples_density) {  // dE_(T)/df: diagonal elements (denominator) and f_ia (disconnected triples)
      for (std::size_t i = 0; i < no; ++i) gam(i, i) += tg.eo[i];
      for (std::size_t a = 0; a < nv; ++a) gam(no + a, no + a) += tg.ev[a];
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t a = 0; a < nv; ++a) gam(i, no + a) += tg.fov.d[i * nv + a];
    }
  }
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
    const std::pair<const char*, int> blocks[] = {{"oovv", c.oovv}, {"ooov", c.ooov}, {"ovvv", c.ovvv}, {"vovv", c.vovv},
                                                  {"vvvv", c.vvvv}, {"ovvo", c.ovvo}, {"oovo", c.oovo}, {"ovov", c.ovov},
                                                  {"vvvo", c.vvvo}, {"ovoo", c.ovoo}, {"oooo", c.oooo}};
    for (const auto& [types, var] : blocks) T.nograd[var] = 0;
    T.backward(L);
    ccrelax::Input in;
    in.w = &w, in.mo = &mo, in.nfc = nfc, in.no = no, in.gam = &gam;
    for (const auto& p : so) in.spin.push_back(p.spin), in.orb.push_back(p.mo);
    for (const auto& [types, var] : blocks) in.gamma2.push_back({types, &T.g[var]});
    if (opt.triples_density) {
      in.gamma2.push_back({"vovv", &tg.gvovv}), in.gamma2.push_back({"ovoo", &tg.govoo}), in.gamma2.push_back({"oovv", &tg.goovv});
      in.canonical = true;
    }
    res.D_relaxed = ccrelax::relaxed_density(in);
  }
  return res;
}

}  // namespace dusk
