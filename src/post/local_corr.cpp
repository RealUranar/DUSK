// Closed-shell local MP2 / CCSD with local natural orbitals, cluster-in-molecule style (issue #10, stage 1).
// The scheme and the references are at the top of include/dusk/local.hpp; the staged plan is in docs/HANDOVER.md.
//
// Indices: i, j, k, l localised active occupied orbitals (o); a, b, c virtual orbitals (canonical or, inside the space
// of one localised orbital, semicanonical LNOs). K[i][a][j][b] = (ia|jb), amplitudes T[i][j][a][b] (alpha-beta).
// Local MP2 (Pulay, Saebo 1986) with occupied Fock matrix F (not diagonal for localised orbitals) and diagonal virtual
// energies e_a:   R_ijab = K_iajb + (e_a + e_b) T_ijab - sum_k (F_ik T_kjab + F_kj T_ikab) = 0,
// solved by Jacobi steps T += R / (F_ii + F_jj - e_a - e_b) with DIIS.  E_i = sum_j sum_ab K_iajb (2 T_ijab - T_ijba).
// Virtual density of orbital i, from its pairs: D(i) = sum_j sym(T^ij^T X^ij + T^ij X^ij^T), T^ij the v x v matrix
// [a][b], X^ij = 2 T^ij - T^ij^T. sum_i D(i) is the spin-summed MP2 virtual density (pyscf's rmp2 make_rdm1 vv block).
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "dusk/local.hpp"
#include "post/cc_internal.hpp"
#include "post/mo_integrals.hpp"

namespace dusk {
namespace {

using Vec = std::vector<double>;

struct Lmp2 {
  Vec T;  // [i][j][a][b]
  Vec e;  // E_i
};

// Local MP2 amplitudes for integrals K [i][a][j][b] (o, v), occupied Fock F (o x o), virtual energies ev (v).
Lmp2 solve_lmp2(const Vec& K, const Matrix& F, const Vec& ev, const LocalCorrelationOptions& opt) {
  const std::size_t o = F.rows, v = ev.size(), vv = v * v;
  auto kidx = [&](std::size_t i, std::size_t a, std::size_t j, std::size_t b) { return ((i * v + a) * o + j) * v + b; };
  auto tidx = [&](std::size_t i, std::size_t j, std::size_t a, std::size_t b) { return ((i * o + j) * v + a) * v + b; };
  Vec Dn(o * o * vv);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b) Dn[tidx(i, j, a, b)] = F(i, i) + F(j, j) - ev[a] - ev[b];
  Lmp2 r;
  r.T.assign(o * o * vv, 0.0);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b) r.T[tidx(i, j, a, b)] = K[kidx(i, a, j, b)] / Dn[tidx(i, j, a, b)];
  ccdetail::Diis diis;
  Vec R(r.T.size());
  bool ok = false;
  for (int it = 1; it <= opt.max_iter; ++it) {
    double rmax = 0;
    for (std::size_t i = 0; i < o; ++i)
      for (std::size_t j = 0; j < o; ++j) {
        double* Rij = &R[tidx(i, j, 0, 0)];
        for (std::size_t a = 0; a < v; ++a)
          for (std::size_t b = 0; b < v; ++b) Rij[a * v + b] = K[kidx(i, a, j, b)] + (ev[a] + ev[b]) * r.T[tidx(i, j, a, b)];
        for (std::size_t k = 0; k < o; ++k) {
          const double fik = F(i, k), fkj = F(k, j);
          const double* Tkj = &r.T[tidx(k, j, 0, 0)];
          const double* Tik = &r.T[tidx(i, k, 0, 0)];
          for (std::size_t ab = 0; ab < vv; ++ab) Rij[ab] -= fik * Tkj[ab] + fkj * Tik[ab];
        }
        for (std::size_t ab = 0; ab < vv; ++ab) rmax = std::max(rmax, std::abs(Rij[ab]));
      }
    if (rmax < opt.conv_residual) {
      ok = true;
      break;
    }
    Vec x = r.T, err(R.size());
    for (std::size_t m = 0; m < R.size(); ++m) err[m] = R[m] / Dn[m], x[m] += err[m];
    r.T = diis.next(x, err);
  }
  if (!ok) throw std::runtime_error("local_correlation: the local MP2 equations did not converge");
  r.e.assign(o, 0.0);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b)
          r.e[i] += K[kidx(i, a, j, b)] * (2 * r.T[tidx(i, j, a, b)] - r.T[tidx(i, j, b, a)]);
  return r;
}

// Virtual density D(i) of localised orbital i (see the top of the file).
Matrix virtual_density(const Vec& T, std::size_t o, std::size_t v, std::size_t i) {
  Matrix D(v, v);
  Matrix Tij(v, v), X(v, v);
  for (std::size_t j = 0; j < o; ++j) {
    const double* t = &T[((i * o + j) * v) * v];
    std::copy(t, t + v * v, Tij.a.begin());
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) X(a, b) = 2 * Tij(a, b) - Tij(b, a);
    la::axpy(D, 1.0, la::gemm(Tij, true, X, false));
    la::axpy(D, 1.0, la::gemm(Tij, false, X, true));
  }
  for (std::size_t a = 0; a < v; ++a)
    for (std::size_t b = 0; b < a; ++b) D(a, b) = D(b, a) = 0.5 * (D(a, b) + D(b, a));
  return D;
}

// K [i][a][j][b] with both virtual indices transformed by Q (v x m): K'[i][a'][j][b'].
Vec transform_virtuals(const Vec& K, std::size_t o, std::size_t v, const Matrix& Q) {
  const std::size_t m = Q.cols;
  Vec out(o * m * o * m, 0.0);
  Matrix B(v, v);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j) {
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b) B(a, b) = K[((i * v + a) * o + j) * v + b];
      const Matrix P = la::gemm(Q, true, la::gemm(B, false, Q, false), false);
      for (std::size_t a = 0; a < m; ++a)
        for (std::size_t b = 0; b < m; ++b) out[((i * m + a) * o + j) * m + b] = P(a, b);
    }
  return out;
}

Matrix columns(const Matrix& C, std::size_t first, std::size_t count) {
  Matrix out(C.rows, count);
  for (std::size_t r = 0; r < C.rows; ++r)
    for (std::size_t c = 0; c < count; ++c) out(r, c) = C(r, first + c);
  return out;
}

}  // namespace

LocalCorrelationResult local_correlation(SCF& scf, const Result& hf, const LocalCorrelationOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (scf.options().method != "hf") throw std::invalid_argument("local_correlation: the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument("local_correlation: the reference must use exact integrals, not RI");
  if (w.unrestricted || w.restricted_open || w.nalpha != w.nbeta)
    throw std::invalid_argument("local_correlation: only restricted closed-shell references are supported (open shell: not yet)");
  if (!hf.converged) throw std::invalid_argument("local_correlation: the SCF did not converge");
  const std::size_t nmo = w.nmo, nocc = static_cast<std::size_t>(w.nalpha), nbf = w.nbf;
  if (opt.frozen_core < 0 || static_cast<std::size_t>(opt.frozen_core) >= nocc)
    throw std::invalid_argument("local_correlation: bad number of frozen core orbitals");
  const std::size_t nfc = static_cast<std::size_t>(opt.frozen_core), o = nocc - nfc, v = nmo - nocc;
  if (v == 0) throw std::invalid_argument("local_correlation: no virtual orbitals");

  LocalCorrelationResult res;
  res.e_hf = hf.energy;
  res.nvir = static_cast<int>(v);
  res.orbitals = localize_occupied(scf, hf, {.method = opt.localization, .frozen_core = opt.frozen_core});
  const Matrix& U = res.orbitals.U;
  const Matrix CL = columns(res.orbitals.C, nfc, o), CV = columns(w.C[0], nocc, v);
  const Vec ev(w.eps[0].begin() + nocc, w.eps[0].begin() + nmo);
  Matrix Focc(o, o);  // U^T diag(eps) U
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t k = 0; k < o; ++k) Focc(i, j) += U(k, i) * w.eps[0][nfc + k] * U(k, j);

  // shortcut: the AO integrals (nbf^4) are held and transformed once per localised orbital, upgrade with domains and local density fitting (stage 2+)
  Vec ao = ao_eri(scf.basis());
  const Vec K = transform_eri(ao, nbf, CL, CV, CL, CV);
  const Lmp2 full = [&] {
    Timer tm("local_mp2_full");
    return solve_lmp2(K, Focc, ev, opt);
  }();
  for (double e : full.e) res.e_mp2_full += e;

  // occupied orbitals of every cluster: all active ones, semicanonical (for CCSD)
  Vec eo;
  const Matrix V = la::eigh(Focc, eo);
  const Matrix Cocc = la::gemm(CL, false, V, false);

  res.e_mp2_lmo.assign(o, 0.0), res.n_lno.assign(o, 0);
  if (opt.ccsd) res.e_ccsd_lmo.assign(o, 0.0);
  for (std::size_t i = 0; i < o; ++i) {
    Timer tm("local_cluster");
    Vec occ;
    const Matrix N = la::eigh(virtual_density(full.T, o, v, i), occ);  // ascending
    std::vector<std::size_t> keep;
    for (std::size_t a = v; a-- > 0;)
      if (opt.lno_threshold <= 0 || std::abs(occ[a]) >= opt.lno_threshold) keep.push_back(a);
    const std::size_t m = keep.size();
    res.n_lno[i] = static_cast<int>(m);
    if (m == 0) continue;  // E_i = 0: no virtual orbital left
    Matrix Q(v, m);
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t c = 0; c < m; ++c) Q(a, c) = N(a, keep[c]);
    // semicanonical LNOs: diagonalise the virtual Fock block in their span
    Matrix Fq(m, m);
    for (std::size_t a = 0; a < m; ++a)
      for (std::size_t b = 0; b < m; ++b)
        for (std::size_t c = 0; c < v; ++c) Fq(a, b) += Q(c, a) * ev[c] * Q(c, b);
    Vec el;
    Q = la::gemm(Q, false, la::eigh(Fq, el), false);

    const Vec Kl = transform_virtuals(K, o, v, Q);
    const Lmp2 loc = solve_lmp2(Kl, Focc, el, opt);
    res.e_mp2_lmo[i] = loc.e[i];
    res.e_mp2 += loc.e[i];

    if (!opt.ccsd) continue;
    // CCSD in (all active occupied, semicanonical) + (LNOs of i), amplitudes back to the localised basis for E_i
    const std::size_t nc = o + m;
    Matrix Cc(nbf, nc);
    const Matrix CQ = la::gemm(CV, false, Q, false);
    for (std::size_t r = 0; r < nbf; ++r) {
      for (std::size_t k = 0; k < o; ++k) Cc(r, k) = Cocc(r, k);
      for (std::size_t a = 0; a < m; ++a) Cc(r, o + a) = CQ(r, a);
    }
    const Vec g = transform_eri(ao, nbf, Cc, Cc, Cc, Cc);
    Matrix foo(o, o), fvv(m, m);
    for (std::size_t k = 0; k < o; ++k) foo(k, k) = eo[k];
    for (std::size_t a = 0; a < m; ++a) fvv(a, a) = el[a];
    CCOptions co;
    co.conv_energy = opt.conv_energy, co.conv_residual = opt.conv_residual, co.max_iter = opt.max_iter;
    const ccdetail::ClosedShellAmplitudes cs = ccdetail::ccsd_closed_shell_amplitudes(g, o, m, foo, fvv, co);
    // tau_ijab (localised i fixed, j) = sum_kl V_ik V_jl (t2_klab + t1_ka t1_lb)
    const std::size_t mm = m * m;
    Vec taui(o * mm, 0.0);  // [j][a][b]
    for (std::size_t k = 0; k < o; ++k)
      for (std::size_t l = 0; l < o; ++l) {
        Vec tau(mm);
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t b = 0; b < m; ++b) tau[a * m + b] = cs.t2[((k * o + l) * m + a) * m + b] + cs.t1[k * m + a] * cs.t1[l * m + b];
        for (std::size_t j = 0; j < o; ++j) {
          const double f = V(i, k) * V(j, l);
          double* tj = &taui[j * mm];
          for (std::size_t ab = 0; ab < mm; ++ab) tj[ab] += f * tau[ab];
        }
      }
    double ei = 0;
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t a = 0; a < m; ++a)
        for (std::size_t b = 0; b < m; ++b)
          ei += Kl[((i * m + a) * o + j) * m + b] * (2 * taui[(j * m + a) * m + b] - taui[(j * m + b) * m + a]);
    res.e_ccsd_lmo[i] = ei;
    res.e_ccsd += ei;
  }
  if (opt.ccsd) res.e_ccsd_corrected = res.e_ccsd + (res.e_mp2_full - res.e_mp2);
  return res;
}

}  // namespace dusk
