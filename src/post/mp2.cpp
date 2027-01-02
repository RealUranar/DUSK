// MP2 energy, unrelaxed and relaxed density, spin-unrestricted (alpha/beta blocks, RHF = equal spins).
//
// Orbitals: 0..nfc-1 frozen core, nfc..no-1 active occupied (i, j, k), no..n-1 virtual (a, b, c); s is the spin, o the other.
// Amplitudes (spin-orbital t_ij^ab = <ij||ab> / (e_i + e_j - e_a - e_b)):
//   same spin antisymmetrised, opposite spin (i, a of spin s, j, b of the other) (ia|jb) / D; made per occupied j from
//   the rows of j of an integral block and used at once, never stored whole.
// Relaxed density: the Hylleraas functional J = sum (ia|jb) t_ij^ab + sum_pq P_pq f_pq is stationary in t, so for a
// one-electron perturbation h' only its orbital dependence is needed. dJ/dh' = P.h' + g.kappa (kappa = orbital rotations).
// HF stationarity gives A kappa = -h' (A = orbital Hessian), hence kappa = -A^-1 h' and dJ/dh' = (P - z/2 at ov).h' with
// A z = g. With a frozen core the active-core rotations are fixed by f_ic = 0 and add a term s_ic to P and to g.
// RI-MP2 (MP2Options::aux_basis): every (pq|rs) of the amplitudes and of L is sum_P B_pq^P B_rs^P (post/df_ints.hpp), so
// the same functional with fitted integrals: P and L from post/ri_mp2.cpp. The frozen-core term and the Z-vector are those
// of the exact route; A and G[P] are the SCF's own J/K, so the density is the derivative of the energy (COSX: nearly,
// its response has no overlap fit).
// Double-hybrid reference (AH1): E = E_KS + c_ss E_ss + c_os E_os. E_KS is stationary in the orbitals, so its field
// derivative is D_KS.h'; the MP2 part is the same Hylleraas functional with the KS Fock matrix (its eigenvalues) and the
// KS orbitals, its P and L weighted per pair type (c_ss, c_os). Two things change: the Fock response G[P'] of g is the
// KS one (J - ax K - bx K_omega + fxc, response_products of the SCF part), and the orbital Hessian A is the KS one
// (z_vector). The result is D_KS plus the weighted relaxed correction; weights 1 (mp2()) give the unscaled one.
#include "dusk/mp2.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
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
#include "dft/xc.hpp"
#include "dusk/d4.hpp"
#include "integrals/jk.hpp"
#include "post/mo_integrals.hpp"
#include "post/ri_mp2.hpp"
#include "post/rohf_semicanonical.hpp"
#include "dusk/response.hpp"
#include "dusk/tddft.hpp"
#include "scf/fock.hpp"

namespace dusk {
namespace {

using Vec = std::vector<double>;

// RI-MP2: refused when its estimate exceeds this many times memory_mb, runs over the limit with a note between
// (the rule of the relaxed CC density, Y1)
constexpr double kRiOverMemory = 2.0;

struct Spin {
  int no = 0, nact = 0, nv = 0;
  const std::vector<double>* eps = nullptr;
  const Matrix* C = nullptr;
};

MP2Result mp2_weighted(SCF& scf, const Result& hf, const MP2Options& opt, const std::array<double, 2>& wpair);

}  // namespace

MP2Result mp2(SCF& scf, const Result& hf, const MP2Options& opt) { return mp2_weighted(scf, hf, opt, {1.0, 1.0}); }

namespace {

// wpair: weights of the same-spin (0) and opposite-spin (1) pairs in P and L (not in the energies): the density and
// Lagrangian of c_ss E_ss + c_os E_os
MP2Result mp2_weighted(SCF& scf, const Result& hf, const MP2Options& opt, const std::array<double, 2>& wpair) {
  const Wavefunction& w = hf.wfn;
  // a double hybrid's SCF part is a reference (its KS orbitals and eigenvalues, no singles term)
  const bool dh = scf.options().method != "hf" && dft::is_double_hybrid_method(scf.options().method);
  if (scf.options().method != "hf" && !dh)
    throw std::invalid_argument("mp2: the reference must be Hartree-Fock (or the SCF part of a double hybrid)");
  if (!opt.density && opt.relaxed) throw std::invalid_argument("mp2: density = false (energies only) needs relaxed = false");
  const bool fitted_ref = scf.density_fitted() || scf.options().jk == JKMethod::COSX;
  if (!dh && fitted_ref && opt.aux_basis == nullptr) throw std::invalid_argument("mp2: a reference with RI or COSX needs RI-MP2 (aux_basis); without it the reference must use exact integrals");
  if (dh && w.restricted_open) throw std::invalid_argument("mp2: a double hybrid on a restricted open-shell reference is not supported");
  if (!hf.converged) throw std::invalid_argument("mp2: the SCF did not converge");
  const int n = static_cast<int>(w.nmo), nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("mp2: bad number of frozen core orbitals");
  const bool ri = opt.aux_basis != nullptr;
  if (ri && w.restricted_open) throw std::invalid_argument("mp2: RI-MP2 (aux_basis) on an ROHF reference is not supported");
  if (ri && opt.aux_basis->angular() != scf.basis().angular())
    throw std::invalid_argument("mp2: orbital and auxiliary basis differ in angular type");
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

  // ---- one sweep per integral block B[o][s] = (p q | j b) in rows of j (MOBlock::Rows::Third, each row [p][q][b]):
  //      j active occupied and b virtual of spin o; p, q of spin s, every orbital for the relaxed density (the Lagrangian
  //      needs (q a|j b) and (q i|j b)), else only p = i active occupied and q = a virtual ((ia|jb) for the energy and the
  //      unrelaxed density: o^2 v^2 instead of n^2 o v). Per row j the amplitudes t_ij^ab (i, a of spin s) are made from
  //      the row, go into the energy, P_s and L_s, and are dropped: no amplitudes are stored. RHF: one block, both pair
  //      types from it. UHF: (s, s) for both spins, (beta, alpha) (opposite-spin energy, alpha density and Lagrangian)
  //      and with the density also (alpha, beta) (beta density and Lagrangian). One block at a time, in memory or on disk
  //      within memory_mb; on disk its rows are read once, in batches. RI: post/ri_mp2.cpp instead ----
  const bool full = opt.relaxed;  // rows over all orbitals
  auto cols = [](const Matrix& C, int c0, int nc) {
    Matrix M(C.rows, nc);
    for (std::size_t r = 0; r < C.rows; ++r)
      for (int c = 0; c < nc; ++c) M(r, c) = C(r, c0 + c);
    return M;
  };
  std::array<Matrix, 2> Co, Cv;  // active occupied and virtual columns
  int amax = 0, vmax = 0;
  for (int s = 0; s < 2; ++s) {
    Co[s] = cols(*sp[s].C, nfc, sp[s].nact);
    Cv[s] = cols(*sp[s].C, sp[s].no, sp[s].nv);
    amax = std::max(amax, sp[s].nact), vmax = std::max(vmax, sp[s].nv);
  }
  // what the sweep holds besides the block: the amplitudes of one row (two pair types for RHF, two orders each) and
  // n x n matrices (densities, Lagrangians, their per-spin parts); the rest is the block's (or its read buffer's)
  const double held = 8.0 * (4.0 * amax * double(vmax) * vmax + 24.0 * double(n) * n);
  const double budget = std::max(0.0, scf.options().memory_mb * 1048576.0 - held);
  double e_ss = 0, e_os = 0;
  std::array<Matrix, 2> Poo, Pvv, Li, La;  // per spin: P_ij, P_ab, L[q][i], L[q][a] (q any orbital)
  for (int s = 0; s < 2; ++s) {
    if (opt.density) Poo[s] = Matrix(sp[s].nact, sp[s].nact), Pvv[s] = Matrix(sp[s].nv, sp[s].nv);
    if (opt.relaxed) Li[s] = Matrix(n, sp[s].nact), La[s] = Matrix(n, sp[s].nv);
  }
  if (ri) {
    std::vector<RiMp2Spin> spins;
    for (int s = 0; s < (w.unrestricted ? 2 : 1); ++s) spins.push_back({sp[s].C, sp[s].eps, nfc, sp[s].no});
    const double mb = scf.options().memory_mb;
    RiMp2Options o{.c_ss = wpair[0], .c_os = wpair[1], .density = opt.density, .lagrangian = opt.relaxed, .single = scf.options().ri_mixed_precision};
    o.block_mb = std::clamp(mb / 8, 16.0, 512.0);
    const double need_mb = std::ceil(ri_mp2_bytes(scf.basis(), *opt.aux_basis, spins, o) / 1048576.0);
    if (need_mb > kRiOverMemory * mb) {
      char msg[400];
      std::snprintf(msg, sizeof msg,
                    "mp2: RI-MP2 needs about %.0f MB (fitted integrals of %zu auxiliary functions in memory), more than %g "
                    "times memory_mb = %g; it runs with memory_mb >= %.0f, or use exact integrals (aux_basis = nullptr: on disk)",
                    need_mb, opt.aux_basis->nbf(), kRiOverMemory, mb, std::ceil(need_mb / kRiOverMemory));
      throw std::runtime_error(msg);
    }
    if (need_mb > mb && scf.options().verbosity >= 1)
      std::printf("     mp2: RI-MP2 needs about %.0f MB, more than memory_mb = %g: runs over the limit (refused above %g times)\n",
                  need_mb, mb, kRiOverMemory);
    RiMp2Result x = ri_mp2(scf.basis(), *opt.aux_basis, spins, o);
    e_ss = x.e_ss, e_os = x.e_os;
    Poo = std::move(x.Poo), Pvv = std::move(x.Pvv), Li = std::move(x.Li), La = std::move(x.La);
  }
  std::vector<std::array<int, 2>> blocks{{0, 0}};  // {o, s}
  if (ri) blocks.clear();
  else if (w.unrestricted) {
    blocks = {{0, 0}, {1, 1}, {1, 0}};
    if (opt.density) blocks = {{0, 0}, {0, 1}, {1, 1}, {1, 0}};
  }
  auto empty = [&](std::size_t k) {
    const Spin &S = sp[blocks[k][1]], &O = sp[blocks[k][0]];
    return S.nact == 0 || S.nv == 0 || O.nact == 0 || O.nv == 0;
  };
  auto c12 = [&](std::size_t k) {
    const int s = blocks[k][1];
    return std::array<const Matrix*, 2>{full ? sp[s].C : &Co[s], full ? sp[s].C : &Cv[s]};
  };
  auto bytes = [&](std::size_t k) {
    const int o = blocks[k][0];
    return 8.0 * double(Co[o].cols) * double(Cv[o].cols) * double(c12(k)[0]->cols) * double(c12(k)[1]->cols);
  };
  // the block of k: in memory when it fits, else on disk; the blocks of one o that go to disk share C3 C4 and come from
  // one integral pass (MOBlock::on_disk), made when the first of them is swept
  std::vector<std::unique_ptr<MOBlock>> made(blocks.size());
  auto make = [&](std::size_t k) {
    const int o = blocks[k][0];
    if (made[k]) return std::move(made[k]);
    if (MOBlock::fits(bytes(k), budget, scf.options()))
      return std::make_unique<MOBlock>(scf.basis(), scf.options(), budget, *c12(k)[0], *c12(k)[1], Co[o], Cv[o], MOBlock::Rows::Third);
    std::vector<std::size_t> group;
    std::vector<std::array<const Matrix*, 2>> c;
    for (std::size_t x = k; x < blocks.size(); ++x)
      if (blocks[x][0] == o && !empty(x) && !MOBlock::fits(bytes(x), budget, scf.options())) group.push_back(x), c.push_back(c12(x));
    std::vector<MOBlock> v = MOBlock::on_disk(scf.basis(), scf.options(), budget, c, Co[o], Cv[o], MOBlock::Rows::Third);
    for (std::size_t g = 0; g < group.size(); ++g) made[group[g]] = std::make_unique<MOBlock>(std::move(v[g]));
    return std::move(made[k]);
  };
  std::optional<Timer> tm;  // the stages of mp2(), for bench/bench_post.cpp
  for (std::size_t k = 0; k < blocks.size(); ++k) {
    const int o = blocks[k][0], s = blocks[k][1];  // not a structured binding: OpenMP cannot capture those
    const Spin &S = sp[s], &O = sp[o];
    const int ni = S.nact, va = S.nv, nj = O.nact, vb = O.nv;
    if (empty(k)) continue;
    tm.reset();
    const std::unique_ptr<MOBlock> Bp = make(k);
    tm.emplace("mp2_amplitudes");
    const bool rhf = !w.unrestricted, same = o == s;
    const bool ss = same, os = !same || rhf;          // pair types made from this block
    const bool e_this = !(w.unrestricted && o == 0);  // UHF: the opposite-spin energy from (beta, alpha) only
    const std::size_t nq = full ? n : va, abn = static_cast<std::size_t>(va) * vb;
    const int i0 = full ? nfc : 0, a0 = full ? S.no : 0;
    const std::size_t pstride = nq * vb;  // doubles per p in a row
    // t[i][a][b] for P_ij and L[q][i], tb[i][b][a] for P_ab and L[q][a]; pair type 0 same spin, 1 opposite spin
    std::array<Vec, 2> t, tb;
    for (int k = 0; k < 2; ++k)
      if (k == 0 ? ss : os) {
        t[k].resize(ni * abn);
        if (opt.density) tb[k].resize(ni * abn);
      }
    Vec es(ni), eo(ni);
    auto gemm = [](CBLAS_TRANSPOSE ta, CBLAS_TRANSPOSE tb_, int m, int nn, int k, double alpha, const double* A, std::size_t lda,
                   const double* Bm, std::size_t ldb, Matrix& C) {
      cblas_dgemm(CblasRowMajor, ta, tb_, m, nn, k, alpha, A, static_cast<int>(lda), Bm, static_cast<int>(ldb), 1.0, C.a.data(),
                  static_cast<int>(C.cols));
    };
    const int nb = static_cast<int>(Bp->batch(budget / 2));
    const std::size_t rsize = Bp->row_size();
    for (int j0 = 0; j0 < nj; j0 += nb) {
      const int m = std::min(nb, nj - j0);
      const double* rows = Bp->rows_at(static_cast<std::size_t>(j0), static_cast<std::size_t>(m));
      for (int jr = 0; jr < m; ++jr) {
        const double* R = rows + static_cast<std::size_t>(jr) * rsize;  // R[p][q][b] = (p q|j b)
        const double ej = eps(o, nfc + j0 + jr);
        OmpExceptions ex;
#pragma omp parallel for schedule(static)
        for (int i = 0; i < ni; ++i) ex.run([&] {
          omp_fault_point(8);
          const double eij = eps(s, nfc + i) + ej;
          const double* Ri = R + static_cast<std::size_t>(i0 + i) * pstride;
          double xs = 0, xo = 0;
          for (int a = 0; a < va; ++a)
            for (int b = 0; b < vb; ++b) {
              const double d = eij - eps(s, S.no + a) - eps(o, O.no + b);
              const double g = Ri[static_cast<std::size_t>(a0 + a) * vb + b];  // (ia|jb)
              const std::size_t x = static_cast<std::size_t>(i) * abn + static_cast<std::size_t>(a) * vb + b;
              const std::size_t y = (static_cast<std::size_t>(i) * vb + b) * va + a;
              if (ss) {
                const double gs = g - Ri[static_cast<std::size_t>(a0 + b) * vb + a];  // (ia|jb) - (ib|ja)
                const double ts = gs / d;
                xs += 0.25 * gs * ts;
                t[0][x] = ts;
                if (opt.density) tb[0][y] = ts;
              }
              if (os) {
                const double to = g / d;
                xo += g * to;
                t[1][x] = to;
                if (opt.density) tb[1][y] = to;
              }
            }
          es[i] = xs, eo[i] = xo;
        });
        ex.rethrow();
        for (int i = 0; i < ni; ++i) {
          if (ss) e_ss += es[i];
          if (os && e_this) e_os += eo[i];
        }
        if (!opt.density) continue;
        for (int k = 0; k < 2; ++k) {
          if (!(k == 0 ? ss : os)) continue;
          const double wt = (k == 0 ? 0.5 : 1.0) * wpair[k], wl = 2.0 * wpair[k];
          // P_ij = -w sum t_ij^ab t_kj^ab (sum over rows j and a b), P_ab = w sum t_ij^ab t_ij^cb (rows j, i and b)
          gemm(CblasNoTrans, CblasTrans, ni, ni, static_cast<int>(abn), -wt, t[k].data(), abn, t[k].data(), abn, Poo[s]);
          gemm(CblasTrans, CblasNoTrans, va, va, ni * vb, wt, tb[k].data(), va, tb[k].data(), va, Pvv[s]);
          if (!opt.relaxed) continue;
          // L[q][i] = 2 sum_ab (q a|j b) t_ij^ab, L[q][a] = 2 sum_ib (q i|j b) t_ij^ab: one dgemm each over the row
          gemm(CblasNoTrans, CblasTrans, n, ni, static_cast<int>(abn), wl, R + static_cast<std::size_t>(a0) * vb, pstride, t[k].data(),
               abn, Li[s]);
          gemm(CblasNoTrans, CblasNoTrans, n, va, ni * vb, wl, R + static_cast<std::size_t>(i0) * vb, pstride, tb[k].data(), va, La[s]);
        }
      }
    }
  }
  tm.reset();
  if (!w.unrestricted && !ri) e_ss *= 2;  // RHF: the beta same-spin energy equals the alpha one (x + x = 2 x exactly)
  std::array<Vec, 2> P, L;
  for (int s = 0; s < 2 && opt.density; ++s) {
    if (s == 1 && !w.unrestricted) {  // RHF: both spins alike
      P[1] = P[0], L[1] = L[0];
      break;
    }
    const Spin& S = sp[s];
    P[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    for (int i = 0; i < S.nact; ++i)
      for (int j = 0; j < S.nact; ++j) P[s][static_cast<std::size_t>(nfc + i) * n + nfc + j] = Poo[s](i, j);
    for (int a = 0; a < S.nv; ++a)
      for (int b = 0; b < S.nv; ++b) P[s][static_cast<std::size_t>(S.no + a) * n + S.no + b] = Pvv[s](a, b);
    if (!opt.relaxed) continue;
    L[s].assign(static_cast<std::size_t>(n) * n, 0.0);
    for (int q = 0; q < n; ++q) {
      double* Lq = &L[s][static_cast<std::size_t>(q) * n];
      for (int i = 0; i < S.nact; ++i) Lq[nfc + i] = Li[s](q, i);
      // RI: q occupied only, all that is used below
      for (int a = 0; a < S.nv && q < (int)La[s].rows; ++a) Lq[S.no + a] = La[s](q, a);
    }
  }

  MP2Result res;
  res.e_hf = hf.energy;
  res.e_same_spin = e_ss;
  res.e_opposite_spin = e_os;
  res.e_corr = res.e_same_spin + res.e_opposite_spin;
  res.e_total = res.e_hf + res.e_corr;
  if (!opt.density) return res;

  // MO density (HF occupations + X) to an AO spin density
  auto to_ao = [&](int s, const Vec& X) {
    Matrix M(n, n);
    for (int p = 0; p < n; ++p)
      for (int q = 0; q < n; ++q) M(p, q) = X[static_cast<std::size_t>(p) * n + q] + (p == q && p < sp[s].no ? 1.0 : 0.0);
    return la::gemm(la::gemm(*sp[s].C, false, M, false), false, *sp[s].C, true);
  };
  for (int s = 0; s < 2; ++s) res.D_unrelaxed[s] = to_ao(s, P[s]);
  if (!opt.relaxed) return res;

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

  if (dh || fitted_ref) {  // KS Fock response and KS orbital Hessian of the SCF part (see the top of the file)
    tm.emplace("mp2_zvector");
    const ScfPartResponse scf_part;  // the MP2 part's response is the one built here
    // G^s[P'] = C_s^T dF_s[C P' C^T] C_s (its virtual-occupied block) with dF_s = J[D_a + D_b] - K_s + fxc_s of the SCF part; P' scaled to max 1 for
    // the build (relative screening, as Gov below)
    std::array<Matrix, 2> GP;  // [a][i]
    double xmax = 0;
    for (int s = 0; s < 2; ++s)
      for (double x : Pp[s]) xmax = std::max(xmax, std::abs(x));
    if (xmax == 0) {
      for (int s = 0; s < 2; ++s) GP[s] = Matrix(sp[s].nv, sp[s].no);
    } else {
      const int nd = w.unrestricted ? 2 : 1;  // closed shell: one spin density, both spins alike
      std::vector<Matrix> D(nd), Dr, Cocc, G;
      for (int s = 0; s < nd; ++s) {
        Matrix Xs(n, n);
        Xs.a = Pp[s];
        for (double& x : Xs.a) x /= xmax;
        D[s] = la::gemm(la::gemm(*sp[s].C, false, Xs, false), false, *sp[s].C, true);
      }
      for (int s = 0; s < nd; ++s) Dr.push_back(w.D[s]), Cocc.push_back(cols(*sp[s].C, 0, sp[s].no));
      if (!response_model(scf, hf).occupied_response(Dr, D, Cocc, nullptr, scf.options().ri_mixed_precision, false, G)) {
        const ResponseProducts rp = response_products(scf, hf, D, w.unrestricted ? ResponseSpin::Unrestricted : ResponseSpin::Singlet);
        G.clear();
        for (int s = 0; s < nd; ++s) {
          Matrix F = rp.J[s];
          la::axpy(F, -1.0, rp.K[s]);
          la::axpy(F, 1.0, rp.fxc[s]);
          G.push_back(la::gemm(F, false, Cocc[s], false));
        }
      }
      for (int s = 0; s < nd; ++s) {
        GP[s] = la::gemm(cols(*sp[s].C, sp[s].no, sp[s].nv), true, G[s], false);
        for (double& x : GP[s].a) x *= xmax;
      }
    }
    // A z = g with the KS orbital Hessian (z_vector's A + B); restricted: the singlet (z_beta = z_alpha, g alike)
    const int nsp = w.unrestricted ? 2 : 1;
    std::vector<Matrix> rhs;
    for (int s = 0; s < nsp; ++s) {
      Matrix R(sp[s].no, sp[s].nv);
      for (int a = 0; a < sp[s].nv; ++a)
        for (int i = 0; i < sp[s].no; ++i) {
          const int pa = sp[s].no + a;
          R(i, a) = L[s][static_cast<std::size_t>(pa) * n + i] - L[s][static_cast<std::size_t>(i) * n + pa] + 2 * GP[s](a, i);
        }
      rhs.push_back(std::move(R));
    }
    // right-hand side scaled to max 1 for the solve: the MP2 Lagrangian is small, and z_vector's relative residual 1e-9
    // then asked for products of trial densities far below the J/K screening threshold (CH3CHO def2-TZVP B2PLYP at the
    // default integral_threshold 1e-12: 'not converged in 200 iterations', def2-SVP: 'not positive definite')
    double rmax = 0;
    for (const Matrix& R : rhs)
      for (double x : R.a) rmax = std::max(rmax, std::abs(x));
    if (rmax > 0)
      for (Matrix& R : rhs)
        for (double& x : R.a) x /= rmax;
    // relative residual: 1e-9, looser with coarse screening (the products are no more exact than integral_threshold) and
    // with the SCF's own convergence, up to 1e-5 at the default one: the density then moves by 1e-7, by 1e-6 with the SCF's
    const double ztol = std::max({1e-9, 10 * scf.options().integral_threshold, std::min(1e-5, 10 * scf.options().convergence.commutator)});
    std::vector<Matrix> Z =
        z_vector(scf, hf, rhs, w.unrestricted ? ResponseSpin::Unrestricted : ResponseSpin::Singlet, ztol, 200);
    for (Matrix& Zs : Z)
      for (double& x : Zs.a) x *= rmax;
    for (int s = 0; s < 2; ++s) {
      const Matrix& Zs = Z[w.unrestricted ? s : 0];
      Vec X = Pp[s];
      for (int a = 0; a < sp[s].nv; ++a)
        for (int i = 0; i < sp[s].no; ++i) {
          const int pa = sp[s].no + a;
          X[static_cast<std::size_t>(pa) * n + i] -= Zs(i, a) / 2;
          X[static_cast<std::size_t>(i) * n + pa] -= Zs(i, a) / 2;
        }
      res.D_relaxed[s] = to_ao(s, X);
    }
    return res;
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
    const int nd = w.unrestricted ? 2 : 1;  // closed shell: X alike for both spins, one build
    std::vector<Matrix> D(nd), J, Kx;
    for (int s = 0; s < nd; ++s) {
      Matrix Xs(n, n);
      Xs.a = X[s];
      for (double& x : Xs.a) x /= xmax;
      D[s] = la::gemm(la::gemm(*sp[s].C, false, Xs, false), false, *sp[s].C, true);
    }
    jk->build(D, &J, &Kx);
    for (int s = 0; s < nd; ++s) {
      Matrix F = J[0];
      la::axpy(F, 1.0, J[nd - 1]);
      la::axpy(F, -1.0, Kx[s]);
      out[s] = la::gemm(la::gemm(*sp[s].C, true, F, false), false, *sp[s].C, false).a;
      for (double& x : out[s]) x *= xmax;
    }
    if (nd == 1) out[1] = out[0];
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

}  // namespace

int chemical_core(int Z, int ecp_core_electrons) {
  // pyscf.data.elements.chemcore_atm (pyscf 2.15.1), index Z; checked against it in "mp2: chemical_core counts ..."
  static constexpr std::array<int, 119> table = {
      0,                                                                                               // ghost
      0,  0,                                                                                           // H-He
      0,  0,  1,  1,  1,  1,  1,  1,                                                                   // Li-Ne
      1,  1,  5,  5,  5,  5,  5,  5,                                                                   // Na-Ar
      5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  9,  9,  9,  9,  9,  9,                           // K-Kr
      9,  9,  14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 18, 18, 18, 18, 18, 18,                          // Rb-Xe
      18, 18,                                                                                          // Cs-Ba
      18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 23,                                      // La-Lu
      23, 23, 23, 23, 23, 23, 23, 23, 23, 34, 34, 34, 34, 34, 34,                                      // Hf-Rn
      34, 34,                                                                                          // Fr-Ra
      34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34,                                      // Ac-Lr
      50, 50, 50, 50, 50, 50, 50, 50, 50, 55, 55, 55, 55, 55, 55};                                     // Rf-Og
  if (Z < 0 || Z >= static_cast<int>(table.size()))
    throw std::invalid_argument("chemical_core: atomic number " + std::to_string(Z) + " outside 0 .. 118");
  if (ecp_core_electrons < 0 || ecp_core_electrons > Z)
    throw std::invalid_argument("chemical_core: " + std::to_string(ecp_core_electrons) + " ECP core electrons for Z = " +
                                std::to_string(Z));
  const int core = table[static_cast<std::size_t>(Z)], ecp_orbitals = ecp_core_electrons / 2;
  return ecp_orbitals > core ? 0 : core - ecp_orbitals;
}

int chemical_core(const Molecule& mol) {
  int n = 0;
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) n += chemical_core(mol.atoms[i].Z, i < mol.ncore.size() ? mol.ncore[i] : 0);
  return n;
}

int chemical_core(const Molecule& mol, std::span<const bite::EcpCenter> ecp) {
  std::vector<int> ncore(mol.atoms.size(), 0);
  for (const bite::EcpCenter& c : ecp) {
    if (c.atom < 0 || static_cast<std::size_t>(c.atom) >= mol.atoms.size())
      throw std::invalid_argument("chemical_core: ECP centre on atom " + std::to_string(c.atom) + " outside the molecule");
    ncore[static_cast<std::size_t>(c.atom)] = c.potential.ncore;
  }
  int n = 0;
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) n += chemical_core(mol.atoms[i].Z, ncore[i]);
  return n;
}

bool core_first(const SCF& scf, Wavefunction& w) {
  const Molecule& mol = scf.molecule();
  const bite::Basis& basis = scf.basis();
  std::map<std::pair<int, int>, int> index;  // (Z, electrons in the core potential) -> element
  std::vector<int> need, of_atom, of_function(w.nbf, -1);
  for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
    const int Z = mol.atoms[a].Z, ncore = a < mol.ncore.size() ? mol.ncore[a] : 0;
    const int e = index.try_emplace({Z, ncore}, static_cast<int>(index.size())).first->second;
    if (e == static_cast<int>(need.size())) need.push_back(0);
    need[e] += chemical_core(Z, ncore), of_atom.push_back(e);
  }
  int total = 0;
  for (int k : need) total += k;
  if (need.size() < 2 || total == 0) return false;
  for (std::size_t s = 0; s < basis.nshell(); ++s) {
    const bite::ShellView sh = basis.shell(s);
    std::size_t near = 0;
    double dmin = 1e300;
    for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
      const auto& p = mol.atoms[a].position;
      const double d = std::hypot(sh.center[0] - p[0], sh.center[1] - p[1], sh.center[2] - p[2]);
      if (d < dmin) dmin = d, near = a;
    }
    for (int f = 0; f < sh.nfunc; ++f) of_function[sh.offset + f] = of_atom[near];
  }
  bool moved = false;
  for (int s = 0; s < (w.unrestricted ? 2 : 1); ++s) {
    const int no = s == 0 ? w.nalpha : w.nbeta;
    if (total >= no) continue;
    Matrix C(w.nbf, no);
    for (std::size_t m = 0; m < w.nbf; ++m)
      for (int i = 0; i < no; ++i) C(m, i) = w.C[s](m, i);
    const Matrix SC = la::gemm(scf.overlap(), false, C, false);
    std::vector<int> left = need, order, rest;
    for (int i = 0; i < no; ++i) {
      std::vector<double> q(need.size());
      for (std::size_t m = 0; m < w.nbf; ++m) q[of_function[m]] += C(m, i) * SC(m, i);
      int& k = left[std::max_element(q.begin(), q.end()) - q.begin()];
      if (k > 0) --k, order.push_back(i);
      else rest.push_back(i);
    }
    if (static_cast<int>(order.size()) != total || order.back() == total - 1) continue;
    if (w.restricted_open)
      throw std::invalid_argument("core_first: the lowest " + std::to_string(total) + " orbitals of this ROHF reference are not the chemical core: frozen_core = 0, or a UHF reference");
    order.insert(order.end(), rest.begin(), rest.end());
    const std::vector<double> eps = w.eps[s];
    for (int i = 0; i < no; ++i) {
      w.eps[s][i] = eps[order[i]];
      for (std::size_t m = 0; m < w.nbf; ++m) w.C[s](m, i) = C(m, order[i]);
    }
    moved = true;
  }
  return moved;
}

bool is_double_hybrid(const std::string& method) { return dft::is_double_hybrid_method(method); }

DoubleHybridResult double_hybrid(SCF& scf, const Result& r, const DoubleHybridOptions& opt) {
  const std::string& method = scf.options().method;
  if (!dft::is_double_hybrid_method(method))
    throw std::invalid_argument("double_hybrid: Options::method '" + method + "' is not a double hybrid");
  const dft::Functional f = dft::parse_functional(method);
  DoubleHybridResult res;
  res.frozen_core = opt.frozen_core;
  Result sorted;  // used where the lowest orbitals are not the core
  const Result* ref = &r;
  if (res.frozen_core < 0) {
    res.frozen_core = chemical_core(scf.molecule());
    if (r.converged && !r.wfn.restricted_open) {
      Wavefunction w = r.wfn;
      if (core_first(scf, w)) sorted = r, sorted.wfn = std::move(w), ref = &sorted;
    }
  }
  const MP2Result x = mp2_weighted(
      scf, *ref, {.frozen_core = res.frozen_core, .relaxed = opt.relaxed_density, .density = opt.relaxed_density, .aux_basis = opt.aux_basis},
      {f.pt2_ss, f.pt2_os});
  res.e_mp2_os = x.e_opposite_spin, res.e_mp2_ss = x.e_same_spin;
  res.D_relaxed = x.D_relaxed;
  res.e_scf = r.energy;
  res.c_os = f.pt2_os, res.c_ss = f.pt2_ss;
  res.e_pt2 = res.c_os * res.e_mp2_os + res.c_ss * res.e_mp2_ss;
  if (f.d4[0] != 0)
    res.e_dispersion = d4_dispersion(scf.molecule(), {.s6 = f.d4[0], .s8 = f.d4[1], .a1 = f.d4[2], .a2 = f.d4[3], .s9 = f.d4[4]}).energy;
  res.e_total = res.e_scf + res.e_pt2 + res.e_dispersion;
  return res;
}

}  // namespace dusk
