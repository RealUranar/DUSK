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
#include <memory>
#include <stdexcept>
#include <string>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "integrals/jk.hpp"
#include "post/cc_internal.hpp"

namespace dusk::ccrelax {
namespace {

using Vec = std::vector<double>;

constexpr double kDegenerate = 1e-6;   // Eh: orbital-energy difference below which a rotation cannot be resolved
constexpr double kStationary = 1e-7;   // largest gradient of L for the rotation of such a pair that still counts as zero
// o^2 v^2 tensors cc() holds beside the integrals at the peak of the relaxed density: amplitudes and multipliers (4),
// denominators (1), the Lambda DIIS history (up to 18), its work vectors (4), the residual's intermediates on the tape (about
// 25) and the derivatives in flight; checked against the measured peaks (Y1, docs/CHANGES.md)
constexpr double kTapeOOVV = 56;

}  // namespace

namespace {
// q indices per chunk of relaxed_density: as many as fit relaxed_chunk_cap (256 MB), at least one, at most all
std::size_t relaxed_chunk(std::size_t nso, std::size_t ng) {
  const double per_q = 8.0 * double((nso + ng) * nso * nso), fit = std::floor(relaxed_chunk_cap() / per_q);
  return std::max<std::size_t>(1, fit >= double(nso) ? nso : static_cast<std::size_t>(fit));
}
}  // namespace

double relaxed_slice_bytes(std::size_t nso, std::size_t ng) {
  return 8.0 * double(relaxed_chunk(nso, ng) * (nso + ng) * nso * nso);
}

double relaxed_bytes(std::size_t nmo, bool unrestricted, std::size_t o, std::size_t v, std::size_t nfc, bool triples_density) {
  const double O = double(o), V = double(v), N = double(nmo);
  const double blocks = V * V * V * V + 3 * O * V * V * V + 3 * O * O * V * V + 3 * O * O * O * V + O * O * O * O;
  double d = (unrestricted ? 3.0 : 1.0) * N * N * N * N + 2 * blocks + kTapeOOVV * O * O * V * V;
  // the (T) derivatives (vovv, ovoo, oovv, t2) and triples_energy's own buffers on the first thread (slices, the rows
  // of the oo pass: 3 o v^3 + o^2 v^2 + o^3 v + o^3); further threads and the kept triples only from what memory_mb leaves
  if (triples_density) d += 4 * O * V * V * V + 2 * O * O * O * V + 4 * O * O * V * V + O * O * O;
  return 8.0 * d + relaxed_slice_bytes(o + v, o + v + 2 * nfc);
}

namespace {
// q indices per chunk of closed_shell_w: per q the rows of Gs (nact^3), the integral rows (nmo nact^2) and the (ac|bd)
// product of one position (at most nact^3), as many as fit relaxed_chunk_cap, at least one, at most all
std::size_t closed_shell_chunk(std::size_t nmo, std::size_t nact) {
  const double per_q = 8.0 * double(nact * nact * (2 * nact + nmo)), fit = std::floor(relaxed_chunk_cap() / per_q);
  return std::max<std::size_t>(1, fit >= double(nact) ? nact : static_cast<std::size_t>(fit));
}
}  // namespace

void trim_heap() {
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
}

double closed_shell_w_chunk_bytes(std::size_t nmo, std::size_t nact) {
  return 8.0 * double(closed_shell_chunk(nmo, nact) * nact * nact * (2 * nact + nmo));
}

Matrix closed_shell_w(const ClosedShellGamma& in, MOBlock& ints) {
  const std::size_t no = in.no, nv = in.nv, na = no + nv, n2 = na * na;
  if (ints.rows() != na || ints.row_size() % n2 != 0) throw std::logic_error("ccrelax: integral rows do not match the active orbitals");
  const std::size_t nmo = ints.row_size() / n2;
  struct Block {
    std::size_t off[4], dim[4];
    const double* x;
  };
  std::vector<Block> blocks;
  for (const auto& [types, t] : in.blocks) {
    if (t->d.empty()) continue;
    Block b;
    for (int k = 0; k < 4; ++k) b.off[k] = types[k] == 'o' ? 0 : no, b.dim[k] = types[k] == 'o' ? no : nv;
    if (t->d.size() != b.dim[0] * b.dim[1] * b.dim[2] * b.dim[3]) throw std::logic_error("ccrelax: block size mismatch");
    b.x = t->d.data();
    blocks.push_back(b);
  }
  // (ac|bd): Gamma_acbd = sum_ij Y_ijab tau_ijcd = M[ab][cd], M = Ym^T Tm over the pairs ij; Ymt = Y [i][j][b][a] and
  // Tmt = tau [i][j][d][c] give the slices of M with b or d fixed as column blocks
  const bool vvvv = in.Y && !in.Y->d.empty();
  const std::size_t oo = no * no, vv = nv * nv;
  Vec Ymt, Tmt;
  if (vvvv) {
    if (in.Y->d.size() != oo * vv || !in.tau || in.tau->d.size() != oo * vv) throw std::logic_error("ccrelax: (ac|bd) factor size mismatch");
    Ymt.resize(oo * vv), Tmt.resize(oo * vv);
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)oo; ++ij)
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) {
          Ymt[(std::size_t)ij * vv + b * nv + a] = in.Y->d[(std::size_t)ij * vv + a * nv + b];
          Tmt[(std::size_t)ij * vv + b * nv + a] = in.tau->d[(std::size_t)ij * vv + a * nv + b];
        }
  }
  const double* Ym = vvvv ? in.Y->d.data() : nullptr;
  const double* Tm = vvvv ? in.tau->d.data() : nullptr;

  const std::size_t chunk = closed_shell_chunk(nmo, na);
  Matrix W(nmo, na);
  Vec Gq, R;
  for (std::size_t q0 = 0; q0 < na; q0 += chunk) {
    const std::size_t nq = std::min(chunk, na - q0);
    Gq.assign(nq * na * n2, 0.0);  // [q][p][r][s]
    auto at = [&](std::size_t q, std::size_t p, std::size_t r, std::size_t s) -> double& {
      return Gq[((q - q0) * na + p) * n2 + r * na + s];
    };
    // an element x of a block at (i, j, k, l) goes to Gs at (i, j, k, l), (j, i, k, l), (k, l, i, j) and (l, k, i, j):
    // `pos` picks one, the block index that lands on q is qk; each parallel loop runs over the p of Gs it writes
    for (const Block& b : blocks) {
      const std::size_t d0 = b.dim[0], d1 = b.dim[1], d2 = b.dim[2], d3 = b.dim[3];
      const std::size_t* o = b.off;
      auto x = [&](std::size_t i, std::size_t j, std::size_t k, std::size_t l) { return b.x[((i * d1 + j) * d2 + k) * d3 + l]; };
      for (int pos = 0; pos < 4; ++pos) {
        const int qk = pos == 0 ? 1 : pos == 1 ? 0 : pos == 2 ? 3 : 2;
        const std::size_t lo = std::max(q0, o[qk]), hi = std::min(q0 + nq, o[qk] + b.dim[qk]);
        for (std::size_t q = lo; q < hi; ++q) {
          const std::size_t m = q - o[qk];
          if (pos == 0) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)d0; ++i)
              for (std::size_t k = 0; k < d2; ++k)
                for (std::size_t l = 0; l < d3; ++l) at(q, o[0] + (std::size_t)i, o[2] + k, o[3] + l) += x((std::size_t)i, m, k, l);
          } else if (pos == 1) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t j = 0; j < (std::ptrdiff_t)d1; ++j)
              for (std::size_t k = 0; k < d2; ++k)
                for (std::size_t l = 0; l < d3; ++l) at(q, o[1] + (std::size_t)j, o[2] + k, o[3] + l) += x(m, (std::size_t)j, k, l);
          } else if (pos == 2) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)d2; ++k)
              for (std::size_t i = 0; i < d0; ++i)
                for (std::size_t j = 0; j < d1; ++j) at(q, o[2] + (std::size_t)k, o[0] + i, o[1] + j) += x(i, j, (std::size_t)k, m);
          } else {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t l = 0; l < (std::ptrdiff_t)d3; ++l)
              for (std::size_t i = 0; i < d0; ++i)
                for (std::size_t j = 0; j < d1; ++j) at(q, o[3] + (std::size_t)l, o[0] + i, o[1] + j) += x(i, j, m, (std::size_t)l);
          }
        }
      }
    }
    // (ac|bd) for the virtual q of this chunk, Gamma(a, c, b, d) = M[ab][cd] at its four positions:
    // (a, c, b, d) q = c; (c, a, b, d) q = a; (b, d, a, c) q = d; (d, b, a, c) q = b
    const std::size_t v0 = std::max(q0, no), v1 = std::min(q0 + nq, na);
    if (vvvv && v0 < v1) {
      const std::size_t c0 = v0 - no, nc = v1 - v0, w = nc * nv;
      R.resize(vv * w);
      auto V = [&](std::size_t k) { return no + k; };
      // q = c and q = d: R [a][b][q'][x] = sum_ij Y_ijab T_ij,(c0 + q', x) with T = tau (x = d) or Tmt (x = c)
      for (int pos : {0, 2}) {
        const double* B = (pos == 0 ? Tm : Tmt.data()) + c0 * nv;
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)vv, (int)w, (int)oo, 1.0, Ym, (int)vv, B, (int)vv, 0.0, R.data(), (int)w);
#pragma omp parallel for schedule(static)
        for (std::ptrdiff_t pp = 0; pp < (std::ptrdiff_t)nv; ++pp)  // pos 0: p = a; pos 2: p = b
          for (std::size_t u = 0; u < nv; ++u) {
            const std::size_t a = pos == 0 ? (std::size_t)pp : u, b = pos == 0 ? u : (std::size_t)pp;
            const double* r = R.data() + (a * nv + b) * w;
            for (std::size_t qq = 0; qq < nc; ++qq)
              for (std::size_t y = 0; y < nv; ++y) {
                const std::size_t q = v0 + qq;
                if (pos == 0) at(q, V(a), V(b), V(y)) += r[qq * nv + y];  // (a, c, b, d), y = d
                else at(q, V(b), V(a), V(y)) += r[qq * nv + y];           // (b, d, a, c), y = c
              }
          }
      }
      // q = a and q = b: R [q'][x][c][d] = sum_ij Y_ij,(c0 + q', x) tau_ijcd with Y (x = b) or Ymt (x = a)
      for (int pos : {1, 3}) {
        const double* A = (pos == 1 ? Ym : Ymt.data()) + c0 * nv;
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)w, (int)vv, (int)oo, 1.0, A, (int)vv, Tm, (int)vv, 0.0, R.data(), (int)vv);
#pragma omp parallel for schedule(static)
        for (std::ptrdiff_t pp = 0; pp < (std::ptrdiff_t)nv; ++pp)  // pos 1: p = c; pos 3: p = d
          for (std::size_t qq = 0; qq < nc; ++qq)
            for (std::size_t x = 0; x < nv; ++x)
              for (std::size_t u = 0; u < nv; ++u) {
                const std::size_t q = v0 + qq;
                if (pos == 1) at(q, V(pp), V(x), V(u)) += R[((qq * nv + x) * nv + pp) * nv + u];  // (c, a, b, d): x = b, u = d
                else at(q, V(pp), V(x), V(u)) += R[((qq * nv + x) * nv + u) * nv + pp];           // (d, b, a, c): x = a, u = c
              }
      }
    }
    // W_tp += sum_rs (q t|r s) Gs_pqrs for each q of the chunk
    const double* I = ints.rows_at(q0, nq);
    for (std::size_t qq = 0; qq < nq; ++qq)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)nmo, (int)na, (int)n2, 1.0, I + qq * nmo * n2, (int)n2,
                  Gq.data() + qq * na * n2, (int)n2, 1.0, W.a.data(), (int)na);
  }
  return W;
}

double uhf_relaxed_bytes(std::size_t nmo, const std::size_t* o, const std::size_t* v, bool triples_density,
                         bool fock_blocks) {
  const double N = double(nmo);
  // the stored spin blocks of the eleven integral types (cc_uhf.cpp): every spin pattern that conserves S_z, of an
  // antisymmetric pair (both indices of one type) only the (alpha, beta) order; the largest one (permuted copy in add_w)
  static const char* const kTypes[] = {"oovv", "ooov", "ovvv", "vovv", "vvvv", "ovvo", "oovo", "ovov", "vvvo", "ovoo", "oooo"};
  double stored = 0, largest = 0;
  for (const char* types : kTypes)
    for (int m = 0; m < 16; ++m) {
      const int sp[4] = {(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1};
      if (sp[0] + sp[1] != sp[2] + sp[3]) continue;
      if ((types[0] == types[1] && sp[0] > sp[1]) || (types[2] == types[3] && sp[2] > sp[3])) continue;
      double e = 1;
      for (int k = 0; k < 4; ++k) e *= double(types[k] == 'o' ? o[sp[k]] : v[sp[k]]);
      stored += e, largest = std::max(largest, e);
    }
  const double t2 = double(o[0] * o[0] * v[0] * v[0] + o[1] * o[1] * v[1] * v[1] + o[0] * o[1] * v[0] * v[1]);
  // the reverse pass (blocks, their derivatives, permuted copies, the tape), then W (derivatives, MO integrals, add_w)
  const double d = std::max(3 * stored + kUhfTapeOOVV * t2, stored + 3 * N * N * N * N + largest);
  double b = 8.0 * d + relaxed_chunk_cap();  // add_w's chunk of integrals
  if (triples_density) {
    const std::size_t so = o[0] + o[1], sv = v[0] + v[1];
    const double O = double(so), V = double(sv);
    // + its integral derivatives (dE/d<ei||bc> by spin blocks as the slices) and their largest spin block when cut
    b += ccdetail::uhf_triples_density_bytes(o, v, fock_blocks) +
         8.0 * (double(ccdetail::vovv_slices_size(o[0], so, v[0], sv)) + O * O * V * V + O * O * O * V + largest);
  }
  return b;
}

std::array<Matrix, 2> relaxed_density(const Input& in) {
  const Wavefunction& w = *in.w;
  const MOIntegrals& mo = *in.mo;
  const std::size_t n = w.nmo, nso = in.spin.size(), no = in.no, nfc = static_cast<std::size_t>(in.nfc);
  const std::size_t nocc[2] = {static_cast<std::size_t>(w.nalpha), static_cast<std::size_t>(w.nbeta)};
  auto eps = [&](int s, std::size_t p) { return w.eps[w.unrestricted ? s : 0][p]; };

  // ---- W_tp = sum_qrs <tq||rs> Gs_pqrs; t: the active spin orbitals, then the frozen core (alpha, beta) ----
  // Gs_pqrs = Gamma_pqrs + Gamma_qpsr + Gamma_rspq + Gamma_srqp (the four index positions brought to the first one) and
  // <tq||rs> are built for a few q at a time, never as (2 nmo)^4 arrays: W = sum over the q chunks of G1_q Gs_q^T, with
  // relaxed_slice_bytes for both chunks.
  std::vector<int> gspin = in.spin, gorb = in.orb;
  for (int s = 0; s < 2; ++s)
    for (std::size_t c = 0; c < nfc; ++c) gspin.push_back(s), gorb.push_back(static_cast<int>(c));
  const std::size_t ng = gspin.size(), n2 = nso * nso;
  struct Block {
    std::size_t off[4], dim[4];
    const double* x;
  };
  std::vector<Block> blocks;
  for (const auto& [types, t] : in.gamma2) {
    if (t->d.empty()) continue;
    Block b;
    for (int k = 0; k < 4; ++k) b.off[k] = types[k] == 'o' ? 0 : no, b.dim[k] = types[k] == 'o' ? no : nso - no;
    if (t->d.size() != b.dim[0] * b.dim[1] * b.dim[2] * b.dim[3]) throw std::logic_error("ccrelax: block size mismatch");
    b.x = t->d.data();
    blocks.push_back(b);
  }
  const std::size_t chunk = relaxed_chunk(nso, ng);
  Matrix W(ng, nso);
  for (std::size_t q0 = 0; q0 < (blocks.empty() ? 0 : nso); q0 += chunk) {
    const std::size_t nq = std::min(chunk, nso - q0), ld = nq * n2;  // row length of this chunk: (q, r, s)
    Matrix Gq(nso, ld), G1(ng, ld);
    // an element x of a block at (i, j, k, l) goes to Gs at (i, j, k, l), (j, i, l, k), (k, l, i, j) and (l, k, j, i):
    // `pos` picks one, the block index that lands on q is qk; each parallel loop runs over the rows of Gs it writes
    auto at = [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s) -> double& { return Gq.a[p * ld + ((q - q0) * nso + r) * nso + s]; };
    for (const Block& b : blocks) {
      const std::size_t d0 = b.dim[0], d1 = b.dim[1], d2 = b.dim[2], d3 = b.dim[3];
      const std::size_t *o = b.off;
      auto x = [&](std::size_t i, std::size_t j, std::size_t k, std::size_t l) { return b.x[((i * d1 + j) * d2 + k) * d3 + l]; };
      for (int pos = 0; pos < 4; ++pos) {
        const int qk = pos == 0 ? 1 : pos == 1 ? 0 : pos == 2 ? 3 : 2;
        const std::size_t lo = std::max(q0, o[qk]), hi = std::min(q0 + nq, o[qk] + b.dim[qk]);
        for (std::size_t q = lo; q < hi; ++q) {
          const std::size_t m = q - o[qk];
          if (pos == 0) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)d0; ++i)
              for (std::size_t k = 0; k < d2; ++k)
                for (std::size_t l = 0; l < d3; ++l) at(o[0] + (std::size_t)i, q, o[2] + k, o[3] + l) += x((std::size_t)i, m, k, l);
          } else if (pos == 1) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t j = 0; j < (std::ptrdiff_t)d1; ++j)
              for (std::size_t l = 0; l < d3; ++l)
                for (std::size_t k = 0; k < d2; ++k) at(o[1] + (std::size_t)j, q, o[3] + l, o[2] + k) += x(m, (std::size_t)j, k, l);
          } else if (pos == 2) {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)d2; ++k)
              for (std::size_t i = 0; i < d0; ++i)
                for (std::size_t j = 0; j < d1; ++j) at(o[2] + (std::size_t)k, q, o[0] + i, o[1] + j) += x(i, j, (std::size_t)k, m);
          } else {
#pragma omp parallel for schedule(static)
            for (std::ptrdiff_t l = 0; l < (std::ptrdiff_t)d3; ++l)
              for (std::size_t j = 0; j < d1; ++j)
                for (std::size_t i = 0; i < d0; ++i) at(o[3] + (std::size_t)l, q, o[1] + j, o[0] + i) += x(i, j, m, (std::size_t)l);
          }
        }
      }
    }
    // G1_tqrs = <tq||rs> for the same q
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t tt = 0; tt < (std::ptrdiff_t)ng; ++tt) {
      const std::size_t t = (std::size_t)tt;
      double* row = G1.a.data() + t * ld;
      for (std::size_t q = q0; q < q0 + nq; ++q)
        for (std::size_t r = 0; r < nso; ++r)
          for (std::size_t s = 0; s < nso; ++s) {
            double v = 0;
            if (gspin[t] == in.spin[r] && in.spin[q] == in.spin[s]) v += mo(gspin[t], in.spin[q], gorb[t], in.orb[r], in.orb[q], in.orb[s]);
            if (gspin[t] == in.spin[s] && in.spin[q] == in.spin[r]) v -= mo(gspin[t], in.spin[q], gorb[t], in.orb[s], in.orb[q], in.orb[r]);
            *row++ = v;
          }
    }
    const Matrix Wq = la::gemm(G1, false, Gq, true);  // [t][p]
    for (std::size_t m = 0; m < W.a.size(); ++m) W.a[m] += Wq.a[m];
  }

  // per spin, MO indices: Wm(t, p), gs = gamma + gamma^T
  std::array<Matrix, 2> Wm, B;
  for (int s = 0; s < 2; ++s) Wm[s] = Matrix(n, n), B[s] = Matrix(n, n);
  for (std::size_t t = 0; t < ng; ++t)
    for (std::size_t p = 0; p < nso; ++p)
      if (gspin[t] == in.spin[p]) Wm[gspin[t]](gorb[t], in.orb[p]) = W(t, p);
  if (in.w_add)
    for (int s = 0; s < 2; ++s)
      for (std::size_t m = 0; m < Wm[s].a.size(); ++m) Wm[s].a[m] += (*in.w_add)[s].a[m];
  if (in.w_out) *in.w_out = Wm;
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

double closed_shell_relaxed_bytes(std::size_t nmo, std::size_t o, std::size_t v, bool triples_density, bool spill_never) {
  const double O = double(o), V = double(v);
  double d = 5 * O * V * V * V + kClosedShellOOVV * O * O * V * V + 4 * O * O * O * V + 2 * O * O * O * O;
  // (T): its derivatives held from the triples through the reverse pass besides the blocks above: (ia|bc) (it becomes
  // the derivative block after the pass, but during the pass it is held beside the tape's (ia|bc) derivatives: benzene
  // def2-SVP at memory_mb = the estimate without it peaked 0.48 GB above it, review of AA4), (ia|jb), (ia|jk), the
  // (ia|jk) copy they are turned from, Fock blocks
  if (triples_density) d += O * V * V * V + kClosedShellTriplesOOVV * O * O * V * V + 2 * O * O * O * V + O * V + O * O + V * V;
  // spill = Never: the blocks that would go to disk stay in memory through the pass: (ia|bc) packed, with the slices its
  // passes unpack, and the unique (ac|bd) (the all-MO route, which keeps (ia|bc) twice whole, is only taken where far
  // more than that fits)
  if (spill_never) d += (ccdetail::ccsd_ovvv_bytes(o, v) + ccdetail::ccsd_vvvv_bytes(v)) / 8;
  return 8.0 * d + closed_shell_w_chunk_bytes(nmo, o + v);
}

std::array<Matrix, 2> closed_shell_relaxed_density(SCF& scf, const Wavefunction& w, std::size_t nfc, const Pieces& pc, bool canonical) {
  if (w.unrestricted) throw std::logic_error("ccrelax: closed_shell_relaxed_density needs a restricted reference");
  Timer tm("cc_relaxed_zvector");
  const std::size_t n = w.nmo, nocc = static_cast<std::size_t>(w.nalpha), nvir = n - nocc;
  const Vec& e = w.eps[0];
  const Matrix& C = w.C[0];
  const Matrix& W = pc.W;  // [t][p], spin-summed
  // B (spin-summed): gs = gamma + gamma^T = 2 gamma in the occupied-occupied and virtual-virtual blocks (frozen core
  // rows of gamma are zero), the frozen core-active occupied rotations fixed by f_ci = 0 (W_ic = 0: c is not active)
  Matrix B(n, n);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q)
      if ((p < nocc) == (q < nocc)) B(p, q) = 2 * pc.gamma(p, q);
  for (std::size_t c = 0; c < nfc; ++c)
    for (std::size_t i = nfc; i < nocc; ++i) B(c, i) = B(i, c) = -W(c, i) / (e[c] - e[i]);
  // the canonical (T) formula (relaxed CCSD(T) with triples_semicanonical = false): also the active occupied-occupied
  // and virtual-virtual rotations fixed directly, as relaxed_density does per spin (B and W are twice the alpha ones
  // here, so the same quotient and twice its stationarity threshold)
  if (canonical) {
    auto pairs = [&](std::size_t lo, std::size_t hi) {
      for (std::size_t p = lo; p < hi; ++p)
        for (std::size_t q = lo; q < p; ++q) {
          const double de = e[p] - e[q], a = W(p, q) - W(q, p);
          if (std::abs(de) < kDegenerate) {
            if (std::abs(de * B(p, q) + a) > 2 * kStationary)
              throw std::runtime_error("cc: relaxed CCSD(T) density: orbitals " + std::to_string(q) + " and " + std::to_string(p) +
                                       " are degenerate and the (T) energy is not stationary for their rotation");
            continue;
          }
          B(p, q) = B(q, p) = -a / de;
        }
    };
    pairs(nfc, nocc);
    pairs(nocc, n);
  }

  // G[X]_ai = sum_rt (4 (ai|rt) - (ar|it) - (at|ir)) X_rt / 2 for symmetric X, i.e. C^T (2 J - K)[C X C^T] C: the spin
  // sum of R^alpha[X / 2, X / 2] (cc_relaxed.cpp l.9) times 2. As mp2.cpp: one exact builder for the SCF's options, X
  // scaled to max |X| = 1 for the build (the builders screen against an absolute threshold) and the result scaled back.
  const std::unique_ptr<JKBuilder> jk = make_jk(scf.basis(), nullptr, scf.options());
  auto G = [&](const Matrix& X) {
    double xmax = 0;
    for (double x : X.a) xmax = std::max(xmax, std::abs(x));
    if (xmax == 0) return Matrix(n, n);
    Matrix Xs = X;
    for (double& x : Xs.a) x /= xmax;
    std::vector<Matrix> D{la::gemm(la::gemm(C, false, Xs, false), false, C, true)}, J, K;
    jk->build(D, &J, &K);
    Matrix F = J[0];
    for (std::size_t m = 0; m < F.a.size(); ++m) F.a[m] = 2 * J[0].a[m] - K[0].a[m];
    Matrix out = la::gemm(la::gemm(C, true, F, false), false, C, false);
    for (double& x : out.a) x *= xmax;
    return out;
  };

  // ---- Z-vector: unknowns T_ai (i: every occupied orbital, frozen core included), A T = rhs ----
  const std::size_t N = nvir * nocc;
  auto at = [&](std::size_t a, std::size_t i) { return a * nocc + i; };
  Vec rhs(N), diag(N);
  {
    const Matrix GB = G(B);
    for (std::size_t a = 0; a < nvir; ++a)
      for (std::size_t i = 0; i < nocc; ++i) {
        const std::size_t pa = nocc + a;
        rhs[at(a, i)] = -(GB(pa, i) + W(pa, i) - W(i, pa));
        diag[at(a, i)] = e[pa] - e[i];
      }
  }
  auto apply_A = [&](const Vec& k) {
    Matrix X(n, n);
    for (std::size_t a = 0; a < nvir; ++a)
      for (std::size_t i = 0; i < nocc; ++i) X(nocc + a, i) = X(i, nocc + a) = k[at(a, i)];
    const Matrix GX = G(X);
    Vec y(N);
    for (std::size_t a = 0; a < nvir; ++a)
      for (std::size_t i = 0; i < nocc; ++i) y[at(a, i)] = diag[at(a, i)] * k[at(a, i)] + GX(nocc + a, i);
    return y;
  };
  auto dot = [&](const Vec& x, const Vec& y) {
    double d = 0;
    for (std::size_t m = 0; m < N; ++m) d += x[m] * y[m];
    return d;
  };
  // preconditioned conjugate gradients (A is symmetric positive definite for a stable RHF solution), the threshold of
  // relaxed_density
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

  // alpha = beta = half the spin-summed MO density 2 [occupied] + (B + T) / 2
  Matrix M(n, n);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q) M(p, q) = 0.25 * B(p, q) + (p == q && p < nocc ? 1.0 : 0.0);
  for (std::size_t a = 0; a < nvir; ++a)
    for (std::size_t i = 0; i < nocc; ++i) {
      M(nocc + a, i) += 0.25 * z[at(a, i)];
      M(i, nocc + a) += 0.25 * z[at(a, i)];
    }
  const Matrix D = la::gemm(la::gemm(C, false, M, false), false, C, true);
  return {D, D};
}

}  // namespace dusk::ccrelax
