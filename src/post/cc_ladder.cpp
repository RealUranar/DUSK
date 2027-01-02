#include "post/cc_ladder.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <utility>

#include "core/blas.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"

namespace dusk::ladder {

using Vec = std::vector<double>;

UniqueVvvv::UniqueVvvv(std::size_t nv) : v(nv), off(nv + 1, 0) {
  for (std::size_t q = 0; q < v; ++q) off[q + 1] = off[q] + (q + 1) * tri(q + 1);
  d.assign(off[v], 0.0);
}
double UniqueVvvv::bytes(std::size_t nv) {
  const double n = static_cast<double>(nv), t = n * (n + 1) / 2;
  return 4 * (t * t + t * (2 * n + 1) / 3);
}
std::vector<HalfTarget> UniqueVvvv::targets(const Matrix& C) {
  std::vector<HalfTarget> t;
  for (std::size_t q = 0; q < v; ++q) t.push_back({q + 1, {{&C, q + 1, d.data() + off[q]}}});
  return t;
}
std::vector<HalfTarget> PairVvvv::targets(const Matrix& Ca) {
  std::vector<HalfTarget> t;
  for (std::size_t q = 0; q < va; ++q) t.push_back({vb, {{&Ca, q + 1, d.data() + tri(q) * tri(vb)}}});
  return t;
}

void half_packed(const MOSource& source, const Matrix& C2, const Matrix& C3, const std::vector<HalfTarget>& target, double stage_bytes) {
  const std::size_t nq = C2.cols, nr = C3.cols;
  if (target.size() != nq) throw std::logic_error("half_packed: one target per column");
  if (nq == 0 || nr == 0) return;
  std::vector<std::size_t> off(nq + 1, 0);  // of the pairs of q in a staged row
  for (std::size_t q = 0; q < nq; ++q) off[q + 1] = off[q] + tri(target[q].top);
  const std::size_t len = off[nq];
  stage_bytes -= source.half_bytes(C2, C3);
  const std::size_t cap = std::clamp<std::size_t>(static_cast<std::size_t>(std::max(stage_bytes, 0.0) / (8.0 * double(len))), 8, 64);
  Vec stage(std::min(cap, C2.rows) * len);
  std::vector<std::pair<std::size_t, std::size_t>> tasks;  // (q, entry of to), the largest first
  for (std::size_t q = 0; q < nq; ++q)
    for (std::size_t k = 0; k < target[q].to.size(); ++k) tasks.emplace_back(q, k);
  auto cost = [&](const std::pair<std::size_t, std::size_t>& t) { return tri(target[t.first].top) * target[t.first].to[t.second].n; };
  std::stable_sort(tasks.begin(), tasks.end(), [&](const auto& x, const auto& y) { return cost(x) > cost(y); });
  std::size_t first = 0, held = 0;  // the staged rows: mu = first .. first + held - 1
  auto flush = [&] {
    OmpExceptions ex;
    blas::ThreadScope serial_blas(1);  // BLAS sequential in our region
#pragma omp parallel
    {
      const int saved = blas::set_num_threads_local(1);
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)tasks.size(); ++k) ex.run([&] {
        const std::size_t q = tasks[k].first;
        const HalfTarget::To& to = target[q].to[tasks[k].second];
        const int n = (int)tri(target[q].top);
        if (to.n == 0 || n == 0) return;
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)to.n, n, (int)held, 1.0, to.C->a.data() + first * to.C->cols,
                    (int)to.C->cols, stage.data() + off[q], (int)len, 1.0, to.dst, n);
      });
      blas::set_num_threads_local(saved);
    }
    ex.rethrow();
    first += held, held = 0;
  };
  source.half(C2, C3, [&](std::size_t, std::size_t n, const double* X) {
    for (std::size_t r = 0; r < n; ++r) {
      const double* x = X + r * nq * nr * nr;
      double* row = stage.data() + held * len;
#pragma omp parallel for schedule(dynamic, 4)
      for (std::ptrdiff_t q = 0; q < (std::ptrdiff_t)nq; ++q) {
        const double* g = x + (std::size_t)q * nr * nr;
        double* t = row + off[q];
        for (std::size_t s = 0; s < target[q].top; ++s, t += s) std::copy_n(g + s * nr, s + 1, t);
      }
      if (++held == cap) flush();
    }
  });
  if (held) flush();
}

std::size_t& block_pairs() {
  static std::size_t n = 4096;
  return n;
}

namespace {

// X [i][j][c][d] -> sum_cd (ac|bd) X_ijcd with the parts of (ac|bd) symmetric and antisymmetric in (c, d), which are the
// same in (a, b):
//   S[a<=b][c<=d] = ((ac|bd) + (ad|bc)) / 2 (c < d), (ac|bc) (c = d);   A[a<b][c<d] = ((ac|bd) - (ad|bc)) / 2,
//   out_ab = sum_{c<=d} S x+_cd + sum_{c<d} A x-_cd, x+_cd = x_cd + x_dc (x_cc for c = d), x-_cd = x_cd - x_dc,
// so that out_ba = (S part) - (A part): half the flops of the one dgemm with the whole block. S and A are symmetric
// matrices too: only their blocks [B][D >= B] over batches of a (and c) are made, each used for both of its places.
// They come from the unique integrals in memory (made again for every application, or once and kept instead of them), from
// scratch files, or from the rows of (ac|bd).
struct PackedVvvv {
  std::size_t v, np, nm;
  std::vector<std::pair<std::size_t, std::size_t>> p, m;  // the pairs c <= d and c < d
  std::vector<std::size_t> at;                            // the batches of a: at[B] .. at[B + 1]
  Vec S, A;                                               // the current block
  std::vector<std::array<Vec, 2>> kept;                   // or all of them, B by B
  std::shared_ptr<const UniqueVvvv> u;
  bool antisym = false;            // the antisymmetric part only
  std::vector<std::uint32_t> pi;   // with u: the pair of (a, c), tri(max) + min
  std::vector<std::size_t> row;    // with u: where the row of a pair starts in u->d
  std::shared_ptr<ScratchFile> f;  // the blocks on disk, S then A, B by B
  std::shared_ptr<MOBlock> rows;   // or made again from the rows of (ac|bd)

  explicit PackedVvvv(std::size_t nv) : v(nv) {
    for (std::size_t c = 0; c < v; ++c)
      for (std::size_t d = c; d < v; ++d) {
        p.emplace_back(c, d);
        if (d > c) m.emplace_back(c, d);
      }
    np = p.size(), nm = m.size();
  }
  // the first pair (a, b) of a in p and in m
  std::size_t p0(std::size_t a) const { return a * v - a * (a - 1) / 2; }
  std::size_t m0(std::size_t a) const { return p0(a) - a; }
  std::size_t batches() const { return at.size() - 1; }
  std::size_t pn(std::size_t B) const { return p0(at[B + 1]) - p0(at[B]); }
  std::size_t mn(std::size_t B) const { return m0(at[B + 1]) - m0(at[B]); }

  void cut(std::size_t target) {  // batches of a of at most `target` pairs (one a at least)
    at = {0};
    for (std::size_t a = 1; a <= v; ++a)
      if (a == v || p0(a + 1) - p0(at.back()) > target) at.push_back(a);
  }
  // the block [B][D] from get(a0, na, b0, nb, c, x, y): for the a and b of a tile (kTile each) x[a - a0][b - b0][d - c] =
  // (ac|bd) and y the same of (ad|bc) for d = c .. v-1 (rows of x and y: v)
  static constexpr std::size_t kTile = 8;
  template <class Get>
  void make(std::size_t B, std::size_t D, Get&& get) {
    const std::size_t ps = p0(at[B]), ms = m0(at[B]), pd = p0(at[D]), md = m0(at[D]), pc = pn(D), mc = mn(D);
    S.resize(antisym ? 0 : pn(B) * pc), A.resize(mn(B) * mc);
    std::vector<std::pair<std::size_t, std::size_t>> tiles;
    for (std::size_t a = at[B]; a < at[B + 1]; a += kTile)
      for (std::size_t b = a; b < v; b += kTile) tiles.emplace_back(a, b);
    OmpExceptions ex;
#pragma omp parallel
    {
      Vec x, y;
      ex.run([&] { x.resize(kTile * kTile * v), y.resize(kTile * kTile * v); });
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)tiles.size(); ++k) ex.run([&] {
        omp_fault_point(12);
        const auto [a0, b0] = tiles[k];
        const std::size_t na = std::min(kTile, at[B + 1] - a0), nb = std::min(kTile, v - b0);
        for (std::size_t c = at[D]; c < at[D + 1]; ++c) {
          get(a0, na, b0, nb, c, x.data(), y.data());
          const std::size_t n = v - c;
          for (std::size_t a = a0; a < a0 + na; ++a)
            for (std::size_t b = std::max(a, b0); b < b0 + nb; ++b) {
              const double *xr = x.data() + ((a - a0) * kTile + b - b0) * v, *yr = y.data() + ((a - a0) * kTile + b - b0) * v;
              if (!antisym) {
                double* s = S.data() + (p0(a) + b - a - ps) * pc + (p0(c) - pd);
                s[0] = xr[0];
                for (std::size_t d = 1; d < n; ++d) s[d] = 0.5 * (xr[d] + yr[d]);
              }
              if (a == b) continue;
              double* t = A.data() + (m0(a) + b - a - 1 - ms) * mc + (m0(c) - md);
              for (std::size_t d = 1; d < n; ++d) t[d - 1] = 0.5 * (xr[d] - yr[d]);
            }
        }
      });
    }
    ex.rethrow();
  }
  // Tiles of a and b since the integrals of neighbouring a (x) or b (y) share cache lines: element by element along d
  // every read was a cache miss (benzene def2-TZVP: 13 s of 131 s)
  void unpack(std::size_t B, std::size_t D) {
    const double* g = u->d.data();
    make(B, D, [&](std::size_t a0, std::size_t na, std::size_t b0, std::size_t nb, std::size_t c, double* x, double* y) {
      std::size_t ac[kTile], bc[kTile];
      for (std::size_t a = 0; a < na; ++a) ac[a] = pi[(a0 + a) * v + c];
      for (std::size_t b = 0; b < nb; ++b) bc[b] = pi[(b0 + b) * v + c];
      auto el = [&](std::size_t P, std::size_t Q) { return P >= Q ? g[row[P] + Q] : g[row[Q] + P]; };
      for (std::size_t d = c; d < v; ++d) {
        for (std::size_t b = 0; b < nb; ++b) {
          const std::size_t bd = pi[(b0 + b) * v + d];
          for (std::size_t a = 0; a < na; ++a) x[(a * kTile + b) * v + d - c] = el(bd, ac[a]);
        }
        for (std::size_t a = 0; a < na; ++a) {
          const std::size_t ad = pi[(a0 + a) * v + d];
          for (std::size_t b = 0; b < nb; ++b) y[(a * kTile + b) * v + d - c] = el(ad, bc[b]);
        }
      }
    });
  }
  // from g = (ac|bd) [a - at[B]][c][b][d]
  void from_rows(const double* g, std::size_t B, std::size_t D) {
    make(B, D, [&, first = at[B]](std::size_t a0, std::size_t na, std::size_t b0, std::size_t nb, std::size_t c, double* x, double* y) {
      for (std::size_t a = 0; a < na; ++a) {
        const double* ga = g + (a0 + a - first) * v * v * v;
        for (std::size_t b = 0; b < nb; ++b) {
          std::copy_n(ga + (c * v + b0 + b) * v + c, v - c, x + (a * kTile + b) * v);
          for (std::size_t d = c; d < v; ++d) y[(a * kTile + b) * v + d - c] = ga[(d * v + b0 + b) * v + c];
        }
      }
    });
  }
  const double* load_rows(std::size_t B) { return rows->rows_at(at[B], at[B + 1] - at[B]); }
};

Map apply_packed(std::shared_ptr<PackedVvvv> P) {
  return [P](const Tensor& x) {
    Timer tm("cc_vvvv");
    const std::size_t v = P->v, np = P->np, nm = P->nm, vv = v * v, oo = vv ? x.d.size() / vv : 0;
    const std::size_t ns = P->antisym ? 0 : np;  // the symmetric part's pairs
    std::vector<double> xp = tn::take(oo * ns, false), xm = tn::take(oo * nm, false);
    OmpExceptions ex1;
#pragma omp parallel for schedule(static) if (oo * vv >= 262144)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)oo; ++ij) ex1.run([&] {
      omp_fault_point(13);
      const double* r = x.d.data() + ij * vv;
      for (std::size_t q = 0; q < ns; ++q) {
        const auto [c, d] = P->p[q];
        xp[ij * np + q] = c == d ? r[c * v + c] : r[c * v + d] + r[d * v + c];
      }
      for (std::size_t q = 0; q < nm; ++q) {
        const auto [c, d] = P->m[q];
        xm[ij * nm + q] = r[c * v + d] - r[d * v + c];
      }
    });
    ex1.rethrow();
    std::vector<double> yp = tn::take(oo * ns), ym = tn::take(oo * nm);
    // y[B] += x[D] M^T and, for D > B, y[D] += x[B] M for the block M = [B][D], nb x nd pairs from b0 and d0 on
    auto both = [oo](const Vec& M, std::size_t b0, std::size_t nb, std::size_t d0, std::size_t nd, const std::vector<double>& in,
                     std::vector<double>& out, std::size_t n) {
      if (nb == 0 || nd == 0 || M.empty()) return;  // (empty: S of the antisymmetric map)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)nb, (int)nd, 1.0, in.data() + d0, (int)n, M.data(), (int)nd,
                  1.0, out.data() + b0, (int)n);
      if (d0 != b0)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)oo, (int)nd, (int)nb, 1.0, in.data() + b0, (int)n, M.data(),
                    (int)nd, 1.0, out.data() + d0, (int)n);
    };
    std::size_t at = 0, k = 0;  // in the file, in kept
    for (std::size_t B = 0; oo > 0 && B < P->batches(); ++B) {
      const double* g = P->rows ? P->load_rows(B) : nullptr;
      for (std::size_t D = B; D < P->batches(); ++D) {
        if (!P->kept.empty()) {
          both(P->kept[k][0], P->p0(P->at[B]), P->pn(B), P->p0(P->at[D]), P->pn(D), xp, yp, np);
          both(P->kept[k++][1], P->m0(P->at[B]), P->mn(B), P->m0(P->at[D]), P->mn(D), xm, ym, nm);
          continue;
        }
        if (P->u) {
          Timer tu("cc_vvvv_unpack");
          P->unpack(B, D);
        } else if (g) {
          P->from_rows(g, B, D);
        } else {
          P->S.resize(P->pn(B) * P->pn(D)), P->A.resize(P->mn(B) * P->mn(D));
          P->f->read(at, P->S.data(), P->S.size()), at += P->S.size();
          if (!P->A.empty()) P->f->read(at, P->A.data(), P->A.size()), at += P->A.size();
        }
        if (!P->antisym) both(P->S, P->p0(P->at[B]), P->pn(B), P->p0(P->at[D]), P->pn(D), xp, yp, np);
        both(P->A, P->m0(P->at[B]), P->mn(B), P->m0(P->at[D]), P->mn(D), xm, ym, nm);
      }
    }
    if (!P->u) P->S = Vec(), P->A = Vec();
    Tensor out{x.dim, tn::take(x.d.size(), false)};
    OmpExceptions ex2;
#pragma omp parallel for schedule(static) if (oo * vv >= 262144)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)oo; ++ij) ex2.run([&] {
      omp_fault_point(13);
      double* r = out.d.data() + ij * vv;
      if (!ns) std::fill_n(r, vv, 0.0);
      for (std::size_t q = 0; q < ns; ++q) {
        const auto [a, b] = P->p[q];
        r[a * v + b] = r[b * v + a] = yp[ij * np + q];
      }
      for (std::size_t q = 0; q < nm; ++q) {
        const auto [a, b] = P->m[q];
        r[a * v + b] += ym[ij * nm + q];
        r[b * v + a] -= ym[ij * nm + q];
      }
    });
    ex2.rethrow();
    tn::give(std::move(xp)), tn::give(std::move(xm)), tn::give(std::move(yp)), tn::give(std::move(ym));
    return out;
  };
}

// Pairs per batch: an eighth of them (256 to 4096) for kept blocks, since the blocks on the diagonal are held whole; else a
// quarter (1024 to 4096), small beside the integrals and large enough for dgemm.
std::size_t batch_pairs(std::size_t np, bool keep) {
  return std::min(block_pairs(), keep ? std::max<std::size_t>(np / 8, 256) : std::max<std::size_t>(np / 4, 1024));
}

// The map from the unique integrals in memory; keep: all blocks made now, and u let go.
Map from_unique(std::shared_ptr<const UniqueVvvv> u, bool antisym, bool keep) {
  const std::size_t v = u->v;
  auto P = std::make_shared<PackedVvvv>(v);
  P->antisym = antisym;
  P->cut(batch_pairs(P->np, keep));
  P->pi.resize(v * v), P->row.resize(P->np);
  for (std::size_t q = 0; q < v; ++q)
    for (std::size_t r = 0; r <= q; ++r) {
      P->pi[q * v + r] = P->pi[r * v + q] = static_cast<std::uint32_t>(tri(q) + r);
      P->row[tri(q) + r] = u->off[q] + r * tri(q + 1);
    }
  P->u = std::move(u);
  if (keep) {
    Timer tu("cc_vvvv_unpack");
    for (std::size_t B = 0; B < P->batches(); ++B)
      for (std::size_t D = B; D < P->batches(); ++D) {
        P->unpack(B, D);
        P->kept.push_back({std::move(P->S), std::move(P->A)});
        P->S = Vec(), P->A = Vec();
      }
    P->u = nullptr, P->pi = {}, P->row = {};
  }
  return apply_packed(std::move(P));
}

}  // namespace

double kept_bytes(std::size_t nv, bool antisym) {
  PackedVvvv P(nv);
  P.cut(batch_pairs(P.np, true));
  double n = 0;
  for (std::size_t B = 0; B < P.batches(); ++B)
    for (std::size_t D = B; D < P.batches(); ++D) n += (antisym ? 0.0 : double(P.pn(B)) * double(P.pn(D))) + double(P.mn(B)) * double(P.mn(D));
  return 8 * n;
}
Map unique_map(std::shared_ptr<const UniqueVvvv> u, bool keep) { return from_unique(std::move(u), false, keep); }
Map antisymmetric_map(std::shared_ptr<const UniqueVvvv> u, bool keep) { return from_unique(std::move(u), true, keep); }

Map rows_map(std::shared_ptr<MOBlock> B, std::size_t nv, double budget_bytes, const std::string& scratch_dir) {
  auto P = std::make_shared<PackedVvvv>(nv);
  const std::size_t na = B->batch(budget_bytes);
  for (std::size_t a = 0; a < nv; a += na) P->at.push_back(a);
  P->at.push_back(nv);
  P->rows = std::move(B);
  try {
    std::size_t n = 0;
    for (std::size_t b = 0; b < P->batches(); ++b)
      for (std::size_t d = b; d < P->batches(); ++d) n += P->pn(b) * P->pn(d) + P->mn(b) * P->mn(d);
    require_free_space(scratch_dir, n * sizeof(double));
    auto f = std::make_shared<ScratchFile>(scratch_dir, n * sizeof(double));
    for (std::size_t b = 0; b < P->batches(); ++b) {
      const double* g = P->load_rows(b);
      for (std::size_t d = b; d < P->batches(); ++d) {
        P->from_rows(g, b, d);
        f->append(P->S.data(), P->S.size());
        if (!P->A.empty()) f->append(P->A.data(), P->A.size());
      }
    }
    P->f = std::move(f), P->rows = nullptr;
  } catch (const std::runtime_error&) {
  }
  P->S = Vec(), P->A = Vec();
  return apply_packed(std::move(P));
}

// W[(a, B)][(c, D)] = (ac|BD) is symmetric: its blocks over batches of a and of c from the same batch on, unpacked from
// the pairs, each used for both of its places.
Map pair_map(std::shared_ptr<const PairVvvv> u) {
  return [u](const Tensor& x) {
    Timer tm("cc_vvvv");
    const std::size_t va = u->va, vb = u->vb, n = va * vb, oo = n ? x.d.size() / n : 0, np = tri(vb);
    Tensor out{x.dim, tn::take(x.d.size())};
    if (oo == 0) return out;
    const std::size_t target = std::min(block_pairs(), std::max<std::size_t>(n / 4, 1024));
    const std::size_t na = std::clamp<std::size_t>(target / vb, 1, va);
    Vec W;
    for (std::size_t a0 = 0; a0 < va; a0 += na)
      for (std::size_t c0 = a0; c0 < va; c0 += na) {
        const std::size_t ma = std::min(na, va - a0), mc = std::min(na, va - c0);
        W.resize(ma * vb * mc * vb);
#pragma omp parallel for collapse(2) schedule(static)
        for (std::size_t a = 0; a < ma; ++a)
          for (std::size_t c = 0; c < mc; ++c) {
            const std::size_t lo = std::min(a0 + a, c0 + c), hi = std::max(a0 + a, c0 + c);
            unpack_pairs(u->d.data() + (tri(hi) + lo) * np, vb, W.data() + a * vb * mc * vb + c * vb, mc * vb);
          }
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)oo, (int)(ma * vb), (int)(mc * vb), 1.0, x.d.data() + c0 * vb, (int)n,
                    W.data(), (int)(mc * vb), 1.0, out.d.data() + a0 * vb, (int)n);
        if (c0 != a0)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)oo, (int)(mc * vb), (int)(ma * vb), 1.0, x.d.data() + a0 * vb,
                      (int)n, W.data(), (int)(mc * vb), 1.0, out.d.data() + c0 * vb, (int)n);
      }
    return out;
  };
}

}  // namespace dusk::ladder
