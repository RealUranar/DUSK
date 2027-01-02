// Internal: (ac|bd) of the particle-particle ladder in memory with every value once (8-fold symmetry; alpha-beta 4-fold),
// made from one half transform without the whole tensor, and the ladder sum_cd (ac|bd) x_ijcd from it in blocks. Used by
// cc_rhf.cpp and cc_uhf.cpp.
#pragma once

#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk::ladder {

using tn::Tensor;
using Map = std::function<Tensor(const Tensor&)>;

constexpr std::size_t tri(std::size_t n) { return n * (n + 1) / 2; }

/// The symmetric n x n matrix x (row length ld) from its pairs r <= s in the order tri(s) + r.
inline void unpack_pairs(const double* t, std::size_t n, double* x, std::size_t ld) {
  for (std::size_t s = 0; s < n; ++s)
    for (std::size_t r = 0; r <= s; ++r) x[s * ld + r] = x[r * ld + s] = *t++;
}

/// What half_packed does with one column q of its C2: of (mu q|r s) the pairs r <= s < top, and for each entry of `to`
/// the first `n` columns p of C contracted, dst[p][pair] += sum_mu C[mu][p] (mu q|r s).
struct HalfTarget {
  struct To {
    const Matrix* C;
    std::size_t n;
    double* dst;
  };
  std::size_t top;
  std::vector<To> to;
};
/// One half transform (MOSource::half with C2 and C3), target[q] for each column q of C2. Up to 64 functions mu are staged
/// (within stage_bytes less MOSource::half_bytes, at least 8), then contracted; besides the targets nothing as large as
/// they is held.
void half_packed(const MOSource& source, const Matrix& C2, const Matrix& C3, const std::vector<HalfTarget>& target, double stage_bytes);

/// (ac|bd) over v virtual orbitals of one spin, every value once (v^4/8 doubles and a little more): for each q the rows
/// (p q|r s) of p <= q over the pairs r <= s <= q in the order tri(s) + r, tri(q + 1) of them.
struct UniqueVvvv {
  std::size_t v;
  std::vector<std::size_t> off;  // of q
  std::vector<double> d;
  explicit UniqueVvvv(std::size_t nv);
  static double bytes(std::size_t nv);
  /// the targets of half_packed for the columns q of C
  std::vector<HalfTarget> targets(const Matrix& C);
  /// from (p q|r s) in memory: at(p, q) points to its [r][s], rows of length ld
  template <class At>
  void fill(At&& at, std::size_t ld) {
#pragma omp parallel for schedule(dynamic, 1)
    for (std::ptrdiff_t q = 0; q < (std::ptrdiff_t)v; ++q)
      for (std::size_t p = 0; p <= (std::size_t)q; ++p) {
        const double* pq = at(p, (std::size_t)q);
        double* out = d.data() + off[q] + p * tri(q + 1);
        for (std::size_t s = 0; s <= (std::size_t)q; ++s)
          for (std::size_t r = 0; r <= s; ++r) *out++ = pq[s * ld + r];
      }
  }
};

/// (ac|BD) of two spins: [a <= c][B <= D], the pairs in the order tri(c) + a.
struct PairVvvv {
  std::size_t va, vb;
  std::vector<double> d;
  PairVvvv(std::size_t nva, std::size_t nvb) : va(nva), vb(nvb), d(tri(nva) * tri(nvb), 0.0) {}
  static double bytes(std::size_t nva, std::size_t nvb) { return 8.0 * double(tri(nva)) * double(tri(nvb)); }
  std::vector<HalfTarget> targets(const Matrix& Ca);
  template <class At>
  void fill(At&& at, std::size_t ld) {
#pragma omp parallel for schedule(dynamic, 1)
    for (std::ptrdiff_t q = 0; q < (std::ptrdiff_t)va; ++q)
      for (std::size_t p = 0; p <= (std::size_t)q; ++p) {
        const double* pq = at(p, (std::size_t)q);
        double* out = d.data() + (tri((std::size_t)q) + p) * tri(vb);
        for (std::size_t s = 0; s < vb; ++s)
          for (std::size_t r = 0; r <= s; ++r) *out++ = pq[s * ld + r];
      }
  }
};

/// X [i][j][c][d] -> sum_cd (ac|bd) X_ijcd (its own adjoint). It unpacks u block by block for every application; with
/// `keep` it makes the blocks of its two parts once (kept_bytes, about v^4/4 doubles) and lets go of u: faster where the
/// unpacking is not small beside the dgemm.
Map unique_map(std::shared_ptr<const UniqueVvvv> u, bool keep = false);
/// bytes unique_map (antisymmetric_map) holds with `keep`
double kept_bytes(std::size_t nv, bool antisym = false);
/// X [i][j][c][d] -> 1/2 sum_cd ((ac|bd) - (ad|bc)) X_ijcd, the same-spin ladder 1/2 sum_cd <ab||cd> X_ijcd.
Map antisymmetric_map(std::shared_ptr<const UniqueVvvv> u, bool keep = false);
/// X [i][J][c][D] -> sum_cD (ac|BD) X_iJcD.
Map pair_map(std::shared_ptr<const PairVvvv> u);
/// unique_map's map from the rows of B = (ac|bd) [a][c][b][d] on disk, in batches of a within budget_bytes. The blocks of
/// its two parts go to a scratch file of their own once (v^4/4 doubles, read back per application); no room for it: made
/// from B's rows on every application.
Map rows_map(std::shared_ptr<MOBlock> B, std::size_t nv, double budget_bytes, const std::string& scratch_dir);

/// The most pairs (a <= b) of one block of the maps from memory (4096; tests set it lower for several blocks).
std::size_t& block_pairs();

}  // namespace dusk::ladder
