#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>

#include <gtoint/engine.hpp>

#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace molscf {
namespace {

constexpr char kMagic[8] = {'M', 'S', 'C', 'F', 'E', 'R', 'I', '1'};
struct FileHeader {
  char magic[8];
  std::uint64_t nbf, npair, fingerprint;
  double threshold;
};

int nthreads(const Options& o) { return o.threads > 0 ? o.threads : omp_get_max_threads(); }
std::size_t packed(std::size_t i, std::size_t j) { return i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i; }
std::size_t tri_bytes(std::size_t np) { return np * (np + 1) / 2 * sizeof(double); }

// FNV-1a over everything that defines the functions, so a file of the same size but another geometry or basis is stale
std::uint64_t fingerprint(const gtoint::Basis& b) {
  std::uint64_t h = 1469598103934665603ull;
  auto mix = [&h](const void* p, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) h = (h ^ static_cast<const unsigned char*>(p)[i]) * 1099511628211ull;
  };
  const int ang = static_cast<int>(b.angular());
  mix(&ang, sizeof ang);
  for (const auto& s : b.input_shells()) {
    mix(&s.l, sizeof s.l);
    mix(&s.ncontr, sizeof s.ncontr);
    mix(s.center.data(), 3 * sizeof(double));
    mix(s.exponents.data(), s.exponents.size() * sizeof(double));
    mix(s.coefficients.data(), s.coefficients.size() * sizeof(double));
  }
  return h;
}

void check_memory(std::size_t np, const Options& opt) {
  const std::size_t need = tri_bytes(np);
  if (static_cast<double>(need) > opt.memory_mb * 1048576.0)
    throw std::runtime_error("StoredJK needs " + std::to_string(need / 1048576 + 1) + " MB for " + std::to_string(np) +
                             " basis-function pairs, Options::memory_mb is " + std::to_string(opt.memory_mb));
}

std::vector<double> symmetrised(const Matrix& D) {
  const std::size_t n = D.rows;
  std::vector<double> s(n * n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) s[i * n + j] = 0.5 * (D(i, j) + D(j, i));
  return s;
}

}  // namespace

std::size_t stored_jk_bytes(std::size_t nbf) { return tri_bytes(nbf * (nbf + 1) / 2); }

JKMethod resolve_jk_method(std::size_t nbf, bool has_aux, const Options& opt) {
  if (opt.jk != JKMethod::Auto) return opt.jk;
  if (has_aux) return JKMethod::RI;
  return static_cast<double>(stored_jk_bytes(nbf)) <= opt.memory_mb * 1048576.0 ? JKMethod::Stored : JKMethod::Direct;
}

StoredJK::StoredJK(const gtoint::Basis& basis, const Options& opt) : basis_(basis), threshold_(opt.integral_threshold), threads_(nthreads(opt)) {
  Timer tm("stored_eri_setup");
  const std::size_t n = basis.nbf(), ns = basis.nshell(), npk = n * (n + 1) / 2;
  const int nt = threads_;
  std::vector<std::pair<std::uint32_t, std::uint32_t>> sp;
  for (std::uint32_t a = 0; a < ns; ++a)
    for (std::uint32_t b = 0; b <= a; ++b) sp.push_back({a, b});

  // Schwarz factors sqrt((mu nu|mu nu)) of every pair
  std::vector<double> Q(npk, 0.0);
#pragma omp parallel num_threads(nt)
  {
    gtoint::Engine eng(basis.angular());
#pragma omp for schedule(dynamic, 8)
    for (std::int64_t s = 0; s < static_cast<std::int64_t>(sp.size()); ++s) {
      const auto A = basis.shell(sp[s].first), B = basis.shell(sp[s].second);
      const auto blk = eng.coulomb(A, B, A, B);
      for (int i = 0; i < A.nfunc; ++i)
        for (int j = 0; j < B.nfunc; ++j) {
          const std::size_t mu = A.offset + i, nu = B.offset + j;
          if (mu >= nu) Q[packed(mu, nu)] = std::sqrt(std::max(0.0, blk[((i * B.nfunc + j) * A.nfunc + i) * B.nfunc + j]));
        }
    }
  }
  const double qmax = *std::max_element(Q.begin(), Q.end());
  cid_.assign(npk, -1);
  for (std::size_t p = 0; p < npk; ++p)
    if (Q[p] * qmax >= threshold_) cid_[p] = static_cast<std::int32_t>(npair_++);
  check_memory(npair_, opt);
  eri_.assign(npair_ * (npair_ + 1) / 2, 0.0);

  // shell pairs with a surviving function pair, and the largest Q of the survivors
  std::vector<std::uint32_t> act;
  std::vector<double> qs;
  for (std::size_t s = 0; s < sp.size(); ++s) {
    const auto A = basis.shell(sp[s].first), B = basis.shell(sp[s].second);
    double q = -1;
    for (int i = 0; i < A.nfunc; ++i)
      for (int j = 0; j < B.nfunc; ++j) {
        const std::size_t p = packed(A.offset + i, B.offset + j);
        if (cid_[p] >= 0) q = std::max(q, Q[p]);
      }
    if (q >= 0) act.push_back(static_cast<std::uint32_t>(s)), qs.push_back(q);
  }

  // every unordered pair of surviving function pairs lies in exactly one shell quartet ab >= cd: no write conflicts
#pragma omp parallel num_threads(nt)
  {
    gtoint::Engine eng(basis.angular());
#pragma omp for schedule(dynamic, 1)
    for (std::int64_t x = 0; x < static_cast<std::int64_t>(act.size()); ++x) {
      const std::uint32_t a = sp[act[x]].first, b = sp[act[x]].second;
      const auto A = basis.shell(a), B = basis.shell(b);
      for (std::int64_t y = 0; y <= x; ++y) {
        if (qs[x] * qs[y] < threshold_) continue;
        const std::uint32_t c = sp[act[y]].first, d = sp[act[y]].second;
        const auto C = basis.shell(c), Dd = basis.shell(d);
        const auto blk = eng.coulomb(A, B, C, Dd);
        for (int i = 0; i < A.nfunc; ++i)
          for (int j = 0; j < B.nfunc; ++j) {
            const std::size_t mu = A.offset + i, nu = B.offset + j;
            if (nu > mu) continue;
            const std::int32_t c1 = cid_[packed(mu, nu)];
            if (c1 < 0) continue;
            for (int k = 0; k < C.nfunc; ++k)
              for (int l = 0; l < Dd.nfunc; ++l) {
                const std::size_t la = C.offset + k, si = Dd.offset + l;
                if (si > la) continue;
                const std::int32_t c2 = cid_[packed(la, si)];
                if (c2 < 0) continue;
                eri_[packed(c1, c2)] = blk[((i * B.nfunc + j) * C.nfunc + k) * Dd.nfunc + l];
              }
          }
      }
    }
  }
}

void StoredJK::save(const std::filesystem::path& file) const {
  std::ofstream out(file, std::ios::binary);
  if (!out) throw std::runtime_error("StoredJK::save: cannot open " + file.string());
  FileHeader h{};
  std::memcpy(h.magic, kMagic, 8);
  h.nbf = basis_.nbf();
  h.npair = npair_;
  h.fingerprint = fingerprint(basis_);
  h.threshold = threshold_;
  out.write(reinterpret_cast<const char*>(&h), sizeof h);
  const std::size_t n = basis_.nbf();
  std::vector<std::uint32_t> kept;  // packed index of every surviving pair, in compact order
  kept.reserve(npair_);
  for (std::size_t p = 0; p < n * (n + 1) / 2; ++p)
    if (cid_[p] >= 0) kept.push_back(static_cast<std::uint32_t>(p));
  out.write(reinterpret_cast<const char*>(kept.data()), static_cast<std::streamsize>(kept.size() * 4));
  out.write(reinterpret_cast<const char*>(eri_.data()), static_cast<std::streamsize>(eri_.size() * sizeof(double)));
  if (!out) throw std::runtime_error("StoredJK::save: write failed for " + file.string());
}

StoredJK::StoredJK(const gtoint::Basis& basis, const Options& opt, const std::filesystem::path& file)
    : basis_(basis), threshold_(opt.integral_threshold), threads_(nthreads(opt)) {
  std::ifstream in(file, std::ios::binary);
  if (!in) throw std::runtime_error("StoredJK: cannot open " + file.string());
  FileHeader h{};
  in.read(reinterpret_cast<char*>(&h), sizeof h);
  const std::size_t n = basis.nbf(), npk = n * (n + 1) / 2;
  if (!in || std::memcmp(h.magic, kMagic, 8) != 0) throw std::runtime_error("StoredJK: not an ERI file: " + file.string());
  if (h.nbf != n || h.fingerprint != fingerprint(basis) || h.threshold != threshold_)
    throw std::runtime_error("StoredJK: stale ERI file (other basis, geometry or integral_threshold): " + file.string());
  npair_ = h.npair;
  const std::size_t want = sizeof h + npair_ * 4 + tri_bytes(npair_);
  if (npair_ > npk || std::filesystem::file_size(file) != want)
    throw std::runtime_error("StoredJK: ERI file is truncated or corrupt: " + file.string());
  check_memory(npair_, opt);
  std::vector<std::uint32_t> kept(npair_);
  in.read(reinterpret_cast<char*>(kept.data()), static_cast<std::streamsize>(npair_ * 4));
  cid_.assign(npk, -1);
  for (std::size_t c = 0; c < npair_; ++c) {
    if (kept[c] >= npk) throw std::runtime_error("StoredJK: ERI file is corrupt: " + file.string());
    cid_[kept[c]] = static_cast<std::int32_t>(c);
  }
  eri_.resize(npair_ * (npair_ + 1) / 2);
  in.read(reinterpret_cast<char*>(eri_.data()), static_cast<std::streamsize>(eri_.size() * sizeof(double)));
  if (!in) throw std::runtime_error("StoredJK: read failed: " + file.string());
}

void StoredJK::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = basis_.nbf(), np = npair_;
  const std::int64_t nn = static_cast<std::int64_t>(n);
  if (J) J->assign(D.size(), Matrix(n, n));
  if (K) K->assign(D.size(), Matrix(n, n));
  // fixed number of row chunks, independent of the thread count: the J sums are bit-identical for any team size
  const std::size_t nch = std::max<std::size_t>(1, std::min<std::size_t>(np, 64)), rows = (np + nch - 1) / std::max<std::size_t>(nch, 1);
  std::vector<std::int32_t> ci;
  if (K) {
    ci.resize(n * n);
    for (std::size_t m = 0; m < n; ++m)
      for (std::size_t l = 0; l < n; ++l) ci[m * n + l] = cid_[packed(m, l)];
  }
  for (std::size_t s = 0; s < D.size(); ++s) {
    if (D[s].rows != n || D[s].cols != n) throw std::invalid_argument("StoredJK::build: density has the wrong size");
    const std::vector<double> Ds = symmetrised(D[s]);
    if (J) {
      std::vector<double> d(np), part(nch * np, 0.0), y(np);
      for (std::size_t m = 0, c = 0; m < n; ++m)
        for (std::size_t v = 0; v <= m; ++v)
          if (cid_[packed(m, v)] >= 0) d[c++] = (m == v ? 1.0 : 2.0) * Ds[m * n + v];
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads_)
      for (std::int64_t c = 0; c < static_cast<std::int64_t>(nch); ++c) {
        double* yc = &part[c * np];
        for (std::size_t P = c * rows; P < std::min(np, (c + 1) * rows); ++P) {
          const double* row = &eri_[P * (P + 1) / 2];
          double acc = 0;
          for (std::size_t Qi = 0; Qi < P; ++Qi) {
            acc += row[Qi] * d[Qi];
            yc[Qi] += row[Qi] * d[P];
          }
          yc[P] += acc + row[P] * d[P];
        }
      }
#pragma omp parallel for num_threads(threads_)
      for (std::int64_t P = 0; P < static_cast<std::int64_t>(np); ++P) {
        double acc = 0;
        for (std::size_t c = 0; c < nch; ++c) acc += part[c * np + P];
        y[P] = acc;
      }
      Matrix& Jm = (*J)[s];
      for (std::size_t m = 0; m < n; ++m)
        for (std::size_t v = 0; v <= m; ++v) {
          const std::int32_t c = cid_[packed(m, v)];
          Jm(m, v) = Jm(v, m) = c >= 0 ? y[c] : 0.0;
        }
    }
    if (K) {
      Matrix& Km = (*K)[s];
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads_)
      for (std::int64_t m = 0; m < nn; ++m)
        for (std::int64_t v = 0; v <= m; ++v) {
          double acc = 0;
          for (std::size_t l = 0; l < n; ++l) {
            const std::int32_t i = ci[m * n + l];
            if (i < 0) continue;
            for (std::size_t q = 0; q < n; ++q) {
              const std::int32_t j = ci[v * n + q];
              if (j >= 0) acc += eri_[packed(i, j)] * Ds[l * n + q];
            }
          }
          Km(m, v) = Km(v, m) = acc;
        }
    }
  }
}

}  // namespace molscf
