// One Galerkin space for all right-hand sides of the coupled-perturbed equations (hessian/cphf_block.hpp).
//
// With s = gap^(1/2) the equations are solved as (1 + s^-1 K s^-1) (s x) = s^-1 b: the operator is close to the unit matrix, and
// the scaled residual is at the same time the preconditioned one. V (orthonormal rows) spans the space, W = (1 + s^-1 K s^-1) V.
// Each round adds the parts of the open residuals that V does not hold yet, solves V W^T y = V s^-1 b for all right-hand sides
// and forms the residuals s^-1 b - y^T W.
#include "hessian/cphf_block.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>

#include "core/blas.hpp"
#include "core/linalg.hpp"

namespace dusk {
namespace {

using blas::Aligned;

// C (m x n) = a A op(B) + b C with row-major A (m x k)
void mul(bool ta, bool tb, std::size_t m, std::size_t n, std::size_t k, double a, const double* A, std::size_t lda, const double* B,
         std::size_t ldb, double b, double* C, std::size_t ldc) {
  if (m == 0 || n == 0 || k == 0) return;
  cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, static_cast<int>(m), static_cast<int>(n),
              static_cast<int>(k), a, A, static_cast<int>(lda), B, static_cast<int>(ldb), b, C, static_cast<int>(ldc));
}

struct Block {  // some rows of V and W
  std::size_t k = 0;
  std::unique_ptr<Aligned> v, w;
};

// Rows [0, m) of T, m x n: T <- T - (T V^T) V, twice (once leaves an error of 1e-16 |T| / |what remains|)
void project(double* T, std::size_t m, std::size_t n, const std::vector<Block>& V) {
  std::vector<double> c;
  for (int pass = 0; pass < 2; ++pass)
    for (const Block& b : V) {
      c.assign(m * b.k, 0.0);
      mul(false, true, m, b.k, n, 1.0, T, n, b.v->p, n, 0.0, c.data(), b.k);
      mul(false, false, m, n, b.k, -1.0, c.data(), b.k, b.v->p, n, 1.0, T, n);
    }
}

// Orthonormalises rows of T (m x n) in place: rows are taken in the order of what is left of them, size[q] sqrt(share that the
// taken rows do not hold), until that falls below `drop`; rows of which less than 1e-5 is left are not taken (the Gram matrix
// does not resolve them). The first `count` rows of T are the result, left[j] = what was left of the row that j stands for.
// norm[q]: of row q (> 0 for the rows to consider).
std::size_t orthonormalise(double* T, std::size_t m, std::size_t n, const std::vector<double>& norm, const std::vector<double>& size,
                           double drop, std::size_t most, std::vector<double>& left) {
  left.clear();
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(m); ++q)
    for (std::size_t i = 0; i < n; ++i) T[q * n + i] *= norm[q] > 0 ? 1.0 / norm[q] : 0.0;
  Matrix G(m, m);
  mul(false, true, m, m, n, 1.0, T, n, T, n, 0.0, G.data(), m);
  // Cholesky with pivoting, rows of L in L(j, :) over the original indices
  std::vector<std::size_t> pick;
  std::vector<double> d(m);
  for (std::size_t q = 0; q < m; ++q) d[q] = norm[q] > 0 ? 1.0 : 0.0;
  Matrix L(m, m);
  while (pick.size() < std::min(m, most)) {
    std::size_t best = m;
    double b = 0;
    for (std::size_t q = 0; q < m; ++q)
      if (d[q] > 1e-10 && size[q] * std::sqrt(d[q]) > b) b = size[q] * std::sqrt(d[q]), best = q;
    if (best == m || (b < drop && !pick.empty())) break;
    const std::size_t j = pick.size();
    const double r = std::sqrt(d[best]);
    for (std::size_t q = 0; q < m; ++q) {
      double v = G(best, q);
      for (std::size_t i = 0; i < j; ++i) v -= L(i, best) * L(i, q);
      L(j, q) = v / r;
    }
    for (std::size_t q = 0; q < m; ++q) d[q] = std::max(0.0, d[q] - L(j, q) * L(j, q));
    d[best] = 0;
    pick.push_back(best), left.push_back(norm[best] * r);
  }
  const std::size_t k = pick.size();
  if (k == 0) return 0;
  // the taken rows in the order of the pivots, then L^-1 from the left
  {
    Aligned S(k * n);
    for (std::size_t j = 0; j < k; ++j) std::copy(T + pick[j] * n, T + (pick[j] + 1) * n, S.p + j * n);
    std::copy(S.p, S.p + k * n, T);
  }
  Matrix R(k, k);
  for (std::size_t i = 0; i < k; ++i)
    for (std::size_t j = i; j < k; ++j) R(i, j) = L(i, pick[j]);
  cblas_dtrsm(CblasRowMajor, CblasLeft, CblasUpper, CblasTrans, CblasNonUnit, static_cast<int>(k), static_cast<int>(n), 1.0, R.data(),
              static_cast<int>(k), T, static_cast<int>(n));
  return k;
}

// The rows of T are nearly orthonormal: T <- L^-1 T with L L^T = T T^T. False if they are not independent.
bool polish(double* T, std::size_t k, std::size_t n) {
  Matrix G(k, k);
  mul(false, true, k, k, n, 1.0, T, n, T, n, 0.0, G.data(), k);
  int kk = static_cast<int>(k), info = 0;
  DUSK_LAPACK(dpotrf)("U", &kk, G.data(), &kk, &info);  // column-major upper = row-major lower
  if (info != 0) return false;
  cblas_dtrsm(CblasRowMajor, CblasLeft, CblasLower, CblasNoTrans, CblasNonUnit, kk, static_cast<int>(n), 1.0, G.data(), kk, T,
              static_cast<int>(n));
  return true;
}

std::vector<double> row_norms(const double* T, std::size_t m, std::size_t n) {
  std::vector<double> r(m);
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(m); ++q) {
    double v = 0;
    for (std::size_t i = 0; i < n; ++i) v += T[q * n + i] * T[q * n + i];
    r[q] = std::sqrt(v);
  }
  return r;
}

std::string text(const char* format, double v) {
  char b[160];
  std::snprintf(b, sizeof b, format, v);
  return b;
}

}  // namespace

BlockCphfResult solve_cphf_block(const BlockCphfProblem& p, std::vector<double> rhs, const BlockCphfOptions& o) {
  const std::size_t n = p.n, nrhs = p.nrhs;
  const double target = 0.5 * o.tolerance;  // of the rounds, so that the check, which sees the errors of the products, passes
  BlockCphfResult out;
  std::vector<double> s(n);
  for (std::size_t i = 0; i < n; ++i) s[i] = std::sqrt(p.gap[i]);
  const auto scale = [&](double* a, std::size_t rows, bool up) {  // by s or 1 / s
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(rows); ++q)
      for (std::size_t i = 0; i < n; ++i) a[q * n + i] = up ? a[q * n + i] * s[i] : a[q * n + i] / s[i];
  };
  const auto fail = [&](std::string why) {
    out.converged = false, out.reason = std::move(why), out.x = {};
    return out;
  };
  const auto largest = [&](const double* a, std::size_t rows) {  // element of the unscaled residual, per row
    std::vector<double> m(rows);
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(rows); ++q) {
      double v = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const double e = std::abs(a[q * n + i]) * s[i];
        if (e > v || std::isnan(e)) v = e;  // keeps a NaN
      }
      m[q] = v;
    }
    return m;
  };

  std::vector<std::size_t> cols(nrhs);  // the right-hand sides of this pass: all, after a check those that failed it
  for (std::size_t k = 0; k < nrhs; ++k) cols[k] = k;
  std::vector<double> b = std::move(rhs), x(nrhs * n, 0.0);  // b: scaled, less what x (scaled) already accounts for
  scale(b.data(), nrhs, false);
  double before = 0, best = HUGE_VAL;  // the last check's residual; the smallest of the rounds
  int since = 0;                       // rounds without progress

  for (int pass = 0;; ++pass) {
    const std::size_t nc = cols.size();
    std::vector<double> r = b, rmax = largest(r.data(), nc);
    std::vector<std::size_t> open;
    for (std::size_t q = 0; q < nc; ++q)
      if (!(rmax[q] < o.tolerance)) open.push_back(q);
    if (open.empty()) {  // (only in the first pass)
      out.converged = true, out.x = std::move(x);
      return out;
    }
    std::vector<Block> V;
    std::size_t m = 0;
    Matrix H, c, y, y0;  // V W^T, V b^T, the solution, the one before
    // x += y^T V
    const auto add_solution = [&] {
      const bool all = nc == nrhs;
      Matrix t(all ? 0 : nc, n);
      std::size_t at = 0;
      for (const Block& B : V) {
        mul(true, false, nc, n, B.k, 1.0, y.data() + at * nc, nc, B.v->p, n, 1.0, all ? x.data() : t.data(), n);
        at += B.k;
      }
      if (all) return;
      for (std::size_t q = 0; q < nc; ++q)
        for (std::size_t i = 0; i < n; ++i) x[cols[q] * n + i] += t(q, i);
    };
    while (!open.empty()) {
      if (out.iterations == o.max_iterations) return fail("no convergence in " + std::to_string(out.iterations) + " rounds");
      const std::size_t na = open.size(), keep = std::min(na, o.max_vectors / 3);
      if (m > keep && m + na + keep > o.max_vectors) {
        // Full: the solution so far goes into x, and of the space the last step of every open right-hand side stays. A conjugate
        // gradient iteration needs no more than that step and the residual, so the convergence is at least that of one per
        // right-hand side.
        add_solution();
        Matrix step(na, m);
        for (std::size_t q = 0; q < na; ++q)
          for (std::size_t j = 0; j < m; ++j) step(q, j) = y(j, open[q]) - (j < y0.rows ? y0(j, open[q]) : 0.0);
        std::vector<double> left;
        const std::vector<double> norm = row_norms(step.data(), na, m);
        const std::size_t k = orthonormalise(step.data(), na, m, norm, std::vector<double>(na, 1.0), 0.0, keep, left);
        if (k == 0 || !polish(step.data(), k, m)) return fail("the subspace cannot be made smaller");
        Block B;
        B.k = k, B.v = std::make_unique<Aligned>(k * n);
        for (const bool second : {false, true}) {  // V, then W: the old rows are freed in between
          if (second) B.w = std::make_unique<Aligned>(k * n);
          double* to = (second ? B.w : B.v)->p;
          std::fill(to, to + k * n, 0.0);
          std::size_t at = 0;
          for (Block& from : V) {
            mul(false, false, k, n, from.k, 1.0, step.data() + at, m, (second ? from.w : from.v)->p, n, 1.0, to, n);
            (second ? from.w : from.v).reset();
            at += from.k;
          }
        }
        V.clear(), V.push_back(std::move(B)), m = k;
        H = Matrix(m, m), c = Matrix(m, nc), y0 = Matrix(), y = Matrix(m, nc);
        mul(false, true, m, m, n, 1.0, V[0].v->p, n, V[0].w->p, n, 0.0, H.data(), m);
        b = r;
        mul(false, true, m, nc, n, 1.0, V[0].v->p, n, b.data(), n, 0.0, c.data(), nc);
        ++out.collapses;
      }
      ++out.iterations;

      // the parts of the open residuals that V does not hold, orthonormal
      Block B;
      B.v = std::make_unique<Aligned>(na * n);
      double* T = B.v->p;
      for (std::size_t q = 0; q < na; ++q) std::copy(&r[open[q] * n], &r[open[q] * n] + n, T + q * n);
      const std::vector<double> whole = row_norms(T, na, n);
      project(T, na, n, V);
      std::vector<double> norm = row_norms(T, na, n), size(na), left;
      for (std::size_t q = 0; q < na; ++q) {
        if (!(norm[q] > 1e-10 * whole[q])) norm[q] = 0;  // rounding only
        size[q] = whole[q] > 0 ? rmax[open[q]] * norm[q] / whole[q] : 0.0;
      }
      // what is left out changes no element of a residual by more than about a fifth of the target
      B.k = orthonormalise(T, na, n, norm, size, 0.2 * target, o.max_vectors - m, left);
      if (B.k > 0) {
        project(T, B.k, n, V);
        if (!polish(T, B.k, n)) B.k = 0;
      }
      if (B.k == 0) return fail("no new direction although right-hand sides are open");
      const std::size_t k = B.k;
      if (k < na) {  // V keeps the k rows it is counted for, not the room of all open right-hand sides
        auto v = std::make_unique<Aligned>(k * n);
        std::copy_n(T, k * n, v->p);
        B.v = std::move(v), T = B.v->p;
      }

      B.w = std::make_unique<Aligned>(k * n);
      double* W = B.w->p;
#pragma omp parallel for schedule(static)
      for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(k); ++j)
        for (std::size_t i = 0; i < n; ++i) W[j * n + i] = T[j * n + i] * left[j] / s[i];
      p.apply(k, W, pass);
      out.products += k;
#pragma omp parallel for schedule(static)
      for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(k); ++j)
        for (std::size_t i = 0; i < n; ++i) W[j * n + i] = T[j * n + i] + W[j * n + i] / (s[i] * left[j]);

      // the projected system grows by k rows and columns
      V.push_back(std::move(B));
      const std::size_t m1 = m + k;
      {
        Matrix H1(m1, m1), c1(m1, nc);
        for (std::size_t i = 0; i < m; ++i) {
          std::copy(&H.a[i * m], &H.a[i * m] + m, &H1.a[i * m1]);
          std::copy(&c.a[i * nc], &c.a[i * nc] + nc, &c1.a[i * nc]);
        }
        std::size_t at = 0;
        for (const Block& E : V) {
          mul(false, true, E.k, k, n, 1.0, E.v->p, n, W, n, 0.0, &H1.a[at * m1 + m], m1);
          if (at < m) mul(false, true, k, E.k, n, 1.0, T, n, E.w->p, n, 0.0, &H1.a[m * m1 + at], m1);
          at += E.k;
        }
        mul(false, true, k, nc, n, 1.0, T, n, b.data(), n, 0.0, &c1.a[m * nc], nc);
        H = std::move(H1), c = std::move(c1), m = m1;
      }
      // H is symmetric up to the errors of the products. They are relative to the small size of the late vectors, so H is solved
      // as it is: made symmetric, the residuals stop falling. Its symmetric part only shows whether the operator is positive definite.
      y0 = std::move(y), y = Matrix(m, nc);
      {
        const blas::ThreadScope serial(m <= la::kSerialDim ? 1 : 0);
        int mm = static_cast<int>(m), rhs_count = static_cast<int>(nc), info = 0;
        Aligned a(m * m);
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t j = 0; j < m; ++j) {
            a.p[j * m + i] = 0.5 * (H(i, j) + H(j, i));
            if (!std::isfinite(a.p[j * m + i])) return fail("a product is not finite");
          }
        DUSK_LAPACK(dpotrf)("L", &mm, a.p, &mm, &info);
        if (info != 0) return fail("the orbital Hessian is not positive definite in the subspace");
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t j = 0; j < m; ++j) a.p[j * m + i] = H(i, j);
        Aligned z(m * nc);
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t q = 0; q < nc; ++q) z.p[q * m + i] = c(i, q);
        std::vector<int> pivots(m);
        DUSK_LAPACK(dgesv)(&mm, &rhs_count, a.p, &mm, pivots.data(), z.p, &mm, &info);
        if (info != 0) return fail("the projected equations are singular");
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t q = 0; q < nc; ++q) y(i, q) = z.p[q * m + i];
      }
      r = b;
      std::size_t at = 0;
      for (const Block& E : V) {
        mul(true, false, nc, n, E.k, -1.0, y.data() + at * nc, nc, E.w->p, n, 1.0, r.data(), n);
        at += E.k;
      }
      rmax = largest(r.data(), nc);
      open.clear();
      double worst = 0;
      for (std::size_t q = 0; q < nc; ++q) {
        if (rmax[q] > worst || std::isnan(rmax[q])) worst = rmax[q];
        if (!(rmax[q] < target)) open.push_back(q);
      }
      if (o.verbosity > 0)
        std::printf("hessian_analytic: CPHF round %2d, %3zu products (%zu in all), space %zu, %3zu right-hand sides open, max residual "
                    "%.2e\n", out.iterations, k, out.products, m, open.size(), worst), std::fflush(stdout);
      if (!std::isfinite(worst)) return fail("a residual is not finite");
      if (worst < 0.9 * best) best = worst, since = 0;
      else if (++since == 12) return fail(text("no progress in 12 rounds at a residual of %.1e", worst));
    }
    add_solution();
    V.clear(), H = c = y = y0 = Matrix();
    b = {}, r = {};

    // the check: the residuals of the solutions themselves
    std::vector<double> xs(nc * n), rs(nc * n);
    for (std::size_t q = 0; q < nc; ++q)
      for (std::size_t i = 0; i < n; ++i) xs[q * n + i] = x[cols[q] * n + i] / s[i];
    p.residual(cols, xs.data(), rs.data());
    out.products += nc, ++out.checks;
    scale(rs.data(), nc, false);
    rmax = largest(rs.data(), nc);
    std::vector<std::size_t> bad;
    double worst = 0;
    for (std::size_t q = 0; q < nc; ++q) {
      if (rmax[q] > worst || std::isnan(rmax[q])) worst = rmax[q];
      if (!(rmax[q] < o.tolerance)) bad.push_back(q);
    }
    out.max_residual = worst;
    if (o.verbosity > 0) {
      std::printf("hessian_analytic: CPHF true residual %.2e", worst);
      if (bad.empty()) std::printf(" (tolerance %.0e)\n", o.tolerance);
      else std::printf(", above the tolerance %.0e for %zu right-hand sides\n", o.tolerance, bad.size());
      std::fflush(stdout);
    }
    if (bad.empty()) {
      scale(x.data(), nrhs, false);
      out.converged = true, out.x = std::move(x);
      return out;
    }
    if (!std::isfinite(worst) || pass == 3 || (pass > 0 && worst > 0.5 * before))
      return fail(text("the true residual stays at %.1e", worst));
    before = worst, best = HUGE_VAL, since = 0;
    b.resize(bad.size() * n);
    std::vector<std::size_t> again;
    for (std::size_t q = 0; q < bad.size(); ++q) {
      std::copy(&rs[bad[q] * n], &rs[bad[q] * n] + n, &b[q * n]);
      again.push_back(cols[bad[q]]);
    }
    cols = std::move(again);
  }
}

}  // namespace dusk
