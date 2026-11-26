// Internal: DIIS on flat vectors (Fock and density matrices of all spins, with their commutator error vectors).
#pragma once

#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <vector>

#include "core/linalg.hpp"

namespace molscf {

class Diis {
 public:
  explicit Diis(std::size_t max_vectors) : max_(std::max<std::size_t>(max_vectors, 1)) {}

  void push(std::vector<double> f, std::vector<double> d, std::vector<double> err) {
    f_.push_back(std::move(f));
    d_.push_back(std::move(d));
    e_.push_back(std::move(err));
    if (f_.size() > max_) f_.pop_front(), d_.pop_front(), e_.pop_front();
  }
  void push(std::vector<double> f, std::vector<double> err) { push(std::move(f), {}, std::move(err)); }
  void clear() { f_.clear(), d_.clear(), e_.clear(); }
  std::size_t size() const { return f_.size(); }
  std::vector<double> extrapolate() { return cdiis(); }

  /// Pulay CDIIS: sum_i c_i f_i with sum c_i = 1 minimising |sum c_i e_i|. Near convergence the errors are almost
  /// collinear and the coefficients can reach the hundreds, amplifying the noise of the stored Fock matrices:
  /// then the oldest vector is dropped and the system solved again (NoSpherA2's cdiis_extrapolate).
  std::vector<double> cdiis() {
    while (f_.size() > 1) {
      const std::size_t m = f_.size();
      Matrix B(m + 1, m + 1);
      std::vector<double> rhs(m + 1, 0.0);
      double scale = 0;
      for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
          B(i, j) = B(j, i) = dot(e_[i], e_[j]);
          if (i == j) scale = std::max(scale, B(i, i));
        }
      if (!(scale > 0)) break;
      for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) B(i, j) /= scale;
        B(i, m) = B(m, i) = -1.0;
      }
      rhs[m] = -1.0;
      const std::vector<double> c = la::lstsq(std::move(B), std::move(rhs));
      double cmax = 0;
      for (std::size_t i = 0; i < m; ++i) cmax = std::max(cmax, std::abs(c[i]));
      if (cmax <= 100.0) return combine(c);
      f_.pop_front(), d_.pop_front(), e_.pop_front();
    }
    return f_.back();
  }

  /// ADIIS (Hu & Yang 2010): minimise the second-order model of the energy around the newest density D_n,
  ///   f(c) = sum_i c_i <D_i - D_n|F_n> + 1/2 sum_ij c_i c_j <D_i - D_n|F_j - F_n>,  c_i >= 0, sum c_i = 1,
  /// and return sum c_i F_i. F = dE/dD (up to one overall factor) of the full functional, so XC and every
  /// perturbation term are in the model. The minimum of a quadratic over the simplex is a stationary point inside
  /// one of its faces: every face is solved and the lowest feasible point kept, which is exact also where the
  /// model is not convex.
  std::vector<double> adiis() const {
    // shortcut: 2^m faces, so at most the newest 10 vectors; an iterative QP solver if a larger subspace is wanted
    const std::size_t m = std::min<std::size_t>(f_.size(), 10), o = f_.size() - m;
    if (m < 2) return f_.back();
    const std::vector<double>&Dn = d_.back(), &Fn = f_.back();
    std::vector<std::vector<double>> dD(m), dF(m);
    for (std::size_t i = 0; i < m; ++i) {
      dD[i] = d_[o + i], dF[i] = f_[o + i];
      for (std::size_t k = 0; k < Dn.size(); ++k) dD[i][k] -= Dn[k], dF[i][k] -= Fn[k];
    }
    std::vector<double> e(m);
    Matrix B(m, m);
    for (std::size_t i = 0; i < m; ++i) {
      e[i] = dot(dD[i], Fn);
      for (std::size_t j = 0; j < m; ++j) B(i, j) = dot(dD[i], dF[j]);
    }
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j < i; ++j) B(i, j) = B(j, i) = 0.5 * (B(i, j) + B(j, i));
    auto f = [&](const std::vector<double>& c) {
      double v = 0;
      for (std::size_t i = 0; i < m; ++i) {
        v += c[i] * e[i];
        for (std::size_t j = 0; j < m; ++j) v += 0.5 * c[i] * B(i, j) * c[j];
      }
      return v;
    };
    std::vector<double> best(m, 0.0);
    best[m - 1] = 1.0;
    double fbest = f(best);
    for (unsigned mask = 1; mask < (1u << m); ++mask) {
      std::vector<std::size_t> idx;
      for (std::size_t i = 0; i < m; ++i)
        if (mask >> i & 1u) idx.push_back(i);
      const std::size_t k = idx.size();
      Matrix A(k + 1, k + 1);
      std::vector<double> rhs(k + 1, 1.0);
      for (std::size_t a = 0; a < k; ++a) {
        for (std::size_t b = 0; b < k; ++b) A(a, b) = B(idx[a], idx[b]);
        A(a, k) = A(k, a) = 1.0;
        rhs[a] = -e[idx[a]];
      }
      const std::vector<double> x = la::lstsq(std::move(A), std::move(rhs));
      std::vector<double> c(m, 0.0);
      double sum = 0;
      bool ok = true;
      for (std::size_t a = 0; a < k; ++a) ok = ok && x[a] >= -1e-12, c[idx[a]] = std::max(x[a], 0.0), sum += c[idx[a]];
      if (!ok || std::abs(sum - 1.0) > 1e-8) continue;
      for (double& v : c) v /= sum;
      const double fc = f(c);
      if (fc < fbest) fbest = fc, best = std::move(c);
    }
    std::vector<double> full(f_.size(), 0.0);
    std::copy(best.begin(), best.end(), full.begin() + o);
    return combine(full);
  }

 private:
  static double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0;
    for (std::size_t k = 0; k < a.size(); ++k) s += a[k] * b[k];
    return s;
  }
  std::vector<double> combine(const std::vector<double>& c) const {
    std::vector<double> x(f_[0].size(), 0.0);
    for (std::size_t i = 0; i < f_.size(); ++i)
      for (std::size_t k = 0; k < x.size(); ++k) x[k] += c[i] * f_[i][k];
    return x;
  }

  std::size_t max_;
  std::deque<std::vector<double>> f_, d_, e_;
};

}  // namespace molscf
