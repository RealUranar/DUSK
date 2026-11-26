// Internal: Pulay DIIS on flat vectors (Fock matrices of all spins, with their error vectors).
#pragma once

#include <deque>
#include <vector>

#include "core/linalg.hpp"

namespace molscf {

class Diis {
 public:
  explicit Diis(std::size_t max_vectors) : max_(max_vectors) {}

  void push(std::vector<double> x, std::vector<double> err) {
    x_.push_back(std::move(x));
    e_.push_back(std::move(err));
    if (x_.size() > max_) x_.pop_front(), e_.pop_front();
  }

  /// sum_i c_i x_i with sum c_i = 1 minimising |sum c_i e_i|.
  std::vector<double> extrapolate() const {
    const std::size_t m = x_.size();
    if (m < 2) return x_.back();
    Matrix B(m + 1, m + 1);
    std::vector<double> rhs(m + 1, 0.0);
    double scale = 0;
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j <= i; ++j) {
        double s = 0;
        for (std::size_t k = 0; k < e_[i].size(); ++k) s += e_[i][k] * e_[j][k];
        B(i, j) = B(j, i) = s;
        if (i == j) scale = std::max(scale, s);
      }
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = 0; j < m; ++j) B(i, j) /= scale;
      B(i, m) = B(m, i) = -1.0;
    }
    rhs[m] = -1.0;
    const std::vector<double> c = la::lstsq(std::move(B), std::move(rhs));
    std::vector<double> x(x_[0].size(), 0.0);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t k = 0; k < x.size(); ++k) x[k] += c[i] * x_[i][k];
    return x;
  }

 private:
  std::size_t max_;
  std::deque<std::vector<double>> x_, e_;
};

}  // namespace molscf
