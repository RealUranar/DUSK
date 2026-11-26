// molscf - dense row-major matrix, the same layout gtoint reads and writes (no copies, no transposes).
#pragma once

#include <cstddef>
#include <vector>

namespace molscf {

struct Matrix {
  std::size_t rows = 0, cols = 0;
  std::vector<double> a;  ///< a[i*cols + j]

  Matrix() = default;
  Matrix(std::size_t r, std::size_t c, double v = 0.0) : rows(r), cols(c), a(r * c, v) {}

  double& operator()(std::size_t i, std::size_t j) { return a[i * cols + j]; }
  double operator()(std::size_t i, std::size_t j) const { return a[i * cols + j]; }
  double* data() { return a.data(); }
  const double* data() const { return a.data(); }
  std::size_t size() const { return a.size(); }
};

}  // namespace molscf
