// Internal: the coupled-perturbed equations of the analytic Hessian for all right-hand sides in one common subspace
// (src/hessian/cphf_block.cpp; docs/hessian-analytic.md, "Block solver").
#pragma once

#include <cstddef>
#include <functional>
#include <span>
#include <string>
#include <vector>

namespace dusk {

/// (gap + K) x_k = b_k, k = 0 .. nrhs - 1, with gap > 0 diagonal and the whole operator symmetric positive definite.
/// Vectors are rows of `n` doubles.
struct BlockCphfProblem {
  std::size_t n = 0, nrhs = 0;
  std::span<const double> gap;  ///< n
  /// Replaces each of the `count` rows u by K u. The rows have the size that they have in the solutions, so a product may
  /// leave out what is negligible for a vector of that size. pass: 0, then +1 after every failed check (`residual`).
  std::function<void(std::size_t count, double* u, int pass)> apply;
  /// The true residuals r_q = b_k - (gap + K) x_q of right-hand sides k = columns[q] with nothing left out; x and r have one
  /// row per entry of `columns`.
  std::function<void(std::span<const std::size_t> columns, const double* x, double* r)> residual;
};

struct BlockCphfOptions {
  double tolerance = 1e-9;       ///< largest element of the true residual of every right-hand side
  int max_iterations = 60;       ///< rounds in all
  std::size_t max_vectors = 0;   ///< pairs (v, A v) held at most, >= 3 nrhs
  int verbosity = 0;             ///< 1: one line per round and per check
};

struct BlockCphfResult {
  bool converged = false;
  std::string reason;            ///< not converged: why, for the message of the fallback
  std::vector<double> x;         ///< nrhs x n (converged only)
  int iterations = 0;            ///< rounds
  std::size_t products = 0;      ///< vectors that went through apply and residual
  int collapses = 0, checks = 0;
  double max_residual = 0;       ///< of the last check
};

/// rhs: nrhs x n. Right-hand sides whose elements are all below the tolerance get x = 0 when that holds for all of them (no
/// round, no check). Never throws for a numerical failure (`reason`); exceptions of the two functions pass through.
BlockCphfResult solve_cphf_block(const BlockCphfProblem& p, std::vector<double> rhs, const BlockCphfOptions& o);

}  // namespace dusk
