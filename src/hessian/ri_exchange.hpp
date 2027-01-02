// Internal: the density-fitted exchange term of the analytic Hessian at fixed orbitals (src/hessian/analytic.cpp).
#pragma once

#include <vector>

#include <bite/derivatives.hpp>

#include "dusk/matrix.hpp"

namespace dusk {

/// One spin: Co (nbf x nocc) and the fitted coefficients c^ij[P] = cij[(i nocc + j) naux + P] (c^ij = c^ji).
struct RIExchangeOrbitals {
  const Matrix* Co = nullptr;
  const double* cij = nullptr;
};

/// PerPair: two bite calls per occupied pair i >= j and spin, weight C_i C_j^T x c^ij. Dense: one call of each kind with
/// the weights summed over all pairs and spins into Gamma[m][n][P] (nbf^2 naux doubles, freed on return). Same sums, equal
/// up to bite's screening. Auto: Dense from 4 occupied orbitals (both spins together), below that PerPair is faster.
enum class RIExchangeRoute { Auto, PerPair, Dense };

/// H (3 natom x 3 natom, row-major) += -fac sum_s sum_ij (c^ij b^ij,xy - 1/2 c^ij M^xy c^ij), b^ij = (ij|P), M = (P|Q),
/// derivatives of the integrals only. fac = exact-exchange factor x occupation (restricted: 2). budget_bytes > 0: a Gamma that
/// does not fit it is formed for blocks of auxiliary functions, one call each (at least one shell; equal to rounding).
void add_ri_exchange_second_derivatives(const bite::Basis& basis, const bite::Basis& aux, const std::vector<RIExchangeOrbitals>& orbs,
                                        double fac, int natom, const bite::ExecOptions& exec, RIExchangeRoute route,
                                        std::vector<double>& H, double budget_bytes = 0);

}  // namespace dusk
