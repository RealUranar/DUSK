// Internal: the density-fitted first-derivative terms of the analytic Hessian in batches (src/hessian/analytic.cpp,
// docs/hessian-analytic.md "Density fitting in batches"), for when the dense tensors do not fit Options::memory_mb.
#pragma once

#include <cstddef>
#include <vector>

#include <bite/density_fitting.hpp>

#include "dusk/matrix.hpp"

namespace dusk {

/// Consecutive shells of the auxiliary basis as a basis of their own: functions q0 .. q0 + nq - 1 of the whole one.
struct RIAuxBlock {
  bite::Basis aux;
  std::size_t q0 = 0, nq = 0;
};
/// The auxiliary basis in blocks of at most `block` functions (at least one shell each).
std::vector<RIAuxBlock> ri_aux_blocks(const bite::Basis& aux, std::size_t block);

/// Orbitals of one spin: C (nbf x nmo, the occupied ones first), Co (nbf x nocc).
struct RIBatchOrbitals {
  const Matrix* C = nullptr;
  const Matrix* Co = nullptr;
};

/// Sizes of the batches. Auxiliary functions go in blocks of whole shells, at most `block` functions each (every array of
/// integrals has the auxiliary function as its last index, so a block needs block / naux of the dense tensors). With
/// exchange, r^ij,x for all coordinates is kept for `pairs` occupied pairs i >= j at a time; every further batch of pairs
/// is one more pass over the integrals.
struct RIBatchPlan {
  std::size_t block = 0;       ///< auxiliary functions per block
  std::size_t pairs = 0;       ///< occupied pairs per pass (0: Coulomb only)
  std::size_t passes = 1;      ///< passes over the integrals, of the spin with more occupied orbitals
  double bytes = 0;            ///< what the batches need with these sizes, the arrays below included
  double smallest_bytes = 0;   ///< with the smallest block and one pair: the plan is usable when this is <= the budget
};

/// nbf, naux, the largest auxiliary shell, 3N, occupied orbitals per spin. Counted besides the batches: c^pi of every spin
/// (nbf nocc naux doubles; before the batches once more for one spin while it is made), (P|Q)^x and the 3N x naux arrays. The
/// sizes leave reserve_bytes of the budget for the work buffers of the BLAS and of the integrals, or at least half of what is
/// beyond the smallest batches (a few more pairs per pass save much time there).
RIBatchPlan plan_ri_batches(std::size_t nbf, std::size_t naux, std::size_t max_shell, std::size_t n3, const std::vector<std::size_t>& nocc,
                            bool with_k, double budget_bytes, double reserve_bytes = 0);

/// The terms add_ri_parts forms from the dense ip1 tensors, from blocks of them: adds J^x (the part b^pj,x c) and -ax K^x to
/// Fmo[s][k], the exchange cross terms -ax occ sum_ij r^ij,y M^-1 r^ij,x to H, and occ sum_i r^ii,x of every spin to
/// rJ[k naux + P] (with_j). cpi[s][(p nocc + i) naux + P] = c^pi, c = M^-1 gamma, dM = coulomb_2c_deriv(aux).
/// Equal to the dense route up to rounding.
void add_ri_first_derivatives_batched(const bite::Basis& basis, const bite::DensityFitter& fit, const std::vector<RIBatchOrbitals>& orbs,
                                      const std::vector<std::vector<double>>& cpi, const std::vector<double>& c, const std::vector<double>& dM,
                                      double ax, bool with_j, bool with_k, int threads, const RIBatchPlan& plan, std::vector<double>& H,
                                      std::vector<std::vector<Matrix>>& Fmo, std::vector<double>& rJ);

}  // namespace dusk
