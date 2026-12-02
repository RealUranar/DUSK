// Internal: density-fitted (resolution of the identity) three-index integrals for the correlated methods (issue #10).
//   (pq|rs) ~ sum_P B_pq^P B_rs^P,   B_pq^P = sum_Q (pq|Q) [J^-1/2]_QP,   J_PQ = (P|Q)
// (robust Coulomb-metric fitting: Whitten, J. Chem. Phys. 58, 4496 (1973); Feyereisen, Fitzgerald, Komornicki,
// Chem. Phys. Lett. 208, 359 (1993) for RI-MP2). The value of the fitted (pq|rs) does not depend on which factor of
// J^-1 is used, so these integrals equal those of pyscf's Cholesky-based DF with the same auxiliary basis.
#pragma once

#include <cstddef>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"

namespace dusk {

/// J^-1/2 of the Coulomb metric of `aux` (naux x naux, symmetric). std::runtime_error if J has an eigenvalue below
/// 1e-12 (a near-linearly-dependent auxiliary basis: not handled).
Matrix df_metric_inv_sqrt(const bite::Basis& aux);

/// B [p][q][P] = sum_{mu nu} C1_mu,p C2_nu,q (mu nu|Q) Jm12_QP over the orbitals C1 (nbf x n1) and C2 (nbf x n2);
/// row-major n1 x n2 x naux.
std::vector<double> df_b_tensor(const bite::Basis& orb, const bite::Basis& aux, const Matrix& C1, const Matrix& C2,
                                const Matrix& Jm12);

/// All (pq|rs) over the n orbitals of B [p][q][P] (n x n x naux): row-major n^4 = B B^T.
std::vector<double> df_four_index(const std::vector<double>& B, std::size_t n, std::size_t naux);

}  // namespace dusk
