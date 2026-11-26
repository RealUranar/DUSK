// Internal: initial guess from an SCF in a smaller basis (Options::guess_basis).
#pragma once

#include <vector>

#include "dusk/scf.hpp"

namespace dusk {

/// Converges `mol` in opt.guess_basis (same method and reference, SAD guess, sloppy thresholds, no perturbations)
/// and projects its occupied orbitals onto `basis`: C = S^-1 S_mixed C_small, S-orthonormalised (S^-1 = X X^T over
/// the canonical orthogonaliser X). Returns the spin densities (restricted: the alpha density only).
/// `guess_basis`: the guess basis itself instead of loading opt.guess_basis.
std::vector<Matrix> small_basis_density(const Molecule& mol, const bite::Basis& basis, const Matrix& S,
                                        const Matrix& X, const Options& opt,
                                        const std::vector<bite::EcpCenter>& ecp = {},
                                        const bite::Basis* guess_basis = nullptr);

}  // namespace dusk
