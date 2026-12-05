// dusk - linear-response products: the first-order change of the Fock (Kohn-Sham) matrix for trial density changes,
// the building block of TDHF / TDDFT (TDA and RPA), CPHF / CPKS and stability analyses (issue #40).
//
//   dF_s = J[dD_alpha + dD_beta] - K_s + fxc_s,    K_s = ax K[dD_s] + bx K_omega[dD_s]
//
// J[D](m,n) = sum (m n|l k) D(l,k), K[D](m,n) = sum (m l|n k) D(l,k) for D as passed (no symmetrisation), K_omega with
// erfc(omega r)/r; ax, bx, omega are the functional's (HF: ax = 1, bx = 0; libxc's xc_hyb_cam_coef convention, as
// Fock builds use them). fxc_s = sum_t (d^2 E_xc / dD_s dD_t) dD_t at the converged density of the SCF.
#pragma once

#include <span>
#include <vector>

#include "dusk/scf.hpp"

namespace dusk {

/// How the trial matrices map onto spin density changes.
enum class ResponseSpin {
  Singlet,      ///< restricted reference, one matrix X per trial: dD_alpha = dD_beta = X; returned: the alpha (= beta) change
  Triplet,      ///< restricted reference, one X per trial: dD_alpha = X, dD_beta = -X; returned: the alpha change (beta: minus it)
  Unrestricted  ///< any reference, two matrices per trial: trial[2t] = dD_alpha, trial[2t + 1] = dD_beta; returned per spin
};

/// One matrix of each kind per trial matrix, in the order of the trial matrices; dF = J - K + fxc.
struct ResponseProducts {
  std::vector<Matrix> J;    ///< J[dD_alpha + dD_beta] (the same for both spins; zero for Triplet)
  std::vector<Matrix> K;    ///< ax K[dD_s] + bx K_omega[dD_s], to be subtracted (zero for pure functionals)
  std::vector<Matrix> fxc;  ///< the XC kernel's part (zero for HF)
};

/// Response products of `trial` (nbf x nbf AO matrices, in the convention of Wavefunction::D: a restricted dD_alpha is
/// half the change of the total density) at the reference of `r`, which must be the Result of this object's last
/// run(). The J/K builders are those the SCF used: exact four-index (Direct, Stored, spilled), or density fitting
/// (JKMethod::RI: J and K fitted, short-range K with its own fit). A host builder (SCF::set_jk_builder) is used for
/// symmetric trial matrices only.
/// Non-symmetric trial matrices (C_occ x C_vir^T of TDA/RPA) are allowed: J and fxc depend on the symmetric part only,
/// K is that of the matrix as passed (its antisymmetric part by bite's nonsymmetric_k, or for RI-K from the whole
/// fitted tensor: 16 nbf^2 naux bytes, which together with the B tensor held in core must fit 3/4 of
/// Options::memory_mb). A matrix with max|X - X^T| <= 1e-12 max|X| counts as symmetric (its symmetric part is used).
/// fxc: LDA and GGA analytic (libxc's second derivatives). Meta-GGA (and the VV10 part of any functional): central
/// difference of the XC potential along the symmetric part of each trial, step xc_step / max|dD| (docs/user-guide.md
/// states its measured accuracy; the relaxed TDDFT density passes 1e-5, see tddft.hpp).
/// Throws std::invalid_argument for: a Result not returned by this object's last run(), Reference::RestrictedOpen, Singlet
/// or Triplet with an unrestricted reference, an odd number of matrices with Unrestricted, a matrix that is not
/// nbf x nbf, a non-symmetric trial with exact exchange and a host J/K builder, non-symmetric RI-K over the memory
/// limit, and a perturbation (SCF::add_perturbation) whose response is not zero (not included here); std::logic_error
/// when an option that rebuilds the integrals or the grid changed after run().
/// Cost: one J/K build of all trial matrices at once (two with range-separated exchange; RI-K in passes of one density,
/// two for an unrestricted reference, as its per-thread buffers are sized), one XC kernel pass per trial
/// (two XC evaluations per trial for a meta-GGA).
ResponseProducts response_products(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin,
                                   double xc_step = 1e-4);

}  // namespace dusk
