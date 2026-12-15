// dusk - TDA / RPA excited states (CIS, TDHF, TDDFT) and the Z-vector (coupled-perturbed HF / KS) solver, built on
// the linear-response products of dusk/response.hpp (issue #41).
//
// Amplitudes are per spin, X_s(i, a) over the occupied i and virtual a orbitals of r.wfn.C, normalised as
// sum_s (X_s . X_s - Y_s . Y_s) = 1. A restricted singlet has X_alpha = X_beta = x / sqrt(2), a triplet (M_S = 0)
// X_beta = -X_alpha, with x the spin-adapted vector. TDA: Y = 0.
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "dusk/response.hpp"

namespace dusk {

enum class TDKind {
  TDA,  ///< Tamm-Dancoff: A X = w X (CIS for HF)
  RPA   ///< full linear response: (A - B)^1/2 (A + B) (A - B)^1/2 (TDHF for HF)
};

enum class TDSolver {
  Auto,     ///< Dense for at most TDOptions::dense_max_pairs occupied-virtual pairs, else Davidson
  Dense,    ///< the full A (TDA) or A + B and A - B (RPA), one product per pair, diagonalised
  Davidson  ///< TDA: Davidson; RPA: Stratmann-Scuseria-Frisch (X + Y and X - Y in one subspace)
};

struct TDOptions {
  int nroots = 5;
  TDKind kind = TDKind::RPA;
  /// restricted reference: triplet (M_S = 0) instead of singlet states; must be false for an unrestricted reference,
  /// whose states are not spin-adapted
  bool triplet = false;
  TDSolver solver = TDSolver::Auto;
  /// Auto: dense up to this many pairs (both spins). Each pair costs one J/K build (two for RPA with exact exchange),
  /// where Davidson needs about 2 nroots per iteration over 10 to 20 iterations.
  std::size_t dense_max_pairs = 200;
  double residual = 1e-6;  ///< Davidson: largest residual norm of a root (the energy error is about its square)
  int max_iterations = 100;
  /// relaxed difference densities: one Z-vector solve for all roots (about as many products as a Davidson run).
  /// Measured against -dw/dF (water def2-SVP, grid 3): PBE, B3LYP, TPSS within 1e-8 au; r2SCAN 6e-7 au (meta-GGA
  /// kernels are finite differences, docs/user-guide.md section 15)
  bool relaxed = false;
  double z_residual = 1e-9;  ///< z_vector: residual norm relative to the right-hand side
};

struct ExcitedState {
  double energy = 0;               ///< excitation energy w (Eh)
  double oscillator_strength = 0;  ///< length gauge, 2/3 w |d|^2 (0 for triplets)
  std::array<double, 3> transition_dipole{};  ///< d = <0|r|n> (electronic, no charge sign), its sign is arbitrary
  std::array<Matrix, 2> X, Y;      ///< nocc_s x nvir_s per spin (restricted: both filled); Y empty for TDA
  /// AO, per spin: T_s = C_occ (X + Y)_s C_vir^T (not symmetric); <0|O|n> = sum_s sum_mn T_s(m, n) O(m, n)
  std::array<Matrix, 2> transition_density;
  /// unrelaxed, AO, per spin, symmetric: C_vir (X^T X + Y^T Y) C_vir^T - C_occ (X X^T + Y Y^T) C_occ^T;
  /// tr(P_s S) = 0 for each spin
  std::array<Matrix, 2> difference_density;
  /// with TDOptions::relaxed, else empty: the unrelaxed one plus the orbital relaxation (Z-vector), per spin. Its
  /// expectation value of a one-electron operator O is dw/dlambda for h -> h + lambda O (excited-state minus ground-state
  /// property: the dipole change is -sum_s tr(P_s r)).
  std::array<Matrix, 2> relaxed_difference_density;
};

struct TDResult {
  std::vector<ExcitedState> states;  ///< ascending in energy; fewer than nroots only when RPA roots were skipped
  std::size_t pairs = 0;             ///< occupied-virtual pairs of the problem (both spins for unrestricted)
  bool dense = false;                ///< the dense solver was used
  int iterations = 0;                ///< Davidson iterations (0 for dense)
  int products = 0;                  ///< trial matrices passed to response_products (Z-vector included)
  /// RPA roots with w^2 <= 1e-6 (imaginary or zero: an instability of the reference) below the returned ones, skipped
  /// as pyscf and occ do (warning printed at verbosity >= 1); the states are the next real ones
  std::size_t skipped = 0;
};

/// The lowest opt.nroots excited states of the converged reference `r` (the Result of this object's last run(); RHF,
/// RKS, UHF, UKS) with the J/K builders and grid of the SCF. Memory: the solver's vectors stay within half of
/// Options::memory_mb (response_products batches of at most 32 trials; Auto picks Davidson when the dense matrices,
/// 3 N^2 doubles for TDA and 5 N^2 for RPA, do not fit; the Davidson subspace is capped to fit).
/// A host J/K builder (SCF::set_jk_builder) serves pure functionals only: CIS, TDHF and hybrid TDA / RPA need
/// non-symmetric (TDA) or antisymmetric (RPA A - B) exchange products, which response_products refuses for it.
/// Throws std::invalid_argument for nroots < 1 or more
/// roots than pairs, triplet with an unrestricted reference, TDSolver::Dense or the smallest Davidson subspace over
/// that memory, and what response_products refuses (ROHF, a host J/K builder with exact exchange,
/// a perturbation with a non-zero second derivative, ...); std::runtime_error when Davidson or the Z-vector does not
/// converge, and for RPA when A - B is not positive definite (an instability of the reference: use TDA). RPA roots
/// with w^2 <= 1e-6 are skipped (TDResult::skipped), not refused.
TDResult tddft(SCF& scf, const Result& r, const TDOptions& opt = {});

/// Solves the Z-vector (coupled-perturbed HF / KS) equations sum_jb (A + B)_{ia,jb} Z_jb = rhs_ia for each right-hand
/// side, with (A + B)_{ia,jb} = d_ij d_ab (e_a - e_i) + c_i^T dF[c_j c_b^T + c_b c_j^T] c_a (the orbital Hessian of the
/// reference r; dF from response_products), by preconditioned conjugate gradients, all right-hand sides together.
/// rhs: nocc_s x nvir_s matrices in the MO basis of r, laid out as response_products' trials: Singlet / Triplet (restricted
/// reference) one matrix per right-hand side, the alpha part, with Z_beta = Z_alpha (Singlet) or -Z_alpha (Triplet);
/// Unrestricted two (alpha, beta). Returns Z in the same layout. The rotation x_ia applied to the orbitals,
/// c_i -> c_i + x c_a, changes the density by x (c_i c_a^T + c_a c_i^T) per spin, so for a right-hand side -dE/dx the
/// orbital-relaxation density is (C_occ Z C_vir^T + its transpose) / 2 per spin.
/// Converged when |residual| <= tol |rhs| for every right-hand side; std::runtime_error after max_iterations, and when
/// A + B is not positive definite along a search direction. Throws std::invalid_argument for a wrong matrix shape and
/// what response_products refuses.
std::vector<Matrix> z_vector(SCF& scf, const Result& r, std::span<const Matrix> rhs, ResponseSpin spin, double tol = 1e-9,
                             int max_iterations = 100);

}  // namespace dusk
