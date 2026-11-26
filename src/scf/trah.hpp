// Internal: second-order SCF by the trust-region augmented Hessian (TRAH, Helmich-Paris 2021), ported from
// NoSpherA2's SCF_solver (trah_step, trah_solve, hessian_vector) and occ's trust_radius_update.
//
// Orbitals C (nbf x nmo, C^T S C = 1) are rotated as C exp(K), K antisymmetric with K_ai = kappa_ai in the
// occupied-virtual block, by the Cayley transform (exactly orthonormal, equal to exp(K) to second order).
// kappa is flattened spin by spin, occupied index outer. Gradient g_ai = fac F_ai (fac 4 restricted, 2 per spin
// unrestricted) and H v = fac (F_vv V - V F_oo + C_v^T dF[dD] C_o), dD = C_v V C_o^T + transpose: the exact
// Hessian of E(kappa) at kappa = 0, also away from stationarity.
#pragma once

#include <vector>

#include "scf/fock.hpp"

namespace dusk {

class Trah {
 public:
  /// nocc: occupied orbitals per stored spin (one entry restricted, two unrestricted)
  /// S (overlap) lets the preconditioner's memory follow the orbitals from one reference to the next; without it
  /// the memory is dropped at every new reference.
  Trah(FockModel& model, std::vector<int> nocc, double gradient_threshold, const Matrix* S = nullptr);

  /// Exact-minus-model Hessian products (the J/K and XC part H - H0) on an orthonormal set Q of directions, in the
  /// orbital coordinates of C: a low-rank correction to the model Hessian of the preconditioner. Kept across macro
  /// steps and, through SCF, across the runs of a scan (the part does not depend on the perturbation strengths).
  struct Memory {
    std::vector<std::vector<double>> Q, W;
    std::vector<Matrix> C;
  };
  Memory memory() const { return {Q_, W_, Cq_}; }
  void recall(Memory m) { Q_ = std::move(m.Q), W_ = std::move(m.W), Cq_ = std::move(m.C); }

  void reset();
  std::vector<double> gradient(const std::vector<Matrix>& C, const std::vector<Matrix>& F,
                               std::vector<double>* hdiag = nullptr) const;
  std::vector<Matrix> rotate(const std::vector<Matrix>& C, const std::vector<double>& kappa) const;
  /// Point the Hessian is taken at: orbitals, their densities and the Fock matrices built from those.
  void set_reference(const std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F);
  /// Without `two_electron`: the cheap model Hessian (orbital-energy part and perturbation responses, no J/K
  /// build) that the preconditioner solves with.
  std::vector<double> hessian_vector(const std::vector<double>& v, bool two_electron = true);

  enum class Outcome { Stepped, Rejected, GiveUp };
  /// One macro iteration at the orbitals C (densities D, Fock F, energy E built from them): judge the previous
  /// step (reject it if E rose beyond the noise: restore the perturbations, re-solve at the smaller radius) or
  /// take these orbitals as the new reference and solve for the next step. C becomes the trial orbitals;
  /// perturbations are saved before every trial. GiveUp: two rejections at the smallest radius, C is the last
  /// accepted orbitals and the caller goes back to DIIS.
  Outcome step(double E, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F);
  /// Densities after the diagonal-preconditioned step from C, within the trust radius: the step to come, which the
  /// density convergence criteria judge under second order (no Fock build).
  std::vector<Matrix> preview(const std::vector<Matrix>& C, const std::vector<Matrix>& F) const;
  /// Lowest eigenvalue of the Hessian at the reference (Davidson, one response build per iteration).
  double lowest_eigenvalue();

  int rejected = 0;

 private:
  void solve(bool extend);
  void remember(std::vector<double> b, std::vector<double> w);
  void orthonormalise();
  void learn(const std::vector<double>& b, const std::vector<double>& Hb);  ///< remember b with Hb - H0 b
  std::vector<double> model_product(const std::vector<double>& v, const Matrix& QW);
  /// (H - shift)^-1 r by the diagonal; with `refine` and a perturbation response, improved by a few conjugate-
  /// gradient steps on the model Hessian (only where the terms were evaluated at the reference density)
  std::vector<double> precondition(const std::vector<double>& r, double shift, bool refine = false);

  FockModel& model_;
  std::vector<int> nocc_;
  double fac_, gtol_;
  double trust_, Eref_ = 0, pred_ = 0;
  bool boundary_ = false, model_terms_ = true;
  int floored_ = 0;
  std::vector<Matrix> Cref_, Dref_, Foo_, Fvv_;
  std::vector<double> g_, hdiag_, kappa_;
  std::vector<std::vector<double>> B_, HB_;
  const Matrix* S_;
  std::vector<std::vector<double>> Q_, W_;
  std::vector<Matrix> Cq_;
};

}  // namespace dusk
