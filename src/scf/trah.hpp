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

namespace molscf {

class Trah {
 public:
  /// nocc: occupied orbitals per stored spin (one entry restricted, two unrestricted)
  Trah(FockModel& model, std::vector<int> nocc, double gradient_threshold);

  void reset();
  std::vector<double> gradient(const std::vector<Matrix>& C, const std::vector<Matrix>& F,
                               std::vector<double>* hdiag = nullptr) const;
  std::vector<Matrix> rotate(const std::vector<Matrix>& C, const std::vector<double>& kappa) const;
  /// Point the Hessian is taken at: orbitals, their densities and the Fock matrices built from those.
  void set_reference(const std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F);
  std::vector<double> hessian_vector(const std::vector<double>& v);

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
  std::vector<double> precondition(const std::vector<double>& r, double shift) const;

  FockModel& model_;
  std::vector<int> nocc_;
  double fac_, gtol_;
  double trust_, Eref_ = 0, pred_ = 0;
  bool boundary_ = false;
  int floored_ = 0;
  std::vector<Matrix> Cref_, Dref_, Foo_, Fvv_;
  std::vector<double> g_, hdiag_, kappa_;
  std::vector<std::vector<double>> B_, HB_;
};

}  // namespace molscf
