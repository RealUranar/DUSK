// Internal: second-order SCF by the trust-region augmented Hessian (TRAH, Helmich-Paris 2021), ported from
// NoSpherA2's SCF_solver (trah_step, trah_solve, hessian_vector) and occ's trust_radius_update.
//
// Orbitals C (nbf x nmo, C^T S C = 1) are rotated as C exp(K), K antisymmetric with K_ai = kappa_ai in the
// occupied-virtual block, by the Cayley transform (exactly orthonormal, equal to exp(K) to second order).
// kappa is flattened spin by spin, occupied index outer. Gradient g_ai = fac F_ai (fac 4 restricted, 2 per spin
// unrestricted) and H v = fac (F_vv V - V F_oo + C_v^T dF[dD] C_o), dD = C_v V C_o^T + transpose: the exact
// Hessian of E(kappa) at kappa = 0, also away from stationarity.
#pragma once

#include <limits>
#include <vector>

#include "scf/fock.hpp"

namespace dusk {

class Trah {
 public:
  /// nocc: occupied orbitals per stored spin (one entry restricted, two unrestricted)
  /// S (overlap) lets the preconditioner's memory follow the orbitals from one reference to the next; without it
  /// the memory is dropped at every new reference.
  /// rohf: Reference::RestrictedOpen, the two spin blocks share their orbitals and kappa holds the ROHF parameters
  /// (src/scf/rohf.hpp). WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET: read the warning there before touching it.
  Trah(FockModel& model, std::vector<int> nocc, double gradient_threshold, const Matrix* S = nullptr, bool rohf = false);

  /// Exact-minus-model Hessian products (the J/K and XC part H - H0) on an orthonormal set Q of directions, in the
  /// orbital coordinates of C: a low-rank correction to the model Hessian of the preconditioner. Kept across macro
  /// steps and, through SCF, across the runs of a scan (the part does not depend on the perturbation strengths).
  /// `trust`: the radius the run reached (NoSpherA2): consecutive runs solve nearly the same problem, and learning the
  /// radius again costs a rejected step per halving. recall() clamps it to [smallest, first] radius, so an easy run
  /// cannot set a hard one up for a fall; 0 = none.
  struct Memory {
    std::vector<std::vector<double>> Q, W;
    std::vector<Matrix> C;
    double trust = 0;
  };
  Memory memory() const { return {Q_, W_, Cq_, trust_}; }
  /// Options::trah_refine_steps: conjugate-gradient steps of precondition(refine = true); 0 = the diagonal alone
  void set_refine_steps(int n) { refine_steps_ = n; }
  void recall(Memory m);

  void reset();
  std::vector<double> gradient(const std::vector<Matrix>& C, const std::vector<Matrix>& F,
                               std::vector<double>* hdiag = nullptr, std::vector<Matrix>* Foo = nullptr,
                               std::vector<std::vector<double>>* eps = nullptr) const;
  std::vector<double> gradient(std::vector<double>& hdiag) const { return hdiag = hdiag_, g_; }  ///< of the reference
  std::vector<Matrix> rotate(const std::vector<Matrix>& C, const std::vector<double>& kappa) const;
  /// Point the Hessian is taken at: orbitals, their densities and the Fock matrices built from those.
  void set_reference(const std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F);
  /// TwoElectron::None: the cheap model Hessian (orbital-energy part and perturbation responses, no J/K
  /// build) that the preconditioner solves with. Model: that plus FockModel::model_response.
  /// Without `model`: only the two-electron part, H v = H0 v + that.
  enum class TwoElectron { None, Model, Full };
  std::vector<double> hessian_vector(const std::vector<double>& v, TwoElectron kind = TwoElectron::Full, bool model = true);

  /// x with (H - shift) x = r roughly, H with TwoElectron::Model at the reference. Only if FockModel::has_model(). With a
  /// symmetry x leaves the densities invariant (FockModel::invariant_step)
  std::vector<double> model_solve(const std::vector<double>& r, double shift = 0);

  enum class Outcome { Stepped, Rejected, GiveUp };
  /// One macro iteration at the orbitals C (densities D, Fock F, energy E built from them): judge the previous
  /// step (reject it if E rose beyond the noise: restore the perturbations, re-solve at the smaller radius) or
  /// take these orbitals as the new reference and solve for the next step. C becomes the trial orbitals;
  /// perturbations are saved before every trial. GiveUp: two rejections at the smallest radius, C is the last
  /// accepted orbitals and the caller goes back to DIIS. `floor`: a rise of the energy up to it is no rise.
  Outcome step(double E, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F, double floor = 0);
  /// Densities after the diagonal-preconditioned step from C, within the trust radius: the step to come, which the
  /// density convergence criteria judge under second order (no Fock build).
  std::vector<Matrix> preview(const std::vector<Matrix>& C, const std::vector<Matrix>& F) const;
  /// Lowest eigenvalue of the Hessian at the reference (Davidson, one response build per iteration).
  /// `converged` (if given) tells whether the residual fell below 1e-5 (or the subspace became invariant) within
  /// `max_products` Hessian products; false: the value is only a Ritz value (an upper bound of the eigenvalue).
  double lowest_eigenvalue(bool* converged = nullptr, int max_products = 60);

  struct Mode {
    double value = std::numeric_limits<double>::quiet_NaN(), residual = std::numeric_limits<double>::quiet_NaN();
    int products = 0;
    std::vector<double> vector;  ///< unit length, in the coordinates of kappa
  };
  /// Lowest eigenpair of the Hessian at the reference by Davidson (NoSpherA2's stability_analysis): `starts` vectors at
  /// the smallest diagonal elements, each with seeded noise of norm 1e-2 so that a symmetry of the start cannot hide
  /// the lowest mode, grown by the diagonal-preconditioned residual until it is below `tol` or after `max_products` products.
  /// With `saddle_stop` it also stops once the Ritz value is below -1e-4 with a residual below a quarter of its size:
  /// a Ritz value bounds the lowest eigenvalue from above, so that proves a saddle point.
  Mode lowest_mode(int starts, double tol, int max_products, bool saddle_stop);
  /// Energy and |gradient| of the current reference (the last accepted orbitals)
  double reference_energy() const { return Eref_; }
  double reference_gradient() const;
  /// Energy change the model predicted for the step last solved; false from stepped() before the first
  double predicted() const { return pred_; }
  bool stepped() const { return !kappa_.empty(); }

  int rejected = 0;

 private:
  void solve(bool extend);
  void remember(std::vector<double> b, std::vector<double> w);
  void orthonormalise();
  std::vector<double> learn(const std::vector<double>& b, std::vector<double> H0b);  ///< H b from H0 b; remembers b with (H - H0) b
  std::vector<double> model_product(const std::vector<double>& v, const Matrix& QW, std::vector<double>& H0v);
  /// the diagonal of the orbital part of the Hessian, fac (F_aa - F_ii), unfloored
  std::vector<double> diagonal() const;
  std::vector<double> rohf_hessian_vector(const std::vector<double>& v, bool two_electron, bool model);
  /// (H - shift)^-1 r by the diagonal; with `refine` and a perturbation response, improved by a few conjugate-
  /// gradient steps on the model Hessian (only where the terms were evaluated at the reference density)
  std::vector<double> precondition(const std::vector<double>& r, double shift, bool refine = false,
                                   std::vector<double>* H0x = nullptr);

  FockModel& model_;
  std::vector<int> nocc_;
  double fac_, gtol_;
  double trust_, Eref_ = 0, pred_ = 0;
  bool boundary_ = false, model_terms_ = true, rohf_ = false;
  int refine_steps_ = 10;
  int floored_ = 0;
  std::vector<Matrix> Cref_, Dref_, Fref_, Foo_;
  std::vector<std::vector<double>> eps_;  ///< diagonal of C^T F C per spin
  std::vector<double> g_, hdiag_, kappa_;
  std::vector<std::vector<double>> B_, HB_, H0B_;
  const Matrix* S_;
  std::vector<std::vector<double>> Q_, W_;
  std::vector<Matrix> Cq_;
};

}  // namespace dusk
