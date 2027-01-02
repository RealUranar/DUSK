// Internal: quasi-Newton SCF steps on the orbital rotations (SOSCF), ported from NoSpherA2's SCF_solver::soscf_step.
//
// kappa = -B^-1 g with B^-1 from L-BFGS over the last 10 steps, seeded with the diagonal of the orbital Hessian
// (Trah::gradient), |kappa| at most the first trust radius of TRAH, one Fock build per step. A step that raises the
// energy beyond the noise is halved once from the orbitals it left; a second rise, or a gradient not halved in
// kPatience steps, gives up and hands back the orbitals of the last accepted step. Orbitals rotate as in TRAH (Cayley).
//
// With set_model(true) the seed is the inverse of a model Hessian (Trah::model_solve; after doi:10.1021/acs.jpclett.2c03698
// and arXiv:2612.42158) and the steps are safeguarded for hard cases: a rise shrinks the trust radius and its gradient
// is one more curvature pair, up to kRises times in a row; a step that found negative curvature is followed further,
// away from a saddle point; a falling energy counts as progress.
#pragma once

#include <deque>
#include <vector>

#include "scf/trah.hpp"

namespace dusk {

class Soscf {
 public:
  explicit Soscf(Trah& trah) : trah_(trah) {}

  void set_model(bool on) { model_ = on; }
  bool model() const { return model_; }
  void reset();
  enum class Outcome { Stepped, Halved, GiveUp };
  /// At the orbitals C with their densities D, Fock matrices F and energy E (built from C): judge the last step, then take
  /// the next one; C becomes the trial orbitals. GiveUp: C is the last accepted orbitals. `it` counts the SCF iterations.
  /// `slack`: a rise up to it is the error of a single-precision build.
  Outcome step(double E, int it, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F, double slack = 0);
  /// The next energy and Fock matrices are of another grid, higher by dE and dF there
  void rebase(double dE, const std::vector<Matrix>& dF) { E_ += dE, shift_ = dF; }
  /// The next energy and Fock matrices come from a full build after difference builds and do not compare with the last ones:
  /// no judgement of the last step and no curvature pair from it
  void renewed() { kappa_.clear(), rises_ = 0; }
  /// Energy change of the last step taken by its slope alone, slope / 2
  double predicted() const { return pred_; }

 private:
  static constexpr int kPatience = 8, kRises = 4;
  bool learn(std::vector<double> y);  ///< the curvature pair (kappa_, y); false: no positive curvature
  std::vector<double> direction(const std::vector<double>& g, const std::vector<double>& h);
  Trah& trah_;
  bool model_ = false;
  std::deque<std::vector<double>> s_, y_;
  std::vector<double> g_, h_, kappa_;
  std::vector<Matrix> C_, shift_;
  double E_ = 0, pred_ = 0, gnorm_ = 0, patience_g_ = 0, trust_ = 0;
  int patience_it_ = 0, rises_ = 0;
};

}  // namespace dusk
