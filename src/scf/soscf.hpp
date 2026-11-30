// Internal: quasi-Newton SCF steps on the orbital rotations (SOSCF), ported from NoSpherA2's SCF_solver::soscf_step.
//
// kappa = -B^-1 g with B^-1 from L-BFGS over the last kMemory steps, seeded with the diagonal of the orbital Hessian
// (Trah::gradient), |kappa| at most the first trust radius of TRAH, one Fock build per step. Every step adds its curvature
// pair, also a step that raised the energy beyond the noise: that one is then retried from the orbitals it left with the
// pair learned; a second rise in a row, or a gradient not halved in kPatience steps, gives up and hands back the orbitals
// of the last accepted step. Orbitals rotate as in TRAH (Cayley).
#pragma once

#include <deque>
#include <vector>

#include "scf/trah.hpp"

namespace dusk {

class Soscf {
 public:
  explicit Soscf(const Trah& trah) : trah_(trah) {}

  void reset();
  enum class Outcome { Stepped, Halved, GiveUp };
  /// At the orbitals C with their Fock matrices F and energy E (built from C): judge the last step, then take the next
  /// one; C becomes the trial orbitals. GiveUp: C is the last accepted orbitals. `it` counts the SCF iterations.
  Outcome step(double E, int it, std::vector<Matrix>& C, const std::vector<Matrix>& F);
  double last_gradient() const { return gnorm_; }

 private:
  static constexpr int kMemory = 10, kPatience = 8;
  const Trah& trah_;
  std::deque<std::vector<double>> s_, y_;
  std::vector<double> g_, h_, kappa_;  ///< gradient and diagonal seed at the accepted point, the step taken from it
  std::vector<Matrix> C_;
  double E_ = 0, gnorm_ = 0, patience_g_ = 0;
  int patience_it_ = 0, rises_ = 0;
};

}  // namespace dusk
