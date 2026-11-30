#include "scf/soscf.hpp"

#include <algorithm>
#include <cmath>

namespace dusk {
namespace {

constexpr double kNoise = 1e-8, kTrustFirst = 0.5;  // occ::qm::SecondOrderSettings, as in trah.cpp

using Vec = std::vector<double>;
double dot(const Vec& a, const Vec& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

}  // namespace

void Soscf::reset() {
  s_.clear(), y_.clear(), g_.clear(), h_.clear(), kappa_.clear(), C_.clear();
  E_ = gnorm_ = patience_g_ = 0;
  patience_it_ = rises_ = 0;
}

Soscf::Outcome Soscf::step(double E, int it, std::vector<Matrix>& C, const std::vector<Matrix>& F) {
  const bool stepped = !kappa_.empty();
  const double noise = std::max(kNoise, 1e-10 * std::abs(E));
  Vec h;
  Vec g = trah_.gradient(C, F, &h);
  // the curvature pair of the step just taken, whether the energy rose or not: the gradient at a rejected point measures
  // the curvature the diagonal seed misses along that step (the two-electron part, large for a small gap)
  if (stepped) {
    Vec y = g;
    for (std::size_t i = 0; i < y.size(); ++i) y[i] -= g_[i];
    const double sy = dot(kappa_, y);
    if (sy > 1e-12 * std::sqrt(dot(kappa_, kappa_) * dot(y, y))) {
      s_.push_back(kappa_), y_.push_back(std::move(y));
      if (s_.size() > kMemory) s_.pop_front(), y_.pop_front();
    }
  }
  if (stepped && E > E_ + noise) {
    // rejected: back to the orbitals the step left and a new step from there with the pair just learned (NoSpherA2 halved
    // the same step instead and dropped what the rejected point measured). A second rise in a row gives up
    if (rises_++ > 0) {
      C = C_;
      return Outcome::GiveUp;
    }
    C = C_, g = g_, h = h_;
  } else
    rises_ = 0;
  gnorm_ = std::sqrt(dot(g, g));
  if (!stepped || gnorm_ < 0.5 * patience_g_) patience_g_ = gnorm_, patience_it_ = it;
  else if (it - patience_it_ >= kPatience) return Outcome::GiveUp;  // C: the current, accepted orbitals
  // L-BFGS two-loop recursion, B_0 = diag(h)
  const std::size_t np = s_.size();
  Vec a(np), rho(np), q = g;
  for (double& x : q) x = -x;
  for (std::size_t i = np; i-- > 0;) {
    rho[i] = 1.0 / dot(y_[i], s_[i]);
    a[i] = rho[i] * dot(s_[i], q);
    for (std::size_t k = 0; k < q.size(); ++k) q[k] -= a[i] * y_[i][k];
  }
  Vec kappa(q.size());
  for (std::size_t k = 0; k < q.size(); ++k) kappa[k] = q[k] / h[k];
  for (std::size_t i = 0; i < np; ++i) {
    const double b = a[i] - rho[i] * dot(y_[i], kappa);
    for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] += b * s_[i][k];
  }
  if (!(dot(kappa, g) < 0.0)) {  // not a descent direction: the diagonal step, history dropped
    for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] = -g[k] / h[k];
    s_.clear(), y_.clear();
  }
  const double kn = std::sqrt(dot(kappa, kappa));
  if (kn > kTrustFirst)
    for (double& k : kappa) k *= kTrustFirst / kn;
  const bool retry = rises_ > 0;
  if (!retry) C_ = C, g_ = g, h_ = h, E_ = E;  // a retry keeps the accepted point it starts from
  kappa_ = std::move(kappa);
  C = trah_.rotate(C_, kappa_);
  return retry ? Outcome::Halved : Outcome::Stepped;
}

}  // namespace dusk
