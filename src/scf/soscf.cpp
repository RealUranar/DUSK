#include "scf/soscf.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace dusk {
namespace {

constexpr std::size_t kMemory = 10;
constexpr double kNoise = 1e-8, kTrustFirst = 0.5;  // occ::qm::SecondOrderSettings, as in trah.cpp
constexpr double kProgress = 1e-7;                  // model steps: an energy fall that resets the patience
// model steps: a direction of negative curvature is walked on kFollow times as far each step (from the saddle of ferrocene+
// HF the gradient alone grew by 1.5 per step: 26 steps instead of 10)
constexpr double kFollow = 3;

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
  trust_ = kTrustFirst;
  shift_.clear();
  patience_it_ = rises_ = 0;
}

bool Soscf::learn(Vec y) {
  const double sy = dot(kappa_, y);
  if (!(sy > 1e-12 * std::sqrt(dot(kappa_, kappa_) * dot(y, y)))) return false;
  s_.push_back(kappa_), y_.push_back(std::move(y));
  if (s_.size() > kMemory) s_.pop_front(), y_.pop_front();
  return true;
}

// L-BFGS two-loop recursion, B_0 = diag(h) or the model Hessian
Vec Soscf::direction(const Vec& g, const Vec& h) {
  const std::size_t np = s_.size();
  Vec a(np), rho(np), q = g;
  for (double& x : q) x = -x;
  for (std::size_t i = np; i-- > 0;) {
    rho[i] = 1.0 / dot(y_[i], s_[i]);
    a[i] = rho[i] * dot(s_[i], q);
    for (std::size_t k = 0; k < q.size(); ++k) q[k] -= a[i] * y_[i][k];
  }
  Vec kappa(q.size());
  if (model_) kappa = trah_.model_solve(q);
  else for (std::size_t k = 0; k < q.size(); ++k) kappa[k] = q[k] / h[k];
  for (std::size_t i = 0; i < np; ++i) {
    const double b = a[i] - rho[i] * dot(y_[i], kappa);
    for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] += b * s_[i][k];
  }
  if (!(dot(kappa, g) < 0.0)) {  // not a descent direction: the diagonal step, history dropped
    for (std::size_t k = 0; k < kappa.size(); ++k) kappa[k] = -g[k] / h[k];
    s_.clear(), y_.clear();
  }
  return kappa;
}

Soscf::Outcome Soscf::step(double E, int it, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F, double slack) {
  const bool stepped = !kappa_.empty();
  const double noise = std::max(kNoise, 1e-10 * std::abs(E));
  const bool rise = stepped && E > E_ + noise + slack;
  if (rise && !model_) {
    if (rises_++ == 0) {  // halved once from the orbitals the step left
      for (double& k : kappa_) k *= 0.5;
      C = trah_.rotate(C_, kappa_);
      return Outcome::Halved;
    }
    C = C_;
    return Outcome::GiveUp;
  }
  const bool reference = model_ && !rise;
  if (reference) trah_.set_reference(C, D, F);
  Vec h, g = reference ? trah_.gradient(h) : trah_.gradient(C, F, &h), kappa, down;
  gnorm_ = std::sqrt(dot(g, g));
  if (const std::vector<Matrix> dF = std::exchange(shift_, {}); stepped && !dF.empty()) {
    const Vec dg = trah_.gradient(C, dF);
    for (std::size_t i = 0; i < dg.size(); ++i) g_[i] += dg[i];
  }
  if (stepped) {  // the curvature pair of the step just taken, if it has positive curvature
    Vec y = g;
    for (std::size_t i = 0; i < y.size(); ++i) y[i] -= g_[i];
    if (!learn(std::move(y)) && model_ && !rise) down = kappa_;
  }
  if (rise) {  // from the orbitals the step left, inside the minimum of the parabola through both energies and the slope
    if (++rises_ > kRises) {
      C = C_;
      return Outcome::GiveUp;
    }
    const double slope = dot(g_, kappa_);
    trust_ = std::clamp(-0.5 * slope / (E - E_ - slope), 0.1, 0.5) * std::sqrt(dot(kappa_, kappa_));
    kappa = direction(g_, h_);
  } else {
    if (!stepped || gnorm_ < 0.5 * patience_g_ || (model_ && E < E_ - kProgress)) patience_g_ = gnorm_, patience_it_ = it;
    else if (it - patience_it_ >= kPatience) return Outcome::GiveUp;  // C: the current, accepted orbitals
    if (rises_ == 0) trust_ = std::min(kTrustFirst, 2 * trust_);
    rises_ = 0;
    C_ = C, g_ = std::move(g), h_ = std::move(h), E_ = E;
    kappa = direction(g_, h_);
    for (std::size_t k = 0; k < down.size(); ++k) kappa[k] += kFollow * down[k];
  }
  const double kn = std::sqrt(dot(kappa, kappa));
  if (kn > trust_)
    for (double& k : kappa) k *= trust_ / kn;
  kappa_ = std::move(kappa);
  pred_ = 0.5 * dot(kappa_, g_);
  C = trah_.rotate(C_, kappa_);
  return rise ? Outcome::Halved : Outcome::Stepped;
}

}  // namespace dusk
