#include <algorithm>

#include "integrals/jk_builders.hpp"

namespace molscf {
namespace {

gtoint::FitOptions fit_options(const Options& opt) {
  gtoint::FitOptions f;
  f.exec.nthreads = opt.threads;
  f.exec.screening.threshold = opt.integral_threshold;
  return f;
}

}  // namespace

RIJBuilder::RIJBuilder(const gtoint::Basis& basis, const gtoint::Basis& aux, const Options& opt,
                       std::unique_ptr<JKBuilder> exact)
    : basis_(basis), fitter_(aux, fit_options(opt)), exact_(std::move(exact)) {}

void RIJBuilder::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = basis_.nbf(), nd = D.size(), nn = n * n;
  if (J) {
    std::vector<double> d(nd * nn), j(nd * nn);
    for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * nn);
    fitter_.coulomb_matrix(basis_, nd, d.data(), j.data());
    J->assign(nd, Matrix(n, n));
    for (std::size_t s = 0; s < nd; ++s) std::copy(j.begin() + s * nn, j.begin() + (s + 1) * nn, (*J)[s].a.begin());
  }
  // shortcut: exact four-centre K (RI-K needs gtoint's fitted three-index tensor, not delivered yet); replace this
  // call by the fitted contraction here when it exists, make_jk and callers stay as they are
  if (K) exact_->build(D, nullptr, K);
}

}  // namespace molscf
