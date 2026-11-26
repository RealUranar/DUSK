#include "integrals/jk.hpp"
#include "integrals/jk_builders.hpp"

#include <cstdlib>
#include <stdexcept>

#include <gtoint/drivers.hpp>
#include <gtoint/fock.hpp>

namespace molscf {
namespace {

gtoint::ExecOptions exec(const Options& opt) {
  gtoint::ExecOptions e;
  e.nthreads = opt.threads;
  e.screening.threshold = opt.integral_threshold;
  return e;
}

Matrix wrap(const gtoint::Basis& b, std::vector<double> v) {
  Matrix m(b.nbf(), b.nbf());
  m.a = std::move(v);
  return m;
}

class DirectJK final : public JKBuilder {
 public:
  DirectJK(const gtoint::Basis& basis, const Options& opt, double omega) : basis_(basis), exec_(exec(opt)) {
    exec_.omega = omega;
  }

  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override {
    const std::size_t n = basis_.nbf(), nd = D.size(), nn = n * n;
    std::vector<double> d(nd * nn), j(J ? nd * nn : 0), k(K ? nd * nn : 0);
    for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * nn);
    gtoint::build_jk(basis_, nd, d.data(), J ? j.data() : nullptr, K ? k.data() : nullptr, exec_);
    auto split = [&](const std::vector<double>& v, std::vector<Matrix>& out) {
      out.assign(nd, Matrix(n, n));
      for (std::size_t s = 0; s < nd; ++s) std::copy(v.begin() + s * nn, v.begin() + (s + 1) * nn, out[s].a.begin());
    };
    if (J) split(j, *J);
    if (K) split(k, *K);
  }

 private:
  const gtoint::Basis& basis_;
  gtoint::ExecOptions exec_;
};

}  // namespace

OneElectron one_electron(const gtoint::Basis& basis, std::span<const gtoint::PointCharge> nuclei, const Options& opt) {
  const auto e = exec(opt);
  return {wrap(basis, gtoint::overlap(basis, e)), wrap(basis, gtoint::kinetic(basis, e)),
          wrap(basis, gtoint::nuclear(basis, nuclei, e))};
}

std::unique_ptr<JKBuilder> make_jk(const gtoint::Basis& basis, const gtoint::Basis* aux, const Options& opt,
                                   double omega) {
  const JKMethod m = resolve_jk_method(basis.nbf(), aux != nullptr, opt);
  if (m == JKMethod::RI && !aux) throw std::invalid_argument("JKMethod::RI needs an auxiliary basis: call SCF::set_aux_basis");
  // shortcut: single-precision B only through the environment (MOLSCF_RI_SINGLE=1), for measuring its error;
  // make it an option if it is ever enabled by default
  if (m == JKMethod::RI)
    return std::make_unique<RIBuilder>(basis, *aux, opt, omega, std::make_unique<DirectJK>(basis, opt, omega),
                                       std::getenv("MOLSCF_RI_SINGLE") != nullptr);
  // shortcut: range-separated K is integral-direct unless RI (the stored tensor is for 1/r only)
  if (omega != 0.0) return std::make_unique<DirectJK>(basis, opt, omega);
  if (m == JKMethod::Stored) return std::make_unique<StoredJK>(basis, opt);
  return std::make_unique<DirectJK>(basis, opt, 0.0);
}

}  // namespace molscf
