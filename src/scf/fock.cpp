#include "scf/fock.hpp"

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

#include <cctype>
#include <stdexcept>
#include <string>

namespace dusk {

FockModel::FockModel(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
                     const Matrix& H, const std::vector<Term>& terms, bool unrestricted, JKCallback external_jk,
                     const bite::Basis* hessian_aux)
    : H_(H), terms_(terms), uhf_(unrestricted), enuc_(mol.nuclear_repulsion()), basis_(&basis), haux_(nullptr), opt_(opt) {
  const bool hooked = (bool)external_jk;
  hooked_ = hooked;
  // redundant when the Fock builds are RI already: then the response uses them (a host J/K hook is never RI)
  if (opt.hessian_df && hessian_aux && (hooked || resolve_jk_method(basis, aux != nullptr, opt, 0.0) != JKMethod::RI))
    haux_ = hessian_aux;
  opt_.jk = JKMethod::RI;
  {
    Timer tm("jk_setup");
    if (hooked) {  // SCF::set_jk_builder replaces every builder; what it cannot express is refused
      if (opt.jk == JKMethod::RI)
        throw std::invalid_argument("set_jk_builder: Options::jk = RI is DUSK's own density fitting and bypasses the external builder");
      jk_ = make_callback_jk(std::move(external_jk), basis.nbf());
    } else {
      jk_ = make_jk(basis, aux, opt);
    }
  }
  // Kohn-Sham: exact exchange ax K(1/r) + bx K(erfc(omega r)/r), plus Vxc; HF is ax = 1
  std::string method_lc = opt.method;
  for (char& c : method_lc) c = (char)std::tolower((unsigned char)c);
  if (method_lc != "hf") {
    {
      Timer tm("xc_setup");  // grid_build is timed inside
      // shortcut: the AO cache gets a fixed quarter of memory_mb (RI-JK keeps B within the other three quarters, stored
      // integrals do not leave room for it); a budget shared with the J/K builder once both compete for memory
      xc_ = std::make_unique<dft::XC>(mol, basis, opt.method, opt.grid_level, opt.threads, opt.memory_mb / 4,
                                         opt.grid_radial_points, opt.nl_grid_level, opt.incremental_fock);
    }
    const dft::Functional& f = xc_->functional();
    ax_ = f.alpha, bx_ = f.beta;
    if (bx_ != 0 && hooked)
      throw std::invalid_argument("set_jk_builder: method '" + opt.method +
                                  "' has range-separated exact exchange, which needs a long-range K the external builder cannot give");
    if (bx_ != 0) {
      Timer tm("jk_setup");
      jk_sr_ = make_jk(basis, aux, opt, -f.omega);
      omega_ = -f.omega;
    }
  }
}

double FockModel::build(const std::vector<Matrix>& D, bool full, std::vector<Matrix>& F,
                        std::map<std::string, double>* parts, bool with_terms, const std::vector<Matrix>* Cocc) {
  const int ns = (int)D.size();
  const std::size_t n = H_.rows;
  const double w = uhf_ ? 1.0 : 2.0;  // restricted: the stored spin density stands for both spins
  const bool occ = Cocc && jk_->prefers_orbitals() && (!jk_sr_ || jk_sr_->prefers_orbitals());
  const bool xc_incremental = !full;  // the SCF's schedule of full rebuilds, whatever the J/K builder prefers
  full = full || occ;
  std::vector<Matrix> dd = D, J, K, KS;
  if (!full)
    for (int s = 0; s < ns; ++s) la::axpy(dd[s], -1.0, Dbuilt_[s]);
  {
    Timer tm("jk_build");
    if (occ) {
      jk_->build_occ(*Cocc, D, &J, ax_ != 0 ? &K : nullptr);
      if (jk_sr_) jk_sr_->build_occ(*Cocc, D, nullptr, &KS);
    } else {
      jk_->build(dd, &J, ax_ != 0 ? &K : nullptr);
      if (jk_sr_) jk_sr_->build(dd, nullptr, &KS);
    }
  }
  auto accumulate = [&](std::vector<Matrix>& acc, std::vector<Matrix>& part) {
    if (full) acc = std::move(part);
    else for (std::size_t s = 0; s < part.size(); ++s) la::axpy(acc[s], 1.0, part[s]);
  };
  accumulate(Jacc_, J);
  accumulate(Kacc_, K);
  accumulate(KSacc_, KS);
  Dbuilt_ = D;
  double exc = 0;
  if (xc_) {
    Timer tm("xc");
    exc = xc_->evaluate(D, Vxc_, xc_incremental);
  }
  Matrix Jt = Jacc_[0];
  if (uhf_) la::axpy(Jt, 1.0, Jacc_[1]); else la::axpy(Jt, 1.0, Jacc_[0]);
  F.assign(ns, Matrix());
  for (int s = 0; s < ns; ++s) {
    F[s] = H_;
    la::axpy(F[s], 1.0, Jt);
    if (ax_ != 0) la::axpy(F[s], -ax_, Kacc_[s]);
    if (jk_sr_) la::axpy(F[s], -bx_, KSacc_[s]);
    if (xc_) la::axpy(F[s], 1.0, Vxc_[s]);
  }
  ++builds;

  Matrix Dt = D[0];
  la::axpy(Dt, 1.0, D[uhf_ ? 1 : 0]);
  double e1 = 0, ex = 0;
  for (int s = 0; s < ns; ++s) {
    e1 += w * la::dot(D[s], H_);
    if (ax_ != 0) ex -= 0.5 * w * ax_ * la::dot(D[s], Kacc_[s]);
    if (jk_sr_) ex -= 0.5 * w * bx_ * la::dot(D[s], KSacc_[s]);
  }
  double epert = 0;
  if (with_terms) term_energies.clear();
  for (const auto& t : terms_) {
    if (!with_terms) break;
    Timer tm("perturbation_eval");
    Matrix Fp(n, n);
    t.p->exact_evaluation(exact_terms);
    term_energies.push_back(t.p->evaluate(Dt, Fp));
    epert += t.strength * term_energies.back();
    for (int s = 0; s < ns; ++s) la::axpy(F[s], t.strength, Fp);
  }
  const double ec = 0.5 * la::dot(Dt, Jt), E = enuc_ + e1 + ec + ex + exc + epert;
  if (parts)
    *parts = {{"nuclear", enuc_}, {"one_electron", e1}, {"coulomb", ec}, {"exchange", ex}, {"xc", exc}, {"perturbation", epert}};
  return E;
}

void FockModel::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF, bool exact,
                         double xc_secant, const std::vector<Matrix>* Co, const std::vector<Matrix>* Y) {
  const int ns = (int)D.size();
  // dD is symmetric (C_o kappa C_v^T + transpose), so the symmetric-density K of the JK builders applies
  std::vector<Matrix> J, K, KS, dV;
  const bool df = haux_ && !exact;
  if (df && !hjk_) {
    Timer tm("jk_setup");
    hjk_ = make_jk(*basis_, haux_, opt_);
    if (jk_sr_) hjk_sr_ = make_jk(*basis_, haux_, opt_, omega_);
  }
  {
    Timer tm("jk_build");
    if (Co && Y) (df ? hjk_ : jk_)->build_response(*Co, *Y, dD, &J, ax_ != 0 ? &K : nullptr);
    else (df ? hjk_ : jk_)->build(dD, &J, ax_ != 0 ? &K : nullptr);
    if (jk_sr_) (df ? hjk_sr_ : jk_sr_)->build(dD, nullptr, &KS);
  }
  if (df) ++responses_df;
  if (xc_) {
    Timer tm("xc_response");
    xc_->response(D, dD, dV, xc_secant);
  }
  Matrix Jt = J[0];
  la::axpy(Jt, 1.0, J[uhf_ ? 1 : 0]);
  dF.assign(ns, Jt);
  for (int s = 0; s < ns; ++s) {
    if (ax_ != 0) la::axpy(dF[s], -ax_, K[s]);
    if (jk_sr_) la::axpy(dF[s], -bx_, KS[s]);
    if (xc_) la::axpy(dF[s], 1.0, dV[s]);
  }
  ++responses;
  term_response(D, dD, dF);
}

bool FockModel::term_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF) const {
  if (terms_.empty()) return false;
  const std::size_t n = H_.rows;
  Matrix Dt = D[0], dDt = dD[0];
  la::axpy(Dt, 1.0, D[uhf_ ? 1 : 0]);
  la::axpy(dDt, 1.0, dD[uhf_ ? 1 : 0]);
  bool any = false;
  for (const auto& t : terms_) {
    Matrix F1(n, n);
    // false: no response available, the term counts as linear in D (zero second derivative)
    if (t.strength != 0 && t.p->response(Dt, dDt, F1)) {
      any = true;
      for (std::size_t s = 0; s < D.size(); ++s) la::axpy(dF[s], t.strength, F1);
    }
  }
  return any;
}

void FockModel::release_response() {
  for (JKBuilder* b : {jk_.get(), jk_sr_.get(), hjk_.get(), hjk_sr_.get()})
    if (b) b->release_response();
}

void FockModel::save_terms() {
  for (const auto& t : terms_) t.p->save();
}
void FockModel::restore_terms() {
  for (const auto& t : terms_) t.p->restore();
}

}  // namespace dusk
