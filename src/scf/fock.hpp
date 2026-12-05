// Internal: the SCF energy functional E[D_alpha, D_beta] - one-electron, Coulomb, exact exchange, XC and the
// perturbation terms - with its first (Fock) and second (response) derivatives.
//
// Spin densities as in Wavefunction: unrestricted D[0], D[1]; restricted D[0] = alpha density. F[s] = dE/dD_s
// (restricted: F = 1/2 dE/dD_alpha, the usual closed-shell Fock matrix).
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "dft/xc.hpp"
#include "integrals/jk.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct Term {
  std::shared_ptr<Perturbation> p;
  double strength;
};

class FockModel {
 public:
  FockModel(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
            const Matrix& H, const std::vector<Term>& terms, bool unrestricted, JKCallback external_jk = {},
            const bite::Basis* hessian_aux = nullptr);

  /// Fock matrices and total energy (nuclear repulsion included) at D. J/K from D minus the density of the
  /// previous build unless `full`. Without `with_terms` the perturbations are left out (initial guesses).
  /// Cocc: occupied orbital blocks with D[s] = Cocc[s] Cocc[s]^T, or null; builders that prefer orbitals then
  /// rebuild J/K in full from them instead of incrementally (RI-K: rank nocc instead of up to 2 nocc).
  double build(const std::vector<Matrix>& D, bool full, std::vector<Matrix>& F,
               std::map<std::string, double>* parts = nullptr, bool with_terms = true,
               const std::vector<Matrix>* Cocc = nullptr);
  /// dF[s] = first-order change of F[s] at D for the spin-density change dD (symmetric): one J/K build of dD,
  /// the XC kernel, and strength * Perturbation::response of the total density change.
  /// With Options::hessian_df and a Hessian auxiliary basis (and exact main builders) the J/K part comes from the RI
  /// builders made for it (counted in responses_df), unless exact: Fock builds and energies never use them.
  /// xc_secant > 0: a meta-GGA XC kernel as the secant over D +- xc_secant dD (XC::response); others ignore it.
  /// Co, Y (both or neither): dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T, passed on to JKBuilder::build_response.
  void response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF, bool exact = false,
                double xc_secant = 0, const std::vector<Matrix>* Co = nullptr, const std::vector<Matrix>* Y = nullptr);
  /// Only the perturbation part of response(), added to dF (sized): no J/K build, not counted. False when no term
  /// has a response.
  bool term_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF) const;
  /// JKBuilder::release_response of every builder: called when a run's response products are done
  void release_response();
  void save_terms();
  void restore_terms();

  /// For the nuclear gradient: the XC object (null for HF) and the exact-exchange weights ax K(1/r) + bx K(erfc(omega r)/r)
  dft::XC* xc() { return xc_.get(); }
  double exchange_full() const { return ax_; }
  double exchange_short() const { return bx_; }
  double exchange_omega() const { return xc_ ? xc_->functional().omega : 0.0; }
  /// The builders of J and K(1/r), and of K(erfc(omega r)/r) (null without short-range exchange)
  JKBuilder* jk() { return jk_.get(); }
  JKBuilder* jk_short() { return jk_sr_.get(); }
  /// J/K come from the host callback of SCF::set_jk_builder (at most two densities per call, symmetric only)
  bool host_jk() const { return hooked_; }

  int builds = 0, responses = 0;  ///< Fock builds of densities and of trial density changes
  int responses_df = 0;           ///< of responses, those with the density-fitting builders of Options::hessian_df
  /// Handed to Perturbation::exact_evaluation before every evaluate(): false in DIIS and SOSCF iterations
  bool exact_terms = true;
  std::vector<double> term_energies;  ///< E_p of each term at the last build with terms

 private:
  const Matrix& H_;
  const std::vector<Term>& terms_;
  bool uhf_, hooked_ = false;
  double enuc_, ax_ = 1, bx_ = 0;
  std::unique_ptr<JKBuilder> jk_, jk_sr_;
  // Options::hessian_df: RI builders for response() only, made at the first response (a run without second order never pays)
  const bite::Basis* basis_;
  const bite::Basis* haux_;
  Options opt_;
  double omega_ = 0;
  std::unique_ptr<JKBuilder> hjk_, hjk_sr_;
  std::unique_ptr<dft::XC> xc_;
  std::vector<Matrix> Jacc_, Kacc_, KSacc_, Vxc_, Dbuilt_;
};

/// The Fock model of scf's last run(), for dusk/response.hpp; throws as response_products documents.
FockModel& response_model(SCF& scf, const Result& r);

}  // namespace dusk
