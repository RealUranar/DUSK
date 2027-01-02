// Internal: the SCF energy functional E[D_alpha, D_beta] - one-electron, Coulomb, exact exchange, XC and the
// perturbation terms - with its first (Fock) and second (response) derivatives.
//
// Spin densities as in Wavefunction: unrestricted D[0], D[1]; restricted D[0] = alpha density. F[s] = dE/dD_s
// (restricted: F = 1/2 dE/dD_alpha, the usual closed-shell Fock matrix).
#pragma once

#include <omp.h>

#include <map>
#include <memory>
#include <string>
#include <vector>

#include <bite/point_potential.hpp>

#include "dft/xc.hpp"
#include "integrals/jk.hpp"
#include "dusk/scf.hpp"

namespace dusk {

class BasisSymmetry;
class SymmetryGroup;
class CosxBuilder;
class RIBuilder;
/// Largest |D - average(D)| of a spin density that still counts as invariant under the symmetry group
inline constexpr double kDensityAsymmetry = 1e-6;

struct Term {
  std::shared_ptr<Perturbation> p;
  double strength;
  bool solvent = false;  ///< the PCM term of Options::solvent: energy into parts["solvent"], not into term_energies
};

class FockModel {
 public:
  /// symmetric: the runs will have a symmetry, so the XC object and the COSX builders are made on first use (an
  /// ordinary symmetric run then never makes the ones of the whole grid).
  FockModel(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
            const Matrix& H, const std::vector<Term>& terms, bool unrestricted, JKCallback external_jk = {},
            const bite::Basis* hessian_aux = nullptr, bool symmetric = false);
  ~FockModel();

  /// Fock matrices and total energy (nuclear repulsion included) at D. J/K from D minus the density of the
  /// previous build unless `full`. Without `with_terms` the perturbations are left out (initial guesses).
  /// Cocc: occupied orbital blocks with D[s] = Cocc[s] Cocc[s]^T, or null; builders that prefer orbitals then
  /// rebuild J/K in full from them instead of incrementally (RI-K: rank nocc instead of up to 2 nocc).
  /// mix > 0 (a damped step): D[s] = (1 - mix) Cocc[s] Cocc[s]^T + mix x the density of the last build; J/K, linear in D, then
  /// come from the orbitals and the last J/K, where a factor of D has the rank of the damping's whole history.
  double build(const std::vector<Matrix>& D, bool full, std::vector<Matrix>& F,
               std::map<std::string, double>* parts = nullptr, bool with_terms = true,
               const std::vector<Matrix>* Cocc = nullptr, double mix = 0);
  /// Symmetry of the Fock matrices (null: off): build() replaces every F[s] by its group average when every D[s] is
  /// invariant to kDensityAsymmetry, and leaves all of them plain otherwise. With the group `g` of `s`, build() takes
  /// XC and COSX K of such densities from the unique atoms' grids, and so does response() while symmetric_response is
  /// on and every dD is invariant too. Those reduced objects are kept until a build or response takes the reduced
  /// quadratures of another group; setting a group builds nothing.
  void set_symmetry(std::shared_ptr<const BasisSymmetry> s, std::shared_ptr<const SymmetryGroup> g = nullptr);
  /// The part of the occupied-virtual rotation X = Cv kappa Co^T (nbf x nbf, contravariant like D) within the invariant
  /// densities, for the steps of the model Hessian, whose single-precision products leave rounding noise outside them.
  /// Nothing without symmetric_steps().
  void invariant_step(Matrix& X) const;
  bool symmetric_steps() const { return sym_ && symmetric_response; }
  /// Whether the Fock builds of a run with the group `run` (null: none) used the reduced quadratures: the argument of
  /// jk(), jk_short() and xc() for that run's gradient.
  /// Throws std::logic_error if the reduced objects are another group's (or no build took them).
  bool reduced_run(const SymmetryGroup* run) const;
  /// An XC object or COSX builder of the whole grid, or (with a symmetry) a whole stored J/K builder, has been made (tests)
  bool made_full_objects() const;
  static inline bool reduced_quadratures = true;  ///< false: every build from the whole grid (tests)
  bool averaged = false;  ///< the last build() was averaged
  int reduced_setups = 0;  ///< XC objects and COSX builders made for the unique atoms (tests)
  /// response() and term_response() average dF too (only with a symmetry): for steps within the invariant densities.
  /// Off for searches of the full space.
  bool symmetric_response = false;
  /// dF[s] = first-order change of F[s] at D for the spin-density change dD (symmetric): one J/K build of dD,
  /// the XC kernel, and strength * Perturbation::response of the total density change.
  /// With Options::hessian_df and a Hessian auxiliary basis (and exact main builders) the J/K part comes from the RI
  /// builders made for it (counted in responses_df), with Options::hessian_threshold and integral-direct main builders
  /// from direct ones at that threshold, unless exact: Fock builds and energies never use either.
  /// xc_secant > 0: a meta-GGA XC kernel as the secant over D +- xc_secant dD (XC::response); others ignore it.
  /// Co, Y (both or neither): dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T, passed on to JKBuilder::build_response.
  /// Without `terms` the perturbations are left out (term_response adds them).
  void response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF, bool exact = false,
                double xc_secant = 0, const std::vector<Matrix>* Co = nullptr, const std::vector<Matrix>* Y = nullptr, bool terms = true);
  /// The J/K part of response() with a minimal auxiliary basis for J (an s and a p function per valence shell, exponents from
  /// atomic radii: the "ris" model, doi:10.1021/acs.jpclett.2c03698) and zero differential overlap for K (and for J where
  /// memory_mb does not hold the tensor), no XC kernel. A model Hessian for preconditioning at about a hundredth of the cost of
  /// response(). dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T, dFCo[s] = dF[s] Co[s]. Only if has_model().
  void model_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD, std::vector<Matrix>& dFCo);
  const Matrix* orthogonaliser = nullptr;  ///< the canonical one of the run, for model_response (null: it makes its own)
  /// False with perturbations other than the solvent (their response is not in the model) and for ROHF
  bool has_model() const { return plan_.model > 0 && solvent_only(); }  // terms may have been added since
  /// G[s] = dF[s] Co[s] (nbf x nocc_s), the occupied-virtual elements of response()'s dF being G^T C_v, at the cost of K in
  /// the occupied columns only (JKBuilder::exchange_occupied; Y as there, or null). low: K in single precision; coarse: the
  /// XC kernel on the grid of Options::xc_coarse_level. False when the builders do not support it, the kernel is a finite
  /// difference or a perturbation other than the solvent has a response: nothing done, use response_products.
  bool occupied_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, const std::vector<Matrix>& Co,
                         const std::vector<Matrix>* Y, bool low, bool coarse, std::vector<Matrix>& G);
  /// Only the perturbation part of response(), added to dF (sized): no J/K build, not counted. False when no term
  /// has a response. with_solvent = false leaves out the term of Options::solvent (response_products adds it to J).
  bool term_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF,
                     bool with_solvent = true) const;
  /// The response of the Options::solvent term alone to the total density change dDt (Dt: the total density), added
  /// to F1 (sized): the equilibrium reaction field, the same for both spins. False without a solvent.
  bool solvent_response(const Matrix& Dt, const Matrix& dDt, Matrix& F1) const;
  bool has_solvent() const {
    for (const Term& t : terms_)
      if (t.solvent) return true;
    return false;
  }
  /// JKBuilder::release_response of every builder: called when a run's response products are done
  void release_response();
  /// The first step's line search: J/K of the density Dn = Co Co^T (full, from orbitals), dF = the change of F from the density
  /// D of the last full build to Dn with the XC kernel at D. mix_step(lambda, Dm) then makes the J/K of Dm = D + lambda
  /// (Dn - D), which are linear in the density, the ones the next build at Dm uses. False: not possible, nothing done.
  bool step_response(const std::vector<Matrix>& D, const std::vector<Matrix>& Dn, const std::vector<Matrix>& Co,
                     std::vector<Matrix>& dF, double xc_secant);
  void mix_step(double lambda, const std::vector<Matrix>& Dm);
  /// K(1/r) at D, the density of the last build, in full from the final COSX grid in place of the accumulated one: F
  /// corrected, shift = its change, the change of the energy returned.
  double final_exchange(const std::vector<Matrix>& D, std::vector<Matrix>& F, std::vector<Matrix>& shift);
  void save_terms();
  void restore_terms();

  /// For the nuclear gradient: the XC object (null for HF) and the exact-exchange weights ax K(1/r) +
  /// bx K(erfc(omega r)/r).
  /// xc(), jk() and jk_short() are those of the whole grid; with reduced,
  /// those of the unique atoms: the XC object, a COSX builder (with an auxiliary basis its RI-J too), an RI builder
  /// of the unique auxiliary shells (the whole one when that does not pay or fit) and an exact J/K builder of the unique
  /// shell quartets (the whole one with a host callback, eri_file or integrals on disk; docs/symmetry.md), also as the J
  /// of a COSX builder without an auxiliary basis. Every other builder is the same one. Made on first use.
  /// A reduced and a whole RI or stored builder that do not fit the memory plan together (Kohn-Sham: always, COSX's J too): the
  /// other kind is freed first, so a pointer from jk() / jk_short() holds until the next call of the other kind.
  dft::XC* xc(bool reduced = false);
  int threads() const { return opt_.threads > 0 ? opt_.threads : omp_get_max_threads(); }
  bool has_xc() const { return ks_; }
  const dft::Functional& functional() const { return fun_; }  ///< only with has_xc()
  double exchange_full() const { return ax_; }
  /// 0 with Options::ri_rsh_one_tensor and with COSX, where the K of jk() has both ranges (RIBuilder::short_range, KOperator)
  double exchange_short() const { return short_range() ? bx_ : 0; }
  double exchange_omega() const { return ks_ ? fun_.omega : 0.0; }
  /// The builders of J and K(1/r), and of K(erfc(omega r)/r) (null without short-range exchange, and with
  /// Options::ri_rsh_one_tensor)
  JKBuilder* jk(bool reduced = false);
  JKBuilder* jk_short(bool reduced = false);
  /// jk()->prefers_orbitals(), without making an RI builder
  bool prefers_orbitals() { return ri_ || (!exact_ && jk()->prefers_orbitals()); }
  /// J/K are DUSK's four-index ones (direct, stored or on disk)
  bool exact_jk() const { return exact_; }
  /// Off (tests only): symmetric runs take the whole RI builders
  inline static bool reduced_ri = true;
  /// Off (tests only): symmetric runs take the whole exact J/K builders
  inline static bool reduced_exact = true;
  /// Off (tests only): RI-J that is not in core takes all shell pairs for invariant densities too
  inline static bool direct_ri_j = true;
  /// J/K come from the host callback of SCF::set_jk_builder (at most two densities per call, symmetric only)
  bool host_jk() const { return hooked_; }

  /// How Options::memory_mb is shared in the SCF stage (bytes; the constructor's plan, see docs/user-guide.md "Memory
  /// of the SCF"): the J/K builders within 3/4 of it (jk first, jk_sr from what jk leaves, response = B Co of the
  /// factored RI-K products if it still fits, reserved = the 3/4 less what these hold between builds, for the
  /// Options::hessian_df builders; 0 when their tensor does not fit it and the option is dropped),
  /// scf = an estimate of the SCF's own matrices (DIIS pairs, accumulated J/K/Vxc, orbitals), xc = what is left for the
  /// XC object (its work scratch, Vxc buffers, incremental state and AO cache; its buffers may exceed a budget below
  /// about 64 MB, and its work scratch is kept whatever the budget).
  struct MemoryPlan {
    double total = 0, jk = 0, jk_sr = 0, response = 0, reserved = 0, scf = 0, model = 0, xc = 0, store = 0;
  };
  const MemoryPlan& memory_plan() const { return plan_; }
  double reduced_jk_bytes() const;  ///< held by reduced RI and exact builders, not in the plan

  int builds = 0, responses = 0;  ///< Fock builds of densities and of trial density changes
  int responses_df = 0;           ///< of responses, those with the density-fitting builders of Options::hessian_df
  /// Handed to Perturbation::exact_evaluation before every evaluate(): false in DIIS and SOSCF iterations
  bool exact_terms = true;
  /// Asks the K(1/r) builder for single-precision K in the next build() (JKBuilder::set_low_precision; the SCF's early
  /// DIIS iterations, Options::ri_mixed_precision). The next build without it is a full one. last_low: the last build used it.
  bool low_precision_k = false, last_low = false;
  /// After final_exchange: K of the density changes from the coarse COSX grid in the builds that are not full. The two
  /// grids differ by at most 1e-3 of K, so by 1e-7 for the changes left (100 atoms from commutator 3e-4 on: 6e-7 in the
  /// converged commutator, 1e-7 Eh).
  bool coarse_differences = false;
  /// Asks the K(1/r) builder for Options::ri_occ_k_from in the next build() from occupied orbitals; last_occ: it was used
  bool occ_only_k = false, last_occ = false;
  /// Single-precision RI-K in response() unless exact (Options::ri_mixed_precision). A Hessian product only shapes the
  /// next step: gradient, energy and the convergence test come from double-precision Fock builds
  bool low_precision_response = false;
  /// SCF::set_fock_projector
  std::function<void(std::vector<Matrix>&)> project;
  /// Vxc and its response from the grid of Options::xc_coarse_level while set; the first build without it drops that grid
  bool coarse_xc = false;
  /// The XC kernel of Hessian products (response() without exact) from that grid as well, whatever grid the Fock builds use:
  /// the steps are inexact Newton steps, their gradient is not touched
  bool coarse_response = false;
  /// The next build (coarse_xc set) evaluates both grids at its density: its Vxc is the fine grid's, later coarse builds
  /// add the difference found here; xc_shift = this fine Vxc minus what the coarse builds gave until now. Reset by build().
  bool correct_xc = false;
  bool single_xc = false;  ///< the coarse passes and that fine one in single precision (XC::evaluate): all but the last
  std::vector<Matrix> xc_shift;
  double exc_shift = 0;  ///< the same difference of the energy
  /// The next build() at the density of the last build keeps that build's J/K (and Vxc) when they were full,
  /// double-precision builds (no incremental part): the SCF's confirmation iteration (Options::confirm_convergence).
  /// The terms are evaluated again; the build is counted. Reset by build().
  bool reuse_built = false;
  std::vector<double> term_energies;  ///< E_p of each term at the last build with terms

 private:
  void symmetrise_matrices(std::vector<Matrix>& F) const;
  /// Before the reduced quadratures of group_ are used: drops the reduced objects of another group
  void adopt_group();
  /// Level of a reduced grid (docs/symmetry.md, "Reduced quadratures"), printed at verbosity 1 when raised
  int reduced_level(int level, bool cosx, const char* what) const;
  /// The whole-grid COSX builder (reduced false) or that of the unique atoms, made if `own` is empty; j and plan are
  /// shared by all builders of one operator
  JKBuilder* cosx(std::unique_ptr<JKBuilder>& own, bool reduced, double omega, std::shared_ptr<JKBuilder>* j,
                  std::shared_ptr<const bite::PointPotentialPlan>& plan);
  /// DUSK's RI (ri_): the builder of the unique auxiliary shells pays and fits; decided once per group
  bool ri_reduced();
  /// ri_: the whole (reduced false) or reduced RI builder of K(1/r) or (sr) K(erfc), made on first use
  JKBuilder* ri(bool sr, bool reduced);
  Options ri_options(bool sr) const;
  /// exact_: the whole or reduced J/K builder of 1/r or (sr) erfc, made on first use
  JKBuilder* exact(bool sr, bool reduced);
  /// Bytes of the reduced stored builder with the options o; 0: integral-direct; negative: no reduced builder
  double reduced_exact_bytes(const Options& o, double omega) const;
  std::unique_ptr<JKBuilder> make_reduced_exact(const Options& o, double omega, double bytes) const;
  bool invariant(const std::vector<Matrix>& D) const;
  /// The RI-J builder behind jk (COSX: its J builder) if it is a whole one, not in core, of a build of invariant
  /// densities (red): given the group, so that it can make J from one shell pair per orbit. Else null.
  RIBuilder* pair_orbit_j(JKBuilder* jk, bool red);
  bool reduced_step(const std::vector<Matrix>& D, const std::vector<Matrix>& dD) const;
  std::shared_ptr<const BasisSymmetry> sym_;
  std::shared_ptr<const SymmetryGroup> group_;
  // the reduced objects and the group they belong to. built_red_x_: what the last build's Vxc came from (1 reduced, 0
  // whole grid, -1 objects since replaced: the next build is a full one whatever it takes); built_jk_, built_sr_: the
  // builders of the last build (null: none, or freed since), a change of builder forces a full build
  std::shared_ptr<const SymmetryGroup> red_group_;
  std::shared_ptr<const BasisSymmetry> red_sym_;
  std::unique_ptr<dft::XC> xc_red_;
  std::unique_ptr<JKBuilder> cx_red_, cx_sr_red_, jk_red_, jk_sr_red_;
  JKBuilder *built_jk_ = nullptr, *built_sr_ = nullptr;
  int built_red_x_ = 0;
  bool built_red_ = false;  ///< the last build was one of invariant densities: its J/K may be skeletons
  bool built_skel_ = false;  ///< the last build's J was a skeleton of pair_orbit_j()
  std::shared_ptr<JKBuilder> cx_j_;  // COSX: the J builder and the point-potential plans outlive the reduced objects
  std::shared_ptr<JKBuilder> cx_j_red_;  // COSX with an auxiliary basis: the RI-J of the unique shells, of this group
  std::shared_ptr<const BasisSymmetry> aux_sym_;  // of this group, on the auxiliary basis
  bool ri_ = false;           ///< J (and K) of this model are DUSK's RI
  int ri_red_ = -1;           ///< ri_reduced() of this group: -1 not decided yet
  bool exact_ = false;        ///< J (and K) are DUSK's four-index ones
  JKMethod method_ = JKMethod::Auto;  ///< Options::jk of the model (opt_.jk is that of the hessian_df builders)
  bool no_red_[2] = {false, false};   ///< exact_: the reduced builder of 1/r, erfc would be the whole one on disk
  bool split_ = false;        ///< a range-separated RI hybrid whose two tensors do not fit the J/K share together
  std::size_t ri_red_bytes_ = 0;  ///< estimate of the reduced builders
  std::shared_ptr<const bite::PointPotentialPlan> cx_plan_, cx_sr_plan_;
  bool xc_last_red_ = false;
  const Molecule& mol_;
  const bite::Basis* aux_;
  bool ks_ = false, cosx_ = false;
  dft::Functional fun_;
  const Matrix& H_;
  const std::vector<Term>& terms_;
  bool uhf_, hooked_ = false;
  bool kacc_low_ = false;  ///< the accumulated K holds a single-precision part (since the last full build)
  bool jk_full_ = false, xc_full_ = false;  ///< the last build's J/K, Vxc were full (double) builds at Dbuilt_
  double exc_ = 0;                          ///< the XC energy of the last build
  double enuc_, ax_ = 1, bx_ = 0;
  std::unique_ptr<JKBuilder> jk_, jk_sr_;
  // Options::hessian_df, hessian_threshold: builders for response() only, made at the first response (a run without
  // second order never pays)
  const bite::Basis* basis_;
  const bite::Basis* haux_;
  Options opt_;
  double omega_ = 0;
  bool loose_ = false;  ///< Options::hessian_threshold applies (integral-direct builders)
  KOperator cx_op_;          ///< COSX with a range-separated hybrid: both ranges in jk_, ax_ K of this operator, no bx_
  bool one_tensor_ = false;  ///< Options::ri_rsh_one_tensor acts: jk_ and hjk_ have the short-range part, no jk_sr_
  bool short_range() const { return bx_ != 0 && !one_tensor_; }  ///< K(erfc) has a builder of its own
  std::unique_ptr<JKBuilder> make_full(const bite::Basis* aux, const Options& opt, const Molecule* mol = nullptr, bool save = false) const;
  std::unique_ptr<JKBuilder> hjk_, hjk_sr_;
  void make_model(double bytes);
  bool model_j_ = false;  // with a J of its own
  bool solvent_only() const;  // no term but the solvent
  std::unique_ptr<bite::Basis> maux_;  // of model_response
  std::unique_ptr<JKBuilder> mj_;
  struct Zdo;
  std::unique_ptr<Zdo> zdo_;
  Options cosx_options() const;
  /// Gives the coarse grid's potentials of cx what is left of memory_mb (CosxBuilder::set_store)
  void store_potentials(CosxBuilder& cx, bool whole);
  double left_with(const CosxBuilder& cx) const;  ///< memory_mb less the plan's parts but the XC object, and what cx holds but the potentials
  bool whole_store_ = false;  ///< the constructor gave them to the builder of the whole grid
  MemoryPlan plan_;
  std::unique_ptr<dft::XC> xc_, xc_coarse_;
  /// Options::xc_coarse_level is used (never for the reduced quadratures)
  bool coarse_level() const { return opt_.xc_coarse_level > 0 && opt_.xc_coarse_level < opt_.grid_level; }
  dft::XC* active_xc(bool reduced);
  dft::XC* coarse_grid();
  std::vector<Matrix> dvxc_;  ///< fine minus coarse Vxc at the last correct_xc build
  double dexc_ = 0;
  std::vector<Matrix> Jacc_, Kacc_, KSacc_, Vxc_, Dbuilt_, Dlast_, dJ_, dK_, dKS_;
  /// final_exchange's density and its K on the final grid, while later differences come from the coarse one (else empty)
  std::vector<Matrix> Dfine_, Kfine_;
  bool mixed_ = false;  ///< Jacc_, Kacc_ are those of Dbuilt_ by mix_step
};

/// The Fock model of scf's last run(), for dusk/response.hpp; throws as response_products documents.
FockModel& response_model(SCF& scf, const Result& r);

/// While one of these lives on the calling thread, response_model (and so response_products and z_vector) also serves
/// the SCF part of a double hybrid instead of refusing it: for callers that add the MP2 part's response themselves (the
/// relaxed double-hybrid density in post/mp2.cpp). Nests.
class ScfPartResponse {
 public:
  ScfPartResponse();
  ~ScfPartResponse();
  ScfPartResponse(const ScfPartResponse&) = delete;
  ScfPartResponse& operator=(const ScfPartResponse&) = delete;
  static bool active();
};

}  // namespace dusk
