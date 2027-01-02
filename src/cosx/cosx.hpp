// Internal: semi-numerical exchange (COSX / sgX, Neese et al. 2009; overlap fit Izsak and Neese 2011) as a J/K builder.
// docs/cosx.md has the formulas and the API.
#pragma once

#include <algorithm>
#include <limits>
#include <memory>
#include <vector>

#include <bite/drivers.hpp>
#include <bite/point_potential.hpp>

#include "dusk/scf.hpp"
#include "integrals/jk.hpp"

namespace dusk {

class BasisSymmetry;
class SymmetryGroup;

/// K on a grid: K~ = X^T (A . (W X P D)), K = (K~ + K~^T) / 2 (P = S_n^-1 S with Options::cosx_overlap_fit, else 1);
/// J from the builder `j`. Linear in D. The basis must outlive the builder.
class CosxBuilder final : public JKBuilder {
 public:
  /// points: 3 per point (bohr); weights: one per point (any sign, zero allowed). j: the J builder, null if J is never
  /// requested (then a build asking for J throws std::logic_error). omega: the operator as in bite::ExecOptions.
  /// Throws std::invalid_argument for sizes that do not match, std::runtime_error if the grid overlap S_n is singular
  /// or ill-conditioned (smallest eigenvalue relative to S below 1e-2; overlap fit only). plan: the point-potential
  /// plan of another builder of the same basis (null: a new one).
  /// sym (points of the unique atoms only, weights times the orbit sizes; docs/symmetry.md): the grid overlap is
  /// averaged over the group, and K is then a skeleton. Used in the constructor only.
  /// op: another operator of K than omega's (omega 0, for J).
  CosxBuilder(const bite::Basis& basis, std::vector<double> points, std::vector<double> weights, const Options& opt,
              double omega, std::shared_ptr<JKBuilder> j,
              std::shared_ptr<const bite::PointPotentialPlan> plan = nullptr, const BasisSymmetry* sym = nullptr,
              const KOperator& op = {});
  ~CosxBuilder() override;

  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  /// K[D] = (K~[D] + K~[D^T]^T) / 2 (= build() for a symmetric D; K[D]^T = K[D^T]); J of the symmetric part.
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;

  /// On: K without the overlap fit (P = 1). The fitted K is not self-adjoint as a map of D (sum D1 . K[D2] !=
  /// sum D2 . K[D1] at the level of the COSX error), which stalls the Davidson of TDDFT; P = 1 is exactly self-adjoint.
  void set_response_mode(bool on) override { response_ = on; }

  /// Options::cosx_grid_schedule: the builder of the coarse grid (K only). While set_low_precision(true) holds, the K of
  /// build() / build_occ() comes from it (J and the non-symmetric and response builds stay on this grid).
  /// Its matrix products run in single precision: early iterations and density changes.
  void set_coarse(std::unique_ptr<CosxBuilder> coarse) {
    coarse_ = std::move(coarse), coarse_tau_ = coarse_->exec_.screening.threshold, coarse_->single_ = true;
    coarse_->exec_.single_below = std::numeric_limits<double>::infinity();
  }
  bool set_low_precision(bool on) override { return coarse_on_ = on && coarse_ != nullptr; }
  bool set_differences(bool on) override {
    if (coarse_) coarse_->set_k_threshold(on ? exec_.screening.threshold / share_ : coarse_tau_);
    return coarse_on_ = on && coarse_ != nullptr;
  }
  const CosxBuilder* coarse() const { return coarse_.get(); }
  /// The energy takes only the part c of K (a hybrid): the build on the final grid is screened 1/c times as loosely, for the
  /// same error of the energy as in HF. Not the coarse grid: its noise costs iterations (100 atoms def2-TZVP B3LYP: 16
  /// instead of 13). Once per builder.
  void set_share(double c) {
    share_ = 1 / std::clamp(c, 0.1, 1.0);
    exec_.screening.threshold *= share_, exec_.single_below *= share_;
  }
  /// Screening threshold of the K contraction (bite's |A| |F| bound per pair and point).
  void set_k_threshold(double t) { exec_.screening.threshold = t; }
  void set_single_below(double b) { exec_.single_below = b; }
  /// Potentials of the coarse grid kept between builds in up to `bytes` (FockModel: what memory_mb leaves after the rest).
  /// They depend on the geometry only; the build on the final grid corrects what their 16 bits leave.
  void set_store(std::size_t bytes) { (coarse_ ? *coarse_ : *this).store_bytes_ = bytes; }
  std::size_t store_bytes() const {
    std::size_t b = 0;
    for (const auto& s : (coarse_ ? *coarse_ : *this).store_)
      if (s) b += s->memory_bytes();
    return b;
  }
  /// The plan, the J builder and the matrices of one batch of points (X, F, G).
  std::size_t memory_bytes(std::size_t = 0) const override { return base_bytes(); }  // the stored potentials get what this and the rest leave
  std::size_t base_bytes() const { return plan_bytes() + (j_ ? j_->coulomb_bytes() : 0) + 24 * batch_ * basis_.nbf(); }
  std::shared_ptr<const bite::PointPotentialPlan> plan() const { return plan_; }
  /// The J builder (null for a short-range builder).
  JKBuilder* j_builder() const { return j_.get(); }
  /// The same, to be shared with another builder of the basis
  std::shared_ptr<JKBuilder> shared_j() const { return j_; }
  const std::vector<double>& points() const { return xyz_; }  ///< 3 per point
  const std::vector<double>& weights() const { return w_; }

  /// The DFT grid the points came from (make_cosx): dft::make_grid(mol, level, threads, radial, pruning) gave `full` points,
  /// `kept` are the indices of this builder's points in it (after pruning, ascending) and `atom` the atom of each point.
  /// Needed for the grid response of gradient(). multiplicity: the argument of make_grid.
  void set_grid_origin(int level, int radial, std::size_t full, std::vector<std::size_t> kept, std::vector<int> atom,
                       std::vector<double> multiplicity = {}, GridPruning pruning = GridPruning::On);

  /// g (natom x 3) += f d/dR sum_s Tr(D_s K[D_s]) for symmetric D_s (the converged densities), K of THIS builder's points
  /// (the final grid of a schedule; the coarse builder is never used), docs/cosx.md "Gradient". grid_response: the points
  /// move with their atoms and the Becke weights change with the geometry (needs set_grid_origin, else
  /// std::logic_error); off: points and weights fixed in space (the derivative of the energy on a frozen grid).
  /// Without the overlap fit only (std::logic_error for a fitted builder): the fitted K is not self-adjoint, so the
  /// SCF energy is not stationary in the orbitals and would need a Z-vector term.
  void gradient(const Molecule& mol, const std::vector<Matrix>& D, double f, bool grid_response, Matrix& g) const;

  std::size_t npoints() const { return w_.size(); }
  /// Whether K uses the overlap fit, and the smallest and largest eigenvalue of the grid's overlap relative to S (0
  /// without the fit).
  bool fitted() const { return fit_; }
  const double* fit_eigen() const { return fit_eig_; }
  /// The point-potential plan: bytes held, shell pairs, pairs with kept data (the rest is rebuilt per call).
  std::size_t plan_bytes() const { return plan_->memory_bytes(); }
  std::size_t plan_pairs() const { return plan_->num_pairs(); }
  std::size_t plan_cached_pairs() const { return plan_->cached_pairs(); }

 private:
  /// Kt[i] = X^T (A . (W X Dl[i])) for every left factor Dl[i] (nbf x nbf, already multiplied by P).
  void ktilde(const std::vector<Matrix>& Dl, std::vector<Matrix>& Kt) const;
  /// The left factors P D (or D) of the densities, D^T too when transposed.
  Matrix left(const Matrix& D, bool transposed) const;
  void j_build(const std::vector<Matrix>& D, std::vector<Matrix>* J, bool nonsymmetric);

  const bite::Basis& basis_;
  std::vector<double> xyz_, w_;
  bite::ExecOptions exec_;
  int threads_;
  std::size_t batch_;
  bool fit_;
  bool response_ = false;
  bool coarse_on_ = false, single_ = false;
  double coarse_tau_ = 0, share_ = 1;
  double fit_eig_[2] = {0, 0};
  Matrix P_;
  std::shared_ptr<const bite::PointPotentialPlan> plan_;
  std::shared_ptr<JKBuilder> j_;
  std::unique_ptr<CosxBuilder> coarse_;
  std::vector<double> origin_mult_;
  std::size_t plan_budget_;
  mutable int builds_ = 0;
  std::size_t store_bytes_ = 0;  ///< for store_, one per batch of points
  mutable std::vector<std::unique_ptr<bite::PointPotentialStore>> store_;
  int origin_level_ = 0, origin_radial_ = 0;  // set_grid_origin (level 0: none)
  GridPruning origin_pruning_ = GridPruning::On;
  std::size_t origin_full_ = 0;
  std::vector<std::size_t> kept_;
  std::vector<int> atom_;
};

/// The COSX builder of Options::jk = COSX: the DFT grid of Options::cosx_grid_level (dft::make_grid) and, for omega == 0,
/// a J builder: RI-J with `aux`, else the four-index builder JKMethod::Auto gives without an auxiliary basis.
/// For omega != 0 no J builder (FockModel asks only for the short-range K). With Options::cosx_grid_schedule (omega == 0
/// only) also the coarse builder (CosxBuilder::set_coarse; docs/cosx.md, "Grid schedule").
/// group and sym (both or neither): both grids of the unique atoms only (the builder's K is then a skeleton). j, plan:
/// those of another builder of this basis and omega, instead of new ones. op: CosxBuilder's.
std::unique_ptr<JKBuilder> make_cosx(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux,
                                     const Options& opt, double omega, const SymmetryGroup* group = nullptr,
                                     const BasisSymmetry* sym = nullptr, std::shared_ptr<JKBuilder> j = nullptr,
                                     std::shared_ptr<const bite::PointPotentialPlan> plan = nullptr, const KOperator& op = {});

}  // namespace dusk
