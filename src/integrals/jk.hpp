// Internal: one-electron matrices and the Coulomb/exchange builders on top of bite.
#pragma once

#include <functional>
#include <memory>
#include <span>
#include <vector>

#include <initializer_list>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"
#include "dusk/options.hpp"

namespace dusk {

struct OneElectron {
  Matrix S, T, V;  ///< overlap, kinetic, nuclear attraction (minus sign included)
};
/// With Options::relativity == X2C, T is the sfX2C-1e Hamiltonian minus V (T + V = h_X2C; src/x2c/x2c.hpp).
OneElectron one_electron(const bite::Basis& basis, std::span<const bite::PointCharge> nuclei, const Options& opt);

/// The operator of K: full / r + sr erfc(omega r) / r
struct KOperator {
  double full = 1, sr = 0, omega = 0;
};

class JKBuilder {
 public:
  virtual ~JKBuilder() = default;
  /// For each symmetric density: J = (mu nu|la si) D, K = (mu la|nu si) D (no factor 1/2). Either output may be null.
  virtual void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) = 0;
  /// As build() for densities D[s] = C[s] C[s]^T with C[s] the occupied block (nbf x nocc_s). Builders whose K cost
  /// grows with the rank of D use C; the others ignore it.
  virtual void build_occ(const std::vector<Matrix>& C, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                         std::vector<Matrix>* K) {
    (void)C;
    build(D, J, K);
  }
  /// As build() for response densities dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T (Co[s], Y[s]: nbf x nocc_s; Co the occupied
  /// orbitals of the reference, the same over many calls). Builders that can reuse work done for Co use the factors;
  /// the others ignore them.
  virtual void build_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                              std::vector<Matrix>* J, std::vector<Matrix>* K) {
    (void)Co, (void)Y;
    build(dD, J, K);
  }
  /// V[s] = K[D[s]] Co[s] (nbf x nocc_s) for symmetric D: all that the occupied-virtual elements of K need. With Y,
  /// D[s] = Co[s] Y[s]^T + Y[s] Co[s]^T. low: single precision (relative error about 1e-6), B Co then kept as in build_response().
  /// False: not supported, nothing done.
  virtual bool exchange_occupied(const std::vector<Matrix>& Co, const std::vector<Matrix>& D, const std::vector<Matrix>* Y,
                                 bool low, std::vector<Matrix>& V) {
    (void)Co, (void)D, (void)Y, (void)low, (void)V;
    return false;
  }
  /// Exchange of many response densities at once, projected on their fixed orbitals: V[p ns + s] = K[X] Co[s] (nbf x nocc_s) for
  /// X = Co[s] Y[p ns + s]^T + Y[p ns + s] Co[s]^T, ns = Co.size() spins, Y.size() / ns perturbations p. False: this builder has
  /// no such route here (V is not touched); the caller uses build().
  virtual bool response_exchange_occ(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, std::vector<Matrix>& V) {
    (void)Co, (void)Y, (void)V;
    return false;
  }
  /// Bytes response_exchange_occ() takes during a call beyond memory_bytes(), for `columns` occupied orbitals of all spins.
  virtual std::size_t response_exchange_bytes(std::size_t columns) const {
    (void)columns;
    return 0;
  }
  /// Frees what build_response() and exchange_occupied() kept for their reference orbitals (no more products with them will come).
  virtual void release_response() {}
  /// True if a full build from orbitals is cheaper than an incremental build from a density difference (rank 2 nocc).
  virtual bool prefers_orbitals() const { return false; }
  /// True if J alone is cheaper from a density difference (its integrals are recomputed and screened by the density).
  virtual bool incremental_coulomb() const { return false; }
  /// build_occ gives a K that is exact only where one index is occupied (Options::ri_occ_k_from). False: not supported.
  virtual bool set_occupied_only(bool on) {
    (void)on;
    return false;
  }
  /// A hint of the SCF for its early iterations and its Hessian products: K of the following build(), build_occ() and
  /// build_response() calls may be computed in single precision (relative error about 1e-6). Returns whether this builder
  /// does so; the default ignores it. Non-symmetric and gradient work stay in double. The caller switches it off again
  /// after the build.
  virtual bool set_low_precision(bool on) {
    (void)on;
    return false;
  }
  /// While on (and true was returned), build() takes K of density differences from COSX's coarse grid at the final grid's
  /// screening threshold.
  virtual bool set_differences(bool on) {
    (void)on;
    return false;
  }
  /// For the Fock builds of the SCF only: K of the following build() / build_occ() calls may leave out contributions below
  /// an absolute threshold (RI-K in core; see RIBuilder). Not for response densities, whose scale is arbitrary. The
  /// caller switches it off again after the build. Default: nothing changes.
  virtual void set_screened_exchange(bool on) { (void)on; }
  /// As build() for any square densities: J of the symmetric part (all J depends on), K of D as passed (bite's
  /// ExecOptions::nonsymmetric_k: K[D] = K[(D + D^T)/2] + K[(D - D^T)/2], the second part antisymmetric). Builders
  /// that cannot (the host callback of SCF::set_jk_builder) throw std::invalid_argument.
  virtual void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K);
  /// Response products (the Hessian-vector products of FockModel::response, response_products: second-order SCF,
  /// stability, TDDFT, Z-vector) assume a self-adjoint K super-operator, sum D1 . K[D2] = sum D2 . K[D1]. A builder whose
  /// K is not (COSX with the overlap fit) builds a self-adjoint variant while this is on. Default: nothing changes.
  virtual void set_response_mode(bool on) { (void)on; }
  /// Bytes the builder keeps between builds plus the working memory of its builds, for the SCF's share of
  /// Options::memory_mb (FockModel::MemoryPlan). response_columns > 0: plus what build_response() would keep for that
  /// many occupied orbitals (all spins) if the builder does so within its budget. Integral-direct: the accumulation
  /// buffers of a two-density build (4 per thread, within 3/4 of memory_mb). 0 for the host callback (not DUSK's).
  virtual std::size_t memory_bytes(std::size_t response_columns = 0) const {
    (void)response_columns;
    return 0;
  }
  /// The same for builds of J alone
  virtual std::size_t coulomb_bytes() const { return memory_bytes(); }
  /// The part of memory_bytes() that stays allocated between builds (integral-direct: nothing)
  virtual std::size_t held_bytes() const { return memory_bytes(); }
  /// Lowers the builder's budget to `bytes` in all (what it already holds stays; only later optional work, such as
  /// build_response()'s B Co, must fit what is left). Default: nothing to lower.
  virtual void limit_memory(std::size_t bytes) { (void)bytes; }
};

/// set_response_mode(true) on the given builders (null skipped) for the scope.
class ResponseModeScope {
 public:
  explicit ResponseModeScope(std::initializer_list<JKBuilder*> b) : b_(b) {
    for (JKBuilder* x : b_)
      if (x) x->set_response_mode(true);
  }
  ~ResponseModeScope() {
    for (JKBuilder* x : b_)
      if (x) x->set_response_mode(false);
  }
  ResponseModeScope(const ResponseModeScope&) = delete;
  ResponseModeScope& operator=(const ResponseModeScope&) = delete;

 private:
  std::vector<JKBuilder*> b_;
};

/// `aux` is the density-fitting basis or null. JKMethod::RI without `aux` throws std::invalid_argument. Stored integrals
/// over Options::memory_mb (explicit Stored, or Auto without `aux`) go to disk (SpilledJK) unless Options::spill is Never,
/// then integral-direct. Both bases must outlive the builder.
/// omega selects the operator as in bite::ExecOptions: 0 = 1/r, > 0 erf(omega r)/r, < 0 erfc(|omega| r)/r
/// (range-separated exchange); a builder for omega != 0 is always integral-direct.
/// JKMethod::COSX needs the molecule (its grid): with `mol` the COSX builder (src/cosx), without it the four-index
/// builder Auto gives without an auxiliary basis (the exact builders of SAD and post-HF code pass none).
/// Options::eri_file computed in memory is written before the return, or with background_save on a thread of its own
/// while the builder is used (StoredJK::save_background): the caller then calls finish_eri_save(opt.eri_file) before it
/// reports the file written (SCF::run does, before it returns) and lets its error through.
std::unique_ptr<JKBuilder> make_jk(const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
                                   double omega = 0.0, const Molecule* mol = nullptr, bool background_save = false);

/// Adapter for the host callback of SCF::set_jk_builder (contract: JKCallback in dusk/scf.hpp). Never prefers orbitals,
/// so incremental builds and difference densities arrive as described there. Throws std::invalid_argument for more
/// than two densities, std::runtime_error if the callback resizes an output.
std::unique_ptr<JKBuilder> make_callback_jk(std::function<void(const Matrix*, int, Matrix*, Matrix*)> fn, std::size_t nbf);

}  // namespace dusk
