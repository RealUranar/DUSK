// Internal: one-electron matrices and the Coulomb/exchange builders on top of bite.
#pragma once

#include <functional>
#include <memory>
#include <span>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"
#include "dusk/options.hpp"

namespace dusk {

struct OneElectron {
  Matrix S, T, V;  ///< overlap, kinetic, nuclear attraction (minus sign included)
};
OneElectron one_electron(const bite::Basis& basis, std::span<const bite::PointCharge> nuclei, const Options& opt);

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
  /// Frees what build_response() kept for its reference orbitals (no more products with them will come).
  virtual void release_response() {}
  /// True if a full build from orbitals is cheaper than an incremental build from a density difference (rank 2 nocc).
  virtual bool prefers_orbitals() const { return false; }
  /// As build() for any square densities: J of the symmetric part (all J depends on), K of D as passed (bite's
  /// ExecOptions::nonsymmetric_k: K[D] = K[(D + D^T)/2] + K[(D - D^T)/2], the second part antisymmetric). Builders
  /// that cannot (the host callback of SCF::set_jk_builder) throw std::invalid_argument.
  virtual void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K);
};

/// `aux` is the density-fitting basis or null. JKMethod::RI without `aux` throws std::invalid_argument. Stored integrals
/// over Options::memory_mb (explicit Stored, or Auto without `aux`) go to disk (SpilledJK) unless Options::spill is Never,
/// then integral-direct. Both bases must outlive the builder.
/// omega selects the operator as in bite::ExecOptions: 0 = 1/r, > 0 erf(omega r)/r, < 0 erfc(|omega| r)/r
/// (range-separated exchange); a builder for omega != 0 is always integral-direct.
std::unique_ptr<JKBuilder> make_jk(const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
                                   double omega = 0.0);

/// Adapter for the host callback of SCF::set_jk_builder (contract: JKCallback in dusk/scf.hpp). Never prefers orbitals,
/// so incremental builds and difference densities arrive as described there. Throws std::invalid_argument for more
/// than two densities, std::runtime_error if the callback resizes an output.
std::unique_ptr<JKBuilder> make_callback_jk(std::function<void(const Matrix*, int, Matrix*, Matrix*)> fn, std::size_t nbf);

}  // namespace dusk
