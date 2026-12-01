// Internal: exchange-correlation functionals (libxc) and their numerical integration on the molecular grid.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "dft/grid.hpp"
#include "dusk/scf.hpp"

namespace dusk::dft {

struct Functional {
  std::vector<int> ids;  ///< libxc functional ids, summed with weight 1
  int family = 0;        ///< 0 LDA, 1 GGA, 2 meta-GGA (tau, no laplacian)
  /// exact exchange: alpha K(1/r) + beta K(erfc(omega r)/r), libxc's xc_hyb_cam_coef convention
  double alpha = 0, beta = 0, omega = 0;
};

/// Alias (lda/svwn, svwn5, pbe, blyp, b3lyp, b3lyp5, pbe0, tpss, scan, r2scan, wb97x) or libxc names separated by
/// commas. Throws std::invalid_argument for unknown names, laplacian-dependent, VV10 or Yukawa functionals.
Functional parse_functional(const std::string& method);

class XC {
 public:
  /// cache_mb: AO values and gradients on the grid are kept across evaluate/response calls when they need at most
  /// this many MB (0: recomputed in every call). Results do not depend on it, nor on the thread count.
  XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
     double cache_mb = 0);
  ~XC();
  const Functional& functional() const;
  const Grid& grid() const;

  /// D: one ALPHA density (restricted, closed shell) or alpha and beta densities. Returns E_xc and sets
  /// Vxc[s] = dE_xc / dD_s (restricted: derivative with respect to the total density = the alpha Fock term).
  double evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc);
  /// dVxc[s] = first-order change of Vxc[s] (as evaluate returns it) at D for the symmetric change dD, same spin
  /// convention. LDA and GGA: libxc's second derivatives (fxc). Meta-GGA: central difference of evaluate along dD.
  void response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dVxc);
  /// dE_xc/dR at fixed density matrices (the Pulay term of the nuclear gradient): 3 * natom, [atom][xyz]. D as for
  /// evaluate; `mol` is the molecule the grid was made for, the basis shells must carry their atom index. LDA needs
  /// first, GGA and meta-GGA second AO derivatives on the grid (not cached).
  /// grid_response true: the exact derivative of the quadrature - the Becke weights depend on the geometry and every
  /// point moves with its atom (the sum over atoms then vanishes to rounding). false: weights and points held fixed
  /// (pyscf's default, grid_response = False); the error and the sum over atoms go to zero with the grid.
  std::vector<double> gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response);
  /// Integrated electron number of the last evaluate().
  double electrons() const;
  /// Size of the AO cache (filled during the first call), 0 when it is off.
  std::size_t ao_cache_bytes() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace dusk::dft
