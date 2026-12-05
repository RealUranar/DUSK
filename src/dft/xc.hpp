// Internal: exchange-correlation functionals (libxc) and their numerical integration on the molecular grid.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "dft/grid.hpp"
#include "dusk/scf.hpp"

namespace dusk::dft {

struct Functional {
  std::vector<int> ids;  ///< libxc functional ids, summed with `weights`
  std::vector<double> weights;            ///< one per id (1 except in a double hybrid)
  std::vector<std::vector<double>> ext;   ///< one per id: libxc external parameters (empty: libxc's own)
  /// double hybrid: E = E_scf + pt2_os E_MP2(opposite spin) + pt2_ss E_MP2(same spin) [+ D4 with d4 when d4[0] != 0]
  double pt2_os = 0, pt2_ss = 0;
  std::array<double, 5> d4{};             ///< s6, s8, a1, a2, s9 of the D4 that belongs to the functional; s6 = 0: none
  bool double_hybrid() const { return pt2_os != 0 || pt2_ss != 0; }
  int family = 0;        ///< 0 LDA, 1 GGA, 2 meta-GGA
  bool laplacian = false;  ///< a meta-GGA component needs the laplacian of the density
  /// exact exchange: alpha K(1/r) + beta K(erfc(omega r)/r), libxc's xc_hyb_cam_coef convention
  double alpha = 0, beta = 0, omega = 0;
  /// VV10 non-local correlation (libxc's xc_nlc_coef of the one component that carries it); b = 0: none
  double vv10_b = 0, vv10_C = 0;
};

/// Alias (lda/svwn, svwn5, pbe, blyp, b3lyp, b3lyp5, pbe0, tpss, scan, r2scan, wb97x, vv10, lc-vv10, wb97x-v, wb97m-v,
/// b97m-v, scan-l, r2scan-l), a double hybrid (b2plyp, b2gp-plyp, mpw2plyp, dsd-pbep86, revdsd-pbep86-d4, pwpb95,
/// pbe0-dh, pbe-qidh; '-' and '_' ignored: the SCF part, with pt2_os / pt2_ss set) or libxc names separated by commas.
/// Throws std::invalid_argument for unknown names, other double hybrids, Yukawa range separation, functionals without
/// an energy or potential, and two VV10 components.
Functional parse_functional(const std::string& method);
/// Options::method names a double hybrid of parse_functional ("hf" and other methods: false).
bool is_double_hybrid_method(const std::string& method);

/// VV10 grid level used when none is given: two levels below the XC grid, at least 1.
constexpr int nl_grid_default(int grid_level) { return grid_level > 2 ? grid_level - 2 : 1; }

class XC {
 public:
  /// cache_mb: AO values and gradients on the grid are kept across evaluate/response calls when they need at most
  /// this many MB (0: recomputed in every call). Results do not depend on it, nor on the thread count.
  /// nl_grid_level: grid of the VV10 double integral (only built for a VV10 functional), 1..5, or 0 for
  /// nl_grid_default(grid_level). incremental: keep the state evaluate(..., true) needs (the potential at every grid
  /// point and the last Vxc; its size comes out of cache_mb); false: evaluate is always a full pass.
  XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
     double cache_mb = 0, int radial_points = 0,
     int nl_grid_level = 0, bool incremental = false);
  ~XC();
  const Functional& functional() const;
  const Grid& grid() const;
  /// The VV10 grid; no points without VV10.
  const Grid& nl_grid() const;
  /// The VV10 part of the last evaluate()'s E_xc (0 without VV10).
  double nl_energy() const;

  /// D: one ALPHA density (restricted, closed shell) or alpha and beta densities. Returns E_xc and sets
  /// Vxc[s] = dE_xc / dD_s (restricted: derivative with respect to the total density = the alpha Fock term).
  /// incremental: Vxc as the Vxc of the last evaluate plus its change, where per grid block the part of a basis function
  /// whose rigorous bound is negligible is left out (a block where every function is negligible is skipped). E_xc,
  /// the density and the potential at the points are computed in full either way, so E_xc does not change; the
  /// left-out parts change no element of Vxc by more than incremental_bound() (floating-point rounding not counted).
  /// Falls back to a full pass when the XC was made without incremental, after a pass with other spins, or once that
  /// bound has grown past 1e-9.
  double evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc, bool incremental = false);
  /// Bound on max |Vxc - full-pass Vxc| over the elements after the last evaluate, rounding not counted (0 after a
  /// full pass).
  double incremental_bound() const;
  /// dVxc[s] = first-order change of Vxc[s] (as evaluate returns it) at D for the symmetric change dD, same spin
  /// convention. LDA and GGA: libxc's second derivatives (fxc). Meta-GGA: central difference of evaluate along dD.
  /// The VV10 part is a central difference of its potential along dD for every family.
  /// secant > 0 (meta-GGA only; LDA, GGA and VV10 ignore it): the central difference is taken at D +- secant dD
  /// instead of D +- 1e-4 dD / max|dD|, i.e. the mean curvature over that finite part of dD (issue #37: r2SCAN's local
  /// kernel along a whole Roothaan step can have the wrong sign). Same cost.
  void response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dVxc, double secant = 0);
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
