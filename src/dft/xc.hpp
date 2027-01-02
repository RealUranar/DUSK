// Internal: exchange-correlation functionals (libxc) and their numerical integration on the molecular grid.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "dft/grid.hpp"
#include "dusk/scf.hpp"

namespace dusk {
class SymmetryGroup;
}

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

/// What XC integrates over in place of the molecule's grids: the points of the unique atoms of a symmetry, the weights
/// times the orbit sizes (Vxc is then a skeleton to be averaged over the group, E and the electrons are complete;
/// docs/symmetry.md), or finished grids (tests).
struct GridChoice {
  const SymmetryGroup* symmetry = nullptr;
  const Grid* grid = nullptr;
  const Grid* nl_grid = nullptr;
};

class XC {
 public:
  /// cache_mb: AO values and gradients on the grid are kept across evaluate/response calls, for as many grid blocks
  /// as fit this many MB after the Vxc accumulation buffers (buffer_bytes; 0: recomputed in every call). Results do not depend on it, nor on the thread count.
  /// nl_grid_level: grid of the VV10 double integral (only built for a VV10 functional), 1..5, or 0 for
  /// nl_grid_default(grid_level); -1: without the VV10 part (functional().vv10_b is then 0). incremental: keep the state evaluate(..., true) needs (the potential at every grid
  /// point and the last Vxc; its size comes out of cache_mb); false: evaluate is always a full pass. Also out of
  /// cache_mb, first: work_bytes(), sized for spin-polarised densities when `polarized` (UKS). grid_pruning: make_grid's
  /// angular pruning of the XC grid (Options::grid_pruning; the VV10 grid stays pruned as for On).
  XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
     double cache_mb = 0, int radial_points = 0,
     int nl_grid_level = 0, bool incremental = false, bool polarized = false,
     GridPruning grid_pruning = GridPruning::On, const GridChoice& choice = {});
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
  /// VV10: the potential of an earlier density is kept while no element of D has moved by more than 3e-5 since then, E_nl then
  /// to first order in the change.
  /// Falls back to a full pass when the XC was made without incremental, after a pass with other spins, or once that
  /// bound has grown past 1e-9.
  /// single: for iterations far from convergence. The matrix products of Vxc (not with the laplacian) and the VV10
  /// pairs in single precision, and parts of Vxc below 1e-8 left out; not the density: E_xc keeps no noise but VV10's. The next
  /// evaluate without it starts afresh.
  /// blend: D[s] = (1 - mix) C[s] C[s]^T + mix last[s]. If `last` is the density of the last evaluate (not a trial), rho and its
  /// kin at the points are mixed likewise and only the orbitals' are computed; else ignored. trial: not kept for the next one.
  struct Blend {
    const std::vector<Matrix>*C, *last;
    double mix;
    bool trial;
  };
  double evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc, bool incremental = false, bool single = false,
                  const Blend* blend = nullptr);
  /// Bound on max |Vxc - full-pass Vxc| over the elements after the last evaluate, rounding not counted (0 after a
  /// full pass).
  double incremental_bound() const;
  /// evaluate() factors each D[s] = L L^T (pivoted Cholesky, stopped at 1e-14 max D_ii; an SCF density has rank nocc)
  /// and takes a block's density from phi L instead of phi D where that product is the smaller one (GGA: 4 rank below
  /// the block's functions / 1.25); same values up to rounding. Not for a D that is not positive semidefinite (to
  /// 1e-13 max D_ii), nor with the laplacian. low_rank(): the largest rank of the last evaluate (0: not factored);
  /// set_low_rank(false) switches the factoring off (tests).
  std::size_t low_rank() const;
  void set_low_rank(bool on);
  /// dVxc[s] = first-order change of Vxc[s] (as evaluate returns it) at D for the symmetric change dD, same spin
  /// convention. With analytic_kernel() (LDA, GGA, meta-GGA without the laplacian) libxc's second derivatives (fxc);
  /// otherwise a central difference of evaluate along dD at D +- 1e-4 dD / max|dD| (two XC evaluations).
  /// The VV10 part is a central difference of its potential along dD for every family.
  /// secant > 0 (meta-GGA only; LDA, GGA and VV10 ignore it): the central difference of evaluate at D +- secant dD,
  /// i.e. the mean curvature over that finite part of dD (issue #37: r2SCAN's local kernel along a whole Roothaan step
  /// can have the wrong sign), also when the analytic kernel exists.
  /// Co, Y (both or neither, analytic meta-GGA kernel only; ignored otherwise): dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T with
  /// Co[s], Y[s] nbf x no_s; the density change on the grid then comes from these factors where 2 no_s is below the
  /// functions of a grid block (fewer flops, same values up to rounding).
  /// Cn: dD[s] = Cn[s] Cn[s]^T - D[s] with D the density of the last evaluate (used by the secant).
  /// forward (with the secant): the difference between D + secant dD and D, for a dD towards another density of orbitals:
  /// D - secant dD is none.
  void response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dVxc, double secant = 0,
                const std::vector<Matrix>* Co = nullptr, const std::vector<Matrix>* Y = nullptr, const std::vector<Matrix>* Cn = nullptr,
                bool forward = false);
  /// The kernel applied to many trial changes at one D, times the occupied orbitals (all the coupled-perturbed equations
  /// need): VCo[t ns + s] = dVxc_s[dD_t] Co[s] (nbf x no_s) for dD_t[s] = Co[s] Y[t ns + s]^T + Y[t ns + s] Co[s]^T, Y nbf x
  /// no_s, ns = D.size(). eps = 0: response()'s values up to rounding, from products with nbf x no_s matrices.
  /// eps > 0 leaves every basis function g out of the grid blocks that together hold less than eps / scale[g] of its norm
  /// on the grid (GGA, meta-GGA: with its gradient). With scale[g] = the root of (S^-1)_gg, the largest contribution of g to
  /// a normalised orbital, what is left out of an MO matrix element is of the order eps max|U| for Y = C U. No strict bound:
  /// the caller checks its result with eps = 0.
  /// Returns false and leaves VCo alone where the kernel is a finite difference (analytic_kernel() false, VV10).
  /// buffer_bytes bounds the accumulation buffers of a pass over the grid, which takes as many trials as fit, at least one
  /// group of up to 16; nothing is kept between calls but the kernel and one number per function and block. A pass sets
  /// every block up once, about the work of one or two trials. Independent of the thread count.
  bool response_occ(const std::vector<Matrix>& D, const std::vector<Matrix>& Co, const std::vector<Matrix>& Y,
                    std::vector<Matrix>& VCo, double eps = 0, const std::vector<double>& scale = {},
                    double buffer_bytes = 256.0 * 1048576);
  /// sum over the grid blocks of points x functions^2: half the products of response() for one trial and spin (LDA, GGA)
  double grid_products() const;
  /// response_occ with this many trials (nocc: sum over the spins) is estimated to be faster than response() for each of them;
  /// false also where it does not apply.
  bool response_occ_pays(std::size_t trials, std::size_t nocc, std::size_t ns, double eps, const std::vector<double>& scale) const;
  /// response(..., secant = 0) uses libxc's second derivatives: every component has them (libxc built with fxc) and
  /// no component needs the laplacian.
  bool analytic_kernel() const;
  /// dE_xc/dR at fixed density matrices (the Pulay term of the nuclear gradient): 3 * natom, [atom][xyz]. D as for
  /// evaluate; `mol` is the molecule the grid was made for, the basis shells must carry their atom index. LDA needs
  /// first, GGA and meta-GGA second, laplacian meta-GGAs third AO derivatives on the grid (not cached). VV10: its
  /// double integral on the VV10 grid is differentiated as well (one more pass over the pairs of points, as in
  /// evaluate).
  /// grid_response true: the exact derivative of the quadrature - the Becke weights depend on the geometry and every
  /// point moves with its atom (the sum over atoms then vanishes to rounding); for VV10 on both grids, including the
  /// distances in its kernel. false: weights and points held fixed (pyscf's default, grid_response = False); the error
  /// and the sum over atoms go to zero with the grid.
  std::vector<double> gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response);
  /// Second derivatives of E_xc for the analytic Hessian (docs/hessian-analytic.md), closed shell, LDA, GGA and
  /// meta-GGA (tau terms: the same third AO derivatives as GGA; laplacian meta-GGAs: hessian_displaced instead), with
  /// the grid held fixed (weights and points do not move: SCF::gradient(r, false) is the matching first derivative,
  /// pyscf's Hessian the same). D: the alpha density as for evaluate. Added to H (3 natom x 3 natom, row-major,
  /// index 3 * atom + xyz): d2 E_xc / dR dR' at fixed density matrix; added to Vx[3 * atom + xyz] (nbf x nbf): the
  /// derivative of Vxc (as evaluate returns it) at fixed density matrix. AO values up to second (LDA) and third (GGA,
  /// meta-GGA) derivatives, libxc's fxc. Per thread 3 natom + 3 matrices of nbf^2 doubles; the thread count is reduced to fit
  /// budget_bytes, so the sums are not bit-identical between thread counts (rounding only). Throws
  /// std::invalid_argument for VV10, a functional without fxc in libxc, shells without atom indices, sizes
  /// that do not match, and when one thread's matrices exceed budget_bytes.
  void hessian(const Molecule& mol, const Matrix& D, double budget_bytes, std::vector<double>& H, std::vector<Matrix>& Vx, bool grid_response = false);
  /// hessian() for an unrestricted (spin-polarised) density: Da, Db the spin densities, Vxa / Vxb the derivatives of the
  /// alpha / beta Vxc (as evaluate returns them for two densities). libxc's polarised second derivatives; per thread
  /// 2 x 3 natom + 6 matrices of nbf^2 doubles. Throws as hessian().
  void hessian_unrestricted(const Molecule& mol, const Matrix& Da, const Matrix& Db, double budget_bytes, std::vector<double>& H,
                            std::vector<Matrix>& Vxa, std::vector<Matrix>& Vxb, bool grid_response = false);
  /// The quantities of hessian() (one alpha density in D) or hessian_unrestricted() (D = alpha, beta; Vxb then given),
  /// same convention, as central differences of analytic first derivatives with the shells of one atom moved along one
  /// axis: five-point, by +-step and +-2 step bohr (12 natom passes of gradient and evaluate), two-point for step < 5e-5. grid_response false: the grid
  /// held fixed as in hessian() (gradient(mol, D, false), evaluate(D); the AO cache is not used meanwhile and one full
  /// evaluate at D follows, so an incremental evaluate goes on from D). true: the atom moves with its grid points, each
  /// displaced geometry gets its own XC object and grid (gradient(.., true)): the derivatives of the moving quadrature,
  /// which differences of SCF gradients see; this object is not changed. H symmetrised; error O(step^4) plus
  /// rounding / step. hessian() and hessian_unrestricted() call this with grid_response true: with two points at
  /// +-4e-5 if their own grid_response is true, and always, at step 1e-4, for the laplacian meta-GGAs (their fixed-density second derivatives need fourth AO derivatives, which bite does not evaluate, and the
  /// fixed grid is far off for them: docs/hessian-analytic.md). Any functional without VV10 is accepted. Throws
  /// std::invalid_argument for VV10, shells without atom indices and sizes that do not match.
  void hessian_displaced(const Molecule& mol, const std::vector<Matrix>& D, std::vector<double>& H, std::vector<Matrix>& Vxa,
                         std::vector<Matrix>* Vxb = nullptr, double step = 1e-4, bool grid_response = false);
  /// Integrated electron number of the last evaluate().
  double electrons() const;
  /// Size of the AO cache (the blocks that fit cache_mb, filled during the first call), 0 when it is off.
  std::size_t ao_cache_bytes() const;
  /// Bytes the Vxc accumulation buffers can grow to (two spins); counted in cache_mb before the AO cache, at most half
  /// of it, except that a chunk may always hold about 64 MB.
  std::size_t buffer_bytes() const;
  /// Bytes evaluate() and response() hold beside the cache and the buffers (estimate, counted in cache_mb before
  /// them): every thread's block scratch (kept by the thread) and the response kernel at every grid point.
  std::size_t work_bytes() const;
  /// off = true frees the AO cache: every call evaluates the AO values of all blocks again and keeps none (ao_cache_bytes
  /// is 0 meanwhile); off = false lets the blocks that fit cache_mb fill it again from the next call on. No result changes
  /// (the same values, computed or kept). hessian_analytic frees it while it runs when the cache crowds Options::memory_mb.
  void suspend_ao_cache(bool off);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace dusk::dft
