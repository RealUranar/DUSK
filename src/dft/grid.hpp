// Internal: molecular integration grid for DFT (Becke-partitioned atomic grids, Mura-Knowles radial x Lebedev).
#pragma once

#include <vector>

#include "dusk/scf.hpp"

namespace dusk::dft {

struct Grid {
  std::vector<double> xyz;            ///< 3 per point, bohr
  std::vector<double> w;              ///< weights (> 0)
  std::vector<std::size_t> block;     ///< points of block b: [block[b], block[b+1])
  std::vector<double> block_centre;   ///< 3 per block
  std::vector<double> block_radius;   ///< every point of block b lies within this distance of its centre
  std::vector<int> atom;              ///< per point: the atom whose atomic grid it belongs to (it moves with that atom)
  std::size_t size() const { return w.size(); }
  std::size_t nblocks() const { return block.size() - 1; }
};

/// Grid size relative to level 1, levels 1-5 (levels 2-5: water 2.6, 4.9, 10.3, 98; alanine 2.5, 4.7, 9.8, 93)
constexpr double kLevelPoints[5] = {1, 2.5, 5, 10, 100};

/// level 1 (coarse) .. 5 (reference); threads for the Becke weights (0 = OpenMP default), the grid does not depend on it. Throws std::invalid_argument outside 1..5 or for Z > 118.
/// radial_points > 0 replaces the level's radial count of every atom (the angular rules and pruning stay those of the level).
/// pruning (Options::grid_pruning; levels 1-4, level 5 is never pruned): On the pruned rules, Off the level's
/// largest Lebedev rule on every radial shell, Core the pruned rules with the two innermost regions (r below 0.5 Bragg
/// radii, 0.4 from Na on) raised from 50 / 110 points to the rule of the third region.
/// Light (levels 1-3, 4 and 5 as On): about half the points for the same error; level 0 is the coarse grid of COSX. all_radial:
/// Light with the radial points of On.
/// multiplicity (empty, or one per atom): atom A gets no points if 0, else its points
/// carry its weights times that factor
/// (the unique atoms of a symmetry with their orbit sizes). Points are dropped by the weight before the factor, and the
/// Becke partition runs over all atoms either way.
Grid make_grid(const Molecule& mol, int level, int threads = 0, int radial_points = 0,
               GridPruning pruning = GridPruning::On, const std::vector<double>& multiplicity = {}, bool all_radial = false);

/// The points (3 per point), weights and atom of each, reordered into blocks: what make_grid returns for its points.
Grid block_grid(const std::vector<double>& xyz, const std::vector<double>& w, const std::vector<int>& atom);

/// out[3 B + x] += sum_g f[g] dw_g/dR_{B,x} for the grid `G` = make_grid(mol, ...): the derivative of the Becke weights
/// with respect to the atom positions, every point moving rigidly with its own atom (Grid::atom). f: one value per grid
/// point (e.g. the XC energy density), out: 3 * natom. The radial x angular weights do not depend on the geometry; the
/// points make_grid dropped (weight below 1e-15, 1e-15 / Z^3 beyond Ne) are taken as absent. The derivative is that of
/// G.w as it stands, so also of the weights scaled by make_grid's multiplicity.
/// screen: the cell products of atoms other than the point's own are formed nearest atom first and dropped from the
/// derivative once below screen (as make_grid; the default 1e-30 changes the result by < 1e-12, test "gradient: screened
/// Becke weight gradient ..."); 0 = every cell in full, O(natom^2) per point with f != 0. Throws for screen < 0.
void becke_weight_gradient(const Molecule& mol, const Grid& G, const std::vector<double>& f, int threads, double* out,
                           double screen = 1e-30);

/// Lebedev rule with n points (14, 26, 50, 86, 110, 146, 194, 302, 434, 1454): 4 doubles per point (x y z w), sum w = 1.
std::vector<double> lebedev(int n);

}  // namespace dusk::dft
