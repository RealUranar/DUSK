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

/// level 1 (coarse) .. 5 (reference); threads for the Becke weights (0 = OpenMP default), the grid does not depend on it. Throws std::invalid_argument outside 1..5 or for Z > 86.
/// radial_points > 0 replaces the level's radial count of every atom (the angular rules and pruning stay those of the level).
Grid make_grid(const Molecule& mol, int level, int threads = 0, int radial_points = 0);

/// out[3 B + x] += sum_g f[g] dw_g/dR_{B,x} for the grid `G` = make_grid(mol, ...): the derivative of the Becke weights
/// with respect to the atom positions, every point moving rigidly with its own atom (Grid::atom). f: one value per grid
/// point (e.g. the XC energy density), out: 3 * natom. The radial x angular weights do not depend on the geometry; the
/// points make_grid dropped (weight below 1e-15, 1e-15 / Z^3 beyond Ne) are taken as absent.
/// shortcut: O(natom^2) per point with f != 0 (the full cell products); screen far atoms as make_grid does when
/// gradients of large molecules are needed.
void becke_weight_gradient(const Molecule& mol, const Grid& G, const std::vector<double>& f, int threads, double* out);

/// Lebedev rule with n points (50, 110, 194, 302, 434, 1454): 4 doubles per point (x y z w), sum w = 1.
std::vector<double> lebedev(int n);

}  // namespace dusk::dft
