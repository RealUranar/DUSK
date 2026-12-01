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
  std::size_t size() const { return w.size(); }
  std::size_t nblocks() const { return block.size() - 1; }
};

/// level 1 (coarse) .. 5 (reference); threads for the Becke weights (0 = OpenMP default), the grid does not depend on it. Throws std::invalid_argument outside 1..5 or for Z > 86.
/// radial_points > 0 replaces the level's radial count of every atom (the angular rules and pruning stay those of the level).
Grid make_grid(const Molecule& mol, int level, int threads = 0, int radial_points = 0);

/// Lebedev rule with n points (50, 110, 194, 302, 434, 1454): 4 doubles per point (x y z w), sum w = 1.
std::vector<double> lebedev(int n);

}  // namespace dusk::dft
