// Internal: superposition of spherically averaged atomic densities.
#pragma once

#include "molscf/scf.hpp"

namespace molscf {

/// Total (alpha + beta) AO density, block-diagonal over the atoms. Needs a spherical basis whose shells carry
/// Shell::atom (as made by load_basis). Tabulated: aufbau (Madelung order) for Z = 1..86 with the ground-state
/// exceptions Cr, Cu, Nb, Mo, Ru, Rh, Pd, Ag, La, Ce, Gd, Pt, Au. For an atom with an ECP (Molecule::ncore) the shells
/// of the core (1s 2s 2p 3s 3p 3d 4s 4p 4d 4f 5s 5p 5d 5f, in this order, ncore electrons in all) are removed, and the
/// atomic SCF uses z_eff and that atom's ECP from `ecp` (one potential per element is assumed). An atomic SCF that does
/// not converge gives the atom its first (core-Hamiltonian) density instead; its index is appended to *fallback.
Matrix sad_density(const Molecule& mol, const gtoint::Basis& basis, const Options& opt,
                   const std::vector<gtoint::EcpCenter>& ecp = {}, std::vector<int>* fallback = nullptr);

}  // namespace molscf
