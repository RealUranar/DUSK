// Internal: superposition of spherically averaged atomic densities.
#pragma once

#include "molscf/scf.hpp"

namespace molscf {

/// Total (alpha + beta) AO density, block-diagonal over the atoms. Needs a spherical basis whose shells carry
/// Shell::atom (as made by load_basis). Tabulated: aufbau (Madelung order, Cr and Cu with 4s1) for Z = 1..36.
Matrix sad_density(const Molecule& mol, const gtoint::Basis& basis, const Options& opt);

}  // namespace molscf
