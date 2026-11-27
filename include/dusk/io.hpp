// dusk - result output.
#pragma once

#include <filesystem>

#include "dusk/scf.hpp"

namespace dusk {

/// Molden file: atoms, spherical GTOs ([5D], [7F], [9G]) and the MOs of `wfn` with energy, spin and occupation
/// (2 for occupied orbitals of a restricted wavefunction, 1 for unrestricted, 0 for virtuals). The basis must be
/// spherical with Normalization::Unit and ordered atom by atom (as load_basis gives it); shells up to l = 4,
/// higher l throws std::invalid_argument. Throws std::runtime_error if the file cannot be written.
void write_molden(const std::filesystem::path& file, const Molecule& mol, const bite::Basis& basis,
                  const Wavefunction& wfn);

/// JSON with energy, components, converged, iterations, lowest_hessian_eigenvalue, s_squared, stability_follows, electron counts and orbital energies; with `matrices`
/// also the MO coefficients, densities and Fock matrices (rows as arrays). Non-finite numbers are written as null.
void write_json(const std::filesystem::path& file, const Result& result, bool matrices = false);

}  // namespace dusk
