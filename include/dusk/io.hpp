// dusk - result output.
#pragma once

#include <array>
#include <filesystem>
#include <vector>

#include "dusk/scf.hpp"

namespace dusk {

/// Molden file: atoms, spherical GTOs ([5D], [7F], [9G]) and the MOs of `wfn` with energy, spin and occupation
/// (2 for occupied orbitals of a restricted wavefunction, 1 for unrestricted, 0 for virtuals). The basis must be
/// spherical with Normalization::Unit and ordered atom by atom (as load_basis gives it); shells up to l = 4,
/// higher l throws std::invalid_argument. Throws std::runtime_error if the file cannot be written.
/// `occupations` (optional) replaces the occupations by given ones, e.g. natural orbitals with fractional occupations
/// (CIRoot::natural_orbitals and occupations in wfn.C[0]): one entry per column of wfn.C[s], [0] only for a restricted
/// wavefunction (0 .. 2 there), written with 12 decimals; a size that does not match throws std::invalid_argument.
void write_molden(const std::filesystem::path& file, const Molecule& mol, const bite::Basis& basis,
                  const Wavefunction& wfn, const std::array<std::vector<double>, 2>* occupations = nullptr);

/// JSON with energy, components, converged, iterations, lowest_hessian_eigenvalue, s_squared, stability_follows, electron counts and orbital energies; with `matrices`
/// also the MO coefficients, densities and Fock matrices (rows as arrays). Non-finite numbers are written as null.
void write_json(const std::filesystem::path& file, const Result& result, bool matrices = false);

}  // namespace dusk
