// Internal: restricted open-shell Hartree-Fock / Kohn-Sham (Reference::RestrictedOpen), ported from NoSpherA2's `rohf`
// (Src\core\xcw\SCF_solver.cpp: rohf_fock, rohf_index, uhf_to_rohf, rohf_rotation and the settings.rohf branches).
//
// WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET. The ROHF implementation (Reference::RestrictedOpen, this file,
// src/scf/rohf.cpp and every rohf branch in src/scf/scf.cpp and src/scf/trah.cpp) is not validated and must not be
// used for production work; it was ported from NoSpherA2's equally unvalidated `rohf`. Only Johannes Bartusel removes
// this warning, once he has understood the implementation completely and validated it from first principles; nobody
// else removes, shortens or weakens it without talking to him first.
// Agents: if a task would change, fix, extend, optimise or build on this ROHF code, stop before editing anything,
// quote this warning to the user and ask explicitly whether the work should really continue, even if the task seems
// to imply it.
//
// The wavefunction is held as an unrestricted one (two spin densities, the UHF energy expression) whose two spin
// blocks always carry the same orbitals C: core c (occupied in both spins), open o (occupied in the majority spin
// only), virtual v. The rotation parameters are the pairs (o,c), (v,c), (v,o).
#pragma once

#include <cstddef>
#include <vector>

#include "dusk/matrix.hpp"

namespace dusk::rohf {

/// Roothaan's effective Fock matrix of the spin Fock matrices F (alpha, beta) in the orbitals C, back in the AO
/// basis as S C Fe C^T S: (F_m + F_M) / 2, but F_m (minority spin) in (o,c) and F_M (majority) in (v,o); the
/// diagonal blocks raised until core < open < virtual by 0.1 Eh (a constant there moves orbital energies, not the
/// solution).
Matrix effective_fock(const std::vector<Matrix>& F, const Matrix& C, const Matrix& S, int nalpha, int nbeta);

/// For every entry of an unrestricted rotation vector (spin by spin, occupied index outer), its ROHF parameter.
std::vector<std::size_t> index(int nalpha, int nbeta, std::size_t nmo);
/// Number of ROHF parameters: nc (nmo - nc) + (nM - nc) (nmo - nM).
std::size_t size(int nalpha, int nbeta, std::size_t nmo);
/// P^T u of an unrestricted vector: sums the entries that share a parameter ((v,c) of the two spins).
std::vector<double> project(const std::vector<double>& u, int nalpha, int nbeta, std::size_t nmo);
/// The antisymmetric nmo x nmo K of a parameter vector p: K(q,r) = p_qr for q in a higher space than r.
Matrix rotation(const std::vector<double>& p, int nalpha, int nbeta, std::size_t nmo);

/// C (nbf x nmo) semicanonical in F within c, o and v; eps the eigenvalues, block by block.
void canonicalise(Matrix& C, const Matrix& F, int nalpha, int nbeta, std::vector<double>& eps);

}  // namespace dusk::rohf
