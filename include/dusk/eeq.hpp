// dusk - atomic charges from the electronegativity-equilibration (EEQ) model of D4.
//
//   dusk::Molecule mol = dusk::read_xyz("water.xyz");
//   std::vector<double> q = dusk::eeq_charges(mol);     // fractional charges in e, sum = mol.charge
//
// Model: Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019) (the charges D4 uses). Charges q minimise
//   sum_i (-chi_i - kcn_i sqrt(CN_i)) q_i + 1/2 sum_i (eta_i + sqrt(2/pi)/rad_i) q_i^2
//        + 1/2 sum_{i != j} q_i q_j erf(r_ij / sqrt(rad_i^2 + rad_j^2)) / r_ij       with  sum_i q_i = Q
// (Gaussian charges of width rad). CN is an error-function coordination number built from covalent radii. The four
// parameters per element (chi, eta, kcn, rad) are the published ones for Z = 1..103 (data/eeq/README.md: source,
// commit and licence). Non-periodic structures only. No tuning. eeq_add_gradient: the derivative of an energy through them.
// Units: Molecule::atoms[i].position in bohr (as everywhere in dusk), charges in e.
#pragma once

#include <vector>

#include "dusk/scf.hpp"

namespace dusk {

/// EEQ coordination numbers: erf counting function with 4/3 of the Pyykko-Atsumi covalent radii, exponent 7.5,
/// soft cap at 8 (the numbers eeq_charges uses; they are not the D4 dispersion CNs).
/// Throws std::invalid_argument for an atom with Z outside 1..103.
std::vector<double> eeq_coordination_numbers(const Molecule& mol);

/// EEQ partial charges (e) for the total charge `total_charge` (any real value; Molecule::charge is the integer one).
/// Throws std::invalid_argument for an atom with Z outside 1..103 and std::runtime_error if the linear solve fails.
std::vector<double> eeq_charges(const Molecule& mol, double total_charge);
/// Same with total charge Molecule::charge.
std::vector<double> eeq_charges(const Molecule& mol);

/// Adds sum_i dE/dq_i dq_i/dR to `gradient` (natom x 3, per bohr) for an energy with the derivatives `dEdq` with respect to
/// the charges `q` = eeq_charges(mol, ...): one linear solve for all coordinates. Throws std::invalid_argument for sizes
/// that do not match, else as eeq_charges.
void eeq_add_gradient(const Molecule& mol, const std::vector<double>& q, const std::vector<double>& dEdq, Matrix& gradient);

}  // namespace dusk
