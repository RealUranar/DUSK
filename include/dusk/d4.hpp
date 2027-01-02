// dusk - D4 dispersion energy (DFT-D4 with EEQ charges, Becke-Johnson rational damping, ATM three-body term).
//
//   dusk::Molecule mol = dusk::read_xyz("water.xyz");
//   dusk::D4Parameters p = dusk::d4_parameters("pbe0");       // or {s6, s8, a1, a2, s9} yourself
//   dusk::D4Result r = dusk::d4_dispersion(mol, p);            // r.energy in Eh = r.e2 + r.e3
//   r = dusk::d4_dispersion(mol, p, mol.charge, true);         // and r.gradient (natom x 3)
//
// Model: Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019) and 147, 034112 (2017): reference polarizabilities
// alpha(i omega) of every element in several reference environments, Gaussian-weighted in the covalent coordination
// number and scaled with the EEQ charge (dusk::eeq_charges), Casimir-Polder integration to C6, C8 from <r^4>/<r^2>,
//   E2 = -1/2 sum_{i != j} [ s6 C6_ij / (r^6 + R0^6) + s8 C8_ij / (r^8 + R0^8) ],   R0 = a1 sqrt(C8/C6) + a2
// and the Axilrod-Teller-Muto term E3 with s9 (C9 from the charge-neutral C6, zero damping). All reference data are
// embedded (src/d4/d4_params.cpp, generated; data/d4/README.md: source, commit and licence).
// Non-periodic structures, Z = 1..103, energy and nuclear gradient. Units: Molecule::atoms[i].position in bohr,
// energies in Eh, C6 in Eh bohr^6.
#pragma once

#include <string>
#include <vector>

#include "dusk/scf.hpp"

namespace dusk {

/// Damping and scaling parameters of D4 with rational (Becke-Johnson) damping.
struct D4Parameters {
  double s6 = 1.0;  ///< scaling of the dipole-dipole term
  double s8 = 1.0;  ///< scaling of the dipole-quadrupole term
  double a1 = 0.4;  ///< critical radius: a1 * sqrt(C8/C6) + a2
  double a2 = 5.0;  ///< bohr
  double s9 = 1.0;  ///< scaling of the three-body (ATM) term; 0 switches it off
};

struct D4Result {
  double energy = 0;  ///< e2 + e3 (Eh)
  double e2 = 0;      ///< two-body energy (Eh)
  double e3 = 0;      ///< Axilrod-Teller-Muto three-body energy (Eh)
  Matrix gradient;    ///< dE/dR, natom x 3 (Eh/bohr), with the response of the charges; empty unless requested
  std::vector<double> c6;       ///< natom x natom (row-major) charge-scaled C6 used in e2 (diagonal included)
  std::vector<double> charges;  ///< EEQ charges (e)
  std::vector<double> cn;       ///< D4 covalent coordination numbers
};

/// Published D4 parameters (bj-eeq-atm; s6 = 1, s9 = 1 unless the functional says otherwise) of a functional, case
/// insensitive and ignoring '-' and '_' ("pbe", "pbe0", "b3lyp", "pbe0-dh", "r2scan", "wb97x", "hf", ... see
/// data/d4/README.md).
/// "wb97x" (alias "wb97x-2008") is the set fitted for the original 2008 functional = DUSK's / libxc's wb97x; note that
/// dftd4-python calls that set "wb97x-2008" and uses "wb97x" for the 2013 set, which is not available here (throws).
/// Throws std::invalid_argument for an unknown name.
D4Parameters d4_parameters(const std::string& functional);

/// D4 dispersion energy for the total charge `total_charge` (enters the EEQ charges only), and with `gradient` its nuclear gradient.
/// Throws std::invalid_argument for an atom with Z outside 1..103 or two coinciding atoms.
D4Result d4_dispersion(const Molecule& mol, const D4Parameters& params, double total_charge, bool gradient = false);
/// Same with total charge Molecule::charge.
D4Result d4_dispersion(const Molecule& mol, const D4Parameters& params);

/// D4 covalent coordination numbers (erf counting with an electronegativity-difference weight, cutoff 30 bohr).
std::vector<double> d4_coordination_numbers(const Molecule& mol);

}  // namespace dusk
