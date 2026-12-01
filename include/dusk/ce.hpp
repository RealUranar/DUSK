// dusk - polarisation energy of the CrystalExplorer (CE) interaction-energy model.
//
//   dusk::Result ra = scf_a.run(), rb = scf_b.run();              // the two monomers, each on its own
//   dusk::CEPolarisation p = dusk::ce_polarisation(mol_a, basis_a, ra.wfn.total_density(),
//                                                  mol_b, basis_b, rb.wfn.total_density());
//   p.energy;                                                     // Eh, NOT scaled by the model's k_pol
//
// Definition (Turner, Grabowsky, Jayatilaka, Spackman, J. Phys. Chem. Lett. 5, 4249 (2014); Mackenzie, Spackman,
// Jayatilaka, Spackman, IUCrJ 4, 575 (2017)):
//   E_pol = -1/2 sum_{i in A} alpha_i |F_B(R_i)|^2  -  1/2 sum_{j in B} alpha_j |F_A(R_j)|^2
// F_B(R) is the electric field of the unperturbed charge distribution of monomer B (nuclei and electron density of
// its own wavefunction) at the nucleus R of an atom of A, alpha_i an isotropic atomic polarisability. Everything in
// atomic units (field Eh/(e bohr), alpha bohr^3, energy Eh). The CE models multiply the term by a fitted factor
// (k_pol = 0.740 for CE-B3LYP, 0.651 for CE-HF in the 2017 paper); that factor is left to the caller.
//
// Polarisabilities: the CE model uses the values for isolated neutral atoms compiled by Thakkar and Lupinetti (2006)
// and, for a monomer that is a single atom carrying a charge, the ion values of Table 1 of the 2017 paper.
// ce_polarisability holds only the elements whose value could be traced to a readable source; data/ce/README.md
// lists every number with its source and how far it was checked. Other elements: pass your own values.
#pragma once

#include <array>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

/// Electric field F = -grad phi (atomic units) of a molecule at `points` (bohr): the nuclei as point charges
/// (Molecule::z_eff, so ECP cores count as part of the nucleus) plus the electrons of the TOTAL AO density D
/// (nbf x nbf, alpha + beta; Wavefunction::total_density()). The electronic part comes from
/// bite::nuclear_charge_deriv. Throws std::invalid_argument if D does not fit the basis or a point lies on a nucleus.
/// threads: 0 = OpenMP default.
std::vector<std::array<double, 3>> molecular_field(const Molecule& mol, const bite::Basis& basis, const Matrix& D,
                                                   const std::vector<std::array<double, 3>>& points, int threads = 0);

/// Isotropic polarisability (bohr^3) the CE model uses for element Z: the isolated neutral atom for ion_charge = 0,
/// the monatomic ion otherwise (Li+ .. Cs+, Be2+ .. Ba2+, F- .. I-). Throws std::invalid_argument when the value is
/// not in the table (data/ce/README.md).
double ce_polarisability(int Z, int ion_charge = 0);

/// One value per atom of `mol`: the ion value if the molecule is a single atom with a charge (the 2017 paper uses
/// ion values only for species that are unambiguously monatomic ions), the neutral-atom value in every other case,
/// also for the atoms of a charged molecule. Throws like ce_polarisability.
std::vector<double> ce_polarisabilities(const Molecule& mol);

/// -1/2 sum_i alpha[i] |field[i]|^2. Throws std::invalid_argument if the sizes differ.
double ce_polarisation_energy(const std::vector<double>& alpha, const std::vector<std::array<double, 3>>& field);

struct CEPolarisation {
  double energy = 0;                 ///< energy_a + energy_b (Eh), without k_pol
  double energy_a = 0, energy_b = 0; ///< atoms of A in the field of B; atoms of B in the field of A
  std::vector<std::array<double, 3>> field_a, field_b;  ///< field of the partner at each atom of A / of B
  std::vector<double> alpha_a, alpha_b;                 ///< the polarisabilities that were used
};

/// CE polarisation energy of the pair A, B from the monomers' own densities (total AO densities, see
/// molecular_field). alpha_a / alpha_b: one polarisability per atom; empty = ce_polarisabilities(a / b).
CEPolarisation ce_polarisation(const Molecule& a, const bite::Basis& basis_a, const Matrix& D_a, const Molecule& b,
                               const bite::Basis& basis_b, const Matrix& D_b, std::vector<double> alpha_a = {},
                               std::vector<double> alpha_b = {}, int threads = 0);

}  // namespace dusk
