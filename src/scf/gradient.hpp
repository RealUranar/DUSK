// Internal: analytic nuclear gradient (first derivatives) of a converged SCF energy.
#pragma once

#include <vector>

#include <bite/ecp.hpp>

#include "dusk/scf.hpp"
#include "scf/fock.hpp"

namespace dusk {

/// dE/dR, natom x 3 (hartree/bohr), of the energy functional `model` was built for at the converged wavefunction wf:
///   nuclear repulsion + Tr(D dT) + Tr(D dV_nuc) + Tr(D dU_ecp) - Tr(W dS) + two-electron (J, K and the short-range K
///   of a range-separated hybrid, each as the model's builder computed it: exact four-index integrals, or density
///   fitting with the derivatives of (mu nu|P) and (P|Q)) + XC (dft::XC::gradient, grid_response as there),
/// W = sum_s D_s F_s D_s the energy-weighted density. Every integral derivative comes from bite (derivatives.hpp,
/// ecp.hpp). The caller has checked that the method is covered (no perturbation, no ROHF). Throws
/// std::invalid_argument for a fit with dropped metric directions and for fitted exchange whose tensor is not in core.
Matrix scf_gradient(const Molecule& mol, const bite::Basis& basis, const Options& opt,
                    const std::vector<bite::EcpCenter>& ecp, FockModel& model, const Wavefunction& wf, bool grid_response);

}  // namespace dusk
