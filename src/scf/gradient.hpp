// Internal: analytic nuclear gradient (first derivatives) of a converged SCF energy.
#pragma once

#include <vector>

#include <bite/ecp.hpp>

#include "dusk/scf.hpp"
#include "scf/fock.hpp"

namespace dusk {

/// dE/dR, natom x 3 (hartree/bohr), of the energy functional `model` was built for at the converged wavefunction wf:
///   nuclear repulsion + Tr(D dT) + Tr(D dV_nuc) + Tr(D dU_ecp) - Tr(W dS) + two-electron (exact four-index J and K,
///   also the short-range K of a range-separated hybrid) + XC (dft::XC::gradient, grid_response as there),
/// W = sum_s D_s F_s D_s the energy-weighted density. Every integral derivative comes from bite (derivatives.hpp,
/// ecp.hpp). The caller has checked that the method is covered (no density fitting, no perturbation, no ROHF).
Matrix scf_gradient(const Molecule& mol, const bite::Basis& basis, const Options& opt,
                    const std::vector<bite::EcpCenter>& ecp, FockModel& model, const Wavefunction& wf, bool grid_response);

}  // namespace dusk
