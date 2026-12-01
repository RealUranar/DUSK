// dusk - density-fitted (RI) closed-shell MP2, CCSD and CCSD(T) energies on a converged RHF wavefunction (issue #10).
//
//   bite::Basis aux = dusk::load_basis(mol, "def2-svp-rifit");
//   dusk::DFCorrelationResult r = dusk::df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1, .ccsd = true});
//
// Every two-electron integral of the correlation treatment is fitted, (pq|rs) ~ sum_P B_pq^P B_rs^P with the Coulomb
// metric (src/post/df_ints.hpp); the orbitals and the reference energy are those of `hf` (exact integrals). MP2 is the
// RI-MP2 of Feyereisen, Fitzgerald, Komornicki, Chem. Phys. Lett. 208, 359 (1993). CCSD and (T) are the closed-shell
// equations of dusk::cc (src/post/cc_rhf.cpp) fed with the fitted (pq|rs): the same numbers as pyscf's
// dfccsd.RCCSD / ccsd_t with the same auxiliary basis. Energies only (no densities). It is the anchor of the density-
// fitted local correlation (LocalCorrelationOptions::aux_basis): fitted canonical first, then local.
#pragma once

#include "dusk/scf.hpp"

namespace dusk {

struct DFCorrelationOptions {
  const bite::Basis* aux_basis = nullptr;  ///< fitting basis (not owned; required), e.g. load_basis(mol, "def2-svp-rifit")
  int frozen_core = 0;
  bool ccsd = false;             ///< also CCSD (all (pq|rs) over the active orbitals are built: n^4 memory)
  bool triples = false;          ///< also (T) (needs ccsd)
  double conv_energy = 1e-11;
  double conv_residual = 1e-10;
  int max_iter = 100;
};

struct DFCorrelationResult {
  double e_hf = 0;
  double e_mp2 = 0;              ///< MP2 correlation energy = e_mp2_os + e_mp2_ss
  double e_mp2_os = 0, e_mp2_ss = 0;
  double e_ccsd = 0;             ///< CCSD correlation energy (0 unless ccsd)
  double e_triples = 0;          ///< (T) (0 unless triples)
  int naux = 0;
  int iterations = 0;
};

/// `hf`: converged restricted closed-shell Hartree-Fock with exact integrals (as for dusk::mp2 / dusk::cc);
/// std::invalid_argument otherwise, or without aux_basis, or triples without ccsd, or an aux basis of another angular
/// type. std::runtime_error if the CCSD equations do not converge or the fitting metric is singular.
DFCorrelationResult df_correlation(SCF& scf, const Result& hf, const DFCorrelationOptions& options);

}  // namespace dusk
