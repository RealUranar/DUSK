// dusk - user options. Every field has a working default; a default-constructed Options runs RHF.
#pragma once

#include <string>

namespace dusk {

enum class Reference { Restricted, Unrestricted };
enum class JKMethod {
  Direct,  ///< integral-direct four-centre J/K (bite::build_jk)
  Stored,  ///< four-centre integrals held in memory
  RI,      ///< density fitting; needs an auxiliary basis (SCF::set_aux_basis)
  Auto     ///< RI if an auxiliary basis was given, else Stored if it fits the memory budget, else Direct
};
enum class Guess { Core, SAD, SmallBasis, Read };
enum class SecondOrder {
  Off,
  Auto,  ///< switch to the trust-region augmented-Hessian solver when DIIS stalls or oscillates
  On     ///< second-order from the first iteration
};

/// All five must hold for convergence (the criteria of NoSpherA2's SCF_solver).
struct Convergence {
  double energy = 1e-7;       ///< |E_n - E_n-1|, hartree
  double commutator = 1e-6;   ///< max |FDS - SDF| in the orthogonal basis (DIIS error)
  double gradient = 7e-5;     ///< max occupied-virtual Fock element
  double density_rms = 1e-6;  ///< RMS change of the density matrix
  double density_max = 1e-5;  ///< largest change of a density-matrix element
  static Convergence sloppy() { return {1e-5, 1e-4, 7e-4, 1e-5, 1e-4}; }
  static Convergence tight() { return {1e-9, 1e-7, 7e-6, 1e-8, 1e-7}; }
};

struct Options {
  /// "hf", or a density functional: a libxc name ("gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp") or one of the
  /// aliases the library knows (pbe, blyp, b3lyp, pbe0, tpss, scan, r2scan, wb97x, ...).
  std::string method = "hf";
  Reference reference = Reference::Restricted;
  JKMethod jk = JKMethod::Auto;
  Guess guess = Guess::SAD;
  std::string guess_basis = "sto-3g";  ///< for Guess::SmallBasis

  Convergence convergence;
  int max_iterations = 100;

  int diis_size = 8;               ///< stored Fock/error pairs
  bool adiis = true;               ///< ADIIS while the commutator is above adiis_threshold, CDIIS below
  double adiis_threshold = 1e-1;
  double damping = 0.0;            ///< fixed density damping factor in [0,1); 0 = dynamic damping only when the energy rises
  double level_shift = 0.0;        ///< hartree, added to the virtual orbitals
  SecondOrder second_order = SecondOrder::Auto;
  /// With SecondOrder::Auto, a run that starts from orbitals (a previous run of the same SCF object, SCF::set_guess)
  /// goes straight to the second-order solver, as NoSpherA2 does (back to DIIS if it does not halve the commutator
  /// in 10 iterations); false: DIIS first, as from a guess. On by default: J/K builds of a scan after its first
  /// point, second order / DIIS: water/def2-SVP density-dependent scan of test_interface.cpp 53 / 61, XCW P1 scan
  /// (NoSpherA2, sto-3g) 115 / 149; a single restart after an electric-field step costs 1-2 more (HF 12 / 11,
  /// PBE 11 / 9).
  bool warm_start_second_order = true;
  /// Result::lowest_hessian_eigenvalue (the saddle-point check after a second-order run, a few response builds)
  /// also for a run that started from orbitals; false: skipped there, such a run follows a converged neighbour.
  bool warm_start_eigenvalue_check = false;

  bool incremental_fock = true;    ///< build J/K from the density difference
  int full_rebuild_every = 8;      ///< iterations between full Fock rebuilds
  double integral_threshold = 1e-12;   ///< Schwarz/density screening threshold handed to bite
  double linear_dependence = 1e-7;     ///< overlap eigenvalues below this are projected out (canonical orthogonalisation)

  int grid_level = 3;              ///< DFT grid, 1 (coarse) .. 5 (reference)
  double memory_mb = 8000;         ///< budget for stored integrals and the RI tensor
  /// JKMethod::Stored (also when Auto picks it): read the integrals from this file if it holds a valid tensor for this
  /// basis, geometry and integral_threshold (bite::StoredJK checks), else compute them and write the file. The format
  /// is bite's; files of other programs are not readable. Empty: compute, write nothing.
  std::string eri_file;
  int threads = 0;                 ///< 0 = OpenMP default
  int verbosity = 1;               ///< 0 silent, 1 one line per iteration, 2 timings
};

}  // namespace dusk
