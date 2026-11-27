// dusk - input from NoSpherA2 for the SCF of its X-ray constrained wavefunction (XCW) fit.
//
// NoSpherA2 keeps the settings file (`-XCW_settings`, parsed in its options_parse.cpp) and the basis library. It parses
// the file as it does for its own SCF, into options::SCF_settings with every preset applied, and hands DUSK the result:
// Settings copies the SCF part field for field (names as in SCF_settings, the file keyword in each comment), Input adds
// the atoms and the bases as bite::BasisSet (element -> shells). make_scf builds the SCF from them. DUSK has no parser
// for the file and reads nothing from NoSpherA2 itself.
//
//   dusk::nosphera2::Input in;
//   in.atoms = ...;                                      // Z and bohr, NoSpherA2's atom order
//   in.settings.quant_diff = s.quant_diff; ...           // one line per options::SCF_settings field
//   in.basis = ...;                                      // `basis_set` (overrides applied) as element -> shells
//   dusk::SCF scf = dusk::nosphera2::make_scf(in);
//   const std::size_t p = scf.add_perturbation(xcw, 0.0); // the XCW criterion, strength lambda
//   for (double lambda : steps) { scf.set_strength(p, lambda); const dusk::Result r = scf.run(); ... }
//
// What each setting does in DUSK, and what does not carry over: docs/conventions.md, "NoSpherA2 XCW settings".
#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include <bite/basis.hpp>
#include <bite/basis_io.hpp>
#include <bite/ecp.hpp>

#include "dusk/options.hpp"
#include "dusk/scf.hpp"

namespace dusk::nosphera2 {

/// `rhf`, `uhf`, `rohf`. ROHF: HIGHLY EXPERIMENTAL, DO NOT USE YET (see Reference::RestrictedOpen).
enum class Spin { RHF, UHF, ROHF };

/// The SCF part of NoSpherA2's XCW settings, as options::SCF_settings holds it after parsing: presets applied, then the
/// single keywords on top. The defaults are SCF_settings' own (a parsed file always sets the damping block through
/// its speed preset, `normal_conv` unless another is given).
struct Settings {
  // convergence: the presets `sloppy`, `normal` (default), `tight`, `very_tight`, then
  double quant_diff = 1e-6;        ///< `conv`: change of E + lambda * criterion
  double max_diis_error = 1e-5;    ///< `conv_diis`
  double gradient = 7e-5;          ///< `gradient`
  double RMSP_diff = 1e-6;         ///< `rmsp_diff`
  double MaxP_diff = 1e-5;         ///< `maxp_diff`
  int max_scf_iterations = 100;    ///< `max_iter`
  // damping and level shift: the presets `slow_conv`, `normal_conv` (default), `fast_conv`, then
  double alpha_damp = 0;           ///< `damp`
  double level_shift = 0;          ///< `shift`
  double diis_stop_damping = 0;    ///< `diis_damping`: the DIIS error below which the damping stops
  double diis_stop_shift = 0;      ///< `diis_shift`: the DIIS error below which the level shift stops
  bool method_apply_damping = true, method_apply_shift = true;  ///< both false under `fast_conv`
  int charge = 0;                  ///< `charge`
  int multiplicity = 1;            ///< `mult`
  Spin spin = Spin::RHF;           ///< `rhf` / `uhf` / `rohf` (SCF_settings: hf_type and rohf)
  int diis_size = 8;               ///< `DIIS_size`
  bool use_diis = true;            ///< false: `nodiis`
  bool use_soscf = true;           ///< false: `nososcf`
  bool use_trah = true;            ///< false: `notrah`
  bool stability_check = false;    ///< `stability_check`
  double broken_symmetry = 0;      ///< `broken_symmetry [angle]` (45 without an angle), 0 = off
  bool check_hessian = false;      ///< `check_hessian`
  std::string guess_basis_name;    ///< `guess_basis`: the basis itself is Input::guess_basis
  std::string df_basis_name;       ///< `df_basis`: the basis itself is Input::df_basis
  std::string hessian_df_basis_name;  ///< `hessian_df_basis`: not supported, make_scf notes it
  std::filesystem::path eri_read_path, eri_save_path;  ///< `read_eri`, `save_eri`
  bool incremental = true;         ///< not a file keyword: NoSpherA2's -xcw_incremental
};

/// Options that make DUSK's SCF do what NoSpherA2's SCF_solver does with these settings (docs/conventions.md lists
/// every field). `notes` (optional) gets one line per setting DUSK does not carry over or carries over differently.
/// Leaves method, threads, memory and the integral threshold at Options' defaults; verbosity 0 (NoSpherA2 logs through
/// SCF::set_iteration_callback). Throws std::invalid_argument for values DUSK cannot represent (damping >= 1).
Options to_options(const Settings& s, std::vector<std::string>* notes = nullptr);

/// Everything NoSpherA2 hands over for one XCW fit.
struct Input {
  std::vector<bite::Atom> atoms;   ///< atomic number and position in bohr, NoSpherA2's atom order
  Settings settings;
  /// The orbital basis (`basis_set`, `basis_overrides` applied by NoSpherA2): element -> shells, each shell's coefficients
  /// referring to normalised primitives (bite's Normalization::Unit, as NoSpherA2's library and Gaussian94 files).
  /// Shells are laid out atom by atom in the element's order, the order of NoSpherA2's BasisSet::to_AOBasis.
  bite::BasisSet basis;
  std::optional<bite::BasisSet> df_basis;     ///< `df_basis`: density fitting of J and K (JKMethod::RI)
  std::optional<bite::BasisSet> guess_basis;  ///< `guess_basis`: the small-basis guess of the first run
  bite::EcpSet ecp;                           ///< effective core potentials; empty: all-electron
  std::optional<Wavefunction> start;          ///< `load_wfn`: the orbitals of the first run (this basis)
  std::string method = "hf";                  ///< XCW is Hartree-Fock; any method of Options::method works
  int threads = 0;                            ///< Options::threads (NoSpherA2's -cpus; 0 = OpenMP default)
  double integral_threshold = 0;              ///< Options::integral_threshold, 0 = its default (-xcw_int_precision)
  double memory_mb = 0;                       ///< Options::memory_mb, 0 = its default (-mem)
};

/// The molecule of `in`: its atoms with charge and multiplicity from the settings.
Molecule molecule(const Input& in);
/// The SCF of `in`, ready for the XCW perturbation and run(): to_options(in.settings) with the method, threads,
/// threshold and memory of `in`, the bases, the ECPs and the start orbitals set. `notes` as in to_options.
/// Throws std::invalid_argument for an element missing from a basis or settings DUSK cannot represent.
SCF make_scf(const Input& in, std::vector<std::string>* notes = nullptr);

}  // namespace dusk::nosphera2
