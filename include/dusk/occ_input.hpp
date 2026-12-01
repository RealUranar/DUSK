// dusk - reader for the TOML input files of occ (github.com/peterspackman/occ), so that an occ SCF input runs
// through DUSK:
//
//   std::vector<std::string> notes;
//   dusk::Input in = dusk::read_occ_input("water.toml", &notes);   // geometry, basis, ECP, options
//   dusk::Result r = dusk::make_scf(in).run();
//
// The format is the one occ's own TOML reader takes (top-level `threads` and `verbosity`, everything else in the
// table [scf]); docs/user-guide.md, section "occ input files", lists every key and what DUSK does with it. In short:
//   * read: threads, verbosity, input (an XYZ file; `geometry_filename` is taken as the same key), method, basis,
//     df-basis, basis_set_directory, charge, multiplicity, unrestricted, spherical, integral_precision, driver;
//   * refused with an error: anything that would change the model and has no counterpart here (a solvent, XDM,
//     orbital smearing, point charges, a driver other than "energy", frequencies, post-HF methods, cartesian d
//     functions), every table other than [scf], and every key occ's reader does not know (a typo must not
//     silently change a calculation);
//   * accepted and ignored, reported in `notes`: keys that only choose output files, occ's grid and optimiser
//     settings, performance switches.
// Basis names are looked up as Gaussian94 files exactly as load_basis does (occ's own JSON basis files are not
// read); an ECP in the orbital basis file is applied, as occ does. No third-party TOML library is used: the parser
// covers comments, tables, bare/quoted/dotted keys, basic and literal strings, integers, floats, booleans and
// arrays, and says so (with the line) when a file uses anything else (multi-line strings, inline tables, arrays of
// tables, dates, hexadecimal numbers).
#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "dusk/input.hpp"

namespace dusk {

/// Reads an occ TOML input file; relative file names in it are taken relative to the directory of `file`. `notes`,
/// if given, receives one line per key that was accepted without effect and per choice the reader made for the
/// user (unrestricted implied by the multiplicity, ECP taken from the basis file). Throws std::runtime_error
/// "<file>:<line>: <what>" for a file that cannot be read, malformed TOML, a wrong value type, an unknown or
/// unsupported key, a missing geometry or basis file.
Input read_occ_input(const std::filesystem::path& file, std::vector<std::string>* notes = nullptr);

/// The same for TOML text; `directory` is where relative file names are looked up, and messages start with
/// "occ input:<line>:".
Input parse_occ_input(const std::string& text, const std::filesystem::path& directory = ".",
                      std::vector<std::string>* notes = nullptr);

}  // namespace dusk
