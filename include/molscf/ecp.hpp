// molscf - effective core potentials.
//
//   molscf::SCF scf(mol, molscf::load_basis(mol, "def2-svp"));
//   scf.set_ecp(molscf::load_ecp(mol, "def2-svp"));      // iodine, Rb-Rn: ECP matrix, Z - ncore, valence electrons
//
// The bundled def2 files contain the orbital basis and the def2 ECP of Rb-Rn in one Gaussian94 file, so the same name
// serves both calls. Atoms whose element has no ECP in the file get none; an all-electron basis name gives an empty
// list and set_ecp then changes nothing.
#pragma once

#include <string>
#include <vector>

#include "molscf/scf.hpp"

namespace molscf {

/// One gtoint::EcpCenter per atom of `mol` with an ECP in the file (atom order, position = atom position).
/// `name_or_file` as in load_basis. Throws std::runtime_error if the file cannot be read or parsed.
std::vector<gtoint::EcpCenter> load_ecp(const Molecule& mol, const std::string& name_or_file);

}  // namespace molscf
