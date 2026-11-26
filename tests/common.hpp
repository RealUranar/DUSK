#pragma once

#include <array>
#include <vector>

#include "molscf/scf.hpp"

namespace testing_molscf {

inline molscf::Molecule make_mol(const std::vector<std::pair<int, std::array<double, 3>>>& angstrom, int charge = 0,
                                 int mult = 1) {
  molscf::Molecule m;
  m.charge = charge;
  m.multiplicity = mult;
  for (const auto& [Z, p] : angstrom)
    m.atoms.push_back({Z, {p[0] * gtoint::bohr_per_angstrom, p[1] * gtoint::bohr_per_angstrom, p[2] * gtoint::bohr_per_angstrom}});
  return m;
}

inline molscf::Molecule water() {
  return make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}});
}
inline molscf::Molecule methyl() {
  return make_mol({{6, {0, 0, 0}}, {1, {1.079, 0, 0}}, {1, {-0.5395, 0.934441, 0}}, {1, {-0.5395, -0.934441, 0}}}, 0, 2);
}

inline molscf::Options tight(bool uhf = false) {
  molscf::Options o;
  o.convergence = molscf::Convergence::tight();
  o.integral_threshold = 1e-14;
  o.verbosity = 0;
  if (uhf) o.reference = molscf::Reference::Unrestricted;
  return o;
}

inline molscf::Result run(const molscf::Molecule& m, const char* basis, const molscf::Options& o) {
  molscf::SCF scf(m, molscf::load_basis(m, basis), o);
  return scf.run();
}

}  // namespace testing_molscf
