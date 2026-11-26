#pragma once

#include <array>
#include <vector>

#include "dusk/scf.hpp"

namespace testing_dusk {

inline dusk::Molecule make_mol(const std::vector<std::pair<int, std::array<double, 3>>>& angstrom, int charge = 0,
                                 int mult = 1) {
  dusk::Molecule m;
  m.charge = charge;
  m.multiplicity = mult;
  for (const auto& [Z, p] : angstrom)
    m.atoms.push_back({Z, {p[0] * bite::bohr_per_angstrom, p[1] * bite::bohr_per_angstrom, p[2] * bite::bohr_per_angstrom}});
  return m;
}

inline dusk::Molecule water() {
  return make_mol({{8, {0, 0, 0.117790}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}});
}
inline dusk::Molecule methyl() {
  return make_mol({{6, {0, 0, 0}}, {1, {1.079, 0, 0}}, {1, {-0.5395, 0.934441, 0}}, {1, {-0.5395, -0.934441, 0}}}, 0, 2);
}

inline dusk::Options tight(bool uhf = false) {
  dusk::Options o;
  o.convergence = dusk::Convergence::tight();
  o.integral_threshold = 1e-14;
  o.verbosity = 0;
  if (uhf) o.reference = dusk::Reference::Unrestricted;
  return o;
}

inline dusk::Result run(const dusk::Molecule& m, const char* basis, const dusk::Options& o) {
  dusk::SCF scf(m, dusk::load_basis(m, basis), o);
  return scf.run();
}

}  // namespace testing_dusk
