// Water RHF/STO-3G through the public C++ API of an installed DUSK. The reference is the occ energy that
// tests/test_reference.cpp checks (tests/ref/occ_hf.json, entry "water"), to 1e-7.
#include <cmath>
#include <cstdio>

#include <dusk/scf.hpp>

int main() {
  dusk::set_basis_directory(INSTALL_CHECK_BASIS_DIR);  // the installed copy: share/dusk/basis
  dusk::Molecule mol;
  const double f = bite::bohr_per_angstrom;
  mol.atoms.push_back({8, {0.0, 0.0, 0.117790 * f}});
  mol.atoms.push_back({1, {0.0, 0.755453 * f, -0.471161 * f}});
  mol.atoms.push_back({1, {0.0, -0.755453 * f, -0.471161 * f}});
  dusk::Options opt;
  opt.convergence = dusk::Convergence::tight();
  opt.integral_threshold = 1e-14;
  opt.verbosity = 0;
  dusk::SCF scf(mol, dusk::load_basis(mol, "sto-3g"), opt);
  const dusk::Result r = scf.run();
  const double ref = -74.963146800103;
  std::printf("install_check: E(water RHF/STO-3G) = %.10f  reference %.10f  deviation %.2e  %s\n", r.energy, ref,
              r.energy - ref, r.converged && std::abs(r.energy - ref) < 1e-7 ? "OK" : "FAILED");
  return r.converged && std::abs(r.energy - ref) < 1e-7 ? 0 : 1;
}
