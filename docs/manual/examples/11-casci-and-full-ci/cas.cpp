// cas molecule.xyz basis core orbitals electrons: the lowest states of a CASCI; without the last three: full CI
#include <cstdio>
#include <cstdlib>
#include <dusk/ci.hpp>
#include <dusk/scf.hpp>

int main(int argc, char** argv) {
  const dusk::Molecule mol = dusk::read_xyz(argv[1], 0, 3);  // charge 0, triplet
  dusk::Options o;
  o.reference = dusk::Reference::RestrictedOpen;  // both electrons of the broken bond get an orbital of their own
  o.convergence = dusk::Convergence::tight();
  dusk::SCF scf(mol, dusk::load_basis(mol, argv[2]), o);  // Hartree-Fock with exact integrals
  const dusk::Result hf = scf.run();

  dusk::CIOptions c;
  c.spin = 0;  // as many electrons up as down: singlets and triplets
  c.nroots = 3;
  if (argc > 5) {
    c.frozen_core = std::atoi(argv[3]);       // orbitals that stay doubly occupied
    c.active_orbitals = std::atoi(argv[4]);   // the next ones, in which the active electrons
    c.active_electrons = std::atoi(argv[5]);  // may sit in every possible way
  }
  const dusk::CIResult r = dusk::ci(scf, hf, c);
  for (const dusk::CIRoot& x : r.roots) {
    std::printf("S^2 = %.2f  E = %.6f hartree  occupations", std::abs(x.s_squared), x.energy);
    for (int i = r.frozen_core; i < r.frozen_core + r.active_orbitals && i < r.frozen_core + 6; ++i) std::printf(" %.2f", x.occupations[i]);
    std::printf("\n");
  }
}
