#include <cstdio>
#include <dusk/scf.hpp>

int main(int, char** argv) {
  const dusk::Molecule mol = dusk::read_xyz(argv[1]);  // angstrom in the file, bohr in the program
  dusk::Options opt;
  opt.method = "b3lyp";
  opt.verbosity = 0;  // 1, the default, prints every SCF step
  dusk::SCF scf(mol, dusk::load_basis(mol, "def2-tzvp"), opt);
  const dusk::Result r = scf.run();
  std::printf("E = %.6f hartree, converged: %d\n", r.energy, r.converged);
}
