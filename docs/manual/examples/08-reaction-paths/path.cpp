#include <cstdio>
#include <dusk/path.hpp>

int main(int, char** argv) {
  const dusk::Molecule a = dusk::read_xyz(argv[1]), b = dusk::read_xyz(argv[2]);
  dusk::Options o;
  o.method = "pbe";
  o.verbosity = 0;  // 1, the default, prints every SCF step
  o.convergence = dusk::Convergence::tight();
  dusk::PathOptions po;
  po.workers = 4;
  const dusk::PathResult r = dusk::find_path(a, b, "def2-svp", o, po);
  std::printf("%s, %.1f kcal/mol\n", r.message.c_str(), 627.5095 * r.barrier);
}
