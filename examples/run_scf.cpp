// run_scf <xyz> <basis> [uhf] [charge] [mult]
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "dusk/ecp.hpp"
#include "dusk/scf.hpp"

int main(int argc, char** argv) {
  if (argc < 3) {
    std::puts("usage: run_scf <xyz> <basis> [uhf] [charge] [mult]");
    return 2;
  }
  int i = 3;
  dusk::Options opt;
  if (i < argc && std::string(argv[i]) == "uhf") opt.reference = dusk::Reference::Unrestricted, ++i;
  const char* verbosity = std::getenv("DUSK_VERBOSITY");
  opt.verbosity = verbosity ? std::atoi(verbosity) : 1;  // 2: section timers
  if (const char* v = std::getenv("DUSK_THREADS")) opt.threads = std::atoi(v);
  if (const char* v = std::getenv("DUSK_METHOD")) opt.method = v;
  if (const char* v = std::getenv("DUSK_GRID")) opt.grid_level = std::atoi(v);
  if (const char* v = std::getenv("DUSK_RADIAL")) opt.grid_radial_points = std::atoi(v);  // radial points per atom
  if (const char* v = std::getenv("DUSK_SOSCF")) opt.soscf = std::atoi(v) != 0;
  if (std::getenv("DUSK_TIGHT")) opt.convergence = dusk::Convergence::tight();
  const char* aux = std::getenv("DUSK_AUX");  // auxiliary basis name: RI-JK
  const int charge = i < argc ? std::atoi(argv[i++]) : 0;
  const int mult = i < argc ? std::atoi(argv[i++]) : 1;
  try {
    const auto t0 = std::chrono::steady_clock::now();
    const auto mol = dusk::read_xyz(argv[1], charge, mult);
    dusk::SCF scf(mol, dusk::load_basis(mol, argv[2]), opt);
    if (aux) scf.set_aux_basis(dusk::load_basis(mol, aux));
    if (const char* ecp = std::getenv("DUSK_ECP")) scf.set_ecp(dusk::load_ecp(mol, ecp));  // ECP name or file
    const auto r = scf.run();
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    for (const auto& [name, e] : r.components) std::printf("%-14s %20.10f\n", name.c_str(), e);
    std::printf("%-14s %20.10f  (%s in %d iterations, %.2f s)\n", "total", r.energy,
                r.converged ? "converged" : "NOT converged", r.iterations, secs);
    return r.converged ? 0 : 1;
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
}
