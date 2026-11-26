// field_scan <xyz> <basis> <Fmax> <nsteps> [molden-out]: RHF in a growing homogeneous field along z (a.u.)
#include <cstdio>
#include <cstdlib>

#include "molscf/io.hpp"

int main(int argc, char** argv) {
  if (argc < 5) {
    std::puts("usage: field_scan <xyz> <basis> <Fmax> <nsteps> [molden-out]");
    return 2;
  }
  try {
    const auto mol = molscf::read_xyz(argv[1]);
    molscf::SCF scf(mol, molscf::load_basis(mol, argv[2]));
    const std::size_t p = scf.add_perturbation(molscf::electric_field(scf, {0, 0, 1}), 0.0);
    const double fmax = std::atof(argv[3]);
    const int n = std::atoi(argv[4]);
    const auto pts = molscf::scan(scf, p, 0.0, fmax / n, [&](const molscf::ScanPoint& s) { return s.strength < fmax * (1 - 1e-9); });
    for (const auto& s : pts) std::printf("F_z = %9.5f  E = %18.10f  (%d iterations)\n", s.strength, s.result.energy, s.result.iterations);
    if (argc > 5 && !pts.empty()) molscf::write_molden(argv[5], mol, scf.basis(), pts.back().result.wfn);
    return pts.empty() ? 1 : 0;
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
}
