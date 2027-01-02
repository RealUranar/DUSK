#include <cstdio>
#include <dusk/d4.hpp>
#include <dusk/hessian.hpp>
#include <dusk/opt.hpp>

int main(int, char** argv) {
  const dusk::Molecule start = dusk::read_xyz(argv[1]);
  dusk::Options o;
  o.method = "b3lyp";
  o.verbosity = 0;  // 1, the default, prints every SCF step
  o.convergence = dusk::Convergence::tight();
  const auto make = [&](const dusk::Molecule& m) {  // the calculation at one structure
    dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
    scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
    return scf;
  };
  const auto d4 = [](const dusk::Molecule& m) {  // what is added to its energy and gradient
    const auto d = dusk::d4_dispersion(m, dusk::d4_parameters("b3lyp"), 0.0, true);
    return dusk::EnergyGradient{d.energy, d.gradient};
  };
  dusk::OptOptions oo;
  oo.convergence = dusk::OptConvergence::tight();
  const dusk::OptResult r = dusk::optimize_scf(start, make, oo, d4);
  std::printf("%s, E = %.6f hartree\n", r.message.c_str(), r.energy);
}
