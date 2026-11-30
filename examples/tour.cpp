// tour <xyz>: the public C++ API in one program (the examples of README.md and docs/user-guide.md, compiled).
// Runs in a few seconds for water: RHF, PBE with density fitting, a UHF cation, an electric field, MP2, CCSD(T),
// Molden and JSON output.
#include <cstdio>

#include "dusk/autoaux.hpp"
#include "dusk/cc.hpp"
#include "dusk/io.hpp"
#include "dusk/mp2.hpp"
#include "dusk/scf.hpp"

int main(int argc, char** argv) {
  if (argc < 2) {
    std::puts("usage: tour <xyz>   (e.g. tests/ref/geom/water.xyz)");
    return 2;
  }
  try {
    // 1. Hartree-Fock: defaults are RHF, SAD guess, DIIS, exact integrals
    dusk::Molecule mol = dusk::read_xyz(argv[1]);  // angstrom in the file, bohr in memory
    dusk::SCF hf(mol, dusk::load_basis(mol, "def2-svp"));
    dusk::Result r = hf.run();
    std::printf("RHF    E = %.10f  (%s, %d iterations)\n", r.energy, r.converged ? "converged" : "NOT converged",
                r.iterations);
    for (const auto& [name, e] : r.components) std::printf("         %-13s %16.10f\n", name.c_str(), e);

    // 2. Kohn-Sham DFT with density fitting (RI-J/K)
    dusk::Options dft;
    dft.method = "pbe";  // or b3lyp, pbe0, r2scan, wb97x, any libxc name
    dft.grid_level = 3;
    dft.verbosity = 0;
    dusk::SCF ks(mol, dusk::load_basis(mol, "def2-svp"), dft);
    ks.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));  // or dusk::auto_aux(mol, ks.basis())
    std::printf("PBE    E = %.10f\n", ks.run().energy);

    // 3. Open shell: the cation, unrestricted
    dusk::Molecule cation = dusk::read_xyz(argv[1], /*charge=*/1, /*multiplicity=*/2);
    dusk::Options uopt;
    uopt.reference = dusk::Reference::Unrestricted;
    uopt.verbosity = 0;
    dusk::SCF uhf(cation, dusk::load_basis(cation, "def2-svp"), uopt);
    const dusk::Result ur = uhf.run();
    std::printf("UHF+   E = %.10f  <S^2> = %.6f\n", ur.energy, ur.s_squared);

    // 4. A homogeneous electric field along z (atomic units) as a perturbation; run() restarts from the orbitals
    const std::size_t field = hf.add_perturbation(dusk::electric_field(hf, {0, 0, 1}), 0.001);
    const double e_plus = hf.run().energy;
    hf.set_strength(field, -0.001);
    const double e_minus = hf.run().energy;
    std::printf("dipole z (finite difference, a.u.) = %.6f\n", -(e_plus - e_minus) / 0.002);
    hf.set_strength(field, 0.0);
    r = hf.run();

    // 5. Correlated methods on the converged RHF (exact integrals, small molecules)
    const dusk::MP2Result m = dusk::mp2(hf, r, {.frozen_core = 1});
    std::printf("MP2    E = %.10f  (E_corr %.10f)\n", m.e_total, m.e_corr);
    const dusk::CCResult c = dusk::cc(hf, r, {.frozen_core = 1, .density = false});
    std::printf("CCSD(T) E = %.10f  (CCSD %.10f, (T) %.10f)\n", c.e_total, c.e_ccsd_corr, c.e_triples);

    // 6. Output
    dusk::write_molden("tour.molden", mol, hf.basis(), r.wfn);
    dusk::write_json("tour.json", r);
    std::puts("wrote tour.molden, tour.json");
    return 0;
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
}
