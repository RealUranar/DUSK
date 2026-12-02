// tour_more <water.xyz> [hi.xyz]: the snippets of docs/user-guide.md that tour.cpp does not compile, in the order of
// the guide (sections 1-3, 4 to 7, 8 and 9), as one program. The guide's text is kept as it is; what a fragment leaves
// open (the matrix V, the body of MyTerm) is filled in and marked. Every energy that exists in tests/ref or in a test
// of tests/ is checked against it ("check" lines); the exit code is 1 if one differs by more than its tolerance.
//   build/release/tour_more tests/ref/geom/water.xyz tests/ref/geom/hi.xyz
#include <bite/drivers.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>

#include "dusk/autoaux.hpp"
#include "dusk/cc.hpp"
#include "dusk/ecp.hpp"
#include "dusk/io.hpp"
#include "dusk/mp2.hpp"
#include "dusk/perturbation.hpp"
#include "dusk/scf.hpp"

namespace {
int failures = 0;
void check(const char* what, double value, double ref, double tol) {
  const bool ok = std::abs(value - ref) < tol;
  std::printf("  check %-44s %17.10f  ref %17.10f  diff %9.2e  %s\n", what, value, ref, value - ref, ok ? "ok" : "FAIL");
  if (!ok) ++failures;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::puts("usage: tour_more <water.xyz> [hi.xyz]   (e.g. tests/ref/geom/water.xyz tests/ref/geom/hi.xyz)");
    return 2;
  }
  try {
    dusk::Molecule mol = dusk::read_xyz(argv[1]);
    bite::Basis basis = dusk::load_basis(mol, "def2-svp");
    const double e_hf_exact = -75.960969833256;  // occ, exact integrals (tests/ref/occ_hf.json, ORCA agrees)

    std::puts("== 1. A Molecule filled directly (the geometry of the C snippet in section 10, in bohr), PBE, exact integrals");
    {
      dusk::Molecule direct;
      direct.atoms = {{8, {0, 0, 0.2226}}, {1, {0, 1.4276, -0.8904}}, {1, {0, -1.4276, -0.8904}}};  // bite::Atom: Z, bohr
      direct.charge = 0;
      direct.multiplicity = 1;
      dusk::Options opt;
      opt.method = "pbe";
      opt.verbosity = 0;
      dusk::SCF scf(direct, dusk::load_basis(direct, "def2-svp"), opt);
      const dusk::Result r = scf.run();
      std::printf("  PBE/def2-svp E = %.10f  (c_tour must print this value)\n", r.energy);
      check("direct Molecule: converged", double(r.converged), 1.0, 0.5);
    }

    std::puts("== 2. Running an SCF");
    {
      dusk::SCF scf(mol, basis);  // RHF with default options
      dusk::Result r = scf.run();

      std::printf("  converged %d, E = %.10f, %zu components\n", int(r.converged), r.energy, r.components.size());
      double sum = 0;
      for (const auto& [name, e] : r.components) sum += e;
      std::printf("  components add up to E: %.2e\n", sum - r.energy);
      std::printf("  eps[0][0] = %.6f, C[0] is %zu x %zu, nbf %zu\n", r.wfn.eps[0][0], r.wfn.C[0].rows, r.wfn.C[0].cols,
                  r.wfn.nbf);
      const dusk::Matrix Dt = r.wfn.total_density();  // AO density, alpha + beta
      std::printf("  D[0](0,0) = %.8f (alpha), total_density()(0,0) = %.8f\n", r.wfn.D[0](0, 0), Dt(0, 0));
      check("RHF def2-svp", r.energy, e_hf_exact, 1e-6);
      check("D[0] is half of the total", 2 * r.wfn.D[0](0, 0), Dt(0, 0), 1e-12);
      const dusk::Result again = scf.run();  // restarts from the previous orbitals
      std::printf("  second run(): %d iterations (first %d), E = %.10f\n", again.iterations, r.iterations, again.energy);
    }

    std::puts("== 3. Options (b3lyp, unrestricted, tight)");
    {
      dusk::Options opt;
      opt.method = "b3lyp";                           // "hf" (default) or a functional
      opt.reference = dusk::Reference::Unrestricted;  // Restricted (default) or Unrestricted
      opt.convergence = dusk::Convergence::tight();   // or sloppy(), or set the five thresholds
      opt.max_iterations = 200;
      opt.threads = 2;  // the guide says 8; two here, this program runs on a shared machine
      opt.verbosity = 0;                              // 0 silent, 1 one line per iteration, 2 timings
      dusk::SCF scf(mol, basis, opt);
      const dusk::Result r = scf.run();
      std::printf("  UKS/B3LYP exact integrals E = %.10f  <S^2> = %.6f  (%d iterations)\n", r.energy, r.s_squared,
                  r.iterations);
      check("<S^2> of a closed shell", r.s_squared, 0.0, 1e-8);
      // occ's value has J and K density fitted: the difference to exact integrals is the fitting error
      check("UKS b3lyp vs occ (its J,K fitted)", r.energy, -76.358170002222, 2e-4);
    }

    std::puts("== 4. Density functionals (with def2-universal-jkfit, as the occ references)");
    {
      dusk::Options opt;
      opt.verbosity = 0;
      auto energy = [&] {
        dusk::SCF scf(mol, basis, opt);
        scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));
        return scf.run().energy;
      };
      opt.method = "pbe";
      const double e_pbe = energy();
      opt.method = "gga_x_pbe,gga_c_pbe";  // the same
      const double e_pbe2 = energy();
      opt.method = "hyb_gga_xc_b3lyp";
      const double e_b3 = energy();
      opt.method = "b3lyp";
      const double e_b3_alias = energy();
      opt.method = "r2scan";
      const double e_r2 = energy();
      check("pbe vs occ (default grid)", e_pbe, -76.272060442653, 5e-5);
      check("gga_x_pbe,gga_c_pbe vs pbe", e_pbe2, e_pbe, 1e-9);
      check("hyb_gga_xc_b3lyp vs occ", e_b3, -76.358170002222, 5e-5);
      check("b3lyp alias vs hyb_gga_xc_b3lyp", e_b3_alias, e_b3, 1e-9);
      check("r2scan vs occ", e_r2, -76.317347198075, 5e-5);
    }

    std::puts("== 5. Density fitting");
    {
      dusk::SCF scf(mol, basis);
      scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));
      const double e_fit = scf.run().energy;
      check("RHF RI-JK jkfit vs occ (def2-universal-jkfit)", e_fit, -75.960913869924, 1e-6);
      scf.set_aux_basis(dusk::auto_aux(mol, scf.basis()));  // or one generated from the orbital basis (AutoAux)
      const double e_auto = scf.run().energy;
      std::printf("  RHF RI-JK with AutoAux E = %.10f (exact %.10f, fit error %.2e)\n", e_auto, e_hf_exact, e_auto - e_hf_exact);
      check("AutoAux error is a fitting error (< 1 mEh)", e_auto, e_hf_exact, 1e-3);
    }

    std::puts("== 6. Effective core potentials");
    {
      dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
      scf.set_ecp(dusk::load_ecp(mol, "def2-svp"));  // before run(); a no-op for an all-electron basis
      check("water: ECP call changes nothing", scf.run().energy, e_hf_exact, 1e-6);
    }
    if (argc > 2) {  // the snippet on a molecule that has an ECP
      dusk::Molecule hi = dusk::read_xyz(argv[2]);
      dusk::SCF scf(hi, dusk::load_basis(hi, "def2-svp"));
      scf.set_ecp(dusk::load_ecp(hi, "def2-svp"));
      check("HI def2-svp RHF, exact vs occ", scf.run().energy, -297.231531639993, 1e-6);
    }

    std::puts("== 7. External fields and other perturbations");
    {
      dusk::SCF scf(mol, basis);
      const double e0 = scf.run().energy;
      const bite::Basis& b = scf.basis();
      const auto m1 = bite::multipole(b, {0, 0, 0}, 1);  // x, y, z blocks of nbf x nbf, <mu| r |nu>
      const std::size_t n = b.nbf();
      dusk::Matrix V(n, n);  // the matrix V of the guide: here the z dipole integrals, so that E_p = Tr(D V) = <z>
      std::copy(m1.begin() + 2 * n * n, m1.begin() + 3 * n * n, V.a.begin());
      double nuclear_z = 0;
      for (const auto& a : mol.atoms) nuclear_z += a.Z * a.position[2];

      auto f = scf.add_perturbation(dusk::electric_field(scf, {0, 0, 1}), 0.005);  // 0.005 a.u. along z
      const double e_field = scf.run().energy;
      std::printf("  field 0.005 along z: E = %.10f (E(0) = %.10f)\n", e_field, e0);
      {  // the same field as a one-electron term: E_field = 0.005 * (Tr(D V) - sum Z z), so E differs by the constant
        dusk::SCF s2(mol, basis);
        s2.add_perturbation(dusk::one_electron_perturbation(V), 0.005);
        check("field vs one_electron_perturbation(z)", e_field, s2.run().energy - 0.005 * nuclear_z, 1e-6);
      }
      scf.set_strength(f, 0.01);  // change it between runs
      const double e_field2 = scf.run().energy;
      {
        dusk::SCF s3(mol, basis);
        s3.add_perturbation(dusk::electric_field(s3, {0, 0, 1}), 0.01);
        check("set_strength(0.01) vs a fresh SCF at 0.01", e_field2, s3.run().energy, 1e-6);
      }
      scf.set_strength(f, 0.0);
      check("strength back to 0", scf.run().energy, e0, 1e-6);

      // point charges: with and without the field above; a charge of -0.8 at 6 bohr on the z axis
      auto q = scf.add_perturbation(dusk::point_charges(scf, {{-0.8, {0, 0, 6.0}}}));  // charge, position (bohr)
      const double e_q = scf.run().energy;
      std::printf("  point charge -0.8 at z = 6: E = %.10f, shift %.6f\n", e_q, e_q - e0);
      // independent: the same charge as the C interface builds it (tests/test_capi.cpp compares both) and, to first
      // order, charge * potential of the neutral molecule = charge * mu_z / R^2 + ... (far field, small)
      {
        dusk::SCF s4(mol, basis);
        s4.add_perturbation(dusk::point_charges(s4, {{0.0, {0, 0, 6.0}}}));  // charge 0: no change (test_perturbation)
        check("point charge 0.0 changes nothing", s4.run().energy, e0, 1e-6);
      }
      {  // far field, as tests/test_perturbation.cpp: +1 at R = 50 gives q mu_z / R^2 + q Theta / (2 R^3)
        const double R = 50;
        dusk::SCF s8(mol, basis);
        const dusk::Matrix D = s8.run().wfn.total_density();
        double mu = nuclear_z, theta = 0;
        for (std::size_t k = 0; k < n * n; ++k) mu -= D.a[k] * V.a[k];
        const auto m2 = bite::multipole(b, {0, 0, 0}, 2);  // xx xy xz yy yz zz
        for (std::size_t k = 0; k < n * n; ++k) theta -= D.a[k] * (2 * m2[5 * n * n + k] - m2[k] - m2[3 * n * n + k]);
        for (const auto& a : mol.atoms) {
          const auto& x = a.position;
          theta += a.Z * (2 * x[2] * x[2] - x[0] * x[0] - x[1] * x[1]);
        }
        s8.add_perturbation(dusk::point_charges(s8, {{1.0, {0, 0, R}}}));
        check("charge +1 at 50 bohr vs multipole expansion", s8.run().energy - e0, mu / (R * R) + theta / (2 * R * R * R), 2e-6);
      }
      scf.set_strength(q, 0.0);
      check("point charge strength 0", scf.run().energy, e0, 1e-6);
      scf.set_strength(q, 1.0);
      (void)q;

      // your own term, as a callback
      {
        dusk::SCF s5(mol, basis);
        s5.add_perturbation(dusk::callback_perturbation([](const dusk::Matrix& D, dusk::Matrix& F) {
          F(0, 0) = D(0, 0);  // E_p = D_00^2 / 2
          return 0.5 * D(0, 0) * D(0, 0);
        }), 0.01);
        const dusk::Result rc = s5.run();
        const double d00 = rc.wfn.total_density()(0, 0);
        std::printf("  callback term: E = %.10f, component %.10f\n", rc.energy, rc.components.at("perturbation"));
        check("callback: component = 0.01 * D00^2 / 2", rc.components.at("perturbation"), 0.01 * 0.5 * d00 * d00, 1e-12);
        check("callback: SCF converged", double(rc.converged), 1.0, 0.5);
        std::printf("  (examples/c_tour.c / c_api_demo.c print the same case through the C interface)\n");
      }
      // ... or as a class
      {
        struct MyTerm : dusk::Perturbation {
          double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override { F(0, 0) = D(0, 0); return 0.5 * D(0, 0) * D(0, 0); }  // body filled in
          // optional: response() for second-order convergence, save()/restore() for internal state
        };
        dusk::SCF s6(mol, basis);
        s6.add_perturbation(std::make_shared<MyTerm>(), 1.0);
        dusk::SCF s7(mol, basis);
        s7.add_perturbation(dusk::callback_perturbation([](const dusk::Matrix& D, dusk::Matrix& F) {
          F(0, 0) = D(0, 0);
          return 0.5 * D(0, 0) * D(0, 0);
        }), 1.0);
        check("MyTerm class vs the same as callback", s6.run().energy, s7.run().energy, 1e-9);
      }

      // continuation in one strength
      dusk::SCF fscf(mol, basis);
      auto ff = fscf.add_perturbation(dusk::electric_field(fscf, {0, 0, 1}), 0.0);
      auto points = dusk::scan(fscf, ff, /*start=*/0.0, /*step=*/0.002,
                               [](const dusk::ScanPoint& p) { return p.strength < 0.02; });
      for (const auto& p : points) std::printf("%8.4f %18.10f\n", p.strength, p.result.energy);
      std::printf("  %zu scan points\n", points.size());
      check("scan point 0 (zero field) = RHF", points.front().result.energy, e_hf_exact, 1e-6);
      double worst = 0;
      for (const auto& p : points) {  // every point against a run that starts from scratch at that strength
        dusk::SCF fresh(mol, basis);
        fresh.add_perturbation(dusk::electric_field(fresh, {0, 0, 1}), p.strength);
        worst = std::max(worst, std::abs(fresh.run().energy - p.result.energy));
      }
      check("scan points vs fresh runs (max difference)", worst, 0.0, 1e-6);
    }

    std::puts("== 8. Correlated methods (MP2, CCSD, CCSD(T))");
    {
      dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
      dusk::Result hf = scf.run();

      dusk::MP2Result m = dusk::mp2(scf, hf, {.frozen_core = 1});
      std::printf("  MP2 (1 frozen core): E_total %.10f  E_corr %.10f  D_relaxed %zu x %zu\n", m.e_total, m.e_corr,
                  m.D_relaxed[0].rows, m.D_relaxed[0].cols);  // relaxed density by default (MP2Options::relaxed)
      check("MP2 frozen core 1 vs pyscf (tests/test_mp2.cpp)", m.e_total, -76.1621537164, 1e-6);

      dusk::CCResult c = dusk::cc(scf, hf, {.frozen_core = 1});
      std::printf("  CC (1 frozen core): e_ccsd %.10f  e_triples %.10f  e_total %.10f  D %zu x %zu\n", c.e_ccsd,
                  c.e_triples, c.e_total, c.D[0].rows, c.D[0].cols);  // CCSD, (T), CCSD(T), unrelaxed CCSD density
      check("e_total = e_ccsd + e_triples", c.e_total, c.e_ccsd + c.e_triples, 1e-12);
      // no frozen core: pyscf, tests/test_cc.cpp (CCSD correlation -0.2129908408, (T) -0.0030095207)
      const dusk::CCResult c0 = dusk::cc(scf, hf, {.frozen_core = 0, .density = false});
      check("CCSD correlation, no frozen core, vs pyscf", c0.e_ccsd_corr, -0.2129908408, 1e-6);
      check("(T), no frozen core, vs pyscf", c0.e_triples, -0.0030095207, 1e-6);
    }

    std::puts("== 9. Output");
    {
      dusk::SCF scf(mol, basis);
      int calls = 0;
      scf.set_iteration_callback([&](const dusk::IterationInfo& it) { calls = it.iteration; });
      const dusk::Result r = scf.run();
      std::printf("  iteration callback saw %d iterations (Result: %d)\n", calls, r.iterations);

      dusk::write_molden("water.molden", mol, scf.basis(), r.wfn);  // orbitals for viewers (l <= 4)
      dusk::write_json("water.json", r);                              // energies, components, orbital energies
      dusk::write_json("water_full.json", r, /*matrices=*/true);      // plus C, D, F
      std::puts("  wrote water.molden, water.json, water_full.json");
    }
    std::printf("%d check(s) failed\n", failures);
    return failures == 0 ? 0 : 1;
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
}
