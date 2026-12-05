// dusk_post <xyz> <basis> <rhf|uhf> <multiplicity> <mp2|mpn|cc> <frozen_core> <variant> <flags>
// One post-HF call on a tightly converged HF reference; one line of output. Run one call per process (peak memory).
//   method mp2 | mpn | cc;  flags  mpn: 3 = MP3 (default), s = MP4(SDQ), 4 = MP4, d = density;  mp2: r = relaxed density;  cc: t = (T), d = Lambda + density, T = (T) + density with the (T) part;  - = none
//   variant  new = the default code path; the others switch single optimisations off, for old-against-new timings:
//            so = cc with the equations on full spin-orbital tensors (CCOptions::spin_adapted = false), not the
//                 closed-shell (restricted) or spin-blocked (unrestricted) ones
//            old = so, and the tensor kernels of cc as first written (tn::reference_kernels)
//   wall     seconds of the mp2() / cc() call, SCF excluded;  t_<name>  exclusive seconds of the sections inside;
//            s_cc_<stage>  inclusive seconds of the stages of cc(): integrals (AO integrals, MO transformation, blocks),
//            amplitudes, triples, lambda, density (assembly of the AO density from the last Lambda pass)
//   peak_mb  peak resident memory of the process
// Threads: OMP_NUM_THREADS / MKL_NUM_THREADS of the environment. BENCH_MEMORY_MB, BENCH_SPILL, BENCH_SCRATCH: the
// post-HF memory limit (Options::memory_mb, spill, scratch_dir), applied after the SCF.
#include "proc.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>

#include <bite/drivers.hpp>

#include "core/timer.hpp"
#include "dusk/cc.hpp"
#include "dusk/mp2.hpp"
#include "dusk/mpn.hpp"
#include "dusk/scf.hpp"
#include "post/tape.hpp"

int main(int argc, char** argv) {
  using namespace dusk;
  if (argc < 9) {
    std::puts("usage: dusk_post <xyz> <basis> <rhf|uhf> <multiplicity> <mp2|mpn|cc> <frozen_core> <variant> <flags>");
    return 2;
  }
  try {
    const std::string xyz = argv[1], bas = argv[2], ref = argv[3], method = argv[5], variant = argv[7], flags = argv[8];
    const int mult = std::atoi(argv[4]), nfc = std::atoi(argv[6]);
    if (variant != "new" && variant != "so" && variant != "old") throw std::runtime_error("unknown variant " + variant);
    auto has = [&](char c) { return flags.find(c) != std::string::npos; };
    Options o;
    o.convergence = Convergence::tight();
    o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
    o.integral_threshold = 1e-14;
    o.verbosity = 0;
    if (ref == "uhf") o.reference = Reference::Unrestricted;
    const Molecule mol = read_xyz(xyz, 0, mult);
    const bite::Basis basis = load_basis(mol, bas);
    SCF scf(mol, basis, o);
    const Result hf = scf.run();
    if (!hf.converged) throw std::runtime_error("SCF not converged");
    tn::reference_kernels = variant == "old";
    // the post-HF memory limit, applied after the SCF (which keeps the default): BENCH_MEMORY_MB, BENCH_SPILL
    // (auto|never|always), BENCH_SCRATCH (Options::scratch_dir)
    if (const char* e = std::getenv("BENCH_MEMORY_MB")) scf.options().memory_mb = std::atof(e);
    if (const char* e = std::getenv("BENCH_SPILL"))
      scf.options().spill = !std::strcmp(e, "never") ? Spill::Never : !std::strcmp(e, "always") ? Spill::Always : Spill::Auto;
    if (const char* e = std::getenv("BENCH_SCRATCH")) scf.options().scratch_dir = e;
    TimerTable tab;
    double wall = 0;
    std::printf("%s %s %s %s nfc=%d %s flags=%s nbf=%zu", xyz.c_str(), bas.c_str(), ref.c_str(), method.c_str(), nfc, variant.c_str(),
                flags.c_str(), basis.nbf());
    if (method == "mp2") {
      MP2Options mo{.frozen_core = nfc, .relaxed = has('r')};
      const auto t0 = std::chrono::steady_clock::now();
      MP2Result r;
      {
        TimerScope scope(tab);
        r = mp2(scf, hf, mo);
      }
      wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      double dsum = 0;  // a checksum of the densities
      for (int s = 0; s < 2; ++s) {
        for (double x : r.D_unrelaxed[s].a) dsum += x * x;
        for (double x : r.D_relaxed[s].a) dsum += x * x;
      }
      std::printf(" e_hf=%.13f e_ss=%.14f e_os=%.14f dsum=%.12f", r.e_hf, r.e_same_spin, r.e_opposite_spin, dsum);
    } else if (method == "mpn") {
      MPnOptions po{.method = has('4') ? MPnMethod::MP4 : has('s') ? MPnMethod::MP4SDQ : MPnMethod::MP3, .frozen_core = nfc,
                    .density = has('d')};
      const auto t0 = std::chrono::steady_clock::now();
      MPnResult r;
      {
        TimerScope scope(tab);
        r = mpn(scf, hf, po);
      }
      wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      double dsum = 0;
      for (int s = 0; s < 2; ++s)
        for (double x : r.D[s].a) dsum += x * x;
      std::printf(" e_hf=%.13f e2=%.14f e3=%.14f e4sdq=%.14f e4t=%.14f dsum=%.12f", r.e_hf, r.e2, r.e3, r.e4_sdq, r.e4_t, dsum);
    } else {
      CCOptions co{.frozen_core = nfc, .triples = has('t') || has('T'), .density = has('d') || has('T'), .triples_density = has('T')};
      co.spin_adapted = variant == "new";
      const auto t0 = std::chrono::steady_clock::now();
      CCResult r;
      {
        TimerScope scope(tab);
        r = cc(scf, hf, co);
      }
      wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      double dsum = 0;
      for (int s = 0; s < 2; ++s)
        for (double x : r.D[s].a) dsum += x * x;
      std::printf(" e_hf=%.13f e_ccsd=%.14f e_t=%.14f dsum=%.12f it=%d itl=%d", r.e_hf, r.e_ccsd_corr, r.e_triples, dsum, r.iterations,
                  r.iterations_lambda);
      if (co.density) {  // what the density is checked by: electron count Tr(D S) - N and the dipole moment (origin 0)
        const std::size_t n = basis.nbf();
        double tr = -(hf.wfn.nalpha + hf.wfn.nbeta);
        for (int s = 0; s < 2; ++s)
          for (std::size_t i = 0; i < n * n; ++i) tr += r.D[s].a[i] * scf.overlap().a[i];
        const auto m = bite::multipole(basis, {0, 0, 0}, 1);
        double mu[3];
        for (int x = 0; x < 3; ++x) {
          mu[x] = 0;
          for (const auto& a : mol.atoms) mu[x] += a.Z * a.position[x];
          for (int s = 0; s < 2; ++s)
            for (std::size_t i = 0; i < n * n; ++i) mu[x] -= r.D[s].a[i] * m[x * n * n + i];
        }
        std::printf(" trace_err=%.2e dipole=%.10f,%.10f,%.10f", tr, mu[0], mu[1], mu[2]);
      }
    }
    double ws = 0, commit = 0;
    proc_peak_mb(ws, commit);
    std::printf(" wall=%.3f peak_mb=%.0f", wall, ws);
    for (const auto& e : tab.entries()) std::printf(" t_%s=%.3f", e.name, e.excl);
    for (const auto& e : tab.entries())  // the stages of cc(), everything inside them included
      if (std::strncmp(e.name, "cc_", 3) == 0) std::printf(" s_%s=%.3f", e.name, e.incl);
    std::printf("\n");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 2;
  }
}
