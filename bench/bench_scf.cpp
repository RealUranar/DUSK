// dusk_bench <xyz> <basis> <method> <jk: direct|stored|ri|cosx> <aux|-> <threads> <grid> <repeats> [conv] [memory_mb]
// One CSV line per repeat (dusk_bench --header prints the column names). Times in seconds.
//   wall_total  SCF construction + run (basis/xyz reading excluded), wall clock
//   wall_run    SCF::run only
//   npts        DFT grid points at this grid level (0 for HF)
//   t_<name>    exclusive wall time of a library section (see src/core/timer.hpp), i_<name> inclusive for a few
//   c_<name>    CPU seconds summed over the threads of the XC block loop (not wall time)
//   t_untimed   wall_total minus the sum of the exclusive t_ columns
//   peak_ws_mb / peak_commit_mb  process peak working set / pagefile use so far (run one repeat per process for a per-run peak)
// memory_mb: Options::memory_mb (default 8000; the RI tensor and the stored integrals must fit in it)
// conv: default | tight | occ:<E_elec>  (occ's rule: |dE| < 1e-6 |E_elec|, commutator < 1e-5; gradient and density criteria off)
// threads caps OpenMP and MKL for the whole process (the dense linear algebra of the library ignores Options::threads).
#include "core/blas.hpp"
#include "proc.hpp"

#include <omp.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "dusk/scf.hpp"
#include "dft/grid.hpp"
#include "scf/timers.hpp"

namespace {
const char* kWall[] = {"one_electron", "guess", "jk_setup", "ri_fitter", "ri_btensor", "stored_eri_setup", "grid_build",
                       "xc_setup", "jk_build", "ri_j", "ri_k", "ri_k_factor", "ri_k_unpack", "ri_k_dgemm", "ri_k_dsyrk",
                       "ri_fit_coulomb", "ri_btensor_direct", "exact_k", "xc", "xc_alloc", "xc_blocks", "xc_reduce", "xc_response", "fock_diag",
                       "commutator", "diis", "second_order", "perturbation_eval"};
const char* kIncl[] = {"guess", "jk_setup", "xc_setup", "jk_build", "xc", "xc_response", "second_order", "ri_k"};
const char* kCpu[] = {"xc_cpu_ao_values", "xc_cpu_density", "xc_cpu_libxc", "xc_cpu_vxc_assembly"};

void header() {
  std::printf("xyz,basis,method,jk,aux,threads,grid,rep,nbf,naux,npts,converged,iterations,energy,enuc,wall_total,wall_run");
  for (auto n : kWall) std::printf(",t_%s", n);
  for (auto n : kIncl) std::printf(",i_%s", n);
  for (auto n : kCpu) std::printf(",c_%s", n + 7);
  std::printf(",t_untimed,peak_ws_mb,peak_commit_mb,t_ri_k_screened\n");  // last: scripts with the older header keep their columns
}
}  // namespace

int main(int argc, char** argv) {
  using namespace dusk;
  std::setvbuf(stdout, nullptr, _IONBF, 0);  // a long run written to a file shows where it is
  if (argc == 2 && !std::strcmp(argv[1], "--header")) return header(), 0;
  if (argc < 9) {
    std::puts("usage: dusk_bench <xyz> <basis> <method> <direct|stored|ri|cosx> <aux|-> <threads> <grid> <repeats> [conv] [memory_mb]");
    return 2;
  }
  try {
    const std::string xyz = argv[1], bas = argv[2], method = argv[3], jk0 = argv[4], aux = argv[5], conv = argc > 9 ? argv[9] : "default";
    // BENCH_OPTS jk=<direct|stored|ri|cosx> replaces the case's J/K method (cosx with an aux basis: RI-J + COSX K)
    std::string jk = jk0;
    if (const char* e = std::getenv("BENCH_OPTS")) {
      const std::string s = std::string(" ") + e;
      const std::size_t p = s.find(" jk=");
      if (p != std::string::npos) jk = s.substr(p + 4, s.find(' ', p + 1) - p - 4);
    }
    const int threads = std::atoi(argv[6]), grid = std::atoi(argv[7]), reps = std::atoi(argv[8]);
    omp_set_num_threads(threads);
    dusk::blas::set_num_threads(threads);
    Options o;
    o.method = method;
    o.jk = jk == "direct" ? JKMethod::Direct : jk == "stored" ? JKMethod::Stored : jk == "cosx" ? JKMethod::COSX : JKMethod::RI;
    o.threads = threads;
    o.grid_level = grid;
    if (argc > 10) o.memory_mb = std::atof(argv[10]);
    o.verbosity = std::getenv("BENCH_VERBOSITY") ? std::atoi(std::getenv("BENCH_VERBOSITY")) : 0;  // debugging only
    if (conv == "tight") o.convergence = Convergence::tight();
    // BENCH_OPTS="jk=cosx cosx_grid=1 cosx_schedule=0 second_order=off incremental=0 mixed=0 guess=core adiis=0 uhf=1 mult=2 maxit=50 spill=always scratch=/dir"
    int mult = 1;
    if (const char* e = std::getenv("BENCH_OPTS")) {
      std::string s = e;
      for (std::size_t p = 0; p < s.size();) {
        const std::size_t q = (std::min)(s.find(' ', p), s.size()), eq = s.find('=', p);
        if (eq < q) {
          const std::string k = s.substr(p, eq - p), v = s.substr(eq + 1, q - eq - 1);
          if (k == "second_order") o.second_order = v == "off" ? SecondOrder::Off : v == "on" ? SecondOrder::On : SecondOrder::Auto;
          if (k == "incremental") o.incremental_fock = v != "0";
          if (k == "guess") o.guess = v == "core" ? Guess::Core : v == "small" ? Guess::SmallBasis : Guess::SAD;
          if (k == "adiis") o.adiis = v != "0";
          if (k == "soscf") o.soscf = v != "0";
          if (k == "soscf_start") o.soscf_start = std::atof(v.c_str());
          if (k == "mixed") o.ri_mixed_precision = v != "0";
          if (k == "uhf") o.reference = v != "0" ? Reference::Unrestricted : Reference::Restricted;
          if (k == "mult") mult = std::atoi(v.c_str());
          if (k == "maxit") o.max_iterations = std::atoi(v.c_str());
          if (k == "damping") o.damping = std::atof(v.c_str());
          if (k == "spill") o.spill = v == "never" ? Spill::Never : v == "always" ? Spill::Always : Spill::Auto;
          if (k == "scratch") o.scratch_dir = v;
          if (k == "cosx_grid") o.cosx_grid_level = std::atoi(v.c_str());
          if (k == "cosx_schedule") o.cosx_grid_schedule = v != "0";
          if (k == "pruning") o.grid_pruning = v == "light" ? GridPruning::Light : GridPruning::On;
          if (k == "xc_coarse") o.xc_coarse_level = std::atoi(v.c_str());
          if (k == "xc_switch") o.xc_grid_switch = std::atof(v.c_str());
          if (k == "xc_final") o.xc_grid_final = std::atof(v.c_str());
          if (k == "guess_cut") o.guess_rank_cut = std::atof(v.c_str());
          if (k == "occ_k") o.ri_occ_k_from = std::atoi(v.c_str());
          if (k == "comm") o.convergence = Convergence::tight(), o.convergence.energy = 1e-2 * std::atof(v.c_str()), o.convergence.commutator = o.convergence.gradient = std::atof(v.c_str());
          if (k == "rsh1") o.ri_rsh_one_tensor = v != "0";
          if (k == "rescues") o.rescues = std::atoi(v.c_str());
          if (k == "conv") o.convergence = v == "sloppy" ? Convergence::sloppy() : v == "nos" ? Convergence::nosphera2() : v == "tight" ? Convergence::tight() : Convergence();
        }
        p = q + 1;
      }
    }
    if (conv.rfind("occ:", 0) == 0) {
      o.convergence.energy = 1e-6 * std::abs(std::atof(conv.c_str() + 4));
      o.convergence.commutator = 1e-5;
      o.convergence.gradient = o.convergence.density_rms = o.convergence.density_max = 1e30;
    }
    // BENCH_UHF=1 selects Reference::Unrestricted, BENCH_CHARGE / BENCH_MULT the charge and multiplicity
    if (std::getenv("BENCH_UHF")) o.reference = Reference::Unrestricted;
    const char* bc = std::getenv("BENCH_CHARGE");
    const char* bm = std::getenv("BENCH_MULT");
    const Molecule mol = read_xyz(xyz, bc ? std::atoi(bc) : 0, bm ? std::atoi(bm) : mult);
    const bite::Basis basis = load_basis(mol, bas);
    std::vector<bite::Basis> auxb;
    if (aux != "-") auxb.push_back(load_basis(mol, aux));
    const std::size_t npts = method == "hf" || !std::getenv("BENCH_NPTS") ? 0 : dft::make_grid(mol, grid).size();  // not timed, but seconds of the program's wall time
    for (int rep = 1; rep <= reps; ++rep) {
      const auto t0 = std::chrono::steady_clock::now();
      SCF scf(mol, basis, o);
      if (!auxb.empty()) scf.set_aux_basis(auxb[0]);
      const auto t1 = std::chrono::steady_clock::now();
      const Result r = scf.run();
      const auto t2 = std::chrono::steady_clock::now();
      const double total = std::chrono::duration<double>(t2 - t0).count(), run = std::chrono::duration<double>(t2 - t1).count();
      const TimerTable& T = scf_last_timers();
      double peak_ws = 0, peak_commit = 0;
      proc_peak_mb(peak_ws, peak_commit);
      std::printf("%s,%s,%s,%s,%s,%d,%d,%d,%zu,%zu,%zu,%d,%d,%.17g,%.17g,%.4f,%.4f", xyz.c_str(), bas.c_str(), method.c_str(), jk.c_str(),
                  aux.c_str(), threads, grid, rep, basis.nbf(), auxb.empty() ? 0 : auxb[0].nbf(), npts, (int)r.converged, r.iterations,
                  r.energy, r.components.at("nuclear"), total, run);
      double timed = 0;
      for (auto n : kWall) std::printf(",%.5f", T.wall(n)), timed += T.wall(n);
      for (auto n : kIncl) std::printf(",%.5f", T.incl(n));
      for (auto n : kCpu) std::printf(",%.5f", T.wall(n));
      timed += T.wall("ri_k_screened");
      std::printf(",%.5f,%.1f,%.1f,%.5f\n", total - timed, peak_ws, peak_commit, T.wall("ri_k_screened"));
      std::fflush(stdout);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 2;
  }
}
