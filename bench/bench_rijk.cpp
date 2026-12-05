// dusk_rijk <xyz> <basis> <aux> <threads> <mode> <repeats> [memory_mb]
// Times the RI-JK builder alone (no SCF): one CSV line per repeat (--header prints the columns).
//   mode full  K (and J) of D = C C^T, C = occupied core-Hamiltonian orbitals (density path)
//        diff  K of D1 - D0, two unrelated occupied densities (rank up to 2 nocc, indefinite: the incremental case)
//        occ   K from the orbitals C (orbital path; same density as full)
//        resp  K of dD = C Y^T + Y C^T (Y random nbf x nocc) from the factors (build_response; B C kept after repeat 1)
//        respd the same dD by the density path (eigen-decomposition, rank 2 nocc)
// The work of the K contraction does not depend on the density values (no density screening), so core-guess
// orbitals time the same as SCF orbitals. setup_* = construction of the builder (metric + B tensor).
// cpu_* = process CPU seconds (all threads); the checksums (sum K*D, sum K^2) compare two builds numerically.
#define NOMINMAX
#include "core/blas.hpp"
#include "proc.hpp"

#include <omp.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"
#include "dusk/scf.hpp"

namespace {
double cpu_now() { return proc_cpu_seconds(); }
double wall_now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double peak_mb() {
  double ws = 0, commit = 0;
  proc_peak_mb(ws, commit);
  return ws;
}
dusk::Matrix occupied(const dusk::Matrix& H, const dusk::Matrix& X, int nocc) {
  std::vector<double> eps;
  dusk::Matrix C, Co(H.rows, nocc);
  dusk::la::solve_fock(H, X, eps, C);
  for (std::size_t i = 0; i < H.rows; ++i)
    for (int j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  return Co;
}
}  // namespace

int main(int argc, char** argv) {
  using namespace dusk;
  if (argc == 2 && !std::strcmp(argv[1], "--header")) {
    std::puts("xyz,basis,mode,threads,rep,nbf,naux,nocc,in_core,setup_wall,setup_cpu,k_wall,k_cpu,j_wall,j_cpu,sum_kd,sum_kk,peak_ws_mb");
    return 0;
  }
  if (argc < 7) {
    std::puts("usage: dusk_rijk <xyz> <basis> <aux> <threads> <full|diff|occ> <repeats> [memory_mb]");
    return 2;
  }
  try {
    const std::string xyz = argv[1], bas = argv[2], auxn = argv[3], mode = argv[5];
    const int threads = std::atoi(argv[4]), reps = std::atoi(argv[6]);
    omp_set_num_threads(threads);
    dusk::blas::set_num_threads(threads);
    Options o;
    o.threads = threads;
    o.jk = JKMethod::RI;
    if (argc > 7) o.memory_mb = std::atof(argv[7]);
    const Molecule mol = read_xyz(xyz);
    const bite::Basis basis = load_basis(mol, bas), aux = load_basis(mol, auxn);
    const int nocc = mol.nelectrons() / 2;
    SCF scf(mol, basis, o);
    const Matrix X = la::orthogonalizer(scf.overlap(), o.linear_dependence);
    const Matrix C0 = occupied(scf.core_hamiltonian(), X, nocc);
    Matrix D = la::gemm(C0, false, C0, true);
    if (mode == "diff") {
      Matrix H1 = scf.core_hamiltonian();
      std::mt19937_64 g(7);
      std::uniform_real_distribution<double> u(-0.05, 0.05);
      for (std::size_t i = 0; i < H1.rows; ++i)
        for (std::size_t j = 0; j <= i; ++j) H1(i, j) = H1(j, i) = H1(i, j) + u(g);
      const Matrix C1 = occupied(H1, X, nocc);
      la::axpy(D, -1.0, la::gemm(C1, false, C1, true));
    }
    Matrix Y(C0.rows, C0.cols);
    if (mode == "resp" || mode == "respd") {  // dD = C Y^T + Y C^T, Y random (rank 2 nocc, the TRAH product)
      std::mt19937_64 g(7);
      std::uniform_real_distribution<double> u(-0.05, 0.05);
      for (double& v : Y.a) v = u(g);
      D = la::gemm(C0, false, Y, true);
      la::axpy(D, 1.0, la::gemm(Y, false, C0, true));
    }
    TimerTable timers;
    const TimerScope scope(timers);
    double t0 = wall_now(), c0 = cpu_now();
    auto jk = make_jk(basis, &aux, o);
    const double setup_wall = wall_now() - t0, setup_cpu = cpu_now() - c0;
    auto* ri = dynamic_cast<RIBuilder*>(jk.get());
#ifdef DUSK_JK_ORBITALS
    if (ri) std::fprintf(stderr, "kept function pairs %zu of %zu\n", ri->kept_pairs(), basis.nbf() * (basis.nbf() + 1) / 2);
#endif
    for (int rep = 1; rep <= reps; ++rep) {
      std::vector<Matrix> J, K;
      t0 = wall_now(), c0 = cpu_now();
#ifdef DUSK_JK_ORBITALS
      if (mode == "occ") jk->build_occ({C0}, {D}, nullptr, &K);
      else
#endif
      if (mode == "resp") jk->build_response({C0}, {Y}, {D}, nullptr, &K);
      else
      jk->build({D}, nullptr, &K);
      const double kw = wall_now() - t0, kc = cpu_now() - c0;
      t0 = wall_now(), c0 = cpu_now();
      jk->build({D}, &J, nullptr);
      const double jw = wall_now() - t0, jc = cpu_now() - c0;
      double kd = 0, kk = 0;
      for (std::size_t i = 0; i < D.a.size(); ++i) kd += K[0].a[i] * D.a[i], kk += K[0].a[i] * K[0].a[i];
      std::printf("%s,%s,%s,%d,%d,%zu,%zu,%d,%d,%.4f,%.4f,%.5f,%.5f,%.5f,%.5f,%.17g,%.17g,%.1f\n", xyz.c_str(), bas.c_str(),
                  mode.c_str(), threads, rep, basis.nbf(), aux.nbf(), nocc, ri && ri->in_core() ? 1 : 0, setup_wall, setup_cpu,
                  kw, kc, jw, jc, kd, kk, peak_mb());

      std::fflush(stdout);
    }
    for (const auto& e : timers.entries()) std::fprintf(stderr, "%-20s %6ld %10.4f\n", e.name, e.calls, e.excl);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 2;
  }
}
