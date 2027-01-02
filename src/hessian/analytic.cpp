// Analytic Hessian of the closed-shell SCF energy (dusk/hessian.hpp; formulas, BITE functions and limits:
// docs/hessian-analytic.md). Layout of pyscf's hessian.rhf: the second derivative at fixed density, the skeleton
// derivative Fock matrices of the 3N coordinates, and the coupled-perturbed equations for the orbital response.
#include "dusk/hessian.hpp"
#include "hessian/ri_batched.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <omp.h>

#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include <bite/derivatives.hpp>
#include <bite/ecp.hpp>
#include <bite/hessians.hpp>

#include "hessian/cphf_block.hpp"
#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "scf/response_jk.hpp"
#include "core/omp_exceptions.hpp"
#include "core/scratch.hpp"
#include "dusk/ecp.hpp"
#include "dusk/response.hpp"
#include "hessian/analytic_context.hpp"
#include "hessian/ri_exchange.hpp"
#include "integrals/jk_builders.hpp"

namespace dusk {
namespace {

// Orbitals that diagonalise the occupied and the virtual block of the converged Fock matrix (the SCF's own are
// canonical only up to its convergence, and not at all after a level-shifted or second-order last step)
struct Orbitals {
  std::size_t n = 0, no = 0, nv = 0;
  Matrix C, Co, Cv;         ///< n x n (occupied first), n x no, n x nv
  std::vector<double> eps;  ///< n
};

// spin s: 0 alpha (restricted: both), 1 beta
Orbitals pseudo_canonical(const Wavefunction& wf, int s) {
  Orbitals o;
  o.n = wf.nbf, o.no = static_cast<std::size_t>(s ? wf.nbeta : wf.nalpha), o.nv = o.n - o.no;
  const std::size_t n = o.n, no = o.no, nv = o.nv;
  const Matrix& Cs = wf.C[s];
  const Matrix F = la::gemm(la::gemm(Cs, true, wf.F[s], false), false, Cs, false);
  o.C = Matrix(n, n), o.Co = Matrix(n, no), o.Cv = Matrix(n, nv), o.eps.assign(n, 0.0);
  for (int blk = 0; blk < 2; ++blk) {
    const std::size_t off = blk ? no : 0, m = blk ? nv : no;
    if (m == 0) continue;
    Matrix B(m, m);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j < m; ++j) B(i, j) = 0.5 * (F(off + i, off + j) + F(off + j, off + i));
    std::vector<double> w;
    const Matrix V = la::eigh(B, w);
    for (std::size_t k = 0; k < m; ++k) {
      o.eps[off + k] = w[k];
      for (std::size_t mu = 0; mu < n; ++mu) {
        double v = 0;
        for (std::size_t j = 0; j < m; ++j) v += Cs(mu, off + j) * V(j, k);
        o.C(mu, off + k) = v;
        (blk ? o.Cv(mu, k) : o.Co(mu, k)) = v;
      }
    }
  }
  return o;
}

// "rss X MB, peak Y MB" of the process (Linux: VmRSS, VmHWM of /proc/self/status), for the verbosity output; else ""
std::string rss_text() {
#if defined(__linux__)
  std::FILE* f = std::fopen("/proc/self/status", "r");
  if (!f) return "";
  char line[256];
  long rss = -1, hwm = -1;
  while (std::fgets(line, sizeof line, f)) {
    std::sscanf(line, "VmRSS: %ld kB", &rss);
    std::sscanf(line, "VmHWM: %ld kB", &hwm);
  }
  std::fclose(f);
  char buf[64];
  std::snprintf(buf, sizeof buf, "  rss %ld MB, peak %ld MB", rss / 1024, hwm / 1024);
  return buf;
#else
  return "";
#endif
}

// C^T A Co: the (all MOs) x (occupied) block of an AO matrix
Matrix mo_block(const Orbitals& o, const Matrix& A) { return la::gemm(la::gemm(o.C, true, A, false), false, o.Co, false); }

// Scratch memory for a tensor that is written in full before it is read: not filled with zeros first (on one thread; the pages
// then come with the parallel loop or product that writes them).
class Buffer {
 public:
  explicit Buffer(std::size_t n) : p_(new double[n]) {}
  double* data() { return p_.get(); }
  const double* data() const { return p_.get(); }
  double& operator[](std::size_t i) { return p_[i]; }

 private:
  std::unique_ptr<double[]> p_;
};

void add_scaled(std::vector<double>& H, double f, const std::vector<double>& t) {
  for (std::size_t i = 0; i < H.size(); ++i) H[i] += f * t[i];
}

// G[d][3 A + x] += cj dJ[Pj]/dR_{A,x} + ck dK[Pk[d]]/dR_{A,x} at fixed densities (symmetric), J[P]_mn = sum (mn|ls) P_ls,
// K[P]_ml = sum (mn|ls) P_ns, the integrals differentiated with respect to every centre on atom A; operator omega as
// bite::ExecOptions::omega (restricted: one output, Pj = Pk[0] = P; unrestricted: one per spin, Pk = the spin densities).
// Unique shell quartets, the twelve blocks of bite::DerivEngine::coulomb per quartet, the
// blocks of centres on one atom added, each digested for the eight images of the quartet. A quartet is skipped when the
// rigorous bound 4 max(Qd_ab Q_cd, Q_ab Qd_cd) max|P| of its contribution to any element is below `threshold`.
// Memory: G.size() x 3N n^2 doubles per thread; the thread count is reduced until that fits `budget_bytes`
// (std::invalid_argument when one thread's exceed `limit_bytes`).
void add_jk_deriv_exact(const bite::Basis& basis, const Matrix& Pj, double cj, const std::vector<const Matrix*>& Pk, double ck,
                        double omega, double threshold, int threads, double budget_bytes, double limit_bytes,
                        const std::vector<std::vector<Matrix>*>& G) {
  const std::size_t n = basis.nbf(), nsh = basis.nshell(), n3 = G[0]->size(), ndens = G.size();
  bite::ExecOptions e;
  e.nthreads = threads, e.omega = omega;
  std::vector<bite::ShellPair> all;
  for (std::uint32_t i = 0; i < nsh; ++i)
    for (std::uint32_t j = 0; j <= i; ++j) all.push_back({i, j});
  // pair factors: Q_ab the Schwarz factor, Qd_ab that of the differentiated pair (the auxiliary basis is not used)
  const bite::Coulomb3cDerivBounds bnd = bite::coulomb_3c_deriv_bounds(basis, all, basis, e);
  double pmax = 0, qmax = 0, qdmax = 0;
  if (cj != 0)
    for (double v : Pj.a) pmax = std::max(pmax, std::abs(v));
  if (ck != 0)
    for (const Matrix* M : Pk)
      for (double v : M->a) pmax = std::max(pmax, std::abs(v));
  for (std::size_t k = 0; k < all.size(); ++k) qmax = std::max(qmax, bnd.pair_q[k]), qdmax = std::max(qdmax, bnd.pair_qd[k]);
  const double thr = std::isfinite(threshold) && threshold > 0 ? threshold : 0.0;
  std::vector<std::size_t> kept;
  for (std::size_t k = 0; k < all.size(); ++k)
    if (thr == 0 || 4 * pmax * std::max(bnd.pair_qd[k] * qmax, bnd.pair_q[k] * qdmax) >= thr) kept.push_back(k);

  int nt = threads > 0 ? threads : omp_get_max_threads();
  const double per_thread = 8.0 * static_cast<double>(ndens * n3) * static_cast<double>(n * n);
  if (per_thread > limit_bytes)
    throw std::invalid_argument("hessian_analytic: the derivative Fock matrices of one thread (" +
                                std::to_string(static_cast<long long>(per_thread / 1048576.0)) +
                                " MB) do not fit 3/4 of Options::memory_mb");
  nt = std::max(1, std::min<int>(nt, static_cast<int>(budget_bytes / per_thread)));
  std::vector<std::vector<double>> acc(nt);
  OmpExceptions ex;
#pragma omp parallel num_threads(nt)
  {
    std::vector<double>& A = acc[omp_get_thread_num()];
    std::optional<bite::DerivEngine> eng;
    std::vector<double> sum;
    ex.run([&] {
      A.assign(ndens * n3 * n * n, 0.0);
      eng.emplace(basis.angular());
    });
#pragma omp for schedule(static, 1)  // fixed pair -> thread map: same bits every run (dynamic: 3e-14 run to run)
    for (std::ptrdiff_t ib = static_cast<std::ptrdiff_t>(kept.size()) - 1; ib >= 0; --ib) ex.run([&] {
      const std::size_t kb = kept[ib];
      const bite::ShellView sa = basis.shell(all[kb].i), sb = basis.shell(all[kb].j);
      const std::size_t na = sa.nfunc, nb = sb.nfunc, oa = sa.offset, ob = sb.offset;
      for (std::size_t ik = 0; ik <= static_cast<std::size_t>(ib); ++ik) {
        const std::size_t kk = kept[ik];
        if (thr != 0 && 4 * pmax * std::max(bnd.pair_qd[kb] * bnd.pair_q[kk], bnd.pair_q[kb] * bnd.pair_qd[kk]) < thr) continue;
        const bite::ShellView sc = basis.shell(all[kk].i), sd = basis.shell(all[kk].j);
        const int atom[4] = {sa.atom, sb.atom, sc.atom, sd.atom};
        if (atom[0] == atom[1] && atom[0] == atom[2] && atom[0] == atom[3]) continue;  // translational invariance
        const std::size_t nc = sc.nfunc, nd = sd.nfunc, oc = sc.offset, od = sd.offset, nq = na * nb * nc * nd;
        const std::span<const double> d = eng->coulomb(sa, sb, sc, sd, omega);  // [centre][xyz][a][b][c][d]
        const double s = (all[kb].i == all[kb].j ? 0.5 : 1.0) * (all[kk].i == all[kk].j ? 0.5 : 1.0) * (kb == kk ? 0.5 : 1.0);
        for (int cen = 0; cen < 4; ++cen) {
          bool first = true;
          int same = 0;
          for (int c2 = 0; c2 < 4; ++c2) {
            if (atom[c2] != atom[cen]) continue;
            if (c2 < cen) first = false;
            ++same;
          }
          if (!first) continue;  // this atom was done with its first centre
          for (int x = 0; x < 3; ++x) {
            const double* g = d.data() + static_cast<std::size_t>(cen * 3 + x) * nq;
            if (same > 1) {
              sum.assign(g, g + nq);
              for (int c2 = cen + 1; c2 < 4; ++c2)
                if (atom[c2] == atom[cen]) {
                  const double* g2 = d.data() + static_cast<std::size_t>(c2 * 3 + x) * nq;
                  for (std::size_t q = 0; q < nq; ++q) sum[q] += g2[q];
                }
              g = sum.data();
            }
            for (std::size_t id = 0; id < ndens; ++id) {
              double* F = A.data() + (id * n3 + 3 * static_cast<std::size_t>(atom[cen]) + x) * n * n;
              const double *pj = Pj.a.data(), *p = Pk[id]->a.data();
              for (std::size_t a = 0; a < na; ++a)
                for (std::size_t b = 0; b < nb; ++b) {
                  const std::size_t mu = oa + a, nu = ob + b;
                  double jab = 0;
                  for (std::size_t c = 0; c < nc; ++c)
                    for (std::size_t dd = 0; dd < nd; ++dd) {
                      const std::size_t la = oc + c, si = od + dd;
                      const double v = s * g[((a * nb + b) * nc + c) * nd + dd];
                      jab += v * pj[la * n + si];
                      F[la * n + si] += 2 * cj * v * pj[mu * n + nu];
                      const double kv = ck * v;
                      F[mu * n + la] += kv * p[nu * n + si];
                      F[nu * n + la] += kv * p[mu * n + si];
                      F[mu * n + si] += kv * p[nu * n + la];
                      F[nu * n + si] += kv * p[mu * n + la];
                    }
                  F[mu * n + nu] += 2 * cj * jab;
                }
            }
          }
        }
      }
    });
  }
  ex.rethrow();
  // the loop wrote one of each pair of mirror-image updates: G += A + A^T
  for (std::size_t id = 0; id < ndens; ++id)
    for (std::size_t k = 0; k < n3; ++k)
      for (int t = 0; t < nt; ++t) {
        if (acc[t].empty()) continue;  // a smaller team than nt (nested call, OMP_THREAD_LIMIT, OMP_DYNAMIC)
        const double* F = acc[t].data() + (id * n3 + k) * n * n;
        double* g = (*G[id])[k].a.data();
        for (std::size_t m = 0; m < n; ++m)
          for (std::size_t l = 0; l < n; ++l) g[m * n + l] += F[m * n + l] + F[l * n + m];
      }
}

// Runs [first, last) of consecutive indices with atom_of[i] == atom
std::vector<std::pair<std::size_t, std::size_t>> atom_runs(const std::vector<int>& atom_of, int atom) {
  std::vector<std::pair<std::size_t, std::size_t>> runs;
  for (std::size_t i = 0; i < atom_of.size();) {
    if (atom_of[i] != atom) {
      ++i;
      continue;
    }
    std::size_t j = i;
    while (j < atom_of.size() && atom_of[j] == atom) ++j;
    runs.push_back({i, j});
    i = j;
  }
  return runs;
}

std::vector<int> function_atoms(const bite::Basis& b) {
  std::vector<int> a(b.nbf(), 0);
  for (std::size_t s = 0; s < b.nshell(); ++s) {
    const bite::ShellView sv = b.shell(s);
    for (int f = 0; f < sv.nfunc; ++f) a[sv.offset + f] = sv.atom;
  }
  return a;
}

void trim_heap();  // below
// MKL keeps the packing buffers of every thread between calls (0.5 GB on 16 threads after the XC part of triglycine)
void free_blas_buffers() {
#if defined(DUSK_BLAS_MKL)
  mkl_free_buffers();
#endif
  trim_heap();
}

// Bytes of add_ri_parts with the dense tensors: d(mn|P)/dA and its transform, c^pi, the half transforms and b^pi,x, and
// (P|Q)^x; with_k also r^ij,x of all coordinates.
double dense_ri_bytes(std::size_t n, std::size_t na, const std::vector<Orbitals>& orbs, std::size_t n3, bool with_k) {
  std::size_t no_all = 0, no_max = 0;
  for (const Orbitals& o : orbs) no_all += o.no, no_max = std::max(no_max, o.no);
  return 8.0 * (2.0 * 3 * n * n * na + 6.0 * n * no_all * na + static_cast<double>((with_k ? n3 : 0) + 3) * no_max * no_max * na + 3.0 * na * na);
}

/// The two-electron parts of the density-fitted energy (docs/hessian-analytic.md, "Density fitting"):
//   E_J = 1/2 gamma M^-1 gamma, gamma_P = sum P_mn (mn|P);   E_K = -ax occ/2 sum_s sum_ij b^ij M^-1 b^ij, b^ij_P = (ij|P),
// (occ = 2 restricted: one set of orbitals; 1 unrestricted: the orbitals of each spin, i, j of that spin), differentiated
// exactly (the auxiliary functions move, M^-1 is differentiated). Adds the second derivative at fixed orbitals to H
// (3N x 3N) and the skeleton derivative J^x[P] - ax K^x[P_s] to Fmo[s] (nmo x nocc MO blocks, one per coordinate).
// with_k = false: the Coulomb part only; with_j = false: the exchange part only (the short-range exchange of a range-
// separated hybrid: the fitter of the SCF's K(erfc) builder, whose three-index integrals AND metric use erfc(omega r)/r,
// bite::ExecOptions::omega < 0, ax = its factor bx). With c^pq = M^-1 b^pq and r^ij,x = b^ij,x - M^x c^ij:
//   second derivative of q(b) = b M^-1 b:   2 c b^xy - c M^xy c + 2 r^y M^-1 r^x
//   J^x_pj = b^pj,x c + c^pj r^x_J,   K^x[P_s]_pj = sum_i (b^pi,x c^ij + c^pi r^ij,x)
// Memory: the dense ip1 tensors d(mn|P)/dA (3 nbf^2 naux doubles, two alive at a time), c^pi (nbf nocc naux per spin)
// and, with_k, r^ij,x M^-1/2 for all coordinates (3N nocc^2 naux, one spin at a time). When they exceed budget_bytes the
// same terms come from blocks of auxiliary functions and of occupied pairs (ri_batched.hpp); std::invalid_argument when
// the smallest blocks do not fit either.
void add_ri_parts(const bite::Basis& basis, RIBuilder& ri, const std::vector<Orbitals>& orbs, const Matrix& P, double ax, bool with_j,
                  bool with_k, int threads, double budget_bytes, int verbosity, std::vector<double>& H, std::vector<std::vector<Matrix>>& Fmo) {
  const bite::DensityFitter& fit = ri.fitter();
  const bite::Basis& aux = fit.aux();
  const bite::ExecOptions ef = fit.options().exec;
  if (ri.fit_info().ndropped != 0)
    throw std::invalid_argument("hessian_analytic: the auxiliary basis is linearly dependent " +
                                std::string(ef.omega != 0 ? "in the short-range (erfc) metric of the range-separated exchange " : "") +
                                "(" + std::to_string(ri.fit_info().ndropped) +
                                " directions of the fitting metric were dropped); the Hessian of that fit is not implemented" +
                                std::string(ef.omega != 0 ? " (use jk = Direct or Stored, or hessian_fd)" : ""));
  const std::size_t ns = orbs.size(), n = orbs[0].n, na = fit.naux(), n3 = Fmo[0].size(), nat = n3 / 3;
  const double occ = ns == 1 ? 2.0 : 1.0;
  const int natom = static_cast<int>(nat);
  const double need = dense_ri_bytes(n, na, orbs, n3, with_k);
  const bool batched = need > budget_bytes;
  RIBatchPlan plan;
  if (batched) {
    free_blas_buffers();
    std::vector<std::size_t> nocc;
    for (const Orbitals& o : orbs) nocc.push_back(o.no);
    plan = plan_ri_batches(n, na, static_cast<std::size_t>(aux.max_nfunc()), n3, nocc, with_k, budget_bytes,
                           20.0 * 1048576.0 * (threads > 0 ? threads : omp_get_max_threads()));  // measured: about 20 MB per thread
    const auto mb = [](double bytes) {
      char buf[32];
      std::snprintf(buf, sizeof buf, bytes < 100 * 1048576.0 ? "%.1f" : "%.0f", bytes / 1048576.0);
      return std::string(buf);
    };
    if (plan.smallest_bytes > budget_bytes)
      throw std::invalid_argument("hessian_analytic: the density-fitted derivative integrals need " + mb(plan.smallest_bytes) +
                                  " MB even in the smallest batches, more than the " + mb(budget_bytes) +
                                  " MB (3/4 of what Options::memory_mb leaves beside the SCF); raise memory_mb");
    if (verbosity > 0)
      std::printf("hessian_analytic: density-fitted derivative integrals in batches: %.0f of %.0f MB (dense tensors: %.0f MB), blocks of %zu "
                  "of %zu auxiliary functions, %zu pass%s\n",
                  plan.bytes / 1048576.0, budget_bytes / 1048576.0, need / 1048576.0, plan.block, na, plan.passes, plan.passes == 1 ? "" : "es"),
          std::fflush(stdout);
  }
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  const blas::ThreadScope blas_threads(threads);  // threads > 0: BLAS as the SCF
  const std::span<const double> X = fit.inverse_root();  // X X^T = M^-1
  const int ina = static_cast<int>(na), in = static_cast<int>(n);

  // c^pi = M^-1 (pi|.) for every MO p and occupied i of each spin, from the tensor of the energy; c^ij: its first no^2 rows
  std::vector<std::vector<double>> cpi(ns);
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t no = orbs[s].no;
    if (!batched) cpi[s].assign(n * no * na, 0.0);
    if (no == 0) continue;
    if (batched) {  // the occupied q only, M^-1/2 applied in place
      ri.fitted_pairs(orbs[s].C, orbs[s].Co, cpi[s]);  // [(p no + i) naux + Q] = (pi|.) X
      std::vector<double> row(no * na);
      for (std::size_t p = 0; p < n; ++p) {
        double* b = cpi[s].data() + p * no * na;
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(no), ina, ina, 1.0, b, ina, X.data(), ina, 0.0, row.data(), ina);
        std::copy(row.begin(), row.end(), b);
      }
      continue;
    }
    std::vector<double> bt;
    ri.fitted_pairs(orbs[s].C, bt);  // [(p n + q) naux + Q] = (pq|.) X
    for (std::size_t p = 0; p < n; ++p)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(no), ina, ina, 1.0, bt.data() + p * n * na, ina, X.data(), ina,
                  0.0, cpi[s].data() + p * no * na, ina);
  }
  std::vector<double> c(na, 0.0);  // M^-1 gamma (with_j)
  for (std::size_t s = 0; s < ns && with_j; ++s)
    for (std::size_t i = 0; i < orbs[s].no; ++i)
      for (std::size_t q = 0; q < na; ++q) c[q] += occ * cpi[s][(i * orbs[s].no + i) * na + q];

  // ---- second-derivative integrals at fixed orbitals: 2 c b^xy - c M^xy c per quadratic form ----
  std::vector<double> t(n3 * n3);
  if (with_j) {
    bite::coulomb_3c_hessian(basis, aux, P.a.data(), c.data(), natom, t.data(), ef);
    add_scaled(H, 1.0, t);
    bite::coulomb_2c_hessian(aux, c.data(), c.data(), natom, t.data(), ef);
    add_scaled(H, -0.5, t);
  }
  if (with_k) {  // the dense route's Gamma (nbf^2 naux) is gone before the ip1 tensors of `need` (6 nbf^2 naux) exist
    std::vector<RIExchangeOrbitals> ko;
    double held = 0;  // c^pi
    for (const std::vector<double>& x : cpi) held += 8.0 * static_cast<double>(x.size());
    for (std::size_t s = 0; s < ns; ++s) ko.push_back({&orbs[s].Co, cpi[s].data()});
    add_ri_exchange_second_derivatives(basis, aux, ko, ax * occ, natom, ef, RIExchangeRoute::Auto, H,
                                       batched ? std::max(1.0, budget_bytes - held) : 0.0);
  }

  const std::vector<double> dM = bite::coulomb_2c_deriv(aux, ef);  // [3][P][Q], d/dA_P
  const std::vector<int> ao_atom = function_atoms(basis), aux_atom = function_atoms(aux);
  std::vector<double> rJall(n3 * na, 0.0), gram(n3 * n3);
  if (batched) {
    free_blas_buffers();
    std::vector<RIBatchOrbitals> bo;
    for (const Orbitals& o : orbs) bo.push_back({&o.C, &o.Co});
    add_ri_first_derivatives_batched(basis, fit, bo, cpi, c, dM, ax, with_j, with_k, threads, plan, H, Fmo, rJall);
  }
  for (std::size_t s = 0; s < ns && !batched; ++s) {  // the dense tensors
    const Orbitals& orb = orbs[s];
    const std::size_t no = orb.no, noo = no * no;
    if (no == 0) continue;
    const int ino = static_cast<int>(no);
    const double* coo = cpi[s].data();
    // ---- first-derivative integrals (dense ip1 tensors), half-transformed ----
    // O[x][mu][q][P] = sum_nu d(mu nu|P)/dA_mu C(nu, q);  Aa[x][p][i][P] = sum C(mu, p) Co(nu, i) d(mu nu|P)/dA_P
    Buffer O(3 * n * n * na), Aa(3 * n * no * na);
    {
      const std::vector<double> d3 = bite::coulomb_3c_deriv_orb(basis, aux, ef);  // [3][mu][nu][P]
      for (std::size_t xm = 0; xm < 3 * n; ++xm)
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, in, ina, in, 1.0, orb.C.a.data(), in, d3.data() + xm * n * na, ina, 0.0,
                    O.data() + xm * n * na, ina);
    }
    {
      const std::vector<double> d3 = bite::coulomb_3c_deriv_aux(basis, aux, ef);  // [3][mu][nu][P]
      Buffer half(n * no * na);
      for (int x = 0; x < 3; ++x) {
        for (std::size_t m = 0; m < n; ++m)
          cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, ino, ina, in, 1.0, orb.Co.a.data(), ino, d3.data() + (x * n + m) * n * na,
                      ina, 0.0, half.data() + m * no * na, ina);
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, in, static_cast<int>(no * na), in, 1.0, orb.C.a.data(), in, half.data(),
                    static_cast<int>(no * na), 0.0, Aa.data() + x * n * no * na, static_cast<int>(no * na));
      }
    }
    // T1[x][ij][P] = sum_Q c^ij_Q dM[x][P][Q]
    Buffer T1(3 * noo * na);
    for (int x = 0; x < 3; ++x)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(noo), ina, ina, 1.0, coo, ina, dM.data() + x * na * na, ina,
                  0.0, T1.data() + x * noo * na, ina);

    Buffer bx(n * no * na), rx(noo * na), Rt(with_k ? n3 * noo * na : 0);
    std::vector<double> J(n * no), K(n * no);
    for (std::size_t a = 0; a < nat; ++a) {
      const auto ao_runs = atom_runs(ao_atom, static_cast<int>(a)), aux_runs = atom_runs(aux_atom, static_cast<int>(a));
      for (int x = 0; x < 3; ++x) {
        const std::size_t k = 3 * a + x;
        // b^pi,x = (pi|P)^x: the orbital centres of the atom through p and through i, and its auxiliary functions
        {
          const blas::ThreadScope serial(1);
#pragma omp parallel for schedule(static) num_threads(nt)
          for (std::ptrdiff_t pp = 0; pp < static_cast<std::ptrdiff_t>(n); ++pp) {
            const std::size_t p = static_cast<std::size_t>(pp);
            double* row = bx.data() + p * no * na;
            std::fill(row, row + no * na, 0.0);
            for (const auto& [m0, m1] : ao_runs)
              for (std::size_t m = m0; m < m1; ++m) {
                const double* om = O.data() + (x * n + m) * n * na;
                cblas_daxpy(static_cast<int>(no * na), orb.C(m, p), om, 1, row, 1);
                for (std::size_t i = 0; i < no; ++i) cblas_daxpy(ina, orb.Co(m, i), om + p * na, 1, row + i * na, 1);
              }
            const double* ap = Aa.data() + (x * n + p) * no * na;
            for (const auto& [q0, q1] : aux_runs)
              for (std::size_t i = 0; i < no; ++i)
                for (std::size_t q = q0; q < q1; ++q) row[i * na + q] += ap[i * na + q];
          }
        }
        // r^ij,x = b^ij,x - M^x c^ij,  (M^x c)_P = [P on the atom] sum_Q dM[P][Q] c_Q + sum_{Q on the atom} dM[Q][P] c_Q
#pragma omp parallel for schedule(static) num_threads(nt)
        for (std::ptrdiff_t ij = 0; ij < static_cast<std::ptrdiff_t>(noo); ++ij) {
          std::copy_n(bx.data() + ij * na, na, rx.data() + ij * na);
          for (const auto& [q0, q1] : aux_runs)
            for (std::size_t q = q0; q < q1; ++q) rx[ij * na + q] -= T1[(x * noo + ij) * na + q];
        }
        for (const auto& [q0, q1] : aux_runs) {
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, static_cast<int>(noo), ina, static_cast<int>(q1 - q0), -1.0, coo + q0, ina,
                      dM.data() + (x * na + q0) * na, ina, 1.0, rx.data(), ina);
        }
        if (with_j) {
          double* rJ = rJall.data() + k * na;
          for (std::size_t i = 0; i < no; ++i)
            for (std::size_t q = 0; q < na; ++q) rJ[q] += occ * rx[(i * no + i) * na + q];
          // skeleton derivative Fock matrix, MO block: b^pj,x c here, c^pj r^x_J (r_J of both spins) below
          cblas_dgemv(CblasRowMajor, CblasNoTrans, static_cast<int>(n * no), ina, 1.0, bx.data(), ina, c.data(), 1, 0.0, J.data(), 1);
          for (std::size_t i = 0; i < n * no; ++i) Fmo[s][k].a[i] += J[i];
        }
        if (with_k) {
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, in, ino, static_cast<int>(no * na), 2.0, bx.data(), static_cast<int>(no * na),
                      coo, static_cast<int>(no * na), 0.0, K.data(), ino);
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, in, ino, static_cast<int>(no * na), 2.0, cpi[s].data(),
                      static_cast<int>(no * na), rx.data(), static_cast<int>(no * na), 1.0, K.data(), ino);
          for (std::size_t i = 0; i < n * no; ++i) Fmo[s][k].a[i] -= 0.5 * ax * K[i];
          // r X for the cross terms r^y M^-1 r^x
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, static_cast<int>(noo), ina, ina, 1.0, rx.data(), ina, X.data(), ina, 0.0,
                      Rt.data() + k * noo * na, ina);
        }
      }
    }
    // E_K cross terms: -2 ax occ/2 sum_ij r^ij,y M^-1 r^ij,x
    if (with_k) {
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(n3), static_cast<int>(n3), static_cast<int>(noo * na), 1.0,
                  Rt.data(), static_cast<int>(noo * na), Rt.data(), static_cast<int>(noo * na), 0.0, gram.data(), static_cast<int>(n3));
      add_scaled(H, -ax * occ, gram);
    }
  }
  // the Coulomb part c^pj r^x_J of the skeleton Fock matrices, and the E_J cross terms r_J^y M^-1 r_J^x
  if (!with_j) return;
  std::vector<double> rJt(n3 * na), J;
  for (std::size_t k = 0; k < n3; ++k) {
    const double* rJ = rJall.data() + k * na;
    for (std::size_t s = 0; s < ns; ++s) {
      const std::size_t no = orbs[s].no;
      if (no == 0) continue;
      J.assign(n * no, 0.0);
      cblas_dgemv(CblasRowMajor, CblasNoTrans, static_cast<int>(n * no), ina, 1.0, cpi[s].data(), ina, rJ, 1, 0.0, J.data(), 1);
      for (std::size_t i = 0; i < n * no; ++i) Fmo[s][k].a[i] += J[i];
    }
    cblas_dgemv(CblasRowMajor, CblasTrans, ina, ina, 1.0, X.data(), ina, rJ, 1, 0.0, rJt.data() + k * na, 1);
  }
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(n3), static_cast<int>(n3), ina, 1.0, rJt.data(), ina, rJt.data(), ina,
              0.0, gram.data(), static_cast<int>(n3));
  add_scaled(H, 1.0, gram);
}

// R_s[dP] = J[dP_a + dP_b] - ax K[dP_s] (+ fxc_s) of the SCF's own builders for the spin density changes dP_s = X_s (restricted:
// one X = dP_a = dP_b, response_products' singlet; unrestricted: X_a, X_b), as nmo x nocc MO blocks of each spin.
// Each trial is scaled to max|X| = 1 for the product and the result scaled back (the products are linear in X): the J/K
// builders screen with an absolute threshold on |D| x integral bound (Options::integral_threshold), so the shrinking
// CG directions of the late iterations would otherwise lose most of their integrals. Without the scaling alanine
// def2-TZVP HF with recomputed integrals (memory_mb 1000) stalled at a residual of 1.3e-8 for 60 iterations.
// Memory (Options::memory_mb): the trials go in batches of at most `batch` (the trial matrices of one batch and their
// products are what this adds to the J/K builders' own buffers); trial(t) makes trial t (one matrix per spin) when its
// batch comes. The batches change only the screening maxima of the J/K builders (block maxima over the densities of one
// call). Returns out[t][s].
// Gives the free pages of the heap back to the system (glibc keeps what its per-thread arenas freed; the peak of the
// next part of the Hessian would come on top). Elsewhere nothing.
void trim_heap() {
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
}

// threads of a parallel loop for Options::threads (0: all)
int team(int threads) { return threads > 0 ? threads : omp_get_max_threads(); }

// la::maxabs on nt threads
double largest(const Matrix& A, int nt) {
  double m = 0;
  const double* const a = A.data();
#pragma omp parallel for schedule(static) reduction(max : m) num_threads(nt)
  for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(A.a.size()); ++i) m = std::max(m, std::abs(a[i]));
  return m;
}

// What the callback of mo_response makes for a trial: the matrices X_s = Co_s y_s^T + y_s Co_s^T, their factors y_s, or the factors for the
// XC part, to which a caller may add the fixed part of the first-order density.
enum class Trial { Density, Factors, XCFactors };

// The XC part of the trials X_s = Co_s y_s^T + y_s Co_s^T from their factors y (XC::response_occ), apart from J/K and in batches of
// its own: the factors are smaller than the trials, and a pass over the grid pays only for several of them.
struct XcOcc {
  dft::XC* xc = nullptr;
  std::vector<Matrix> D, Co;  // per spin (restricted: alpha)
  std::vector<double> scale;  // XC::response_occ's
  std::size_t batch = 1;
  double buffer_bytes = 0;
};
// out[t][s] = C_s^T fxc[X]_s Co_s (nmo x nocc); trial(t, XCFactors): the factors y. Where the factors do not pay (few trials, or many
// occupied orbitals for the basis), XC::response for each trial. screened is set when something was left out.
template <class MakeTrial>
std::vector<std::vector<Matrix>> xc_response_mo(const XcOcc& o, const std::vector<Orbitals>& orbs, std::size_t count, double eps,
                                                bool& screened, MakeTrial&& trial) {
  Timer tm("response_xc");
  const std::size_t ns = orbs.size(), passes = (count + o.batch - 1) / o.batch, batch = passes ? (count + passes - 1) / passes : 0;
  std::vector<std::vector<Matrix>> out(count, std::vector<Matrix>(ns));
  std::size_t nocc = 0;
  for (const Matrix& c : o.Co) nocc += c.cols;
  const bool pays = o.xc->response_occ_pays(batch, nocc, ns, eps, o.scale);
  for (std::size_t b0 = 0; b0 < count; b0 += batch) {
    const std::size_t nb = std::min(batch, count - b0);
    std::vector<Matrix> Y, V;
    for (std::size_t t = 0; t < nb; ++t)
      for (Matrix& y : trial(b0 + t, Trial::XCFactors)) Y.push_back(std::move(y));
    if (pays) {
      o.xc->response_occ(o.D, o.Co, Y, V, eps, o.scale, o.buffer_bytes);
      screened = screened || eps > 0;
    } else {
      for (std::size_t t = 0; t < nb; ++t) {
        std::vector<Matrix> X(ns), dV;
        for (std::size_t s = 0; s < ns; ++s) {
          X[s] = la::gemm(o.Co[s], false, Y[t * ns + s], true);
          for (std::size_t i = 0; i < X[s].rows; ++i)
            for (std::size_t j = 0; j <= i; ++j) X[s](i, j) = X[s](j, i) = X[s](i, j) + X[s](j, i);
        }
        o.xc->response(o.D, X, dV);
        for (std::size_t s = 0; s < ns; ++s) V.push_back(la::gemm(dV[s], false, o.Co[s], false));
      }
    }
    for (std::size_t t = 0; t < nb; ++t)
      for (std::size_t s = 0; s < ns; ++s) out[b0 + t][s] = la::gemm(orbs[s].C, true, V[t * ns + s], false);
  }
  return out;
}

// exchange: K from the factors of the trials where the builder can (response_products_occ).
// With xc: the XC part from the factors, also given in xc_part (trial(t, XCFactors) makes them); else xc_part stays empty.
template <class MakeTrial>
std::vector<std::vector<Matrix>> mo_response(SCF& scf, const Result& r, const std::vector<Orbitals>& orbs, std::size_t count,
                                             std::size_t batch, bool exchange, dft::XC* kernel, const XcOcc* xc, double xc_eps,
                                             std::vector<std::vector<Matrix>>& xc_part, bool& screened, MakeTrial&& trial) {
  const std::size_t ns = orbs.size();
  const int nt = team(scf.options().threads);
  if (xc) {
    xc_part = xc_response_mo(*xc, orbs, count, xc_eps, screened, trial);
    trim_heap();
  }
  std::vector<std::vector<Matrix>> out(count, std::vector<Matrix>(ns));
  batch = std::max<std::size_t>(batch, 1);
  std::vector<Matrix> Co;
  if (exchange)
    for (const Orbitals& o : orbs) Co.push_back(o.Co);
  for (std::size_t b0 = 0; b0 < count; b0 += batch) {
    const std::size_t nb = std::min(batch, count - b0);
    std::vector<Matrix> X, Y, KCo;  // Y, KCo: the exchange from the factors (response_products_occ)
    X.reserve(nb * ns);
    std::vector<double> scale(nb, 1.0);
    for (std::size_t t = 0; t < nb; ++t) {
      std::vector<Matrix> x = trial(b0 + t, Trial::Density);
      double m = 0;
      for (const Matrix& xs : x) m = std::max(m, largest(xs, nt));
      for (Matrix& xs : x) {
        if (m > 0) {
          double* const v = xs.data();
#pragma omp parallel for schedule(static) num_threads(nt)
          for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(xs.a.size()); ++i) v[i] /= m;
        }
        X.push_back(std::move(xs));
      }
      if (exchange)
        for (Matrix& y : trial(b0 + t, Trial::Factors)) {
          if (m > 0)
            for (double& v : y.a) v /= m;
          Y.push_back(std::move(y));
        }
      if (m > 0) scale[t] = m;
    }
    {
      const ResponseSpin spin = ns == 1 ? ResponseSpin::Singlet : ResponseSpin::Unrestricted;
      ResponseProducts rp = exchange ? response_products_occ(scf, r, X, Co, Y, KCo, spin, !xc, kernel)
                            : xc     ? response_products_jk(scf, r, X, spin)
                                     : response_products(scf, r, X, spin, 1e-4, kernel);
      X.clear(), X.shrink_to_fit(), Y.clear(), Y.shrink_to_fit();
      for (std::size_t t = 0; t < nb; ++t)
        for (std::size_t s = 0; s < ns; ++s) {
          const std::size_t q = t * ns + s;
          Matrix R = std::move(rp.J[q]);
          const double *const k = rp.K[q].a.empty() ? nullptr : rp.K[q].data(), *const f = xc ? nullptr : rp.fxc[q].data();
          double* const v = R.data();
#pragma omp parallel for schedule(static) num_threads(nt)
          for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(R.a.size()); ++i) {
            if (k) v[i] -= k[i];
            if (f) v[i] += f[i];
            v[i] *= scale[t];
          }
          if (!xc) rp.fxc[q] = Matrix();
          rp.K[q] = Matrix();
          out[b0 + t][s] = mo_block(orbs[s], R);
          if (!KCo.empty()) la::axpy(out[b0 + t][s], -scale[t], la::gemm(orbs[s].C, true, KCo[q], false)), KCo[q] = Matrix();
          if (xc) la::axpy(out[b0 + t][s], 1.0, xc_part[b0 + t][s]);
        }
    }
    trim_heap();  // the builders' per-thread buffers of this batch, before the next one allocates its own
  }
  return out;
}

// The unknowns as the block solver has them: the nv x no matrices of the spins one after the other
Matrix from_flat(const std::vector<Orbitals>& orbs, const double* u, std::size_t s) {
  for (std::size_t t = 0; t < s; ++t) u += orbs[t].nv * orbs[t].no;
  Matrix U(orbs[s].nv, orbs[s].no);
  std::copy(u, u + U.a.size(), U.a.begin());
  return U;
}
// the virtual-occupied part of R_s (all MOs x occupied) of all spins
void to_flat(const std::vector<Orbitals>& orbs, const std::vector<Matrix>& R, double* u) {
  for (std::size_t s = 0; s < orbs.size(); ++s) u = std::copy(R[s].a.begin() + orbs[s].no * orbs[s].no, R[s].a.end(), u);
}

// X = Cv U Co^T + Co U^T Cv^T (the spin density change of the virtual-occupied rotation U, nv x no)
Matrix vo_trial(const Orbitals& orb, const Matrix& U, int nt) {
  Matrix X = la::gemm(la::gemm(orb.Cv, false, U, false), false, orb.Co, true);
#pragma omp parallel for schedule(static, 8) num_threads(nt) if (orb.n >= 256)
  for (std::ptrdiff_t m = 0; m < static_cast<std::ptrdiff_t>(orb.n); ++m)
    for (std::size_t l = 0; l <= static_cast<std::size_t>(m); ++l) X(m, l) = X(l, m) = X(m, l) + X(l, m);
  return X;
}

}  // namespace

void add_ri_exchange_second_derivatives(const bite::Basis& basis, const bite::Basis& aux, const std::vector<RIExchangeOrbitals>& orbs,
                                        double fac, int natom, const bite::ExecOptions& exec, RIExchangeRoute route,
                                        std::vector<double>& H, double budget_bytes) {
  const std::size_t n = basis.nbf(), na = aux.nbf();
  const int in = static_cast<int>(n), ina = static_cast<int>(na);
  std::vector<double> t(9 * static_cast<std::size_t>(natom) * static_cast<std::size_t>(natom));
  if (route == RIExchangeRoute::Auto) {
    std::size_t no_all = 0;
    for (const RIExchangeOrbitals& o : orbs) no_all += o.Co->cols;
    route = no_all >= 4 ? RIExchangeRoute::Dense : RIExchangeRoute::PerPair;
  }
  if (route == RIExchangeRoute::PerPair) {
    // the weight of (mn|P)^xy is not a product D x c: one call per occupied pair i >= j of each spin, D^ij = C_i C_j^T
    Matrix Dij(n, n);
    for (const RIExchangeOrbitals& o : orbs) {
      const Matrix& Co = *o.Co;
      const std::size_t no = Co.cols;
      for (std::size_t i = 0; i < no; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
          for (std::size_t m = 0; m < n; ++m)
            for (std::size_t l = 0; l < n; ++l) Dij(m, l) = Co(m, i) * Co(l, j);
          const double w = (i == j ? 1.0 : 2.0) * fac / 2;
          const double* cij = o.cij + (i * no + j) * na;
          bite::coulomb_3c_hessian(basis, aux, Dij.a.data(), cij, natom, t.data(), exec);
          add_scaled(H, -2 * w, t);
          bite::coulomb_2c_hessian(aux, cij, cij, natom, t.data(), exec);
          add_scaled(H, w, t);
        }
    }
    return;
  }
  // Gamma[m][n][P] = -fac sum_s sum_ij Co(m, i) Co(n, j) c^ij[P],  G[P][Q] = fac/2 sum_s sum_ij c^ij[P] c^ij[Q]
  std::size_t no_max = 0;
  for (const RIExchangeOrbitals& o : orbs) no_max = std::max(no_max, o.Co->cols);
  const double per_q = 8.0 * static_cast<double>(n * n + n * no_max + no_max * no_max), whole = per_q * na + 8.0 * na * na;
  if (budget_bytes > 0 && whole > budget_bytes) {  // the sums below, block by block of the auxiliary functions
    std::vector<double> G(na * na, 0.0), gamma, half, cb;
    const double block = std::clamp((budget_bytes - 8.0 * na * na) / per_q, 1.0, static_cast<double>(na));
    for (const RIAuxBlock& b : ri_aux_blocks(aux, static_cast<std::size_t>(block))) {
      const int inq = static_cast<int>(b.nq);
      gamma.assign(n * n * b.nq, 0.0);
      for (const RIExchangeOrbitals& o : orbs) {
        const std::size_t no = o.Co->cols;
        if (no == 0) continue;
        const int ino = static_cast<int>(no), inoq = static_cast<int>(no * b.nq);
        cb.resize(no * no * b.nq), half.resize(n * no * b.nq);
        for (std::size_t ij = 0; ij < no * no; ++ij) std::copy_n(o.cij + ij * na + b.q0, b.nq, cb.data() + ij * b.nq);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, in, inoq, ino, 1.0, o.Co->a.data(), ino, cb.data(), inoq, 0.0, half.data(), inoq);
        for (std::size_t m = 0; m < n; ++m)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, in, inq, ino, -fac, o.Co->a.data(), ino, half.data() + m * no * b.nq, inq,
                      1.0, gamma.data() + m * n * b.nq, inq);
      }
      bite::coulomb_3c_hessian_general(basis, b.aux, gamma.data(), natom, t.data(), exec);
      add_scaled(H, 1.0, t);
    }
    for (const RIExchangeOrbitals& o : orbs) {
      const int ij = static_cast<int>(o.Co->cols * o.Co->cols);
      if (ij > 0) cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, ina, ina, ij, 0.5 * fac, o.cij, ina, o.cij, ina, 1.0, G.data(), ina);
    }
    bite::coulomb_2c_hessian_general(aux, G.data(), natom, t.data(), exec);
    add_scaled(H, 1.0, t);
    return;
  }
  std::vector<double> gamma(n * n * na, 0.0), G(na * na, 0.0), half;
  for (const RIExchangeOrbitals& o : orbs) {
    const std::size_t no = o.Co->cols;
    if (no == 0) continue;
    const int ino = static_cast<int>(no), inoa = static_cast<int>(no * na);
    half.assign(n * no * na, 0.0);  // [m][j][P] = sum_i Co(m, i) c^ij[P]
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, in, inoa, ino, 1.0, o.Co->a.data(), ino, o.cij, inoa, 0.0, half.data(), inoa);
    for (std::size_t m = 0; m < n; ++m)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, in, ina, ino, -fac, o.Co->a.data(), ino, half.data() + m * no * na, ina,
                  1.0, gamma.data() + m * n * na, ina);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, ina, ina, ino * ino, 0.5 * fac, o.cij, ina, o.cij, ina, 1.0, G.data(), ina);
  }
  bite::coulomb_3c_hessian_general(basis, aux, gamma.data(), natom, t.data(), exec);
  add_scaled(H, 1.0, t);
  bite::coulomb_2c_hessian_general(aux, G.data(), natom, t.data(), exec);
  add_scaled(H, 1.0, t);
}

HessianResult hessian_analytic(SCF& scf, const Result& r, const HessianAnalyticOptions& ho) {
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("hessian_analytic: " + what); };
  if (!(ho.cphf_tolerance > 0) || !std::isfinite(ho.cphf_tolerance)) refuse("cphf_tolerance must be > 0");
  if (!(ho.cphf_xc_screening >= 0) || !std::isfinite(ho.cphf_xc_screening)) refuse("cphf_xc_screening must be >= 0");
  if (ho.cphf_max_iterations < 1) refuse("cphf_max_iterations must be >= 1");
  if (ho.cphf_batch < 0) refuse("cphf_batch must be >= 0");
  const AnalyticHessianContext ctx = analytic_hessian_context(scf, r);
  const Molecule& mol = ctx.mol;
  const bite::Basis& basis = ctx.basis;
  FockModel& model = ctx.model;
  const bool unr = r.wfn.unrestricted;
  const std::size_t ns = unr ? 2 : 1;
  if (mol.atoms.empty()) refuse("no atoms");
  if (dft::XC* xc = model.xc()) {
    const dft::Functional& f = xc->functional();
    if (f.vv10_b != 0) refuse("VV10 non-local correlation is not implemented (hessian_fd)");
  }
  if (unr && (r.wfn.nalpha < 1 || r.wfn.nbeta < 1))
    refuse("an unrestricted reference without electrons of one spin is not covered (hessian_fd)");
  // J and K as the builders of the run computed them (as SCF::gradient): four-index integrals, or density fitting
  RIBuilder* ri = dynamic_cast<RIBuilder*>(model.jk());
  if (ri && ri->short_range() != 0) refuse("Options::ri_rsh_one_tensor is not implemented (set it to false, or hessian_fd)");
  // a range-separated hybrid with jk = RI: the short-range exchange fitted in the erfc metric (its own builder and fitter)
  RIBuilder* ri_sr = model.exchange_short() != 0 ? dynamic_cast<RIBuilder*>(model.jk_short()) : nullptr;
  const bool k_fitted = ri && model.exchange_full() != 0;
  const auto t_start = std::chrono::steady_clock::now();
  auto t0 = t_start;
  const auto lap = [&](const char* what) {
    trim_heap();
    if (ho.verbosity > 0)
      std::printf("hessian_analytic: %-28s %9.2f s%s\n", what, seconds_since(t0), rss_text().c_str()), std::fflush(stdout);
    t0 = std::chrono::steady_clock::now();
  };

  const std::size_t nat = mol.atoms.size(), n3 = 3 * nat, n = basis.nbf(), nn = n * n;
  const int natom = static_cast<int>(nat);
  // occ: electrons per occupied orbital (2 restricted, 1 unrestricted); orbs[s] the pseudo-canonical orbitals of spin s
  const double occ = unr ? 1.0 : 2.0;
  std::vector<Orbitals> orbs;
  for (std::size_t s = 0; s < ns; ++s) orbs.push_back(pseudo_canonical(r.wfn, static_cast<int>(s)));
  bite::ExecOptions e;
  e.nthreads = ctx.opt.threads;
  e.screening.threshold = ctx.opt.integral_threshold;
  const double ax = model.exchange_full(), bx = model.exchange_short(), omega = model.exchange_omega();
  // Memory (docs/hessian-analytic.md, "Memory"): what the SCF object keeps (J/K tensors, the XC object's AO cache and
  // buffers, the SCF matrices) is taken off memory_mb; 3/4 of the rest bounds each large work array of the Hessian (the
  // thread counts of the derivative Fock and XC accumulators, BITE's pair views of the four-index second derivatives,
  // the dense RI tensors), at least 3/4 of 1/4 of memory_mb (the SCF's estimate counts its whole AO cache and J/K
  // buffers; with nothing left the accumulators would run on one thread: alanine def2-TZVP PBE at memory_mb 1000 took
  // 114 s instead of 16 s for the derivative Fock matrices). A part is refused only when one thread's arrays exceed 3/4
  // of memory_mb (as before). The CPHF trials go in batches whose matrices fit 1/4 of memory_mb (the J/K builders'
  // buffers take the other 3/4).
  // The XC object's AO cache is freed while the Hessian runs (XC::suspend_ao_cache; the response products then evaluate
  // the AO values per call) when it leaves less than 1/4 of memory_mb to the rest: alanine def2-TZVP PBE kept 334 / 985
  // MB of AO cache and buffers at memory_mb 300 / 1000 and missed memory_mb + 0.5 GB by 0.18 / 0.12 GB with it. The
  // next SCF call of the object fills the cache again (CacheOff, also on an exception).
  const double mb = 1048576.0, limit = 0.75 * ctx.opt.memory_mb * mb;
  struct CacheOff {
    dft::XC* xc = nullptr;
    ~CacheOff() {
      if (xc) xc->suspend_ao_cache(false);
    }
  } cache_off;
  double held = 0, freed = 0;
  {
    const FockModel::MemoryPlan& plan = model.memory_plan();
    held = plan.jk + plan.jk_sr + plan.scf + model.reduced_jk_bytes();
    if (dft::XC* xc = model.xc()) {
      const double cache = static_cast<double>(xc->ao_cache_bytes());
      held += static_cast<double>(xc->buffer_bytes());
      if (cache > 0 && ctx.opt.memory_mb * mb - held - cache < 0.25 * ctx.opt.memory_mb * mb)
        xc->suspend_ao_cache(true), cache_off.xc = xc, freed = cache, trim_heap();
      else
        held += cache;
    }
  }
  const double budget = 0.75 * std::max(0.25 * ctx.opt.memory_mb * mb, ctx.opt.memory_mb * mb - held);
  // the memory of the coarser response kernel (cphf_grid_level), which exists during the coupled-perturbed equations
  const double kernel_bytes = model.xc() && ho.cphf_grid_level > 0 && ho.cphf_grid_level < ctx.opt.grid_level ? 0.25 * budget : 0.0;
  // per trial and spin: the trial and its scaled copy, J, K, fxc of response_products and their sum (doubles of nbf^2)
  const std::size_t cphf_batch =
      ho.cphf_batch > 0
          ? static_cast<std::size_t>(ho.cphf_batch)
          : std::max<std::size_t>(1, static_cast<std::size_t>(0.25 * ctx.opt.memory_mb * mb / (8.0 * 10.0 * static_cast<double>(ns * n * n))));
  // The exchange of the CPHF from the factors of the trials: the bytes the builders need for it (one after the other) exist during the
  // CPHF only, so they do not reduce the budget of the derivative integrals. Not taken where less than half of memory_mb would be left.
  bool k_occ = model.exchange_full() != 0 || model.exchange_short() != 0;
  const double kept = held;  // by the SCF, for the line below
  if (k_occ) {
    std::size_t occupied = 0;
    for (const Orbitals& o : orbs) occupied += o.no;
    double more = model.exchange_full() != 0 ? static_cast<double>(model.jk()->response_exchange_bytes(occupied)) : 0.0;
    if (model.jk_short()) more = std::max(more, static_cast<double>(model.jk_short()->response_exchange_bytes(occupied)));
    if (more > 0 && held + kernel_bytes + more > 0.5 * ctx.opt.memory_mb * mb) k_occ = false;
    else held += more;
  }
  e.buffer_bytes = static_cast<std::size_t>(std::max(budget, 64.0 * mb));
  if (ho.verbosity > 0)
    std::printf("hessian_analytic: memory_mb %.0f, kept by the SCF %.0f MB (XC AO cache of %.0f MB freed), "
                "%.0f MB more for the exchange of the CPHF, work arrays %.0f MB, CPHF batches of %zu of %zu\n",
                ctx.opt.memory_mb, kept / mb, freed / mb, (held - kept) / mb, budget / mb, cphf_batch, n3), std::fflush(stdout);

  // P the total density, Ps the spin densities (unrestricted), W = sum_s occ C_os eps_os C_os^T
  const Matrix P = r.wfn.total_density();
  Matrix W(n, n);
  for (std::size_t s = 0; s < ns; ++s)
    la::axpy(W, occ, la::gemm(la::gemm(r.wfn.D[s], false, r.wfn.F[s], false), false, r.wfn.D[s], false));
  std::vector<bite::PointCharge> nuclei;
  for (std::size_t i = 0; i < nat; ++i) nuclei.push_back({mol.z_eff(i), mol.atoms[i].position});

  // ---- (1) second derivative at fixed density ----
  std::vector<double> H(n3 * n3, 0.0), t(n3 * n3, 0.0);
  for (std::size_t a = 0; a < nat; ++a)
    for (std::size_t b = 0; b < a; ++b) {
      const auto &p = mol.atoms[a].position, &q = mol.atoms[b].position;
      const double d[3] = {p[0] - q[0], p[1] - q[1], p[2] - q[2]};
      const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2], rr = std::sqrt(r2), zz = mol.z_eff(a) * mol.z_eff(b);
      for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y) {
          const double v = zz * (3 * d[x] * d[y] / (r2 * r2 * rr) - (x == y ? 1.0 / (r2 * rr) : 0.0));
          H[(3 * a + x) * n3 + 3 * a + y] += v, H[(3 * b + x) * n3 + 3 * b + y] += v;
          H[(3 * a + x) * n3 + 3 * b + y] -= v, H[(3 * b + x) * n3 + 3 * a + y] -= v;
        }
    }
  bite::kinetic_hessian(basis, P.a.data(), natom, t.data(), e);
  add_scaled(H, 1.0, t);
  bite::nuclear_hessian(basis, nuclei, P.a.data(), {}, natom, t.data(), e);
  add_scaled(H, 1.0, t);
  bite::overlap_hessian(basis, W.a.data(), natom, t.data(), e);
  add_scaled(H, -1.0, t);
  if (!ctx.ecp.empty()) {
    bite::ecp_hessian(basis, ctx.ecp, P.a.data(), natom, t.data(), e);
    add_scaled(H, 1.0, t);
  }
  // perturbations (point charges, held fixed): second derivative at fixed density here; dF/dR goes into h^x below
  // (asked for there, so that 3N nbf^2 doubles are not held through the two-electron stage beside its work arrays)
  for (const Term& term : ctx.terms) {
    std::vector<Matrix> no_hx;
    std::fill(t.begin(), t.end(), 0.0);
    if (!term.p->nuclear_hessian(P, t, no_hx))
      refuse("a perturbation without a second derivative (electric_field, one-electron matrix, callback) has a non-zero "
             "strength; point_charges are differentiated (else hessian_fd, or strength 0)");
    add_scaled(H, term.strength, t);
  }
  lap("one-electron second deriv.");
  {
    const bool j4 = !ri, k4 = ax != 0 && !k_fitted;
    if (!unr) {  // 1/2 J[P] P - ax/4 K[P] P
      const double cj = 0.5, ck = -0.25 * ax, cs = -0.25 * bx;
      if (j4 || k4) {
        bite::coulomb_4c_hessian(basis, 1, P.a.data(), P.a.data(), j4 ? &cj : nullptr, k4 ? &ck : nullptr, natom, t.data(), e);
        add_scaled(H, 1.0, t);
      }
      if (bx != 0 && !ri_sr) {
        bite::ExecOptions es = e;
        es.omega = -omega;
        bite::coulomb_4c_hessian(basis, 1, P.a.data(), P.a.data(), nullptr, &cs, natom, t.data(), es);
        add_scaled(H, 1.0, t);
      }
    } else {  // 1/2 J[P] P - ax/2 sum_s K[P_s] P_s: terms (P, P) for J and (P_s, P_s) for K
      std::vector<double> D, cj, ck;
      const auto term = [&](const Matrix& M, double j, double k) {
        D.insert(D.end(), M.a.begin(), M.a.end()), cj.push_back(j), ck.push_back(k);
      };
      if (j4) term(P, 0.5, 0.0);
      if (k4)
        for (std::size_t s = 0; s < ns; ++s) term(r.wfn.D[s], 0.0, -0.5 * ax);
      if (!cj.empty()) {
        bite::coulomb_4c_hessian(basis, cj.size(), D.data(), D.data(), cj.data(), ck.data(), natom, t.data(), e);
        add_scaled(H, 1.0, t);
      }
      if (bx != 0 && !ri_sr) {
        D.clear(), cj.clear(), ck.clear();
        for (std::size_t s = 0; s < ns; ++s) term(r.wfn.D[s], 0.0, -0.5 * bx);
        bite::ExecOptions es = e;
        es.omega = -omega;
        bite::coulomb_4c_hessian(basis, cj.size(), D.data(), D.data(), nullptr, ck.data(), natom, t.data(), es);
        add_scaled(H, 1.0, t);
      }
    }
  }
  lap("two-electron second deriv.");

  // ---- skeleton derivative matrices F_s^x = h^x + G_s^x and S^x, as nmo x nocc MO blocks of each spin ----
  std::vector<std::vector<Matrix>> Fmo(ns, std::vector<Matrix>(n3)), Smo(ns, std::vector<Matrix>(n3));
  {
    const std::vector<int> ao_atom = function_atoms(basis);
    std::vector<std::vector<Matrix>> Fx(ns, std::vector<Matrix>(n3, Matrix(n, n)));
    {
      const std::vector<double> dS = bite::overlap_deriv(basis, e), dT = bite::kinetic_deriv(basis, e);  // [3][mu][nu], d/dA_mu
      Matrix Sx(n, n);
      for (std::size_t a = 0; a < nat; ++a)
        for (int x = 0; x < 3; ++x) {
          std::fill(Sx.a.begin(), Sx.a.end(), 0.0);
          Matrix& F = Fx[0][3 * a + x];
          for (std::size_t mu = 0; mu < n; ++mu) {
            if (ao_atom[mu] != static_cast<int>(a)) continue;
            for (std::size_t nu = 0; nu < n; ++nu) {
              const double s = dS[(x * n + mu) * n + nu], k = dT[(x * n + mu) * n + nu];
              Sx(mu, nu) += s, Sx(nu, mu) += s;
              F(mu, nu) += k, F(nu, mu) += k;
            }
          }
          for (std::size_t s = 0; s < ns; ++s) Smo[s][3 * a + x] = mo_block(orbs[s], Sx);
        }
    }
    std::vector<int> atoms(nat);
    for (std::size_t a = 0; a < nat; ++a) atoms[a] = static_cast<int>(a);
    {
      const std::vector<double> dV = bite::nuclear_deriv_atoms(basis, nuclei, {}, atoms, e);  // [atom][3][mu][nu]
      for (std::size_t k = 0; k < n3; ++k)
        for (std::size_t i = 0; i < nn; ++i) Fx[0][k].a[i] += dV[k * nn + i];
    }
    if (!ctx.ecp.empty()) {
      const std::vector<double> dU = bite::ecp_deriv_atoms(basis, ctx.ecp, atoms, e);
      for (std::size_t k = 0; k < n3; ++k)
        for (std::size_t i = 0; i < nn; ++i) Fx[0][k].a[i] += dU[k * nn + i];
    }
    for (const Term& term : ctx.terms) {  // dF/dR of the perturbations (the same transient size as dV above)
      std::vector<double> no_H;
      std::vector<Matrix> hx(n3, Matrix(n, n));
      term.p->nuclear_hessian(P, no_H, hx);
      for (std::size_t k = 0; k < n3; ++k) la::axpy(Fx[0][k], term.strength, hx[k]);
    }
    for (std::size_t s = 1; s < ns; ++s) Fx[s] = Fx[0];  // h^x is the same for both spins
    lap("one-electron first deriv.");
    if (dft::XC* xc = model.xc()) {  // E_xc^xy and V_xc^x at fixed density, the grid moving with the atoms or held fixed (ho.grid_response)
      const double per_thread = 8.0 * (static_cast<double>(ns * n3 + 3 * ns) * static_cast<double>(nn) + static_cast<double>(n3 * n3));
      double b = per_thread <= limit ? std::max(budget, per_thread) : budget;
      // where the density-fitted part needs batches: the block scratch of a thread, up to the size of its matrices, counts too
      const auto batches = [&](const RIBuilder* f, bool k) { return f && dense_ri_bytes(n, f->fitter().naux(), orbs, n3, k) > budget; };
      if (per_thread <= limit && (batches(ri, k_fitted) || batches(ri_sr, true))) b = std::max(b / 2, per_thread), free_blas_buffers();
      if (unr) xc->hessian_unrestricted(mol, r.wfn.D[0], r.wfn.D[1], b, H, Fx[0], Fx[1], ho.grid_response);
      else xc->hessian(mol, r.wfn.D[0], b, H, Fx[0], ho.grid_response);
      lap("XC second derivatives");
    }
    // restricted: J^x[P] - ax/2 K^x[P] (= - ax K^x[P_a]); unrestricted: J^x[P] - ax K^x[P_s] for each spin
    std::vector<const Matrix*> Pk;
    std::vector<std::vector<Matrix>*> G;
    for (std::size_t s = 0; s < ns; ++s) Pk.push_back(unr ? &r.wfn.D[s] : &P), G.push_back(&Fx[s]);
    const double kf = unr ? 1.0 : 0.5;
    const double cj = ri ? 0.0 : 1.0, ck = k_fitted ? 0.0 : -kf * ax;
    if (cj != 0 || ck != 0)
      add_jk_deriv_exact(basis, P, cj, Pk, ck, 0.0, ctx.opt.integral_threshold, ctx.opt.threads, budget, limit, G);
    if (bx != 0 && !ri_sr) add_jk_deriv_exact(basis, P, 0.0, Pk, -kf * bx, -omega, ctx.opt.integral_threshold, ctx.opt.threads, budget, limit, G);
    lap("derivative Fock matrices");
    for (std::size_t s = 0; s < ns; ++s)
      for (std::size_t k = 0; k < n3; ++k) Fmo[s][k] = mo_block(orbs[s], Fx[s][k]);
  }
  if (ri) {
    add_ri_parts(basis, *ri, orbs, P, ax, true, k_fitted, ctx.opt.threads, budget, ho.verbosity, H, Fmo);
    lap("density-fitted J/K parts");
  }
  if (ri_sr) {  // - bx K(erfc), fitted in the erfc metric
    add_ri_parts(basis, *ri_sr, orbs, P, bx, false, true, ctx.opt.threads, budget, ho.verbosity, H, Fmo);
    lap("density-fitted K(erfc) parts");
  }

  // ---- coupled-perturbed equations, all 3N right-hand sides, both spins together ----
  // fixed part of the first-order spin densities: dP_s,oo = -C_os S^y_oo C_os^T
  // the kernel on the SCF grid or, with cphf_grid_level, on a coarser one: every XC response below, that of the checks as well
  std::unique_ptr<dft::XC> kernel;
  if (kernel_bytes > 0)
    kernel = std::make_unique<dft::XC>(mol, basis, ctx.opt.method, ho.cphf_grid_level, ctx.opt.threads, kernel_bytes / mb, 0, 0, false, ns == 2, ctx.opt.grid_pruning);
  // XC response from the orbital factors of the trials (docs/hessian-analytic.md, "XC response of the CPHF")
  dft::XC* const xc = kernel ? kernel.get() : model.xc();
  XcOcc occ_xc;
  // VV10 is refused above. A small molecule (up to about half a second) takes the full density changes: the check at the end costs
  // more than the factors and the screening save
  const bool xc_occ = ho.cphf_xc_occupied && xc && xc->analytic_kernel() && (double)(n3 * ns) * xc->grid_products() > 3e9;
  std::vector<std::vector<Matrix>> RX;  // [k][s]: XC part of the response to the whole first-order density, as summed up
  if (xc_occ) {
    occ_xc.xc = xc, occ_xc.D = unr ? std::vector<Matrix>{r.wfn.D[0], r.wfn.D[1]} : std::vector<Matrix>{r.wfn.D[0]};
    std::size_t no = 0;
    for (const Orbitals& o : orbs) occ_xc.Co.push_back(o.Co), no += o.no;
    // the trials' factors and products in the memory that a J/K batch takes (n x nocc instead of n x n matrices)
    occ_xc.batch = std::max<std::size_t>(1, cphf_batch * 10 * ns * n / (2 * std::max<std::size_t>(no, 1)));
    occ_xc.buffer_bytes = std::min(ctx.opt.memory_mb / 16, 1024.0) * mb;
    // root of (S^-1)_gg = sum_p C_gp^2
    occ_xc.scale.assign(n, 0.0);
    for (std::size_t g = 0; g < n; ++g) {
      for (std::size_t p = 0; p < n; ++p) occ_xc.scale[g] += orbs[0].C(g, p) * orbs[0].C(g, p);
      occ_xc.scale[g] = std::sqrt(occ_xc.scale[g]);
    }
  }
  TimerTable timers;  // of the response products
  std::optional<TimerScope> timed(std::in_place, timers);
  // eps of XC::response_occ for trials with largest MO element `size`: not looser than for the default tolerance, and limited, since
  // the operator must stay positive definite however small the trials become; a tighter level after a failed check, the last one
  // leaves nothing out
  int level = 0, restarts = 0;
  bool screened = false;  // since the last check
  const auto xc_eps = [&](double size) {
    if (level == 2 || !(size > 0)) return 0.0;
    return ho.cphf_xc_screening * std::min(1e-3, std::min(ho.cphf_tolerance, 1e-9) / size) * (level ? 1e-2 : 1.0);
  };
  double size = 0;
  for (std::size_t s = 0; s < ns; ++s)
    for (std::size_t k = 0; k < n3; ++k)
      for (std::size_t q = 0; q < orbs[s].no * orbs[s].no; ++q) size = std::max(size, 0.5 * std::abs(Smo[s][k].a[q]));
  std::vector<std::vector<Matrix>> R0;
  // U[s][k], RU[s][k] = R_s[dP(U)] (all MOs x occupied), res, dir: per spin and right-hand side
  std::vector<std::vector<Matrix>> U(ns), RU(ns), res(ns), dir(ns);
  std::vector<Matrix> z(ns), Ap(ns);
  std::size_t nvo = 0;
  for (std::size_t s = 0; s < ns; ++s) {
    const Orbitals& o = orbs[s];
    const std::size_t no = o.no, nv = o.nv;
    nvo += no * nv;
    z[s] = Matrix(nv, no), Ap[s] = Matrix(nv, no);
    for (std::size_t a = 0; a < nv; ++a)
      for (std::size_t i = 0; i < no; ++i)
        if (!(o.eps[no + a] - o.eps[i] > 0)) refuse("the orbital energies are not in aufbau order (occupied above virtual)");
  }
  std::vector<double> rz(n3);
  std::vector<std::size_t> active, solved(n3);  // right-hand sides not converged; all of this round
  int iterations = 0;
  const auto start = [&](double eps) {  // the response of the fixed part and U = 0
    R0 = mo_response(scf, r, orbs, n3, cphf_batch, k_occ, kernel.get(), xc_occ ? &occ_xc : nullptr, eps, RX, screened, [&](std::size_t k, Trial what) {
      std::vector<Matrix> x(ns);
      for (std::size_t s = 0; s < ns; ++s) {
        const std::size_t no = orbs[s].no;
        Matrix Soo(no, no);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t j = 0; j < no; ++j) Soo(i, j) = -Smo[s][k](i, j);
        x[s] = la::gemm(orbs[s].Co, false, Soo, false);
        if (what == Trial::Density) x[s] = la::gemm(x[s], false, orbs[s].Co, true);
        else
          for (double& v : x[s].a) v *= 0.5;  // Soo is symmetric: X = Co y^T + y Co^T with y = Co Soo / 2
      }
      return x;
    });
    for (std::size_t s = 0; s < ns; ++s) {
      const std::size_t no = orbs[s].no, nv = orbs[s].nv;
      U[s].assign(n3, Matrix(nv, no)), RU[s].assign(n3, Matrix(n, no)), res[s].assign(n3, Matrix(nv, no)), dir[s].assign(n3, Matrix(nv, no));
    }
    rz.assign(n3, 0.0), active.clear(), iterations = 0;
    for (std::size_t k = 0; k < n3; ++k) {
      double rmax = 0;
      for (std::size_t s = 0; s < ns; ++s) {
        const Orbitals& o = orbs[s];
        const std::size_t no = o.no, nv = o.nv;
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t i = 0; i < no; ++i) res[s][k](a, i) = -(Fmo[s][k](no + a, i) - o.eps[i] * Smo[s][k](no + a, i) + R0[k][s](no + a, i));
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t i = 0; i < no; ++i) dir[s][k](a, i) = res[s][k](a, i) / (o.eps[no + a] - o.eps[i]);
        rz[k] += la::dot(res[s][k], dir[s][k]);
        rmax = std::max(rmax, la::maxabs(res[s][k]));
      }
      if (rmax >= ho.cphf_tolerance) active.push_back(k);
    }
    for (std::size_t k = 0; k < n3; ++k) solved[k] = k;
  };
  const double fixed_size = size;
  start(xc_eps(fixed_size));
  // All right-hand sides in one subspace (hessian/cphf_block.hpp). Where that does not work, the conjugate gradients below solve
  // everything from the start.
  BlockCphfResult block;
  std::vector<std::vector<Matrix>> block_R(n3);  // [k][s]: R_s[dP(U)] of the block solver's solution
  std::vector<double> gap;                       // eps_a - eps_i, the spins one after the other
  for (const Orbitals& o : orbs)
    for (std::size_t a = 0; a < o.nv; ++a)
      for (std::size_t i = 0; i < o.no; ++i) gap.push_back(o.eps[o.no + a] - o.eps[i]);
  const auto fixed_factor = [&](std::size_t k, std::size_t s) {  // y of the fixed part Co y^T + y Co^T
    const std::size_t no = orbs[s].no;
    Matrix Soo(no, no);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j) Soo(i, j) = -0.5 * Smo[s][k](i, j);
    return la::gemm(orbs[s].Co, false, Soo, false);
  };
  if (ho.cphf_block && nvo > 0 && !active.empty()) {
    // Memory: the solver has the right-hand sides, residuals and solutions and a pair of vectors per direction. It may use what the
    // conjugate gradients below take in any case (5 matrices per right-hand side), and beyond that what memory_mb leaves, or half
    // of the quarter of memory_mb that is meant for the trials, whose batches then get the other half.
    double all = 0;
    for (const Orbitals& o : orbs) all += static_cast<double>(o.n * o.no);
    const double vo = 8.0 * static_cast<double>(nvo), rows = static_cast<double>(n3), eighth = ctx.opt.memory_mb * mb / 8,
                 per_trial = 8.0 * 10.0 * static_cast<double>(ns * nn), same = rows * (3 * vo + 2 * 8 * all);
    std::size_t batch = cphf_batch;
    double more = ctx.opt.memory_mb * mb - held - kernel_bytes - per_trial * static_cast<double>(std::min(batch, n3)) - 3 * rows * 8 * all - same;
    if (more < eighth) {
      more = eighth;
      if (ho.cphf_batch == 0) batch = std::max<std::size_t>(1, std::min(batch, static_cast<std::size_t>(eighth / per_trial)));
    }
    BlockCphfOptions bo;
    bo.tolerance = ho.cphf_tolerance, bo.max_iterations = ho.cphf_max_iterations, bo.verbosity = ho.verbosity;
    bo.max_vectors = static_cast<std::size_t>(std::max(0.0, same + more - rows * (3 * vo + 8 * all)) / (2 * vo));
    BlockCphfProblem bp;
    bp.n = nvo, bp.nrhs = n3, bp.gap = gap;
    bp.apply = [&](std::size_t count, double* u, int pass) {
      double largest = 0;
      for (std::size_t i = 0; i < count * nvo; ++i) largest = std::max(largest, std::abs(u[i]));
      level = std::min(pass, 2);
      std::vector<std::vector<Matrix>> Rx;
      bool left_out = false;  // the solver checks in any case
      const std::vector<std::vector<Matrix>> R = mo_response(scf, r, orbs, count, batch, k_occ, kernel.get(), xc_occ ? &occ_xc : nullptr, xc_eps(largest), Rx,
                                                             left_out, [&](std::size_t q, Trial what) {
        std::vector<Matrix> x(ns);
        for (std::size_t s = 0; s < ns; ++s) {
          const Matrix Us = from_flat(orbs, u + q * nvo, s);
          x[s] = what == Trial::Density ? vo_trial(orbs[s], Us, team(ctx.opt.threads)) : la::gemm(orbs[s].Cv, false, Us, false);
        }
        return x;
      });
      level = 0;
      for (std::size_t q = 0; q < count; ++q) to_flat(orbs, R[q], u + q * nvo);
    };
    const auto rhs = [&](std::size_t k, double* b) {
      for (std::size_t s = 0; s < ns; ++s)
        for (std::size_t p = orbs[s].no; p < n; ++p)
          for (std::size_t i = 0; i < orbs[s].no; ++i) *b++ = -(Fmo[s][k](p, i) - orbs[s].eps[i] * Smo[s][k](p, i) + R0[k][s](p, i));
    };
    bp.residual = [&](std::span<const std::size_t> columns, const double* x, double* res) {
      // with the occupied-orbital form the XC part is that of the whole first-order density with nothing left out, less what R0
      // has of it, so that the errors of R0 count as well
      std::vector<std::vector<Matrix>> Rx;
      bool left_out = false;
      std::vector<std::vector<Matrix>> R = mo_response(scf, r, orbs, columns.size(), batch, k_occ, kernel.get(), xc_occ ? &occ_xc : nullptr, 0.0, Rx, left_out,
                                                       [&](std::size_t q, Trial what) {
        std::vector<Matrix> y(ns);
        for (std::size_t s = 0; s < ns; ++s) {
          const Matrix Us = from_flat(orbs, x + q * nvo, s);
          y[s] = what == Trial::Density ? vo_trial(orbs[s], Us, team(ctx.opt.threads)) : la::gemm(orbs[s].Cv, false, Us, false);
          if (what == Trial::XCFactors) la::axpy(y[s], 1.0, fixed_factor(columns[q], s));
        }
        return y;
      });
      if (xc_occ)
        for (std::size_t q = 0; q < columns.size(); ++q)
          for (std::size_t s = 0; s < ns; ++s) la::axpy(R[q][s], -1.0, RX[columns[q]][s]);
      std::vector<double> b(nvo);
      for (std::size_t q = 0; q < columns.size(); ++q) {
        double* to = res + q * nvo;
        to_flat(orbs, R[q], to), rhs(columns[q], b.data());
        for (std::size_t i = 0; i < nvo; ++i) to[i] = b[i] - gap[i] * x[q * nvo + i] - to[i];
        block_R[columns[q]] = std::move(R[q]);
      }
    };
    if (bo.max_vectors < 3 * n3) {
      block.reason = "too little memory for the subspace";
    } else {
      std::vector<double> b(n3 * nvo);
      for (std::size_t k = 0; k < n3; ++k) rhs(k, &b[k * nvo]);
      for (std::size_t s = 0; s < ns; ++s) U[s] = {}, RU[s] = {}, res[s] = {}, dir[s] = {};
      try {
        block = solve_cphf_block(bp, std::move(b), bo);
      } catch (const std::bad_alloc&) {
        block.reason = "out of memory";
      }
      active.clear();
    }
    if (block.converged) {
      iterations = block.iterations, restarts = std::max(0, block.checks - 1), screened = false;
      for (std::size_t s = 0; s < ns; ++s) {
        U[s].assign(n3, Matrix()), RU[s].assign(n3, Matrix(n, orbs[s].no));
        for (std::size_t k = 0; k < n3; ++k) {
          U[s][k] = from_flat(orbs, &block.x[k * nvo], s);
          if (!block_R[k].empty()) RU[s][k] = std::move(block_R[k][s]);  // (empty: nothing to solve, U = 0)
        }
      }
    } else {
      block_R.clear(), trim_heap();  // before the conjugate gradients take their own
      if (ho.verbosity > 0)
        std::printf("hessian_analytic: block CPHF not used (%s); every right-hand side is solved with its own conjugate gradients\n",
                    block.reason.c_str()), std::fflush(stdout);
      if (active.empty()) start(xc_eps(fixed_size));
    }
    trim_heap();
  }
  // The CG broke down. Where something was left out so far, everything is solved again from the start with nothing left out, which is
  // what the route with the full density changes does (true); otherwise the failure is real (false).
  bool any_screened = false;
  const auto start_unscreened = [&](const char* what) {
    if (!any_screened && !screened) return false;
    any_screened = screened = false, level = 2, ++restarts;
    if (ho.verbosity > 0)
      std::printf("hessian_analytic: the CPHF with screened XC response %s; solved again from the start with no screening\n", what),
          std::fflush(stdout);
    start(0.0);
    return true;
  };
  do {
    while (!active.empty() && nvo > 0) {
      if (iterations == ho.cphf_max_iterations) {
        if (start_unscreened("did not converge")) continue;
        throw std::runtime_error("hessian_analytic: the coupled-perturbed equations did not converge in " +
                                 std::to_string(iterations) + " iterations (" + std::to_string(active.size()) +
                                 " right-hand sides left; an unstable or nearly unstable reference?)");
      }
      ++iterations;
      size = 0;
      for (std::size_t s = 0; s < ns; ++s)
        for (const std::size_t k : active) size = std::max(size, la::maxabs(dir[s][k]));
      std::vector<std::vector<Matrix>> Rx;
      const std::vector<std::vector<Matrix>> Rp = mo_response(scf, r, orbs, active.size(), cphf_batch, k_occ, kernel.get(), xc_occ ? &occ_xc : nullptr,
                                                              xc_eps(size), Rx, screened, [&](std::size_t q, Trial what) {
        std::vector<Matrix> x(ns);
        for (std::size_t s = 0; s < ns; ++s)
          x[s] = what == Trial::Density ? vo_trial(orbs[s], dir[s][active[q]], team(ctx.opt.threads)) : la::gemm(orbs[s].Cv, false, dir[s][active[q]], false);
        return x;
      });
      std::vector<std::size_t> still;
      double worst = 0;
      bool restarted = false;
      for (std::size_t q = 0; q < active.size(); ++q) {
        const std::size_t k = active[q];
        double pAp = 0;
        for (std::size_t s = 0; s < ns; ++s) {
          const Orbitals& o = orbs[s];
          const std::size_t no = o.no, nv = o.nv;
          for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t i = 0; i < no; ++i) Ap[s](a, i) = (o.eps[no + a] - o.eps[i]) * dir[s][k](a, i) + Rp[q][s](no + a, i);
          pAp += la::dot(dir[s][k], Ap[s]);
        }
        if (!(pAp > 0)) {
          if ((restarted = start_unscreened("is not positive definite"))) break;
          throw std::runtime_error("hessian_analytic: the orbital Hessian is not positive definite (an unstable reference); "
                                   "the coupled-perturbed equations cannot be solved");
        }
        const double alpha = rz[k] / pAp;
        double rmax = 0;
        for (std::size_t s = 0; s < ns; ++s) {
          la::axpy(U[s][k], alpha, dir[s][k]);
          la::axpy(RU[s][k], alpha, Rp[q][s]);
          if (xc_occ) la::axpy(RX[k][s], alpha, Rx[q][s]);
          la::axpy(res[s][k], -alpha, Ap[s]);
          rmax = std::max(rmax, la::maxabs(res[s][k]));
        }
        worst = std::max(worst, rmax);
        if (rmax < ho.cphf_tolerance) continue;
        double rz_new = 0;
        for (std::size_t s = 0; s < ns; ++s) {
          const Orbitals& o = orbs[s];
          const std::size_t no = o.no, nv = o.nv;
          for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t i = 0; i < no; ++i) z[s](a, i) = res[s][k](a, i) / (o.eps[no + a] - o.eps[i]);
          rz_new += la::dot(res[s][k], z[s]);
        }
        const double beta = rz_new / rz[k];
        rz[k] = rz_new;
        for (std::size_t s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < z[s].a.size(); ++i) dir[s][k].a[i] = z[s].a[i] + beta * dir[s][k].a[i];
        still.push_back(k);
      }
      if (restarted) continue;
      if (ho.verbosity > 0)
        std::printf("hessian_analytic: CPHF iteration %2d, %3zu right-hand sides, max residual %.2e\n", iterations, active.size(), worst),
            std::fflush(stdout);
      active = std::move(still);
    }
    // The recursive residual does not see what the screening left out. So the XC part of the whole response is formed once more
    // with nothing left out, in one pass for all; the difference to the sum so far corrects the residual and the response. Where the
    // residual then exceeds the tolerance the iterations go on from it, first with eps / 100, then with nothing left out
    // (which needs no further check).
    if (!screened || level == 2) break;
    screened = false, any_screened = true;
    std::vector<std::vector<Matrix>> full = xc_response_mo(occ_xc, orbs, solved.size(), 0.0, screened, [&](std::size_t q, Trial) {
      std::vector<Matrix> y(ns);
      for (std::size_t s = 0; s < ns; ++s) {
        const std::size_t no = orbs[s].no;
        Matrix Soo(no, no);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t j = 0; j < no; ++j) Soo(i, j) = -0.5 * Smo[s][solved[q]](i, j);
        y[s] = la::gemm(orbs[s].Co, false, Soo, false);
        la::axpy(y[s], 1.0, la::gemm(orbs[s].Cv, false, U[s][solved[q]], false));
      }
      return y;
    });
    double worst = 0;
    for (std::size_t q = 0; q < solved.size(); ++q) {
      const std::size_t k = solved[q];
      double rmax = 0;
      for (std::size_t s = 0; s < ns; ++s) {
        const Orbitals& o = orbs[s];
        la::axpy(full[q][s], -1.0, RX[k][s]);
        la::axpy(RU[s][k], 1.0, full[q][s]), la::axpy(RX[k][s], 1.0, full[q][s]);
        for (std::size_t a = 0; a < o.nv; ++a)
          for (std::size_t i = 0; i < o.no; ++i) res[s][k](a, i) -= full[q][s](o.no + a, i);
        rmax = std::max(rmax, la::maxabs(res[s][k]));
      }
      worst = std::max(worst, rmax);
      if (rmax < ho.cphf_tolerance) continue;
      rz[k] = 0;
      for (std::size_t s = 0; s < ns; ++s) {
        const Orbitals& o = orbs[s];
        for (std::size_t a = 0; a < o.nv; ++a)
          for (std::size_t i = 0; i < o.no; ++i) dir[s][k](a, i) = res[s][k](a, i) / (o.eps[o.no + a] - o.eps[i]);
        rz[k] += la::dot(res[s][k], dir[s][k]);
      }
      active.push_back(k);
    }
    ++level;
    if (!active.empty()) ++restarts;
    if (ho.verbosity > 0) {
      std::printf("hessian_analytic: CPHF residual with the full XC response %.2e", worst);
      if (active.empty()) std::printf(" (tolerance %.0e)\n", ho.cphf_tolerance);
      else
        std::printf(", above the tolerance %.0e: %zu right-hand sides go on with %s\n", ho.cphf_tolerance, active.size(),
                    level == 1 ? "a tighter screening" : "no screening");
      std::fflush(stdout);
    }
    solved = active;
  } while (!active.empty());
  model.release_response();
  timed.reset();
  lap("coupled-perturbed equations");
  if (ho.verbosity > 0)
    std::printf("hessian_analytic: of these the response's J/K %.2f s, XC %.2f s\n", timers.incl("response_jk"), timers.incl("response_xc")),
        std::fflush(stdout);

  // ---- (2) response part: occ sum_s [2 F^x_pi U^y_pi - 2 S^x_pi U^y_pi eps_i - S^x_ij eps^y_ij] ----
  // plus 2 occ sum_s U^x_ai g^y_ai with g^y = -(the residual of U^y): an error dU^y of U^y changes the terms above by 2 occ U^x . g^y
  // to first order, whatever solver it comes from, so that only the term of second order, g^x A^-1 g^y, is left.
  Matrix Hm(n3, n3);
  Hm.a = H;
  double residual = 0;  // the largest element of a right-hand side minus the orbital Hessian times its solution
  for (std::size_t s = 0; s < ns; ++s) {
    const Orbitals& o = orbs[s];
    const std::size_t no = o.no, nv = o.nv;
    Matrix Uf(n, no), E1(no, no), rest(nv, no);
    for (std::size_t y = 0; y < n3; ++y) {
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t i = 0; i < no; ++i) {
          Uf(j, i) = -0.5 * Smo[s][y](j, i);
          E1(i, j) = Fmo[s][y](i, j) + R0[y][s](i, j) + RU[s][y](i, j) - 0.5 * (o.eps[i] + o.eps[j]) * Smo[s][y](i, j);
        }
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t i = 0; i < no; ++i) {
          Uf(no + a, i) = U[s][y](a, i);
          rest(a, i) = Fmo[s][y](no + a, i) - o.eps[i] * Smo[s][y](no + a, i) + R0[y][s](no + a, i) + RU[s][y](no + a, i) +
                       (o.eps[no + a] - o.eps[i]) * U[s][y](a, i);
        }
      residual = std::max(residual, la::maxabs(rest));
#pragma omp parallel for schedule(static) num_threads(team(ctx.opt.threads))
      for (std::ptrdiff_t x = 0; x < static_cast<std::ptrdiff_t>(n3); ++x) {
        double v = 0;
        for (std::size_t p = 0; p < n; ++p)
          for (std::size_t i = 0; i < no; ++i) v += 2 * occ * (Fmo[s][x](p, i) - o.eps[i] * Smo[s][x](p, i)) * Uf(p, i);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t j = 0; j < no; ++j) v -= occ * Smo[s][x](i, j) * E1(i, j);
        Hm(x, y) += v + 2 * occ * la::dot(U[s][x], rest);
      }
    }
  }
  HessianResult out;
  for (std::size_t i = 0; i < n3; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      out.asymmetry = std::max(out.asymmetry, 0.5 * std::abs(Hm(i, j) - Hm(j, i)));
      Hm(i, j) = Hm(j, i) = 0.5 * (Hm(i, j) + Hm(j, i));
    }
  out.molecule = mol;
  out.energy = r.energy;
  out.gradient = scf.gradient(r, ho.grid_response);
  out.hessian = std::move(Hm);
  out.evaluations = 1;
  out.cphf_iterations = iterations, out.cphf_restarts = restarts;
  out.cphf_block = block.converged;
  out.cphf_residual = residual;
  out.scf = r;
  if (ho.verbosity > 0)
    std::printf("hessian_analytic: total %.2f s, %d CPHF iterations, asymmetry %.2e, CPHF residual %.2e\n", seconds_since(t_start), iterations,
                out.asymmetry, residual),
        std::fflush(stdout);
  return out;
}

HessianResult hessian_analytic(const Molecule& m, const std::string& basis, const Options& o, const HessianAnalyticOptions& ho) {
  Molecule m0 = m;
  m0.ncore.clear();  // set_ecp sets it again
  SCF scf(m0, load_basis(m0, basis), o);
  std::vector<bite::EcpCenter> ecp = load_ecp(m0, basis);
  if (!ecp.empty()) scf.set_ecp(std::move(ecp));
  const Result r = scf.run();
  return hessian_analytic(scf, r, ho);
}

}  // namespace dusk
