#include "dft/xc.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cmath>
#include <map>
#include <optional>
#include <stdexcept>

#include <omp.h>
#include <xc.h>

#include "core/blas.hpp"
#undef XC  // libxc's name-mangling macro would hide our class

#include <bite/grid.hpp>

#include "core/omp_exceptions.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk::dft {
namespace {

// the definitions occ uses (occ/src/dft/dft_method.cpp), so that energies compare: lda/svwn is VWN3 like Gaussian's
// SVWN, b3lyp is libxc's (VWN_RPA), pbe0 = PBEh
const std::map<std::string, std::string> kAlias = {
    {"lda", "lda_x,lda_c_vwn_3"},          {"svwn", "lda_x,lda_c_vwn_3"},       {"svwn5", "lda_x,lda_c_vwn"},
    {"pbe", "gga_x_pbe,gga_c_pbe"},        {"blyp", "gga_x_b88,gga_c_lyp"},     {"b3lyp", "hyb_gga_xc_b3lyp"},
    {"b3lyp5", "hyb_gga_xc_b3lyp5"},       {"pbe0", "hyb_gga_xc_pbeh"},         {"pbeh", "hyb_gga_xc_pbeh"},
    {"tpss", "mgga_x_tpss,mgga_c_tpss"},   {"scan", "mgga_x_scan,mgga_c_scan"}, {"r2scan", "mgga_x_r2scan,mgga_c_r2scan"},
    {"wb97x", "hyb_gga_xc_wb97x"}};

// Per-block buffers of one accumulation chunk: the blocks' compact Vxc triangles are written in parallel, then added to
// the global matrix in block order. shortcut: 64 MB chosen, not tuned (a chunk ends in two barriers; sucrose: about
// 20 chunks per pass); measure if the scatter shows up for many threads.
constexpr double kChunkBytes = 64.0 * 1048576;

int family_of(int libxc_family) {
  switch (libxc_family) {
    case XC_FAMILY_LDA: case XC_FAMILY_HYB_LDA: return 0;
    case XC_FAMILY_GGA: case XC_FAMILY_HYB_GGA: return 1;
    case XC_FAMILY_MGGA: case XC_FAMILY_HYB_MGGA: return 2;
  }
  return -1;
}

// libxc skips (leaves at exactly zero) every point whose total density is below a functional's dens_threshold; a mixed
// functional applies each component's own. Below the smallest of them every output is zero.
double zero_below(const xc_func_type* p) {
  double t = p->dens_threshold;
  for (int i = 0; i < p->n_func_aux; ++i) t = std::min(t, zero_below(p->func_aux[i]));
  return t;
}

}  // namespace

Functional parse_functional(const std::string& method) {
  std::string m;
  for (char c : method)
    if (!std::isspace((unsigned char)c)) m += (char)std::tolower((unsigned char)c);
  if (auto it = kAlias.find(m); it != kAlias.end()) m = it->second;
  Functional f;
  for (std::size_t pos = 0; pos <= m.size();) {
    const std::size_t end = std::min(m.find(',', pos), m.size());
    const std::string name = m.substr(pos, end - pos);
    pos = end + 1;
    const int id = xc_functional_get_number(name.c_str());
    if (id <= 0) throw std::invalid_argument("unknown functional '" + name + "' in method '" + method + "'");
    xc_func_type p;
    if (xc_func_init(&p, id, XC_UNPOLARIZED) != 0) throw std::invalid_argument("libxc cannot initialise " + name);
    const int flags = p.info->flags, fam = family_of(p.info->family);
    double om, a, b;
    xc_hyb_cam_coef(&p, &om, &a, &b);
    xc_func_end(&p);
    if (flags & XC_FLAGS_NEEDS_LAPLACIAN) throw std::invalid_argument(name + " needs the density laplacian: not supported");
    if (flags & XC_FLAGS_VV10) throw std::invalid_argument(name + " needs VV10 non-local correlation: not supported");
    if (flags & (XC_FLAGS_HYB_CAMY | XC_FLAGS_HYB_LCY)) throw std::invalid_argument(name + ": Yukawa range separation not supported");
    if (fam < 0) throw std::invalid_argument(name + ": functional family not supported");
    // shortcut: double hybrids are not detected and run without their MP2 part; reject them once one is needed
    if (b != 0 && f.beta != 0 && om != f.omega) throw std::invalid_argument("two different range-separation parameters");
    if (b != 0) f.omega = om;
    f.ids.push_back(id);
    f.family = std::max(f.family, fam);
    f.alpha += a;
    f.beta += b;
  }
  return f;
}

static Grid timed_grid(const Molecule& mol, int level, int threads) {
  Timer tm("grid_build");
  return make_grid(mol, level, threads);
}

struct XC::Impl {
  const bite::Basis& basis;
  Functional f;
  Grid grid;
  int threads, deriv, ncomp;
  std::vector<std::vector<std::size_t>> shells, bfs;  // per block: shells that reach it, their basis functions (ascending)
  std::vector<xc_func_type> fun[2];                   // unpolarised, polarised
  double rho_zero[2] = {0, 0};                        // per polarisation: libxc returns zeros below this total density
  double nelec = 0;
  // AO values (and gradients) per block, density-independent: kept across calls when they fit the budget
  bool cache = false;
  std::size_t cache_bytes = 0;
  std::vector<std::vector<double>> ao;
  std::vector<std::size_t> chunk_end;  // accumulation chunks: blocks [chunk_end[i-1], chunk_end[i])
  std::vector<Matrix> kern_D;               // reference density of the kept response kernel
  std::vector<std::vector<double>> kern;    // per block, see response()

  Impl(const Molecule& mol, const bite::Basis& b, const std::string& method, int level, int nt, double cache_mb)
      : basis(b), f(parse_functional(method)), grid(timed_grid(mol, level, nt)), threads(nt) {
    deriv = f.family > 0 ? 1 : 0, ncomp = bite::ao_ncomp(deriv);
    for (int pol = 0; pol < 2; ++pol) {
      fun[pol].resize(f.ids.size());
      rho_zero[pol] = 1e300;
      for (std::size_t i = 0; i < f.ids.size(); ++i) {
        xc_func_init(&fun[pol][i], f.ids[i], pol ? XC_POLARIZED : XC_UNPOLARIZED);
        rho_zero[pol] = std::min(rho_zero[pol], zero_below(&fun[pol][i]));
      }
    }
    // tighter than the value threshold because gradients enter GGA and meta-GGA terms
    const std::vector<double> R = bite::ao_shell_radii(basis, 1e-12);
    const std::size_t nblk = grid.nblocks();
    shells.resize(nblk);
    bfs.resize(nblk);
    double bytes = 0, chunk = 0;
    for (std::size_t k = 0; k < nblk; ++k) {
      for (std::size_t i = 0; i < basis.nshell(); ++i) {
        const auto sh = basis.shell(i);
        const double* c = &grid.block_centre[3 * k];
        if (R[i] > 0 && std::hypot(sh.center[0] - c[0], sh.center[1] - c[1], sh.center[2] - c[2]) <= R[i] + grid.block_radius[k]) {
          shells[k].push_back(i);
          for (int j = 0; j < sh.nfunc; ++j) bfs[k].push_back(sh.offset + j);
        }
      }
      // the compact triangles are scattered as upper triangles: local order must be global order
      if (!std::is_sorted(bfs[k].begin(), bfs[k].end())) throw std::logic_error("XC: basis functions out of order");
      const double nb = (double)bfs[k].size();
      bytes += 8.0 * ncomp * nb * double(grid.block[k + 1] - grid.block[k]);
      chunk += 8.0 * 2 * nb * nb;  // two spins at most
      if (chunk > kChunkBytes) chunk_end.push_back(k), chunk = 8.0 * 2 * nb * nb;
    }
    chunk_end.push_back(nblk);
    cache_bytes = (std::size_t)bytes;
    cache = bytes <= cache_mb * 1048576.0;
    if (cache) ao.resize(nblk);
  }
  ~Impl() {
    for (auto& v : fun)
      for (auto& p : v) xc_func_end(&p);
  }

  // AO values of block k: from the cache, or evaluated into buf (and kept when the cache is on)
  const double* ao_block(std::size_t k, std::vector<double>& buf) {
    const std::size_t p0 = grid.block[k], np = grid.block[k + 1] - p0, nb = bfs[k].size();
    if (cache && !ao[k].empty()) return ao[k].data();
    std::vector<double>& out = cache ? ao[k] : buf;  // each block is written by one thread per pass
    out.resize(ncomp * np * nb);
    bite::ao_values(basis, shells[k], np, &grid.xyz[3 * p0], deriv, out.data());
    return out.data();
  }
};

XC::XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
       double cache_mb)
    : impl_(std::make_unique<Impl>(mol, basis, method, grid_level, threads, cache_mb)) {}
XC::~XC() = default;
const Functional& XC::functional() const { return impl_->f; }
const Grid& XC::grid() const { return impl_->grid; }
double XC::electrons() const { return impl_->nelec; }
std::size_t XC::ao_cache_bytes() const { return impl_->cache ? impl_->cache_bytes : 0; }

namespace {

// One grid block: AO values phi(c)[p * nb + j], c = 0 the value, 1..3 the gradient
struct Block {
  const double* ao;
  std::size_t np, nb;
  const std::vector<std::size_t>& bf;
  const double* w;
  int deriv;
  const double* phi(int c) const { return ao + c * np * nb; }
};

// rho[s][p], grad[s][c][p] and (with_tau) tau[s][p] of the matrices M[s] scaled by fac; returns max_p of the total rho
double densities(const Block& B, const std::vector<Matrix>& M, double fac, bool with_tau, std::vector<double>& Dl,
                 std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad, std::vector<double>& tau) {
  const std::size_t np = B.np, nb = B.nb, ns = M.size(), rows = with_tau ? 4 * np : np;
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  Dl.resize(nb * nb), X.resize(rows * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t i = 0; i < nb; ++i) {
      const double* src = M[s].a.data() + B.bf[i] * M[s].cols;
      for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
    }
    // X_c = phi_c Dl for the value (and, for tau, the three gradient components) in one product
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb,
                Dl.data(), (int)nb, 0.0, X.data(), (int)nb);
    for (std::size_t p = 0; p < np; ++p) {
      const double *x = &X[p * nb], *f0 = B.phi(0) + p * nb;
      double r = 0, g[3] = {0, 0, 0};
      for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j];
      for (int c = 0; c < 3 * B.deriv; ++c) {
        const double* fc = B.phi(c + 1) + p * nb;
        for (std::size_t j = 0; j < nb; ++j) g[c] += x[j] * fc[j];
      }
      rho[s * np + p] = r;
      for (int c = 0; c < 3 * B.deriv; ++c) grad[(s * 3 + c) * np + p] = 2 * g[c];
    }
    for (int c = 1; with_tau && c < 4; ++c)
      for (std::size_t p = 0; p < np; ++p) {
        const double *x = &X[(c * np + p) * nb], *fc = B.phi(c) + p * nb;
        double t = 0;
        for (std::size_t j = 0; j < nb; ++j) t += x[j] * fc[j];
        tau[s * np + p] += 0.5 * t;
      }
  }
  double m = 0;
  for (std::size_t p = 0; p < np; ++p) m = std::max(m, ns == 2 ? rho[p] + rho[np + p] : rho[p]);
  return m;
}

// Vb[s] (upper triangle, nb x nb) = phi0^T Z + Z^T phi0 (+ sum_c phi_c^T (w vt_s / 2) phi_c with tau),
// Z = w (vr_s/2 phi0 + g_s . grad phi); vr[p][s], g[s][c][p], vt[p][s] (null without tau). One dsyr2k over the
// stacked components: exactly symmetric, half the flops of the general product.
void potential(const Block& B, std::size_t ns, const double* vr, const double* g, const double* vt, double* Vb,
               std::vector<double>& Z) {
  const std::size_t np = B.np, nb = B.nb, rows = vt ? 4 * np : np;
  Z.resize(rows * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t p = 0; p < np; ++p) {
      const double v = 0.5 * vr[p * ns + s], w = B.w[p];
      double gc[3] = {0, 0, 0};
      for (int c = 0; c < 3 * B.deriv; ++c) gc[c] = g[(s * 3 + c) * np + p];
      const double* f0 = B.phi(0) + p * nb;
      double* z = &Z[p * nb];
      if (B.deriv) {
        const double *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb, *fz = B.phi(3) + p * nb;
        for (std::size_t j = 0; j < nb; ++j) z[j] = w * (v * f0[j] + gc[0] * fx[j] + gc[1] * fy[j] + gc[2] * fz[j]);
      } else
        for (std::size_t j = 0; j < nb; ++j) z[j] = w * v * f0[j];
    }
    for (int c = 1; vt && c < 4; ++c)
      for (std::size_t p = 0; p < np; ++p) {
        const double t = 0.25 * B.w[p] * vt[p * ns + s];  // syr2k doubles it
        const double* fc = B.phi(c) + p * nb;
        double* z = &Z[(c * np + p) * nb];
        for (std::size_t j = 0; j < nb; ++j) z[j] = t * fc[j];
      }
    cblas_dsyr2k(CblasRowMajor, CblasUpper, CblasTrans, (int)nb, (int)rows, 1.0, B.ao, (int)nb, Z.data(),
                 (int)nb, 0.0, Vb + s * nb * nb, (int)nb);
  }
}

// libxc input layout: rho[p][s], sigma[p][aa ab bb], tau[p][s]
void libxc_input(std::size_t np, std::size_t ns, const std::vector<double>& rho, const std::vector<double>& grad,
                 const std::vector<double>& tau, std::vector<double>& rin, std::vector<double>& sigma,
                 std::vector<double>& tin) {
  const bool pol = ns == 2;
  rin.resize(ns * np), tin.resize(ns * np);
  sigma.assign((pol ? 3 : 1) * np, 0.0);
  for (std::size_t p = 0; p < np; ++p) {
    for (std::size_t s = 0; s < ns; ++s) rin[p * ns + s] = rho[s * np + p], tin[p * ns + s] = tau[s * np + p];
    auto gdot = [&](int s, int t) {
      double v = 0;
      for (int c = 0; c < 3; ++c) v += grad[(s * 3 + c) * np + p] * grad[(t * 3 + c) * np + p];
      return v;
    };
    if (pol) sigma[3 * p] = gdot(0, 0), sigma[3 * p + 1] = gdot(0, 1), sigma[3 * p + 2] = gdot(1, 1);
    else sigma[p] = gdot(0, 0);
  }
}

using clk = std::chrono::steady_clock;
double secs(clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); }

// per-thread seconds in ao_values / density / libxc / Vxc assembly: one clock read per stage and block (blocks hold
// hundreds of points), summed after the region and reported as cpu entries
void report_cpu(const std::vector<std::array<double, 4>>& cpu) {
  if (TimerTable* tt = timing::current()) {
    double s[4] = {0, 0, 0, 0};
    for (const auto& c : cpu)
      for (int i = 0; i < 4; ++i) s[i] += c[i];
    tt->add_cpu("xc_cpu_ao_values", s[0]), tt->add_cpu("xc_cpu_density", s[1]), tt->add_cpu("xc_cpu_libxc", s[2]),
        tt->add_cpu("xc_cpu_vxc_assembly", s[3]);
  }
}

}  // namespace

// Runs body(tid, k, Vb) over the grid blocks; body writes the block's compact upper triangles Vb[s] (nb x nb each) and
// returns false when the block contributes nothing. The triangles are added to V in block order: every element sees
// the same summation order whatever the thread count, and V is exactly symmetric.
template <class Body>
static std::vector<Matrix> over_blocks(const XC& xc, const std::vector<std::vector<std::size_t>>& bfs,
                                       const std::vector<std::size_t>& chunk_end, std::size_t n, int ns, int threads,
                                       Body body) {
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  std::optional<Timer> talloc(std::in_place, "xc_alloc");
  std::vector<Matrix> V(ns, Matrix(n, n));
  std::size_t maxc = 0;
  for (std::size_t i = 0, c0 = 0; i < chunk_end.size(); c0 = chunk_end[i++]) maxc = std::max(maxc, chunk_end[i] - c0);
  std::vector<std::vector<double>> buf(maxc);
  std::vector<char> used(maxc);
  talloc.reset();
  std::optional<Timer> tblocks(std::in_place, "xc_blocks");  // the parallel region, from outside
  OmpExceptions ex;  // bad_alloc of a block buffer, or a throwing body, ends the build with the exception, not the process
#pragma omp parallel num_threads(nt)
  {
    const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
    const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    std::size_t c0 = 0;
    for (const std::size_t c1 : chunk_end) {
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = (std::ptrdiff_t)c0; k < (std::ptrdiff_t)c1; ++k) {
        std::vector<double>& b = buf[k - c0];
        used[k - c0] = 0;
        ex.run([&] {
          b.resize(ns * bfs[k].size() * bfs[k].size());
          used[k - c0] = body(tid, (std::size_t)k, b.data());
        });
      }
      // scatter: this thread owns the global rows r with r % nth == tid
      for (std::size_t k = c0; k < c1; ++k) {
        if (!used[k - c0]) continue;
        const std::vector<std::size_t>& bf = bfs[k];
        const std::size_t nb = bf.size();
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < nb; ++i) {
            if (bf[i] % nth != (std::size_t)tid) continue;
            double* row = &V[s](bf[i], 0);
            const double* src = &buf[k - c0][(s * nb + i) * nb];
            for (std::size_t j = i; j < nb; ++j) row[bf[j]] += src[j];
          }
      }
#pragma omp barrier
      c0 = c1;
    }
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  tblocks.reset();
  Timer treduce("xc_reduce");
  for (auto& M : V)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) M(i, j) = M(j, i);
  (void)xc;
  return V;
}

double XC::evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::evaluate: one or two spin densities");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = I.deriv, nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  const std::size_t nblk = I.grid.nblocks();
  std::vector<double> Eb(nblk, 0.0), Nb(nblk, 0.0);  // per block, summed in block order: thread-count independent
  std::vector<std::array<double, 4>> cpu(nt, std::array<double, 4>{});
  const auto& funcs = I.fun[pol];
  const double cut = I.rho_zero[pol];
  const Grid& G = I.grid;

  Vxc = over_blocks(*this, I.bfs, I.chunk_end, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, double* Vb) {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau, gv, z1,
        vr1, vs1, vl1, vt1, Z;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return false;
    const auto c0 = clk::now();
    const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], deriv};
    const auto c1 = clk::now();
    const double rmax = densities(B, D, pol ? 1.0 : 2.0, fam == 2, Dl, X, rho, grad, tau);  // restricted: the total
    for (std::size_t p = 0; p < np; ++p) Nb[k] += B.w[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
    if (rmax < cut) {  // libxc would return zeros at every point: no energy, no potential (exact)
      cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, clk::now());
      return false;
    }
    libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
    const auto c2 = clk::now();
    zk.assign(np, 0.0), vrho.assign(ns * np, 0.0), vsigma.assign(nsig * np, 0.0), vtau.assign(ns * np, 0.0);
    lapl.assign(ns * np, 0.0), vl1.resize(ns * np);
    z1.resize(np), vr1.resize(ns * np), vs1.resize(nsig * np), vt1.resize(ns * np);
    for (const auto& fn : funcs) {
      const int ff = family_of(fn.info->family);
      if (ff == 0) xc_lda_exc_vxc(&fn, np, rin.data(), z1.data(), vr1.data());
      if (ff == 1) xc_gga_exc_vxc(&fn, np, rin.data(), sigma.data(), z1.data(), vr1.data(), vs1.data());
      if (ff == 2)
        xc_mgga_exc_vxc(&fn, np, rin.data(), sigma.data(), lapl.data(), tin.data(), z1.data(), vr1.data(), vs1.data(),
                        vl1.data(), vt1.data());
      for (std::size_t i = 0; i < np; ++i) zk[i] += z1[i];
      for (std::size_t i = 0; i < ns * np; ++i) vrho[i] += vr1[i];
      for (std::size_t i = 0; ff > 0 && i < nsig * np; ++i) vsigma[i] += vs1[i];
      for (std::size_t i = 0; ff == 2 && i < ns * np; ++i) vtau[i] += vt1[i];
    }
    const auto c3 = clk::now();
    for (std::size_t p = 0; p < np; ++p) Eb[k] += B.w[p] * zk[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
    // g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other
    gv.assign(ns * 3 * np, 0.0);
    for (int s = 0; s < ns; ++s)
      for (std::size_t p = 0; p < np; ++p)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = pol ? 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] +
                                               vsigma[3 * p + 1] * grad[((1 - s) * 3 + c) * np + p]
                                         : 2 * vsigma[p] * grad[c * np + p];
    potential(B, ns, vrho.data(), gv.data(), fam == 2 ? vtau.data() : nullptr, Vb, Z);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, c4);
    return true;
  });
  report_cpu(cpu);
  double E = 0, N = 0;
  for (std::size_t k = 0; k < nblk; ++k) E += Eb[k], N += Nb[k];
  impl_->nelec = N;
  return E;
}

std::vector<double> XC::gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::gradient: one or two spin densities");
  const bool pol = ns == 2;
  // one derivative more than the energy: d/dR of chi (LDA), of grad chi (GGA, meta-GGA)
  const int fam = I.f.family, deriv = I.deriv, nc2 = bite::ao_ncomp(deriv + 1), nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  const Grid& G = I.grid;
  const std::size_t na = mol.atoms.size(), nblk = G.nblocks(), nbf = I.basis.nbf();
  if (grid_response && G.atom.size() != G.size()) throw std::logic_error("XC::gradient: the grid has no atom indices");
  std::vector<int> bf_atom(nbf, -1);
  for (std::size_t i = 0; i < I.basis.nshell(); ++i) {
    const auto sh = I.basis.shell(i);
    if (sh.atom < 0 || sh.atom >= (int)na)
      throw std::invalid_argument("XC::gradient: basis shell " + std::to_string(i) + " carries no valid atom index");
    for (int j = 0; j < sh.nfunc; ++j) bf_atom[sh.offset + j] = sh.atom;
  }
  const auto& funcs = I.fun[pol];
  const double cut = I.rho_zero[pol], fac = pol ? 1.0 : 2.0;
  // per block and atom, summed in block order: independent of the thread count
  std::vector<double> gb(nblk * 3 * na, 0.0), eg(grid_response ? G.size() : 0, 0.0);
  static constexpr int hess[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};  // bite's order of the second derivatives
  OmpExceptions ex;
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<double> ao, Dl, X, rho, grad, tau, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau, gv, z1, vr1, vs1, vl1, vt1, fj;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t kk = 0; kk < (std::ptrdiff_t)nblk; ++kk)
      ex.run([&] {
        const std::size_t k = (std::size_t)kk, p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
        if (nb == 0) return;
        ao.resize(nc2 * np * nb);
        bite::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], deriv + 1, ao.data());
        const Block B{ao.data(), np, nb, I.bfs[k], &G.w[p0], deriv};
        if (densities(B, D, fac, fam == 2, Dl, X, rho, grad, tau) < cut) return;  // libxc returns zeros (exact)
        libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
        zk.assign(np, 0.0), vrho.assign(ns * np, 0.0), vsigma.assign(nsig * np, 0.0), vtau.assign(ns * np, 0.0);
        lapl.assign(ns * np, 0.0), vl1.resize(ns * np);
        z1.resize(np), vr1.resize(ns * np), vs1.resize(nsig * np), vt1.resize(ns * np);
        for (const auto& fn : funcs) {
          const int ff = family_of(fn.info->family);
          if (ff == 0) xc_lda_exc_vxc(&fn, np, rin.data(), z1.data(), vr1.data());
          if (ff == 1) xc_gga_exc_vxc(&fn, np, rin.data(), sigma.data(), z1.data(), vr1.data(), vs1.data());
          if (ff == 2)
            xc_mgga_exc_vxc(&fn, np, rin.data(), sigma.data(), lapl.data(), tin.data(), z1.data(), vr1.data(), vs1.data(),
                            vl1.data(), vt1.data());
          for (std::size_t i = 0; i < np; ++i) zk[i] += z1[i];
          for (std::size_t i = 0; i < ns * np; ++i) vrho[i] += vr1[i];
          for (std::size_t i = 0; ff > 0 && i < nsig * np; ++i) vsigma[i] += vs1[i];
          for (std::size_t i = 0; ff == 2 && i < ns * np; ++i) vtau[i] += vt1[i];
        }
        for (std::size_t p = 0; grid_response && p < np; ++p) eg[p0 + p] = zk[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
        // g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other, as in evaluate
        gv.assign(ns * 3 * np, 0.0);
        for (int s = 0; s < ns; ++s)
          for (std::size_t p = 0; p < np; ++p)
            for (int c = 0; c < 3 * deriv; ++c)
              gv[(s * 3 + c) * np + p] = pol ? 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] +
                                                   vsigma[3 * p + 1] * grad[((1 - s) * 3 + c) * np + p]
                                             : 2 * vsigma[p] * grad[c * np + p];
        // dE/dA_x of function mu on A (the centre derivative of chi is minus its gradient), per spin with D_s (restricted:
        // the total density with the derivatives with respect to the total rho, sigma, tau):
        //   -2 sum_p w sum_nu D_mu,nu [ vrho d_x chi_mu chi_nu + g . grad(d_x chi_mu chi_nu) + vtau/2 grad d_x chi_mu . grad chi_nu ]
        // Y_c[p][mu] = sum_nu D_mu,nu d_c chi_nu(p) (c = 0: the value) is the row block c of X = phi D
        double* gk = &gb[k * 3 * na];
        const std::size_t rows = deriv ? 4 * np : np;
        fj.assign(3 * nb, 0.0), Dl.resize(nb * nb), X.resize(rows * nb);
        for (int s = 0; s < ns; ++s) {
          for (std::size_t i = 0; i < nb; ++i) {
            const double* src = D[s].a.data() + B.bf[i] * D[s].cols;
            for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
          }
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb, Dl.data(),
                      (int)nb, 0.0, X.data(), (int)nb);
          for (std::size_t p = 0; p < np; ++p) {
            const double w2 = -2 * B.w[p], vr = vrho[p * ns + s], vt = fam == 2 ? 0.5 * vtau[p * ns + s] : 0.0;
            const double g[3] = {gv[(s * 3 + 0) * np + p], gv[(s * 3 + 1) * np + p], gv[(s * 3 + 2) * np + p]};
            const double* y0 = &X[p * nb];
            double tot[3] = {0, 0, 0};
            for (int x = 0; x < 3; ++x) {
              const double* dx = B.phi(1 + x) + p * nb;
              double t = 0;
              if (!deriv) {
                for (std::size_t j = 0; j < nb; ++j) {
                  const double v = w2 * vr * dx[j] * y0[j];
                  fj[3 * j + x] += v, t += v;
                }
              } else {
                const double *y1 = &X[(np + p) * nb], *y2 = &X[(2 * np + p) * nb], *y3 = &X[(3 * np + p) * nb];
                const double *h1 = B.phi(hess[0][x]) + p * nb, *h2 = B.phi(hess[1][x]) + p * nb, *h3 = B.phi(hess[2][x]) + p * nb;
                for (std::size_t j = 0; j < nb; ++j) {
                  const double gh = g[0] * h1[j] + g[1] * h2[j] + g[2] * h3[j], gy = g[0] * y1[j] + g[1] * y2[j] + g[2] * y3[j];
                  const double v = w2 * (dx[j] * (vr * y0[j] + gy) + gh * y0[j] + vt * (h1[j] * y1[j] + h2[j] * y2[j] + h3[j] * y3[j]));
                  fj[3 * j + x] += v, t += v;
                }
              }
              tot[x] = t;
            }
            // the point moves with its atom: grad_r of the integrand is minus the sum of its centre derivatives
            if (grid_response)
              for (int x = 0; x < 3; ++x) gk[3 * G.atom[p0 + p] + x] -= tot[x];
          }
        }
        for (std::size_t j = 0; j < nb; ++j)
          for (int x = 0; x < 3; ++x) gk[3 * bf_atom[B.bf[j]] + x] += fj[3 * j + x];
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  std::vector<double> out(3 * na, 0.0);
  for (std::size_t k = 0; k < nblk; ++k)
    for (std::size_t i = 0; i < 3 * na; ++i) out[i] += gb[k * 3 * na + i];
  if (grid_response) becke_weight_gradient(mol, G, eg, I.threads, out.data());
  return out;
}

void XC::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dV) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if ((ns != 1 && ns != 2) || dD.size() != D.size()) throw std::invalid_argument("XC::response: one or two spin densities");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = I.deriv, nsig = pol ? 3 : 1;
  const auto& funcs = I.fun[pol];
  bool analytic = fam < 2;
  for (const auto& fn : funcs) analytic = analytic && (fn.info->flags & XC_FLAGS_HAVE_FXC);
  if (!analytic) {
    // Meta-GGA: the tau kernel would need six more libxc second-derivative arrays and their cross terms with the
    // tau of dD, and libxc's SCAN-family second derivatives are noisy at small densities. Vxc along dD by a central
    // difference is O(h^2) exact for any functional at two XC evaluations; the trust region absorbs what remains.
    double m = 0;
    for (const Matrix& d : dD) m = std::max(m, la::maxabs(d));
    if (m == 0) {
      dV.assign(ns, Matrix(D[0].rows, D[0].cols));
      return;
    }
    const double h = 1e-4 / m, nelec = impl_->nelec;
    std::vector<Matrix> Dp = D, Dm = D, Vp, Vm;
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < D[s].a.size(); ++i) Dp[s].a[i] += h * dD[s].a[i], Dm[s].a[i] -= h * dD[s].a[i];
    evaluate(Dp, Vp);
    evaluate(Dm, Vm);
    impl_->nelec = nelec;
    dV = std::move(Vp);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dV[s].a.size(); ++i) dV[s].a[i] = (dV[s].a[i] - Vm[s].a[i]) / (2 * h);
    return;
  }
  const std::size_t n2 = pol ? 3 : 1, nrs = pol ? 6 : 1, nss = pol ? 6 : 1;
  const Grid& G = I.grid;
  const double cut = I.rho_zero[pol];
  std::vector<std::array<double, 4>> cpu(I.threads > 0 ? I.threads : omp_get_max_threads(), std::array<double, 4>{});
  // the trust-region micro-iterations all ask at one reference density: its part of the kernel is kept until D changes
  bool same = I.kern_D.size() == D.size();
  for (int s = 0; same && s < ns; ++s) same = I.kern_D[s].a == D[s].a;
  if (!same) I.kern_D = D, I.kern.assign(G.nblocks(), {});
  dV = over_blocks(*this, I.bfs, I.chunk_end, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, double* Vb) {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, drho, dgrad, dtau, rin, sigma, tin, vr1, vs1, f1, f2,
        f3, vsigma, v2rr, v2rs, v2ss, dvr, gv, Z;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return false;
    const auto c0 = clk::now();
    const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], deriv};
    const auto c1 = clk::now();
    const double fac = pol ? 1.0 : 2.0;
    std::vector<double>& K = I.kern[k];  // grad, vsigma, v2rr, v2rs, v2ss of D; one element: the kernel is zero
    std::vector<double>* part[5] = {&grad, &vsigma, &v2rr, &v2rs, &v2ss};
    const std::size_t len[5] = {ns * 3 * np, nsig * np, n2 * np, nrs * np, nss * np};
    auto c2 = clk::now();
    if (K.empty()) {
      if (densities(B, D, fac, false, Dl, X, rho, grad, tau) < cut) {  // libxc returns zeros at every point (exact)
        K.assign(1, 0.0);
        cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, clk::now());
        return false;
      }
      libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
      c2 = clk::now();
      vsigma.assign(nsig * np, 0.0), v2rr.assign(n2 * np, 0.0), v2rs.assign(nrs * np, 0.0), v2ss.assign(nss * np, 0.0);
      vr1.resize(ns * np), vs1.resize(nsig * np), f1.resize(n2 * np), f2.resize(nrs * np), f3.resize(nss * np);
      for (const auto& fn : funcs) {
        const int ff = family_of(fn.info->family);
        if (ff == 0) xc_lda_fxc(&fn, np, rin.data(), f1.data());
        if (ff == 1)
          xc_gga_vxc_fxc(&fn, np, rin.data(), sigma.data(), vr1.data(), vs1.data(), f1.data(), f2.data(), f3.data());
        for (std::size_t i = 0; i < n2 * np; ++i) v2rr[i] += f1[i];
        for (std::size_t i = 0; ff == 1 && i < nsig * np; ++i) vsigma[i] += vs1[i];
        for (std::size_t i = 0; ff == 1 && i < nrs * np; ++i) v2rs[i] += f2[i];
        for (std::size_t i = 0; ff == 1 && i < nss * np; ++i) v2ss[i] += f3[i];
      }
      for (int q = 0; q < 5; ++q) K.insert(K.end(), part[q]->begin(), part[q]->end());
    } else {
      if (K.size() == 1) return false;
      for (std::size_t q = 0, at = 0; q < 5; at += len[q++]) part[q]->assign(K.begin() + at, K.begin() + at + len[q]);
    }
    const auto c3 = clk::now();
    densities(B, dD, fac, false, Dl, X, drho, dgrad, dtau);
    const auto c3d = clk::now();
    // first-order change of vrho_s and of g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other (evaluate's terms)
    dvr.assign(ns * np, 0.0), gv.assign(ns * 3 * np, 0.0);
    static constexpr int sym[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};  // libxc's packed v2sigma2
    for (std::size_t p = 0; p < np; ++p) {
      auto gr = [&](const std::vector<double>& v, int s, int c) { return deriv ? v[(s * 3 + c) * np + p] : 0.0; };
      auto gdot = [&](const std::vector<double>& a, int s, const std::vector<double>& b, int t) {
        double v = 0;
        for (int c = 0; c < 3; ++c) v += gr(a, s, c) * gr(b, t, c);
        return v;
      };
      if (!pol) {
        const double dr = drho[p], ds = 2 * gdot(grad, 0, dgrad, 0);
        dvr[p] = v2rr[p] * dr + v2rs[p] * ds;
        const double a = 2 * (v2rs[p] * dr + v2ss[p] * ds), b = 2 * vsigma[p];
        for (int c = 0; c < 3 * deriv; ++c) gv[c * np + p] = a * gr(grad, 0, c) + b * gr(dgrad, 0, c);
        continue;
      }
      const double dr[2] = {drho[p], drho[np + p]};
      const double ds[3] = {2 * gdot(grad, 0, dgrad, 0), gdot(dgrad, 0, grad, 1) + gdot(grad, 0, dgrad, 1),
                            2 * gdot(grad, 1, dgrad, 1)};
      double dvs[3];
      for (int s = 0; s < 2; ++s) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rr[3 * p + s + t] * dr[t];
        for (int q = 0; q < 3; ++q) v += v2rs[6 * p + 3 * s + q] * ds[q];
        dvr[p * 2 + s] = v;
      }
      for (int q = 0; q < 3; ++q) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rs[6 * p + 3 * t + q] * dr[t];
        for (int r = 0; r < 3; ++r) v += v2ss[6 * p + sym[q][r]] * ds[r];
        dvs[q] = v;
      }
      for (int s = 0; s < 2; ++s)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = 2 * dvs[2 * s] * gr(grad, s, c) + 2 * vsigma[3 * p + 2 * s] * gr(dgrad, s, c) +
                                     dvs[1] * gr(grad, 1 - s, c) + vsigma[3 * p + 1] * gr(dgrad, 1 - s, c);
    }
    potential(B, ns, dvr.data(), gv.data(), nullptr, Vb, Z);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2) + secs(c3, c3d), cpu[tid][2] += secs(c2, c3),
        cpu[tid][3] += secs(c3d, c4);
    return true;
  });
  report_cpu(cpu);
}

}  // namespace dusk::dft
