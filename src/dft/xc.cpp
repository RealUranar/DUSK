#include "dft/xc.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cmath>
#include <map>
#include <stdexcept>

#include <mkl.h>
#include <omp.h>
#include <xc.h>
#undef XC  // libxc's name-mangling macro would hide our class

#include <gtoint/grid.hpp>

#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace molscf::dft {
namespace {

// the definitions occ uses (occ/src/dft/dft_method.cpp), so that energies compare: lda/svwn is VWN3 like Gaussian's
// SVWN, b3lyp is libxc's (VWN_RPA), pbe0 = PBEh
const std::map<std::string, std::string> kAlias = {
    {"lda", "lda_x,lda_c_vwn_3"},          {"svwn", "lda_x,lda_c_vwn_3"},       {"svwn5", "lda_x,lda_c_vwn"},
    {"pbe", "gga_x_pbe,gga_c_pbe"},        {"blyp", "gga_x_b88,gga_c_lyp"},     {"b3lyp", "hyb_gga_xc_b3lyp"},
    {"b3lyp5", "hyb_gga_xc_b3lyp5"},       {"pbe0", "hyb_gga_xc_pbeh"},         {"pbeh", "hyb_gga_xc_pbeh"},
    {"tpss", "mgga_x_tpss,mgga_c_tpss"},   {"scan", "mgga_x_scan,mgga_c_scan"}, {"r2scan", "mgga_x_r2scan,mgga_c_r2scan"},
    {"wb97x", "hyb_gga_xc_wb97x"}};

int family_of(int libxc_family) {
  switch (libxc_family) {
    case XC_FAMILY_LDA: case XC_FAMILY_HYB_LDA: return 0;
    case XC_FAMILY_GGA: case XC_FAMILY_HYB_GGA: return 1;
    case XC_FAMILY_MGGA: case XC_FAMILY_HYB_MGGA: return 2;
  }
  return -1;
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

static Grid timed_grid(const Molecule& mol, int level) {
  Timer tm("grid_build");
  return make_grid(mol, level);
}

struct XC::Impl {
  const gtoint::Basis& basis;
  Functional f;
  Grid grid;
  int threads;
  std::vector<std::vector<std::size_t>> shells, bfs;  // per block: shells that reach it, their basis functions
  std::vector<xc_func_type> fun[2];                   // unpolarised, polarised
  double nelec = 0;

  Impl(const Molecule& mol, const gtoint::Basis& b, const std::string& method, int level, int nt)
      : basis(b), f(parse_functional(method)), grid(timed_grid(mol, level)), threads(nt) {
    for (int pol = 0; pol < 2; ++pol) {
      fun[pol].resize(f.ids.size());
      for (std::size_t i = 0; i < f.ids.size(); ++i) xc_func_init(&fun[pol][i], f.ids[i], pol ? XC_POLARIZED : XC_UNPOLARIZED);
    }
    // tighter than the value threshold because gradients enter GGA and meta-GGA terms
    const std::vector<double> R = gtoint::ao_shell_radii(basis, 1e-12);
    shells.resize(grid.nblocks());
    bfs.resize(grid.nblocks());
    for (std::size_t k = 0; k < grid.nblocks(); ++k)
      for (std::size_t i = 0; i < basis.nshell(); ++i) {
        const auto sh = basis.shell(i);
        const double* c = &grid.block_centre[3 * k];
        if (R[i] > 0 && std::hypot(sh.center[0] - c[0], sh.center[1] - c[1], sh.center[2] - c[2]) <= R[i] + grid.block_radius[k]) {
          shells[k].push_back(i);
          for (int j = 0; j < sh.nfunc; ++j) bfs[k].push_back(sh.offset + j);
        }
      }
  }
  ~Impl() {
    for (auto& v : fun)
      for (auto& p : v) xc_func_end(&p);
  }
};

XC::XC(const Molecule& mol, const gtoint::Basis& basis, const std::string& method, int grid_level, int threads)
    : impl_(std::make_unique<Impl>(mol, basis, method, grid_level, threads)) {}
XC::~XC() = default;
const Functional& XC::functional() const { return impl_->f; }
const Grid& XC::grid() const { return impl_->grid; }
double XC::electrons() const { return impl_->nelec; }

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

// rho[s][p], grad[s][c][p] and (with_tau) tau[s][p] of the matrices M[s] scaled by fac
void densities(const Block& B, const std::vector<Matrix>& M, double fac, bool with_tau, std::vector<double>& Dl,
               std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad, std::vector<double>& tau) {
  const std::size_t np = B.np, nb = B.nb, ns = M.size();
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  Dl.resize(nb * nb), X.resize(np * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t i = 0; i < nb; ++i)
      for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * M[s](B.bf[i], B.bf[j]);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (MKL_INT)np, (MKL_INT)nb, (MKL_INT)nb, 1.0, B.phi(0),
                (MKL_INT)nb, Dl.data(), (MKL_INT)nb, 0.0, X.data(), (MKL_INT)nb);
    for (std::size_t p = 0; p < np; ++p) {
      const double *x = &X[p * nb], *f0 = B.phi(0) + p * nb;
      double r = 0, g[3] = {0, 0, 0};
      for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j];
      for (int c = 0; c < 3 * B.deriv; ++c)
        for (std::size_t j = 0; j < nb; ++j) g[c] += x[j] * B.phi(c + 1)[p * nb + j];
      rho[s * np + p] = r;
      for (int c = 0; c < 3 * B.deriv; ++c) grad[(s * 3 + c) * np + p] = 2 * g[c];
    }
    for (int c = 1; with_tau && c < 4; ++c) {
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (MKL_INT)np, (MKL_INT)nb, (MKL_INT)nb, 1.0, B.phi(c),
                  (MKL_INT)nb, Dl.data(), (MKL_INT)nb, 0.0, X.data(), (MKL_INT)nb);
      for (std::size_t p = 0; p < np; ++p) {
        double t = 0;
        for (std::size_t j = 0; j < nb; ++j) t += X[p * nb + j] * B.phi(c)[p * nb + j];
        tau[s * np + p] += 0.5 * t;
      }
    }
  }
}

// V_s += phi0^T Z + Z^T phi0 + sum_c phi_c^T (w vt_s / 2) phi_c (symmetrised), Z = w (vr_s/2 phi0 + g_s . grad phi)
// vr[p][s], g[s][c][p], vt[p][s] (null without tau)
void potential(const Block& B, std::size_t ns, const double* vr, const double* g, const double* vt,
               std::vector<Matrix>& V, std::vector<double>& Z, std::vector<double>& M, std::vector<double>& T) {
  const std::size_t np = B.np, nb = B.nb;
  Z.resize(np * nb), M.resize(nb * nb), T.assign(nb * nb, 0.0);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t p = 0; p < np; ++p) {
      const double v = 0.5 * vr[p * ns + s];
      for (std::size_t j = 0; j < nb; ++j) {
        double z = v * B.phi(0)[p * nb + j];
        for (int c = 0; c < 3 * B.deriv; ++c) z += g[(s * 3 + c) * np + p] * B.phi(c + 1)[p * nb + j];
        Z[p * nb + j] = B.w[p] * z;
      }
    }
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (MKL_INT)nb, (MKL_INT)nb, (MKL_INT)np, 1.0, B.phi(0),
                (MKL_INT)nb, Z.data(), (MKL_INT)nb, 0.0, M.data(), (MKL_INT)nb);
    for (int c = 1; vt && c < 4; ++c) {
      for (std::size_t p = 0; p < np; ++p)
        for (std::size_t j = 0; j < nb; ++j) Z[p * nb + j] = 0.5 * B.w[p] * vt[p * ns + s] * B.phi(c)[p * nb + j];
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (MKL_INT)nb, (MKL_INT)nb, (MKL_INT)np, 1.0, B.phi(c),
                  (MKL_INT)nb, Z.data(), (MKL_INT)nb, c == 1 ? 0.0 : 1.0, T.data(), (MKL_INT)nb);
    }
    Matrix& Vs = V[s];
    for (std::size_t i = 0; i < nb; ++i)
      for (std::size_t j = 0; j < nb; ++j)
        Vs(B.bf[i], B.bf[j]) += M[i * nb + j] + M[j * nb + i] + 0.5 * (T[i * nb + j] + T[j * nb + i]);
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

}  // namespace

// Runs body(tid, block) over the grid blocks with per-thread accumulators V[tid][s]; returns their sum
template <class Body>
static std::vector<Matrix> over_blocks(const XC& xc, std::size_t n, int ns, int threads, Body body) {
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  // shortcut: one dense nbf^2 accumulator per thread and spin, no density screening of blocks; upgrade (sparse
  // per-block scatter, skip blocks with max rho below a threshold) in the speed phase
  std::optional<Timer> talloc(std::in_place, "xc_alloc");
  std::vector<std::vector<Matrix>> Vt(nt, std::vector<Matrix>(ns, Matrix(n, n)));
  talloc.reset();
  const Grid& G = xc.grid();
  std::optional<Timer> tblocks(std::in_place, "xc_blocks");  // the parallel region, from outside
#pragma omp parallel num_threads(nt)
  {
    const int tid = omp_get_thread_num();
    const int saved = mkl_set_num_threads_local(1);  // sequential BLAS inside our own parallel region
#pragma omp for schedule(static, 1)
    for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)G.nblocks(); ++k) body(tid, (std::size_t)k, Vt[tid]);
    mkl_set_num_threads_local(saved);
  }
  tblocks.reset();
  Timer treduce("xc_reduce");
  std::vector<Matrix> V(ns, Matrix(n, n));
  for (int t = 0; t < nt; ++t)  // fixed order: deterministic for a fixed thread count
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < n * n; ++i) V[s].a[i] += Vt[t][s].a[i];
  return V;
}

double XC::evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc) {
  const Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::evaluate: one or two spin densities");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = fam > 0 ? 1 : 0, ncomp = gtoint::ao_ncomp(deriv), nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  std::vector<double> Et(nt, 0.0), Nt(nt, 0.0);
  // per-thread CPU seconds in ao_values / density / libxc / Vxc assembly: one clock read per stage and block
  // (blocks hold hundreds of points), summed after the region and reported as cpu entries
  std::vector<std::array<double, 4>> cpu(nt, std::array<double, 4>{});
  using clk = std::chrono::steady_clock;
  auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  const auto& funcs = I.fun[pol];
  const Grid& G = I.grid;

  Vxc = over_blocks(*this, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, std::vector<Matrix>& V) {
    thread_local std::vector<double> ao, Dl, X, rho, grad, tau, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau, gv, z1, vr1,
        vs1, vl1, vt1, Z, M, T;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return;
    const auto c0 = clk::now();
    ao.resize(ncomp * np * nb);
    gtoint::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], deriv, ao.data());
    const auto c1 = clk::now();
    const Block B{ao.data(), np, nb, I.bfs[k], &G.w[p0], deriv};
    densities(B, D, pol ? 1.0 : 2.0, fam == 2, Dl, X, rho, grad, tau);  // restricted: libxc wants the total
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
    for (std::size_t p = 0; p < np; ++p) {
      const double rt = pol ? rho[p] + rho[np + p] : rho[p];
      Et[tid] += B.w[p] * zk[p] * rt;
      Nt[tid] += B.w[p] * rt;
    }
    // g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other
    gv.assign(ns * 3 * np, 0.0);
    for (int s = 0; s < ns; ++s)
      for (std::size_t p = 0; p < np; ++p)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = pol ? 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] +
                                               vsigma[3 * p + 1] * grad[((1 - s) * 3 + c) * np + p]
                                         : 2 * vsigma[p] * grad[c * np + p];
    potential(B, ns, vrho.data(), gv.data(), fam == 2 ? vtau.data() : nullptr, V, Z, M, T);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, c4);
  });
  if (TimerTable* tt = timing::current()) {
    double s[4] = {0, 0, 0, 0};
    for (const auto& c : cpu)
      for (int i = 0; i < 4; ++i) s[i] += c[i];
    tt->add_cpu("xc_cpu_ao_values", s[0]), tt->add_cpu("xc_cpu_density", s[1]), tt->add_cpu("xc_cpu_libxc", s[2]),
        tt->add_cpu("xc_cpu_vxc_assembly", s[3]);
  }

  double E = 0, N = 0;
  for (int t = 0; t < nt; ++t) E += Et[t], N += Nt[t];
  impl_->nelec = N;
  return E;
}

void XC::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dV) {
  const Impl& I = *impl_;
  const int ns = (int)D.size();
  if ((ns != 1 && ns != 2) || dD.size() != D.size()) throw std::invalid_argument("XC::response: one or two spin densities");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = fam > 0 ? 1 : 0, ncomp = gtoint::ao_ncomp(deriv), nsig = pol ? 3 : 1;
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
  std::vector<std::array<double, 4>> cpu(I.threads > 0 ? I.threads : omp_get_max_threads(), std::array<double, 4>{});  // as in evaluate
  using clk = std::chrono::steady_clock;
  auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  dV = over_blocks(*this, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, std::vector<Matrix>& V) {
    thread_local std::vector<double> ao, Dl, X, rho, grad, tau, drho, dgrad, dtau, rin, sigma, tin, vr1, vs1, f1, f2, f3,
        vsigma, v2rr, v2rs, v2ss, dvr, gv, Z, M, T;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return;
    const auto c0 = clk::now();
    ao.resize(ncomp * np * nb);
    gtoint::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], deriv, ao.data());
    const auto c1 = clk::now();
    const Block B{ao.data(), np, nb, I.bfs[k], &G.w[p0], deriv};
    const double fac = pol ? 1.0 : 2.0;
    densities(B, D, fac, false, Dl, X, rho, grad, tau);
    densities(B, dD, fac, false, Dl, X, drho, dgrad, dtau);
    libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
    const auto c2 = clk::now();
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
    const auto c3 = clk::now();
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
    potential(B, ns, dvr.data(), gv.data(), nullptr, V, Z, M, T);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, c4);
  });
  if (TimerTable* tt = timing::current()) {
    double s[4] = {0, 0, 0, 0};
    for (const auto& c : cpu)
      for (int i = 0; i < 4; ++i) s[i] += c[i];
    tt->add_cpu("xc_cpu_ao_values", s[0]), tt->add_cpu("xc_cpu_density", s[1]), tt->add_cpu("xc_cpu_libxc", s[2]),
        tt->add_cpu("xc_cpu_vxc_assembly", s[3]);
  }
}

}  // namespace molscf::dft
