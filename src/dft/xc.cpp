#include "dft/xc.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <stdexcept>

#include <mkl.h>
#include <omp.h>
#include <xc.h>
#undef XC  // libxc's name-mangling macro would hide our class

#include <gtoint/grid.hpp>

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

struct XC::Impl {
  const gtoint::Basis& basis;
  Functional f;
  Grid grid;
  int threads;
  std::vector<std::vector<std::size_t>> shells, bfs;  // per block: shells that reach it, their basis functions
  std::vector<xc_func_type> fun[2];                   // unpolarised, polarised
  double nelec = 0;

  Impl(const Molecule& mol, const gtoint::Basis& b, const std::string& method, int level, int nt)
      : basis(b), f(parse_functional(method)), grid(make_grid(mol, level)), threads(nt) {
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

double XC::evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc) {
  const Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::evaluate: one or two spin densities");
  const bool pol = ns == 2;
  const std::size_t n = I.basis.nbf();
  const int fam = I.f.family, deriv = fam > 0 ? 1 : 0, ncomp = gtoint::ao_ncomp(deriv);
  const int nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  // shortcut: one dense nbf^2 accumulator per thread and spin, no density screening of blocks; upgrade (sparse
  // per-block scatter, skip blocks with max rho below a threshold) in the speed phase
  std::vector<std::vector<Matrix>> Vt(nt, std::vector<Matrix>(ns, Matrix(n, n)));
  std::vector<double> Et(nt, 0.0), Nt(nt, 0.0);
  const auto& funcs = I.fun[pol];
  const Grid& G = I.grid;

#pragma omp parallel num_threads(nt)
  {
    const int tid = omp_get_thread_num();
    const int saved = mkl_set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    std::vector<double> ao, Dl, X, rho, grad, tau, sigma, lapl, zk, vrho, vsigma, vlapl, vtau, z1, vr1, vs1, vl1, vt1, Z, M, T;
#pragma omp for schedule(static, 1)
    for (std::ptrdiff_t k = 0; k < (std::ptrdiff_t)G.nblocks(); ++k) {
      const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
      if (nb == 0) continue;
      const auto& bf = I.bfs[k];
      const double* w = &G.w[p0];
      ao.resize(ncomp * np * nb);
      gtoint::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], deriv, ao.data());
      auto phi = [&](int c) { return ao.data() + c * np * nb; };

      // spin densities rho[s][p], gradients grad[s][c][p], tau[s][p]
      rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
      Dl.resize(nb * nb), X.resize(np * nb);
      for (int s = 0; s < ns; ++s) {
        const double fac = pol ? 1.0 : 2.0;  // restricted: D is the alpha density, libxc wants the total
        for (std::size_t i = 0; i < nb; ++i)
          for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * D[s](bf[i], bf[j]);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (MKL_INT)np, (MKL_INT)nb, (MKL_INT)nb, 1.0, phi(0),
                    (MKL_INT)nb, Dl.data(), (MKL_INT)nb, 0.0, X.data(), (MKL_INT)nb);
        for (std::size_t p = 0; p < np; ++p) {
          const double *x = &X[p * nb], *f0 = phi(0) + p * nb;
          double r = 0, g[3] = {0, 0, 0};
          for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j];
          for (int c = 0; c < 3 * deriv; ++c)
            for (std::size_t j = 0; j < nb; ++j) g[c] += x[j] * phi(c + 1)[p * nb + j];
          rho[s * np + p] = r;
          for (int c = 0; c < 3 * deriv; ++c) grad[(s * 3 + c) * np + p] = 2 * g[c];
        }
        for (int c = 1; fam == 2 && c < 4; ++c) {
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (MKL_INT)np, (MKL_INT)nb, (MKL_INT)nb, 1.0, phi(c),
                      (MKL_INT)nb, Dl.data(), (MKL_INT)nb, 0.0, X.data(), (MKL_INT)nb);
          for (std::size_t p = 0; p < np; ++p) {
            double t = 0;
            for (std::size_t j = 0; j < nb; ++j) t += X[p * nb + j] * phi(c)[p * nb + j];
            tau[s * np + p] += 0.5 * t;
          }
        }
      }

      // libxc input layout: rho[p][s], sigma[p][aa ab bb], tau[p][s]
      std::vector<double> rin(ns * np), tin(ns * np);
      sigma.assign(nsig * np, 0.0);
      for (std::size_t p = 0; p < np; ++p) {
        for (int s = 0; s < ns; ++s) rin[p * ns + s] = rho[s * np + p], tin[p * ns + s] = tau[s * np + p];
        auto gdot = [&](int s, int t) {
          double v = 0;
          for (int c = 0; c < 3; ++c) v += grad[(s * 3 + c) * np + p] * grad[(t * 3 + c) * np + p];
          return v;
        };
        if (pol) sigma[3 * p] = gdot(0, 0), sigma[3 * p + 1] = gdot(0, 1), sigma[3 * p + 2] = gdot(1, 1);
        else sigma[p] = gdot(0, 0);
      }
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
      for (std::size_t p = 0; p < np; ++p) {
        const double rt = pol ? rho[p] + rho[np + p] : rho[p];
        Et[tid] += w[p] * zk[p] * rt;
        Nt[tid] += w[p] * rt;
      }

      // V_s = phi0^T Z + Z^T phi0 + sum_c phi_c^T (w vtau/2) phi_c,
      // Z = w (vrho/2 phi0 + g . grad phi), g = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other
      Z.resize(np * nb), M.resize(nb * nb), T.assign(nb * nb, 0.0);
      for (int s = 0; s < ns; ++s) {
        for (std::size_t p = 0; p < np; ++p) {
          double g[3] = {0, 0, 0};
          for (int c = 0; c < 3 * deriv; ++c) {
            if (pol) {
              const int o = 1 - s;
              g[c] = 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] + vsigma[3 * p + 1] * grad[(o * 3 + c) * np + p];
            } else
              g[c] = 2 * vsigma[p] * grad[c * np + p];
          }
          const double vr = 0.5 * vrho[p * ns + s];
          for (std::size_t j = 0; j < nb; ++j) {
            double z = vr * phi(0)[p * nb + j];
            for (int c = 0; c < 3 * deriv; ++c) z += g[c] * phi(c + 1)[p * nb + j];
            Z[p * nb + j] = w[p] * z;
          }
        }
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (MKL_INT)nb, (MKL_INT)nb, (MKL_INT)np, 1.0, phi(0),
                    (MKL_INT)nb, Z.data(), (MKL_INT)nb, 0.0, M.data(), (MKL_INT)nb);
        if (fam == 2) {
          for (int c = 1; c < 4; ++c) {
            for (std::size_t p = 0; p < np; ++p)
              for (std::size_t j = 0; j < nb; ++j) Z[p * nb + j] = 0.5 * w[p] * vtau[p * ns + s] * phi(c)[p * nb + j];
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (MKL_INT)nb, (MKL_INT)nb, (MKL_INT)np, 1.0, phi(c),
                        (MKL_INT)nb, Z.data(), (MKL_INT)nb, c == 1 ? 0.0 : 1.0, T.data(), (MKL_INT)nb);
          }
        }
        Matrix& V = Vt[tid][s];
        for (std::size_t i = 0; i < nb; ++i)
          for (std::size_t j = 0; j < nb; ++j)
            V(bf[i], bf[j]) += M[i * nb + j] + M[j * nb + i] + 0.5 * (T[i * nb + j] + T[j * nb + i]);
      }
    }
    mkl_set_num_threads_local(saved);
  }

  Vxc.assign(ns, Matrix(n, n));
  double E = 0, N = 0;
  for (int t = 0; t < nt; ++t) {  // fixed order: deterministic for a fixed thread count
    E += Et[t], N += Nt[t];
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < n * n; ++i) Vxc[s].a[i] += Vt[t][s].a[i];
  }
  impl_->nelec = N;
  return E;
}

}  // namespace molscf::dft
