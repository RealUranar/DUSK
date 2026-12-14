#include "scf/gradient.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>

#include <omp.h>

#include <bite/derivatives.hpp>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace dusk {
namespace {

// The fitter of a density-fitted builder, refused when its metric was inverted as a pseudo-inverse: the gradient
// formulas below differentiate M^-1 as -M^-1 dM M^-1, which does not hold for a projected inverse.
const bite::DensityFitter& fitter_of(const RIBuilder& ri) {
  if (ri.fit_info().ndropped != 0)
    throw std::invalid_argument("SCF::gradient: the auxiliary basis is linearly dependent (" + std::to_string(ri.fit_info().ndropped) +
                                " directions of the fitting metric were dropped); the gradient of that fit is not implemented");
  return ri.fitter();
}

// f * d/dR sum_s Tr(D_s K[D_s]) added to g, for the fitted exchange of `ri`,
//   Tr(D K[D]) = sum_ij sum_PQ (ij|P) M^-1_PQ (Q|ij),  D = W W^T, i and j columns of W,  M = (P|Q),
// integrals and metric with the operator of the builder (1/r, or erfc(omega r)/r for the short-range exchange).
// With c^ij = M^-1 (ij|.):  d Tr(D K[D]) = 2 sum_{mu nu P} Gamma_{mu nu P} d(mu nu|P) - sum_PQ G_PQ d(P|Q),
//   Gamma_{mu nu P} = sum_ij W_mu,i W_nu,j c^ij_P,   G_PQ = sum_ij c^ij_P c^ij_Q.
// (ij|P) M^-1/2 comes from the tensor the energy was built with (RIBuilder::fitted_pairs). Gamma is formed one shell pair
// at a time from Y[i][nu][P] = sum_j W_nu,j c^ij_P and contracted with the derivative blocks of bite's DerivEngine;
// the pairs are the significant ones of the energy. Memory: nocc nbf naux doubles for Y, 3 naux^2 for d(P|Q).
void ri_exchange_gradient(const bite::Basis& basis, RIBuilder& ri, const std::vector<Matrix>& D, double f, int threads, Matrix& g) {
  const bite::DensityFitter& fit = fitter_of(ri);
  // B not in core: fitted_pairs streams its batches (disk or recomputed); Y below is nocc nbf naux doubles either way
  const bite::Basis& aux = fit.aux();
  const std::size_t n = basis.nbf(), na = fit.naux(), nat = g.rows;
  const bite::ExecOptions ef = fit.options().exec;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  const int mkl_old = threads > 0 ? blas::set_num_threads_local(threads) : 0;

  // D_s = W_s W_s^T from the eigenvectors (the occupied space; a converged SCF density is positive semidefinite)
  std::vector<Matrix> W;
  std::size_t rtot = 0;
  for (const Matrix& Ds : D) {
    std::vector<double> lam;
    const Matrix V = la::eigh(Ds, lam);
    double lmax = 0;
    for (double l : lam) lmax = std::max(lmax, std::abs(l));
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < n; ++i) {
      if (lam[i] < -1e-8 * lmax) throw std::invalid_argument("SCF::gradient: the density matrix is not positive semidefinite");
      if (lam[i] > 1e-13 * lmax) keep.push_back(i);
    }
    Matrix Ws(n, keep.size());
    for (std::size_t c = 0; c < keep.size(); ++c)
      for (std::size_t m = 0; m < n; ++m) Ws(m, c) = V(m, keep[c]) * std::sqrt(lam[keep[c]]);
    rtot += keep.size();
    W.push_back(std::move(Ws));
  }
  if (rtot == 0) {
    if (threads > 0) blas::set_num_threads_local(mkl_old);
    return;
  }
  Matrix Wall(n, rtot), G(na, na);
  std::vector<double> Y(rtot * n * na), b, c;
  const std::span<const double> X = fit.inverse_root();  // X X^T = M^-1
  for (std::size_t s = 0, r0 = 0; s < W.size(); r0 += W[s].cols, ++s) {
    const std::size_t r = W[s].cols;
    if (r == 0) continue;
    for (std::size_t m = 0; m < n; ++m) std::copy_n(&W[s].a[m * r], r, &Wall(m, r0));
    ri.fitted_pairs(W[s], b);  // (ij|P) X, r^2 x naux
    c.resize(r * r * na);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)(r * r), (int)na, (int)na, 1.0, b.data(), (int)na, X.data(), (int)na,
                0.0, c.data(), (int)na);
    cblas_dsyrk(CblasRowMajor, CblasUpper, CblasTrans, (int)na, (int)(r * r), 1.0, c.data(), (int)na, 1.0, G.data(), (int)na);
    for (std::size_t i = 0; i < r; ++i)
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)n, (int)na, (int)r, 1.0, W[s].data(), (int)r,
                  c.data() + i * r * na, (int)na, 0.0, Y.data() + (r0 + i) * n * na, (int)na);
  }
  if (threads > 0) blas::set_num_threads_local(mkl_old);

  // three-index part
  const std::vector<bite::ShellPair> pairs = ri.pairs();
  // density-weighted screening: |every element of d(ab|P)| <= bnd(k, p), so a triple with |w| bnd sum|Gamma| < tau changes
  // every gradient element by less than tau (bite::coulomb_3c_deriv_bounds; 9.7e-12 on n-octane at tau = 1e-12)
  const double tau = ef.screening.enabled && std::isfinite(ef.screening.threshold) ? std::max(0.0, ef.screening.threshold) : 0.0;
  const bite::Coulomb3cDerivBounds bnd = tau > 0 ? bite::coulomb_3c_deriv_bounds(basis, pairs, aux, ef) : bite::Coulomb3cDerivBounds{};
  std::vector<std::vector<double>> gt(nt, std::vector<double>(3 * nat, 0.0));
  OmpExceptions ex;
#pragma omp parallel num_threads(nt)
  {
    const int old = blas::set_num_threads_local(1);
    std::vector<double>& gl = gt[omp_get_thread_num()];
    std::vector<double> gamma;
    std::optional<bite::DerivEngine> eng;
    ex.run([&] { eng.emplace(basis.angular()); });
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t ip = 0; ip < (std::ptrdiff_t)pairs.size(); ++ip) ex.run([&] {
      const bite::ShellView sa = basis.shell(pairs[ip].i), sb = basis.shell(pairs[ip].j);
      const std::size_t fa = sa.nfunc, fb = sb.nfunc;
      gamma.resize(fa * fb * na);
      // Gamma[mu][nu][P] = sum_i W(mu, i) Y[i][nu][P], mu in shell a, nu in shell b
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)fa, (int)(fb * na), (int)rtot, 1.0, Wall.data() + sa.offset * rtot,
                  (int)rtot, Y.data() + sb.offset * na, (int)(n * na), 0.0, gamma.data(), (int)(fb * na));
      const double w = 2.0 * f * (pairs[ip].i == pairs[ip].j ? 1.0 : 2.0);  // both triangles of (mu nu)
      for (std::size_t p = 0; p < aux.nshell(); ++p) {
        const bite::ShellView sp = aux.shell(p);
        const std::size_t fp = sp.nfunc;
        if (tau > 0) {
          double gs = 0;
          for (std::size_t mn = 0; mn < fa * fb; ++mn)
            for (std::size_t q = 0; q < fp; ++q) gs += std::abs(gamma[mn * na + sp.offset + q]);
          if (std::abs(w) * bnd(static_cast<std::size_t>(ip), p) * gs < tau) continue;
        }
        const std::span<const double> d = eng->coulomb(sa, sb, sp, ef.omega);  // [centre A, B, P][xyz][a][b][p]
        const int atom[3] = {sa.atom, sb.atom, sp.atom};
        for (int cen = 0; cen < 3; ++cen)
          for (int x = 0; x < 3; ++x) {
            const double* dx = d.data() + (std::size_t)(cen * 3 + x) * fa * fb * fp;
            double sum = 0;
            for (std::size_t mn = 0; mn < fa * fb; ++mn) {
              const double* gm = gamma.data() + mn * na + sp.offset;
              for (std::size_t q = 0; q < fp; ++q) sum += dx[mn * fp + q] * gm[q];
            }
            gl[3 * atom[cen] + x] += w * sum;
          }
      }
    });
    blas::set_num_threads_local(old);
  }
  ex.rethrow();
  for (int th = 0; th < nt; ++th)
    for (std::size_t i = 0; i < 3 * nat; ++i) g.a[i] += gt[th][i];

  // metric part: d(P|Q)/dR_A = dM[x][P][Q] for P on A plus dM[x][Q][P] for Q on A (bite: derivative w.r.t. the centre of
  // the first index); G is symmetric, so both give the same sum
  const std::vector<double> dM = bite::coulomb_2c_deriv(aux, ef);
  for (std::size_t p = 0; p < aux.nshell(); ++p) {
    const bite::ShellView sp = aux.shell(p);
    for (std::size_t P = sp.offset; P < sp.offset + sp.nfunc; ++P)
      for (int x = 0; x < 3; ++x) {
        const double* dx = dM.data() + ((std::size_t)x * na + P) * na;
        double sum = 0;
        for (std::size_t Q = 0; Q < na; ++Q) sum += (P <= Q ? G(P, Q) : G(Q, P)) * dx[Q];
        g(sp.atom, x) -= 2.0 * f * sum;
      }
  }
}

}  // namespace

Matrix scf_gradient(const Molecule& mol, const bite::Basis& basis, const Options& opt,
                    const std::vector<bite::EcpCenter>& ecp, FockModel& model, const Wavefunction& wf, bool grid_response) {
  const std::size_t n = basis.nbf(), na = mol.atoms.size(), nn = n * n;
  const int nat = (int)na, ns = wf.unrestricted ? 2 : 1;
  const double occ = wf.unrestricted ? 1.0 : 2.0;  // restricted: D[0] is the alpha density
  bite::ExecOptions e;
  e.nthreads = opt.threads;
  e.screening.threshold = opt.integral_threshold;

  const Matrix Dt = wf.total_density();
  // energy-weighted density W = sum_s D_s F_s D_s (= C_o eps_o C_o^T for canonical orbitals; this form holds for any
  // orbitals spanning the converged occupied space)
  Matrix W(n, n);
  for (int s = 0; s < ns; ++s) la::axpy(W, occ, la::gemm(la::gemm(wf.D[s], false, wf.F[s], false), false, wf.D[s], false));

  Matrix g(na, 3);
  std::vector<double> t(3 * na);
  // bite's pointer overloads are given a zeroed buffer each time, then added with a factor
  auto add = [&](double f) {
    for (std::size_t i = 0; i < 3 * na; ++i) g.a[i] += f * t[i];
    std::fill(t.begin(), t.end(), 0.0);
  };

  // nuclear repulsion between the effective charges
  for (std::size_t a = 0; a < na; ++a)
    for (std::size_t b = 0; b < a; ++b) {
      const auto &p = mol.atoms[a].position, &q = mol.atoms[b].position;
      const double r = std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]), f = -mol.z_eff(a) * mol.z_eff(b) / (r * r * r);
      for (int c = 0; c < 3; ++c) g(a, c) += f * (p[c] - q[c]), g(b, c) -= f * (p[c] - q[c]);
    }
  {
    Timer tm("gradient_one_electron");
    std::vector<bite::PointCharge> nuclei;
    for (std::size_t i = 0; i < na; ++i) nuclei.push_back({mol.z_eff(i), mol.atoms[i].position});
    bite::kinetic_gradient(basis, Dt.a.data(), nat, t.data(), e);
    add(1.0);
    bite::nuclear_gradient(basis, nuclei, Dt.a.data(), {}, nat, t.data(), e);  // charge k sits on atom k
    add(1.0);
    bite::overlap_gradient(basis, W.a.data(), nat, t.data(), e);
    add(-1.0);
    if (!ecp.empty()) {
      bite::ecp_gradient(basis, ecp, Dt.a.data(), nat, t.data(), e);
      add(1.0);
    }
  }
  {
    // E_J = 1/2 Tr(Dt J[Dt]); E_K = -ax/4 Tr(Dt K[Dt]) restricted, -ax/2 sum_s Tr(D_s K[D_s]) unrestricted; the same with
    // bx and erfc(omega r)/r for the short-range exchange of a range-separated hybrid. Each of the three parts is
    // differentiated as the builder of the run computed it: four-index integrals, or density fitting.
    Timer tm("gradient_two_electron");
    const double ax = model.exchange_full(), bx = model.exchange_short();
    RIBuilder* ri = dynamic_cast<RIBuilder*>(model.jk());
    RIBuilder* ri_sr = bx != 0 ? dynamic_cast<RIBuilder*>(model.jk_short()) : nullptr;
    const std::vector<Matrix> Ds(wf.D.begin(), wf.D.begin() + ns);
    std::vector<double> d(Dt.a), cj{0.5}, ck{-0.25 * ax}, cs{-0.25 * bx};
    if (wf.unrestricted) {
      d.resize(3 * nn);
      for (int s = 0; s < 2; ++s) std::copy(wf.D[s].a.begin(), wf.D[s].a.end(), d.begin() + (1 + s) * nn);
      cj = {0.5, 0.0, 0.0}, ck = {0.0, -0.5 * ax, -0.5 * ax}, cs = {-0.5 * bx, -0.5 * bx};
    }
    if (ri) {
      // E_J = 1/2 gamma^T M^-1 gamma, gamma_P = sum D_mn (mn|P), M = (P|Q); with c = M^-1 gamma:
      // dE_J = sum_P c_P sum_mn D_mn d(mn|P) - 1/2 sum_PQ c_P c_Q d(P|Q)
      const bite::DensityFitter& fit = fitter_of(*ri);
      std::vector<double> c(fit.naux());
      fit.fit(basis, 1, Dt.a.data(), c.data());
      const bite::ExecOptions ef = fit.options().exec;
      bite::coulomb_3c_gradient(basis, fit.aux(), Dt.a.data(), c.data(), nat, t.data(), ef);
      add(1.0);
      bite::coulomb_2c_gradient(fit.aux(), c.data(), c.data(), nat, t.data(), ef);
      add(-0.5);
      if (ax != 0 && ri->exchange_was_exact()) {  // K of the energy from four-index integrals (B too large): its gradient
        bite::coulomb_4c_gradient(basis, ck.size(), d.data(), d.data(), nullptr, ck.data(), nat, t.data(), e);
        add(1.0);
      } else if (ax != 0) {
        Timer tk("gradient_ri_k");
        ri_exchange_gradient(basis, *ri, Ds, -0.5 * ax * occ, opt.threads, g);
      }
    }
    if (!ri) {
      bite::coulomb_4c_gradient(basis, cj.size(), d.data(), d.data(), cj.data(), ax != 0 ? ck.data() : nullptr, nat, t.data(), e);
      add(1.0);
    }
    if (ri_sr && !ri_sr->exchange_was_exact()) {
      Timer tk("gradient_ri_k");
      ri_exchange_gradient(basis, *ri_sr, Ds, -0.5 * bx * occ, opt.threads, g);
    }
    if (bx != 0 && (!ri_sr || ri_sr->exchange_was_exact())) {  // short-range exchange of a range-separated hybrid: erfc(omega r)/r
      bite::ExecOptions es = e;
      es.omega = -model.exchange_omega();
      const double* ds = d.data() + (wf.unrestricted ? nn : 0);
      bite::coulomb_4c_gradient(basis, cs.size(), ds, ds, nullptr, cs.data(), nat, t.data(), es);
      add(1.0);
    }
  }
  if (dft::XC* xc = model.xc()) {
    Timer tm("gradient_xc");
    std::vector<Matrix> D(ns);
    for (int s = 0; s < ns; ++s) D[s] = wf.D[s];
    const std::vector<double> gx = xc->gradient(mol, D, grid_response);
    for (std::size_t i = 0; i < 3 * na; ++i) g.a[i] += gx[i];
  }
  return g;
}

}  // namespace dusk
