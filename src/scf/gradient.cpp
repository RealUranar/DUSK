#include "scf/gradient.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include <bite/derivatives.hpp>

#include "core/linalg.hpp"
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
    if ((ri && ax != 0) || ri_sr)
      throw std::invalid_argument("SCF::gradient: density-fitted exchange (RI-K) gradients are not implemented");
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
    }
    if (!ri) {
      bite::coulomb_4c_gradient(basis, cj.size(), d.data(), d.data(), cj.data(), ax != 0 ? ck.data() : nullptr, nat, t.data(), e);
      add(1.0);
    }
    if (bx != 0 && !ri_sr) {  // short-range exchange of a range-separated hybrid: erfc(omega r)/r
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
