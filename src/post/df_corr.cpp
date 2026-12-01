// Density-fitted closed-shell MP2 / CCSD / (T) energies (issue #10, stage 4 anchor). See include/dusk/df_corr.hpp.
#include "dusk/df_corr.hpp"

#include <stdexcept>
#include <vector>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "dusk/cc.hpp"
#include "post/cc_internal.hpp"
#include "post/df_ints.hpp"

namespace dusk {

DFCorrelationResult df_correlation(SCF& scf, const Result& hf, const DFCorrelationOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (scf.options().method != "hf") throw std::invalid_argument("df_correlation: the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument("df_correlation: the reference must use exact integrals, not RI");
  if (w.unrestricted || w.restricted_open || w.nalpha != w.nbeta)
    throw std::invalid_argument("df_correlation: only restricted closed-shell references are supported");
  if (!hf.converged) throw std::invalid_argument("df_correlation: the SCF did not converge");
  if (opt.aux_basis == nullptr) throw std::invalid_argument("df_correlation: no auxiliary basis");
  if (opt.aux_basis->angular() != scf.basis().angular())
    throw std::invalid_argument("df_correlation: orbital and auxiliary basis differ in angular type");
  if (opt.triples && !opt.ccsd) throw std::invalid_argument("df_correlation: triples needs ccsd");
  const std::size_t nmo = w.nmo, nocc = static_cast<std::size_t>(w.nalpha), nbf = w.nbf;
  if (opt.frozen_core < 0 || static_cast<std::size_t>(opt.frozen_core) >= nocc)
    throw std::invalid_argument("df_correlation: bad number of frozen core orbitals");
  const std::size_t nfc = static_cast<std::size_t>(opt.frozen_core), no = nocc - nfc, nv = nmo - nocc;
  if (nv == 0) throw std::invalid_argument("df_correlation: no virtual orbitals");
  const bite::Basis& aux = *opt.aux_basis;
  const std::size_t naux = aux.nbf();
  const std::vector<double>& eps = w.eps[0];

  DFCorrelationResult res;
  res.e_hf = hf.energy;
  res.naux = static_cast<int>(naux);
  const Matrix Jm12 = df_metric_inv_sqrt(aux);
  Matrix Co(nbf, no), Cv(nbf, nv);
  for (std::size_t m = 0; m < nbf; ++m) {
    for (std::size_t i = 0; i < no; ++i) Co(m, i) = w.C[0](m, nfc + i);
    for (std::size_t a = 0; a < nv; ++a) Cv(m, a) = w.C[0](m, nocc + a);
  }
  {
    Timer tm("df_mp2");
    const std::vector<double> B = df_b_tensor(scf.basis(), aux, Co, Cv, Jm12);  // [i][a][P]
    Matrix Bi(nv, naux), Bj(nv, naux);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t j = 0; j < no; ++j) {
        std::copy(B.begin() + i * nv * naux, B.begin() + (i + 1) * nv * naux, Bi.a.begin());
        std::copy(B.begin() + j * nv * naux, B.begin() + (j + 1) * nv * naux, Bj.a.begin());
        const Matrix K = la::gemm(Bi, false, Bj, true);  // (ia|jb)
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t b = 0; b < nv; ++b) {
            const double d = eps[nfc + i] + eps[nfc + j] - eps[nocc + a] - eps[nocc + b];
            res.e_mp2_os += K(a, b) * K(a, b) / d;
            res.e_mp2_ss += K(a, b) * (K(a, b) - K(b, a)) / d;
          }
      }
    res.e_mp2 = res.e_mp2_os + res.e_mp2_ss;
  }
  if (!opt.ccsd) return res;

  const std::size_t n = no + nv;
  Matrix Ca(nbf, n);
  for (std::size_t m = 0; m < nbf; ++m)
    for (std::size_t p = 0; p < n; ++p) Ca(m, p) = w.C[0](m, nfc + p);
  // shortcut: all n^4 fitted (pq|rs) are built for the closed-shell solver, upgrade to a solver that contracts B directly
  const std::vector<double> g = df_four_index(df_b_tensor(scf.basis(), aux, Ca, Ca, Jm12), n, naux);
  Matrix foo(no, no), fvv(nv, nv);
  for (std::size_t i = 0; i < no; ++i) foo(i, i) = eps[nfc + i];
  for (std::size_t a = 0; a < nv; ++a) fvv(a, a) = eps[nocc + a];
  CCOptions co;
  co.conv_energy = opt.conv_energy, co.conv_residual = opt.conv_residual, co.max_iter = opt.max_iter, co.triples = opt.triples;
  const ccdetail::ClosedShellAmplitudes cs = ccdetail::ccsd_closed_shell_amplitudes(g, no, nv, foo, fvv, co);
  res.e_ccsd = cs.e;
  res.e_triples = cs.e_triples;
  res.iterations = cs.iterations;
  return res;
}

}  // namespace dusk
