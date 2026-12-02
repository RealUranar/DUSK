#include "post/mo_integrals.hpp"

#include <cstdio>
#include <utility>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk {

std::vector<double> ao_eri(const bite::Basis& basis) {
  Timer tm("post_ao_eri");
  return bite::coulomb_4c(basis);
}

std::vector<double> transform_eri(std::vector<double> ao, std::size_t nbf, const Matrix& C1, const Matrix& C2,
                                  const Matrix& C3, const Matrix& C4) {
  Timer tm("post_transform");
  // each step contracts the first index and moves the new one to the back: [mu nu la si] -> ... -> [p q r s]
  Matrix X;
  X.rows = nbf, X.cols = nbf * nbf * nbf;
  X.a = std::move(ao);
  for (const Matrix* C : {&C1, &C2, &C3, &C4}) {
    Matrix Y = la::gemm(X, true, *C, false);  // (rest x nbf)(nbf x ncol)
    X = Matrix();
    X.rows = nbf;
    X.cols = Y.size() / nbf;
    X.a = std::move(Y.a);
  }
  return std::move(X.a);
}

namespace {

constexpr double kMB = 1048576.0;

// bite::mo_eri for one block, no AO tensor
std::vector<double> direct_block(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2,
                                 const Matrix& C3, const Matrix& C4) {
  Timer tm("post_mo_eri");
  std::vector<double> out(C1.cols * C2.cols * C3.cols * C4.cols);
  auto mo = [](const Matrix& C) { return bite::MOCoefficients{C.cols, C.a}; };
  bite::ExecOptions e;  // the screening of ao_eri (bite's default threshold), so both routes agree
  e.nthreads = opt.threads;
  bite::mo_eri(basis, mo(C1), mo(C2), mo(C3), mo(C4), out, e);
  return out;
}

}  // namespace

bool ao_route(std::size_t nbf, double ao_copies, double mo_bytes, const Options& opt) {
  const double n4 = static_cast<double>(nbf) * nbf * nbf * nbf * sizeof(double);
  if (mo_bytes > opt.memory_mb * kMB && opt.verbosity >= 1)
    std::printf("     post-HF: the MO integrals need %.0f MB, memory_mb is %g; run over the limit (out-of-core not yet)\n",
                mo_bytes / kMB, opt.memory_mb);
  return ao_copies * n4 + mo_bytes <= opt.memory_mb * kMB;
}

std::vector<double> mo_eri(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2,
                           const Matrix& C3, const Matrix& C4) {
  const double mo_bytes = static_cast<double>(C1.cols) * C2.cols * C3.cols * C4.cols * sizeof(double);
  if (ao_route(basis.nbf(), 2, mo_bytes, opt)) return transform_eri(ao_eri(basis), basis.nbf(), C1, C2, C3, C4);
  return direct_block(basis, opt, C1, C2, C3, C4);
}

MOIntegrals mo_integrals(const bite::Basis& basis, const Wavefunction& wfn, const Options& opt) {
  const std::size_t nbf = basis.nbf();
  const Matrix& Ca = wfn.C[0];
  const Matrix& Cb = wfn.unrestricted ? wfn.C[1] : wfn.C[0];
  MOIntegrals m;
  m.n = wfn.nmo;
  const double n4 = static_cast<double>(m.n) * m.n * m.n * m.n * sizeof(double);
  if (!ao_route(nbf, wfn.unrestricted ? 3 : 2, (wfn.unrestricted ? 3 : 1) * n4, opt)) {
    m.restricted = !wfn.unrestricted;
    m.v[0] = direct_block(basis, opt, Ca, Ca, Ca, Ca);
    if (wfn.unrestricted) {
      m.v[1] = direct_block(basis, opt, Cb, Cb, Cb, Cb);
      m.v[2] = direct_block(basis, opt, Ca, Ca, Cb, Cb);
    }
    return m;
  }
  std::vector<double> ao = ao_eri(basis);
  if (wfn.unrestricted) {
    m.v[0] = transform_eri(ao, nbf, Ca, Ca, Ca, Ca);
    m.v[1] = transform_eri(ao, nbf, Cb, Cb, Cb, Cb);
    m.v[2] = transform_eri(std::move(ao), nbf, Ca, Ca, Cb, Cb);
  } else {
    m.restricted = true;
    m.v[0] = transform_eri(std::move(ao), nbf, Ca, Ca, Ca, Ca);
  }
  return m;
}

}  // namespace dusk
