#include "post/mo_integrals.hpp"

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

MOIntegrals mo_integrals(const bite::Basis& basis, const Wavefunction& wfn) {
  const std::size_t nbf = basis.nbf();
  std::vector<double> ao = ao_eri(basis);
  const Matrix& Ca = wfn.C[0];
  const Matrix& Cb = wfn.unrestricted ? wfn.C[1] : wfn.C[0];
  MOIntegrals m;
  m.n = wfn.nmo;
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
