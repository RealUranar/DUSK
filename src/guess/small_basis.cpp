#include "guess/small_basis.hpp"

#include <cmath>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"

namespace dusk {

std::vector<Matrix> small_basis_density(const Molecule& mol, const bite::Basis& basis, const Matrix& S,
                                        const Matrix& X, const Options& opt,
                                        const std::vector<bite::EcpCenter>& ecp, const bite::Basis* given) {
  Options o = opt;
  o.guess = Guess::SAD;
  o.convergence = Convergence::sloppy();
  o.verbosity = 0;
  o.eri_file.clear();  // the file belongs to the large basis
  if (o.jk == JKMethod::RI) o.jk = JKMethod::Auto;  // the auxiliary basis belongs to the large basis
  if (o.reference == Reference::RestrictedOpen) o.reference = Reference::Unrestricted;  // experimental ROHF: a UHF guess
  const bite::Basis small = given ? *given : load_basis(mol, opt.guess_basis);
  // shortcut: the perturbation terms are defined on the large basis and left out here; project them if a guess
  // for a strongly perturbed system needs them
  SCF scf(mol, small, o);
  scf.set_ecp(ecp);
  const Result r = scf.run();

  bite::ExecOptions e;
  e.nthreads = opt.threads;
  Matrix Smix(basis.nbf(), small.nbf());
  Smix.a = bite::overlap(basis, small, e);
  const Matrix P = la::gemm(la::gemm(X, false, X, true), false, Smix, false);  // S^-1 S_mixed
  std::vector<Matrix> D;
  for (int s = 0; s < (r.wfn.unrestricted ? 2 : 1); ++s) {
    const int no = s ? r.wfn.nbeta : r.wfn.nalpha;
    Matrix Cs(small.nbf(), no);
    for (std::size_t i = 0; i < Cs.rows; ++i)
      for (int j = 0; j < no; ++j) Cs(i, j) = r.wfn.C[s](i, j);
    const Matrix C = la::gemm(P, false, Cs, false);
    // D = C (C^T S C)^-1 C^T: the projector onto the projected occupied space, i.e. C orthonormalised
    std::vector<double> w;
    const Matrix U = la::eigh(la::gemm(la::gemm(C, true, S, false), false, C, false), w);
    Matrix Uw = U;
    for (std::size_t i = 0; i < Uw.rows; ++i)
      for (std::size_t j = 0; j < Uw.cols; ++j) Uw(i, j) /= std::sqrt(w[j]);
    const Matrix Co = la::gemm(C, false, Uw, false);
    D.push_back(la::gemm(Co, false, Co, true));
  }
  return D;
}

}  // namespace dusk
