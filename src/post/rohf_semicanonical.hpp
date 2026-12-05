// Internal: an ROHF reference made ready for MP2 (dusk::mp2 and the fitted dusk::df_correlation).
//
// The definition is the semicanonical ROHF-MP2 ("RMP2", Knowles, Andrews, Amos, Handy, Pople, Chem. Phys. Lett. 186,
// 130 (1991); its second-order energy equals ROHF-MBPT(2), Lauderdale et al., Chem. Phys. Lett. 187, 21 (1991)), the
// one of pyscf (mp.MP2 on ROHF = pyscf.mp.romp2.ROMP2) and ORCA ("RO-MP2: semicanonical orbital energies"):
//   * per spin s the ROHF orbitals are rotated so that the spin Fock matrix F_s is diagonal within the occupied and
//     within the virtual orbitals of spin s (alpha occupied: doubly + singly occupied; beta virtual: singly occupied +
//     virtual); the diagonal is the orbital energy;
//   * the doubles are the UMP2 expression in these orbitals;
//   * F_s keeps occupied-virtual elements (ROHF makes only Roothaan's effective Fock matrix block-diagonal): the singles
//     add sum_s sum_ia (F^s_ia)^2 / (e_i - e_a) over the active occupied i;
//   * a frozen core is the lowest semicanonical orbitals of each spin.
// Only the converged orbitals and spin Fock matrices of the run are read; the ROHF solver (src/scf/rohf.hpp, marked
// experimental) is neither called nor changed.
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "core/linalg.hpp"
#include "dusk/scf.hpp"

namespace dusk {

/// `hf` (restricted_open) with its wavefunction replaced by the unrestricted one of the semicanonical orbitals above;
/// `e_singles` receives the singles energy over the occupied orbitals from `nfc` on. std::invalid_argument (prefixed
/// with `who`) for a bad frozen core count.
inline Result rohf_semicanonical(const Result& hf, int nfc, double& e_singles, const char* who) {
  const Wavefunction& w = hf.wfn;
  if (nfc < 0 || nfc > w.nbeta) throw std::invalid_argument(std::string(who) + ": bad number of frozen core orbitals");
  Result r = hf;
  Wavefunction& u = r.wfn;
  u.restricted_open = false;
  u.unrestricted = true;
  const int n = static_cast<int>(w.nmo);
  e_singles = 0;
  for (int s = 0; s < 2; ++s) {
    const int no = s == 0 ? w.nalpha : w.nbeta;
    Matrix C = w.C[0];  // the same orbitals in both spins
    const Matrix F = la::gemm(la::gemm(C, true, w.F[s], false), false, C, false);
    for (const auto [p0, np] : {std::pair{0, no}, std::pair{no, n - no}}) {  // occupied, then virtual block
      if (np == 0) continue;
      Matrix B(np, np);
      for (int p = 0; p < np; ++p)
        for (int q = 0; q < np; ++q) B(p, q) = F(p0 + p, p0 + q);
      std::vector<double> ev;
      const Matrix U = la::eigh(B, ev);
      Matrix Cb(C.rows, np);
      for (std::size_t m = 0; m < C.rows; ++m)
        for (int p = 0; p < np; ++p) Cb(m, p) = w.C[0](m, p0 + p);
      const Matrix CU = la::gemm(Cb, false, U, false);
      for (std::size_t m = 0; m < C.rows; ++m)
        for (int p = 0; p < np; ++p) C(m, p0 + p) = CU(m, p);
    }
    const Matrix Fs = la::gemm(la::gemm(C, true, w.F[s], false), false, C, false);
    u.eps[s].assign(n, 0.0);
    for (int p = 0; p < n; ++p) u.eps[s][p] = Fs(p, p);
    for (int i = nfc; i < no; ++i)
      for (int a = no; a < n; ++a) e_singles += Fs(i, a) * Fs(i, a) / (u.eps[s][i] - u.eps[s][a]);
    u.C[s] = std::move(C);
  }
  return r;
}

}  // namespace dusk
