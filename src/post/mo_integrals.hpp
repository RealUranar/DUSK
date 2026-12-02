// Internal: exact AO four-centre integrals from bite and their transformation to the MO basis.
// Shared by the post-HF methods (MP2 now, CCSD next).
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

/// (mu nu|la si) as bite::coulomb_4c gives it: nbf^4, row-major [mu][nu][la][si].
// shortcut: the whole nbf^4 tensor is held in memory, upgrade to batched or density-fitted integrals beyond about 100 basis functions
std::vector<double> ao_eri(const bite::Basis& basis);

/// (pq|rs) = sum C1[mu][p] C2[nu][q] C3[la][r] C4[si][s] (mu nu|la si), row-major [p][q][r][s].
// shortcut: four quarter transformations of the full tensor, O(N^5) time, upgrade with occupied/virtual blocks and batching when N^5 hurts
/// `ao` by value: move it in when it is not needed afterwards, that saves one nbf^4 copy at the memory peak.
std::vector<double> transform_eri(std::vector<double> ao, std::size_t nbf, const Matrix& C1, const Matrix& C2,
                                  const Matrix& C3, const Matrix& C4);

/// All-MO chemists' integrals (pq|rs) of a converged wavefunction, each spin pair a full nmo^4 block.
/// Spin 0 = alpha, 1 = beta; a restricted wavefunction uses its alpha orbitals for both and stores one block.
struct MOIntegrals {
  std::size_t n = 0;                       ///< nmo
  bool restricted = false;                 ///< only v[0] is stored, it serves every spin pair
  std::array<std::vector<double>, 3> v;    ///< (aa|aa), (bb|bb), (aa|bb): pq of the first spin, rs of the second

  /// (pq|rs) with pq of spin s1 and rs of spin s2.
  double operator()(int s1, int s2, std::size_t p, std::size_t q, std::size_t r, std::size_t s) const {
    if (restricted) return v[0][((p * n + q) * n + r) * n + s];
    if (s1 == s2) return v[s1][((p * n + q) * n + r) * n + s];
    if (s1 == 0) return v[2][((p * n + q) * n + r) * n + s];
    return v[2][((r * n + s) * n + p) * n + q];
  }
};

MOIntegrals mo_integrals(const bite::Basis& basis, const Wavefunction& wfn);

}  // namespace dusk
