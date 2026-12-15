// dusk - CASCI and full CI on the orbitals of a converged restricted (RHF, ROHF, RKS) calculation: energies, <S^2>,
// spin-summed and spin-resolved one- and two-particle reduced density matrices per root, natural orbitals.
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::CIResult r = dusk::ci(scf, hf, {.frozen_core = 2, .active_orbitals = 6, .active_electrons = 6, .nroots = 3});
//   dusk::CIResult f = dusk::ci(scf, hf);                                   // full CI: every orbital active
//   dusk::CIOperator op(scf, hf, {.frozen_core = 2, .active_orbitals = 6, .active_electrons = 6});
//   std::vector<double> s = op.sigma(c, &dh);                              // (H + sum_tu dh_tu E_tu) c, e.g. inside a fit
//
// Orbitals: the columns of the reference's C (alpha set; ascending orbital energy for RHF): the first frozen_core are
// doubly occupied in every determinant, the next active_orbitals form the active space, the rest are empty.
// Hamiltonian: the active-space one with the core Fock matrix and the core energy (nuclear repulsion included), from
// the exact four-centre integrals of bite (mo_eri) and SCF::core_hamiltonian() (ECPs included). Determinants are
// products of alpha and beta strings (bit strings, ascending integer order) at fixed Ms = (na - nb) / 2, so the roots
// are the lowest states of every S >= |Ms|; <S^2> tells them apart. The sigma vector H c is built directly
// (Knowles-Handy / Olsen: E_pq c, a GEMM with the integrals, E_rs back), the roots by a block Davidson.
//
// RDM conventions (pyscf's make_rdm12s; NoSpherA2's CiRdm2 uses the same, see docs/user-guide.md "CASCI and full CI"):
//   dm1[s](t, u)            = <a+_ts a_us>                     spin s = 0 alpha, 1 beta; dm1_total = dm1[0] + dm1[1]
//   dm2[k]((t n + u), (v n + w)) = <a+_t a+_v a_w a_u>           k = 0 alpha-alpha, 1 alpha-beta (t, u alpha; v, w beta),
//                                                                2 beta-beta; dm2_total = aa + bb + ab + ba
// i.e. element ((t n + u) n + v) n + w of the n^2 x n^2 row-major array, chemists' order: E = e_core +
// sum_tu Fc_tu dm1_total_tu + 1/2 sum_tuvw (tu|vw) dm2_total_tuvw. sum_tv dm2_total(tt, vv) = N (N - 1).
// t, u, v, w are active orbitals 0 .. n-1 = reference orbitals frozen_core .. frozen_core + n - 1. Atomic units.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct CIOptions {
  int frozen_core = 0;        ///< doubly occupied orbitals (the first columns of C) outside the CI
  int active_orbitals = -1;   ///< -1: every orbital after the core (full CI when frozen_core = 0)
  int active_electrons = -1;  ///< -1: all electrons of the molecule minus 2 frozen_core
  int spin = -1;              ///< na - nb = 2 Ms of the CI; -1: that of the reference (nalpha - nbeta)
  int nroots = 1;             ///< lowest roots at this Ms
  /// 2S + 1 of the roots to keep (<S^2> within 1e-3 of S(S + 1)); 0: the lowest roots of every S >= |Ms|. With roots of
  /// other S below, the Davidson asks for twice as many (from the vectors found) until nroots are of this S
  int multiplicity = 0;
  double conv_residual = 1e-9;  ///< |H c - E c| of every root (energies converge to about its square)
  int max_iter = 300;         ///< Davidson iterations
};

struct CIRoot {
  double energy = 0;     ///< total energy, core and nuclear repulsion included
  double s_squared = 0;  ///< <S^2>
  std::array<Matrix, 2> dm1;  ///< active, n x n, alpha and beta
  Matrix dm1_total;           ///< dm1[0] + dm1[1]
  std::array<Matrix, 3> dm2;  ///< active, n^2 x n^2: alpha-alpha, alpha-beta, beta-beta (layout in the file comment)
  Matrix dm2_total;           ///< spin-summed
  /// AO spin densities (nbf x nbf, alpha and beta), core included: C_core C_core^T + C_act dm1[s] C_act^T
  std::array<Matrix, 2> D;
  /// Natural orbitals, nbf x nmo: core, the active ones in order of descending occupation, the empty ones, i.e. the
  /// reference's C with the active block rotated by U. The phase of each active natural orbital is that of the
  /// eigenvector routine: compare occupations, not signs.
  Matrix natural_orbitals;
  std::vector<double> occupations;  ///< nmo: 2 (core), the active eigenvalues of dm1_total (descending), 0
  Matrix U;                         ///< n x n, active natural orbital k = sum_t active_t U(t, k)
  /// the CI vector over the canonical active orbitals, normalised, element Ia nb + Ib for alpha string Ia and beta
  /// string Ib of CIResult::alpha_strings / beta_strings (nb of them); its overall sign is arbitrary
  std::vector<double> c;
};

struct CIResult {
  double e_ref = 0;           ///< Result::energy of the reference
  double e_core = 0;          ///< nuclear repulsion + core energy: the constant of the active-space Hamiltonian
  int frozen_core = 0, active_orbitals = 0, active_electrons = 0, nalpha = 0, nbeta = 0;  ///< active-space alpha, beta electrons
  std::size_t determinants = 0;  ///< alpha strings x beta strings
  int iterations = 0;            ///< Davidson iterations
  int davidson_space = 0;        ///< largest Davidson subspace (CI vectors), 2 nroots + 1 .. max(20, 4 nroots) by memory_mb
  Matrix Fc;                     ///< core Fock matrix in the active orbitals (the one-electron part of the CI)
  std::vector<double> eri;       ///< active (tu|vw), n^4, row-major
  /// the determinants' strings: bit t set = active orbital t occupied, ascending integer order (the CI vector's order).
  /// |Ia Ib> = (alpha creators of Ia, ascending t)(beta creators of Ib, ascending t)|0>
  std::vector<std::uint64_t> alpha_strings, beta_strings;
  std::vector<CIRoot> roots;     ///< ascending energy (with CIOptions::multiplicity: of that multiplicity)
};

/// `ref` must be a converged run() of `scf` with a restricted (Restricted or RestrictedOpen) reference; Hartree-Fock or
/// Kohn-Sham orbitals both work, the CI uses only C. Throws std::invalid_argument for an unrestricted reference, a
/// reference with perturbations of non-zero strength (their energy is not a one-electron operator the CI could
/// carry), an active space outside the orbitals, electrons that do not fit it, 2 frozen_core + active_electrons other
/// than the reference's electron count or a core reaching into its open shells, a spin of the wrong parity,
/// nroots < 1 or more roots than determinants, and more than 63 active orbitals; std::runtime_error when the CI
/// vectors (Davidson subspace, sigma buffers, string tables) do not fit Options::memory_mb or exceed 2^31 - 1
/// determinants, with the space size in the message, or the Davidson does not converge within max_iter.
/// A multiplicity of a spin it cannot have (2S < na - nb or of the other parity) is std::invalid_argument, fewer than
/// nroots states of it among all determinants std::runtime_error.
CIResult ci(SCF& scf, const Result& ref, const CIOptions& options = {});

/// The active-space Hamiltonian of ci() as an operator on CI vectors, for callers that build their own iterations (a fit
/// of the CI weights to data, a warm-started Davidson). Construction does what ci() does before its Davidson: the same
/// checks and exceptions, the integrals, the string tables and the sigma blocks (memory as for options.nroots roots).
/// Vectors have determinants() elements in the order of CIRoot::c. One-electron operators dh are n x n over the active
/// orbitals and enter as sum_tu dh_tu E_tu, E_tu = sum_s a+_ts a_us (spin-summed). The methods share work buffers:
/// one call at a time per object (not thread-safe); they parallelise inside.
class CIOperator {
 public:
  CIOperator(SCF& scf, const Result& ref, const CIOptions& options = {});
  ~CIOperator();
  CIOperator(CIOperator&&) noexcept;
  CIOperator& operator=(CIOperator&&) noexcept;

  int frozen_core() const;
  int active_orbitals() const;
  int active_electrons() const;
  int nalpha() const;  ///< active alpha electrons
  int nbeta() const;
  std::size_t determinants() const;
  double e_core() const;                              ///< as CIResult::e_core
  const Matrix& Fc() const;                           ///< as CIResult::Fc (or what set_Fc gave)
  const std::vector<double>& eri() const;             ///< as CIResult::eri
  const std::vector<std::uint64_t>& alpha_strings() const;  ///< as CIResult::alpha_strings
  const std::vector<std::uint64_t>& beta_strings() const;
  /// replaces the one-electron part (n x n, used symmetric or not as given) for every later call, e.g. a shifted model
  void set_Fc(const Matrix& Fc);

  /// (H + sum_tu dh_tu E_tu) c, H the active Hamiltonian without e_core (dh = nullptr: H c)
  std::vector<double> sigma(const std::vector<double>& c, const Matrix* dh = nullptr) const;
  /// sum_tu dh_tu E_tu c
  std::vector<double> one_electron(const Matrix& dh, const std::vector<double>& c) const;
  /// <c|H|c> / <c|c> + e_core
  double energy(const std::vector<double>& c) const;
  /// spin-summed transition 1-RDM <bra|E_tu|ket> (n x n, not symmetrised; <c|E_tu|c> = dm1_total of c)
  Matrix transition_dm1(const std::vector<double>& bra, const std::vector<double>& ket) const;
  /// <S^2> of c (normalised inside)
  double s_squared(const std::vector<double>& c) const;
  /// the root of c (normalised inside): energy(c), <S^2>, RDMs, AO densities, natural orbitals and c, as ci() fills them
  CIRoot state(const std::vector<double>& c) const;
  /// The lowest nroots roots (block Davidson, CIOptions::conv_residual, max_iter and multiplicity of the construction),
  /// the subspace started from `guess` (at most nroots vectors, e.g. the CI vectors of a nearby problem; need not be
  /// orthonormal) and the lowest diagonal determinants. Throws as ci() does for its Davidson and memory.
  std::vector<CIRoot> solve(int nroots, const std::vector<std::vector<double>>& guess = {});
  int iterations() const;      ///< Davidson iterations of the last solve
  int davidson_space() const;  ///< its largest subspace

 private:
  struct Impl;
  std::unique_ptr<Impl> p_;
};

/// The RDMs of `root` in rotated active orbitals phi'_k = sum_t phi_t U(t, k) (U orthogonal, n x n), e.g. root.U for
/// the natural orbitals (then dm1_total is diagonal). D, natural_orbitals, occupations and U are copied unchanged.
CIRoot rotate_rdms(const CIRoot& root, const Matrix& U);

}  // namespace dusk
