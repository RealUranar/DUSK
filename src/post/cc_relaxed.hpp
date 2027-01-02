// Internal: orbital response of the coupled-cluster Lagrangian (the relaxed CCSD and CCSD(T) densities).
// cc() hands over the derivatives of its Lagrangian with respect to the Fock matrix and to the integrals; everything
// else (orbital gradient, Z-vector equations, back-transformation) is in cc_relaxed.cpp.
#pragma once

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk::ccrelax {

struct Input {
  const Wavefunction* w = nullptr;
  const MOIntegrals* mo = nullptr;
  int nfc = 0;          ///< frozen core orbitals per spin
  std::size_t no = 0;   ///< active occupied spin orbitals
  /// The active spin orbitals in the order of cc(): the `no` occupied ones first, then the virtual ones.
  std::vector<int> spin, orb;
  /// dL/df_pq over the active spin orbitals, every element independent (not symmetrised), HF part not included.
  const Matrix* gam = nullptr;
  /// dL/d<pq||rs>, every element independent: pairs of a block name ("ovvv": o = active occupied, v = virtual, the
  /// tensor is [p][q][r][s] in that block) and the derivative. A block may occur more than once (the contributions
  /// add up); an empty tensor is a zero.
  std::vector<std::pair<const char*, const tn::Tensor*>> gamma2;
  /// L is only defined in canonical orbitals (the (T) energy): also the rotations among the active occupied and
  /// among the virtual orbitals respond. false: L is invariant to them (CCSD) and they are left out.
  bool canonical = false;
  /// Set (tests, the closed-shell comparison): receives W^s_tp = sum_qrs <tq||rs> Gs_pqrs per spin (nmo x nmo, MO
  /// indices; t every orbital, p active, other columns zero).
  std::array<Matrix, 2>* w_out = nullptr;
  /// Set (the spin-blocked UHF route, AE1): W^s_tp already built from derivatives that are not in gamma2 (nmo x nmo per
  /// spin, MO indices as w_out), added to the W of gamma2 (which may then hold only the (T) blocks, or nothing).
  const std::array<Matrix, 2>* w_add = nullptr;
};

/// Refusal rule of cc() for the relaxed density: it throws std::runtime_error before any integral when relaxed_bytes
/// exceeds this many times Options::memory_mb, and runs with a note (verbosity >= 1) between once and that. memory_mb
/// is a budget, not the machine: NoSpherA2 passes half of the available memory, so 2 refuses only jobs whose estimate
/// (within the process overhead of their peak, docs/CHANGES.md Y1) exceeds what the machine has, which the old route (peak 1.2-1.7 times
/// higher) could not run either.
inline constexpr double kRelaxedOverMemory = 2.0;

/// Largest chunk of relaxed_density and relaxed_slice_bytes in bytes (256 MB); a test lowers it to build small
/// molecules one q at a time (not thread-safe: set it only while no cc() runs).
inline double& relaxed_chunk_cap() {
  static double cap = 256.0 * 1048576.0;
  return cap;
}

/// Bytes relaxed_density holds at once for its chunks of the two-particle derivative and of <tq||rs> (nso active spin
/// orbitals, ng = nso + 2 frozen core): as many q indices (8 (nso + ng) nso^2 bytes each) as fit 256 MB, at least one.
double relaxed_slice_bytes(std::size_t nso, std::size_t ng);

/// Bytes cc() holds at the peak of an orbital-relaxed density, which runs the spin-orbital equations (o active
/// occupied and v virtual spin orbitals, nfc frozen core orbitals per spin, nmo orbitals per spin): the MO integrals
/// (nmo^4, three spin pairs when unrestricted), the antisymmetrised integral blocks and, from the reverse pass with the
/// integrals on, their derivatives (2 (v^4 + 3 o v^3 + 3 o^2 v^2 + 3 o^3 v + o^4)), the amplitudes, multipliers,
/// denominators and intermediates (kTapeOOVV o^2 v^2), with triples_density the (T) derivatives and the first thread's
/// buffers (4 o v^3 + 2 o^3 v + 4 o^2 v^2 + o^3), and relaxed_slice_bytes. Not counted: what the SCF object holds (stored AO integrals) and the AO tensor of the MO
/// transformation (mo_integrals takes that route only when it fits memory_mb).
double relaxed_bytes(std::size_t nmo, bool unrestricted, std::size_t o, std::size_t v, std::size_t nfc, bool triples_density);

/// o^2 v^2 tensors (in units of the three stored t2 blocks aaaa + bbbb + abab) the spin-blocked residual's tape holds at
/// the reverse pass with the integral leaves on: amplitudes, multipliers, denominators, DIIS, intermediates and their
/// derivatives (AE1; set from the measured peaks of allyl, NO2 and 1-methylallyl def2-SVP, docs/CHANGES.md).
inline constexpr double kUhfTapeOOVV = 60;

/// Bytes cc() holds at the peak of the orbital-relaxed density of an unrestricted reference on the spin-blocked route
/// (AE1; o[s] active occupied, v[s] virtual orbitals of spin s, nmo per spin), the larger of its two stages plus add_w's
/// chunk (relaxed_chunk_cap): the reverse pass with the integral leaves on (the stored spin blocks of <pq||rs>, their
/// derivatives and the permuted copies of the mixed blocks the residual reads: 3 x the stored elements, and
/// kUhfTapeOOVV), and W (the derivatives, the MO integrals of the three spin pairs made again after the tape is given
/// back, 3 nmo^4, and the permuted largest block). With triples_density also the (T) step
/// (ccdetail::uhf_triples_density_bytes), its integral derivatives (dE/d<ei||bc> by spin blocks, about 3/8 o v^3, and
/// o^2 v^2 + o^3 v spin-orbital, o and v summed over the spins) and the spin block cut from them for add_w.
double uhf_relaxed_bytes(std::size_t nmo, const std::size_t* o, const std::size_t* v, bool triples_density,
                         bool fock_blocks);

/// The Lagrangian derivatives the orbital response needs, spin-summed over the nmo spatial orbitals (frozen core
/// included): gamma_pq = sym(dL/df_pq) (active block; frozen core rows and columns zero), W_tp = dL/dU_tp through the
/// integrals (cc_relaxed.cpp l.10; t every orbital, p active, other columns zero). The closed-shell route
/// (ccdetail::closed_shell_relaxed_pieces) and the spin-orbital one (summed over the spins) give the same.
struct Pieces {
  Matrix gamma, W;
};

/// Test hook (not thread-safe: set it only while no cc() runs): when set, the spin-orbital relaxed route of cc() writes
/// its Pieces there (spin-summed).
inline Pieces*& pieces_sink() {
  static Pieces* p = nullptr;
  return p;
}

/// dL/d(pq|rs) of a closed-shell CCSD Lagrangian over the active spatial orbitals (no occupied, then nv virtual),
/// chemists' notation, every element independent.
struct ClosedShellGamma {
  std::size_t no = 0, nv = 0;
  /// blocks by o/v pattern ("ovvv": tensor [i][a][b][c] = dL/d(ia|bc)); a block may occur more than once
  std::vector<std::pair<const char*, const tn::Tensor*>> blocks;
  /// (ac|bd) is never held: dL/d(ac|bd) = sum_ij Y_ijab tau_ijcd ([i][j][a][b] both; empty Y: no such term)
  const tn::Tensor *Y = nullptr, *tau = nullptr;
};

/// Gives the heap's free pages back to the system between the stages of the closed-shell relaxed route (glibc keeps the
/// freed o^2 v^2 buffers of the iterations and of the reverse pass, below its mmap threshold; the next stage's buffers,
/// planned within memory_mb, would come on top). Elsewhere nothing.
void trim_heap();

/// Bytes closed_shell_w holds at once besides `ints`: its chunks of Gs and the integral rows they meet.
double closed_shell_w_chunk_bytes(std::size_t nmo, std::size_t nact);

/// W_tp = sum_qrs (tq|rs) Gs_pqrs (spatial, cc_relaxed.cpp l.10 with chemists' integrals: Gs_pqrs = G_pqrs + G_qprs +
/// G_rspq + G_rsqp) over the active orbitals p, q, r, s; t over the nmo rows of `ints` (rows q active, each row
/// [t][r][s]: (q t|r s)). Built a few q at a time (relaxed_chunk_cap), never the v^4 derivative. Result [t][p], nmo x
/// (no + nv).
Matrix closed_shell_w(const ClosedShellGamma& in, MOBlock& ints);

/// o^2 v^2 tensors the closed-shell relaxed route holds at its peak besides the o v^3 ones (closed_shell_relaxed_bytes):
/// the 37 the closed-shell solver always keeps (cc_rhf.cpp ccsd_base_budget), the residual's intermediates of the
/// reverse pass and the derivative blocks; set so that the measured peaks (benzene and alanine def2-SVP at memory_mb =
/// the estimate and half of it) stay within the estimate plus the ~0.35 GB process overhead (Z2: 56; review of Z2: 60,
/// alanine was 0.40 GB above the estimate with 56; docs/CHANGES.md).
inline constexpr double kClosedShellOOVV = 60;
/// o^2 v^2 tensors the relaxed CCSD(T) density adds to them (AA4): the (T) derivative with respect to (ia|jb), held
/// through the reverse pass, and the one with respect to t2, held through the Lambda iterations.
inline constexpr double kClosedShellTriplesOOVV = 2;

/// Bytes cc() needs at least for the orbital-relaxed density of a restricted reference on the closed-shell route (o
/// active occupied and v virtual spatial orbitals, nmo in all): what cannot go to disk. The CCSD blocks and working set
/// the closed-shell solver keeps in memory (cc_rhf.cpp ccsd_base_budget), and, for the one reverse pass with the integral
/// leaves on, (ia|bc) read whole with its spin-adapted copy, both derivatives and the summed block (5 o v^3), the
/// intermediates of one residual with their derivatives and the two factors of dL/d(ac|bd) (all in kClosedShellOOVV
/// o^2 v^2), the o^3 v and o^4 blocks with their derivatives, and closed_shell_w's chunk. (ac|bd), the (q t|r s) rows of W
/// and the AO integrals of the Z-vector's J/K builds go to disk or are made integral-direct when they do not fit, so
/// they are not counted. Checked against measured peaks (Z2, docs/CHANGES.md). triples_density (relaxed CCSD(T), AA4):
/// plus the (T) derivatives held through the Lambda iterations and the reverse pass (o v^3, kClosedShellTriplesOOVV
/// o^2 v^2, 2 o^3 v); the kept triples and the further threads' sums of the (T) pass only take what memory_mb leaves.
/// spill_never (Options::spill = Never, AB4): nothing goes to disk, so the CCSD part also keeps the unique (ac|bd) (v^4/8 and
/// a little more, ccdetail::ccsd_vvvv_bytes) and its packed (ia|bc) (ccdetail::ccsd_ovvv_bytes) through the pass.
double closed_shell_relaxed_bytes(std::size_t nmo, std::size_t o, std::size_t v, bool triples_density = false,
                                  bool spill_never = false);

/// The orbital response of closed-shell CCSD or CCSD(T) from its spin-summed pieces (closed_shell_relaxed_pieces): the
/// stationarity conditions above in spatial orbitals with spin-summed B, T and W (each twice the alpha one), the
/// frozen core-active occupied rotations fixed directly (B_ci = -W_ci / (e_c - e_i)), and the Z-vector
/// (e_a - e_i) T_ai + G[T]_ai = -(G[B]_ai + W_ai - W_ia) with G[X] = C^T (2 J - K)[C X C^T] C from AO J/K builds (an
/// exact builder for the SCF's options, as mp2.cpp: no stored MO integrals). nfc: frozen core orbitals. canonical: L
/// holds the canonical (T) formula (Input::canonical), so the active occupied-occupied and virtual-virtual rotations are
/// fixed directly too. Returns the AO spin densities (alpha = beta, HF part included), as relaxed_density. Throws
/// std::runtime_error if the Z-vector does not converge or (canonical) for degenerate orbitals L is not stationary for.
std::array<Matrix, 2> closed_shell_relaxed_density(SCF& scf, const Wavefunction& w, std::size_t nfc, const Pieces& pc,
                                                   bool canonical = false);

/// AO spin densities D with Tr(D V) = dL/dx for H + x V in the SCF (HF part included, symmetric).
/// Throws std::runtime_error (degenerate orbitals with `canonical` that are not harmless, Z-vector not converged).
std::array<Matrix, 2> relaxed_density(const Input& in);

}  // namespace dusk::ccrelax
