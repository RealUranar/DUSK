// Internal: what the coupled-cluster code paths share (cc.cpp: spin orbitals; cc_rhf.cpp: closed shell;
// cc_uhf.cpp: spin blocks of an unrestricted reference).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/scratch.hpp"

#include "dusk/cc.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {

namespace ccrelax {
struct Pieces;  // cc_relaxed.hpp
}

/// CCSD, (T) and the unrelaxed CCSD density of a restricted (closed-shell) reference with spin-adapted equations.
/// Called by cc() after it has checked its arguments. With `pieces` (needs opt.density): also the Lagrangian
/// derivatives of the orbital-relaxed density (ccdetail::closed_shell_relaxed_pieces).
CCResult cc_closed_shell(SCF& scf, const Result& hf, const CCOptions& opt, ccrelax::Pieces* pieces = nullptr);

namespace ccdetail {
struct SpinBlockedAmplitudes;  // below
}

/// The same for an unrestricted reference with the spin-orbital equations evaluated per spin block (cc_uhf.cpp).
/// Called by cc() after it has checked its arguments. With `out` (needs opt.density): also the converged amplitudes and
/// Lambda multipliers, and with opt.triples_density the (T) derivatives including those with respect to the integrals
/// (the relaxed UHF density of cc(), which takes them from here).
CCResult cc_spin_blocked(SCF& scf, const Result& hf, const CCOptions& opt, ccdetail::SpinBlockedAmplitudes* out = nullptr);

namespace ccdetail {

/// The relaxed-density pieces (gamma, W; cc_relaxed.hpp) of closed-shell CCSD from the spin-adapted equations, without
/// the orbital response (the Z-vector: ccrelax::closed_shell_relaxed_density). With opt.triples_density those of
/// CCSD(T) (AA4), else opt.triples adds the (T) energy to `res` only. res (optional): the result with the unrelaxed
/// density.
ccrelax::Pieces closed_shell_relaxed_pieces(SCF& scf, const Result& hf, const CCOptions& opt, CCResult* res = nullptr);

struct ClosedShellAmplitudes {
  std::vector<double> t1;  ///< [i][a]
  std::vector<double> t2;  ///< [i][j][a][b] (alpha-beta amplitudes)
  double e = 0;            ///< CCSD correlation energy
  int iterations = 0;
  /// (T) with the first occupied index turned to sum_i central[i] |i> (see triples_central in cc_rhf.cpp); only when
  /// opt.triples and a `central` vector were given
  double e_triples_central = 0;
  double e_triples = 0;  ///< canonical (T) of these orbitals; only when opt.triples and no `central` vector
  /// Only with want_density: the spin-summed correlation part of the unrelaxed CCSD one-particle density over the
  /// no + nv orbitals (symmetric; the HF occupations are not included). With `central` it is the central-orbital share
  /// (see ccsd_closed_shell_amplitudes), without it the whole density.
  Matrix gamma;
  int iterations_lambda = 0;
};

/// The tape pool's budget of ccsd_closed_shell_amplitudes (tape.hpp: pool_budget), as cc() and mpn() set it from
/// Options::memory_mb: memory_bytes = memory_mb in bytes, held_bytes = what the caller keeps while the solver runs (its
/// integrals, amplitudes, densities; an estimate). The solver adds its own constants and denominators. memory_bytes 0:
/// no cap. verbosity >= 2: the pool's peak and cap when the call ends.
struct PoolBudget {
  double memory_bytes = 0;
  double held_bytes = 0;
  int verbosity = 0;
};

/// Closed-shell CCSD amplitudes in any orthonormal orbital set (used by the local correlation code, issue #10):
/// orbitals 0..no-1 active occupied, no..no+nv-1 virtual, g = all (pq|rs) over them (row-major (no+nv)^4), foo and fvv
/// the Fock blocks (need not be diagonal; their diagonals give the Jacobi denominators), f_ov = 0 (HF orbitals rotated
/// within the occupied and within the virtual space). Same equations and solver as cc_closed_shell. Uses
/// conv_energy, conv_residual and max_iter of `opt`; throws like cc(). With opt.triples also (T): with `central` (no
/// coefficients) the partitioned e_triples_central, without it the canonical e_triples; foo and fvv must then be
/// diagonal (canonical or semicanonical orbitals), std::invalid_argument otherwise.
/// want_density (opt.density is ignored here): also the Lambda equations and `gamma` = dL/df of the Lagrangian
/// L = E + lam . Omega with the first occupied index of lam (and of t1 in the f_ov term of E) projected on the central
/// orbital c = sum_i central[i] |i>: lam_i... -> c_i sum_k c_k lam_k.... L is linear in lam, so for the rows of an
/// orthogonal matrix these shares add up to the whole density.
/// `budget`: the tape pool's cap (see PoolBudget; the default: no cap).
ClosedShellAmplitudes ccsd_closed_shell_amplitudes(const std::vector<double>& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central = nullptr, bool want_density = false,
                                                   const PoolBudget& budget = {});
/// The same with g given up: freed once the constants are cut from it, before the amplitude iterations (the same
/// numbers; budget.held_bytes then need not count it).
ClosedShellAmplitudes ccsd_closed_shell_amplitudes(std::vector<double>&& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central = nullptr, bool want_density = false,
                                                   const PoolBudget& budget = {});
/// The same without all (pq|rs) in memory (V3, local CCSD of a cluster that does not fit memory_mb): the occupied and
/// virtual orbitals are the columns of Co and Cv over `basis`, and their integral blocks come by cc()'s per-block route
/// (cc_closed_shell): the blocks in memory from `source` (its AO tensor or bite::mo_eri), (ac|bd) and (ia|bc) on disk in
/// block_opt.scratch_dir when they do not fit block_opt.memory_mb (which should be what the caller leaves), the DIIS
/// history then on disk too. Same equations; the integrals agree with the dense route to rounding.
ClosedShellAmplitudes ccsd_closed_shell_amplitudes_blocks(const bite::Basis& basis, const Options& block_opt, const MOSource& source,
                                                          const Matrix& Co, const Matrix& Cv, const Matrix& foo, const Matrix& fvv,
                                                          const CCOptions& opt, const std::vector<double>* central = nullptr,
                                                          bool want_density = false, const PoolBudget& budget = {});

/// Bytes closed-shell CCSD holds for (ac|bd) in memory on the per-block route: every value once, v^4/8 doubles and a
/// little more.
double ccsd_vvvv_bytes(std::size_t nv);
/// The same for (ia|bc): packed in b <= c (o v^3 / 2 doubles) and the slices of one i its passes unpack (4 v^3).
double ccsd_ovvv_bytes(std::size_t no, std::size_t nv);
/// Bytes of memory_mb that closed-shell CCSD leaves for (ac|bd) after an estimate of everything else it holds: the
/// other integral blocks ((ia|bc) packed) and about 30 o^2 v^2 of amplitudes, intermediates, DIIS history and the tape.
/// (ac|bd) goes to disk when ccsd_vvvv_bytes is more (unless Options::spill is Never). May be negative.
double ccsd_vvvv_budget(std::size_t no, std::size_t nv, const Options& opt);
/// True when also (ia|bc) (ccsd_ovvv_bytes) does not fit what memory_mb leaves (and spill is not Never): it
/// then goes to disk and is read in slices of i in the residual, the Lambda pass and (T).
bool ccsd_ovvv_on_disk(std::size_t no, std::size_t nv, const Options& opt);
/// UHF CCSD (spin blocks): bytes of memory_mb left for (ac|bd) (ccsd_uhf_vvvv_bytes) after an estimate of the other blocks
/// and the working set; when the per-block route is taken and it needs more, <ab||cd> is streamed from disk (unless spill
/// is Never). May be negative.
double ccsd_uhf_vvvv_budget(const std::size_t* no, const std::size_t* nv, const Options& opt);
/// UHF: bytes of (ac|bd) in memory, every value once: (nv_a^4 + nv_b^4) / 8 + nv_a^2 nv_b^2 / 4 doubles and a little more.
double ccsd_uhf_vvvv_bytes(const std::size_t* nv);
/// UHF: true when also the blocks with one occupied index (ovvv, vovv, vvvo, about 1.5 O V^3 in spin orbitals) do not fit
/// what memory_mb leaves (and spill is not Never): they are streamed too, and (T) reads its vovv from them after CCSD. From
/// (ia|bc) packed in memory where that fits (ccsd_uhf_ovvv_bytes), else from disk.
bool ccsd_uhf_ovvv_on_disk(const std::size_t* no, const std::size_t* nv, const Options& opt);
/// UHF: bytes of (ia|bc) of the four spin pairs packed in b <= c, about O V^3 / 8 doubles in spin orbitals.
double ccsd_uhf_ovvv_bytes(const std::size_t* no, const std::size_t* nv);

struct SpinOrbitalAmplitudes {
  std::vector<double> t1;  ///< [i][a]
  std::vector<double> t2;  ///< [i][j][a][b], antisymmetric
  double e = 0;            ///< CCSD correlation energy
  int iterations = 0;
  double e_triples_central = 0;  ///< only with opt.triples and `central`: (T) with the first occupied index turned to it
  double e_triples = 0;          ///< only with opt.triples and no `central`: the (T) of these orbitals
  /// Only with want_density: the correlation part of the unrelaxed CCSD one-particle density gamma_pq = dL/df_pq over
  /// the no + nv spin orbitals (symmetric; the HF occupations are not included), and the Lambda iterations
  Matrix gamma;
  int iterations_lambda = 0;
};

/// Spin-orbital CCSD (the equations of cc() for an unrestricted reference) in any orthonormal spin-orbital set (issue
/// #10, open-shell local correlation): spin orbitals 0..no-1 active occupied, no..no+nv-1 virtual, G = <pq||rs> over
/// them (row-major (no+nv)^4), foo and fvv the Fock blocks, f_ov = 0. With opt.triples also (T): with `central` the
/// partitioned (T) of the spin orbital sum_i central[i] |i>, without it the whole (T); diagonal Fock blocks needed
/// (std::invalid_argument otherwise). want_density (opt.density is ignored here): also the Lambda equations and `gamma`
/// (the unrelaxed CCSD density of these spin orbitals, as cc() forms it; (T) does not enter it).
SpinOrbitalAmplitudes ccsd_spin_orbital_amplitudes(const std::vector<double>& G, std::size_t no, std::size_t nv, const Matrix& foo,
                                                   const Matrix& fvv, const CCOptions& opt, const std::vector<double>* central,
                                                   bool want_density = false);
/// Active spin orbitals (occupied alpha, occupied beta, virtual alpha, virtual beta; the lowest `nfc` of each spin
/// left out) and the blocks of <pq||rs> over them, named by their o/v pattern. Checks the reference (`who` names
/// the caller in the messages); the SCF convergence is the caller's check. In cc.cpp.
struct SpinOrbital {
  int spin, mo;
};
struct SOIntegrals {
  std::vector<SpinOrbital> so;
  std::size_t no = 0, nv = 0;
  tn::Tensor oovv, ooov, ovvv, vovv, vvvv, ovvo, oovo, ovov, vvvo, ovoo, oooo;
};
/// With `keep_mo`: the all-MO integrals the blocks were built from are moved there (the relaxed density needs them).
SOIntegrals so_integrals(SCF& scf, const Wavefunction& w, int nfc, const char* who, MOIntegrals* keep_mo = nullptr);

/// Derivatives of the closed-shell (T) energy (cc_rhf.cpp, formulae above triple_tY), spin-summed: with respect to t1
/// [i][a] and t2 [i][j][a][b] (every element independent, as the tape takes them), to f_ia (the disconnected triples;
/// f_ia itself is zero) and to the Fock blocks foo (o x o) and fvv (v x v): every element of the orbital-invariant (T)
/// with fock_blocks, else only the diagonals (the denominators of the canonical formula; the rest zero).
struct ClosedShellTriplesGrad {
  bool fock_blocks = true;
  // as TriplesGrad::keep_bytes: t~ and Y of every i <= j <= k (16 v^3 bytes each) kept for the oo block when they fit
  // with the function's own buffers, else recomputed (`kept` says which ran); it also caps the threads of the first
  // loop (each further one holds a copy of the derivatives). Infinite: no limit
  double keep_bytes = HUGE_VAL;
  bool verbose = false, kept = false;
  int threads_used = 0;  ///< set: threads of the first loop (and of a fused oo pass); below the threads asked when keep_bytes is short
  tn::Tensor t1, t2, fov, foo, fvv;
  /// relaxed density (AA4): with `ints` set by the caller also the derivatives with respect to the three integral
  /// tensors, in their layouts (ovvv [i][a][b][c] = dE/d(ia|bc), ovoo [i][a][j][k], ovov [i][a][j][b]). They are the
  /// derivatives of the function the code evaluates, which equals E when (ia|jb) = (jb|ia): only their part with the
  /// symmetry of the integrals is meaningful (all that the orbital response uses). Each further thread of the first
  /// loop holds its own copy (counted against keep_bytes).
  bool ints = false;
  tn::Tensor ovvv, ovoo, ovov;
};
/// (T) energy of canonical closed-shell orbitals (the value of cc_rhf.cpp's triples(), rounding aside) and its
/// derivatives into `grad`; ovvv [i][a][b][c] = (ia|bc), ovoo [i][a][j][k] = (ia|jk), ovov [i][a][j][b] = (ia|jb),
/// eo and ev the diagonal Fock elements. threads <= 0: OpenMP's default.
double triples_closed_shell_grad(const tn::Tensor& t1, const tn::Tensor& t2, const tn::Tensor& ovvv, const tn::Tensor& ovoo,
                                 const tn::Tensor& ovov, const std::vector<double>& eo, const std::vector<double>& ev, int threads,
                                 ClosedShellTriplesGrad& grad);

/// Derivatives of the (T) energy: with respect to the amplitudes (every element taken as independent, as the tape
/// does), to f_ia and to the diagonal Fock elements of the denominator.
struct TriplesGrad {
  tn::Tensor t1, t2, fov;
  std::vector<double> eo, ev;
  // with `fock_blocks` set by the caller also foo (o x o) and fvv (v x v): the derivative of the orbital-invariant
  // (T) energy with respect to every element of the occupied-occupied and virtual-virtual Fock blocks, taken at the
  // given (diagonal) blocks; their diagonals are eo and ev (formulae above triples_energy in cc.cpp)
  bool fock_blocks = false;
  // bytes left to triples_energy (memory_mb less what the caller holds): t and z of every triple (16 v^3 per i<j<k)
  // are kept for the oo block when they fit with its own buffers, else recomputed; `kept` says which ran. It also caps
  // the threads (each further one holds a copy of the derivatives). Infinite: no limit (mpn)
  double keep_bytes = HUGE_VAL;
  bool verbose = false, kept = false;
  tn::Tensor foo, fvv;
  // relaxed density: with `ints` set by the caller also the derivatives with respect to the three integral blocks
  // (gvovv: [e][x][b][c], or with TriplesSlices::sectors by spin blocks as the slices Vi, vovv_slice_offset)
  bool ints = false;
  tn::Tensor gvovv, govoo, goovv;
};
/// What cc_spin_blocked gives back (`out`) for the orbital-relaxed density of cc() (AE1): the pieces of the orbital
/// response (cc_relaxed.cpp) from one spin-blocked reverse pass of the Lagrangian with the integral leaves on and, for
/// the CCSD(T) density, from the (T) step's integral derivatives cut into spin blocks; no spin-orbital tensor of the
/// CCSD part (the (T) step keeps spin-orbital t2, <ij||ab>, <ma||jk> and their derivatives; <ei||bc>, its derivative
/// and the kept triples by spin blocks; ccdetail::uhf_triples_density_bytes).
struct SpinBlockedAmplitudes {
  /// per spin (nmo x nmo, MO indices): the correlation part of the unrelaxed one-particle density, (gamma + gamma^T) / 2
  /// of cc_relaxed.cpp (HF occupations not included; frozen core rows and columns zero)
  std::array<Matrix, 2> gamma;
  /// per spin: W_tp = sum dL/dg <tq||rs> over the integral blocks of the Lagrangian, (T) included (cc_relaxed.cpp l.10;
  /// t every orbital, p active, other columns zero)
  std::array<Matrix, 2> W;
  MOIntegrals mo;  ///< the three spin pairs (made after the tape is given back; W and the Z-vector of relaxed_density)
};
/// (T) energy of canonical (or semicanonical: f_ia may be non-zero) spin orbitals (formulae in cc.cpp). With `t3`: the connected triples t_ijk^abc of every
/// i<j<k (in that loop order), each over all abc.
double triples_energy(const tn::Tensor& t1, const tn::Tensor& t2, const tn::Tensor& gvovv, const tn::Tensor& govoo,
                      const tn::Tensor& goovv, const tn::Tensor& fov, const std::vector<double>& eo,
                      const std::vector<double>& ev, TriplesGrad* grad = nullptr, std::vector<std::vector<double>>* t3 = nullptr);
/// The slices of the (T) inputs that triples_energy reads, cut once (o occupied, v virtual spin orbitals):
/// Vi[i] (v x v^2) = <ei||bc> [e][bc], Ti[i] (o x v^2) = t2 [i][m][bc], Y[j o + k] (o x v) = <ma||jk> [m][a].
struct TriplesSlices {
  std::vector<Matrix> Vi, Ti, Y;
  // spin order: the first oa occupied and the first va virtual spin orbitals are alpha, the rest beta. With `sectors`
  // the products of triples_energy skip the spin blocks that are zero (S_z conservation): the same results, about a
  // fifth of the matrix-product work; Vi[x] is then stored by spin blocks (one row, vovv_block_offset; about 3/8 of
  // v^3), and the triples kept for the occupied block and its rows by the spin boxes of abc (about 3/8 of v^3 or less)
  bool sectors = false;
  std::size_t oa = 0, va = 0;
};
/// The <ex||bc> slice of an occupied spin orbital x of spin sx stored by spin blocks (TriplesSlices::sectors): the
/// blocks (se, sb), sc = se + sx - sb, of the S_z-conserving spin patterns, in the order se, sb = (0, 0), (0, 1), (1, 0),
/// (1, 1), each [e][b][c] over the orbitals of its spins (va alpha, vb beta virtual). The offset of block (se, sb);
/// past the last one (the slice's size) for a pattern that is not stored (se = 2).
inline std::size_t vovv_block_offset(int sx, int se, int sb, std::size_t va, std::size_t vb) {
  const std::size_t n[2] = {va, vb};
  std::size_t off = 0;
  for (int e = 0; e < 2; ++e)
    for (int b = 0; b < 2; ++b) {
      const int c = e + sx - b;
      if (c < 0 || c > 1) continue;
      if (e == se && b == sb) return off;
      off += n[e] * n[b] * n[c];
    }
  return off;
}
/// The start of x's slice when the slices of all o occupied spin orbitals (oa alpha first) are stored one after the
/// other by spin blocks (dE/d<ex||bc> of TriplesGrad with sectors), v virtual spin orbitals of which va alpha.
inline std::size_t vovv_slice_offset(std::size_t x, std::size_t oa, std::size_t va, std::size_t v) {
  const std::size_t s0 = vovv_block_offset(0, 2, 2, va, v - va), s1 = vovv_block_offset(1, 2, 2, va, v - va);
  return x < oa ? x * s0 : oa * s0 + (x - oa) * s1;
}
inline std::size_t vovv_slices_size(std::size_t oa, std::size_t o, std::size_t va, std::size_t v) {
  return vovv_slice_offset(o, oa, va, v);
}
/// Bytes the CCSD(T) density of the spin-blocked UHF route (cc_uhf.cpp) holds for the (T) derivatives at least (no, nv:
/// active occupied and virtual orbitals per spin; fock_blocks: CCOptions::triples_semicanonical); checked before any integral.
double uhf_triples_density_bytes(const std::size_t* no, const std::size_t* nv, bool fock_blocks);
/// triples_energy on slices the caller has cut (the spin-blocked UHF route assembles them from its spin blocks, so no
/// dense <ei||bc> is held beside them); t2 must be the tensor the Ti were cut from.
double triples_energy(const TriplesSlices& sl, const tn::Tensor& t1, const tn::Tensor& t2, const tn::Tensor& goovv,
                      const tn::Tensor& fov, const std::vector<double>& eo, const std::vector<double>& ev, TriplesGrad* grad = nullptr,
                      std::vector<std::vector<double>>* t3 = nullptr);

// Pulay DIIS on flat vectors; the error vector is the Jacobi step. The overlaps <e_i|e_j> are kept, so a step reads each
// stored vector once: the error vectors for the new overlaps, the amplitudes for the combination. With the history in
// memory the new overlaps run one stored vector per thread and the combination in chunks of elements; every sum keeps
// the serial order, so the results do not depend on the thread count (local CCSD, many small clusters: the serial
// version was 6-9 % of the run, U5).
struct Diis {
  using Vec = std::vector<double>;
  /// set before the first next(): the history in scratch files there instead of in memory (Options::scratch_dir; no
  /// room on disk: in memory)
  std::optional<std::string> disk_dir;

  Vec next(Vec xn, Vec en) {
    x.push_back(store(std::move(xn)));
    e.push_back(store(std::move(en)));
    Vec buf;  // what a vector on disk is read into
    const std::size_t m = e.size();
    const Vec& enew = e.back().file ? en : e.back().mem;  // store() moved it only into memory
    Vec s(m, 0.0);  // the new row of overlaps <e_i|e_new>, the last the norm
    if (in_memory()) {
#pragma omp parallel for schedule(dynamic, 1) if (m > 1 && enew.size() >= kParallelMin)
      for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)m; ++i) s[i] = dot(e[i].mem, enew);
    } else {
      for (std::size_t i = 0; i + 1 < m; ++i) s[i] = dot(load(e[i], buf), enew);
      s[m - 1] = dot(enew, enew);
    }
    for (std::size_t i = 0; i + 1 < m; ++i) ov[i].push_back(s[i]);
    ov.push_back(Vec(s.begin(), s.end()));
    if (x.size() > 8) drop();
    while (x.size() >= 2) {
      const std::size_t n = x.size();
      std::vector<Vec> B(n + 1, Vec(n + 2, 0.0));  // augmented system [B | rhs]
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) B[i][j] = ov[i][j];
      const double scale = std::max(B[n - 1][n - 1], 1e-300);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) B[i][j] /= scale;
      for (std::size_t i = 0; i < n; ++i) B[i][n] = B[n][i] = -1.0;
      B[n][n + 1] = -1.0;
      bool ok = true;  // Gaussian elimination with partial pivoting; a tiny pivot means dependent error vectors
      for (std::size_t col = 0; col <= n && ok; ++col) {
        std::size_t piv = col;
        for (std::size_t r = col + 1; r <= n; ++r)
          if (std::abs(B[r][col]) > std::abs(B[piv][col])) piv = r;
        if (std::abs(B[piv][col]) < 1e-10) ok = false;
        else {
          std::swap(B[col], B[piv]);
          for (std::size_t r = col + 1; r <= n; ++r) {
            const double f = B[r][col] / B[col][col];
            for (std::size_t k = col; k <= n + 1; ++k) B[r][k] -= f * B[col][k];
          }
        }
      }
      if (ok) {
        Vec c(n + 1);
        for (std::size_t r = n + 1; r-- > 0;) {
          double s = B[r][n + 1];
          for (std::size_t k = r + 1; k <= n; ++k) s -= B[r][k] * c[k];
          c[r] = s / B[r][r];
        }
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) sum += c[i];
        if (std::isfinite(sum) && std::abs(sum - 1.0) < 1e-8) {
          Vec out = tn::take(x.back().n, false);  // zeroed below (by the threads in memory)
          if (in_memory()) {
            const std::ptrdiff_t len = (std::ptrdiff_t)out.size(), chunks = (len + kParallelMin - 1) / kParallelMin;
#pragma omp parallel for schedule(static) if (chunks > 1)
            for (std::ptrdiff_t ch = 0; ch < chunks; ++ch) {
              const std::size_t k0 = std::size_t(ch) * kParallelMin, k1 = std::min<std::size_t>(out.size(), k0 + kParallelMin);
              std::fill(out.begin() + k0, out.begin() + k1, 0.0);
              for (std::size_t i = 0; i < n; ++i) {
                const double* xi = x[i].mem.data();
                for (std::size_t k = k0; k < k1; ++k) out[k] += c[i] * xi[k];
              }
            }
          } else {
            std::fill(out.begin(), out.end(), 0.0);
            for (std::size_t i = 0; i < n; ++i) {
              const Vec& xi = load(x[i], buf);
              for (std::size_t k = 0; k < out.size(); ++k) out[k] += c[i] * xi[k];
            }
          }
          return out;
        }
      }
      drop();  // drop the oldest vector and try again
    }
    return load(x.back(), buf);  // the newest vector (drop() removes the oldest)
  }

 private:
  struct Slot {
    Vec mem;
    std::unique_ptr<ScratchFile> file;
    std::size_t n = 0;
  };
  std::vector<Slot> x, e;
  std::vector<Vec> ov;  // ov[i][j] = <e_i|e_j>
  static constexpr std::size_t kParallelMin = 32768;  // elements: smaller vectors (and chunks) stay on one thread

  static double dot(const Vec& a, const Vec& b) {
    double s = 0;
    for (std::size_t k = 0; k < b.size(); ++k) s += a[k] * b[k];
    return s;
  }
  bool in_memory() const {
    for (const Slot& s : x) if (s.file) return false;
    for (const Slot& s : e) if (s.file) return false;
    return true;
  }
  // on disk: written from v (v is left as it is); in memory: v moved in
  Slot store(Vec&& v) {
    Slot s;
    s.n = v.size();
    if (disk_dir) try {
        s.file = std::make_unique<ScratchFile>(*disk_dir, v.size() * sizeof(double));
        s.file->append(v.data(), v.size());
        return s;
      } catch (const std::runtime_error&) {  // no room: in memory
        s.file.reset();
      }
    s.mem = std::move(v);
    return s;
  }
  // the stored vector itself in memory (no copy), else read into buf
  static const Vec& load(Slot& s, Vec& buf) {
    if (!s.file) return s.mem;
    buf.resize(s.n);
    s.file->read(0, buf.data(), s.n);
    return buf;
  }
  void drop() {
    x.erase(x.begin()), e.erase(e.begin());
    ov.erase(ov.begin());
    for (Vec& r : ov) r.erase(r.begin());
  }
};

}  // namespace ccdetail
}  // namespace dusk
