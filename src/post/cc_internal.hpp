// Internal: what the coupled-cluster code paths share (cc.cpp: spin orbitals; cc_rhf.cpp: closed shell;
// cc_uhf.cpp: spin blocks of an unrestricted reference).
#pragma once

#include <algorithm>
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

/// CCSD, (T) and the unrelaxed CCSD density of a restricted (closed-shell) reference with spin-adapted equations.
/// Called by cc() after it has checked its arguments.
CCResult cc_closed_shell(SCF& scf, const Result& hf, const CCOptions& opt);

/// The same for an unrestricted reference with the spin-orbital equations evaluated per spin block (cc_uhf.cpp).
/// Called by cc() after it has checked its arguments.
CCResult cc_spin_blocked(SCF& scf, const Result& hf, const CCOptions& opt);

namespace ccdetail {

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
ClosedShellAmplitudes ccsd_closed_shell_amplitudes(const std::vector<double>& g, std::size_t no, std::size_t nv,
                                                   const Matrix& foo, const Matrix& fvv, const CCOptions& opt,
                                                   const std::vector<double>* central = nullptr, bool want_density = false);

/// Bytes of memory_mb that closed-shell CCSD leaves for (ac|bd) (v^4 doubles) after an estimate of everything else it
/// holds: the other integral blocks and about 30 o^2 v^2 of amplitudes, intermediates, DIIS history and the tape.
/// (ac|bd) goes to disk when it needs more (unless Options::spill is Never). May be negative.
double ccsd_vvvv_budget(std::size_t no, std::size_t nv, const Options& opt);
/// True when also (ia|bc) (o v^3, with its 2A - A form) does not fit what memory_mb leaves (and spill is not Never): it
/// then goes to disk and is read in slices of i in the residual, the Lambda pass and (T).
bool ccsd_ovvv_on_disk(std::size_t no, std::size_t nv, const Options& opt);
/// UHF CCSD (spin blocks): bytes of memory_mb left for <ab||cd> (aaaa, bbbb, abab: nv_a^4 + nv_b^4 + nv_a^2 nv_b^2
/// doubles) after an estimate of the other blocks and the working set; when the per-block route is taken and <ab||cd>
/// needs more, it is streamed from disk (unless spill is Never). May be negative.
double ccsd_uhf_vvvv_budget(const std::size_t* no, const std::size_t* nv, const Options& opt);
/// UHF: true when also the blocks with one occupied index (ovvv, vovv, vvvo, about 1.5 O V^3 in spin orbitals) do not fit
/// what memory_mb leaves (and spill is not Never): they are streamed too, and (T) reads its vovv from them after CCSD.
bool ccsd_uhf_ovvv_on_disk(const std::size_t* no, const std::size_t* nv, const Options& opt);

struct SpinOrbitalAmplitudes {
  std::vector<double> t1;  ///< [i][a]
  std::vector<double> t2;  ///< [i][j][a][b], antisymmetric
  double e = 0;            ///< CCSD correlation energy
  int iterations = 0;
  double e_triples_central = 0;  ///< only with opt.triples and `central`: (T) with the first occupied index turned to it
  double e_triples = 0;          ///< only with opt.triples and no `central`: the (T) of these orbitals
};

/// Spin-orbital CCSD (the equations of cc() for an unrestricted reference) in any orthonormal spin-orbital set (issue
/// #10, open-shell local correlation): spin orbitals 0..no-1 active occupied, no..no+nv-1 virtual, G = <pq||rs> over
/// them (row-major (no+nv)^4), foo and fvv the Fock blocks, f_ov = 0. With opt.triples also (T): with `central` the
/// partitioned (T) of the spin orbital sum_i central[i] |i>, without it the whole (T); diagonal Fock blocks needed
/// (std::invalid_argument otherwise). No Lambda, no density.
SpinOrbitalAmplitudes ccsd_spin_orbital_amplitudes(const std::vector<double>& G, std::size_t no, std::size_t nv, const Matrix& foo,
                                                   const Matrix& fvv, const CCOptions& opt, const std::vector<double>* central);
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
  bool ints = false;
  tn::Tensor gvovv, govoo, goovv;
};
/// (T) energy of canonical (or semicanonical: f_ia may be non-zero) spin orbitals (formulae in cc.cpp). With `t3`: the connected triples t_ijk^abc of every
/// i<j<k (in that loop order), each over all abc.
double triples_energy(const tn::Tensor& t1, const tn::Tensor& t2, const tn::Tensor& gvovv, const tn::Tensor& govoo,
                      const tn::Tensor& goovv, const tn::Tensor& fov, const std::vector<double>& eo,
                      const std::vector<double>& ev, TriplesGrad* grad = nullptr, std::vector<std::vector<double>>* t3 = nullptr);

// Pulay DIIS on flat vectors; the error vector is the Jacobi step. The overlaps <e_i|e_j> are kept, so a step reads each
// stored vector once: the error vectors for the new overlaps, the amplitudes for the combination.
struct Diis {
  using Vec = std::vector<double>;
  /// set before the first next(): the history in scratch files there instead of in memory (Options::scratch_dir; no
  /// room on disk: in memory)
  std::optional<std::string> disk_dir;

  Vec next(const Vec& xn, const Vec& en) {
    x.push_back(store(xn));
    e.push_back(store(en));
    Vec buf;  // what a vector on disk is read into
    for (std::size_t i = 0; i + 1 < e.size(); ++i) {  // the new row of overlaps
      const Vec& ei = load(e[i], buf);
      double s = 0;
      for (std::size_t k = 0; k < en.size(); ++k) s += ei[k] * en[k];
      ov[i].push_back(s);
    }
    {
      double s = 0;
      for (std::size_t k = 0; k < en.size(); ++k) s += en[k] * en[k];
      ov.push_back(Vec(e.size() - 1, 0.0));
      for (std::size_t i = 0; i + 1 < e.size(); ++i) ov.back()[i] = ov[i].back();
      ov.back().push_back(s);
    }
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
          Vec out(xn.size(), 0.0);
          for (std::size_t i = 0; i < n; ++i) {
            const Vec& xi = load(x[i], buf);
            for (std::size_t k = 0; k < out.size(); ++k) out[k] += c[i] * xi[k];
          }
          return out;
        }
      }
      drop();  // drop the oldest vector and try again
    }
    return xn;
  }

 private:
  struct Slot {
    Vec mem;
    std::unique_ptr<ScratchFile> file;
    std::size_t n = 0;
  };
  std::vector<Slot> x, e;
  std::vector<Vec> ov;  // ov[i][j] = <e_i|e_j>

  Slot store(const Vec& v) {
    Slot s;
    s.n = v.size();
    if (disk_dir) try {
        s.file = std::make_unique<ScratchFile>(*disk_dir, v.size() * sizeof(double));
        s.file->append(v.data(), v.size());
        return s;
      } catch (const std::runtime_error&) {  // no room: in memory
        s.file.reset();
      }
    s.mem = v;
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
