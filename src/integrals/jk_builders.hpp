// Internal: Coulomb/exchange back-ends other than the direct one (which lives in jk.cpp), and the Auto policy.
#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>

#include <bite/density_fitting.hpp>

#include "core/scratch.hpp"
#include "integrals/jk.hpp"

namespace dusk {

/// Four-centre integrals held in memory: a thin wrapper over bite::StoredJK (bite/stored_jk.hpp), which owns the storage,
/// the screening and the file format. The operator (omega) is fixed when the tensor is created. Linear in D, any matrix is
/// accepted (it is symmetrised); results are bit-identical for every thread count. The basis need not outlive the builder.
class StoredJK final : public JKBuilder {
 public:
  /// Computes and stores the integrals. Throws std::runtime_error naming the needed megabytes if they exceed opt.memory_mb.
  StoredJK(const bite::Basis& basis, const Options& opt, double omega = 0.0);
  /// Reads a tensor written by save(). Throws std::runtime_error (bite's reason) if the file is missing, truncated or
  /// corrupt (checksum), is for another basis, geometry, omega or integral_threshold, or does not fit opt.memory_mb.
  StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, double omega = 0.0);
  /// Streaming: the values stay in `file` and every build reads them back, at most buffer_bytes of them in memory at once
  /// (bite::StoredJK::create_streaming when `create`, which writes the file, else open_streaming). Same results, bit for
  /// bit, as the in-memory form. Throws std::runtime_error with bite's reason (buffer below one block, bad file, I/O).
  StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, std::size_t buffer_bytes,
           bool create, double omega);
  ~StoredJK() override;

  void save(const std::filesystem::path& file) const;
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  std::size_t bytes() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> p_;
};

/// Exact bytes a StoredJK of this basis, threshold and omega holds (bite::StoredJK::bytes_needed).
std::size_t stored_jk_bytes(const bite::Basis& basis, const Options& opt, double omega = 0.0);

/// Stored four-centre integrals that do not fit Options::memory_mb, kept on disk (Options::spill, scratch_dir): a streaming
/// StoredJK reads them back on every build with a buffer of 3/4 of memory_mb (at least one shell-quartet block). The file
/// is Options::eri_file when one is given (omega 0; opened if valid, else written; never removed), else a scratch file
/// (removed with the builder). Under Spill::Auto the second build is done both ways on the same densities, streamed and
/// by `direct` (the first, of a guess density, is not representative), and decides (SpillMeter); every later streamed
/// build is checked against that direct one,
/// so a file that drops out of the page cache goes back to `direct` after one slow build (the check is lenient for
/// incremental builds, whose direct cost would be lower). A drop is for good. Creating, opening or reading the file fails
/// (no room, no directory, I/O): `direct` from then on, one line at verbosity 1. `bytes`: stored_jk_bytes of the tensor.
class SpilledJK final : public JKBuilder {
 public:
  SpilledJK(const bite::Basis& basis, const Options& opt, double omega, std::size_t bytes, std::unique_ptr<JKBuilder> direct);
  ~SpilledJK() override;
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  /// The integrals are read from disk (not dropped); for tests.
  bool on_disk() const { return stored_ != nullptr; }
  /// The file the integrals are in, empty when dropped; for tests.
  std::filesystem::path file() const { return stored_ ? file_ : std::filesystem::path(); }

 private:
  void drop(const std::string& why);
  std::unique_ptr<JKBuilder> direct_;
  std::unique_ptr<ScratchName> scratch_;  ///< owns (removes) a scratch file; null for Options::eri_file
  std::unique_ptr<StoredJK> stored_;
  std::filesystem::path file_;
  SpillMeter meter_;
  int builds_ = 0;  ///< streamed builds so far (Spill::Auto measures the second one both ways)
};

/// Density-fitted J and K (Coulomb metric), (mu nu|la si) ~ sum_Q B[mu nu][Q] B[la si][Q], B = (mu nu|P) M^-1/2.
/// B is held as the shell-pair blocks of bite's b_tensor_pairs over the significant shell pairs only (pairs whose
/// three-index integrals are all screened are exact zero rows and are skipped: memory and K work scale with the kept
/// pairs, see kept_pairs()). In core when 8 (4 with single precision) * rows * naux bytes fit 3/4 of
/// Options::memory_mb; otherwise integral-direct RI: B is recomputed every build in batches of shell pairs (J by the
/// fitter's J-engine, K from the batches), K work as in core plus the B computation once per block of columns of Z
/// that fits half the budget; when that needs more than two passes over the integrals, K comes from `exact` (an
/// integral-direct builder for the same omega) if one was given. B on disk (Options::spill, scratch_dir): on the direct
/// path the first pass writes the batches to a scratch file and later passes read them back, as long as reading is
/// measured cheaper than computing (keep_on_disk), else recomputed. With a usable disk K stays RI-K however many passes
/// (the spill choice never changes the result); the exact K takes over only without one (spill Never, no room, a failed
/// write or read), decided by memory as before. One line at verbosity 1 for every drop.
/// K for factors W of D (orbitals: D = C C^T; any symmetric D: eigenvectors V sqrt|lam|, split by sign):
/// Z[mu][i][Q] = sum_nu W[nu][i] B[mu nu][Q] (one small dgemm per mu on its gathered rows, OpenMP over mu, sequential
/// MKL), then K += +-Z Z^T (sequential dsyrk per column slice into per-thread K); cost 2 rank naux (B rows, both
/// triangles) + rank naux nbf^2 flops; temporaries: Z of at most min(memory_mb / 4, 256 MB) in core, nthreads x nbf^2
/// doubles per density. K is exactly symmetric, J and K are linear in D.
/// build_nonsymmetric: the antisymmetric part of K from the whole fitted tensor (2 nbf^2 naux doubles, refused above
/// the budget); exact when the symmetric part was (exact_instead).
/// omega != 0 selects the range-separated operator (one fitter per omega), the same for metric and integrals.
class RIBuilder final : public JKBuilder {
 public:
  /// single: B stored as float (K and J still accumulate in double).
  RIBuilder(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
            std::unique_ptr<JKBuilder> exact = nullptr, bool single = false);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_occ(const std::vector<Matrix>& C, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                 std::vector<Matrix>* K) override;
  /// K = Zo Zy^T + Zy Zo^T (dgemm, then plus its transpose) with Zo = B Co kept between calls while Co is unchanged (nbf nocc naux doubles) and
  /// Zy = B Y: half the half-transform of the eigen-decomposed dD (rank 2 nocc). Falls back to build(dD) when B is not
  /// in core or Zo does not fit the budget next to it.
  void build_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                      std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  // a new vector, not `= {}` (operator=(initializer_list) keeps the capacity)
  void release_response() override { zo_ = std::vector<double>(), zo_w_ = Matrix(); }
  bool prefers_orbitals() const override { return true; }
  bool in_core() const { return !B_.empty() || !B32_.empty(); }
  const bite::FitInfo& fit_info() const { return fitter_.info(); }
  /// B[mu nu][q] of the in-core tensor (0 for a skipped pair); for tests.
  double b(std::size_t mu, std::size_t nu, std::size_t q) const;
  /// Function pairs mu >= nu kept (of nbf (nbf + 1) / 2).
  std::size_t kept_pairs() const { return kept_; }
  /// Upper bound of the per-thread buffers of RI-K and RI-J, bytes: nthreads x (nd nbf^2 private K, nbf (min(512, naux) + nd nbf)
  /// gather buffer, naux for float J). nd = 1 restricted, 2 otherwise. Taken off 3/4 of Options::memory_mb before B or the
  /// batches are sized. threads <= 0: omp_get_max_threads().
  static std::size_t thread_buffer_bytes(std::size_t nbf, std::size_t naux, std::size_t nd, int threads);
  std::size_t thread_bytes() const { return thread_bytes_; }
  /// Bytes the builder holds at most during a build: B (in core) or the largest batch plus half the budget for Z (direct),
  /// Z in core, and thread_bytes(). Within Options::memory_mb unless even the smallest batch and one column of Z do not fit.
  std::size_t estimated_bytes() const;

  // For the nuclear gradient (src/scf/gradient.cpp)
  /// The fitter: metric, its factorisation and the operator (options().exec.omega) the builder was made for.
  const bite::DensityFitter& fitter() const { return fitter_; }
  /// The significant shell pairs, the ones B has rows for (every other pair is an exact zero of the fitted integrals).
  std::vector<bite::ShellPair> pairs() const;
  /// b[(i r + j) naux + Q] = sum_{mu nu} W(mu, i) W(nu, j) B[mu nu][Q] for the r columns of W (nbf x r), from the tensor
  /// the energy was built with; r^2 naux doubles. B not in core: from its batches (read from disk or recomputed, as for K),
  /// with n r naux doubles more for the half-transformed Z.
  void fitted_pairs(const Matrix& W, std::vector<double>& b);

  /// For every target function mu, the B rows (mu nu) of a batch of shell pairs and their nu (both triangles).
  struct Rows {
    std::vector<std::size_t> ptr, row;
    std::vector<std::uint32_t> src;
  };
  struct Batch {
    std::vector<bite::ShellPair> pairs;
    std::size_t nrow = 0;
    Rows rows;
  };

 private:
  struct Seg {
    std::size_t spin, c0, c1;
    double sign;
  };
  void coulomb(const std::vector<Matrix>& D, std::vector<Matrix>& J);
  /// Wo (in core only): K = Zo Z^T + Z Zo^T per segment, Zo = B Wo from zo_ (computed when Wo or the Q blocking changed)
  void exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K,
                const Matrix* Wo = nullptr);
  std::size_t direct_columns(std::size_t rank) const;  ///< columns of W per pass of direct K
  bool exact_instead(const std::vector<Matrix>& D, std::size_t rank, std::vector<Matrix>& K);

  const bite::Basis& basis_;
  int threads_;
  std::size_t nd_;  ///< densities per K pass, as thread_bytes_ is sized: 1 restricted, 2 otherwise
  std::size_t thread_bytes_;
  double budget_;  ///< bytes for B (in core) or for the batches and Z (direct): 3/4 of memory_mb less thread_bytes_
  std::size_t temp_bytes_, kept_ = 0;
  bite::DensityFitter fitter_;
  std::unique_ptr<JKBuilder> exact_;
  std::vector<Batch> batches_;  ///< one batch in core
  std::vector<double> B_;
  std::vector<float> B32_;
  std::vector<double> z_, buf_, kpriv_;  ///< kept between builds
  std::vector<double> zo_;               ///< build_response: B Co, Q blocks of zo_nq_ as z_, for the factors zo_w_
  Matrix zo_w_;
  std::size_t zo_nq_ = 0;
  std::vector<std::vector<double>> work_;  ///< per thread gather buffers

  // B on disk (direct path, Options::spill): the first pass over the batches writes them, later passes read them back
  // while keep_on_disk holds; a drop is for good (no flapping). Seconds are per full pass over all batches.
  void load_batch(std::size_t i, double& read_seconds, std::size_t& read_batches);
  void drop_disk(const std::string& why, bool failure = false);  ///< failure: no room or I/O, not a timing decision
  bool open_disk();  ///< creates the scratch file if wanted and not there yet; false (and dropped) if it cannot
  std::string scratch_dir_;
  SpillMeter meter_;  ///< compute: one pass over all batches; read: the last build's reads, per pass
  std::unique_ptr<ScratchFile> disk_;
  std::vector<std::size_t> offset_;  ///< per batch written, in doubles
  bool last_exact_ = false;
  bool disk_failed_ = false;  ///< the disk could not be used (no room, I/O): the exact K may take over, as without spill

 public:
  /// The K of the last build came from the exact builder (more than two passes over B), not from density fitting: its
  /// gradient is the four-index one (src/scf/gradient.cpp).
  bool exchange_was_exact() const { return last_exact_; }
  /// All batches of B are on disk (direct path only); for tests.
  bool on_disk() const { return disk_ && offset_.size() == batches_.size(); }
  /// The scratch file holding B, empty when there is none; for tests.
  std::filesystem::path scratch_path() const { return disk_ ? disk_->path() : std::filesystem::path(); }
};

/// The method make_jk will use: Auto resolved (Stored when bite's bytes_needed fits memory_mb), nothing else changed.
JKMethod resolve_jk_method(const bite::Basis& basis, bool has_aux, const Options& opt, double omega = 0.0);

}  // namespace dusk
