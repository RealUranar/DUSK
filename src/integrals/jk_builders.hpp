// Internal: Coulomb/exchange back-ends other than the direct one (which lives in jk.cpp), and the Auto policy.
#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include <bite/density_fitting.hpp>
#include <bite/ri_exchange.hpp>
#include <bite/fock.hpp>

#include "core/scratch.hpp"
#include "integrals/jk.hpp"

namespace dusk {

class BasisSymmetry;

/// The shell permutations of a symmetry group in BITE's layout, image[g * nshell + s]; empty (order 0, no symmetry to
/// BITE) for a null group
struct ShellImages {
  explicit ShellImages(const BasisSymmetry* s);
  bite::ShellSymmetry get() const { return {order, image.data()}; }
  std::size_t order = 0;
  std::vector<std::uint32_t> image;
};

/// The integral-direct J/K builder. With `sym` J and K are skeletons from the unique shell quartets (bite/fock.hpp,
/// SYMMETRY): their average over the group is J and K, the densities must be invariant, build_nonsymmetric throws.
std::unique_ptr<JKBuilder> make_direct_jk(const bite::Basis& basis, const Options& opt, double omega,
                                          std::shared_ptr<const BasisSymmetry> sym = {});

/// Four-centre integrals held in memory: a thin wrapper over bite::StoredJK (bite/stored_jk.hpp), which owns the storage,
/// the screening and the file format. The operator (omega) is fixed when the tensor is created. Linear in D, any matrix is
/// accepted (it is symmetrised); results are bit-identical for every thread count. The basis need not outlive the builder.
class StoredJK final : public JKBuilder {
 public:
  /// Computes and stores the integrals. Throws std::runtime_error naming the needed megabytes if they exceed opt.memory_mb.
  /// With `sym` only the unique quartets are stored, and J and K are skeletons as make_direct_jk's.
  StoredJK(const bite::Basis& basis, const Options& opt, double omega = 0.0,
           std::shared_ptr<const BasisSymmetry> sym = {});
  /// Reads a tensor written by save(). Throws std::runtime_error (bite's reason) if the file is missing, truncated or
  /// corrupt (checksum), is for another basis, geometry, omega or integral_threshold, or does not fit opt.memory_mb.
  StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, double omega = 0.0);
  /// Streaming: the values stay in `file` and every build reads them back, at most buffer_bytes of them in memory at once
  /// (bite::StoredJK::create_streaming when `create`, which writes the file, else open_streaming). Same results, bit for
  /// bit, as the in-memory form. Throws std::runtime_error with bite's reason (buffer below one block, bad file, I/O,
  /// Options::spill_write_seconds exceeded).
  StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, std::size_t buffer_bytes,
           bool create, double omega);
  ~StoredJK() override;

  /// Writes the tensor (bite's "<file>.tmp" + rename). Waits first for a background save of this object or of `file`.
  void save(const std::filesystem::path& file) const;
  /// As save(), on a std::thread of its own while the builder is used (the in-memory tensor is streamed to the file, no
  /// copy: nothing beyond memory_bytes()). finish_eri_save(file) waits for it and rethrows its error; the destructor and
  /// every later save() join it first. Falls back to save() if no thread can be started.
  void save_background(const std::filesystem::path& file);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  std::size_t bytes() const;
  /// The integrals in memory, or the read buffer when streaming.
  std::size_t memory_bytes(std::size_t = 0) const override;

 private:
  struct Impl;
  std::unique_ptr<Impl> p_;
};

/// Background saves of Options::eri_file (StoredJK::save_background), process-wide by path. wait_eri_save blocks until
/// one to `file` is finished (the file is then complete or absent; its error stays for finish_eri_save); every reader or
/// writer of an eri_file calls it first. finish_eri_save waits, forgets the save and rethrows its error (bite's
/// std::runtime_error); it returns the seconds the save took, or -1 if none to `file` was pending.
void wait_eri_save(const std::filesystem::path& file);
double finish_eri_save(const std::filesystem::path& file);

/// Exact bytes a StoredJK of this basis, threshold and omega holds (bite::StoredJK::bytes_needed).
std::size_t stored_jk_bytes(const bite::Basis& basis, const Options& opt, double omega = 0.0,
                            const BasisSymmetry* sym = nullptr);

/// Stored four-centre integrals that do not fit Options::memory_mb, kept on disk (Options::spill, scratch_dir): a streaming
/// StoredJK reads them back on every build with a buffer of 3/4 of memory_mb (at least one shell-quartet block). The file
/// is Options::eri_file when one is given (omega 0; opened if valid, else written; never removed), else a scratch file
/// (removed with the builder). Under Spill::Auto the second build is done both ways on the same densities, streamed and
/// by `direct` (the first, of a guess density, is not representative), and decides (SpillMeter); every later streamed
/// build is checked against that direct one,
/// so a file that drops out of the page cache goes back to `direct` after one slow build (the check is lenient for
/// incremental builds, whose direct cost would be lower). A drop is for good. Creating, opening or reading the file fails
/// (no room, no directory, I/O, longer than Options::spill_write_seconds): `direct` from then on, one line at verbosity 1. `bytes`: stored_jk_bytes of the tensor.
class SpilledJK final : public JKBuilder {
 public:
  SpilledJK(const bite::Basis& basis, const Options& opt, double omega, std::size_t bytes, std::unique_ptr<JKBuilder> direct);
  ~SpilledJK() override;
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  /// The read buffer while the integrals are on disk; the integral-direct builder's buffers once dropped.
  std::size_t memory_bytes(std::size_t = 0) const override { return stored_ ? stored_->memory_bytes() : direct_->memory_bytes(); }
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

/// The unique auxiliary shells of a symmetry group, for RIBuilder (below)
struct RISymmetry {
  std::shared_ptr<const BasisSymmetry> aux;  ///< the group's action on the auxiliary basis
  bool exchange;                             ///< false: J only, a K request throws std::logic_error
};

/// Density-fitted J and K (Coulomb metric), (mu nu|la si) ~ sum_Q B[mu nu][Q] B[la si][Q], B = (mu nu|P) M^-1/2.
/// B is held as the shell-pair blocks of bite's b_tensor_pairs over the significant shell pairs only (pairs whose
/// three-index integrals are all screened are exact zero rows and are skipped: memory and K work scale with the kept
/// pairs, see kept_pairs()). In core when 8 (4 with single precision) * rows * naux bytes fit 3/4 of
/// Options::memory_mb; otherwise integral-direct RI: B is recomputed every build in batches of shell pairs (J by the
/// fitter's J-engine, K from the batches), K work as in core plus the B computation once per block of columns of Z
/// that fits half the budget, however many passes that takes: K is RI-K whatever memory_mb and spill are, so neither
/// changes the result (to rounding; there used to be an exact-K substitution beyond two passes, which moved alanine
/// def2-SVP HF by 3.7e-4 Eh at memory_mb 20 with spill Never). B on disk (Options::spill, scratch_dir): on the direct
/// path the first pass writes the batches to a scratch file and later passes read them back, as long as reading is
/// measured cheaper than computing (keep_on_disk), else recomputed. One line at verbosity 1 for every drop.
/// K for factors W of D (orbitals: D = C C^T; any symmetric D: eigenvectors V sqrt|lam|, split by sign):
/// Z[mu][i][Q] = sum_nu W[nu][i] B[mu nu][Q] (one small dgemm per mu on its gathered rows, OpenMP over mu, sequential
/// MKL), then K += +-Z Z^T (sequential dsyrk per column slice into per-thread K); cost 2 rank naux (B rows, both
/// triangles) + rank naux nbf^2 flops; temporaries: Z of at most min(memory_mb / 4, 256 MB) in core, nthreads x nbf^2
/// doubles per density. K is exactly symmetric, J and K are linear in D (K only without set_screened_exchange()).
/// build_nonsymmetric: the antisymmetric part of K from the whole fitted tensor (2 nbf^2 naux doubles, refused above
/// the budget).
/// omega != 0 selects the range-separated operator (one fitter per omega), the same for metric and integrals.
/// With RISymmetry (docs/symmetry.md) B has the columns of the unique auxiliary shells only, and J and K are skeletons:
/// their average over the group is what the builder without it gives. Such a builder takes invariant densities only,
/// its tensor is in core (std::runtime_error if it does not fit), and b() and build_nonsymmetric() throw. Not together
/// with sr (std::invalid_argument): the triangular factor U mixes the columns, so B's do not transform like the shells.
class RIBuilder final : public JKBuilder {
 public:
  /// single: B stored as float (K and J still accumulate in double).
  /// sr: K of 1/r + sr erfc(omega_sr r)/r in place of K(1/r) (Options::ri_rsh_one_tensor; omega 0, sr > -1), J unchanged. With
  /// the Coulomb fit (mu nu| ~ V M^-1 (P|, K = V M^-1 W M^-1 V^T, W = M + sr (P|erfc|Q). X X^T = M^-1 as before,
  /// X^T W X = U U^T (eigenvalues between 1 + sr and 1, U upper triangular): B = V X U, K = B B^T, J = B (U^T U)^-1 B^T.
  RIBuilder(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
            bool single = false, const RISymmetry* sym = nullptr, double sr = 0, double omega_sr = 0);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_occ(const std::vector<Matrix>& C, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                 std::vector<Matrix>* K) override;
  /// K = Zo Zy^T + Zy Zo^T (dgemm, then plus its transpose) with Zo = B Co kept between calls while Co is unchanged (nbf nocc naux doubles) and
  /// Zy = B Y: half the half-transform of the eigen-decomposed dD (rank 2 nocc). Falls back to build(dD) when B is not
  /// in core or Zo does not fit the budget next to it.
  void build_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                      std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  /// With Z = B Co [nu][k][Q]: from Y, V = Z (Zy^T Co) + Zy (Z^T Co), Zy = B Y; for any D, V = sum_nu B (D Z). B not in core:
  /// one pass over its batches with Y, two without (one more for the first Z), two such blocks of all Q in memory; false
  /// when they do not fit 3/4 of the budget (a batch has the last quarter), and for a reduced builder (V would be a
  /// skeleton in some columns only, which no average completes).
  bool exchange_occupied(const std::vector<Matrix>& Co, const std::vector<Matrix>& D, const std::vector<Matrix>* Y, bool low,
                         std::vector<Matrix>& V) override;
  /// By bite::RiExchange::exchange_response when B is in core as double: its buffers take the place of those of exchange() (Z and the
  /// thread buffers, within temp_bytes_ + thread_bytes()) and are freed at the end. Else by the loops of exchange_occupied() in double
  /// precision, B Co made once for all perturbations and freed at the end; false when B is not in core or B Co does not fit the budget
  /// next to it, and for a reduced builder.
  bool response_exchange_occ(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, std::vector<Matrix>& V) override;
  std::size_t response_exchange_bytes(std::size_t columns) const override;
  // a new vector, not `= {}` (operator=(initializer_list) keeps the capacity)
  void release_response() override {
    zo_ = std::vector<double>(), zof_ = zv_ = std::vector<float>(), zo_w_ = zv_w_ = Matrix();
  }
  bool prefers_orbitals() const override { return true; }
  bool incremental_coulomb() const override { return !in_core(); }
  /// K of the following build(), build_occ() and build_response() in single precision when B is in core (see
  /// JKBuilder::set_low_precision): B rows rounded to float in the gather, sgemm half-transform, ssyrk (build_response:
  /// sgemm, and Zo kept as float) per column slice added to the double K.
  bool set_low_precision(bool on) override { return low_ = on && in_core(); }
  // not for a reduced builder: K = V M^-1 V^T needs the averaged K W
  // nor where the screened K is expected to be cheaper, which is also a whole one
  bool set_occupied_only(bool on) override { return occ_only_ = on && in_core() && !sym_ && !prefers_screened(); }
  /// K of the Fock builds may go through BITE's screened RI exchange, see rik_.
  void set_screened_exchange(bool on) override { screen_ = on; }
  /// The last K with set_screened_exchange() went through BITE's screened RI exchange; for tests.
  bool screens_k() const { return rik_ && rik_->stats().screened && rik_refused_ == 0; }
  /// false: K from the loops of exchange() instead of BITE's RiExchange; for tests.
  void set_bite_k(bool on) { rik_allowed_ = rik_allowed_ && on, response_bite_ = on; }
  bool reduced() const { return sym_ != nullptr; }
  /// The group acting on the orbital and auxiliary bases, for set_invariant_density(); only a whole builder that is not
  /// in core takes them.
  void set_symmetry(std::shared_ptr<const BasisSymmetry> orbital, std::shared_ptr<const BasisSymmetry> aux);
  /// J of the following builds, of invariant densities only, from one shell pair per orbit: a skeleton, whose average
  /// over the group is J (docs/symmetry.md). True if that is in effect (set_symmetry() given and B not in core).
  bool set_invariant_density(bool on) { return skeleton_ = on && orb_sym_ && !in_core(); }
  std::size_t columns() const { return ncol_; }  ///< of B: naux, or the functions of the unique auxiliary shells
  std::size_t tensor_bytes() const { return B_.size() * sizeof(double) + B32_.size() * sizeof(float); }  ///< of B; tests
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
  /// estimated_bytes(), plus B Co of build_response() for response_columns occupied orbitals when B is in core and
  /// it fits the budget next to B (as build_response decides).
  std::size_t memory_bytes(std::size_t response_columns = 0) const override;
  /// Direct: the metric and its factor
  std::size_t coulomb_bytes() const override { return in_core() ? estimated_bytes() : 16 * fitter_.naux() * fitter_.naux(); }
  /// Estimate of estimated_bytes() of a builder for these arguments with B in core, before any integral is computed:
  /// B of the significant shell pairs (aux.nbf() columns, no metric functions dropped), the temporary block and the
  /// thread buffers. For FockModel's split of memory_mb between the two builders of a range-separated hybrid.
  /// columns: of B, 0 for aux.nbf().
  static std::size_t in_core_bytes(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
                                   std::size_t columns = 0);
  /// In core: the budget becomes at most bytes - thread_bytes() (it only decides build_response's B Co then).
  /// Direct: unchanged (the batches and Z were sized for it).
  void limit_memory(std::size_t bytes) override;

  // For the nuclear gradient (src/scf/gradient.cpp)
  /// The fitter: metric, its factorisation and the operator (options().exec.omega) the builder was made for.
  const bite::DensityFitter& fitter() const { return fitter_; }
  /// The short-range part of K's operator (0: none), its omega and U^-1 (naux^2, row-major, upper triangular)
  double short_range() const { return sr_; }
  double short_range_omega() const { return omega_sr_; }
  const std::vector<double>& short_range_root() const { return uinv_; }
  /// The significant shell pairs, the ones B has rows for (every other pair is an exact zero of the fitted integrals).
  std::vector<bite::ShellPair> pairs() const;
  /// b[(i r + j) naux + Q] = sum_{mu nu} W(mu, i) W(nu, j) B[mu nu][Q] for the r columns of W (nbf x r), from the tensor
  /// the energy was built with; r^2 naux doubles. B not in core: from its batches (read from disk or recomputed, as for K),
  /// with n r naux doubles more for the half-transformed Z.
  void fitted_pairs(const Matrix& W, std::vector<double>& b) { fitted_pairs(W, W, b); }
  /// The same for two sets: b[(i r + j) naux + Q] = sum_{mu nu} V(mu, i) W(nu, j) B[mu nu][Q], r = W.cols; V.cols r naux
  /// doubles (B not in core: n r naux more, as above).
  void fitted_pairs(const Matrix& V, const Matrix& W, std::vector<double>& b);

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
  /// B_ holds the raw (mu nu|P) until something other than J needs it: this multiplies it by M^-1/2, once. A pure
  /// functional never does; its J puts M^-1 on the naux-vector instead
  void fit_tensor();
  void short_range_metric(const Options& opt);  ///< xu_, uinv_
  /// K = V M^-1 V^T per segment, V = K W, M = W^T V; false when M is not positive definite (K is then not touched)
  template <class R>
  bool exchange_occ(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K, std::vector<R>& z,
                    std::vector<std::vector<R>>& work);
  template <class R>
  void exchange_columns(const std::vector<Matrix>& Co, const std::vector<Matrix>& D, const std::vector<Matrix>* Y, std::vector<Matrix>& V,
                        std::vector<R>* keep, std::vector<R>& z);
  void release_scratch();    ///< all buffers that exchange() keeps between builds
  void drop_large_blocks();  ///< in core: frees Z of exchange_occ(), up to 1 GB, which the plan does not count for other builds
  bool occ_only_ = false;
  bool raw_ = false;
  /// Wo (in core only): K = Zo Z^T + Z Zo^T per segment, Zo = B Wo from zo_ (computed when Wo or the Q blocking changed)
  void exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K,
                const Matrix* Wo = nullptr);
  bool screened_exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K);
  /// Options of BITE's response exchange for r columns; empty: not available, or its smallest buffers do not fit.
  std::optional<bite::RiExchangeOptions> response_options(std::size_t r) const;
  bool prefers_screened() const;  ///< to exchange_occ(), by the operations counted in the last screened build
  std::size_t direct_columns(std::size_t rank) const;  ///< columns of W per pass of direct K
  std::vector<double> symmetric_root(Matrix& L, std::vector<std::size_t>& order) const;
  void reduced_tensor(const bite::Basis& aux, const std::vector<bite::ShellPair>& pairs, bool exchange);
  std::shared_ptr<const BasisSymmetry> sym_;  ///< of the auxiliary basis; null: the whole builder
  std::vector<std::size_t> cols_;             ///< reduced: the auxiliary function of each column of B
  std::shared_ptr<const BasisSymmetry> orb_sym_, aux_sym_;  ///< set_symmetry
  std::vector<std::size_t> pair_orbit_;       ///< orb_sym_->pair_orbits()
  bool skeleton_ = false;                     ///< set_invariant_density
  /// J not in core of skeleton_: d, j are the nd densities and Coulomb matrices, d is overwritten
  void skeleton_coulomb(std::size_t nd, std::vector<double>& d, std::vector<double>& j);
  std::vector<double> mult_;                  ///< reduced: its orbit size
  std::size_t ncol_ = 0, q0_ = 0;             ///< columns of B, and the leading zero ones (dropped by the fitter)

  const bite::Basis& basis_;
  int threads_;
  std::size_t nd_;  ///< densities per K pass, as thread_bytes_ is sized: 1 restricted, 2 otherwise
  std::size_t thread_bytes_;
  double budget_;  ///< bytes for B (in core) or for the batches and Z (direct): 3/4 of memory_mb less thread_bytes_
  std::size_t temp_bytes_, kept_ = 0;
  bite::DensityFitter fitter_;
  std::vector<Batch> batches_;  ///< one batch in core
  /// leaves new elements uninitialised, so the threads that read B can touch its pages first (NUMA placement)
  template <class T>
  struct NoInit : std::allocator<T> {
    template <class U>
    struct rebind { using other = NoInit<U>; };
    NoInit() = default;
    template <class U>
    NoInit(const NoInit<U>&) noexcept {}
    template <class U>
    void construct(U* p) noexcept { ::new (static_cast<void*>(p)) U; }
    template <class U, class... A>
    void construct(U* p, A&&... a) { ::new (static_cast<void*>(p)) U(std::forward<A>(a)...); }
  };
  std::vector<double, NoInit<double>> B_;
  std::vector<float, NoInit<float>> B32_;
  std::vector<double> z_, buf_, kpriv_;  ///< kept between builds
  std::vector<double> xroot_;            ///< DUSK_BITE_NO_BLAS: the inverse root of the metric (ri_jk.cpp)
  double sr_ = 0, omega_sr_ = 0;
  std::vector<double> xu_, uinv_;        ///< short range: X U (until B is made if that stays in core) and U^-1
  std::vector<double> zo_;               ///< build_response: B Co, Q blocks of zo_nq_ as z_, for the factors zo_w_
  Matrix zo_w_;
  std::vector<float> zof_;               ///< zo_ under set_low_precision; one of the two is empty
  std::size_t zo_nq_ = 0;
  std::vector<float> zv_;                ///< exchange_occupied in single precision: B Co for the orbitals zv_w_, in Q blocks
  Matrix zv_w_;
  std::vector<std::vector<double>> work_;  ///< per thread gather buffers
  std::vector<float> zf_, kf_;             ///< set_low_precision: Z in float, per thread and density float K (nbf^2)
  std::vector<std::vector<float>> workf_;  ///< set_low_precision: per thread gather buffers
  bool low_ = false;

  // B on disk (direct path, Options::spill): the first pass over the batches writes them, later passes read them back
  // while keep_on_disk holds; a drop is for good (no flapping). Seconds are per full pass over all batches.
  void load_batch(std::size_t i, double& read_seconds, std::size_t& read_batches);
  void drop_disk(const std::string& why);
  bool open_disk();  ///< creates the scratch file if wanted and not there yet; false (and dropped) if it cannot
  std::string scratch_dir_;
  SpillMeter meter_;  ///< compute: one pass over all batches; read: the last build's reads, per pass
  std::unique_ptr<ScratchFile> disk_;
  std::vector<std::size_t> offset_;  ///< per batch written, in doubles
  bool screen_ = false, rik_allowed_, response_bite_ = true;
  double rik_threshold_;                 ///< every element of K within this times the number of columns of W
  int verbosity_;
  /// Fock builds (set_screened_exchange) with B in core as double: BITE's screened RI exchange, made at the first such
  /// build and used while screening pays. Everything else (response, ROHF, float B or K, B not in core, BITE without a
  /// BLAS) takes the loops of exchange().
  std::unique_ptr<bite::RiExchange> rik_;
  int rik_refused_ = 0;  ///< builds in a row in which screening did not pay
  double rik_occ_ratio_ = 0;  ///< operations of the last screened build by those of exchange_occ()
  std::size_t last_passes_ = 0;
  bool passes_noted_ = false;  ///< the note on many recomputations of B was printed (once per builder)

 public:
  /// Passes over B (computations or reads of all batches) of the last K build: 0 in core, else one per block of columns
  /// of Z (direct_columns); for tests.
  std::size_t last_passes() const { return last_passes_; }
  /// All batches of B are on disk (direct path only); for tests.
  bool on_disk() const { return disk_ && offset_.size() == batches_.size(); }
  /// The scratch file holding B, empty when there is none; for tests.
  std::filesystem::path scratch_path() const { return disk_ ? disk_->path() : std::filesystem::path(); }
};

/// The method make_jk will use: Auto resolved (Stored when bite's bytes_needed fits memory_mb), nothing else changed.
JKMethod resolve_jk_method(const bite::Basis& basis, bool has_aux, const Options& opt, double omega = 0.0);

}  // namespace dusk
