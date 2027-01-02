#include <algorithm>
#include <chrono>
#include <cstdio>
#include <future>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <utility>

#include <bite/stored_jk.hpp>

#include "core/symmetry.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace dusk {
namespace {

bite::ExecOptions exec(const Options& opt, double omega) {
  bite::ExecOptions e;
  e.nthreads = opt.threads;
  e.screening.threshold = opt.integral_threshold;  // storage threshold at creation, quartet skipping at contraction
  e.omega = omega;
  return e;
}

std::size_t budget(const Options& opt) { return static_cast<std::size_t>(opt.memory_mb * 1048576.0); }

// background saves by (lexically normalised) path until finish_eri_save collects them; the value is the save's seconds
std::mutex pending_mu;
struct PendingSave {
  std::shared_future<double> result;
  unsigned long id = 0;  ///< tells a builder its own entry from a later save of the same path
};
std::map<std::filesystem::path, PendingSave> pending_saves;
unsigned long next_save_id = 0;

std::shared_future<double> pending_save(const std::filesystem::path& file) {
  const std::lock_guard<std::mutex> lock(pending_mu);
  const auto it = pending_saves.find(file.lexically_normal());
  return it == pending_saves.end() ? std::shared_future<double>{} : it->second.result;
}

}  // namespace

void wait_eri_save(const std::filesystem::path& file) {
  if (const auto f = pending_save(file); f.valid()) f.wait();
}

double finish_eri_save(const std::filesystem::path& file) {
  std::shared_future<double> f;
  {
    const std::lock_guard<std::mutex> lock(pending_mu);
    const auto it = pending_saves.find(file.lexically_normal());
    if (it == pending_saves.end()) return -1;
    f = it->second.result;
    pending_saves.erase(it);
  }
  return f.get();  // waits; rethrows the save's exception
}

ShellImages::ShellImages(const BasisSymmetry* s) {
  if (!s) return;
  order = s->shell_image().size();
  for (const auto& g : s->shell_image())
    for (std::size_t t : g) image.push_back(static_cast<std::uint32_t>(t));
}

struct StoredJK::Impl {
  bool reduced = false;  ///< built with a symmetry (BITE keeps its own copy of the images)
  bite::ExecOptions exec;
  std::optional<bite::StoredJK> jk;
  std::size_t stream_buffer = 0;  ///< streaming: the read buffer; 0 in memory
  std::thread saver;              ///< save_background: reads jk, joined before jk goes or is written again
  std::filesystem::path save_file;  ///< the last save_background target (as given) and its pending_saves entry
  unsigned long save_id = 0;        ///< 0: no entry of this builder
  int verbosity = 1;
  void join() {
    if (saver.joinable()) saver.join();
  }
  /// A background save nobody collected (finish_eri_save): take its entry, and if the write failed remove the partial
  /// and the target (never a truncated file that a reader could take as valid) and report it. Never throws.
  void collect_save() noexcept {
    if (!save_id) return;
    const unsigned long id = std::exchange(save_id, 0);
    try {
      std::shared_future<double> f;
      {
        const std::lock_guard<std::mutex> lock(pending_mu);
        const auto it = pending_saves.find(save_file.lexically_normal());
        if (it == pending_saves.end() || it->second.id != id) return;  // collected, or replaced by a later save
        f = it->second.result;
        pending_saves.erase(it);
      }
      try {
        f.get();
      } catch (const std::exception& e) {
        std::error_code ec;
        std::filesystem::remove(save_file, ec);
        std::filesystem::remove(std::filesystem::path(save_file).concat(".tmp"), ec);
        if (verbosity >= 0)
          std::fprintf(stderr, "dusk: warning: integral file %s not written: %s (file removed)\n", save_file.string().c_str(), e.what());
      }
    } catch (...) {  // allocation or lock failure: nothing more to do in a destructor
    }
  }
  ~Impl() {
    join();
    collect_save();
  }
};

std::size_t stored_jk_bytes(const bite::Basis& basis, const Options& opt, double omega, const BasisSymmetry* sym) {
  const ShellImages images(sym);
  const bite::ShellSymmetry s = images.get();
  return bite::StoredJK::bytes_needed(basis, exec(opt, omega), &s);
}

JKMethod resolve_jk_method(const bite::Basis& basis, bool has_aux, const Options& opt, double omega) {
  if (opt.jk != JKMethod::Auto) return opt.jk;
  if (has_aux) return JKMethod::RI;
  return static_cast<double>(stored_jk_bytes(basis, opt, omega)) <= opt.memory_mb * 1048576.0 ? JKMethod::Stored : JKMethod::Direct;
}

StoredJK::StoredJK(const bite::Basis& basis, const Options& opt, double omega, std::shared_ptr<const BasisSymmetry> sym)
    : p_(std::make_unique<Impl>()) {
  Timer tm("stored_eri_setup");
  p_->exec = exec(opt, omega);
  p_->verbosity = opt.verbosity;
  const ShellImages images(sym.get());
  const bite::ShellSymmetry s = images.get();
  p_->reduced = s.order > 1;
  p_->jk = bite::StoredJK::create(basis, p_->exec, budget(opt), nullptr, &s);
  if (!p_->jk) {
    const std::size_t need = bite::StoredJK::bytes_needed(basis, p_->exec, &s);
    throw std::runtime_error("StoredJK needs " + std::to_string(need / 1048576 + 1) + " MB for " + std::to_string(basis.nbf()) +
                             " basis functions, Options::memory_mb is " + std::to_string(opt.memory_mb));
  }
}

StoredJK::StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, double omega)
    : p_(std::make_unique<Impl>()) {
  Timer tm("stored_eri_load");
  p_->exec = exec(opt, omega);
  p_->verbosity = opt.verbosity;
  std::string reason;
  p_->jk = bite::StoredJK::load(file, basis, p_->exec, budget(opt), &reason);
  if (!p_->jk) throw std::runtime_error("StoredJK: cannot use " + file.string() + ": " + reason);
}

StoredJK::StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, std::size_t buffer_bytes,
                   bool create, double omega)
    : p_(std::make_unique<Impl>()) {
  Timer tm("stored_eri_stream_setup");
  p_->exec = exec(opt, omega);
  p_->verbosity = opt.verbosity;
  std::string reason;
  p_->stream_buffer = buffer_bytes;
  bite::StreamWrite write;
  if (opt.spill == Spill::Auto) write.max_seconds = opt.spill_write_seconds;
  p_->jk = create ? bite::StoredJK::create_streaming(file, basis, p_->exec, buffer_bytes, write, &reason)
                  : bite::StoredJK::open_streaming(file, basis, p_->exec, buffer_bytes, &reason);
  if (!p_->jk) throw std::runtime_error("StoredJK: cannot stream " + file.string() + ": " + reason);
}

StoredJK::~StoredJK() = default;

SpilledJK::SpilledJK(const bite::Basis& basis, const Options& opt, double omega, std::size_t bytes,
                     std::unique_ptr<JKBuilder> direct)
    : direct_(std::move(direct)), meter_(opt.spill, opt.verbosity, "stored integrals") {
  const bite::ExecOptions e = exec(opt, omega);
  const std::size_t buffer = std::max(bite::StoredJK::min_stream_buffer_bytes(basis, e), std::min(budget(opt) / 4 * 3, bytes));
  try {
    if (!opt.eri_file.empty() && omega == 0) {
      file_ = std::filesystem::path(std::u8string(opt.eri_file.begin(), opt.eri_file.end()));
      wait_eri_save(file_);  // a builder of this process may still be writing it
      try {
        stored_ = std::make_unique<StoredJK>(basis, opt, file_, buffer, false, omega);
      } catch (const std::runtime_error& err) {  // missing, stale or corrupt: bite says why
        if (opt.verbosity >= 1) std::printf("     %s; computing the integrals\n", err.what());
        require_free_space(file_.parent_path(), bytes);
        stored_ = std::make_unique<StoredJK>(basis, opt, file_, buffer, true, omega);
      }
    } else {
      scratch_ = std::make_unique<ScratchName>(opt.scratch_dir, bytes);
      file_ = scratch_->path();
      stored_ = std::make_unique<StoredJK>(basis, opt, file_, buffer, true, omega);
    }
    if (opt.verbosity >= 1)
      std::printf("     stored integrals (%zu MB) exceed memory_mb: kept in %s, read back with a %zu MB buffer\n",
                  bytes >> 20, file_.string().c_str(), buffer >> 20);
  } catch (const std::runtime_error& err) {
    drop(err.what());
  }
}

SpilledJK::~SpilledJK() = default;

void SpilledJK::drop(const std::string& why) {
  if (!why.empty()) meter_.drop(why);  // empty: the meter dropped itself and said why
  stored_.reset();
  scratch_.reset();  // removes a scratch file; Options::eri_file stays
}

void SpilledJK::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (stored_) {
    try {
      const auto t0 = std::chrono::steady_clock::now();
      {
        Timer tm("stored_eri_stream");
        stored_->build(D, J, K);
      }
      const double ts = seconds_since(t0);
      if (meter_.mode() != Spill::Auto) return;
      // The second build also integral-direct, on the same densities (like with like), and the decision on it: the
      // first build (a guess density) is not representative (sucrose def2-SVP: direct 0.54 s there, 3.6 s on later
      // full builds). Afterwards every streamed build against that direct build.
      if (++builds_ == 1) return;
      if (builds_ == 2) {
        std::vector<Matrix> Jd, Kd;
        const auto t1 = std::chrono::steady_clock::now();
        direct_->build(D, J ? &Jd : nullptr, K ? &Kd : nullptr);
        meter_.compute(seconds_since(t1));
      }
      if (!meter_.read(ts)) drop("");
      return;
    } catch (const std::runtime_error& err) {  // a read error: this build and the rest integral-direct
      drop(err.what());
    }
  }
  direct_->build(D, J, K);
}

void SpilledJK::build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (stored_) {
    try {
      stored_->build_nonsymmetric(D, J, K);
      return;
    } catch (const std::runtime_error& err) {  // a read error, as in build()
      drop(err.what());
    }
  }
  direct_->build_nonsymmetric(D, J, K);
}

void StoredJK::save(const std::filesystem::path& file) const {
  p_->join();
  wait_eri_save(file);  // never two writers of one "<file>.tmp"
  p_->jk->save(file);
}

void StoredJK::save_background(const std::filesystem::path& file) {
  p_->join();
  wait_eri_save(file);
  const bite::StoredJK* jk = &*p_->jk;  // const: contract() and save() only read it, so they may run together
  std::packaged_task<double()> task([jk, file] {
    const auto t0 = std::chrono::steady_clock::now();
    jk->save(file);
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  });
  const std::filesystem::path key = file.lexically_normal();
  unsigned long id;
  {
    const std::lock_guard<std::mutex> lock(pending_mu);
    id = ++next_save_id;
    pending_saves[key] = PendingSave{task.get_future().share(), id};  // an older entry of this path was waited for above
  }
  try {
    p_->saver = std::thread(std::move(task));
    p_->save_file = file;
    p_->save_id = id;
  } catch (const std::system_error&) {  // no thread to be had: write it now
    {
      const std::lock_guard<std::mutex> lock(pending_mu);
      pending_saves.erase(key);
    }
    p_->jk->save(file);
  }
}
std::size_t StoredJK::bytes() const { return p_->jk->bytes(); }
std::size_t StoredJK::memory_bytes(std::size_t) const { return p_->stream_buffer ? p_->stream_buffer : bytes(); }

void StoredJK::build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (p_->reduced) throw std::logic_error("StoredJK: a builder of the unique quartets takes symmetric densities only");
  p_->exec.nonsymmetric_k = true;
  try {
    build(D, J, K);
  } catch (...) {
    p_->exec.nonsymmetric_k = false;
    throw;
  }
  p_->exec.nonsymmetric_k = false;
}

void StoredJK::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = p_->jk->nbf(), nd = D.size(), nn = n * n;
  std::vector<double> d(nd * nn), j(J ? nd * nn : 0), k(K ? nd * nn : 0);
  for (std::size_t s = 0; s < nd; ++s) {
    if (D[s].rows != n || D[s].cols != n) throw std::invalid_argument("StoredJK::build: density has the wrong size");
    std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * nn);
  }
  p_->jk->contract(nd, d.data(), J ? j.data() : nullptr, K ? k.data() : nullptr, p_->exec);
  auto split = [&](const std::vector<double>& v, std::vector<Matrix>& out) {
    out.assign(nd, Matrix(n, n));
    for (std::size_t s = 0; s < nd; ++s) std::copy(v.begin() + s * nn, v.begin() + (s + 1) * nn, out[s].a.begin());
  };
  if (J) split(j, *J);
  if (K) split(k, *K);
}

}  // namespace dusk
