#include <algorithm>
#include <stdexcept>
#include <string>

#include <bite/stored_jk.hpp>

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

}  // namespace

struct StoredJK::Impl {
  bite::ExecOptions exec;
  std::optional<bite::StoredJK> jk;
};

std::size_t stored_jk_bytes(const bite::Basis& basis, const Options& opt, double omega) {
  return bite::StoredJK::bytes_needed(basis, exec(opt, omega));
}

JKMethod resolve_jk_method(const bite::Basis& basis, bool has_aux, const Options& opt, double omega) {
  if (opt.jk != JKMethod::Auto) return opt.jk;
  if (has_aux) return JKMethod::RI;
  return static_cast<double>(stored_jk_bytes(basis, opt, omega)) <= opt.memory_mb * 1048576.0 ? JKMethod::Stored : JKMethod::Direct;
}

StoredJK::StoredJK(const bite::Basis& basis, const Options& opt, double omega) : p_(std::make_unique<Impl>()) {
  Timer tm("stored_eri_setup");
  p_->exec = exec(opt, omega);
  p_->jk = bite::StoredJK::create(basis, p_->exec, budget(opt));
  if (!p_->jk) {
    const std::size_t need = bite::StoredJK::bytes_needed(basis, p_->exec);
    throw std::runtime_error("StoredJK needs " + std::to_string(need / 1048576 + 1) + " MB for " + std::to_string(basis.nbf()) +
                             " basis functions, Options::memory_mb is " + std::to_string(opt.memory_mb));
  }
}

StoredJK::StoredJK(const bite::Basis& basis, const Options& opt, const std::filesystem::path& file, double omega)
    : p_(std::make_unique<Impl>()) {
  Timer tm("stored_eri_load");
  p_->exec = exec(opt, omega);
  std::string reason;
  p_->jk = bite::StoredJK::load(file, basis, p_->exec, budget(opt), &reason);
  if (!p_->jk) throw std::runtime_error("StoredJK: cannot use " + file.string() + ": " + reason);
}

StoredJK::~StoredJK() = default;

void StoredJK::save(const std::filesystem::path& file) const { p_->jk->save(file); }
std::size_t StoredJK::bytes() const { return p_->jk->bytes(); }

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
