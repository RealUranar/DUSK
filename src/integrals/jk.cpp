#include "integrals/jk.hpp"
#include "integrals/jk_builders.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <string>

#include <bite/drivers.hpp>
#include <bite/fock.hpp>

namespace dusk {
namespace {

bite::ExecOptions exec(const Options& opt) {
  bite::ExecOptions e;
  e.nthreads = opt.threads;
  e.screening.threshold = opt.integral_threshold;
  // bite::build_jk's accumulation buffers within the J/K share of the limit (3/4, as RI and stored); at least one buffer
  // is always allowed and the results do not depend on it
  e.buffer_bytes = static_cast<std::size_t>(0.75 * opt.memory_mb * 1048576.0);
  return e;
}

Matrix wrap(const bite::Basis& b, std::vector<double> v) {
  Matrix m(b.nbf(), b.nbf());
  m.a = std::move(v);
  return m;
}

class DirectJK final : public JKBuilder {
 public:
  DirectJK(const bite::Basis& basis, const Options& opt, double omega) : basis_(basis), exec_(exec(opt)) {
    exec_.omega = omega;
  }

  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override { run(D, J, K, exec_); }
  void build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override {
    bite::ExecOptions e = exec_;
    e.nonsymmetric_k = true;
    run(D, J, K, e);
  }

 private:
  void run(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K, const bite::ExecOptions& e) {
    const std::size_t n = basis_.nbf(), nd = D.size(), nn = n * n;
    std::vector<double> d(nd * nn), j(J ? nd * nn : 0), k(K ? nd * nn : 0);
    for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * nn);
    bite::build_jk(basis_, nd, d.data(), J ? j.data() : nullptr, K ? k.data() : nullptr, e);
    auto split = [&](const std::vector<double>& v, std::vector<Matrix>& out) {
      out.assign(nd, Matrix(n, n));
      for (std::size_t s = 0; s < nd; ++s) std::copy(v.begin() + s * nn, v.begin() + (s + 1) * nn, out[s].a.begin());
    };
    if (J) split(j, *J);
    if (K) split(k, *K);
  }

  const bite::Basis& basis_;
  bite::ExecOptions exec_;
};

class CallbackJK final : public JKBuilder {
 public:
  CallbackJK(std::function<void(const Matrix*, int, Matrix*, Matrix*)> fn, std::size_t n) : fn_(std::move(fn)), n_(n) {}

  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override {
    const std::size_t nd = D.size();
    if (nd == 0 || nd > 2) throw std::invalid_argument("external J/K builder: 1 or 2 densities expected");
    for (const Matrix& d : D)
      if (d.rows != n_ || d.cols != n_) throw std::invalid_argument("external J/K builder: density is not nbf x nbf");
    // the callback always gets J (the contract has it non-null); K only when requested
    std::vector<Matrix> j(nd, Matrix(n_, n_)), k(K ? nd : 0, Matrix(n_, n_));
    fn_(D.data(), (int)nd, j.data(), K ? k.data() : nullptr);
    auto check = [&](const std::vector<Matrix>& v, const char* what) {
      for (const Matrix& m : v)
        if (m.rows != n_ || m.cols != n_ || m.a.size() != n_ * n_)
          throw std::runtime_error(std::string("external J/K builder resized ") + what);
    };
    check(j, "J");
    check(k, "K");
    if (J) *J = std::move(j);
    if (K) *K = std::move(k);
  }

 private:
  std::function<void(const Matrix*, int, Matrix*, Matrix*)> fn_;
  std::size_t n_;
};

}  // namespace

void JKBuilder::build_nonsymmetric(const std::vector<Matrix>&, std::vector<Matrix>*, std::vector<Matrix>*) {
  throw std::invalid_argument("J/K of a non-symmetric density: the host builder of SCF::set_jk_builder takes symmetric "
                              "densities only");
}

OneElectron one_electron(const bite::Basis& basis, std::span<const bite::PointCharge> nuclei, const Options& opt) {
  const auto e = exec(opt);
  return {wrap(basis, bite::overlap(basis, e)), wrap(basis, bite::kinetic(basis, e)),
          wrap(basis, bite::nuclear(basis, nuclei, e))};
}

std::unique_ptr<JKBuilder> make_callback_jk(std::function<void(const Matrix*, int, Matrix*, Matrix*)> fn, std::size_t nbf) {
  return std::make_unique<CallbackJK>(std::move(fn), nbf);
}

std::unique_ptr<JKBuilder> make_jk(const bite::Basis& basis, const bite::Basis* aux, const Options& opt,
                                   double omega) {
  const JKMethod m = resolve_jk_method(basis, aux != nullptr, opt, omega);
  if (m == JKMethod::RI && !aux) throw std::invalid_argument("JKMethod::RI needs an auxiliary basis: call SCF::set_aux_basis");
  // single-precision B: Options::ri_single_precision; the environment variable DUSK_RI_SINGLE (any value) also switches it on
  if (m == JKMethod::RI)
    return std::make_unique<RIBuilder>(basis, *aux, opt, omega, std::make_unique<DirectJK>(basis, opt, omega),
                                       opt.ri_single_precision || std::getenv("DUSK_RI_SINGLE") != nullptr);
  // stored integrals over memory_mb (explicit Stored, or Auto without an auxiliary basis): on disk (SpilledJK) unless
  // spill is Never, then integral-direct; never an error
  if (m == JKMethod::Stored || (m == JKMethod::Direct && opt.jk == JKMethod::Auto)) {
    const std::size_t bytes = stored_jk_bytes(basis, opt, omega);
    if (static_cast<double>(bytes) > opt.memory_mb * 1048576.0) {
      if (opt.spill != Spill::Never)
        return std::make_unique<SpilledJK>(basis, opt, omega, bytes, std::make_unique<DirectJK>(basis, opt, omega));
      if (m == JKMethod::Stored && opt.verbosity >= 1)
        std::printf("     stored integrals need %zu MB, memory_mb is %g, spill is Never: integral-direct J/K\n", bytes >> 20,
                    opt.memory_mb);
      return std::make_unique<DirectJK>(basis, opt, omega);
    }
  }
  // shortcut: only the 1/r tensor goes to Options::eri_file; give the range-separated one a file of its own when needed
  if (m == JKMethod::Stored && !opt.eri_file.empty() && omega == 0) {
    try {
      return std::make_unique<StoredJK>(basis, opt, std::filesystem::path(opt.eri_file));
    } catch (const std::runtime_error& e) {  // missing, stale or corrupt: bite says why
      if (opt.verbosity >= 1) std::printf("     %s; computing the integrals\n", e.what());
    }
    auto jk = std::make_unique<StoredJK>(basis, opt);
    jk->save(opt.eri_file);
    return jk;
  }
  if (m == JKMethod::Stored) return std::make_unique<StoredJK>(basis, opt, omega);
  return std::make_unique<DirectJK>(basis, opt, omega);
}

}  // namespace dusk
