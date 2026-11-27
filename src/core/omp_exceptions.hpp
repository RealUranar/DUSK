// Internal: an exception that leaves an OpenMP region terminates the process. OmpExceptions keeps the first exception a
// guarded body throws and rethrows it after the region. Guard the body of each loop iteration, not the region: a thread
// whose iteration threw still reaches the region's barriers and work-sharing constructs. Once one body has thrown, the
// later guarded bodies are skipped.
#pragma once

#include <atomic>
#include <exception>

namespace dusk {

class OmpExceptions {
 public:
  /// Runs f unless an earlier guarded body threw; keeps the first exception. Returns false when f did not complete.
  template <class F>
  bool run(F&& f) noexcept {
    if (failed_.load(std::memory_order_relaxed)) return false;
    try {
      f();
      return true;
    } catch (...) {
#pragma omp critical(dusk_omp_exceptions)
      if (!e_) e_ = std::current_exception();
      failed_.store(true, std::memory_order_relaxed);
      return false;
    }
  }
  /// After the region: rethrows the kept exception, if any.
  void rethrow() const {
    if (e_) std::rethrow_exception(e_);
  }

 private:
  std::exception_ptr e_;
  std::atomic<bool> failed_{false};
};

}  // namespace dusk
