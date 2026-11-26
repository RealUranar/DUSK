// Internal: scoped wall-clock timers accumulating per named section into a table owned by the SCF object.
//
//   { Timer t("jk_build"); ... }          // adds the wall time of the scope to the section "jk_build"
//
// The table is found through a thread-local "current table" that SCF::Impl installs (TimerScope) around its constructor
// and run(). A thread without a current table - every OpenMP worker - gets a no-op Timer, so sections inside parallel
// regions cannot race: time the region from the serial code around it. Sections nest: each keeps an inclusive time and an
// exclusive one (inclusive minus the sections opened inside it), the exclusive times add up to the timed wall time.
// Names must be string literals (compared by content, stored by pointer). Do not put a Timer inside an inner loop.
#pragma once

#include <chrono>
#include <cstring>
#include <vector>

namespace molscf {

struct TimerEntry {
  const char* name;
  double incl = 0, excl = 0;  ///< seconds
  long calls = 0;
  bool cpu = false;           ///< thread-summed CPU seconds from TimerTable::add_cpu, not wall time
};

class TimerTable {
 public:
  TimerEntry& entry(const char* name) {
    for (auto& e : e_)
      if (e.name == name || std::strcmp(e.name, name) == 0) return e;
    e_.push_back({name});
    return e_.back();
  }
  /// Seconds summed over the threads of a parallel region (reported apart from the wall-time sections).
  void add_cpu(const char* name, double seconds) {
    TimerEntry& e = entry(name);
    e.cpu = true, e.incl += seconds, e.excl += seconds, ++e.calls;
  }
  const std::vector<TimerEntry>& entries() const { return e_; }
  double wall(const char* name) const {  // exclusive seconds, 0 if never timed
    for (const auto& e : e_)
      if (std::strcmp(e.name, name) == 0) return e.excl;
    return 0;
  }
  double incl(const char* name) const {  // inclusive seconds
    for (const auto& e : e_)
      if (std::strcmp(e.name, name) == 0) return e.incl;
    return 0;
  }
  void clear() { e_.clear(); }

 private:
  std::vector<TimerEntry> e_;  // a few dozen entries: linear search beats a map
};

namespace timing {
inline TimerTable*& current() {
  thread_local TimerTable* t = nullptr;
  return t;
}
struct Open {  // the innermost running Timer of this thread
  double child = 0;
  Open* parent = nullptr;
};
inline Open*& innermost() {
  thread_local Open* o = nullptr;
  return o;
}
}  // namespace timing

/// Installs a table as this thread's current one for its scope.
class TimerScope {
 public:
  explicit TimerScope(TimerTable& t) : prev_(timing::current()), prev_open_(timing::innermost()) {
    timing::current() = &t;
    timing::innermost() = nullptr;
  }
  ~TimerScope() { timing::current() = prev_, timing::innermost() = prev_open_; }
  TimerScope(const TimerScope&) = delete;
  TimerScope& operator=(const TimerScope&) = delete;

 private:
  TimerTable* prev_;
  timing::Open* prev_open_;
};

class Timer {
 public:
  explicit Timer(const char* name) : table_(timing::current()), name_(name) {
    if (!table_) return;
    open_.parent = timing::innermost();
    timing::innermost() = &open_;
    t0_ = std::chrono::steady_clock::now();
  }
  ~Timer() {
    if (!table_) return;
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
    timing::innermost() = open_.parent;
    if (open_.parent) open_.parent->child += s;
    TimerEntry& e = table_->entry(name_);
    e.incl += s, e.excl += s - open_.child, ++e.calls;
  }
  Timer(const Timer&) = delete;
  Timer& operator=(const Timer&) = delete;

 private:
  TimerTable* table_;
  const char* name_;
  timing::Open open_;
  std::chrono::steady_clock::time_point t0_;
};

}  // namespace molscf
