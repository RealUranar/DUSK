// Internal: scratch files for data that does not fit Options::memory_mb, and the measured rule that decides whether
// keeping it on disk beats recomputing it (Options::spill, docs/conventions.md "Threads, memory and scratch").
#pragma once

#include <chrono>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <string>
#include <utility>

#include "dusk/options.hpp"

namespace dusk {

/// A fresh, reserved (created empty) file name dusk-<pid>-<n>.tmp in `dir` (empty = current directory), for a file that
/// someone else writes (bite::StoredJK::create_streaming); the destructor removes the file. Throws std::runtime_error
/// naming the reason when the directory has less than bytes + 10 % free or no file can be created in it.
class ScratchName {
 public:
  ScratchName(const std::string& dir, std::size_t bytes);
  ~ScratchName();
  ScratchName(const ScratchName&) = delete;
  ScratchName& operator=(const ScratchName&) = delete;
  const std::filesystem::path& path() const { return path_; }

 private:
  std::filesystem::path path_;
};

/// A ScratchName written by append and read back by read. append and read throw std::runtime_error on a short write or
/// read. Not thread-safe: use from serial code.
class ScratchFile {
 public:
  ScratchFile(const std::string& dir, std::size_t bytes);
  ~ScratchFile();
  ScratchFile(const ScratchFile&) = delete;
  ScratchFile& operator=(const ScratchFile&) = delete;
  /// Appends n doubles, returns their offset in doubles.
  std::size_t append(const double* p, std::size_t n);
  void read(std::size_t offset, double* p, std::size_t n);
  const std::filesystem::path& path() const { return name_.path(); }

 private:
  ScratchName name_;
  std::FILE* f_ = nullptr;
  std::size_t size_ = 0;  ///< doubles written
};

/// Throws std::runtime_error naming both sizes when `dir` (empty = current directory) has less than bytes + 10 % free.
void require_free_space(const std::filesystem::path& dir, std::size_t bytes);

/// Keep data on disk after measuring that reading it took t_read seconds where computing it took t_compute: always under
/// Spill::Always, never under Never, under Auto while the read costs at most 0.8 of the computation (the margin covers
/// the noise of one measurement; a read from the page cache counts as fast, which is what it costs).
inline bool keep_on_disk(Spill mode, double t_compute, double t_read) {
  return mode == Spill::Always || (mode == Spill::Auto && t_read <= 0.8 * t_compute);
}

/// The store-or-recompute decision for one piece of data, shared by every user of Options::spill. The owner reports what
/// computing the data once cost (compute) and, after every full read, what reading it cost (read); read() returns false
/// when keep_on_disk no longer holds, and from then on the data is recomputed for good (dropped; no flapping). Re-checked
/// on every read, so a page cache that stops holding the file (data larger than free RAM, other jobs) is noticed after one
/// slow read. drop() also covers failures (no room, I/O); it prints one line at verbosity >= 1.
class SpillMeter {
 public:
  SpillMeter(Spill mode, int verbosity, std::string what) : mode_(mode), verbosity_(verbosity), what_(std::move(what)) {}
  bool wanted() const { return mode_ != Spill::Never && !dropped_; }
  bool dropped() const { return dropped_; }
  Spill mode() const { return mode_; }
  void compute(double seconds) { t_compute_ = seconds; }
  void add_compute(double seconds) { t_compute_ += seconds; }
  /// Records one full read; false (and dropped) when the disk no longer pays.
  bool read(double seconds);
  void drop(const std::string& why);
  double t_compute() const { return t_compute_; }
  double t_read() const { return t_read_; }  ///< the last full read, 0 before the first

 private:
  Spill mode_;
  int verbosity_;
  std::string what_;
  double t_compute_ = 0, t_read_ = 0;
  bool dropped_ = false;
};

/// Seconds since t0 (steady clock).
double seconds_since(std::chrono::steady_clock::time_point t0);

}  // namespace dusk
