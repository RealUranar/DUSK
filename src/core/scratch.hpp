// Internal: scratch files for data that does not fit Options::memory_mb, and the measured rule that decides whether
// keeping it on disk beats recomputing it (Options::spill, docs/conventions.md "Threads, memory and scratch").
#pragma once

#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <string>

#include "dusk/options.hpp"

namespace dusk {

/// A new file dusk-<pid>-<n>.tmp in `dir` (empty = current directory), written by append, read back by read, deleted by
/// the destructor. Throws std::runtime_error naming the reason when the directory has less than bytes + 10 % free or the
/// file cannot be created; append and read throw on a short write or read. Not thread-safe: use from serial code.
class ScratchFile {
 public:
  ScratchFile(const std::string& dir, std::size_t bytes);
  ~ScratchFile();
  ScratchFile(const ScratchFile&) = delete;
  ScratchFile& operator=(const ScratchFile&) = delete;
  /// Appends n doubles, returns their offset in doubles.
  std::size_t append(const double* p, std::size_t n);
  void read(std::size_t offset, double* p, std::size_t n);
  const std::filesystem::path& path() const { return path_; }

 private:
  std::filesystem::path path_;
  std::FILE* f_ = nullptr;
  std::size_t size_ = 0;  ///< doubles written
};

/// Keep data on disk after measuring that reading it took t_read seconds where computing it took t_compute: always under
/// Spill::Always, never under Never, under Auto while the read costs at most 0.8 of the computation (the margin covers
/// the noise of one measurement; a read from the page cache counts as fast, which is what it costs).
inline bool keep_on_disk(Spill mode, double t_compute, double t_read) {
  return mode == Spill::Always || (mode == Spill::Auto && t_read <= 0.8 * t_compute);
}

}  // namespace dusk
