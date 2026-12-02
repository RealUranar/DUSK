#include "core/scratch.hpp"

#include <atomic>
#include <cerrno>
#include <cstring>
#include <stdexcept>
#include <system_error>

#ifdef _WIN32
#include <process.h>
#define DUSK_GETPID _getpid
#define DUSK_SEEK _fseeki64
#else
#include <unistd.h>
#define DUSK_GETPID getpid
#define DUSK_SEEK fseeko
#endif

namespace dusk {

namespace fs = std::filesystem;

namespace {

fs::path dir_or_cwd(const fs::path& dir) { return dir.empty() ? fs::current_path() : dir; }

// fopen on the native path: on Windows the wide form, so a directory outside the ANSI code page works too
std::FILE* open_native(const fs::path& p, const char* mode) {
#ifdef _WIN32
  const std::wstring m(mode, mode + std::strlen(mode));
  return _wfopen(p.c_str(), m.c_str());
#else
  return std::fopen(p.c_str(), mode);
#endif
}

std::string show(const fs::path& p) {
  const auto u = p.u8string();
  return std::string(u.begin(), u.end());
}

}  // namespace

void require_free_space(const fs::path& dir, std::size_t bytes) {
  const fs::path d = dir_or_cwd(dir);
  std::error_code ec;
  const fs::space_info sp = fs::space(d, ec);
  if (ec) throw std::runtime_error("scratch directory '" + show(d) + "': " + ec.message());
  const double need = 1.1 * static_cast<double>(bytes);
  if (static_cast<double>(sp.available) < need)
    throw std::runtime_error("scratch directory '" + show(d) + "' has " + std::to_string(sp.available >> 20) +
                             " MB free, " + std::to_string(static_cast<std::size_t>(need) >> 20) + " MB needed");
}

ScratchName::ScratchName(const std::string& dir, std::size_t bytes) {
  const fs::path d = dir_or_cwd(fs::path(std::u8string(dir.begin(), dir.end())));  // Options strings are UTF-8
  require_free_space(d, bytes);
  static std::atomic<unsigned> counter{0};
  for (int attempt = 0; attempt < 100; ++attempt) {
    path_ = d / ("dusk-" + std::to_string(DUSK_GETPID()) + "-" + std::to_string(counter++) + ".tmp");
    if (std::FILE* f = open_native(path_, "wbx")) {  // x: never take a file that exists
      std::fclose(f);
      return;
    }
  }
  throw std::runtime_error("cannot create a scratch file in '" + show(d) + "': " + std::strerror(errno));
}

ScratchName::~ScratchName() {
  std::error_code ec;
  fs::remove(path_, ec);
}

ScratchFile::ScratchFile(const std::string& dir, std::size_t bytes) : name_(dir, bytes) {
  f_ = open_native(path(), "w+b");
  if (!f_) throw std::runtime_error("cannot open the scratch file '" + show(path()) + "': " + std::strerror(errno));
}

ScratchFile::~ScratchFile() { std::fclose(f_); }

std::size_t ScratchFile::append(const double* p, std::size_t n) {
  if (DUSK_SEEK(f_, static_cast<long long>(size_ * sizeof(double)), SEEK_SET) != 0 ||
      std::fwrite(p, sizeof(double), n, f_) != n)
    throw std::runtime_error("writing the scratch file '" + show(path()) + "' failed (disk full?)");
  const std::size_t at = size_;
  size_ += n;
  return at;
}

void ScratchFile::read(std::size_t offset, double* p, std::size_t n) {
  if (offset + n > size_ || DUSK_SEEK(f_, static_cast<long long>(offset * sizeof(double)), SEEK_SET) != 0 ||
      std::fread(p, sizeof(double), n, f_) != n)
    throw std::runtime_error("reading the scratch file '" + show(path()) + "' failed");
}

bool SpillMeter::read(double seconds) {
  t_read_ = seconds;
  if (dropped_ || keep_on_disk(mode_, t_compute_, t_read_)) return !dropped_;
  drop("reading took " + std::to_string(t_read_) + " s, computing " + std::to_string(t_compute_) + " s");
  return false;
}

void SpillMeter::drop(const std::string& why) {
  if (dropped_) return;
  dropped_ = true;
  if (verbosity_ >= 1) std::printf("     %s: recomputed from now on (%s)\n", what_.c_str(), why.c_str());
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace dusk
