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

ScratchName::ScratchName(const std::string& dir, std::size_t bytes) {
  const fs::path d = dir.empty() ? fs::current_path() : fs::path(dir);
  std::error_code ec;
  const fs::space_info sp = fs::space(d, ec);
  if (ec) throw std::runtime_error("scratch directory '" + d.string() + "': " + ec.message());
  const double need = 1.1 * static_cast<double>(bytes);
  if (static_cast<double>(sp.available) < need)
    throw std::runtime_error("scratch directory '" + d.string() + "' has " + std::to_string(sp.available >> 20) +
                             " MB free, " + std::to_string(static_cast<std::size_t>(need) >> 20) + " MB needed");
  static std::atomic<unsigned> counter{0};
  for (int attempt = 0; attempt < 100; ++attempt) {
    path_ = d / ("dusk-" + std::to_string(DUSK_GETPID()) + "-" + std::to_string(counter++) + ".tmp");
    if (std::FILE* f = std::fopen(path_.string().c_str(), "wbx")) {  // x: never take a file that exists
      std::fclose(f);
      return;
    }
  }
  throw std::runtime_error("cannot create a scratch file in '" + d.string() + "': " + std::strerror(errno));
}

ScratchName::~ScratchName() {
  std::error_code ec;
  fs::remove(path_, ec);
}

ScratchFile::ScratchFile(const std::string& dir, std::size_t bytes) : name_(dir, bytes) {
  f_ = std::fopen(path().string().c_str(), "w+b");
  if (!f_) throw std::runtime_error("cannot open the scratch file '" + path().string() + "': " + std::strerror(errno));
}

ScratchFile::~ScratchFile() { std::fclose(f_); }

std::size_t ScratchFile::append(const double* p, std::size_t n) {
  if (DUSK_SEEK(f_, static_cast<long long>(size_ * sizeof(double)), SEEK_SET) != 0 ||
      std::fwrite(p, sizeof(double), n, f_) != n)
    throw std::runtime_error("writing the scratch file '" + path().string() + "' failed (disk full?)");
  const std::size_t at = size_;
  size_ += n;
  return at;
}

void ScratchFile::read(std::size_t offset, double* p, std::size_t n) {
  if (offset + n > size_ || DUSK_SEEK(f_, static_cast<long long>(offset * sizeof(double)), SEEK_SET) != 0 ||
      std::fread(p, sizeof(double), n, f_) != n)
    throw std::runtime_error("reading the scratch file '" + path().string() + "' failed");
}

}  // namespace dusk
