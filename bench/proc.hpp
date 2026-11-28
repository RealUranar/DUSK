// Process CPU time and peak memory for the bench programs (Windows API, getrusage elsewhere).
#pragma once

#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
inline double proc_cpu_seconds() {
  FILETIME c, e, k, u;
  GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u);
  auto s = [](FILETIME f) { return (double(f.dwHighDateTime) * 4294967296.0 + f.dwLowDateTime) * 1e-7; };
  return s(k) + s(u);
}
inline void proc_peak_mb(double& working_set, double& commit) {
  PROCESS_MEMORY_COUNTERS pmc{};
  GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof pmc);
  working_set = pmc.PeakWorkingSetSize / 1048576.0;
  commit = pmc.PeakPagefileUsage / 1048576.0;
}
#else
#include <sys/resource.h>
inline double proc_cpu_seconds() {
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  return double(u.ru_utime.tv_sec + u.ru_stime.tv_sec) + 1e-6 * double(u.ru_utime.tv_usec + u.ru_stime.tv_usec);
}
inline void proc_peak_mb(double& working_set, double& commit) {
#ifdef __APPLE__
  const double unit = 1048576.0;  // ru_maxrss in bytes
#else
  const double unit = 1024.0;  // ru_maxrss in kB
#endif
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  working_set = commit = double(u.ru_maxrss) / unit;  // no peak-commit figure outside Windows: the peak RSS twice
}
#endif
