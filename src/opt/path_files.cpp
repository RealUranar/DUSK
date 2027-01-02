// The files of a reaction path search (dusk/path.hpp, docs/reaction-path.md "Files"): one JSON object for programs that show it, xyz files, and the
// modes in the Molden format.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "bite/bite.hpp"
#include "dusk/path.hpp"
#include "dusk/scan.hpp"
#include "dusk/version.hpp"

namespace dusk {
namespace {

std::string num(double v, const char* format = "%.10g") {
  if (!std::isfinite(v)) return "null";
  char c[48];
  std::snprintf(c, sizeof c, format, v);
  return c;
}
std::string str(const std::string& s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') o += '\\';
    if ((unsigned char)c < 0x20) o += ' ';
    else o += c;
  }
  return o + "\"";
}
template <class V, class F>
std::string list(const V& v, const F& f) {
  std::string o = "[";
  for (const auto& e : v) o += (o.size() > 1 ? ", " : "") + f(e);
  return o + "]";
}
std::string integer(int i) { return std::to_string(i); }
std::string pair(const std::pair<int, int>& p) { return "[" + integer(p.first) + ", " + integer(p.second) + "]"; }
std::string three(const double* x, double scale) { return "[" + num(scale * x[0]) + ", " + num(scale * x[1]) + ", " + num(scale * x[2]) + "]"; }
std::string geometry(const Molecule& m) {
  return list(m.atoms, [](const auto& a) { return three(a.position.data(), 1 / bite::bohr_per_angstrom); });
}
std::string xyz(const Molecule& m, const std::string& title) {
  std::string o = std::to_string(m.atoms.size()) + "\n" + title + "\n";
  for (const auto& a : m.atoms) {
    char c[120];
    std::snprintf(c, sizeof c, "%-2s %14.8f %14.8f %14.8f\n", std::string(bite::element_symbol(a.Z)).c_str(), a.position[0] / bite::bohr_per_angstrom,
                  a.position[1] / bite::bohr_per_angstrom, a.position[2] / bite::bohr_per_angstrom);
    o += c;
  }
  return o;
}
void write(const std::string& file, const std::string& text) {
  std::ofstream f(file, std::ios::binary);
  if (!(f << text)) throw std::runtime_error("write_path_files: cannot write '" + file + "'");
}
std::string name(const std::string& stem, const char* kind, std::size_t k) { return stem + "." + kind + std::to_string(k) + ".freq.molden"; }
/// The part of a path after the last separator
std::string file(const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); }
/// free_energy, zpe, imaginary, freq
std::string vibrations(const std::optional<Vibrations>& v, const std::string& molden_file) {
  if (!v) return "\"free_energy\": null, \"zpe\": null, \"imaginary\": null, \"freq\": null";
  return "\"free_energy\": " + num(v->thermo.g, "%.10f") + ", \"zpe\": " + num(v->thermo.zpe, "%.10f") + ", \"imaginary\": " + integer(v->frequencies.imaginary) +
         ", \"freq\": " + str(file(molden_file));
}

}  // namespace

std::string path_json(const std::string& stem, const PathResult& r, const PathLabels& l) {
  if (r.minima.empty() && r.saddles.empty()) throw std::invalid_argument("path_json: an empty result");
  const Molecule& m = r.minima.empty() ? r.saddles[0].molecule : r.minima[0].molecule;
  double T = 298.15;
  std::string minima, saddles;
  for (std::size_t k = 0; k < r.minima.size(); ++k) {
    const PathMinimum& p = r.minima[k];
    if (p.vibrations) T = p.vibrations->thermo.temperature;
    minima += (k ? ",\n  " : "") + std::string("{\"energy\": ") + num(p.energy, "%.10f") + ", " + vibrations(p.vibrations, name(stem, "min", k)) +
              ", \"converged\": " + (p.converged ? "true" : "false") + ", \"geometry\": " + geometry(p.molecule) + "}";
  }
  for (std::size_t k = 0; k < r.saddles.size(); ++k) {
    const PathSaddle& t = r.saddles[k];
    std::vector<const double*> mode;
    for (std::size_t a = 0; a < t.mode.size(); a += 3) mode.push_back(&t.mode[a]);
    saddles += (k ? ",\n  " : "") + std::string("{\"energy\": ") + num(t.energy, "%.10f") + ", " + vibrations(t.vibrations, name(stem, "ts", k)) + ", \"imaginary_frequency\": " +
               (t.vibrations && t.vibrations->frequencies.imaginary > 0 ? num(t.vibrations->frequencies.frequencies[0]) : "null") + ", \"from\": " + integer(t.from) + ", \"to\": " +
               integer(t.to) + ", \"curvature\": " + num(t.curvature) + ", \"formed\": " + list(t.formed, pair) + ", \"broken\": " + list(t.broken, pair) + ", \"geometry\": " +
               geometry(t.molecule) + ", \"mode\": " + list(mode, [](const double* x) { return three(x, 1); }) + "}";
  }
  // the highest free energy on the way, where all of them are known
  const auto free = [&](const PathRoute& p) {
    if (!r.minima[0].vibrations) return std::string("null");
    double top = -1e300;
    for (const PathStep& s : p.steps) {
      const auto& v = s.saddle >= 0 ? r.saddles[(std::size_t)s.saddle].vibrations : r.minima[(std::size_t)s.to].vibrations;
      if (!v) return std::string("null");
      top = std::max(top, v->thermo.g);
    }
    return num(top - r.minima[0].vibrations->thermo.g);
  };
  const std::string routes = list(r.routes, [&](const PathRoute& p) {
    return "{\"barrier\": " + num(p.barrier) + ", \"free_barrier\": " + free(p) + ", \"steps\": " + list(p.steps, [](const PathStep& s) {
             return "{\"from\": " + integer(s.from) + ", \"to\": " + integer(s.to) + ", \"saddle\": " + integer(s.saddle) + "}";
           }) + "}";
  });
  const std::string images = list(r.images, [](const PathImage& i) {
    return "\n  {\"s\": " + num(i.s) + ", \"energy\": " + num(i.energy, "%.10f") + ", \"error\": " + num(i.error) + ", \"geometry\": " + geometry(i.molecule) + "}";
  });
  return "{\"format\": \"dusk-path-1\", \"program\": " + str("dusk " + std::string(version_string())) + ", \"task\": " + str(l.task) + ", \"method\": " + str(l.method) + ", \"basis\": " + str(l.basis) +
         ",\n \"charge\": " + integer(m.charge) + ", \"multiplicity\": " + integer(m.multiplicity) + ", \"temperature\": " + num(T) + ", \"atoms\": " +
         list(m.atoms, [](const auto& a) { return str(std::string(bite::element_symbol(a.Z))); }) + ",\n \"connected\": " + (r.connected ? "true" : "false") + ", \"message\": " +
         str(r.message) + ", \"evaluations\": " + integer(r.evaluations) + ", \"seconds\": " + num(l.seconds) + ",\n \"minima\": [" + minima + "],\n \"transition_states\": [" + saddles +
         "],\n \"routes\": " + routes + ",\n \"images\": " + images + ",\n \"selection\": " + list(r.selection, integer) + ", \"unconnected\": " + list(r.unconnected, integer) +
         ", \"trivial_left_out\": " + integer(r.trivial) + "}\n";
}

void write_path_files(const std::string& stem, const PathResult& r, const PathLabels& l) {
  write(stem + ".path.json", path_json(stem, r, l));
  std::string frames, tops;
  for (const PathImage& i : r.images) frames += xyz(i.molecule, "s = " + num(i.s) + " bohr, E = " + num(i.energy, "%.10f"));
  if (!frames.empty()) write(stem + ".path.xyz", frames);
  std::vector<int> order(r.selection);  // what to look at first comes first
  for (std::size_t k = 0; k < r.saddles.size(); ++k)
    if (std::find(order.begin(), order.end(), (int)k) == order.end()) order.push_back((int)k);
  for (int k : order) {
    const PathSaddle& t = r.saddles[(std::size_t)k];
    tops += xyz(t.molecule, "transition state " + integer(k) + ", between minima " + integer(t.from) + " and " + integer(t.to) + ", E = " + num(t.energy, "%.10f"));
  }
  if (!tops.empty()) write(stem + ".ts.xyz", tops);
  for (std::size_t k = 0; k < r.minima.size(); ++k)
    if (r.minima[k].vibrations) write_molden(name(stem, "min", k), r.minima[k].molecule, r.minima[k].vibrations->frequencies);
  for (std::size_t k = 0; k < r.saddles.size(); ++k)
    if (r.saddles[k].vibrations) write_molden(name(stem, "ts", k), r.saddles[k].molecule, r.saddles[k].vibrations->frequencies);
}

void write_scan_files(const std::string& stem, const RelaxedScan& r, const std::vector<int>& atoms) {
  if (r.points.empty()) throw std::invalid_argument("write_scan_files: an empty scan");
  const double unit = atoms.size() == 2 ? 1 / bite::bohr_per_angstrom : 180 / 3.14159265358979323846;  // values are in bohr or radian
  std::string frames;
  for (const RelaxedPoint& p : r.points)
    frames += xyz(p.molecule, "value = " + num(p.value * unit) + ", E = " + num(p.energy, "%.10f") + (p.converged ? "" : ", not converged"));
  const auto of = [&](const auto& f) { return list(r.points, f); };
  write(stem + ".scan.json",
        "{\"format\": \"dusk-scan-1\", \"program\": " + str("dusk " + std::string(version_string())) + ", \"atoms\": " +
            list(r.points[0].molecule.atoms, [](const auto& a) { return str(std::string(bite::element_symbol(a.Z))); }) + ", \"scan_atoms\": " + list(atoms, integer) + ", \"unit\": " +
            (atoms.size() == 2 ? "\"angstrom\"" : "\"degree\"") + ",\n \"values\": " + of([&](const RelaxedPoint& p) { return num(p.value * unit); }) + ",\n \"energies\": " +
            of([](const RelaxedPoint& p) { return num(p.energy, "%.10f"); }) + ",\n \"forces\": " + of([](const RelaxedPoint& p) { return num(p.force); }) + ",\n \"converged\": " +
            of([](const RelaxedPoint& p) { return std::string(p.converged ? "true" : "false"); }) + ",\n \"geometries\": " + of([](const RelaxedPoint& p) { return geometry(p.molecule); }) + "}\n");
  write(stem + ".scan.xyz", frames);
}

}  // namespace dusk
