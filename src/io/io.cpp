#include "dusk/io.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "dusk/hessian.hpp"

namespace dusk {
namespace {

// Molden orders spherical components m = 0, +1, -1, +2, -2, ... (d, f, g) but p as x, y, z; bite orders
// m = -l..l (p: y, z, x) with the same real solid harmonics and no extra signs. Component j of a shell in
// Molden order is bite component molden_to_bite(l, j). Molden normalises the contracted functions itself,
// which is bite's Normalization::Unit, so the MO coefficients are written unchanged.
int molden_to_bite(int l, int j) {
  if (l == 1) return (j + 2) % 3;  // x, y, z -> m = +1, -1, 0 -> indices 2, 0, 1
  const int m = j == 0 ? 0 : (j % 2 ? (j + 1) / 2 : -(j / 2));
  return l + m;
}

std::string num(double v) {
  if (!std::isfinite(v)) return "null";
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", v);
  return b;
}

std::string array(const double* v, std::size_t n) {
  std::string s = "[";
  for (std::size_t i = 0; i < n; ++i) s += (i ? "," : "") + num(v[i]);
  return s + "]";
}

std::string rows(const Matrix& M) {
  std::string s = "[";
  for (std::size_t i = 0; i < M.rows; ++i) s += (i ? "," : "") + array(M.data() + i * M.cols, M.cols);
  return s + "]";
}

}  // namespace

void write_molden(const std::filesystem::path& file, const Molecule& mol, const bite::Basis& basis,
                  const Wavefunction& wfn, const std::array<std::vector<double>, 2>* occupations) {
  for (int s = 0; occupations && s < (wfn.unrestricted ? 2 : 1); ++s)
    if ((*occupations)[s].size() != wfn.C[s].cols) throw std::invalid_argument("write_molden: one occupation per orbital and spin");
  if (basis.angular() != bite::Angular::Spherical || basis.normalization() != bite::Normalization::Unit)
    throw std::invalid_argument("write_molden: needs a spherical basis with Normalization::Unit");
  if (basis.max_l() > 4) throw std::invalid_argument("write_molden: shells above g (l = 4) are not supported");
  std::ofstream out(file);
  if (!out) throw std::runtime_error("cannot write " + file.string());
  char b[512];
  auto put = [&](const char* fmt, auto... args) {
    std::snprintf(b, sizeof b, fmt, args...);
    out << b;
  };

  out << "[Molden Format]\n[Title]\ndusk\n[Atoms] AU\n";
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) {
    const auto& a = mol.atoms[i];
    put("%s %zu %d %.16e %.16e %.16e\n", std::string(bite::element_symbol(a.Z)).c_str(), i + 1, a.Z,
        a.position[0], a.position[1], a.position[2]);
  }

  // [Pseudo]: effective core charge (Z - ncore) of every atom with an ECP; [Atoms] keeps the true atomic number
  bool pseudo = false;
  for (std::size_t i = 0; i < mol.atoms.size(); ++i)
    if (i < mol.ncore.size() && mol.ncore[i] > 0) {
      if (!pseudo) out << "[Pseudo]\n";
      pseudo = true;
      put("%s %zu %d\n", std::string(bite::element_symbol(mol.atoms[i].Z)).c_str(), i + 1, mol.atoms[i].Z - mol.ncore[i]);
    }

  // GTO block, plus the Molden-order -> bite index map of every function
  out << "[GTO]\n";
  std::vector<std::size_t> order;
  const auto shells = basis.input_shells();
  int atom = -1;
  for (std::size_t s = 0; s < shells.size(); ++s) {
    const auto& sh = shells[s];
    if (sh.atom < 0 || sh.atom < atom || sh.atom >= (int)mol.atoms.size())
      throw std::invalid_argument("write_molden: shells must be ordered by atom");
    if (sh.atom != atom) {
      if (atom >= 0) out << "\n";
      atom = sh.atom;
      put(" %d 0\n", atom + 1);
    }
    const std::size_t np = sh.exponents.size(), nf = 2 * sh.l + 1;
    for (int k = 0; k < sh.ncontr; ++k) {  // contracted functions of one shell become separate Molden shells
      put(" %c %zu 1.00\n", "spdfg"[sh.l], np);
      for (std::size_t p = 0; p < np; ++p) put("  %.16e %.16e\n", sh.exponents[p], sh.coefficients[k * np + p]);
      for (std::size_t j = 0; j < nf; ++j) order.push_back(basis.offset(s) + k * nf + molden_to_bite(sh.l, (int)j));
    }
  }
  out << "\n[5D]\n[7F]\n[9G]\n[MO]\n";

  for (int s = 0; s < (wfn.unrestricted ? 2 : 1); ++s) {
    const int nocc = s ? wfn.nbeta : wfn.nalpha;
    for (std::size_t i = 0; i < wfn.C[s].cols; ++i) {
      put(" Sym= A\n Ene= %.16e\n Spin= %s\n", wfn.eps[s][i], s ? "Beta" : "Alpha");
      if (occupations) put(" Occup= %.12f\n", (*occupations)[s][i]);
      else put(" Occup= %.1f\n", (int)i < nocc ? (wfn.unrestricted ? 1.0 : 2.0) : 0.0);
      for (std::size_t m = 0; m < order.size(); ++m) put(" %zu %.16e\n", m + 1, wfn.C[s](order[m], i));
    }
  }
  if (!out) throw std::runtime_error("write failed: " + file.string());
}

void write_molden(const std::filesystem::path& file, const Molecule& m, const Frequencies& f) {
  std::ofstream out(file, std::ios::binary);
  char b[100];
  const auto line = [&](const std::string& name, double x, double y, double z) {
    std::snprintf(b, sizeof b, "%-2s %14.8f %14.8f %14.8f\n", name.c_str(), x, y, z);
    out << b;
  };
  out << "[Molden Format]\n[FREQ]\n";
  for (double v : f.frequencies) {
    std::snprintf(b, sizeof b, "%12.4f\n", v);
    out << b;
  }
  out << "[FR-COORD]\n";
  for (const auto& a : m.atoms) line(std::string(bite::element_symbol(a.Z)), a.position[0], a.position[1], a.position[2]);
  out << "[FR-NORM-COORD]\n";
  for (std::size_t k = 0; k < f.modes.cols; ++k) {
    out << "vibration " << k + 1 << "\n";
    for (std::size_t a = 0; a < m.atoms.size(); ++a) line("", f.modes(3 * a, k), f.modes(3 * a + 1, k), f.modes(3 * a + 2, k));
  }
  if (!out.flush()) throw std::runtime_error("cannot write " + file.string());
}

void write_json(const std::filesystem::path& file, const Result& r, bool matrices) {
  std::ofstream out(file);
  if (!out) throw std::runtime_error("cannot write " + file.string());
  const Wavefunction& w = r.wfn;
  out << "{\"energy\":" << num(r.energy) << ",\"converged\":" << (r.converged ? "true" : "false")
      << ",\"iterations\":" << r.iterations
      << ",\"lowest_hessian_eigenvalue\":" << num(r.lowest_hessian_eigenvalue)
      << ",\"hessian_eigenvalue_converged\":" << (r.hessian_eigenvalue_converged ? "true" : "false") << ",\"s_squared\":" << num(r.s_squared)
      << ",\"stability_follows\":" << r.stability_follows << ",\"components\":{";
  bool first = true;
  for (const auto& [k, v] : r.components) out << (first ? "" : ",") << '"' << k << "\":" << num(v), first = false;
  out << "},\"nbf\":" << w.nbf << ",\"nmo\":" << w.nmo << ",\"nalpha\":" << w.nalpha << ",\"nbeta\":" << w.nbeta
      << ",\"unrestricted\":" << (w.unrestricted ? "true" : "false");
  const int ns = w.unrestricted ? 2 : 1;
  auto per_spin = [&](const char* name, auto f) {
    out << ",\"" << name << "\":[";
    for (int s = 0; s < ns; ++s) out << (s ? "," : "") << f(s);
    out << "]";
  };
  per_spin("orbital_energies", [&](int s) { return array(w.eps[s].data(), w.eps[s].size()); });
  if (matrices) {
    per_spin("C", [&](int s) { return rows(w.C[s]); });
    per_spin("D", [&](int s) { return rows(w.D[s]); });
    per_spin("F", [&](int s) { return rows(w.F[s]); });
  }
  out << "}\n";
  if (!out) throw std::runtime_error("write failed: " + file.string());
}

}  // namespace dusk
