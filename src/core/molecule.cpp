#include <mutex>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "dusk/ecp.hpp"
#include "dusk/scf.hpp"

namespace dusk {

int Molecule::nelectrons() const {
  int n = -charge;
  for (std::size_t i = 0; i < atoms.size(); ++i) n += atoms[i].Z - (i < ncore.size() ? ncore[i] : 0);
  return n;
}

double Molecule::nuclear_repulsion() const {
  double e = 0;
  for (std::size_t i = 0; i < atoms.size(); ++i)
    for (std::size_t j = 0; j < i; ++j) {
      double r2 = 0;
      for (int k = 0; k < 3; ++k) r2 += std::pow(atoms[i].position[k] - atoms[j].position[k], 2);
      e += z_eff(i) * z_eff(j) / std::sqrt(r2);
    }
  return e;
}

Molecule read_xyz(const std::filesystem::path& file, int charge, int multiplicity) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("cannot open " + file.string());
  auto fail = [&](int line, const std::string& what) -> void {
    throw std::runtime_error(file.string() + ":" + std::to_string(line) + ": " + what);
  };
  std::string text;
  int line = 1;
  std::getline(in, text);
  std::istringstream head(text);
  long n = -1;
  std::string extra;
  if (!(head >> n) || n <= 0 || (head >> extra)) fail(line, "first line must be the atom count");
  std::getline(in, text);  // comment
  ++line;
  Molecule mol;
  mol.charge = charge;
  mol.multiplicity = multiplicity;
  for (long i = 0; i < n; ++i) {
    ++line;
    if (!std::getline(in, text)) fail(line, "missing atom line, expected " + std::to_string(n) + " atoms");
    std::istringstream ls(text);
    std::string sym;
    double x, y, z;
    if (!(ls >> sym >> x >> y >> z) || (ls >> extra && extra[0] != '#' && extra[0] != '!'))
      fail(line, "expected: symbol x y z");
    int Z = 0;
    bool known = true;
    try {
      Z = bite::atomic_number(sym);
    } catch (const std::invalid_argument&) {
      known = false;  // thrown below, outside the handler: a throw inside a catch block crashes VCRUNTIME under AddressSanitizer
    }
    if (!known) fail(line, "unknown element '" + sym + "'");
    const double f = bite::bohr_per_angstrom;
    mol.atoms.push_back({Z, {x * f, y * f, z * f}});
  }
  return mol;
}

namespace {
// the directory is shared by every thread: set_basis_directory and load_basis may run at once (review-round2 item 16)
std::mutex basis_dir_mutex;
std::filesystem::path& basis_dir_storage() {
  static std::filesystem::path dir = [] {
    const char* env = std::getenv("DUSK_BASIS_DIR");
    return std::filesystem::path(env && *env ? env : DUSK_DEFAULT_BASIS_DIR);
  }();
  return dir;
}
std::filesystem::path basis_dir() {
  const std::lock_guard<std::mutex> lock(basis_dir_mutex);
  return basis_dir_storage();
}
}  // namespace

void set_basis_directory(std::filesystem::path dir) {
  const std::lock_guard<std::mutex> lock(basis_dir_mutex);
  basis_dir_storage() = std::move(dir);
}

namespace {
std::filesystem::path basis_file(const std::string& name_or_file) {
  std::filesystem::path file = name_or_file;
  if (!std::filesystem::is_regular_file(file)) {
    std::string lower = name_or_file;
    std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return std::tolower(c); });
    file = basis_dir() / (lower + ".gbs");
  }
  return file;
}
}  // namespace

namespace detail {
// the file load_basis and load_ecp read for a name (src/io/occ_input.cpp)
std::filesystem::path basis_file(const std::string& name_or_file) { return dusk::basis_file(name_or_file); }
}  // namespace detail

bite::Basis load_basis(const Molecule& mol, const std::string& name_or_file) {
  return bite::make_basis(mol.atoms, bite::load_gaussian94(basis_file(name_or_file)), bite::Angular::Spherical,
                            bite::Normalization::Unit);
}

std::vector<bite::EcpCenter> load_ecp(const Molecule& mol, const std::string& name_or_file) {
  return bite::make_ecp(mol.atoms, bite::load_gaussian94_ecp(basis_file(name_or_file)));
}

Matrix Wavefunction::total_density() const {
  Matrix t = D[0];
  const Matrix& b = unrestricted ? D[1] : D[0];
  for (std::size_t i = 0; i < t.a.size(); ++i) t.a[i] += b.a[i];
  return t;
}

}  // namespace dusk
