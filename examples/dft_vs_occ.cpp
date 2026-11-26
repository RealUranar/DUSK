// dft_vs_occ <occ_*.json> <grid|-> <level> <ri 0|1> [methods,comma] [names,comma] [basis]
// molscf (tight SCF, optional RI-J/def2-universal-jkfit) minus the occ reference energies of a tests/ref JSON file.
// grid: occ grid of the entries to use ("default"/"fine"), "-" = no filter (HF file). CSV on stdout:
// name,basis,method,occ_grid,level,ri,converged,molscf,occ,diff
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <string>

#include "molscf/scf.hpp"

namespace {
std::string field(const std::string& obj, const std::string& key) {
  const std::size_t k = obj.find("\"" + key + "\"");
  if (k == std::string::npos) return {};
  std::size_t i = obj.find(':', k) + 1;
  while (i < obj.size() && std::isspace((unsigned char)obj[i])) ++i;
  if (obj[i] == '"') return obj.substr(i + 1, obj.find('"', i + 1) - i - 1);
  return obj.substr(i, obj.find_first_of(",}", i) - i);
}
std::set<std::string> split(const char* s) {
  std::set<std::string> r;
  std::stringstream ss(s ? s : "");
  for (std::string t; std::getline(ss, t, ',');) r.insert(t);
  return r;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) {
    std::puts("usage: dft_vs_occ <occ_*.json> <grid|-> <level> <ri 0|1> [methods] [names] [basis]");
    return 2;
  }
  using namespace molscf;
  const std::filesystem::path json = argv[1], dir = json.parent_path();
  const std::string grid = argv[2];
  const int level = std::atoi(argv[3]);
  const bool ri = std::atoi(argv[4]) != 0;
  const auto methods = split(argc > 5 ? argv[5] : ""), names = split(argc > 6 ? argv[6] : ""), bases = split(argc > 7 ? argv[7] : "");
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  for (std::size_t b = text.find('{'); b != std::string::npos;) {
    std::size_t e = b;
    for (int depth = 0; e < text.size(); ++e) {
      depth += text[e] == '{' ? 1 : text[e] == '}' ? -1 : 0;
      if (depth == 0) break;
    }
    const std::string obj = text.substr(b, e - b + 1);
    b = text.find('{', e + 1);
    const std::string name = field(obj, "name"), method = field(obj, "method"), basisname = field(obj, "basis");
    if (grid != "-" && field(obj, "grid") != grid) continue;
    if (grid == "-" && (field(obj, "df_basis") == "null") == ri) continue;  // HF file: DF entries with RI, exact ones without
    if ((!methods.empty() && !methods.count(method)) || (!names.empty() && !names.count(name)) ||
        (!bases.empty() && !bases.count(basisname)))
      continue;
    try {
      auto xyz = dir / "geom" / field(obj, "xyz");
      const Molecule mol = read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
      const std::string ref = field(obj, "reference");
      Options o;
      o.method = method;
      o.convergence = Convergence::tight();
      o.integral_threshold = 1e-14;
      o.verbosity = 0;
      o.grid_level = level;
      if (!ref.empty() && (ref[0] == 'u' || ref[0] == 'U')) o.reference = Reference::Unrestricted;
      if (ri) o.jk = JKMethod::RI;
      SCF scf(mol, load_basis(mol, basisname), o);
      if (ri) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
      const Result r = scf.run();
      const double occ = std::stod(field(obj, "energy"));
      std::printf("%s,%s,%s,%s,%d,%d,%d,%.10f,%.10f,%.4e\n", name.c_str(), basisname.c_str(), method.c_str(), grid.c_str(), level,
                  (int)ri, (int)r.converged, r.energy, occ, r.energy - occ);
    } catch (const std::exception& ex) {
      std::printf("%s,%s,%s,error,%s\n", name.c_str(), basisname.c_str(), method.c_str(), ex.what());
    }
    std::fflush(stdout);
  }
}
