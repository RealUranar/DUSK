// Reference energies from tests/ref/occ_hf.json (produced separately); skipped when the file is absent.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "dusk/ecp.hpp"
#include "dusk/perturbation.hpp"

using namespace dusk;

namespace {
// value of "key" inside one flat JSON object: a quoted string or a bare number
std::string field(const std::string& obj, const std::string& key) {
  const std::size_t k = obj.find("\"" + key + "\"");
  if (k == std::string::npos) return {};
  std::size_t i = obj.find(':', k) + 1;
  while (i < obj.size() && std::isspace((unsigned char)obj[i])) ++i;
  if (obj[i] == '"') return obj.substr(i + 1, obj.find('"', i + 1) - i - 1);
  return obj.substr(i, obj.find_first_of(",}", i) - i);
}
void compare_exact_hf(bool large);
}  // namespace

TEST_CASE("reference: HF energies against occ_hf.json") { compare_exact_hf(false); }
TEST_CASE("slow-reference: HF energies against occ_hf.json, alanine") { compare_exact_hf(true); }

namespace {
void compare_exact_hf(bool large) {
  const std::filesystem::path root = DUSK_TEST_DIR, json = root / "ref" / "occ_hf.json";
  if (!std::filesystem::exists(json)) {
    MESSAGE("tests/ref/occ_hf.json not present: reference comparison skipped");
    return;
  }
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  int checked = 0;
  for (std::size_t b = text.find('{'); b != std::string::npos; b = text.find('{', b + 1)) {
    const std::string obj = text.substr(b, text.find('}', b) - b + 1);
    std::string method = field(obj, "method"), ref = field(obj, "reference");
    std::transform(method.begin(), method.end(), method.begin(), [](unsigned char c) { return std::tolower(c); });
    std::transform(ref.begin(), ref.end(), ref.begin(), [](unsigned char c) { return std::tolower(c); });
    if (method != "hf") continue;
    // occ's density-fitted runs fit J and K; they are compared in the jk tests, not against exact integrals
    if (obj.find("\"df_basis\": null") == std::string::npos) continue;
    if ((field(obj, "name") == "alanine") != large) continue;
    auto xyz = root / "ref" / "geom" / field(obj, "xyz");
    if (!std::filesystem::exists(xyz)) xyz += ".xyz";
    const Molecule mol = read_xyz(xyz, std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
    const double expected = std::stod(field(obj, "energy"));
    const Result r = testing_dusk::run(mol, field(obj, "basis").c_str(), testing_dusk::tight(ref[0] == 'u'));
    CAPTURE(field(obj, "name"));
    CHECK(r.converged);
    CHECK(std::abs(r.energy - expected) < 1e-7);
    ++checked;
  }
  MESSAGE("reference entries compared: ", checked);
}
}  // namespace

// DUSK against pyscf and ORCA: tests/ref/pyscf_orca.json from tools/gen_pyscf_orca_refs.py (skipped when absent). Per case
// the total energy against both programs and, from pyscf, the nuclear, one-electron and Coulomb energies, the dipole,
// the alpha HOMO and LUMO energies and <S^2>. Tolerances are what the method allows, set before the numbers were seen:
// 1e-7 Eh without a grid; with one, 5e-6 Eh against pyscf's (150, 974) grid and 2e-5 Eh against ORCA's DefGrid3.
namespace {
double num(const std::string& obj, const std::string& key) {
  const std::string s = field(obj, key);
  return s.empty() || s[0] == 'n' ? std::numeric_limits<double>::quiet_NaN() : std::stod(s);
}
void compare_pyscf_orca(bool slow) {
  const std::filesystem::path root = DUSK_TEST_DIR, json = root / "ref" / "pyscf_orca.json";
  if (!std::filesystem::exists(json)) {
    MESSAGE("tests/ref/pyscf_orca.json not present: comparison skipped");
    return;
  }
  std::ifstream in(json);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  int n_pyscf = 0, n_orca = 0, n_run = 0, n_fast = 0, n_slow = 0, n_ids = 0;
  std::ostringstream table;
  table << "\n| case | DUSK - pyscf | DUSK - ORCA | |dipole - pyscf| | iterations |\n|---|---|---|---|---|\n";
  for (std::size_t b = text.find('{', text.find("\"cases\"")); b != std::string::npos; b = text.find('{', b + 1)) {
    const std::string obj = text.substr(b, text.find('}', b) - b + 1);
    const std::string flag = field(obj, "slow");
    n_ids += !field(obj, "id").empty();
    n_slow += flag.rfind("true", 0) == 0;
    n_fast += flag.rfind("false", 0) == 0;
    if ((flag.rfind("true", 0) == 0) != slow) continue;
    ++n_run;
    const std::string id = field(obj, "id"), method = field(obj, "method"), ref = field(obj, "reference");
    const bool ri = field(obj, "jk") == "ri", ecp = field(obj, "ecp").rfind("true", 0) == 0, dft = method != "hf";
    const Molecule mol = field(obj, "xyz") == "o2" ? testing_dusk::make_mol({{8, {0, 0, 0}}, {8, {0, 0, 1.208}}}, 0, 3)
                                                   : read_xyz(root / "ref" / "geom" / (field(obj, "xyz") + ".xyz"),
                                                              std::stoi(field(obj, "charge")), std::stoi(field(obj, "multiplicity")));
    Options o = testing_dusk::tight(ref == "uhf");
    if (ref == "rohf") o.reference = Reference::RestrictedOpen;
    o.method = method;
    o.grid_level = 5;
    if (ri) o.jk = JKMethod::RI;
    const auto basis = load_basis(mol, field(obj, "basis"));
    SCF scf(mol, basis, o);
    if (ri) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    if (ecp) scf.set_ecp(load_ecp(mol, "def2-svp"));
    const std::array<double, 3> F = {num(obj, "field_x"), num(obj, "field_y"), num(obj, "field_z")};
    if (F[0] != 0 || F[1] != 0 || F[2] != 0) scf.add_perturbation(electric_field(scf, F), 1.0);
    std::vector<bite::PointCharge> charges;
    for (int k = 0; k < std::stoi(field(obj, "n_charges")); ++k) {
      const std::string s = std::to_string(k);
      charges.push_back({num(obj, "q" + s), {num(obj, "qx" + s), num(obj, "qy" + s), num(obj, "qz" + s)}});
    }
    if (!charges.empty()) scf.add_perturbation(point_charges(scf, charges), 1.0);
    const Result r = scf.run();
    CAPTURE(id);
    CHECK(r.converged);
    const double ep = num(obj, "pyscf_energy"), eo = num(obj, "orca_energy");
    // a note in the reference file: that program is no reference for this case (the note says why); reported, not asserted
    const bool pyscf_ref = field(obj, "pyscf_note").empty(), orca_ref = field(obj, "orca_note").empty();
    table << "| " << id << " | ";
    if (!std::isnan(ep)) {
      if (pyscf_ref) CHECK(std::abs(r.energy - ep) < (dft ? 5e-6 : 1e-7));
      else WARN(std::abs(r.energy - ep) < 5e-6);
      table << r.energy - ep << (pyscf_ref ? "" : " (reported)");
      n_pyscf += pyscf_ref;
    }
    table << " | ";
    if (!std::isnan(eo)) {
      if (orca_ref) CHECK(std::abs(r.energy - eo) < (dft ? 2e-5 : 1e-7));
      else WARN(std::abs(r.energy - eo) < 2e-5);
      table << r.energy - eo << (orca_ref ? "" : " (reported)");
      n_orca += orca_ref;
    }
    table << " | ";
    if (!pyscf_ref) {
      table << " | " << r.iterations << " |\n";
      continue;
    }
    if (const double en = num(obj, "pyscf_nuclear"); !std::isnan(en)) {
      const double tol = dft ? 2e-5 : 2e-6;  // first order in the density error, unlike the energy
      CHECK(std::abs(r.components.at("nuclear") - en) < 1e-9);
      CHECK(std::abs(r.components.at("one_electron") - num(obj, "pyscf_one_electron")) < tol);
      CHECK(std::abs(r.components.at("coulomb") - num(obj, "pyscf_coulomb")) < tol);
    }
    if (!ecp && !std::isnan(num(obj, "pyscf_dipole_x"))) {  // with an ECP the nuclear part needs the effective charges
      const Matrix D = r.wfn.total_density();
      const std::size_t n = basis.nbf();
      const auto m1 = bite::multipole(basis, {0, 0, 0}, 1);  // x y z
      double worst = 0;
      for (int c = 0; c < 3; ++c) {
        double mu = 0;
        for (std::size_t k = 0; k < n * n; ++k) mu -= D.a[k] * m1[c * n * n + k];
        for (const auto& a : mol.atoms) mu += a.Z * a.position[c];
        const char* axis[3] = {"x", "y", "z"};
        worst = std::max(worst, std::abs(mu - num(obj, std::string("pyscf_dipole_") + axis[c])));
        if (const double mo = num(obj, std::string("orca_dipole_") + axis[c]); orca_ref && !std::isnan(mo)) CHECK(std::abs(mu - mo) < 1e-4);
      }
      CHECK(worst < (dft ? 1e-4 : 1e-5));
      table << worst;
    }
    table << " | " << r.iterations << " |\n";
    if (const double eh = num(obj, "pyscf_eps_homo"); !std::isnan(eh)) {
      const double tol = dft ? 1e-5 : 1e-6;
      CHECK(std::abs(r.wfn.eps[0][r.wfn.nalpha - 1] - eh) < tol);
      CHECK(std::abs(r.wfn.eps[0][r.wfn.nalpha] - num(obj, "pyscf_eps_lumo")) < tol);
    }
    if (const double s2 = num(obj, "pyscf_s_squared"); !std::isnan(s2)) CHECK(std::abs(r.s_squared - s2) < 1e-5);
  }
  MESSAGE("asserted against pyscf: ", n_pyscf, " cases, against ORCA: ", n_orca, table.str());
  CHECK(n_pyscf > 0);
  // every case of the file runs in exactly one of the two test cases: a case without a boolean "slow" cannot fall through
  CHECK(n_fast + n_slow == n_ids);
  CHECK(n_run == (slow ? n_slow : n_fast));
  MESSAGE("cases in the file: ", n_ids, " (fast ", n_fast, ", slow ", n_slow, "); run here: ", n_run);
}
}  // namespace

TEST_CASE("reference: pyscf and ORCA (pyscf_orca.json): HF and DFT, exact and RI, ECP, field, point charges") { compare_pyscf_orca(false); }
TEST_CASE("slow-reference: pyscf and ORCA (pyscf_orca.json), alanine and the cases that take more than ~2 s") { compare_pyscf_orca(true); }

// SCAN on water/def2-SVP needs more radial points than grid level 5 has (150): level 5 is 2.3e-5 Eh above the converged
// value, 400 radial points are within 1e-8 of 1000 (docs/crosscheck.md, "SCAN on converged grids", 2026-12-04). Reference:
// pyscf 2.15.1 on (600, 5810), no pruning, no density or weight cutoff (tools/heavy_grid_refs.py, case water:scan:600:5810).
// Tolerance 5e-7 Eh, set before that pyscf value was computed.
TEST_CASE("slow-reference: SCAN water/def2-SVP with 400 radial points against pyscf's converged grid") {
  const Molecule mol = read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / "water.xyz", 0, 1);
  Options o = testing_dusk::tight();
  o.method = "scan";
  o.grid_level = 5;
  o.grid_radial_points = 400;
  const Result r = SCF(mol, load_basis(mol, "def2-svp"), o).run();
  constexpr double pyscf = -76.32734989414158;
  MESSAGE("SCAN water, 400 radial points: DUSK - pyscf (600, 5810) = ", r.energy - pyscf);
  CHECK(r.converged);
  CHECK(std::abs(r.energy - pyscf) < 5e-7);
}
