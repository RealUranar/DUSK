// Reference energies from tests/ref/occ_hf.json (produced separately); skipped when the file is absent.
#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "doctest.h"

#include "common.hpp"

using namespace molscf;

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
  const std::filesystem::path root = MOLSCF_TEST_DIR, json = root / "ref" / "occ_hf.json";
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
    const Result r = testing_molscf::run(mol, field(obj, "basis").c_str(), testing_molscf::tight(ref[0] == 'u'));
    CAPTURE(field(obj, "name"));
    CHECK(r.converged);
    CHECK(std::abs(r.energy - expected) < 1e-7);
    ++checked;
  }
  MESSAGE("reference entries compared: ", checked);
}
}  // namespace
