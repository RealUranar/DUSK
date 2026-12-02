// MP3, MP4(SDQ), MP4 (dusk/mpn.hpp) against ORCA 6.1.1 AutoCI: tests/ref/orca_mpn.json from tools/gen_orca_mpn_refs.py
// (generated 2026-12-01 before any DUSK code existed). Water RHF def2-SVP with and without one frozen core orbital,
// OH UHF def2-SVP: energies, dipole of the unrelaxed density, natural occupations per spin, tr(DS).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dusk/mpn.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any DUSK number was seen (pyscf against the same ORCA runs: energies 3e-8 Eh,
// dipole 8e-7 a.u., natural occupations 8e-9)
constexpr double kEnergyTol = 1e-7;   // E_SCF, E2, E3, E4(SDQ), E4, total (Eh)
constexpr double kDipoleTol = 5e-6;   // a.u.
constexpr double kOccTol = 1e-7;      // natural occupation numbers per spin
constexpr double kTraceTol = 1e-9;    // electrons

std::string reference_text() {
  const std::filesystem::path f = std::filesystem::path(DUSK_TEST_DIR) / "ref" / "orca_mpn.json";
  std::ifstream in(f);
  REQUIRE_MESSAGE(in.good(), "missing " << f.string());
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// the flat case objects of orca_mpn.json: "key": number and "key": [numbers]
struct Case {
  std::string text;
  bool has(const std::string& k) const { return text.find("\"" + k + "\":") != std::string::npos; }
  std::vector<double> arr(const std::string& k) const {
    std::size_t p = text.find("\"" + k + "\":");
    REQUIRE_MESSAGE(p != std::string::npos, "no " << k);
    p = text.find_first_of("[-0123456789", p + k.size() + 3);
    std::vector<double> v;
    if (text[p] != '[') return {std::stod(text.substr(p, 40))};
    const std::size_t e = text.find(']', p);
    std::stringstream ss(text.substr(p + 1, e - p - 1));
    std::string item;
    while (std::getline(ss, item, ',')) v.push_back(std::stod(item));
    return v;
  }
  double num(const std::string& k) const { return arr(k).at(0); }
};
Case find_case(const std::string& all, const std::string& id) {
  const std::size_t p = all.find("\"id\": \"" + id + "\"");
  REQUIRE_MESSAGE(p != std::string::npos, "no case " << id);
  const std::size_t e = all.find("\"id\":", p + 5);
  return {all.substr(p, e == std::string::npos ? std::string::npos : e - p)};
}

std::array<double, 3> dipole(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  std::array<double, 3> mu{};
  for (int x = 0; x < 3; ++x) {
    Matrix M(n, n);
    std::copy(m.begin() + x * n * n, m.begin() + (x + 1) * n * n, M.a.begin());
    for (int s = 0; s < 2; ++s) mu[x] -= la::dot(D[s], M);
    for (const auto& a : mol.atoms) mu[x] += a.Z * a.position[x];
  }
  return mu;
}

struct System {
  Molecule mol;
  bite::Basis basis;
  SCF scf;
  Result hf;
  System(Molecule m, bool uhf) : mol(std::move(m)), basis(load_basis(mol, "def2-svp")), scf(mol, basis, opts(uhf)), hf(scf.run()) {
    REQUIRE(hf.converged);
  }
  static Options opts(bool uhf) {
    Options o = tight(uhf);
    o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
    return o;
  }
};

void compare(System& sys, const std::string& id, MPnMethod method, int nfc) {
  const Case c = find_case(reference_text(), id);
  const MPnResult r = mpn(sys.scf, sys.hf, {.method = method, .frozen_core = nfc});
  const double e4 = r.e4_sdq + r.e4_t;
  std::printf("mpn PRINT %-18s dE_SCF %9.2e dE2 %9.2e dE3 %9.2e", id.c_str(), r.e_hf - c.num("E_SCF"), r.e2 - c.num("E2"), r.e3 - c.num("E3"));
  CHECK(std::abs(r.e_hf - c.num("E_SCF")) < kEnergyTol);
  CHECK(std::abs(r.e2 - c.num("E2")) < kEnergyTol);
  CHECK(std::abs(r.e3 - c.num("E3")) < kEnergyTol);
  if (method != MPnMethod::MP3) {
    std::printf(" dE4(SDQ) %9.2e", r.e4_sdq - c.num("E4(SDQ)"));
    CHECK(std::abs(r.e4_sdq - c.num("E4(SDQ)")) < kEnergyTol);
  }
  if (method == MPnMethod::MP4) {
    std::printf(" dE4 %9.2e", e4 - c.num("E4"));
    CHECK(std::abs(e4 - c.num("E4")) < kEnergyTol);
  } else {
    CHECK(r.e4_t == 0.0);
  }
  CHECK(std::abs(r.e_total - c.num("E_total")) < kEnergyTol);
  CHECK(std::abs(r.e_corr - (r.e2 + r.e3 + e4)) < 1e-14);

  const auto mu = dipole(sys.mol, sys.basis, r.D);
  const auto mref = c.arr("dipole_au");
  double dmu = 0;
  for (int x = 0; x < 3; ++x) dmu = std::max(dmu, std::abs(mu[x] - mref[x]));
  CHECK(dmu < kDipoleTol);
  const Matrix& S = sys.scf.overlap();
  const Wavefunction& w = sys.hf.wfn;
  double docc = 0, tr = 0;
  for (int s = 0; s < 2; ++s) {
    tr += la::dot(r.D[s], S);
    const Matrix SC = la::gemm(S, false, w.C[w.unrestricted ? s : 0], false);
    std::vector<double> occ;
    la::eigh(la::gemm(la::gemm(SC, true, r.D[s], false), false, SC, false), occ);
    std::sort(occ.begin(), occ.end(), std::greater<>());
    const std::vector<double> ro = c.arr(s == 0 ? "natocc_alpha" : "natocc_beta");
    REQUIRE(occ.size() == ro.size());
    for (std::size_t k = 0; k < occ.size(); ++k) docc = std::max(docc, std::abs(occ[k] - ro[k]));
  }
  CHECK(docc < kOccTol);
  CHECK(std::abs(tr - c.num("trace_DS")) < kTraceTol);
  std::printf(" | dipole %.2e  natocc %.2e  trace %.2e\n", dmu, docc, tr - c.num("trace_DS"));
}

Molecule oh() { return make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2); }
Molecule water_mol() { return read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1); }

}  // namespace

TEST_CASE("mpn: MP3, MP4(SDQ), MP4 against ORCA AutoCI, water RHF def2-SVP, all electrons and frozen core") {
  System sys(water_mol(), false);
  for (int fc = 0; fc < 2; ++fc) {
    const std::string sfx = fc ? "_fc" : "";
    compare(sys, "water_svp_mp3" + sfx, MPnMethod::MP3, fc);
    compare(sys, "water_svp_mp4sdq" + sfx, MPnMethod::MP4SDQ, fc);
    compare(sys, "water_svp_mp4" + sfx, MPnMethod::MP4, fc);
  }
}

TEST_CASE("mpn: MP3, MP4(SDQ), MP4 against ORCA AutoCI, OH UHF def2-SVP") {
  System sys(oh(), true);
  compare(sys, "oh_svp_mp3", MPnMethod::MP3, 0);
  compare(sys, "oh_svp_mp4sdq", MPnMethod::MP4SDQ, 0);
  compare(sys, "oh_svp_mp4", MPnMethod::MP4, 0);
}

TEST_CASE("mpn: energy without density equals the energy with it; bad arguments are refused") {
  System sys(water_mol(), false);
  const MPnResult a = mpn(sys.scf, sys.hf, {.method = MPnMethod::MP4}), b = mpn(sys.scf, sys.hf, {.method = MPnMethod::MP4, .density = false});
  CHECK(a.e_total == b.e_total);
  CHECK(b.D[0].a.empty());
  CHECK_THROWS_AS(mpn(sys.scf, sys.hf, {.frozen_core = -1}), std::invalid_argument);
  CHECK_THROWS_AS(mpn(sys.scf, sys.hf, {.frozen_core = 6}), std::invalid_argument);
}
