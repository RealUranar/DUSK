// Effective core potentials: occ reference energies (tests/ref/occ_ecp.json), internal consistency, data round trip.
// Cases named "ecp: ..." are fast, "slow-ecp: ..." take minutes (bite's ECP quadrature is slow).
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <fstream>
#include <numbers>
#include <sstream>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "dft/grid.hpp"
#include "dft/xc.hpp"
#include "guess/sad.hpp"
#include "dusk/ecp.hpp"
#include "dusk/io.hpp"
#include "dusk/dusk.h"
#include "scf/timers.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

std::filesystem::path ref_dir() {
  const char* env = std::getenv("DUSK_REF_DIR");
  return env ? std::filesystem::path(env) : std::filesystem::path(DUSK_TEST_DIR) / "ref";
}

std::string slurp(const std::filesystem::path& p) {
  std::ifstream in(p);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// value of "key" in a JSON object: quoted string or bare number
std::string field(const std::string& obj, const std::string& key) {
  const std::size_t k = obj.find("\"" + key + "\"");
  if (k == std::string::npos) return {};
  std::size_t i = obj.find(':', k) + 1;
  while (i < obj.size() && std::isspace((unsigned char)obj[i])) ++i;
  if (obj[i] == '"') return obj.substr(i + 1, obj.find('"', i + 1) - i - 1);
  return obj.substr(i, obj.find_first_of(",}", i) - i);
}

Options hf_opts(bool uhf = false) {
  Options o = tight(uhf);
  o.jk = JKMethod::Auto;
  return o;
}

// SCF with the ECP of `basis` (the same name gives orbital basis and ECP), optional auxiliary basis
Result run_ecp(const Molecule& m, const std::string& basis, const Options& o, const std::string& aux = "",
               double* ecp_seconds = nullptr) {
  SCF scf(m, load_basis(m, basis), o);
  scf.set_ecp(load_ecp(m, basis));
  if (!aux.empty()) scf.set_aux_basis(load_basis(m, aux));
  const Result r = scf.run();
  if (ecp_seconds) *ecp_seconds = scf_last_timers().wall("ecp");
  return r;
}

Molecule hi() { return make_mol({{53, {0, 0, 0}}, {1, {0, 0, 1.609}}}); }
Molecule agh() { return make_mol({{47, {0, 0, 0}}, {1, {0, 0, 1.618}}}); }
Molecule ch3i() {  // C-I 2.14, C-H 1.09, H-C-I 107.5 degrees (not optimised)
  const double t = 107.5 * std::numbers::pi / 180, rh = 1.09;
  std::vector<std::pair<int, std::array<double, 3>>> a = {{53, {0, 0, 0}}, {6, {0, 0, 2.14}}};
  for (int k = 0; k < 3; ++k) {
    const double ph = 2 * std::numbers::pi * k / 3;
    a.push_back({1, {rh * std::sin(t) * std::cos(ph), rh * std::sin(t) * std::sin(ph), 2.14 - rh * std::cos(t)}});
  }
  return make_mol(a);
}
Molecule iodobenzene(double rci = 2.10) {  // planar, C-C 1.397, C-H 1.084, C-I rci (not optimised)
  const double R = 1.397, pi = std::numbers::pi;
  std::vector<std::pair<int, std::array<double, 3>>> a;
  for (int k = 0; k < 6; ++k) a.push_back({6, {R * std::cos(pi * k / 3), R * std::sin(pi * k / 3), 0}});
  a.push_back({53, {R + rci, 0, 0}});
  for (int k = 1; k < 6; ++k) a.push_back({1, {(R + 1.084) * std::cos(pi * k / 3), (R + 1.084) * std::sin(pi * k / 3), 0}});
  return make_mol(a);
}

Molecule rotated(const Molecule& mol) {
  const double ax[3] = {1.0 / 3, 2.0 / 3, 2.0 / 3}, th = 0.7, c = std::cos(th), s = std::sin(th), t[3] = {0.3, -0.2, 0.5};
  double R[3][3];  // Rodrigues
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const double cross = (i == j) ? 0 : ((j == (i + 1) % 3) ? -ax[3 - i - j] : ax[3 - i - j]);
      R[i][j] = c * (i == j) + (1 - c) * ax[i] * ax[j] + s * cross;
    }
  Molecule rot = mol;
  for (auto& a : rot.atoms) {
    const auto p = a.position;
    for (int i = 0; i < 3; ++i) a.position[i] = R[i][0] * p[0] + R[i][1] * p[1] + R[i][2] * p[2] + t[i];
  }
  return rot;
}

// I2 at 2.666 A: occ's RHF converges to the second closed-shell stationary solution (HOMO-2 -> LUMO swap of the ground
// state), 0.22 Eh above the ground state that dusk finds from a SAD or core guess. Compare like with like: converge the
// ground state, swap orbitals 23 and 25 (0-based, 25 occupied) and converge again.
Result run_i2_state(const Molecule& m, const std::string& basis, const Options& o, const std::string& aux, double* ground) {
  auto make = [&](const Options& oo) {
    SCF s(m, load_basis(m, basis), oo);
    s.set_ecp(load_ecp(m, basis));
    if (!aux.empty()) s.set_aux_basis(load_basis(m, aux));
    return s;
  };
  Options o1 = o;
  o1.second_order = SecondOrder::Off;
  SCF s1 = make(o1);
  const Result g = s1.run();
  *ground = g.energy;
  Wavefunction w = g.wfn;
  for (std::size_t k = 0; k < w.C[0].rows; ++k) std::swap(w.C[0](k, 23), w.C[0](k, 25));
  std::swap(w.eps[0][23], w.eps[0][25]);
  Options o2 = o1;
  o2.guess = Guess::Read;
  SCF s2 = make(o2);
  s2.set_guess(w);
  return s2.run();
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

// ---------------------------------------------------------------------------------------------------------------
// The main deliverable: dusk against occ (libecpint) for the cases of tools\gen_occ_refs.py --ecp.
// Same approximation on both sides: RI with def2-universal-jkfit where occ fits (J and K), four-centre integrals
// where occ ran the MP2-path trick, DFT on dusk level 5 against occ's "fine" grid.
// Every entry whose name passes `take` is run; returns the number compared.
static int compare_occ_ecp(const char* file, const std::function<bool(const std::string&)>& take) {
  const auto json = ref_dir() / file;
  if (!std::filesystem::exists(json)) {
    MESSAGE(json.string(), " not present: reference comparison skipped");
    return -1;
  }
  const std::string text = slurp(json);
  int checked = 0;
  for (std::size_t b = text.find('{'); b != std::string::npos;) {
    std::size_t e = b;
    for (int depth = 0; e < text.size(); ++e) {
      depth += text[e] == '{' ? 1 : text[e] == '}' ? -1 : 0;
      if (depth == 0) break;
    }
    const std::string obj = text.substr(b, e - b + 1);
    b = text.find('{', e + 1);
    const std::string method = field(obj, "method"), name = field(obj, "name"), basis = field(obj, "basis"),
                      df = field(obj, "df_basis"), ref = field(obj, "reference");
    if (!take(name)) continue;
    const Molecule mol = read_xyz(ref_dir() / "geom" / field(obj, "xyz"), std::stoi(field(obj, "charge")),
                                  std::stoi(field(obj, "multiplicity")));
    const double expected = std::stod(field(obj, "energy"));
    Options o = hf_opts(ref == "uhf");
    o.method = method;
    o.grid_level = 5;
    const bool fit = df != "null";
    o.jk = fit ? JKMethod::RI : JKMethod::Auto;
    Result r;
    try {
      if (name == "i2" && method == "hf") {
        double ground = 0;
        r = run_i2_state(mol, basis, o, fit ? df : "", &ground);
        MESSAGE("i2: dusk ground state ", ground, " is ", expected - ground, " below occ's state");
        CHECK(ground < expected - 0.2);
      } else {
        r = run_ecp(mol, basis, o, fit ? df : "");
      }
    } catch (const std::exception& ex) {
      CHECK_MESSAGE(false, name, " ", method, ": dusk threw: ", ex.what());
      continue;
    }
    CAPTURE(name);
    CAPTURE(method);
    CAPTURE(df);
    // report every number (dusk - occ), iterations of both sides
    MESSAGE(name, " ", method, " ", fit ? "RI-JK" : "exact", ": dusk ", r.energy, " occ ", expected, " diff ", r.energy - expected,
            " iterations dusk ", r.iterations, " occ ", field(obj, "iterations"));
    CHECK(r.converged);
    // measured (dusk - occ): HF |diff| <= 6.6e-8, PBE -1.4e-7, B3LYP +1.4e-6. The B3LYP offset is inside occ's own
    // grid noise for this molecule (its default and fine grids differ by 3.3e-6 for B3LYP, 1.3e-6 for PBE; dusk levels
    // 3..5 agree to 2e-7), so it is attributed to occ's grid and the DFT tolerance is 3e-6.
    // I2 PBE: +3.8e-5, same order as the spread of dusk's own grid levels 2..5 for it (6e-5), HF at the same geometry agrees
    // to 1.5e-7, so the cause is not the ECP; asserted at 1e-4
    // A comparison of bite with libecpint's sources suggested libecpint (occ) deviates by 1e-6..1e-5 for off-centre s/p and more for d: not seen here, the
    // measured |dusk - occ| is <= 6.6e-8 (HF, I2 state 1.5e-7). The tolerance stays at 1e-6 because occ is not the judge
    // (ORCA is, see the three-way test) and a tighter assertion would tie the test to libecpint's constants.
    CHECK(std::abs(r.energy - expected) < (method == "hf" ? 1e-6 : name == "i2" ? 1e-4 : 3e-6));
    ++checked;
  }
  return checked;
}

// fast: HI, AgH, RbH (8 of the 18 entries); the whole set is in the slow case
TEST_CASE("ecp: occ reference energies, HI AgH RbH def2-SVP (RHF exact and RI-JK), PBE and B3LYP for HI") {
  const int n = compare_occ_ecp("occ_ecp.json", [](const std::string& name) { return name == "hi" || name == "agh" || name == "rbh"; });
  CHECK(n == 8);
}
TEST_CASE("slow-ecp: occ reference energies, HI AgH RbH AuH I2 CH3I ICl RbCl def2-SVP (RHF exact and RI-JK), PBE and B3LYP for HI") {
  const int n = compare_occ_ecp("occ_ecp.json", [](const std::string&) { return true; });
  CHECK(n == 18);
}

// Three-way: dusk (bite ECP) against ORCA (tools\orca_ecp.py: RHF def2-SVP, ORCA's Def2-ECP, NoRI NoCOSX
// VeryTightSCF, orbital basis and ECP verified identical to data/basis by that script) and occ (exact four-centre
// HF through the MP2 path), all exact integrals. DUSK_THREEWAY_OUT=<file> makes the test write dusk's numbers
// (read by tools\make_threeway.py, which writes tests/ref/ecp_threeway.json).
static void three_way(const std::vector<const char*>& names) {
  const std::string orca = slurp(ref_dir() / "orca_ecp.json"), occ = slurp(ref_dir() / "occ_ecp.json");
  const char* outp = std::getenv("DUSK_THREEWAY_OUT");
  std::ofstream out;
  if (outp) out.open(outp);
  for (const char* name : names) {
    // the ORCA object of this case: from "name" to the next "name"
    const std::size_t a = orca.find(std::string("\"name\": \"") + name + "\"");
    REQUIRE(a != std::string::npos);
    const std::string oo = orca.substr(a, orca.find("\"input\"", a) - a) + orca.substr(orca.find("\"energy\"", a), 80);
    const double e_orca = std::stod(field(oo, "energy"));
    const Molecule mol = read_xyz(ref_dir() / "geom" / (std::string(name) + ".xyz"));
    Options o = hf_opts();
    double t_ecp = 0;
    const bool has_ecp = std::string(name) != "water";
    const Result r = run_ecp(mol, "def2-svp", o, "", &t_ecp);
    CAPTURE(name);
    CHECK(r.converged);
    // occ exact entry (none for water here: it is in occ_hf.json)
    double e_occ = std::nan("");
    for (std::size_t b = occ.find("\"name\": \"") ; b != std::string::npos; b = occ.find("\"name\": \"", b + 1)) {
      const std::size_t e = occ.find("\"iterations\"", b);
      const std::string ob = occ.substr(b, e - b);
      if (field("{" + ob, "name") == name && field("{" + ob, "method") == "hf" && field("{" + ob, "df_basis") == "null")
        e_occ = std::stod(field("{" + ob, "energy"));
    }
    double e_i2_state = std::nan("");
    if (std::string(name) == "i2") {
      double ground;
      e_i2_state = run_i2_state(mol, "def2-svp", o, "", &ground).energy;  // the state occ converged to
    }
    MESSAGE(name, ": dusk ", r.energy, " ORCA ", e_orca, " (dusk - ORCA ", r.energy - e_orca, ") occ ", e_occ, " (dusk - occ ",
            std::isnan(e_i2_state) ? r.energy - e_occ : e_i2_state - e_occ, std::string(std::isnan(e_i2_state) ? "" : ", occ is in the excited RHF state"), ") ECP matrix ", t_ecp, " s");
    if (out)
      out << name << " " << std::setprecision(14) << r.energy << " " << r.iterations << " " << t_ecp << " " << e_i2_state << "\n";
    // Reference supported by the evidence: ORCA. Measured |dusk - ORCA| <= 7.9e-9 Eh for all eight ECP molecules (I2 ground
    // state 6.5e-10, ICl 4e-10, AuH 7.9e-9, AgH 4.8e-9) and 3.4e-10 for the water control; occ (libecpint) differs from both by
    // up to 6.6e-8 (1.5e-7 for the I2 excited state). ORCA is the judge: asserted at 5e-8 (ECP) and 1e-8 (water).
    CHECK(std::abs(r.energy - e_orca) < (has_ecp ? 5e-8 : 1e-8));
  }
}

TEST_CASE("ecp: three-way dusk / ORCA / occ, exact RHF def2-SVP (water as no-ECP control), HI and AgH") {
  three_way({"water", "hi", "agh"});
}
TEST_CASE("slow-ecp: three-way dusk / ORCA / occ, exact RHF def2-SVP, all molecules and iodobenzene") {
  three_way({"water", "hi", "agh", "rbh", "auh", "i2", "ch3i", "icl", "rbcl", "iodobenzene"});
}

TEST_CASE("ecp: core Hamiltonian is symmetric, electron count is Z - ncore - charge") {
  for (int charge : {0, 1}) {
    Molecule m = hi();
    m.charge = charge;
    m.multiplicity = charge ? 2 : 1;
    SCF scf(m, load_basis(m, "def2-svp"), hf_opts(charge != 0));
    scf.set_ecp(load_ecp(m, "def2-svp"));
    REQUIRE(scf.ecp().size() == 1);
    CHECK(scf.molecule().ncore == std::vector<int>{28, 0});
    CHECK(scf.molecule().nelectrons() == 53 + 1 - 28 - charge);
    const Matrix& H = scf.core_hamiltonian();
    double asym = 0;
    for (std::size_t i = 0; i < H.rows; ++i)
      for (std::size_t j = 0; j < i; ++j) asym = std::max(asym, std::abs(H(i, j) - H(j, i)));
    CHECK(asym == 0.0);  // bite's ECP is exactly symmetric and the other terms are symmetric to rounding
    const Result r = scf.run();
    CHECK(r.wfn.nalpha + r.wfn.nbeta == 53 + 1 - 28 - charge);
    CHECK(r.converged);
    const auto U = bite::ecp(scf.basis(), scf.ecp());
    double usym = 0, unorm = 0;
    for (std::size_t i = 0; i < H.rows; ++i)
      for (std::size_t j = 0; j < H.rows; ++j) usym = std::max(usym, std::abs(U[i * H.rows + j] - U[j * H.rows + i])), unorm = std::max(unorm, std::abs(U[i * H.rows + j]));
    CHECK(usym == 0.0);
    CHECK(unorm > 1e-3);
    // nuclear repulsion between z_eff charges
    CHECK(r.components.at("nuclear") == doctest::Approx(25.0 * 1.0 / (1.609 * bite::bohr_per_angstrom)).epsilon(1e-12));
  }
}

TEST_CASE("ecp: energy is invariant under rotation and translation (HI, CH3I)") {
  for (const Molecule& m : {hi(), ch3i()}) {
    const Result a = run_ecp(m, "def2-svp", hf_opts());
    const Result b = run_ecp(rotated(m), "def2-svp", hf_opts());
    REQUIRE(a.converged);
    REQUIRE(b.converged);
    MESSAGE(m.atoms.size(), " atoms: ", a.energy, " rotated - original ", b.energy - a.energy);
    CHECK(std::abs(b.energy - a.energy) < 1e-8);
  }
}

TEST_CASE("ecp: a molecule without ECP atoms is bit-identical with an ECP basis name given") {
  const Molecule m = water();
  SCF plain(m, load_basis(m, "def2-svp"), hf_opts());
  SCF with(m, load_basis(m, "def2-svp"), hf_opts());
  with.set_ecp(load_ecp(m, "def2-svp"));
  CHECK(with.ecp().empty());
  CHECK(with.molecule().ncore.empty());
  CHECK(std::memcmp(plain.core_hamiltonian().a.data(), with.core_hamiltonian().a.data(),
                    plain.core_hamiltonian().a.size() * sizeof(double)) == 0);
  CHECK(plain.run().energy == with.run().energy);
}

TEST_CASE("ecp: electric field and point charge give the same energy created before or after set_ecp (HI)") {
  const Molecule m = hi();
  const auto basis = load_basis(m, "def2-svp");
  const auto ecp = load_ecp(m, "def2-svp");
  const std::array<double, 3> field = {0.0, 0.0, 0.01};
  const std::vector<bite::PointCharge> charges = {{0.5, {0.5, 0.0, 6.0}}};
  for (int kind = 0; kind < 2; ++kind) {
    double e[2];
    for (int before = 0; before < 2; ++before) {
      SCF scf(m, basis, hf_opts());
      auto make = [&] { return kind == 0 ? electric_field(scf, field, {0, 0, 0}) : point_charges(scf, charges); };
      if (before) scf.add_perturbation(make());
      scf.set_ecp(ecp);
      if (!before) scf.add_perturbation(make());
      const Result r = scf.run();
      REQUIRE(r.converged);
      e[before] = r.energy;
    }
    CAPTURE(kind);
    CHECK(std::abs(e[0] - e[1]) < 1e-12);
  }
}

TEST_CASE("ecp: UHF doublets of the I and Ag atoms converge (SAD guess with ECP and valence occupations)") {
  for (int Z : {53, 47}) {
    Molecule m = make_mol({{Z, {0, 0, 0}}}, 0, 2);
    const Result r = run_ecp(m, "def2-svp", hf_opts(true));
    CAPTURE(Z);
    MESSAGE("Z = ", Z, ": E = ", r.energy, " in ", r.iterations, " iterations");
    CHECK(r.converged);
    CHECK(r.wfn.nalpha - r.wfn.nbeta == 1);
    CHECK(r.energy < 0);
  }
}

TEST_CASE("ecp: the RKS grid integrates the valence density of HI to the valence electron number") {
  const Molecule m = hi();
  const auto basis = load_basis(m, "def2-svp");
  SCF scf(m, basis, hf_opts());
  scf.set_ecp(load_ecp(m, "def2-svp"));
  const Result r = scf.run();
  REQUIRE(r.converged);
  for (int level : {3, 5}) {
    dft::XC xc(scf.molecule(), basis, "lda", level, 0);  // true Z for the grid radii
    std::vector<Matrix> V;
    xc.evaluate({r.wfn.D[0]}, V);
    MESSAGE("level ", level, ": ", xc.grid().size(), " points, N - 26 = ", xc.electrons() - 26);
    CHECK(std::abs(xc.electrons() - 26) < (level == 3 ? 1e-5 : 1e-7));
  }
}

TEST_CASE("ecp: DFT grid exists for every element up to Og, none beyond") {
  for (int Z = 1; Z <= 118; ++Z) {
    Molecule m = make_mol({{Z, {0, 0, 0}}});
    for (int level : {1, 3}) {
      const dft::Grid g = dft::make_grid(m, level);
      double s = 0;
      for (std::size_t i = 0; i < g.size(); ++i) {
        const double r2 = g.xyz[3 * i] * g.xyz[3 * i] + g.xyz[3 * i + 1] * g.xyz[3 * i + 1] + g.xyz[3 * i + 2] * g.xyz[3 * i + 2];
        s += g.w[i] * std::exp(-r2);
      }
      CAPTURE(Z);
      CAPTURE(level);
      CHECK(std::abs(s / std::pow(std::numbers::pi, 1.5) - 1) < (level == 1 ? 1e-3 : 1e-5));
    }
  }
  CHECK_THROWS_AS(dft::make_grid(make_mol({{119, {0, 0, 0}}}), 3), std::invalid_argument);
}

TEST_CASE("ecp: Molden output has the [Pseudo] section with z_eff, [Atoms] keeps Z") {
  const Molecule m = hi();
  const auto basis = load_basis(m, "def2-svp");
  SCF scf(m, basis, hf_opts());
  scf.set_ecp(load_ecp(m, "def2-svp"));
  const Result r = scf.run();
  const auto file = testing_dusk::temp_dir() / "dusk_test_ecp.molden";
  write_molden(file, scf.molecule(), basis, r.wfn);
  const std::string t = slurp(file);
  std::filesystem::remove(file);
  CHECK(t.find("[Pseudo]\nI 1 25\n") != std::string::npos);
  CHECK(t.find("I 1 53 ") != std::string::npos);
  CHECK(t.find("H 2 1 ") != std::string::npos);
}

TEST_CASE("ecp: set_ecp rejects bad centres; the C interface attaches an ECP by basis name") {
  const Molecule m = hi();
  SCF scf(m, load_basis(m, "def2-svp"), hf_opts());
  auto c = load_ecp(m, "def2-svp");
  c[0].atom = 5;
  CHECK_THROWS_AS(scf.set_ecp(c), std::invalid_argument);
  c[0].atom = 0;
  c[0].potential.ncore = 60;
  CHECK_THROWS_AS(scf.set_ecp(c), std::invalid_argument);
  c[0].potential.ncore = 28;
  c.push_back(c[0]);
  CHECK_THROWS_AS(scf.set_ecp(c), std::invalid_argument);

  const int Z[2] = {53, 1};
  const double xyz[6] = {0, 0, 0, 0, 0, 1.609 * bite::bohr_per_angstrom};
  dusk_scf* h = dusk_create(2, Z, xyz, 0, 1, "def2-svp", nullptr);
  REQUIRE(h != nullptr);
  CHECK(dusk_set_ecp(h, "def2-svp") == 1);
  dusk_options o;
  dusk_options_default(&o);
  o.verbosity = 0;
  dusk_set_options(h, &o);
  dusk_result res;
  res.struct_size = sizeof res;
  CHECK(dusk_run(h, &res) == 0);
  dusk_destroy(h);
  Options oc;
  oc.verbosity = 0;
  const Result r = run_ecp(m, "def2-svp", oc);
  CHECK(std::abs(res.energy - r.energy) < 1e-9);
  CHECK(dusk_set_ecp(nullptr, "def2-svp") < 0);
}

// ---------------------------------------------------------------------------------------------------------------
// Data: tests/ref/ecp_roundtrip.txt is written from occ's JSON by `python -I tools\convert_occ_basis.py --golden`;
// the bundled Gaussian94 files, read by bite's readers, must give the same numbers.
TEST_CASE("ecp: bundled def2 files round-trip against occ's JSON (exponents, coefficients, ncore)") {
  const auto golden = ref_dir() / "ecp_roundtrip.txt";
  REQUIRE(std::filesystem::exists(golden));
  std::istringstream in(slurp(golden));
  std::string tok;
  bite::BasisSet bs;
  bite::EcpSet es;
  int elements = 0, shells = 0, blocks = 0;
  while (in >> tok) {
    REQUIRE(tok == "BASIS");
    std::string name;
    int Z, ncore, lmax, nsh, nblk;
    in >> name >> Z >> ncore >> lmax >> nsh >> nblk;
    const auto dir = std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis";
    bs = bite::load_gaussian94(dir / (name + ".gbs"));
    es = bite::load_gaussian94_ecp(dir / (name + ".gbs"));
    REQUIRE(bs.has_element(Z));
    REQUIRE(es.has_element(Z));
    const auto& p = es.potential(Z);
    CHECK(p.ncore == ncore);
    CHECK(p.lmax == lmax);
    const auto sh = bs.shells(Z);
    REQUIRE(sh.size() == (std::size_t)nsh);
    for (int s = 0; s < nsh; ++s) {
      int l, np;
      in >> tok >> l >> np;
      REQUIRE(tok == "SHELL");
      CHECK(sh[s].l == l);
      REQUIRE(sh[s].exponents.size() == (std::size_t)np);
      for (int k = 0; k < np; ++k) {
        double e, c;
        in >> e >> c;
        CHECK(sh[s].exponents[k] == e);
        CHECK(sh[s].coefficients[k] == c);
      }
      ++shells;
    }
    // blocks: the local part first, then l = 0 .. lmax-1
    for (int bI = 0; bI < nblk; ++bI) {
      int nterms;
      in >> tok >> nterms;
      REQUIRE(tok == "BLOCK");
      const auto& terms = bI == 0 ? p.local : p.semilocal[bI - 1];
      REQUIRE(terms.size() == (std::size_t)nterms);
      for (const auto& t : terms) {
        int pw;
        double e, c;
        in >> pw >> e >> c;
        CHECK(t.power == pw);
        CHECK(t.exponent == e);
        CHECK(t.coefficient == c);
      }
      ++blocks;
    }
    ++elements;
  }
  MESSAGE("elements ", elements, ", shells ", shells, ", ECP blocks ", blocks, " compared");
  CHECK(elements >= 12);
}

TEST_CASE("ecp: every element Rb..Rn has an orbital basis and an ECP in def2-svp, def2-tzvp, def2-qzvpp, and a JK fit") {
  const auto dir = std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis";
  for (const char* name : {"def2-svp", "def2-tzvp", "def2-qzvpp"}) {
    const auto bs = bite::load_gaussian94(dir / (std::string(name) + ".gbs"));
    const auto es = bite::load_gaussian94_ecp(dir / (std::string(name) + ".gbs"));
    for (int Z = 37; Z <= 86; ++Z) {
      CAPTURE(name);
      CAPTURE(Z);
      CHECK(bs.has_element(Z));
      CHECK(es.has_element(Z));
      if (es.has_element(Z)) CHECK(es.potential(Z).ncore > 0);
    }
    for (int Z = 1; Z <= 36; ++Z) CHECK(!es.has_element(Z));
  }
  const auto fit = bite::load_gaussian94(dir / "def2-universal-jkfit.gbs");
  for (int Z = 1; Z <= 86; ++Z) CHECK(fit.has_element(Z));
}

TEST_CASE("ecp: HF/def2-qzvpp against pyscf 2.11 (water, AgH, I2)") {
  const std::vector<std::pair<Molecule, double>> cases = {
      {make_mol({{8, {0, 0, 0.11779}}, {1, {0, 0.755453, -0.471161}}, {1, {0, -0.755453, -0.471161}}}), -76.066702733},
      {agh(), -146.661666008},
      {make_mol({{53, {0, 0, 0}}, {53, {0, 0, 2.666}}}), -593.343228896}};
  for (const auto& [mol, e] : cases) {
    const Result r = run_ecp(mol, "def2-qzvpp", hf_opts());
    CHECK(r.converged);
    CHECK(std::abs(r.energy - e) < 2e-8);
  }
}

// ---------------------------------------------------------------------------------------------------------------
TEST_CASE("slow-ecp: SAD guess for every ECP element Rb..Rn (valence occupations, no fallback)") {
  for (int Z = 37; Z <= 86; ++Z) {
    Molecule m = make_mol({{Z, {0, 0, 0}}});
    auto ecp = load_ecp(m, "def2-svp");
    m.multiplicity = (Z - ecp[0].potential.ncore) % 2 ? 2 : 1;  // the atom is only needed for its counts here
    const auto basis = load_basis(m, "def2-svp");
    SCF scf(m, basis, hf_opts());
    scf.set_ecp(ecp);
    std::vector<int> fallback;
    const auto t0 = std::chrono::steady_clock::now();
    const Matrix D = sad_density(scf.molecule(), basis, hf_opts(), ecp, &fallback);
    const double tr = la::dot(D, scf.overlap());
    CAPTURE(Z);
    MESSAGE("Z = ", Z, " ncore ", ecp[0].potential.ncore, ": tr(DS) = ", tr, ", fallback ", fallback.size(), ", ", seconds_since(t0), " s");
    CHECK(std::abs(tr - (Z - ecp[0].potential.ncore)) < 1e-9);
    CHECK(fallback.empty());
  }
}

TEST_CASE("slow-ecp: ECP matrix wall time (report only): HI, AgH, CH3I, iodobenzene, def2-SVP") {
  struct Case { std::string name; Molecule mol; };
  std::vector<Case> cases = {{"HI", hi()}, {"AgH", agh()}, {"CH3I", ch3i()}, {"iodobenzene", iodobenzene(2.10)}};
  // bite::ecp used to throw "did not converge" for some of these C-I distances (radial quadrature, fixed in BITE PR #40)
  for (double rci : {2.11, 2.12, 2.09, 2.13, 2.08, 2.14, 2.07}) {
    const Molecule m = iodobenzene(rci);
    CAPTURE(rci);
    CHECK_NOTHROW(bite::ecp(load_basis(m, "def2-svp"), load_ecp(m, "def2-svp")));
  }
  for (const auto& c : cases) {
    const auto basis = load_basis(c.mol, "def2-svp");
    const auto ecp = load_ecp(c.mol, "def2-svp");
    bite::ExecOptions e1;
    e1.nthreads = 1;
    auto t0 = std::chrono::steady_clock::now();
    const auto U1 = bite::ecp(basis, ecp, e1);
    const double t1 = seconds_since(t0);
    t0 = std::chrono::steady_clock::now();
    const auto U = bite::ecp(basis, ecp);
    const double tn = seconds_since(t0);
    CHECK(U == U1);  // bit-identical for every thread count
    MESSAGE(c.name, ": nbf = ", basis.nbf(), ", ECP matrix ", t1, " s (1 thread), ", tn, " s (default threads)");
  }
}

TEST_CASE("ecp: occ narrowing cases (I atom UHF, AgI two different ECP centres), RI-JK") {
  const int n = compare_occ_ecp("occ_ecp_narrow.json", [](const std::string& name) { return name == "i_atom" || name == "agi"; });
  CHECK(n == 2);
}
TEST_CASE("slow-ecp: occ narrowing cases (I atom UHF, AgI two different ECP centres, HI + far H2, I2 PBE), RI-JK") {
  const int n = compare_occ_ecp("occ_ecp_narrow.json", [](const std::string& name) {
    return name == "i_atom" || name == "agi" || name == "hi_h2" || name == "i2";
  });
  CHECK(n == 4);
}

// Was a known failure (bite::ecp threw "radial quadrature did not converge with 1024 points" for many pair geometries) until
// bite 9ae8fb1: two HI molecules 10 angstrom apart, two ECP centres, no bond between them.
TEST_CASE("ecp: occ 2 x HI far apart (formerly a known failure: bite::ecp threw)") {
  const int n = compare_occ_ecp("occ_ecp_narrow.json", [](const std::string& name) { return name == "hi_hi"; });
  CHECK(n == 1);
}

// The geometries that used to throw: I-H, I-C and I-I pair distances 2..14 bohr, and iodobenzene with C-I 2.07..2.14 A. Only
// the ECP matrix is built; it must not throw, be symmetric and finite.
TEST_CASE("slow-ecp: ECP matrix does not throw for I-H, I-C, I-I at 2..14 bohr and iodobenzene at C-I 2.07..2.14 A") {
  const double b = bite::bohr_per_angstrom;
  auto try_mol = [&](const std::string& label, const Molecule& m, int& tried, int& failed) {
    ++tried;
    try {
      const bite::Basis basis = load_basis(m, "def2-svp");
      bite::ExecOptions e;
      const std::vector<double> U = bite::ecp(basis, load_ecp(m, "def2-svp"), e);
      const std::size_t n = basis.nbf();
      double asym = 0;
      bool finite = true;
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) asym = std::max(asym, std::abs(U[i * n + j] - U[j * n + i])), finite = finite && std::isfinite(U[i * n + j]);
      CHECK_MESSAGE(finite, label);
      CHECK_MESSAGE(asym < 1e-10, label, " asymmetry ", asym);
    } catch (const std::exception& ex) {
      ++failed;
      CHECK_MESSAGE(false, label, " threw: ", ex.what());
    }
  };
  int tried = 0, failed = 0;
  for (double r = 2.0; r <= 14.0 + 1e-9; r += 0.5) {
    const double a = r / b;
    try_mol("I-H " + std::to_string(r), make_mol({{53, {0, 0, 0}}, {1, {0, 0, a}}}), tried, failed);
    try_mol("I-C " + std::to_string(r), make_mol({{53, {0, 0, 0}}, {6, {0, 0, a}}}), tried, failed);
    try_mol("I-I " + std::to_string(r), make_mol({{53, {0, 0, 0}}, {53, {0, 0, a}}}), tried, failed);
  }
  for (int k = 7; k <= 14; ++k) try_mol("iodobenzene C-I " + std::to_string(2.0 + 0.01 * k), iodobenzene(2.0 + 0.01 * k), tried, failed);
  MESSAGE("ECP matrices built: ", tried, ", threw: ", failed);
}
