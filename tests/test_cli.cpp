// dusk_cli under ctest (suite "cli"): the driver is run as a child process on key=value input, its JSON is read back and
// compared with the C++ API on the same molecule and options (<= 1e-10), and the error paths are checked for exit code
// and message. The full 783-check sweep against references is tools/check_dusk_cli.py (not run by ctest).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>
#if !defined(_WIN32)
#include <sys/wait.h>
#endif

#include "doctest.h"

#include "common.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/ecp.hpp"
#include "dusk/hessian.hpp"
#include "dusk/mp2.hpp"
#include "dusk/opt.hpp"
#include "dusk/scf.hpp"
#include "dusk/symmetry.hpp"
#include "dusk/uff.hpp"

using namespace dusk;
using namespace testing_dusk;

#ifdef DUSK_CLI_EXE  // set by tests/CMakeLists.txt when dusk_cli is built

namespace {

constexpr double kTol = 1e-10;

std::string geom_water() { return std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz"; }

struct Run {
  int exit = -1;
  std::string json, screen;
};

// runs dusk_cli with the given arguments (each quoted) and returns the exit code, the JSON it wrote and the screen; without a tag no out=
Run cli(const std::vector<std::string>& args, const std::string& tag) {
  static int counter = 0;
  const std::string out = (temp_dir() / (tag + std::to_string(counter++) + ".json")).string();
  std::string cmd = std::string("\"") + DUSK_CLI_EXE + "\"";
  for (const auto& a : args) cmd += " \"" + a + "\"";
  if (!tag.empty()) cmd += " \"out=" + out + "\"";
  cmd += " threads=1 > " + (temp_dir() / "stdout.txt").string() + " 2>&1";
#if defined(_WIN32)
  cmd = "\"" + cmd + "\"";
#endif
  int st = std::system(cmd.c_str());
#if !defined(_WIN32)
  st = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#endif
  Run r;
  r.exit = st;
  std::ostringstream json, screen;
  json << std::ifstream(out).rdbuf();
  screen << std::ifstream(temp_dir() / "stdout.txt").rdbuf();
  r.json = json.str(), r.screen = screen.str();
  return r;
}

// the n numbers following `"key": [`/`"key": ` (first occurrence at or after `from`, which is searched for first)
std::vector<double> numbers(const std::string& j, const std::string& from, const std::string& key, int n) {
  std::size_t p = from.empty() ? 0 : j.find(from);
  REQUIRE(p != std::string::npos);
  p = j.find("\"" + key + "\"", p);
  REQUIRE(p != std::string::npos);
  p = j.find(':', p) + 1;
  std::vector<double> v;
  while (static_cast<int>(v.size()) < n) {
    while (p < j.size() && !(std::isdigit(static_cast<unsigned char>(j[p])) || j[p] == '-')) ++p;
    REQUIRE(p < j.size());
    char* end = nullptr;
    v.push_back(std::strtod(j.c_str() + p, &end));
    p = static_cast<std::size_t>(end - j.c_str());
  }
  return v;
}

std::vector<std::string> base(const std::string& method, const std::string& basis) {
  return {"xyz=" + geom_water(), "basis=" + basis, "method=" + method, "convergence=tight", "integral_threshold=1e-14"};
}

}  // namespace

TEST_CASE("cli: HF and PBE energies equal the C++ API") {
  const Molecule w = read_xyz(geom_water());
  for (const char* method : {"hf", "pbe"}) {
    Options o = tight();
    o.method = method;
    o.threads = 1;
    const Result r = run(w, "sto-3g", o);
    REQUIRE(r.converged);
    const Run c = cli(base(method, "sto-3g"), "e");
    CHECK(c.exit == 0);
    CHECK(c.json.find("\"error\"") == std::string::npos);
    CHECK(std::abs(numbers(c.json, "\"scf\"", "energy", 1)[0] - r.energy) < kTol);
  }
}

TEST_CASE("cli: symmetry=auto gives the energy of symmetry=off on the symmetrised coordinates (water, benzene)") {
  const std::vector<std::pair<std::string, std::string>> cases{
      {"4", "3\n\nO 0 0 0.1178\nH 0 0.7555 -0.4712\nH 0 -0.7555 -0.4712\n"},
      {"24", "12\n\nC 1.39 0 0\nH 2.47 0 0\nC 0.695 1.2038 0\nH 1.235 2.1391 0\nC -0.695 1.2038 0\n"
             "H -1.235 2.1391 0\nC -1.39 0 0\nH -2.47 0 0\nC -0.695 -1.2038 0\nH -1.235 -2.1391 0\n"
             "C 0.695 -1.2038 0\nH 1.235 -2.1391 0\n"}};
  for (const auto& [order, text] : cases) {
    CAPTURE(order);
    const std::string raw = (temp_dir() / ("sym" + order + ".xyz")).string();
    const std::string exact = (temp_dir() / ("sym" + order + "x.xyz")).string();
    std::ofstream(raw) << text;
    Molecule m = read_xyz(raw);
    CHECK(find_symmetry(m, 1e-3).size() == static_cast<std::size_t>(std::stoi(order)));
    {
      std::ofstream f(exact);
      f.precision(17);
      f << m.atoms.size() << "\n\n";
      for (const auto& a : m.atoms)
        f << bite::element_symbol(a.Z) << ' ' << a.position[0] / bite::bohr_per_angstrom << ' ' << a.position[1] / bite::bohr_per_angstrom << ' '
          << a.position[2] / bite::bohr_per_angstrom << "\n";
    }
    auto args = [](const std::string& xyz) {
      return std::vector<std::string>{"xyz=" + xyz, "basis=def2-svp", "convergence=tight", "integral_threshold=1e-14"};
    };
    const Run off = cli(args(exact), "so");
    auto a = args(raw);
    a.push_back("symmetry=auto");
    const Run on = cli(a, "sa");
    REQUIRE(off.exit == 0);
    REQUIRE(on.exit == 0);
    CHECK(off.json.find("symmetry_order") == std::string::npos);
    CHECK(numbers(on.json, "\"scf\"", "symmetry_order", 1)[0] == std::stoi(order));
    const double d = std::abs(numbers(on.json, "\"scf\"", "energy", 1)[0] - numbers(off.json, "\"scf\"", "energy", 1)[0]);
    MESSAGE("order " << order << " |dE| " << d);
    CHECK(d < 1e-9);
  }
  auto bad = base("hf", "sto-3g");
  bad.push_back("symmetry_tolerance=0.01");
  CHECK(cli(bad, "sb").exit == 2);
}

TEST_CASE("cli: X2C key changes the energy exactly as Options::relativity does") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  const double e_nr = run(w, "sto-3g", o).energy;
  o.relativity = Relativity::X2C;
  const Result r = run(w, "sto-3g", o);
  REQUIRE(r.converged);
  REQUIRE(std::abs(r.energy - e_nr) > 1e-6);  // the key must matter
  auto args = base("hf", "sto-3g");
  args.push_back("relativity=x2c");
  const Run c = cli(args, "x2c");
  CHECK(c.exit == 0);
  CHECK(std::abs(numbers(c.json, "\"scf\"", "energy", 1)[0] - r.energy) < kTol);
}

TEST_CASE("cli: gradient equals SCF::gradient") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  SCF scf(w, load_basis(w, "sto-3g"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const Matrix g = scf.gradient(r);
  auto args = base("hf", "sto-3g");
  args.push_back("gradient=true");
  const Run c = cli(args, "grad");
  CHECK(c.exit == 0);
  const std::size_t from = c.json.rfind("\"gradient\": [[");
  REQUIRE(from != std::string::npos);
  const std::vector<double> gv = numbers(c.json.substr(from), "", "gradient", static_cast<int>(3 * w.atoms.size()));
  for (std::size_t a = 0; a < w.atoms.size(); ++a)
    for (int k = 0; k < 3; ++k) CHECK(std::abs(gv[3 * a + k] - g(a, k)) < kTol);
}

TEST_CASE("cli: task=opt gives the minimum of dusk::optimize") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  const OptResult r = optimize(w, "sto-3g", o);
  REQUIRE(r.converged);
  REQUIRE(r.evaluations > 2);  // the start is not the minimum: the key must matter
  auto args = base("hf", "sto-3g");
  args.push_back("task=opt");
  const Run c = cli(args, "opt");
  CHECK(c.exit == 0);
  CHECK(c.json.find("\"converged\": true", c.json.find("\"optimization\"")) != std::string::npos);
  CHECK(static_cast<int>(numbers(c.json, "\"optimization\"", "evaluations", 1)[0]) == r.evaluations);
  CHECK(std::abs(numbers(c.json, "\"optimization\"", "energy", 1)[0] - r.energy) < kTol);
  CHECK(std::abs(numbers(c.json, "\"scf\"", "energy", 1)[0] - r.energy) < kTol);  // the SCF runs at the minimum
  const std::vector<double> xyz = numbers(c.json, "\"optimization\"", "final_geometry", static_cast<int>(3 * w.atoms.size()));
  for (std::size_t a = 0; a < w.atoms.size(); ++a)
    for (int k = 0; k < 3; ++k) CHECK(std::abs(xyz[3 * a + k] * bite::bohr_per_angstrom - r.molecule.atoms[a].position[k]) < 1e-8);
}

TEST_CASE("cli: method=uff optimises with the force field and refuses what needs a wavefunction") {
  const Molecule w = read_xyz(geom_water());
  const OptResult r = optimize_uff(w, parse_bonds("1-2, 1-3"));
  for (const bool given : {true, false}) {
    std::vector<std::string> args = {"xyz=" + geom_water(), "method=uff", "task=opt"};
    if (given) args.push_back("bonds=1-2:1, 1-3:1");
    const Run c = cli(args, "uff");
    CHECK(c.exit == 0);
    CHECK(c.json.find("\"scf\"") == std::string::npos);
    CHECK(std::abs(numbers(c.json, "\"optimization\"", "energy", 1)[0] - r.energy) < kTol);
    CHECK(static_cast<int>(numbers(c.json, "\"optimization\"", "evaluations", 1)[0]) == r.evaluations);
  }
  const std::vector<std::pair<std::string, std::string>> refused = {{"task=energy", "it needs task=opt, not task=energy"}, {"task=opt+freq", "it needs task=opt, not task=opt+freq"},
                                                                    {"molden=x.molden", "'molden' is not for method=uff"}, {"bonds=1-2:1, 1-9:1", "bond 1-9 needs two different atoms from 1 to 3"}};
  for (const auto& [key, message] : refused) {
    CAPTURE(key);
    std::vector<std::string> args = {"xyz=" + geom_water(), "method=uff", key};
    if (key.rfind("task", 0) != 0) args.push_back("task=opt");
    const Run c = cli(args, "uffno");
    CHECK(c.exit == 2);
    CHECK(c.json.find(message) != std::string::npos);
  }
}

TEST_CASE("cli: task=freq and task=opt+freq give dusk::hessian_fd's frequencies and thermochemistry") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  const HessianResult h = hessian_fd(w, "sto-3g", o);
  const Frequencies f = frequencies(h.molecule, h.hessian);
  const Thermo t = thermo(h.molecule, f, h.energy, 400.0, 101325.0, 2);
  auto args = base("hf", "sto-3g");
  args.push_back("task=freq");
  args.push_back("freq_temperature=400");
  args.push_back("freq_symmetry=2");
  const Run c = cli(args, "freq");
  CHECK(c.exit == 0);
  CHECK(static_cast<int>(numbers(c.json, "\"frequencies\"", "evaluations", 1)[0]) == 19);
  const std::vector<double> nu = numbers(c.json, "\"imaginary\"", "frequencies", 3);  // after the object key
  // the reference SCF of dusk_cli starts from the orbitals of its own SCF, the API's from the guess: same minimum,
  // differences at the level of the SCF convergence
  for (int k = 0; k < 3; ++k) CHECK(std::abs(nu[k] - f.frequencies[k]) < 1e-3);
  CHECK(std::abs(numbers(c.json, "\"thermo\"", "zpe", 1)[0] - t.zpe) < 1e-8);
  CHECK(std::abs(numbers(c.json, "\"thermo\"", "g", 1)[0] - t.g) < 1e-8);
  CHECK(std::abs(numbers(c.json, "\"thermo\"", "temperature", 1)[0] - 400.0) < kTol);
  CHECK(c.json.find("\"symmetry_detected\": false") != std::string::npos);  // freq_symmetry=2 given
  // opt+freq: the frequencies at the minimum of task=opt, all real
  auto a2 = base("hf", "sto-3g");
  a2.push_back("task=opt+freq");
  a2.push_back("opt_convergence=tight");
  a2.push_back("freq_qrrho=true");
  a2.push_back("freq_qrrho_enthalpy=yes");
  a2.push_back("freq_qrrho_bav=molecule");
  const Run c2 = cli(a2, "optfreq");
  CHECK(c2.exit == 0);
  CHECK(c2.json.find("\"converged\": true", c2.json.find("\"optimization\"")) != std::string::npos);
  CHECK(numbers(c2.json, "\"frequencies\"", "imaginary", 1)[0] == 0);
  CHECK(std::abs(numbers(c2.json, "\"frequencies\"", "energy", 1)[0] - numbers(c2.json, "\"optimization\"", "energy", 1)[0]) < 1e-9);
  // freq_symmetry=auto (the default) finds C2v's 2 at the minimum; quasi-RRHO as dusk::thermo of the printed geometry,
  // masses and frequencies
  CHECK(numbers(c2.json, "\"thermo\"", "symmetry_number", 1)[0] == 2);
  CHECK(c2.json.find("\"symmetry_detected\": true") != std::string::npos);
  CHECK(c2.json.find("\"qrrho_entropy\": true") != std::string::npos);
  CHECK(c2.json.find("\"qrrho_enthalpy\": true") != std::string::npos);
  {
    const std::vector<double> g2 = numbers(c2.json, "\"optimization\"", "final_geometry", 9);
    Molecule m2 = w;
    for (std::size_t a = 0; a < 3; ++a)
      for (int k = 0; k < 3; ++k) m2.atoms[a].position[k] = g2[3 * a + k] * bite::bohr_per_angstrom;
    Frequencies f2;
    f2.frequencies = numbers(c2.json, "\"imaginary\"", "frequencies", 3);
    f2.masses = numbers(c2.json, "\"reduced_masses\"", "masses", 3);
    ThermoOptions q;
    q.qrrho_entropy = q.qrrho_enthalpy = true;
    q.qrrho_bav = 0;
    const Thermo t2 = thermo(m2, f2, numbers(c2.json, "\"thermo\"", "energy", 1)[0], q);
    CHECK(t2.symmetry_number == 2);
    CHECK(std::abs(numbers(c2.json, "\"thermo\"", "s_vib", 1)[0] - t2.s_vib) < 1e-14);
    CHECK(std::abs(numbers(c2.json, "\"thermo\"", "e_vib", 1)[0] - t2.e_vib) < 1e-12);
    CHECK(std::abs(numbers(c2.json, "\"thermo\"", "g", 1)[0] - t2.g) < 1e-10);
    CHECK(std::abs(numbers(c2.json, "\"thermo\"", "qrrho_bav", 1)[0] - t2.qrrho_bav) < 1e-12 * t2.qrrho_bav);
  }
  // a saddle point (planar NH3): the imaginary mode is reported negative, counted, warned about on stderr
  const std::string planar = (temp_dir() / "nh3_planar.xyz").string();
  std::ofstream(planar) << "4\n\nN 0 0 0\nH 0 1.0 0\nH 0.866025403784 -0.5 0\nH -0.866025403784 -0.5 0\n";
  auto a5 = base("hf", "sto-3g");
  for (auto& a : a5)
    if (a.rfind("xyz=", 0) == 0) a = "xyz=" + planar;
  a5.push_back("task=freq");
  const Run c5 = cli(a5, "freqsaddle");
  CHECK(c5.exit == 0);
  CHECK(numbers(c5.json, "\"frequencies\"", "imaginary", 1)[0] == 1);
  CHECK(numbers(c5.json, "\"imaginary\"", "frequencies", 1)[0] < 0);
  std::ifstream so(temp_dir() / "stdout.txt");
  const std::string out5((std::istreambuf_iterator<char>(so)), std::istreambuf_iterator<char>());
  CHECK(out5.find("warning: 1 imaginary frequency") != std::string::npos);
  // refused: freq_ keys without the task, a field
  auto a3 = base("hf", "sto-3g");
  a3.push_back("freq_step=0.01");
  CHECK(cli(a3, "freqkey").exit == 2);
  auto a4 = base("hf", "sto-3g");
  a4.push_back("task=freq");
  a4.push_back("field=0,0,0.01");
  CHECK(cli(a4, "freqfield").exit == 2);
  for (const char* bad : {"freq_symmetry=0", "freq_symmetry=two", "freq_qrrho_bav=-1", "freq_qrrho_freq0=0",
                          "freq_symmetry_tolerance=0"}) {
    auto a6 = base("hf", "sto-3g");
    a6.push_back("task=freq");
    a6.push_back(bad);
    CHECK_MESSAGE(cli(a6, "freqbad").exit == 2, bad);
  }
}

TEST_CASE("cli: task=saddle+freq writes the vibrations of the transition state and of its minima into the JSON (NH3 inversion)") {
  const std::string flat = (temp_dir() / "flat.xyz").string();
  std::ofstream(flat) << "4\n\nN 0 0 0.05\nH 1 0 0\nH -0.5 0.866 0\nH -0.5 -0.866 0\n";
  const Run c = cli({"xyz=" + flat, "basis=sto-3g", "task=saddle+freq"}, "saddle");
  REQUIRE(c.exit == 0);
  for (const char* part : {"\"minima\"", "\"transition_states\""}) {
    const int imaginary = numbers(c.json, part, "imaginary", 1)[0];
    CHECK(imaginary == (std::string(part) == "\"minima\"" ? 0 : 1));
    const std::vector<double> nu = numbers(c.json.substr(c.json.find("\"imaginary\"", c.json.find(part))), "", "frequencies", 6);
    CHECK((nu[0] < 0) == (imaginary == 1));
    const double e = numbers(c.json, part, "energy", 1)[0], g = numbers(c.json, part, "g", 1)[0];
    CHECK(g > e);
    CHECK(g < e + 0.1);
  }
}

TEST_CASE("cli: freq_molden writes the vibrations, and with an imaginary one the summary points to it") {
  const std::string flat = (temp_dir() / "flat4.xyz").string(), file = (temp_dir() / "flat4.molden").string();
  std::ofstream(flat) << "4\n\nN 0 0 0\nH 1 0 0\nH -0.5 0.866025 0\nH -0.5 -0.866025 0\n";
  const std::vector<std::string> args = {"xyz=" + flat, "basis=sto-3g", "task=opt+freq", "freq_method=analytic"};
  const Run c = cli(args, "modes"), m = cli({args[0], args[1], args[2], args[3], "freq_molden=" + file}, "modes");
  CHECK(m.exit == 0);
  CHECK(c.screen.find("imaginary frequencies 1, which atoms move: run again with freq_molden=") != std::string::npos);
  CHECK(m.screen.find("imaginary frequencies 1, which atoms move: the first in " + file) != std::string::npos);
  std::ifstream f(file);
  std::string word, line;
  double nu = 0, sum = 0, out_of_plane = 0;
  while (std::getline(f, line) && line != "[FREQ]") {}
  f >> nu;
  CHECK(std::abs(nu - numbers(m.json, "\"imaginary\"", "frequencies", 1)[0]) < 1e-3);
  while (std::getline(f, line) && line != "vibration 1") {}
  for (int i = 0; i < 12; ++i) {  // the inversion: N up, H down
    double d = 0;
    f >> d;
    sum += d * d, out_of_plane += i % 3 == 2 ? d * d : 0;
  }
  CHECK(std::abs(sum - 1) < 1e-6);
  CHECK(out_of_plane > 0.999);
  CHECK(cli({"xyz=" + flat, "basis=sto-3g", "task=saddle+freq", "freq_molden=" + file}, "modes").exit == 2);
  const Run nowhere = cli({args[0], args[1], args[2], args[3], "freq_molden=" + (temp_dir() / "no_such_folder" / "x.molden").string()}, "modes");
  CHECK(nowhere.exit == 2);  // before the calculation, not after it
  CHECK(nowhere.json.find("cannot write freq_molden") != std::string::npos);
}

TEST_CASE("cli: a search that finds nothing says so in the JSON and on the screen, path_files or not") {
  const Run c = cli({"xyz=" + geom_water(), "basis=sto-3g", "task=saddle", "path_max_evaluations=2", "path_files=" + (temp_dir() / "nothing").string()}, "nothing");
  CHECK(c.exit == 1);
  CHECK(c.json.find("\"message\": \"limit of evaluations or minima reached\"") != std::string::npos);
  CHECK(c.screen.find("NOT FOUND: limit of evaluations") != std::string::npos);
  CHECK(c.screen.find("nothing.*") == std::string::npos);
}

TEST_CASE("cli: freq_method=analytic gives dusk::hessian_analytic's frequencies (HF; PBE with D3, D4)") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  SCF scf(w, load_basis(w, "sto-3g"), o);
  const Result r = scf.run();
  const HessianResult h = hessian_analytic(scf, r);
  const Frequencies f = frequencies(h.molecule, h.hessian);
  const Thermo t = thermo(h.molecule, f, h.energy);
  auto args = base("hf", "sto-3g");
  args.push_back("task=freq");
  args.push_back("freq_method=analytic");
  const Run c = cli(args, "freqan");
  CHECK(c.exit == 0);
  CHECK(c.json.find("\"method\": \"analytic\"") != std::string::npos);
  CHECK(static_cast<int>(numbers(c.json, "\"frequencies\"", "evaluations", 1)[0]) == 1);
  CHECK(static_cast<int>(numbers(c.json, "\"frequencies\"", "cphf_iterations", 1)[0]) == h.cphf_iterations);
  const std::vector<double> nu = numbers(c.json, "\"imaginary\"", "frequencies", 3);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(nu[k] - f.frequencies[k]) < 1e-5);
  CHECK(std::abs(numbers(c.json, "\"thermo\"", "g", 1)[0] - t.g) < 1e-9);
  // the finite-difference run of the same input
  auto fd = base("hf", "sto-3g");
  fd.push_back("task=freq");
  const Run cf = cli(fd, "freqfd");
  CHECK(cf.exit == 0);
  CHECK(cf.json.find("\"method\": \"fd\"") != std::string::npos);
  const std::vector<double> nuf = numbers(cf.json, "\"imaginary\"", "frequencies", 3);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(nu[k] - nuf[k]) < 0.1);
  // PBE-D3(BJ), PBE-D4: that Hessian is added by differences of its gradient; the Kohn-Sham part holds the grid fixed
  double dmax = 0;
  for (const char* dispersion : {"dispersion=d3bj", "dispersion=d4"}) {
    auto a = base("pbe", "sto-3g");
    a.push_back("task=freq");
    a.push_back(dispersion);
    a.push_back("grid=4");
    auto b = a;
    a.push_back("freq_method=analytic");
    a.push_back("freq_step=0.002");  // allowed with a dispersion correction
    a.push_back("verbosity=1");
    const Run ca = cli(a, "freqand3"), cb = cli(b, "freqfdd3");
    CHECK(ca.exit == 0);
    CHECK(cb.exit == 0);
    CHECK(ca.screen.find("hessian: reference E") == std::string::npos);  // would be the dispersion energy alone
    const std::vector<double> na = numbers(ca.json, "\"imaginary\"", "frequencies", 3), nb = numbers(cb.json, "\"imaginary\"", "frequencies", 3);
    for (int k = 0; k < 3; ++k) dmax = std::max(dmax, std::abs(na[k] - nb[k]));
    CHECK(std::abs(numbers(ca.json, "\"frequencies\"", "energy", 1)[0] - numbers(cb.json, "\"frequencies\"", "energy", 1)[0]) < 1e-9);
  }
  MESSAGE("PBE-D3(BJ) and PBE-D4/STO-3G water, grid 4: analytic and finite-difference frequencies differ by " << dmax << " cm^-1");
  CHECK(dmax < 0.5);
  // refused: the keys of the other method, and what hessian_analytic refuses (an ROHF reference)
  for (const char* bad : {"freq_cphf_tolerance=1e-8", "freq_method=numeric", "freq_cphf_batch=0", "freq_cphf_block=false", "freq_cphf_max_iterations=5"}) {
    auto a = base("hf", "sto-3g");
    a.push_back("task=freq");
    a.push_back(bad);
    CHECK(cli(a, "freqbad").exit == 2);
  }
  for (const char* bad : {"freq_step=0.01", "freq_cphf_tolerance=0", "freq_cphf_max_iterations=0", "freq_cphf_batch=-1", "reference=rohf"}) {
    auto a = base("hf", "sto-3g");
    a.push_back("task=freq");
    a.push_back("freq_method=analytic");
    a.push_back(bad);
    const Run cr = cli(a, "freqbad");
    CHECK(cr.exit == 2);
    CHECK(cr.json.find("\"error\"") != std::string::npos);
  }
}

TEST_CASE("cli: grid_pruning=on|off|core reaches the grid (on, the default, is the grid of before), also in task=freq") {
  auto energy = [](const Run& r) { return numbers(r.json, "\"scf\"", "energy", 1)[0]; };
  auto freqs = [](const Run& r) { return numbers(r.json, "\"imaginary\"", "frequencies", 3); };
  double e[4];
  const char* keys[4] = {"", "grid_pruning=on", "grid_pruning=off", "grid_pruning=core"};
  for (int k = 0; k < 4; ++k) {
    auto a = base("pbe", "sto-3g");
    if (*keys[k]) a.push_back(keys[k]);
    const Run c = cli(a, "prune");
    REQUIRE(c.exit == 0);
    e[k] = energy(c);
  }
  CHECK(e[0] == e[1]);  // the default is on: the energies of before
  CHECK(std::abs(e[2] - e[1]) > 1e-9);
  {
    const Molecule w = read_xyz(geom_water());
    Options o = tight();
    o.method = "pbe", o.threads = 1;
    for (int k = 2; k < 4; ++k) {
      o.grid_pruning = k == 2 ? GridPruning::Off : GridPruning::Core;
      SCF scf(w, load_basis(w, "sto-3g"), o);
      CHECK(std::abs(scf.run().energy - e[k]) < 1e-10);
    }
  }
  std::vector<double> nu[4];
  double ef[4];
  for (int k = 0; k < 4; ++k) {
    auto a = base("pbe", "sto-3g");
    a.push_back("task=freq");
    a.push_back("freq_method=analytic");
    if (*keys[k]) a.push_back(keys[k]);
    const Run c = cli(a, "prunefreq");
    REQUIRE(c.exit == 0);
    nu[k] = freqs(c), ef[k] = numbers(c.json, "\"frequencies\"", "energy", 1)[0];
  }
  CHECK(nu[0] == nu[1]);  // task=freq keeps the default grid
  CHECK(ef[0] == ef[1]);
  CHECK(std::abs(ef[3] - e[3]) < 1e-9);
  double d = 0;
  for (int k = 0; k < 3; ++k) d = std::max(d, std::abs(nu[1][k] - nu[3][k]));
  MESSAGE("water PBE/STO-3G grid 3: analytic frequencies on the pruned and the core-refined grid differ by " << d << " cm^-1");
  CHECK(d > 1e-6);  // measured 1.3e-5: the key reached the grid
  auto light = base("pbe", "sto-3g");
  light.push_back("grid_pruning=light");
  Options o = tight();
  o.method = "pbe", o.threads = 1, o.grid_pruning = GridPruning::Light;
  const Molecule w = read_xyz(geom_water());
  CHECK(std::abs(SCF(w, load_basis(w, "sto-3g"), o).run().energy - energy(cli(light, "prunelight"))) < 1e-10);
  auto bad = base("pbe", "sto-3g");
  bad.push_back("grid_pruning=maybe");
  CHECK(cli(bad, "prunebad").exit == 2);
}

TEST_CASE("cli: grids= sets DFT grid, pruning and COSX grid together; single keys go on from there") {
  auto energy = [](const Run& r) { return numbers(r.json, "\"scf\"", "energy", 1)[0]; };
  auto e = [&](std::vector<std::string> keys, const char* name) {
    auto a = base("pbe", "sto-3g");
    a.insert(a.end(), keys.begin(), keys.end());
    const Run r = cli(a, name);
    REQUIRE(r.exit == 0);
    return energy(r);
  };
  const double one = e({"grids=DuskGrid1"}, "grids1"), two = e({"grids=duskgrid2"}, "grids2"), three = e({"grids=DuskGrid3"}, "grids3");
  CHECK(one == e({"grid=1", "grid_pruning=light"}, "grids1k"));
  CHECK(two == e({"grid=3", "grid_pruning=light"}, "grids2k"));
  CHECK(three == e({"grid=4", "grid_pruning=light"}, "grids3k"));
  CHECK(e({"grids=DuskGridClassic"}, "gridsc") == e({}, "gridsd"));
  CHECK(e({"grids=DuskGrid1", "grid=3"}, "grids1g") == two);
  CHECK(one != two);
  Options o;
  set_grids(o, "DuskGrid3");
  CHECK(o.cosx_grid_level == 3);
  set_grids(o, "DuskGridClassic");
  CHECK((o.grid_level == Options().grid_level && o.cosx_grid_level == Options().cosx_grid_level && o.grid_pruning == Options().grid_pruning));
  CHECK_THROWS_WITH_AS(set_grids(o, "DefGrid2"), doctest::Contains("DuskGrid2"), std::invalid_argument);
  auto bad = base("pbe", "sto-3g");
  bad.push_back("grids=fine");
  CHECK(cli(bad, "gridsbad").exit == 2);
}

TEST_CASE("cli: an ECP (HI, def2-SVP: ecp = auto) and VV10 (wB97X-V water) equal the C++ API in energy and gradient (<= 1e-12)") {
  struct Case {
    const char* name;
    std::string xyz, basis, method;
    bool ecp;
  };
  const std::string hi = std::string(DUSK_TEST_DIR) + "/ref/geom/hi.xyz";
  for (const Case& c : {Case{"HI HF with its ECP", hi, "def2-svp", "hf", true}, Case{"HI PBE with its ECP", hi, "def2-svp", "pbe", true},
                        Case{"water wB97X-V", geom_water(), "def2-svp", "wb97x-v", false}}) {
    CAPTURE(c.name);
    const Molecule m = read_xyz(c.xyz);
    Options o = tight();
    o.threads = 1;
    o.method = c.method;
    SCF scf(m, load_basis(m, c.basis), o);
    if (c.ecp) scf.set_ecp(load_ecp(m, c.basis));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const Matrix g = scf.gradient(r);
    std::vector<std::string> args = {"xyz=" + c.xyz, "basis=" + c.basis, "method=" + c.method, "convergence=tight",
                                     "integral_threshold=1e-14", "gradient=true"};
    const Run cl = cli(args, "ecpvv");
    CHECK(cl.exit == 0);
    CHECK(cl.json.find("\"error\"") == std::string::npos);
    const double e = numbers(cl.json, "\"scf\"", "energy", 1)[0];
    const std::size_t from = cl.json.rfind("\"gradient\": [[");
    REQUIRE(from != std::string::npos);
    const std::vector<double> gv = numbers(cl.json.substr(from), "", "gradient", static_cast<int>(3 * m.atoms.size()));
    double dg = 0;
    for (std::size_t a = 0; a < m.atoms.size(); ++a)
      for (int k = 0; k < 3; ++k) dg = std::max(dg, std::abs(gv[3 * a + k] - g(a, k)));
    MESSAGE(std::string(c.name), ": E - C++ ", e - r.energy, ", max gradient deviation ", dg);
    CHECK(std::abs(e - r.energy) < 1e-12);
    CHECK(dg < 1e-12);
    if (c.ecp) {  // the ECP is in effect in the cli: without it the def2-SVP iodine basis is refused (too few functions for the full atom)
      auto none = args;
      none.push_back("ecp=none");
      const Run cn = cli(none, "ecpnone");
      CHECK(cn.exit == 2);
    }
  }
}

TEST_CASE("cli: df-mp2 and df-ccsd densities equal the library's") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.threads = 1;
  SCF scf(w, load_basis(w, "sto-3g"), o);
  const Result r = scf.run();
  const bite::Basis aux = load_basis(w, "def2-svp-rifit");
  const MP2Result m = mp2(scf, r, {.relaxed = true, .aux_basis = &aux});
  const DFCorrelationResult d = df_correlation(scf, r, {.aux_basis = &aux, .ccsd = true, .density = true});
  const std::vector<double> m1 = bite::multipole(scf.basis(), {0, 0, 0}, 1);
  const auto dip = [&](const std::array<Matrix, 2>& D) {  // nuclear plus electronic dipole about the origin, atomic units
    const std::size_t n2 = D[0].a.size();
    std::array<double, 3> mu{};
    for (int k = 0; k < 3; ++k) {
      for (std::size_t j = 0; j < n2; ++j) mu[k] -= (D[0].a[j] + D[1].a[j]) * m1[k * n2 + j];
      for (std::size_t a = 0; a < w.atoms.size(); ++a) mu[k] += scf.molecule().z_eff(a) * scf.molecule().atoms[a].position[k];
    }
    return mu;
  };
  auto args = base("hf", "sto-3g");
  args.push_back("corr_aux=def2-svp-rifit");
  args.push_back("post=df-mp2,df-ccsd");
  args.push_back("frozen_core=0");
  args.push_back("density=unrelaxed");
  const Run c = cli(args, "dfdens");
  REQUIRE(c.exit == 0);
  CHECK(std::abs(numbers(c.json, "\"df-mp2\"", "e_total", 1)[0] - m.e_total) < 1e-9);
  CHECK(std::abs(numbers(c.json, "\"df-ccsd\"", "e_ccsd", 1)[0] - d.e_ccsd) < 1e-9);
  // the electron counts of the densities are the electrons of water; the CLI's own dipole of the density is compared
  // with the same density from the library through the electron count and trace against the overlap
  const Matrix S = scf.overlap();
  const auto electrons = [&](const std::array<Matrix, 2>& D) {
    double n = 0;
    for (std::size_t k = 0; k < S.a.size(); ++k) n += (D[0].a[k] + D[1].a[k]) * S.a[k];
    return n;
  };
  CHECK(std::abs(numbers(c.json, "\"df-mp2\"", "electrons", 1)[0] - electrons(m.D_unrelaxed)) < 1e-9);
  CHECK(std::abs(numbers(c.json, "\"df-ccsd\"", "electrons", 1)[0] - electrons(d.D)) < 1e-9);
  const std::vector<double> mu = numbers(c.json, "\"df-mp2\"", "dipole", 3);
  const auto cmu = dip(m.D_unrelaxed), cmd = dip(d.D);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(mu[k] - cmu[k]) < 1e-9);
  const std::vector<double> mud = numbers(c.json, "\"df-ccsd\"", "dipole", 3);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(mud[k] - cmd[k]) < 1e-9);
  auto rel = base("hf", "sto-3g");
  rel.push_back("corr_aux=def2-svp-rifit");
  rel.push_back("post=df-mp2");
  rel.push_back("frozen_core=0");
  rel.push_back("density=relaxed");
  const Run cr = cli(rel, "dfrelax");
  REQUIRE(cr.exit == 0);
  const std::vector<double> mur = numbers(cr.json, "\"densities\"", "dipole", 3);
  // the relaxed density differs from the unrelaxed one in the dipole; its electrons are the library's
  CHECK(std::abs(numbers(cr.json, "\"densities\"", "electrons", 1)[0] - electrons(m.D_relaxed)) < 1e-9);
  const auto cmr = dip(m.D_relaxed);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(mur[k] - cmr[k]) < 1e-9);
  CHECK(std::abs(mur[2] - mu[2]) > 1e-6);
  // refused: the density the library cannot give
  for (const char* bad : {"post=df-ccsd(t)", "post=df-ccsd"}) {
    auto a = base("hf", "sto-3g");
    a.push_back("corr_aux=def2-svp-rifit");
    a.push_back(bad);
    a.push_back(std::string(bad) == "post=df-ccsd" ? "density=relaxed" : "density=unrelaxed");
    const Run cb = cli(a, "dfbad");
    CHECK(cb.exit == 2);
  }
}

TEST_CASE("cli: density=relaxed with a double hybrid gives double_hybrid's relaxed density (water B2PLYP)") {
  const Molecule w = read_xyz(geom_water());
  Options o = tight();
  o.method = "b2plyp";
  o.threads = 1;
  SCF scf(w, load_basis(w, "sto-3g"), o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const DoubleHybridResult x = double_hybrid(scf, r, {.relaxed_density = true});
  const std::vector<double> m1 = bite::multipole(scf.basis(), {0, 0, 0}, 1);
  const std::size_t n2 = x.D_relaxed[0].a.size();
  std::array<double, 3> mu{};
  double electrons = 0;
  for (int k = 0; k < 3; ++k) {
    for (std::size_t j = 0; j < n2; ++j) mu[k] -= (x.D_relaxed[0].a[j] + x.D_relaxed[1].a[j]) * m1[k * n2 + j];
    for (std::size_t a = 0; a < w.atoms.size(); ++a) mu[k] += scf.molecule().z_eff(a) * scf.molecule().atoms[a].position[k];
  }
  for (std::size_t j = 0; j < n2; ++j) electrons += (x.D_relaxed[0].a[j] + x.D_relaxed[1].a[j]) * scf.overlap().a[j];
  auto args = base("b2plyp", "sto-3g");
  args.push_back("density=relaxed");
  const Run c = cli(args, "dhrelax");
  REQUIRE(c.exit == 0);
  CHECK(std::abs(numbers(c.json, "\"double_hybrid\"", "e_total", 1)[0] - x.e_total) < kTol);
  CHECK(std::abs(numbers(c.json, "\"double_hybrid\"", "electrons", 1)[0] - electrons) < 1e-9);
  const std::vector<double> mc = numbers(c.json, "\"double_hybrid\"", "dipole", 3);
  for (int k = 0; k < 3; ++k) CHECK(std::abs(mc[k] - mu[k]) < 1e-9);
  // the unrelaxed density (and so density=both) is still refused
  auto un = base("b2plyp", "sto-3g");
  un.push_back("density=unrelaxed");
  const Run cu = cli(un, "dhunrelax");
  CHECK(cu.exit == 2);
  CHECK(cu.json.find("a double hybrid takes no post methods") != std::string::npos);
}

TEST_CASE("cli: hessian_aux_basis fits the products of the stability check and leaves the energy") {
  const std::string n2 = (temp_dir() / "n2_stretched.xyz").string();  // the restricted solution is a saddle point
  std::ofstream(n2) << "2\n\nN 0 0 0\nN 0 0 1.5\n";
  const auto run = [&](const std::vector<std::string>& more) {
    std::vector<std::string> args = {"xyz=" + n2, "method=hf", "basis=def2-svp", "reference=uhf", "jk=cosx", "aux_basis=def2-universal-jkfit"};
    args.insert(args.end(), more.begin(), more.end());
    const Run c = cli(args, "haux");
    REQUIRE(c.exit == 0);
    return numbers(c.json, "", "total_energy", 1)[0];
  };
  const double plain = run({}), exact = run({"stability_check=true"}), fitted = run({"stability_check=true", "hessian_aux_basis=def2-universal-jkfit"});
  CHECK(exact < plain - 0.01);
  CHECK(std::abs(fitted - exact) < 1e-6);
}

TEST_CASE("cli: frozen_core = auto freezes the chemical core and is the default of the post methods") {
  const auto mp2 = [](const std::vector<std::string>& more) {
    auto args = base("hf", "sto-3g");
    args.push_back("post=mp2");
    args.insert(args.end(), more.begin(), more.end());
    const Run c = cli(args, "core");
    REQUIRE(c.exit == 0);
    return std::array{numbers(c.json, "\"mp2\"", "e_corr", 1)[0], numbers(c.json, "\"mp2\"", "frozen_core", 1)[0]};
  };
  const auto def = mp2({}), one = mp2({"frozen_core=1"}), none = mp2({"frozen_core=0"});  // water: the O 1s orbital
  CHECK(def[1] == 1);
  CHECK(def[0] == one[0]);
  CHECK(mp2({"frozen_core=auto"})[0] == one[0]);
  CHECK(none[1] == 0);
  CHECK(none[0] < one[0]);
  auto bad = base("hf", "sto-3g");
  bad.insert(bad.end(), {"post=mp2", "frozen_core=-1"});
  CHECK(cli(bad, "core").exit != 0);
}

TEST_CASE("cli: total_energy is the energy of the last method asked for, dispersion included") {
  const auto total = [](const std::string& method, const std::vector<std::string>& more, const std::string& part, const std::string& key) {
    auto args = base(method, "sto-3g");
    args.insert(args.end(), more.begin(), more.end());
    const Run c = cli(args, "total");
    REQUIRE(c.exit == 0);
    CAPTURE(method);
    CHECK(numbers(c.json, "", "total_energy", 1)[0] == numbers(c.json, part, key, 1)[0]);
  };
  total("hf", {}, "\"scf\"", "energy");
  total("pbe", {"dispersion=d4"}, "", "energy_with_dispersion");
  total("pbe", {"dispersion=d3bj"}, "", "energy_with_dispersion");
  total("b2plyp", {}, "\"double_hybrid\"", "e_total");
  total("hf", {"post=mp2,ccsd(t)"}, "\"ccsd(t)\"", "e_total");
  total("hf", {"post=df-mp2", "corr_aux=autoaux"}, "\"df-mp2\"", "e_total");
  total("hf", {"post=lmp2"}, "\"lmp2\"", "e_total");
  const Run f = cli({"xyz=" + geom_water(), "method=uff", "task=opt"}, "total");
  CHECK(numbers(f.json, "", "total_energy", 1)[0] == numbers(f.json, "\"optimization\"", "energy", 1)[0]);
}

TEST_CASE("cli: with out= the screen has a summary that ends with one clear line, without it the JSON alone") {
  const auto screen = [](std::vector<std::string> args, int exit, const std::string& verdict) {
    args.insert(args.end(), {"basis=sto-3g", "convergence=tight"});
    const Run c = cli(args, "summary");
    CAPTURE(c.screen);
    CHECK(c.exit == exit);
    CHECK(c.screen.size() > verdict.size());
    CHECK(c.screen.substr(c.screen.size() - std::min(c.screen.size(), verdict.size() + 1)) == verdict + "\n");
    return c;
  };
  const std::string water = "xyz=" + geom_water(), flat = (temp_dir() / "flat3.xyz").string();
  std::ofstream(flat) << "4\n\nN 0 0 0\nH 1 0 0\nH -0.5 0.866025 0\nH -0.5 -0.866025 0\n";
  const Run c = screen({water, "method=pbe", "dispersion=d4", "task=opt+freq", "freq_method=analytic"}, 0, "finished normally: this is a minimum");
  const auto shows = [&](const std::string& what, double value, double tolerance) {
    const std::size_t at = c.screen.find("  " + what);
    REQUIRE(at != std::string::npos);
    CHECK(std::abs(std::atof(c.screen.c_str() + at + 24) - value) < tolerance);
  };
  shows("total energy", numbers(c.json, "", "total_energy", 1)[0], 1e-6);
  shows("lowest frequencies", numbers(c.json, "\"imaginary\"", "frequencies", 1)[0], 0.1);
  const std::vector<double> mu = numbers(c.json, "\"scf\"", "dipole", 3);
  shows("dipole moment", 2.541746 * std::sqrt(mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2]), 0.01);
  shows("HOMO and LUMO", 27.211386 * numbers(c.json, "\"scf\"", "alpha", 5)[4], 0.01);
  screen({water}, 0, "finished normally");
  screen({water, "task=opt"}, 0, "finished normally: the structure is optimised");
  screen({water, "task=opt", "post=mp2"}, 0, "finished normally: the structure is optimised with hf, not with mp2");
  screen({water, "task=freq"}, 0, "finished, but the structure is not optimised: the frequencies mean little (task=opt+freq)");
  screen({"xyz=" + flat, "task=opt+freq"}, 0, "finished normally: this is not a minimum but a transition state (one imaginary frequency)");
  screen({water, "max_iterations=2"}, 1, "NOT CONVERGED: the SCF stopped after 2 iterations, do not use these numbers");
  screen({water, "task=opt", "opt_max_steps=1"}, 1, "NOT CONVERGED: the optimisation stopped before the forces were gone (maximum number of steps reached)");
  {  // ROHF has one set of orbital energies: the LUMO is the first empty orbital, not the singly occupied one
    const std::string radical = std::string("xyz=") + DUSK_TEST_DIR + "/ref/geom/ch3.xyz";
    const Run o = screen({radical, "multiplicity=2", "reference=rohf"}, 0, "finished normally");
    const std::vector<double> e = numbers(o.json, "\"scf\"", "alpha", 6);  // CH3: 5 alpha, 4 beta electrons
    double homo = 0, lumo = 0;
    REQUIRE(std::sscanf(o.screen.c_str() + o.screen.find("HOMO and LUMO") + 13, "%lf and %lf", &homo, &lumo) == 2);
    CHECK(std::abs(homo - 27.211386 * e[4]) < 0.01);
    CHECK(std::abs(lumo - 27.211386 * e[5]) < 0.01);
  }
  const std::string atom = (temp_dir() / "atom.xyz").string();
  std::ofstream(atom) << "1\n\nH 0 0 0\n";
  CHECK(screen({"xyz=" + atom, "charge=1"}, 0, "finished normally").screen.find("HOMO") == std::string::npos);  // no electrons
  const Run plain = cli({water, "basis=sto-3g"}, "");
  CHECK(plain.exit == 0);
  CHECK(plain.screen.substr(0, 1) == "{");
  CHECK(plain.screen.find("finished") == std::string::npos);
}

TEST_CASE("cli: error paths give exit code 2 and an error message") {
  {  // unknown key (a typo never changes a calculation)
    auto args = base("hf", "sto-3g");
    args.push_back("convergance=tight");
    const Run c = cli(args, "unk");
    CHECK(c.exit == 2);
    CHECK(c.json.find("unknown key 'convergance'") != std::string::npos);
  }
  {  // refused combination: ROHF has no gradient (X2C, the case here before 2026-12-19, has one now)
    auto args = base("hf", "sto-3g");
    args.push_back("reference=rohf");
    args.push_back("gradient=true");
    const Run c = cli(args, "ref");
    CHECK(c.exit == 2);
    CHECK(c.json.find("\"error\"") != std::string::npos);
  }
  {  // required keys missing
    const Run c = cli({"method=hf"}, "req");
    CHECK(c.exit == 2);
    CHECK(c.json.find("xyz= and basis= are required") != std::string::npos);
  }
  {  // a value that does not parse
    auto args = base("hf", "sto-3g");
    args.push_back("charge=abc");
    const Run c = cli(args, "val");
    CHECK(c.exit == 2);
  }
}

TEST_CASE("cli: task=freq with a field or point charges, and a double hybrid with post, gradient, opt or freq, are refused (R14, R21)") {
  struct Case {
    const char* what;
    std::vector<std::string> extra;
    const char* method;
    const char* message;
  };
  const std::vector<Case> cases = {
      {"freq with a field", {"task=freq", "field=0,0,0.001"}, "hf", "no field or point charges"},
      {"freq with point charges", {"task=freq", "point_charges=2,0.5,3.0,1.0"}, "hf", "no field or point charges"},
      {"double hybrid with post", {"post=mp2"}, "b2plyp", "a double hybrid takes no post methods"},
      {"double hybrid with gradient", {"gradient=true"}, "b2plyp", "a double hybrid takes no post methods"},
      {"double hybrid with opt", {"task=opt"}, "b2plyp", "a double hybrid takes no post methods"},
      {"double hybrid with freq", {"task=freq"}, "b2plyp", "a double hybrid takes no post methods"},
  };
  int n = 0;
  for (const Case& c : cases) {
    CAPTURE(std::string(c.what));
    auto args = base(c.method, "sto-3g");
    args.insert(args.end(), c.extra.begin(), c.extra.end());
    const Run r = cli(args, "refuse" + std::to_string(n++));
    CHECK(r.exit == 2);
    CHECK(r.json.find(c.message) != std::string::npos);
  }
}

TEST_CASE("cli: jk=cosx refuses gradient, task=opt and task=freq with the overlap fit, and freq_method=analytic, before the SCF (no output files)") {
  struct Case {
    const char* what;
    std::vector<std::string> extra;
    const char* message;
  };
  const std::string traj = (temp_dir() / "cosx_refused_traj.xyz").string(), mold = (temp_dir() / "cosx_refused.molden").string();
  const std::vector<Case> cases = {
      {"gradient with the fit", {"jk=cosx", "gradient=true", "molden=" + mold}, "gradient=true with jk=cosx needs cosx_overlap_fit=false"},
      {"opt with the fit", {"jk=cosx", "task=opt", "opt_trajectory=" + traj}, "task=opt with jk=cosx needs cosx_overlap_fit=false"},
      {"freq with the fit", {"jk=cosx", "task=freq", "molden=" + mold}, "task=freq with jk=cosx needs cosx_overlap_fit=false"},
      {"analytic freq without the fit", {"jk=cosx", "cosx_overlap_fit=false", "task=freq", "freq_method=analytic", "molden=" + mold},
       "COSX exchange (jk=cosx) has no analytic Hessian"},
  };
  int n = 0;
  for (const Case& c : cases) {
    CAPTURE(std::string(c.what));
    std::filesystem::remove(traj), std::filesystem::remove(mold);
    auto args = base("hf", "sto-3g");
    args.insert(args.end(), c.extra.begin(), c.extra.end());
    const Run r = cli(args, "cosxrefuse" + std::to_string(n++));
    CHECK(r.exit == 2);
    CHECK(r.json.find(c.message) != std::string::npos);
    CHECK(!std::filesystem::exists(traj));
    CHECK(!std::filesystem::exists(mold));
  }
}

TEST_CASE("cli: jk=cosx task=freq without the overlap fit gives dusk::hessian_fd's frequencies; cosx_grid=1 warns") {
  const Molecule w = read_xyz(geom_water());
  for (int level : {1, 2}) {
    CAPTURE(level);
    Options o = tight();
    o.threads = 1;
    o.jk = JKMethod::COSX;
    o.cosx_overlap_fit = false;
    o.cosx_grid_level = level;  // convergence=tight as base() gives it (dusk_cli then does not tighten further)
    const Frequencies f = [&] {
      const HessianResult h = hessian_fd(w, "sto-3g", o);
      return frequencies(h.molecule, h.hessian);
    }();
    auto args = base("hf", "sto-3g");
    for (const std::string a : {"jk=cosx", "cosx_overlap_fit=false", "task=freq"}) args.push_back(a);
    args.push_back("cosx_grid=" + std::to_string(level));
    const Run c = cli(args, "cosxfreq");
    CHECK(c.exit == 0);
    const std::vector<double> nu = numbers(c.json, "\"imaginary\"", "frequencies", 3);
    for (int k = 0; k < 3; ++k) CHECK(std::abs(nu[k] - f.frequencies[k]) < 1e-3);
    std::ifstream in(temp_dir() / "stdout.txt");
    const std::string out((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    CHECK((out.find("warning: jk=cosx with cosx_grid=1") != std::string::npos) == (level == 1));
  }
}

#endif  // DUSK_CLI_EXE
