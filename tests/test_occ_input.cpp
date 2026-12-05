// dusk::read_occ_input (include/dusk/occ_input.hpp): occ's TOML input into dusk::Input. Every key the reader takes,
// the TOML subset, the messages for malformed and unsupported input, and whole jobs against the same calculation
// set up through the API. The inputs are written for these tests (none is copied from occ).
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "dusk/occ_input.hpp"

using namespace dusk;

namespace {

const std::filesystem::path kGeom = std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom";

Input parse(const std::string& text, std::vector<std::string>* notes = nullptr) { return parse_occ_input(text, kGeom, notes); }

// the message the reader refuses `text` with; "" if it does not
std::string refusal(const std::string& text) {
  try {
    parse(text);
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

bool has(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }
bool any_has(const std::vector<std::string>& notes, const std::string& part) {
  for (const std::string& n : notes)
    if (has(n, part)) return true;
  return false;
}

const std::string kWater = "[scf]\ninput = \"water.xyz\"\nbasis = \"sto-3g\"\n";

}  // namespace

TEST_CASE("input: occ toml - every supported key reaches dusk::Input") {
  std::vector<std::string> notes;
  const Input in = parse("threads = 2\n"
                         "verbosity = \"silent\"\n"
                         "[scf]\n"
                         "input = \"water.xyz\"\n"
                         "method = \"B3LYP\"\n"
                         "basis = \"def2-SVP\"\n"
                         "df-basis = \"def2-universal-jkfit\"\n"
                         "spherical = true\n"
                         "charge = 1\n"
                         "multiplicity = 2\n"
                         "unrestricted = true\n"
                         "integral_precision = 1e-13\n"
                         "driver = \"energy\"\n",
                         &notes);
  CHECK(notes.empty());
  CHECK(in.options.threads == 2);
  CHECK(in.options.verbosity == 0);
  CHECK(in.options.method == "b3lyp");
  CHECK(in.options.reference == Reference::Unrestricted);
  CHECK(in.options.integral_threshold == 1e-13);
  CHECK(in.charge == 1);
  CHECK(in.multiplicity == 2);
  // geometry: tests/ref/geom/water.xyz in bohr
  REQUIRE(in.atomic_numbers == std::vector<int>{8, 1, 1});
  REQUIRE(in.positions.size() == 3);
  CHECK(in.positions[1][1] == doctest::Approx(0.755453 * bite::bohr_per_angstrom).epsilon(1e-14));
  CHECK(in.positions[0][2] == doctest::Approx(0.117790 * bite::bohr_per_angstrom).epsilon(1e-14));
  // basis and auxiliary basis are DUSK's files of those names
  const Molecule mol = molecule(in);
  CHECK(basis(in, in.basis).nbf() == load_basis(mol, "def2-svp").nbf());
  CHECK(basis(in, in.aux_basis).nbf() == load_basis(mol, "def2-universal-jkfit").nbf());
  CHECK(in.basis.normalization == BasisNormalization::Unit);
  CHECK(in.ecp.empty());

  SUBCASE("defaults are occ's where DUSK has the setting") {
    const Input d = parse(kWater);
    CHECK(d.options.method == "hf");  // occ: rhf
    CHECK(d.options.reference == Reference::Restricted);
    CHECK(d.charge == 0);
    CHECK(d.multiplicity == 1);
    CHECK(d.aux_basis.empty());
    CHECK(d.options.integral_threshold == Options().integral_threshold);  // 1e-12 in both programs
    CHECK(d.options.threads == Options().threads);
    CHECK(d.options.verbosity == Options().verbosity);
  }
  SUBCASE("method names") {
    CHECK(parse(kWater + "method = \"hf\"\n").options.method == "hf");
    CHECK(parse(kWater + "method = \"rhf\"\n").options.reference == Reference::Restricted);
    const Input u = parse(kWater + "method = \"UHF\"\n");
    CHECK(u.options.method == "hf");
    CHECK(u.options.reference == Reference::Unrestricted);
    CHECK(parse(kWater + "method = \"pbe\"\nunrestricted = true\n").options.reference == Reference::Unrestricted);
    CHECK(parse(kWater + "method = \"gga_x_pbe,gga_c_pbe\"\n").options.method == "gga_x_pbe,gga_c_pbe");
  }
  SUBCASE("a multiplicity above 1 implies an unrestricted run, with a note") {
    std::vector<std::string> n;
    const Input r = parse("[scf]\ninput = \"ch3.xyz\"\nbasis = \"sto-3g\"\nmultiplicity = 2\n", &n);
    CHECK(r.options.reference == Reference::Unrestricted);
    CHECK(r.multiplicity == 2);
    CHECK(any_has(n, "run as unrestricted"));
  }
  SUBCASE("verbosity levels") {
    CHECK(parse("verbosity = \"minimal\"\n" + kWater).options.verbosity == 0);
    CHECK(parse("verbosity = \"normal\"\n" + kWater).options.verbosity == 1);
    CHECK(parse("verbosity = \"verbose\"\n" + kWater).options.verbosity == 2);
    CHECK(parse("verbosity = \"Debug\"\n" + kWater).options.verbosity == 2);
    std::vector<std::string> n;
    CHECK(parse("verbosity = \"chatty\"\n" + kWater, &n).options.verbosity == 1);
    CHECK(any_has(n, "taken as normal"));
  }
  SUBCASE("geometry_filename is taken as input; a float charge that is whole is a charge") {
    const Input g = parse("[scf]\ngeometry_filename = \"water.xyz\"\nbasis = \"sto-3g\"\ncharge = 2.0\n");
    CHECK(g.atomic_numbers.size() == 3);
    CHECK(g.charge == 2);
  }
  SUBCASE("cartesian functions (occ's default) are the same thing for an s,p basis") {
    CHECK(basis(parse(kWater), parse(kWater).basis).nbf() == 7);
    CHECK(basis(parse(kWater + "spherical = false\n"), parse(kWater).basis).nbf() == 7);
  }
  SUBCASE("basis_set_directory and a basis given as a file") {
    const std::string dir = (std::filesystem::path(DUSK_TEST_DIR).parent_path() / "data" / "basis").generic_string();
    const Input a = parse("[scf]\ninput = \"water.xyz\"\nbasis = \"STO-3G\"\nbasis_set_directory = '" + dir + "'\n");
    const Input b = parse("[scf]\ninput = \"water.xyz\"\nbasis = \"" + dir + "/sto-3g.gbs\"\n");
    CHECK(a.basis.elements.at(8).size() == b.basis.elements.at(8).size());
    CHECK(a.basis.elements.at(8)[0].exponents == parse(kWater).basis.elements.at(8)[0].exponents);
  }
  SUBCASE("the ECP of the basis file is applied, as occ does") {
    std::vector<std::string> n;
    const Input hi = parse("[scf]\ninput = \"hi.xyz\"\nbasis = \"def2-svp\"\nspherical = true\n", &n);
    REQUIRE(hi.ecp.count(53) == 1);
    CHECK(hi.ecp.count(1) == 0);
    CHECK(hi.ecp.at(53).ncore == 28);
    CHECK(!hi.ecp.at(53).local.empty());
    CHECK(!hi.ecp.at(53).semilocal.empty());
    CHECK(any_has(n, "ECP of basis 'def2-svp' on I (28 core electrons)"));
  }
  SUBCASE("keys without a counterpart that do not change the energy are ignored and reported") {
    std::vector<std::string> n;
    const Input i = parse(kWater + "output = [\"json\", \"fchk\"]\nchelpg = \"q.txt\"\nuse_direct_df_kernels = true\n"
                                   "dft_grid_max_angular = 590\ndft_grid_min_angular = 110\ndft_grid_radial_precision = 1e-12\n"
                                   "dft_grid_reduce_light_elements = false\nri-basis = \"def2-svp-rifit\"\nopt_max_iterations = 50\n"
                                   "lbfgs_memory = 5\nneb_images = 7\noptimizer = \"lbfgs\"\nxdm_a1 = 0.6\nxdm = false\n"
                                   "solvent_name = \"\"\norbital_smearing_sigma = 0.0\npoint_charge_file = \"\"\nfrequencies = false\n",
                          &n);
    CHECK(i.options.method == "hf");
    CHECK(n.size() == 13);  // one per ignored key; the keys set to their "off" value need no note
    for (const char* key : {"scf.output", "scf.chelpg", "scf.use_direct_df_kernels", "scf.dft_grid_max_angular", "scf.ri-basis",
                            "scf.opt_max_iterations", "scf.lbfgs_memory", "scf.neb_images", "scf.optimizer", "scf.xdm_a1"}) {
      CAPTURE(key);
      CHECK(any_has(n, std::string(key) + " ignored"));
    }
  }
}

TEST_CASE("input: occ toml - the TOML subset of the reader") {
  // comments, blank lines, CRLF, literal strings, escapes, quoted and dotted keys, digit separators, signs,
  // multi-line arrays with a trailing comma, spaces around table names
  std::vector<std::string> notes;
  const Input in = parse("# a comment\r\n"
                         "\r\n"
                         "threads = 1_0   # ten\r\n"
                         "scf.charge = +1\r\n"
                         "\"scf\".\"multiplicity\" = 2\r\n"
                         "[ scf ]   # the table\r\n"
                         "  input = 'water.xyz'\r\n"
                         "basis=\"sto-3g\"\r\n"
                         "method = \"p\\be\"\r\n"
                         "integral_precision = 1.0E-13\r\n"
                         "unrestricted = true\r\n"
                         "output = [\r\n"
                         "  \"json\",   # first\r\n"
                         "  'fchk',\r\n"
                         "]\r\n",
                         &notes);
  CHECK(in.options.threads == 10);
  CHECK(in.charge == 1);
  CHECK(in.multiplicity == 2);
  CHECK(in.options.method == "p\be");  // \b is a TOML escape; the name is refused later, by the SCF
  CHECK(in.options.integral_threshold == 1e-13);
  CHECK(in.atomic_numbers.size() == 3);
  CHECK(notes.size() == 1);
  // a UTF-8 byte-order mark (written by editors on Windows) is skipped
  CHECK(parse("\xEF\xBB\xBFthreads = 3\n" + kWater).options.threads == 3);
  CHECK(parse(kWater + "integral_precision = 1\n").options.integral_threshold == 1.0);  // an integer where a float is read
  CHECK(parse(kWater + "integral_precision = 5e-11").options.integral_threshold == 5e-11);  // no line end at the end

  // what the reader does not parse is named, with the line
  CHECK(has(refusal(kWater + "method = \"\"\"hf\"\"\"\n"), "occ input:4: multi-line strings are not supported"));
  CHECK(has(refusal(kWater + "grid = { level = 3 }\n"), "occ input:4: inline tables ({ ... }) are not supported"));
  CHECK(has(refusal(kWater + "[[scf.job]]\n"), "occ input:4: arrays of tables ([[name]]) are not supported"));
  CHECK(has(refusal(kWater + "date = 2026-12-01\n"), "occ input:4: '2026-12-01': dates and times are not supported"));
  CHECK(has(refusal(kWater + "threads = 0x10\n"), "hexadecimal, octal and binary numbers are not supported"));
  CHECK(has(refusal(kWater + "basis_set_directory = \"C:\\Users\"\n"), "the escape '\\U' is not supported in a string"));
  // malformed TOML
  CHECK(has(refusal(kWater + "method = hf\n"), "occ input:4: 'hf' is not a TOML value (a string needs quotes)"));
  CHECK(has(refusal(kWater + "method = \"hf\n"), "occ input:4: a string is not closed"));
  CHECK(has(refusal(kWater + "method \"hf\"\n"), "occ input:4: expected '=' after the key 'method'"));
  CHECK(has(refusal(kWater + "method = \n"), "occ input:4: expected a value"));
  CHECK(has(refusal(kWater + "= \"hf\"\n"), "occ input:4: expected a key"));
  CHECK(has(refusal(kWater + "method = \"hf\" \"uhf\"\n"), "occ input:4: unexpected text after the value: '\"uhf\"'"));
  CHECK(has(refusal(kWater + "output = [\"json\"\n"), "an array is not closed"));
  CHECK(has(refusal(kWater + "output = [\"json\" \"fchk\"]\n"), "occ input:4: expected ',' or ']' in an array"));
  CHECK(has(refusal(kWater + "charge = 1_\n"), "an underscore in a number stands between two digits"));
  CHECK(has(refusal(kWater + "charge = 1.2.3\n"), "'1.2.3' is not a TOML value"));
  CHECK(has(refusal(kWater + "charge = 99999999999999999999\n"), "the integer '99999999999999999999' is out of range"));
  CHECK(has(refusal("[scf\ninput = \"water.xyz\"\n"), "occ input:1: expected ']' after the table name"));
  CHECK(has(refusal(kWater + "basis = \"def2-svp\"\n"), "occ input:4: the key 'scf.basis' is set twice"));
  CHECK(has(refusal(kWater + "[scf]\n"), "occ input:4: table [scf] is defined twice"));
}

TEST_CASE("input: occ toml - malformed and unsupported input is refused with line and key") {
  // structure
  CHECK(has(refusal("threads = 2\n"), "occ input: no [scf] table"));
  CHECK(has(refusal("[scf]\nbasis = \"sto-3g\"\n"), "occ input:1: 'scf.input' (the XYZ geometry file) is missing"));
  CHECK(has(refusal(kWater + "[pair]\nmodel = \"ce-b3lyp\"\n"), "occ input:4: table [pair] is an occ table DUSK does not run: only [scf] is read"));
  CHECK(has(refusal(kWater + "[dft]\n"), "occ input:4: table [dft] is not a table of an occ input"));
  CHECK(has(refusal(kWater + "grid.level = 3\n"), "table [scf.grid] is not a table of an occ input"));
  // unknown keys: a typo must not run a different calculation
  CHECK(has(refusal(kWater + "mehtod = \"pbe\"\n"), "occ input:4: unknown key 'scf.mehtod'"));
  CHECK(has(refusal(kWater + "solvent = \"water\"\n"), "occ input:4: unknown key 'scf.solvent'"));
  CHECK(has(refusal("method = \"pbe\"\n" + kWater), "occ input:1: unknown top-level key 'method'"));
  // value types
  CHECK(has(refusal(kWater + "charge = \"1\"\n"), "occ input:4: 'scf.charge' must be a number, got a string"));
  CHECK(has(refusal(kWater + "charge = 0.5\n"), "occ input:4: 'scf.charge' must be a whole number"));
  CHECK(has(refusal(kWater + "multiplicity = 1.0\n"), "occ input:4: 'scf.multiplicity' must be an integer, got a float"));
  CHECK(has(refusal(kWater + "multiplicity = 0\n"), "'scf.multiplicity' (2S + 1) must be at least 1, got 0"));
  CHECK(has(refusal(kWater + "unrestricted = 1\n"), "occ input:4: 'scf.unrestricted' must be a boolean, got an integer"));
  CHECK(has(refusal(kWater + "spherical = \"true\"\n"), "'scf.spherical' must be a boolean, got a string"));
  CHECK(has(refusal(kWater + "method = [\"hf\"]\n"), "'scf.method' must be a string, got an array"));
  CHECK(has(refusal(kWater + "integral_precision = -1e-12\n"), "'scf.integral_precision' must be a positive number"));
  CHECK(has(refusal(kWater + "integral_precision = nan\n"), "'scf.integral_precision' must be a positive number"));
  CHECK(has(refusal("threads = -1\n" + kWater), "occ input:1: 'threads' must be 0 (OpenMP default) or a thread count, got -1"));
  CHECK(has(refusal("threads = \"all\"\n" + kWater), "'threads' must be an integer, got a string"));
  CHECK(has(refusal("verbosity = 2\n" + kWater), "'verbosity' must be a string, got an integer"));
  // files
  CHECK(has(refusal("[scf]\ninput = \"nothing.xyz\"\nbasis = \"sto-3g\"\n"), "occ input:2: geometry file "));
  CHECK(has(refusal("[scf]\ninput = \"nothing.xyz\"\nbasis = \"sto-3g\"\n"), "nothing.xyz not found"));
  CHECK(has(refusal("[scf]\ninput = \"water.cif\"\nbasis = \"sto-3g\"\n"), "geometry file 'water.cif': only XYZ files (.xyz) are read"));
  CHECK(has(refusal("[scf]\ninput = \"water.xyz\"\ngeometry_filename = \"water.xyz\"\n"), "both name the geometry file"));
  CHECK(has(refusal("[scf]\ninput = \"water.xyz\"\nbasis = \"no-such-basis\"\n"), "occ input:3: basis 'no-such-basis' not found: no file "));
  CHECK(has(refusal("[scf]\ninput = \"water.xyz\"\n"), "basis '3-21G' not found"));  // occ's default basis is not bundled
  CHECK(has(refusal(kWater + "df-basis = \"no-such-aux\"\n"), "occ input:4: basis 'no-such-aux' not found"));
  CHECK(has(refusal(kWater + "basis_set_directory = \"no-such-directory\"\n"), "is not a directory"));
  CHECK(has(refusal("[scf]\ninput = \"hi.xyz\"\nbasis = \"cc-pvdz\"\nspherical = true\n"), "has no shells for element I"));  // cc-pVDZ ends at Kr
  // cartesian d functions: occ's default, not available here
  CHECK(has(refusal("[scf]\ninput = \"water.xyz\"\nbasis = \"def2-svp\"\n"),
            "occ input:3: basis 'def2-svp' has d or higher shells and the input asks for cartesian functions"));
  CHECK(has(refusal("[scf]\ninput = \"water.xyz\"\nbasis = \"def2-svp\"\nspherical = false\n"), "occ input:4: basis 'def2-svp' has d or higher"));
  CHECK(refusal(kWater + "spherical = true\ndf-basis = \"def2-universal-jkfit\"\n").empty());
  CHECK(has(refusal(kWater + "df-basis = \"def2-universal-jkfit\"\n"), "basis 'def2-universal-jkfit' has d or higher"));
  // settings that change the model and have no counterpart
  CHECK(has(refusal(kWater + "driver = \"opt\"\n"), "occ input:4: scf.driver = \"opt\" is not supported"));
  CHECK(has(refusal(kWater + "solvent_name = \"water\"\n"), "occ input:4: scf.solvent_name is not supported: DUSK has no solvent model"));
  CHECK(has(refusal(kWater + "xdm = true\n"), "scf.xdm is not supported"));
  CHECK(has(refusal(kWater + "orbital_smearing_sigma = 0.01\n"), "scf.orbital_smearing_sigma is not supported"));
  CHECK(has(refusal(kWater + "point_charge_file = \"charges.txt\"\n"), "scf.point_charge_file is not supported by the reader"));
  CHECK(has(refusal(kWater + "frequencies = true\n"), "scf.frequencies is not supported"));
  CHECK(has(refusal(kWater + "method = \"ghf\"\n"), "occ input:4: scf.method = \"ghf\" is not supported"));
  CHECK(has(refusal(kWater + "method = \"rohf\"\n"), "scf.method = \"rohf\" is not supported"));
  CHECK(has(refusal(kWater + "method = \"mp2\"\n"), "scf.method = \"mp2\" is a correlated method"));
  CHECK(has(refusal(kWater + "method = \"CCSD(T)\"\n"), "scf.method = \"ccsd(t)\" is a correlated method"));
  CHECK(has(refusal(kWater + "method = \"uks\"\n"), "names no functional"));
  CHECK(has(refusal(kWater + "method = \"B2PLYP\"\n"), "scf.method = \"b2plyp\" is a double hybrid"));
  // a functional DUSK does not know passes the reader (Options::method) and is refused when the SCF is set up or run
  const Input unknown = parse(kWater + "method = \"not-a-functional\"\n");
  CHECK_THROWS_AS(make_scf(unknown).run(), std::invalid_argument);
  // read_occ_input: the message starts with the file
  const std::filesystem::path missing = kGeom / "no_such_input.toml";
  CHECK_THROWS_WITH_AS(read_occ_input(missing), ("cannot open " + missing.string()).c_str(), std::runtime_error);
}

TEST_CASE("input: occ toml - a file gives the energy of the same job set up through the API") {
  const std::filesystem::path ref = std::filesystem::path(DUSK_TEST_DIR) / "ref";
  double worst = 0;

  {  // the example file: water, RHF/def2-SVP, RI-JK with def2-universal-jkfit
    std::vector<std::string> notes;
    const Input in = read_occ_input(ref / "occ_input" / "water_rijk.toml", &notes);
    CHECK(notes.size() == 1);  // output = ["json"]
    CHECK(in.options.threads == 2);
    const Result file = make_scf(in).run();

    const Molecule mol = read_xyz(ref / "geom" / "water.xyz");
    Options o;
    o.integral_threshold = 1e-14;
    o.threads = 2;
    o.verbosity = 0;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result api = scf.run();

    REQUIRE(file.converged);
    REQUIRE(api.converged);
    const double dev = file.energy - api.energy;
    MESSAGE("occ toml, water RHF/def2-SVP RI-JK: E(file) = " << doctest::toString(file.energy) << ", E(file) - E(API) = " << dev << " Eh");
    CHECK(std::abs(dev) < 1e-10);
    CHECK(file.iterations == api.iterations);
    CHECK(file.energy == doctest::Approx(-75.96).epsilon(1e-3));  // a water RHF energy, not zero
    worst = std::max(worst, std::abs(dev));
  }
  {  // methyl radical, UHF/STO-3G with exact integrals, multiplicity from the file
    const Input in = parse("verbosity = \"silent\"\n[scf]\ninput = \"ch3.xyz\"\nmethod = \"uhf\"\nbasis = \"sto-3g\"\nmultiplicity = 2\n");
    const Result file = make_scf(in).run();
    const Molecule mol = read_xyz(ref / "geom" / "ch3.xyz", 0, 2);
    Options o;
    o.reference = Reference::Unrestricted;
    o.verbosity = 0;
    const Result api = SCF(mol, load_basis(mol, "sto-3g"), o).run();
    REQUIRE(file.converged);
    REQUIRE(api.converged);
    const double dev = file.energy - api.energy;
    MESSAGE("occ toml, CH3 UHF/STO-3G: E(file) - E(API) = " << dev << " Eh");
    CHECK(std::abs(dev) < 1e-10);
    worst = std::max(worst, std::abs(dev));
  }
  {  // water, PBE/STO-3G: the functional name goes through
    const Input in = parse("verbosity = \"silent\"\n" + kWater + "method = \"pbe\"\n");
    const Result file = make_scf(in).run();
    const Molecule mol = read_xyz(ref / "geom" / "water.xyz");
    Options o;
    o.method = "pbe";
    o.verbosity = 0;
    const Result api = SCF(mol, load_basis(mol, "sto-3g"), o).run();
    REQUIRE(file.converged);
    REQUIRE(api.converged);
    const double dev = file.energy - api.energy;
    MESSAGE("occ toml, water PBE/STO-3G: E(file) - E(API) = " << dev << " Eh");
    CHECK(std::abs(dev) < 1e-10);
    CHECK(file.components.at("xc") != 0.0);
    worst = std::max(worst, std::abs(dev));
  }
  MESSAGE("occ toml, largest |E(file) - E(API)| = " << worst << " Eh");
}
