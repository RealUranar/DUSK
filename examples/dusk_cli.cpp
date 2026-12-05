// dusk_cli - every calculation of the public headers from the command line, results as one JSON object.
//
//   dusk_cli xyz=water.xyz basis=def2-svp method=b3lyp
//   dusk_cli job.inp threads=8 out=result.json      (job.inp: "key = value" lines, '#' starts a comment)
//
// Every key is listed in docs/user-guide.md, "Command-line driver". An unknown key, a key given twice in one source or
// a value that does not parse is an error: a typo never changes a calculation. Exit code 0 = done, 1 = the SCF did
// not converge (the JSON is still written), 2 = error (the JSON then holds {"error": "..."}).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <bite/drivers.hpp>

#include "dusk/autoaux.hpp"
#include "dusk/cc.hpp"
#include "dusk/d3.hpp"
#include "dusk/d4.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/ecp.hpp"
#include "dusk/eeq.hpp"
#include "dusk/io.hpp"
#include "dusk/local.hpp"
#include "dusk/mp2.hpp"
#include "dusk/mpn.hpp"
#include "dusk/scf.hpp"
#include "dusk/tddft.hpp"
#include "dusk/version.hpp"

namespace {

using Obj = std::vector<std::pair<std::string, std::string>>;  // key -> serialised JSON value, in output order

std::string num(double x) {
  if (!std::isfinite(x)) return "null";
  char b[32];
  std::snprintf(b, sizeof b, "%.17g", x);
  return b;
}
std::string str(const std::string& s) {
  std::string r = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') r += '\\', r += c;
    else if (static_cast<unsigned char>(c) < 0x20) {
      char b[8];
      std::snprintf(b, sizeof b, "\\u%04x", c);
      r += b;
    } else r += c;
  }
  return r + "\"";
}
std::string boolean(bool b) { return b ? "true" : "false"; }
template <class T>
std::string arr(const std::vector<T>& v) {
  std::string r = "[";
  for (std::size_t i = 0; i < v.size(); ++i) r += (i ? ", " : "") + num(static_cast<double>(v[i]));
  return r + "]";
}
std::string arr3(const std::array<double, 3>& v) { return arr(std::vector<double>(v.begin(), v.end())); }
std::string obj(const Obj& o) {
  std::string r = "{";
  for (std::size_t i = 0; i < o.size(); ++i) r += (i ? ", " : "") + str(o[i].first) + ": " + o[i].second;
  return r + "}";
}

// ---- input ----------------------------------------------------------------------------------------------------------

[[noreturn]] void fail(const std::string& m) { throw std::invalid_argument(m); }

std::string trim(const std::string& s) {
  const auto a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
  return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}
std::string lower(std::string s) {
  for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

void add_pair(std::map<std::string, std::string>& kv, const std::string& item, const std::string& where) {
  const auto eq = item.find('=');
  if (eq == std::string::npos) fail(where + ": expected key=value, got '" + item + "'");
  const std::string k = lower(trim(item.substr(0, eq))), v = trim(item.substr(eq + 1));
  if (k.empty()) fail(where + ": empty key in '" + item + "'");
  if (!kv.emplace(k, v).second) fail(where + ": key '" + k + "' given twice");
}

std::map<std::string, std::string> read_input_file(const std::string& path) {
  std::ifstream in(path);
  if (!in) fail("cannot open input file '" + path + "'");
  std::map<std::string, std::string> kv;
  std::string line;
  for (int n = 1; std::getline(in, line); ++n) {
    line = trim(line.substr(0, line.find('#')));
    if (!line.empty()) add_pair(kv, line, path + ":" + std::to_string(n));
  }
  return kv;
}

// Every key is read through Keys, so the ones left over at the end are unknown.
struct Keys {
  std::map<std::string, std::string> kv;
  std::set<std::string> used;
  bool has(const std::string& k) { used.insert(k); return kv.count(k) > 0; }
  std::string s(const std::string& k, const std::string& def = "") { return has(k) ? kv[k] : def; }
  double d(const std::string& k, double def) {
    if (!has(k)) return def;
    std::size_t pos = 0;
    double x = 0;
    try { x = std::stod(kv[k], &pos); } catch (const std::exception&) { pos = 0; }
    if (pos == 0 || pos != kv[k].size() || !std::isfinite(x)) fail(k + "=" + kv[k] + ": not a number");
    return x;
  }
  int i(const std::string& k, int def) {
    const double x = d(k, def);
    if (x != std::floor(x) || std::abs(x) > 1e9) fail(k + "=" + kv[k] + ": not an integer");
    return static_cast<int>(x);
  }
  bool b(const std::string& k, bool def) {
    const std::string v = lower(s(k, def ? "true" : "false"));
    if (v == "true" || v == "1" || v == "yes" || v == "on") return true;
    if (v == "false" || v == "0" || v == "no" || v == "off") return false;
    fail(k + "=" + v + ": not true/false");
  }
  std::string choice(const std::string& k, const std::string& def, const std::vector<std::string>& allowed) {
    const std::string v = lower(s(k, def));
    if (std::find(allowed.begin(), allowed.end(), v) == allowed.end()) {
      std::string a;
      for (const auto& x : allowed) a += (a.empty() ? "" : "|") + x;
      fail(k + "=" + v + ": one of " + a);
    }
    return v;
  }
  std::vector<double> list(const std::string& k) {  // comma/space/semicolon separated numbers
    std::vector<double> r;
    std::string v = s(k);
    std::replace_if(v.begin(), v.end(), [](char c) { return c == ',' || c == ';'; }, ' ');
    std::istringstream is(v);
    std::string t;
    while (is >> t) {
      std::size_t pos = 0;
      double x = 0;
      try { x = std::stod(t, &pos); } catch (const std::exception&) { pos = 0; }
      if (pos != t.size() || !std::isfinite(x)) fail(k + ": '" + t + "' is not a number");
      r.push_back(x);
    }
    return r;
  }
};

// ---- properties -----------------------------------------------------------------------------------------------------

// atom index of every basis function
std::vector<int> bf_atoms(const dusk::Molecule& mol, const bite::Basis& b) {
  std::vector<int> at(b.nbf(), -1);
  for (std::size_t s = 0; s < b.nshell(); ++s) {
    const auto v = b.shell(s);
    int a = v.atom;
    for (std::size_t k = 0; a < 0 && k < mol.atoms.size(); ++k) {
      const auto& p = mol.atoms[k].position;
      if (std::hypot(p[0] - v.center[0], p[1] - v.center[1], p[2] - v.center[2]) < 1e-8) a = static_cast<int>(k);
    }
    for (int f = 0; f < v.nfunc; ++f) at[v.offset + f] = a;
  }
  return at;
}

struct Props {
  const dusk::SCF& scf;
  std::vector<double> m1;  // x, y, z dipole integrals about the origin
  std::vector<int> atom_of;
  explicit Props(const dusk::SCF& s)
      : scf(s), m1(bite::multipole(s.basis(), {0, 0, 0}, 1)), atom_of(bf_atoms(s.molecule(), s.basis())) {}

  // nuclear (z_eff) plus electronic dipole of the total density D, about the origin, atomic units
  std::array<double, 3> dipole(const dusk::Matrix& D) const {
    const std::size_t n2 = D.size();
    std::array<double, 3> mu{};
    for (int c = 0; c < 3; ++c) {
      for (std::size_t k = 0; k < n2; ++k) mu[c] -= D.a[k] * m1[c * n2 + k];
      for (std::size_t a = 0; a < scf.molecule().atoms.size(); ++a)
        mu[c] += scf.molecule().z_eff(a) * scf.molecule().atoms[a].position[c];
    }
    return mu;
  }
  std::vector<double> mulliken(const dusk::Matrix& D) const {
    const auto& mol = scf.molecule();
    const auto& S = scf.overlap();
    const std::size_t n = D.rows;
    std::vector<double> q(mol.atoms.size());
    for (std::size_t a = 0; a < q.size(); ++a) q[a] = mol.z_eff(a);
    for (std::size_t m = 0; m < n; ++m) {
      double ds = 0;
      for (std::size_t k = 0; k < n; ++k) ds += D(m, k) * S(k, m);
      if (atom_of[m] >= 0) q[atom_of[m]] -= ds;
    }
    return q;
  }
  double electrons(const dusk::Matrix& D) const {
    double t = 0;
    for (std::size_t k = 0; k < D.size(); ++k) t += D.a[k] * scf.overlap().a[k];
    return t;
  }
  std::string density(const dusk::Matrix& D) const {
    return obj({{"dipole", arr3(dipole(D))}, {"mulliken_charges", arr(mulliken(D))}, {"electrons", num(electrons(D))}});
  }
  // a density difference: the changes of the dipole, the Mulliken charges and the electron count (no nuclei)
  std::string difference(const dusk::Matrix& D) const {
    const dusk::Matrix zero(D.rows, D.cols);
    std::array<double, 3> mu = dipole(D);
    const std::array<double, 3> mu0 = dipole(zero);
    std::vector<double> q = mulliken(D);
    const std::vector<double> q0 = mulliken(zero);
    for (int c = 0; c < 3; ++c) mu[c] -= mu0[c];
    for (std::size_t a = 0; a < q.size(); ++a) q[a] -= q0[a];
    return obj({{"dipole", arr3(mu)}, {"mulliken_charges", arr(q)}, {"electrons", num(electrons(D))}});
  }
};

dusk::Matrix sum(const std::array<dusk::Matrix, 2>& D) {
  dusk::Matrix t = D[0];
  for (std::size_t k = 0; k < t.size(); ++k) t.a[k] += D[1].a[k];
  return t;
}

// one text file: every density as "density <name> <spin> <nbf>" and nbf rows
struct DensityDump {
  std::ofstream f;
  bool spins = false;
  void matrix(const std::string& name, const char* spin, const dusk::Matrix& M) {
    if (!f.is_open()) return;
    f << "density " << name << ' ' << spin << ' ' << M.rows << '\n';
    char b[32];
    for (std::size_t i = 0; i < M.rows; ++i) {
      for (std::size_t j = 0; j < M.cols; ++j) {
        std::snprintf(b, sizeof b, "%s%.17g", j ? " " : "", M(i, j));
        f << b;
      }
      f << '\n';
    }
  }
  void add(const std::string& name, const std::array<dusk::Matrix, 2>& D) {
    matrix(name, "total", sum(D));
    if (spins) matrix(name, "alpha", D[0]), matrix(name, "beta", D[1]);
  }
};

bite::Basis aux_by_name(const dusk::Molecule& mol, const bite::Basis& orbital, const std::string& name) {
  return lower(name) == "autoaux" ? dusk::auto_aux(mol, orbital) : dusk::load_basis(mol, name);
}

int run(Keys& K) {
  // ---- read every key before computing anything ----
  const std::string out = K.s("out");
  const std::string xyz = K.s("xyz"), basis_name = K.s("basis");
  const int charge = K.i("charge", 0), mult = K.i("multiplicity", 1);
  const std::string units = K.choice("units", "angstrom", {"angstrom", "bohr"});
  const std::string basis_dir = K.s("basis_dir"), ecp_name = K.s("ecp", "auto"), aux_name = K.s("aux_basis", "none");

  dusk::Options o;
  o.verbosity = K.i("verbosity", 0);
  o.method = K.s("method", "hf");
  const std::string ref = K.choice("reference", "rhf", {"rhf", "uhf", "rohf"});
  o.reference = ref == "uhf" ? dusk::Reference::Unrestricted
              : ref == "rohf" ? dusk::Reference::RestrictedOpen : dusk::Reference::Restricted;
  const std::string jk = K.choice("jk", "auto", {"auto", "direct", "stored", "ri"});
  o.jk = jk == "direct" ? dusk::JKMethod::Direct : jk == "stored" ? dusk::JKMethod::Stored
       : jk == "ri" ? dusk::JKMethod::RI : dusk::JKMethod::Auto;
  const std::string guess = K.choice("guess", "sad", {"sad", "core", "smallbasis"});
  o.guess = guess == "core" ? dusk::Guess::Core : guess == "smallbasis" ? dusk::Guess::SmallBasis : dusk::Guess::SAD;
  o.guess_basis = K.s("guess_basis", o.guess_basis);
  const std::string preset = K.choice("convergence", "normal", {"normal", "sloppy", "tight", "nosphera2"});
  if (preset == "sloppy") o.convergence = dusk::Convergence::sloppy();
  if (preset == "tight") o.convergence = dusk::Convergence::tight();
  if (preset == "nosphera2") o.convergence = dusk::Convergence::nosphera2();
  o.convergence.energy = K.d("conv_energy", o.convergence.energy);
  o.convergence.commutator = K.d("conv_commutator", o.convergence.commutator);
  o.convergence.gradient = K.d("conv_gradient", o.convergence.gradient);
  o.convergence.density_rms = K.d("conv_density_rms", o.convergence.density_rms);
  o.convergence.density_max = K.d("conv_density_max", o.convergence.density_max);
  o.max_iterations = K.i("max_iterations", o.max_iterations);
  o.diis_size = K.i("diis_size", o.diis_size);
  o.damping = K.d("damping", o.damping);
  o.level_shift = K.d("level_shift", o.level_shift);
  const std::string so = K.choice("second_order", "auto", {"off", "auto", "on"});
  o.second_order = so == "off" ? dusk::SecondOrder::Off : so == "on" ? dusk::SecondOrder::On : dusk::SecondOrder::Auto;
  o.soscf = K.b("soscf", o.soscf);
  o.stability_check = K.b("stability_check", o.stability_check);
  o.broken_symmetry = K.d("broken_symmetry", o.broken_symmetry);
  o.rescues = K.i("rescues", o.rescues);
  o.integral_threshold = K.d("integral_threshold", o.integral_threshold);
  o.linear_dependence = K.d("linear_dependence", o.linear_dependence);
  o.grid_level = K.i("grid", o.grid_level);
  o.grid_radial_points = K.i("radial_points", o.grid_radial_points);
  o.nl_grid_level = K.i("nl_grid", o.nl_grid_level);
  o.memory_mb = K.d("memory_mb", o.memory_mb);
  o.scratch_dir = K.s("scratch_dir");
  o.threads = K.i("threads", o.threads);
  o.ri_single_precision = K.b("ri_single_precision", o.ri_single_precision);

  const std::string dispersion = K.choice("dispersion", "none", {"none", "d4", "d3bj", "d3zero"});
  const std::string d4_name = K.s("d4_functional", o.method);
  const std::string d3_name = K.s("d3_functional", o.method);
  const bool d3_atm = K.b("d3_atm", false);
  // resolve the dispersion parameters now: an unknown functional must fail before the SCF, not after it
  dusk::D4Parameters d4_params{};
  dusk::D3Parameters d3_params{};
  if (dispersion == "d4") d4_params = dusk::d4_parameters(d4_name);
  if (dispersion == "d3bj" || dispersion == "d3zero") {
    d3_params = dusk::d3_parameters(d3_name, dispersion == "d3bj" ? dusk::D3Damping::bj : dusk::D3Damping::zero);
    if (d3_atm) d3_params.s9 = 1.0;
  }
  const std::vector<double> field = K.list("field");
  const std::vector<double> pc_inline = K.list("point_charges");
  const std::string pc_file = K.s("point_charges_file");
  const bool want_gradient = K.b("gradient", false), grid_response = K.b("grid_response", true);
  const bool want_eeq = K.b("eeq", false);
  const std::string molden = K.s("molden"), density_file = K.s("density_file");

  std::vector<std::string> post;
  {
    std::string v = lower(K.s("post"));
    std::replace(v.begin(), v.end(), ',', ' ');
    std::istringstream is(v);
    for (std::string t; is >> t;) {
      if (t == "ccsd_t") t = "ccsd(t)";
      if (t == "df-ccsd_t") t = "df-ccsd(t)";
      if (t == "lccsd_t") t = "lccsd(t)";
      static const std::set<std::string> known = {"mp2", "mp3", "mp4sdq", "mp4", "ccsd", "ccsd(t)", "df-mp2", "df-ccsd",
                                                  "df-ccsd(t)", "lmp2", "lccsd", "lccsd(t)"};
      if (!known.count(t)) fail("post: unknown method '" + t + "' (mp2 mp3 mp4sdq mp4 ccsd ccsd(t) df-mp2 df-ccsd df-ccsd(t) lmp2 lccsd lccsd(t))");
      post.push_back(t);
    }
  }
  // -1 (not given): no frozen core in post methods, the chemical core in the MP2 part of a double hybrid
  const int frozen_core_in = K.i("frozen_core", -1), frozen_core = std::max(frozen_core_in, 0);
  const std::string dh_aux = K.s("dh_aux", "none");
  const std::string dens = K.choice("density", "none", {"none", "unrelaxed", "relaxed", "both"});
  const bool want_unrelaxed = dens == "unrelaxed" || dens == "both", want_relaxed = dens == "relaxed" || dens == "both";
  const std::string corr_aux = K.s("corr_aux");
  dusk::CCOptions cco;
  cco.frozen_core = frozen_core;
  cco.conv_energy = K.d("cc_conv_energy", cco.conv_energy);
  cco.conv_residual = K.d("cc_conv_residual", cco.conv_residual);
  cco.max_iter = K.i("cc_max_iter", cco.max_iter);
  cco.spin_adapted = K.b("cc_spin_adapted", cco.spin_adapted);
  cco.triples_semicanonical = K.b("triples_invariant", cco.triples_semicanonical);
  dusk::LocalCorrelationOptions lo;
  lo.frozen_core = frozen_core;
  lo.lno_threshold = K.d("lno_threshold", lo.lno_threshold);
  lo.pair_threshold = K.d("pair_threshold", lo.pair_threshold);
  lo.domain_threshold = K.d("domain_threshold", lo.domain_threshold);
  lo.localization = K.choice("localization", "pm", {"pm", "boys"}) == "boys" ? dusk::Localization::Boys
                                                                            : dusk::Localization::PipekMezey;

  // excited states (dusk/tddft.hpp): CIS / TDHF for method=hf
  const std::string td = K.choice("td", "none", {"none", "tda", "rpa"});
  dusk::TDOptions tdo;
  tdo.kind = td == "tda" ? dusk::TDKind::TDA : dusk::TDKind::RPA;
  tdo.nroots = K.i("td_roots", tdo.nroots);
  tdo.triplet = K.choice("td_spin", "singlet", {"singlet", "triplet"}) == "triplet";
  const std::string td_solver = K.choice("td_solver", "auto", {"auto", "dense", "davidson"});
  tdo.solver = td_solver == "dense" ? dusk::TDSolver::Dense : td_solver == "davidson" ? dusk::TDSolver::Davidson
                                                                                     : dusk::TDSolver::Auto;
  tdo.residual = K.d("td_residual", tdo.residual);
  const std::string td_dens = K.choice("td_density", "none", {"none", "unrelaxed", "relaxed", "both"});
  tdo.relaxed = td_dens == "relaxed" || td_dens == "both";

  for (const auto& [k, v] : K.kv)
    if (k.rfind("td_", 0) == 0 && td == "none") fail("'" + k + "' needs td=tda or td=rpa");
  for (const auto& [k, v] : K.kv)
    if (!K.used.count(k)) fail("unknown key '" + k + "' (docs/user-guide.md, \"Command-line driver\", lists every key)");
  if (xyz.empty() || basis_name.empty()) fail("xyz= and basis= are required");
  if (!field.empty() && field.size() != 3) fail("field: three numbers x,y,z (atomic units)");
  if (pc_inline.size() % 4) fail("point_charges: groups of four numbers q,x,y,z");
  if (!corr_aux.empty() && std::none_of(post.begin(), post.end(), [](const std::string& t) { return t[0] == 'd' || t[0] == 'l'; }))
    fail("corr_aux is used by df-* and l* methods only");
  if (corr_aux.empty() && std::any_of(post.begin(), post.end(), [](const std::string& t) { return t[0] == 'd'; }))
    fail("df-* methods need corr_aux= (an auxiliary basis name or autoaux)");
  if (lower(dh_aux) != "none" && !dusk::is_double_hybrid(o.method)) fail("dh_aux is used by double-hybrid methods only");
  if (dusk::is_double_hybrid(o.method)) {
    // shortcut: no post methods, densities or gradient on a double hybrid (post=mp2 would be the unscaled KS-MP2),
    // add them with double-hybrid gradients and relaxed densities
    if (!post.empty() || want_gradient || dens != "none")
      fail(o.method + ": a double hybrid takes no post methods, densities or gradient here");
    std::string bare = lower(o.method);
    std::erase_if(bare, [](char c) { return c == '-' || c == '_'; });
    if (dispersion != "none" && bare == "revdsdpbep86d4") fail(o.method + " includes its D4 already (dispersion=none)");
    // shortcut: which DSD-PBEP86 set dftd4's 'dsdpbep86' was fitted with is not checked, so it is not paired by default
    if (dispersion == "d4" && bare == "dsdpbep86" && !K.has("d4_functional"))
      fail(o.method + ": give d4_functional= (dftd4's dsdpbep86 set may belong to another DSD-PBEP86 parametrisation)");
  }
  for (const auto& t : post) {  // densities a method cannot give are refused, not skipped
    if (dens == "none") break;
    if (t.rfind("df-", 0) == 0) fail(t + ": energies only, no density (density=none)");
    if (t == "mp2" && ref == "rohf") fail("mp2 on reference=rohf: energy only, no density (density=none)");
    if (want_relaxed && (t.rfind("mp", 0) == 0 && t != "mp2")) fail(t + ": no relaxed density (density=unrelaxed)");
    if (want_relaxed && t[0] == 'l') fail(t + ": no relaxed density (density=unrelaxed)");
  }

  // ---- geometry, basis ----
  if (!basis_dir.empty()) dusk::set_basis_directory(basis_dir);
  dusk::Molecule mol = dusk::read_xyz(xyz, charge, mult);
  const double to_bohr = units == "bohr" ? 1.0 : bite::bohr_per_angstrom;
  if (units == "bohr")
    for (auto& a : mol.atoms)
      for (auto& x : a.position) x /= bite::bohr_per_angstrom;
  const bite::Basis basis = dusk::load_basis(mol, basis_name);
  dusk::SCF scf(mol, basis, o);
  if (lower(ecp_name) != "none") scf.set_ecp(dusk::load_ecp(mol, lower(ecp_name) == "auto" ? basis_name : ecp_name));
  if (lower(aux_name) != "none") scf.set_aux_basis(aux_by_name(mol, basis, aux_name));
  if (!field.empty()) scf.add_perturbation(dusk::electric_field(scf, {field[0], field[1], field[2]}), 1.0);
  std::vector<bite::PointCharge> pcs;
  for (std::size_t k = 0; k < pc_inline.size(); k += 4)
    pcs.push_back({pc_inline[k], {pc_inline[k + 1] * to_bohr, pc_inline[k + 2] * to_bohr, pc_inline[k + 3] * to_bohr}});
  if (!pc_file.empty()) {
    std::ifstream f(pc_file);
    if (!f) fail("cannot open point_charges_file '" + pc_file + "'");
    std::string line;
    for (int n = 1; std::getline(f, line); ++n) {
      line = trim(line.substr(0, line.find('#')));
      if (line.empty()) continue;
      std::istringstream is(line);
      double q, x, y, z;
      std::string extra;
      if (!(is >> q >> x >> y >> z) || (is >> extra)) fail(pc_file + ":" + std::to_string(n) + ": expected q x y z");
      pcs.push_back({q, {x * to_bohr, y * to_bohr, z * to_bohr}});
    }
  }
  const std::size_t pc_term = pcs.empty() ? 0 : scf.add_perturbation(dusk::point_charges(scf, pcs), 1.0);

  // ---- SCF ----
  const dusk::Result r = scf.run();
  const dusk::Molecule& m = scf.molecule();  // with the ECP cores
  const Props P(scf);
  DensityDump dump;
  dump.spins = r.wfn.unrestricted;
  if (!density_file.empty()) {
    dump.f.open(density_file);
    if (!dump.f) fail("cannot write density_file '" + density_file + "'");
    dump.f << "# dusk_cli densities: AO basis (bite order), row-major, atomic units; total = alpha + beta\n";
  }
  const dusk::Matrix D = r.wfn.total_density();
  if (r.wfn.unrestricted) dump.add("scf", r.wfn.D);
  else dump.matrix("scf", "total", D);
  if (!molden.empty()) dusk::write_molden(molden, m, scf.basis(), r.wfn);

  Obj comps;
  for (const auto& [k, v] : r.components) comps.push_back({k, num(v)});
  Obj eps = {{"alpha", arr(r.wfn.eps[0])}};
  if (r.wfn.unrestricted) eps.push_back({"beta", arr(r.wfn.eps[1])});
  const Obj crit = {{"energy", num(r.criteria.energy)}, {"commutator", num(r.criteria.commutator)},
                    {"gradient", num(r.criteria.gradient)}, {"density_rms", num(r.criteria.density_rms)},
                    {"density_max", num(r.criteria.density_max)}};
  Obj scf_out = {{"energy", num(r.energy)},
                 {"components", obj(comps)},
                 {"converged", boolean(r.converged)},
                 {"iterations", num(r.iterations)},
                 {"fock_builds", num(r.fock_builds)},
                 {"criteria", obj(crit)},
                 {"s_squared", num(r.s_squared)},
                 {"lowest_hessian_eigenvalue", num(r.lowest_hessian_eigenvalue)},
                 {"smallest_overlap_eigenvalue", num(r.smallest_overlap_eigenvalue)},
                 {"orbital_energies", obj(eps)},
                 {"dipole", arr3(P.dipole(D))},
                 {"mulliken_charges", arr(P.mulliken(D))}};
  std::vector<int> z, zeff;
  for (std::size_t a = 0; a < m.atoms.size(); ++a) z.push_back(m.atoms[a].Z), zeff.push_back(static_cast<int>(m.z_eff(a)));
  Obj res = {{"program", str(std::string("dusk ") + dusk::version_string())},
             {"input", [&] { Obj in; for (const auto& [k, v] : K.kv) in.push_back({k, str(v)}); return obj(in); }()},
             {"natoms", num(m.atoms.size())},
             {"atomic_numbers", arr(z)},
             {"nuclear_charges", arr(zeff)},
             {"charge", num(m.charge)},
             {"multiplicity", num(m.multiplicity)},
             {"nelectrons", num(m.nelectrons())},
             {"nalpha", num(r.wfn.nalpha)},
             {"nbeta", num(r.wfn.nbeta)},
             {"nbf", num(r.wfn.nbf)},
             {"nmo", num(r.wfn.nmo)},
             {"scf", obj(scf_out)}};

  double e_method = r.energy;  // the SCF energy, or the double-hybrid total
  if (dusk::is_double_hybrid(o.method)) {
    std::unique_ptr<bite::Basis> ri;
    if (lower(dh_aux) != "none") ri = std::make_unique<bite::Basis>(aux_by_name(mol, basis, dh_aux));
    const auto x = dusk::double_hybrid(scf, r, {.aux_basis = ri.get(), .frozen_core = frozen_core_in});
    e_method = x.e_total;
    res.push_back({"double_hybrid", obj({{"e_scf", num(x.e_scf)}, {"e_mp2_os", num(x.e_mp2_os)}, {"e_mp2_ss", num(x.e_mp2_ss)},
                                         {"c_os", num(x.c_os)}, {"c_ss", num(x.c_ss)}, {"e_pt2", num(x.e_pt2)},
                                         {"e_dispersion", num(x.e_dispersion)}, {"e_total", num(x.e_total)},
                                         {"frozen_core", num(x.frozen_core)}, {"aux_basis", str(dh_aux)}})});
  }
  if (dispersion == "d4") {
    const dusk::D4Result d4 = dusk::d4_dispersion(m, d4_params, m.charge);
    res.push_back({"dispersion", obj({{"model", str("d4")}, {"parameters", str(d4_name)}, {"energy", num(d4.energy)},
                                      {"e2", num(d4.e2)}, {"e3", num(d4.e3)}})});
    res.push_back({"energy_with_dispersion", num(e_method + d4.energy)});
  }
  res.push_back({"energy", num(e_method)});
  auto rows_of = [&](const dusk::Matrix& g) {
    std::string rows = "[";
    for (std::size_t a = 0; a < g.rows; ++a) rows += (a ? ", " : "") + arr3({g(a, 0), g(a, 1), g(a, 2)});
    return rows + "]";
  };
  dusk::D3Result d3;
  if (dispersion == "d3bj" || dispersion == "d3zero") {
    d3 = dusk::d3_dispersion(m, d3_params, want_gradient);
    Obj d3_out = {{"model", str(dispersion)}, {"parameters", str(d3_name)}, {"atm", d3_atm ? "true" : "false"},
                  {"energy", num(d3.energy)}, {"e2", num(d3.e2)}, {"e3", num(d3.e3)}};
    if (want_gradient) d3_out.push_back({"gradient", rows_of(d3.gradient)});
    res.push_back({"dispersion", obj(d3_out)});
    res.push_back({"energy_with_dispersion", num(e_method + d3.energy)});
  }
  if (want_eeq) res.push_back({"eeq_charges", arr(dusk::eeq_charges(m))});
  if (want_gradient) {
    dusk::Matrix g = scf.gradient(r, grid_response);
    res.push_back({"gradient", rows_of(g)});
    if (!d3.gradient.a.empty()) {
      for (std::size_t k = 0; k < g.a.size(); ++k) g.a[k] += d3.gradient.a[k];
      res.push_back({"gradient_with_dispersion", rows_of(g)});
    }
    if (!pcs.empty())  // dE/dC of the point charges (bohr); the force on a charge is minus its row
      res.push_back({"point_charge_gradient", rows_of(scf.source_gradient(r, pc_term))});
  }

  // ---- excited states ----
  if (td != "none") {
    const dusk::TDResult x = dusk::tddft(scf, r, tdo);
    std::string states = "[";
    for (std::size_t k = 0; k < x.states.size(); ++k) {
      const dusk::ExcitedState& s = x.states[k];
      Obj so = {{"energy", num(s.energy)}, {"energy_ev", num(s.energy * 27.211386245988)},
                {"oscillator_strength", num(s.oscillator_strength)}, {"transition_dipole", arr3(s.transition_dipole)}};
      Obj dd;
      const std::string name = "td" + std::to_string(k + 1);
      if (td_dens == "unrelaxed" || td_dens == "both") {
        dd.push_back({"unrelaxed", P.difference(sum(s.difference_density))});
        dump.add(name + "_unrelaxed", s.difference_density);
      }
      if (tdo.relaxed) {
        dd.push_back({"relaxed", P.difference(sum(s.relaxed_difference_density))});
        dump.add(name + "_relaxed", s.relaxed_difference_density);
      }
      if (!dd.empty()) so.push_back({"difference_densities", obj(dd)});
      states += (k ? ", " : "") + obj(so);
    }
    const char* spin = r.wfn.unrestricted ? "unrestricted" : tdo.triplet ? "triplet" : "singlet";
    res.push_back({"excited_states", obj({{"kind", str(td)}, {"spin", str(spin)},
                                          {"solver", str(x.dense ? "dense" : "davidson")}, {"pairs", num(x.pairs)},
                                          {"iterations", num(x.iterations)}, {"products", num(x.products)},
                                          {"states", states + "]"}})});
  }

  // ---- post-HF ----
  Obj post_out;
  std::unique_ptr<bite::Basis> caux;
  if (!corr_aux.empty()) caux = std::make_unique<bite::Basis>(aux_by_name(mol, basis, corr_aux));
  const bool open = r.wfn.unrestricted;
  for (const auto& t : post) {
    Obj p;
    Obj dd;
    auto density = [&](const std::string& kind, const std::array<dusk::Matrix, 2>& Dm) {
      dd.push_back({kind, P.density(sum(Dm))});
      dump.add(t + "_" + kind, Dm);
    };
    if (t == "mp2") {
      const auto x = dusk::mp2(scf, r, {.frozen_core = frozen_core, .relaxed = want_relaxed});
      p = {{"e_hf", num(x.e_hf)}, {"e_corr", num(x.e_corr)}, {"e_same_spin", num(x.e_same_spin)},
           {"e_opposite_spin", num(x.e_opposite_spin)}, {"e_singles", num(x.e_singles)}, {"e_total", num(x.e_total)}};
      if (want_unrelaxed) density("unrelaxed", x.D_unrelaxed);
      if (want_relaxed) density("relaxed", x.D_relaxed);
    } else if (t.rfind("mp", 0) == 0) {
      const auto method = t == "mp3" ? dusk::MPnMethod::MP3 : t == "mp4sdq" ? dusk::MPnMethod::MP4SDQ : dusk::MPnMethod::MP4;
      const auto x = dusk::mpn(scf, r, {.method = method, .frozen_core = frozen_core, .density = want_unrelaxed});
      p = {{"e_hf", num(x.e_hf)}, {"e2", num(x.e2)}, {"e3", num(x.e3)}, {"e4_sdq", num(x.e4_sdq)}, {"e4_t", num(x.e4_t)},
           {"e_corr", num(x.e_corr)}, {"e_total", num(x.e_total)}};
      if (want_unrelaxed) density("unrelaxed", x.D);
    } else if (t == "ccsd" || t == "ccsd(t)") {
      dusk::CCOptions c = cco;
      c.triples = t == "ccsd(t)";
      c.density = want_unrelaxed || want_relaxed;
      c.triples_density = c.triples && c.density;
      c.relaxed_density = want_relaxed;
      const auto x = dusk::cc(scf, r, c);
      p = {{"e_hf", num(x.e_hf)}, {"e_ccsd_corr", num(x.e_ccsd_corr)}, {"e_triples", num(x.e_triples)},
           {"e_ccsd", num(x.e_ccsd)}, {"e_total", num(x.e_total)}, {"iterations", num(x.iterations)},
           {"iterations_lambda", num(x.iterations_lambda)}};
      if (want_unrelaxed) density("unrelaxed", x.D);
      if (want_relaxed) density("relaxed", x.D_relaxed);
    } else if (t[0] == 'd') {
      const auto x = dusk::df_correlation(scf, r, {.aux_basis = caux.get(), .frozen_core = frozen_core,
                                                   .ccsd = t != "df-mp2", .triples = t == "df-ccsd(t)",
                                                   .conv_energy = cco.conv_energy, .conv_residual = cco.conv_residual,
                                                   .max_iter = cco.max_iter, .open_shell = open});
      const double corr = t == "df-mp2" ? x.e_mp2 : x.e_ccsd + x.e_triples;
      p = {{"e_hf", num(x.e_hf)}, {"e_mp2", num(x.e_mp2)}, {"e_mp2_os", num(x.e_mp2_os)}, {"e_mp2_ss", num(x.e_mp2_ss)},
           {"e_mp2_singles", num(x.e_mp2_singles)}, {"e_ccsd", num(x.e_ccsd)}, {"e_triples", num(x.e_triples)}, {"e_total", num(x.e_hf + corr)},
           {"naux", num(x.naux)}, {"iterations", num(x.iterations)}};
    } else {  // local
      dusk::LocalCorrelationOptions l = lo;
      l.ccsd = t != "lmp2";
      l.triples = t == "lccsd(t)";
      l.aux_basis = caux.get();
      l.density = want_unrelaxed;
      l.open_shell = open;
      l.conv_energy = cco.conv_energy;
      l.conv_residual = cco.conv_residual;
      const auto x = dusk::local_correlation(scf, r, l);
      const double corr = t == "lmp2" ? x.e_mp2 : x.e_ccsd_corrected + x.e_triples;
      p = {{"e_hf", num(x.e_hf)}, {"e_mp2_full", num(x.e_mp2_full)}, {"e_mp2", num(x.e_mp2)}, {"e_ccsd", num(x.e_ccsd)},
           {"e_ccsd_corrected", num(x.e_ccsd_corrected)}, {"e_triples", num(x.e_triples)},
           {"e_total", num(x.e_hf + corr)}, {"n_lno", arr(x.n_lno)}, {"nvir", num(x.nvir)}};
      if (want_unrelaxed) density("unrelaxed", t == "lmp2" ? x.D_mp2 : x.D_ccsd);
    }
    if (!dd.empty()) p.push_back({"densities", obj(dd)});
    post_out.push_back({t, obj(p)});
  }
  if (!post.empty()) res.push_back({"post", obj(post_out)});

  const std::string json = obj(res) + "\n";
  if (out.empty()) std::fputs(json.c_str(), stdout);
  else {
    std::ofstream f(out);
    if (!(f << json)) fail("cannot write out='" + out + "'");
  }
  return r.converged ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
  std::string out;
  try {
    // input files first (in order), then key=value arguments; an argument overrides a file
    Keys K;
    std::map<std::string, std::string> cli;
    for (int a = 1; a < argc; ++a) {
      const std::string s = argv[a];
      if (s == "-h" || s == "--help") {
        std::puts("usage: dusk_cli [input file ...] key=value ...   (keys: docs/user-guide.md, \"Command-line driver\")");
        return 0;
      }
      if (s.find('=') == std::string::npos) {
        for (const auto& [k, v] : read_input_file(s))
          if (!K.kv.emplace(k, v).second) fail("key '" + k + "' in two input files");
      } else add_pair(cli, s, "command line");
    }
    for (const auto& [k, v] : cli) K.kv[k] = v;
    if (K.kv.count("out")) out = K.kv["out"];
    return run(K);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "dusk_cli: error: %s\n", e.what());
    const std::string json = obj({{"error", str(e.what())}}) + "\n";
    if (out.empty()) std::fputs(json.c_str(), stdout);
    else std::ofstream(out) << json;
    return 2;
  }
}
