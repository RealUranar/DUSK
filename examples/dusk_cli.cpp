// dusk_cli - every calculation of the public headers from the command line, results as one JSON object.
//
//   dusk_cli xyz=water.xyz basis=def2-svp method=b3lyp
//   dusk_cli job.inp threads=8 out=result.json      (job.inp: "key = value" lines, '#' starts a comment)
//
// Every key is listed in docs/user-guide.md, "Command-line driver". An unknown key, a key given twice in one source or
// a value that does not parse is an error: a typo never changes a calculation. Exit code 0 = done, 1 = the SCF did
// not converge (the JSON is still written), 2 = error (the JSON then holds {"error": "..."}).
#include <omp.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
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
#include "dusk/external.hpp"
#include "dusk/hessian.hpp"
#include "dusk/io.hpp"
#include "dusk/local.hpp"
#include "dusk/mp2.hpp"
#include "dusk/mpn.hpp"
#include "dusk/opt.hpp"
#include "dusk/path.hpp"
#include "dusk/scan.hpp"
#include "dusk/scf.hpp"
#include "dusk/solvent.hpp"
#include "dusk/symmetry.hpp"
#include "dusk/tddft.hpp"
#include "dusk/uff.hpp"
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
std::string text(const char* format, double x) {
  char b[64];
  std::snprintf(b, sizeof b, format, x);
  return b;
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

// XYZ text (angstrom) of a molecule
std::string xyz_text(const dusk::Molecule& m, const std::string& comment) {
  std::string t = std::to_string(m.atoms.size()) + "\n" + comment + "\n";
  char b[96];
  for (const auto& a : m.atoms) {
    std::snprintf(b, sizeof b, "%-3s %18.10f %18.10f %18.10f\n", std::string(bite::element_symbol(a.Z)).c_str(),
                  a.position[0] / bite::bohr_per_angstrom, a.position[1] / bite::bohr_per_angstrom,
                  a.position[2] / bite::bohr_per_angstrom);
    t += b;
  }
  return t;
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
  const bool uff = lower(o.method) == "uff";  // a force field (dusk/uff.hpp): task=opt and nothing else
  const std::string bond_text = K.s("bonds");
  const std::string ref = K.choice("reference", "rhf", {"rhf", "uhf", "rohf"});
  o.reference = ref == "uhf" ? dusk::Reference::Unrestricted
              : ref == "rohf" ? dusk::Reference::RestrictedOpen : dusk::Reference::Restricted;
  const std::string jk = K.choice("jk", "auto", {"auto", "direct", "stored", "ri", "cosx"});
  o.jk = jk == "direct" ? dusk::JKMethod::Direct : jk == "stored" ? dusk::JKMethod::Stored
       : jk == "ri" ? dusk::JKMethod::RI : jk == "cosx" ? dusk::JKMethod::COSX : dusk::JKMethod::Auto;
  const std::string guess = K.choice("guess", "sad", {"sad", "core", "smallbasis"});
  o.guess = guess == "core" ? dusk::Guess::Core : guess == "smallbasis" ? dusk::Guess::SmallBasis : dusk::Guess::SAD;
  o.guess_basis = K.s("guess_basis", o.guess_basis);
  o.relativity = K.choice("relativity", "none", {"none", "x2c"}) == "x2c" ? dusk::Relativity::X2C : dusk::Relativity::None;
  o.light_speed = K.d("light_speed", o.light_speed);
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
  const std::string hessian_aux = K.s("hessian_aux_basis", "none");  // the stability check and second-order steps with fitted integrals
  o.broken_symmetry = K.d("broken_symmetry", o.broken_symmetry);
  o.rescues = K.i("rescues", o.rescues);
  o.integral_threshold = K.d("integral_threshold", o.integral_threshold);
  o.linear_dependence = K.d("linear_dependence", o.linear_dependence);
  if (K.has("grids")) dusk::set_grids(o, K.s("grids"));  // grid, radial_points, grid_pruning and cosx_grid go on from there
  o.grid_level = K.i("grid", o.grid_level);
  o.grid_radial_points = K.i("radial_points", o.grid_radial_points);
  o.nl_grid_level = K.i("nl_grid", o.nl_grid_level);
  const std::string pruning = K.choice("grid_pruning", o.grid_pruning == dusk::GridPruning::Light ? "light" : "on", {"on", "off", "core", "light"});
  o.grid_pruning = pruning == "off" ? dusk::GridPruning::Off : pruning == "core" ? dusk::GridPruning::Core
                   : pruning == "light" ? dusk::GridPruning::Light : dusk::GridPruning::On;
  o.memory_mb = K.d("memory_mb", o.memory_mb);
  o.scratch_dir = K.s("scratch_dir");
  o.spill_write_seconds = K.d("spill_write_seconds", o.spill_write_seconds);
  o.threads = K.i("threads", o.threads);
  o.ri_single_precision = K.b("ri_single_precision", o.ri_single_precision);
  o.ri_mixed_precision = K.b("ri_mixed_precision", o.ri_mixed_precision);
  // implicit solvent (docs/pcm.md): solvent_name and/or solvent_eps switch it on
  o.solvent.name = K.s("solvent_name");
  o.solvent.eps = K.d("solvent_eps", 0.0);
  const std::string smodel = K.choice("solvent_model", "cpcm", {"cpcm", "iefpcm", "cosmo"});
  o.solvent.model = smodel == "iefpcm" ? dusk::SolventModel::IEFPCM
                  : smodel == "cosmo"  ? dusk::SolventModel::COSMO : dusk::SolventModel::CPCM;
  o.solvent.lebedev_points = K.i("solvent_points", o.solvent.lebedev_points);
  o.solvent.radii_scale = K.d("solvent_radii_scale", o.solvent.radii_scale);
  o.solvent.probe_radius = K.d("solvent_probe_radius", o.solvent.probe_radius);
  o.cosx_grid_level = K.i("cosx_grid", o.cosx_grid_level);
  o.cosx_overlap_fit = K.b("cosx_overlap_fit", o.cosx_overlap_fit);
  o.cosx_grid_schedule = K.b("cosx_schedule", o.cosx_grid_schedule);
  o.guess_rank_cut = K.d("guess_rank_cut", o.guess_rank_cut);
  o.ri_occ_k_from = K.i("ri_occ_k_from", o.ri_occ_k_from);
  o.ri_rsh_one_tensor = K.b("ri_rsh_one_tensor", o.ri_rsh_one_tensor);
  o.xc_coarse_level = K.i("xc_coarse_level", o.xc_coarse_level);
  o.xc_grid_switch = K.d("xc_grid_switch", o.xc_grid_switch);
  o.xc_grid_final = K.d("xc_grid_final", o.xc_grid_final);

  // point-group symmetry (dusk/symmetry.hpp): auto moves the atoms to symmetric positions before the basis is made
  const bool want_symmetry = K.choice("symmetry", "off", {"off", "auto"}) == "auto";
  const double symmetry_tolerance = K.d("symmetry_tolerance", 1e-3);
  if (!(symmetry_tolerance > 0)) fail("symmetry_tolerance must be > 0");
  if (K.kv.count("symmetry_tolerance") && !want_symmetry) fail("'symmetry_tolerance' needs symmetry=auto");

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
  // auto (-1): the chemical core of the molecule, counted once the core potentials are known
  const bool auto_core = lower(K.s("frozen_core", "auto")) == "auto";
  const int frozen_core_in = auto_core ? -1 : K.i("frozen_core", 0);
  if (!auto_core && frozen_core_in < 0) fail("frozen_core: auto, or the number of core orbitals of the whole molecule (0: none)");
  const std::string dh_aux = K.s("dh_aux", "none");
  const std::string dens = K.choice("density", "none", {"none", "unrelaxed", "relaxed", "both"});
  const bool want_unrelaxed = dens == "unrelaxed" || dens == "both", want_relaxed = dens == "relaxed" || dens == "both";
  const std::string corr_aux = K.s("corr_aux");
  dusk::CCOptions cco;
  cco.conv_energy = K.d("cc_conv_energy", cco.conv_energy);
  cco.conv_residual = K.d("cc_conv_residual", cco.conv_residual);
  cco.max_iter = K.i("cc_max_iter", cco.max_iter);
  cco.spin_adapted = K.b("cc_spin_adapted", cco.spin_adapted);
  cco.triples_semicanonical = K.b("triples_invariant", cco.triples_semicanonical);
  dusk::LocalCorrelationOptions lo;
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

  // geometry optimisation (dusk/opt.hpp, docs/geomopt.md)
  const std::string task = K.choice("task", "energy", {"energy", "opt", "freq", "opt+freq", "path", "path+freq", "scan", "saddle", "saddle+freq", "ts", "ts+freq", "explore"});
  const bool optimise = task == "opt" || task == "opt+freq";
  dusk::OptOptions oo = uff ? dusk::uff_options() : dusk::OptOptions();
  const std::string opt_conv = K.choice("opt_convergence", "normal", {"normal", "tight", "loose"});
  if (uff && K.has("opt_convergence")) oo.convergence = dusk::OptConvergence::normal();
  if (opt_conv == "tight") oo.convergence = dusk::OptConvergence::tight();
  if (opt_conv == "loose") oo.convergence = dusk::OptConvergence::loose();
  oo.convergence.energy = K.d("opt_energy", oo.convergence.energy);
  oo.convergence.grms = K.d("opt_grms", oo.convergence.grms);
  oo.convergence.gmax = K.d("opt_gmax", oo.convergence.gmax);
  oo.convergence.drms = K.d("opt_drms", oo.convergence.drms);
  oo.convergence.dmax = K.d("opt_dmax", oo.convergence.dmax);
  oo.coordinates = K.choice("opt_coordinates", uff ? "cartesian" : "redundant", {"redundant", "cartesian"}) == "cartesian"
                       ? dusk::OptCoordinates::Cartesian : dusk::OptCoordinates::Redundant;
  oo.max_steps = K.i("opt_max_steps", oo.max_steps);
  oo.trust = K.d("opt_trust", oo.trust);
  oo.trust_max = std::max(oo.trust_max, oo.trust);
  oo.grid_response = grid_response;
  oo.verbosity = o.verbosity;
  const std::string opt_xyz = K.s("opt_xyz"), opt_trajectory = K.s("opt_trajectory");

  // reaction path between xyz= and xyz_end= (dusk/path.hpp, docs/reaction-path.md)
  const bool want_explore = task == "explore";
  const bool want_path = task == "path" || task == "path+freq", want_scan = task == "scan";
  const bool scan_saddle = K.b("scan_saddle", false);  // on from the highest point of the scan to the transition state
  const bool want_ts = task == "ts" || task == "ts+freq" || want_explore, want_saddle = want_ts || task == "saddle" || task == "saddle+freq", searches = want_path || want_saddle || scan_saddle;
  const bool moves = optimise || want_path || want_scan || want_saddle;
  const std::string xyz_end = K.s("xyz_end"), path_xyz = K.s("path_xyz"), path_saddles = K.s("path_saddles"), path_points = K.s("path_points"), path_start = K.s("path_start");
  std::string path_files = K.s("path_files");  // empty again if nothing was found
  dusk::PathOptions po;
  po.images = K.i("path_images", po.images), po.workers = K.i("path_workers", po.workers), po.explore = K.i("path_explore", po.explore);
  po.detour = K.d("path_detour", po.detour), po.seed = (unsigned)K.i("path_seed", (int)po.seed);
  po.max_evaluations = K.i("path_max_evaluations", po.max_evaluations), po.max_minima = K.i("path_max_minima", po.max_minima);
  po.optimize_ends = K.b("path_optimize_ends", po.optimize_ends), po.path_error = K.d("path_error", po.path_error);
  po.relax_images = K.b("path_relax", po.relax_images);
  const bool path_rough = K.b("path_rough", true);
  const std::string path_external = K.s("path_external");
  po.convergence = oo.convergence, po.grid_response = grid_response, po.verbosity = o.verbosity;

  // transition states from one structure: a guess, or a minimum (saddle_along: atoms of coordinates, 1,7/3,7: two bonds)
  dusk::SaddleStart ss;
  ss.minimum = K.choice("saddle_from", "guess", {"guess", "minimum"}) == "minimum";
  {
    std::istringstream groups(K.s("saddle_along"));
    for (std::string g; std::getline(groups, g, '/');) {
      std::replace(g.begin(), g.end(), ',', ' ');
      std::istringstream is(g);
      ss.along.emplace_back();
      for (int a; is >> a;) ss.along.back().push_back(a - 1);
      if (!is.eof()) fail("saddle_along=" + K.kv["saddle_along"] + ": atom numbers from 1, as 1,7 or 1,7/3,7");
    }
  }

  // task=ts: from a minimum along directions the program chooses, the transition states with reasonable barriers as a table
  constexpr double kcal = 627.5094740631;
  const double ts_max_barrier = K.d("ts_max_barrier", 60);
  if (want_ts) {
    ss.minimum = true, ss.directions = K.i("ts_directions", 16), ss.trivial = K.b("ts_trivial", false);
    if (!K.has("path_explore")) po.explore = 2;
    if (!K.has("path_max_evaluations")) po.max_evaluations = 4000;
    if (!K.has("path_max_minima")) po.max_minima = 40;
    if (want_explore && !K.has("path_max_evaluations")) po.max_evaluations = 20000;
    if (want_explore && !K.has("path_max_minima")) po.max_minima = 200;
    po.max_barrier = ts_max_barrier / kcal;
    if (!(ts_max_barrier > 0) || ss.directions < 1) fail("ts_max_barrier (kcal/mol) and ts_directions must be positive");
  }

  // relaxed scan along a bond, an angle or a dihedral (dusk/scan.hpp); atoms from 1, angstrom and degrees as in the files
  dusk::RelaxedScanOptions sc;
  for (double a : K.list("scan_atoms")) {
    if (a != std::floor(a)) fail("scan_atoms=" + K.kv["scan_atoms"] + ": whole numbers, from 1");
    sc.atoms.push_back((int)a - 1);
  }
  const double scan_unit = sc.atoms.size() == 2 ? bite::bohr_per_angstrom : 3.14159265358979323846 / 180;
  sc.from = K.d("scan_from", 0) * scan_unit, sc.to = K.d("scan_to", 0) * scan_unit;
  sc.points = K.i("scan_points", sc.points), sc.back = K.b("scan_back", sc.back), sc.relax = K.b("scan_relax", sc.relax), sc.optimization = oo;
  if (sc.back && !sc.relax) fail("scan_back=true needs scan_relax=true: without relaxation the way back is the same");
  const std::string scan_xyz = K.s("scan_xyz");
  const int explore_depth = K.i("explore_depth", 1);

  // harmonic frequencies and thermochemistry (dusk/hessian.hpp, docs/hessian.md)
  const bool want_freq = task == "freq" || task == "opt+freq" || task == "path+freq" || task == "saddle+freq" || task == "ts+freq" || task == "explore";
  dusk::HessianOptions ho;
  ho.step = K.d("freq_step", ho.step);
  ho.grid_response = grid_response;
  ho.verbosity = o.verbosity;
  dusk::ThermoOptions to;  // freq_symmetry=auto (the default): the rotational symmetry number from the geometry
  to.temperature = K.d("freq_temperature", to.temperature), to.pressure = K.d("freq_pressure", to.pressure);
  if (lower(K.s("freq_symmetry", "auto")) != "auto") {
    to.symmetry_number = K.i("freq_symmetry", 1);
    if (to.symmetry_number < 1) fail("freq_symmetry=" + K.kv["freq_symmetry"] + ": auto or an integer >= 1");
  }
  to.symmetry_tolerance = K.d("freq_symmetry_tolerance", to.symmetry_tolerance);
  if (!(to.symmetry_tolerance > 0)) fail("freq_symmetry_tolerance must be > 0 (bohr)");
  to.qrrho_entropy = K.b("freq_qrrho", false);
  to.qrrho_enthalpy = K.b("freq_qrrho_enthalpy", false);
  to.qrrho_freq0 = K.d("freq_qrrho_freq0", to.qrrho_freq0);
  if (!(to.qrrho_freq0 > 0)) fail("freq_qrrho_freq0 must be > 0 (cm^-1)");
  if (lower(K.s("freq_qrrho_bav", "1e-44")) == "molecule") {
    to.qrrho_bav = 0;
  } else {
    to.qrrho_bav = K.d("freq_qrrho_bav", to.qrrho_bav);
    if (!(to.qrrho_bav > 0)) fail("freq_qrrho_bav: molecule or a moment of inertia > 0 (kg m^2)");
  }
  const bool freq_hessian = K.b("freq_hessian", false);
  const std::string freq_molden = K.s("freq_molden");
  // freq_method=analytic: dusk::hessian_analytic from the one SCF of the run (docs/hessian-analytic.md) instead of the
  // 6N displaced gradients; D3 is then added by differences of its own analytic gradient
  const bool freq_analytic = K.choice("freq_method", "fd", {"fd", "analytic"}) == "analytic";
  dusk::HessianAnalyticOptions hao;
  hao.cphf_tolerance = K.d("freq_cphf_tolerance", hao.cphf_tolerance);
  hao.cphf_grid_level = K.i("freq_cphf_grid", hao.cphf_grid_level);
  if (hao.cphf_grid_level < 0 || hao.cphf_grid_level > 5) fail("freq_cphf_grid must be 0 (that of the SCF) to 5");
  hao.cphf_max_iterations = K.i("freq_cphf_max_iterations", hao.cphf_max_iterations);
  hao.cphf_batch = K.i("freq_cphf_batch", hao.cphf_batch);
  hao.cphf_block = K.b("freq_cphf_block", hao.cphf_block);
  if (hao.cphf_max_iterations < 1) fail("freq_cphf_max_iterations must be >= 1");
  if (hao.cphf_batch < 0) fail("freq_cphf_batch must be >= 0 (0: by the memory)");
  for (const char* k : {"freq_cphf_max_iterations", "freq_cphf_batch", "freq_cphf_grid", "freq_cphf_block"})
    if (K.kv.count(k) && !freq_analytic) fail(std::string("'") + k + "' needs freq_method=analytic");
  hao.verbosity = o.verbosity;
  hao.grid_response = grid_response;
  if (!(hao.cphf_tolerance > 0)) fail("freq_cphf_tolerance must be > 0");
  if (K.kv.count("freq_cphf_tolerance") && !freq_analytic) fail("'freq_cphf_tolerance' needs freq_method=analytic");
  if (K.kv.count("freq_step") && freq_analytic && dispersion == "none")
    fail("'freq_step' is the finite-difference step: it needs freq_method=fd (or dispersion=, whose Hessian is always by differences)");
  // finite differences of gradients need tightly converged SCFs (docs/hessian.md, step study): unless the convergence
  // is given, tight with the commutator and the density converged 100x further; the analytic Hessian needs tight only
  if (want_freq && !searches && !K.kv.count("convergence") &&
      std::none_of(K.kv.begin(), K.kv.end(), [](const auto& kv) { return kv.first.rfind("conv_", 0) == 0; })) {
    o.convergence = dusk::Convergence::tight();
    if (!freq_analytic) {
      o.convergence.commutator = 1e-9, o.convergence.gradient = 1e-8;
      o.convergence.density_rms = 1e-10, o.convergence.density_max = 1e-9;
    }
  }

  for (const auto& [k, v] : K.kv)
    if (k.rfind("td_", 0) == 0 && td == "none") fail("'" + k + "' needs td=tda or td=rpa");
  for (const auto& [k, v] : K.kv)
    if (k.rfind("opt_", 0) == 0 && !optimise && !((searches || want_scan) && k == "opt_convergence")) fail("'" + k + "' needs task=opt or task=opt+freq");
  for (const auto& [k, v] : K.kv)
    if (((k == "path_start" || k == "path_relax" || (k == "xyz_end" && !want_explore) || (k == "path_xyz" && !want_explore)) && !want_path) || (k.rfind("path_", 0) == 0 && !searches && !(want_scan && k == "path_files")))
      fail("'" + k + "' needs task=path");
  for (const char* k : {"path_images", "path_error", "path_optimize_ends", "path_detour", "path_seed"})
    if (!want_path && !want_explore && K.has(k)) fail(std::string("'") + k + "' needs task=path or task=explore");
  if (!want_explore && K.has("explore_depth")) fail("'explore_depth' needs task=explore");
  for (const auto& [k, v] : K.kv)
    if (k.rfind("saddle_", 0) == 0 && !want_saddle) fail("'" + k + "' needs task=saddle or task=saddle+freq");
    else if (k.rfind("ts_", 0) == 0 && !want_ts) fail("'" + k + "' needs task=ts, task=ts+freq or task=explore");
  if (want_ts && K.has("saddle_from")) fail("task=ts always starts from a minimum (saddle_from is for task=saddle)");
  for (const auto& [k, v] : K.kv)
    if (k.rfind("scan_", 0) == 0 && !want_scan) fail("'" + k + "' needs task=scan");
  if (want_scan && (!K.has("scan_atoms") || !K.has("scan_from") || !K.has("scan_to")))
    fail("task=scan needs scan_atoms= (2, 3 or 4 atom numbers from 1: bond, angle, dihedral), scan_from= and scan_to= (angstrom or degrees)");
  if (want_path && xyz_end.empty()) fail("task=path needs xyz_end=, the structure at the other end with its atoms in the order of xyz=");
  if (searches && (!field.empty() || !pc_inline.empty() || !pc_file.empty())) fail("a search for transition states: no field or point charges");
  for (const auto& [k, v] : K.kv)
    if (k.rfind("freq_", 0) == 0 && !want_freq) fail("'" + k + "' needs task=freq, task=opt+freq or task=path+freq");
  if (!freq_molden.empty() && searches) fail("freq_molden needs task=freq or opt+freq; a search writes the vibrations of every structure it finds with path_files=");
  if (want_freq && (!field.empty() || !pc_inline.empty() || !pc_file.empty()))
    fail("task=freq: no field or point charges (the frequencies project out translations and rotations of a free molecule)");
  for (const auto& [k, v] : K.kv)
    if (k.rfind("solvent_", 0) == 0 && k != "solvent_name" && k != "solvent_eps" && !o.solvent.active())
      fail("'" + k + "' needs solvent_name= or solvent_eps=");
  if (o.solvent.active()) (void)dusk::solvent_eps(o.solvent);  // an unknown solvent fails before the SCF
  for (const auto& [k, v] : K.kv)
    if (!K.used.count(k)) fail("unknown key '" + k + "' (docs/user-guide.md, \"Command-line driver\", lists every key)");
  if (uff) {
    if (task != "opt") fail("method=uff is a force field without a wavefunction: it needs task=opt, not task=" + task);
    for (const auto& [k, v] : K.kv)
      if (k.rfind("opt_", 0) != 0 && std::set<std::string>{"xyz", "basis", "charge", "multiplicity", "units", "method", "bonds", "task", "threads", "verbosity", "out"}.count(k) == 0)
        fail("'" + k + "' is not for method=uff, a force field without a wavefunction");
    if (o.threads > 0) omp_set_num_threads(o.threads);
    o.method = "hf";  // for the checks below
  } else if (!bond_text.empty()) fail("'bonds' needs method=uff");
  if (xyz.empty() || (basis_name.empty() && !uff)) fail(uff ? "xyz= is required" : "xyz= and basis= are required");
  if (!field.empty() && field.size() != 3) fail("field: three numbers x,y,z (atomic units)");
  if (pc_inline.size() % 4) fail("point_charges: groups of four numbers q,x,y,z");
  if (!corr_aux.empty() && std::none_of(post.begin(), post.end(), [](const std::string& t) { return t[0] == 'd' || t[0] == 'l'; }))
    fail("corr_aux is used by df-* and l* methods only");
  if (corr_aux.empty() && std::any_of(post.begin(), post.end(), [](const std::string& t) { return t[0] == 'd'; }))
    fail("df-* methods need corr_aux= (an auxiliary basis name or autoaux)");
  if (lower(dh_aux) != "none" && !dusk::is_double_hybrid(o.method)) fail("dh_aux is used by double-hybrid methods only");
  if (dusk::is_double_hybrid(o.method)) {
    // shortcut: no post methods, unrelaxed densities or gradient on a double hybrid (post=mp2 would be the unscaled
    // KS-MP2); density=relaxed gives its relaxed density (double_hybrid, relaxed_density); add the rest with
    // double-hybrid gradients
    if (!post.empty() || want_gradient || want_unrelaxed || moves || want_freq)
      fail(o.method + ": a double hybrid takes no post methods, unrelaxed densities, gradient, task=opt, task=path or task=freq here "
                      "(density=relaxed only)");
    std::string bare = lower(o.method);
    std::erase_if(bare, [](char c) { return c == '-' || c == '_'; });
    if (dispersion != "none" && bare == "revdsdpbep86d4") fail(o.method + " includes its D4 already (dispersion=none)");
    // shortcut: which DSD-PBEP86 set dftd4's 'dsdpbep86' was fitted with is not checked, so it is not paired by default
    if (dispersion == "d4" && bare == "dsdpbep86" && !K.has("d4_functional"))
      fail(o.method + ": give d4_functional= (dftd4's dsdpbep86 set may belong to another DSD-PBEP86 parametrisation)");
  }
  // COSX (docs/cosx.md "Gradient", "Frequencies"): a gradient, and frequencies by its differences, without the overlap
  // fit only; no analytic Hessian. Refused here, before the SCF, so that no SCF runs and no output file (molden,
  // density_file, opt_trajectory) is written for a run that cannot finish
  if (jk == "cosx" && want_freq && freq_analytic)
    fail("task=freq freq_method=analytic: COSX exchange (jk=cosx) has no analytic Hessian (freq_method=fd with "
         "cosx_overlap_fit=false)");
  if (jk == "cosx" && o.cosx_overlap_fit && (want_gradient || moves || want_freq))
    fail(std::string(want_freq ? "task=freq" : moves ? "task=" + task : "gradient=true") +
         " with jk=cosx needs cosx_overlap_fit=false (the overlap-fitted COSX exchange has no gradient, docs/cosx.md)");
  if (jk == "cosx" && o.cosx_grid_level < 2 && (moves || want_freq))
    std::fprintf(stderr, "dusk_cli: warning: jk=cosx with cosx_grid=1: its gradient error (1e-3 hartree/bohr) can lead "
                 "task=opt to another structure and move frequencies; use cosx_grid=2 or higher (docs/cosx.md)\n");
  for (const auto& t : post) {  // densities a method cannot give are refused, not skipped
    if (dens == "none") break;
    if (t == "df-ccsd(t)") fail(t + ": energies only, no density (density=none)");
    if (t.rfind("df-", 0) == 0 && ref == "rohf") fail(t + " on reference=rohf: energy only, no density (density=none)");
    if (t == "df-ccsd" && want_relaxed) fail(t + ": no relaxed density (density=unrelaxed)");
    if (t == "mp2" && ref == "rohf") fail("mp2 on reference=rohf: energy only, no density (density=none)");
    if (want_relaxed && (t.rfind("mp", 0) == 0 && t != "mp2")) fail(t + ": no relaxed density (density=unrelaxed)");
    if (want_relaxed && t[0] == 'l') fail(t + ": no relaxed density (density=unrelaxed)");
  }

  if (!freq_molden.empty() && !std::ofstream(freq_molden, std::ios::app)) fail("cannot write freq_molden '" + freq_molden + "'");  // now, not after the Hessian

  // ---- geometry, basis ----
  if (!basis_dir.empty()) dusk::set_basis_directory(basis_dir);
  dusk::Molecule mol = dusk::read_xyz(xyz, charge, mult), mol_end;
  if (!xyz_end.empty()) mol_end = dusk::read_xyz(xyz_end, charge, mult);
  const double to_bohr = units == "bohr" ? 1.0 : bite::bohr_per_angstrom;
  if (units == "bohr")
    for (dusk::Molecule* m : {&mol, &mol_end})
      for (auto& a : m->atoms)
        for (auto& x : a.position) x /= bite::bohr_per_angstrom;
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
  std::vector<dusk::SymmetryOperation> symmetry_ops;
  if (want_symmetry && (optimise || (want_freq && !freq_analytic))) {  // atoms move: the SCFs run without symmetry
    std::fprintf(stderr, "dusk_cli: symmetry=auto ignored: task=opt and finite-difference frequencies move the atoms\n");
  } else if (want_symmetry) {
    double shift = 0;
    symmetry_ops = dusk::find_symmetry(mol, symmetry_tolerance, &shift);
    std::fprintf(stderr, "dusk_cli: symmetry: group of order %zu, largest atom shift %.2e bohr\n", symmetry_ops.size(), shift);
  }
  // the SCF of a geometry: basis, ECP, auxiliary basis and the external terms on these atoms
  std::size_t pc_term = 0;
  auto build = [&](const dusk::Molecule& at) {
    const bite::Basis b = dusk::load_basis(at, basis_name);
    dusk::SCF s(at, b, o);
    if (lower(ecp_name) != "none") s.set_ecp(dusk::load_ecp(at, lower(ecp_name) == "auto" ? basis_name : ecp_name));
    if (lower(aux_name) != "none") s.set_aux_basis(aux_by_name(at, b, aux_name));
    if (lower(hessian_aux) != "none") s.set_hessian_aux_basis(aux_by_name(at, b, hessian_aux)), s.options().hessian_df = true;
    if (!field.empty()) s.add_perturbation(dusk::electric_field(s, {field[0], field[1], field[2]}), 1.0);
    if (!pcs.empty()) pc_term = s.add_perturbation(dusk::point_charges(s, pcs), 1.0);
    s.set_symmetry(symmetry_ops);
    return s;
  };

  // ---- the summary on the screen, for a run whose JSON goes to a file ----
  std::vector<std::pair<std::string, std::string>> summary;
  const auto say = [&](const std::string& what, const char* format, auto... x) {
    char c[256];
    std::snprintf(c, sizeof c, format, x...);
    summary.push_back({what, c});
  };
  const auto lowest = [](const std::vector<double>& v, const char* format = "%.1f") {
    std::string s;
    for (std::size_t k = 0; k < std::min<std::size_t>(3, v.size()); ++k) s += (k ? ", " : "") + text(format, v[k]);
    return s;
  };
  const auto finish = [&](const std::string& verdict) {
    if (out.empty()) return;
    std::string files = out;
    for (const char* k : {"opt_xyz", "opt_trajectory", "scan_xyz", "path_xyz", "path_saddles", "path_points", "molden", "freq_molden", "density_file"})
      if (K.has(k)) files += ", " + K.kv[k];
    if (!path_files.empty()) files += ", " + path_files + ".*";
    summary.push_back({"files", files});
    std::printf("\ndusk %s: task %s, %s\n", dusk::version_string(), task.c_str(), xyz.c_str());
    for (const auto& [what, value] : summary) std::printf("  %-22s%s\n", what.c_str(), value.c_str());
    std::printf("%s\n", verdict.c_str());
  };
  {
    std::string how = K.s("method", "hf");
    for (const std::string& p : post) how += " + " + p;
    if (dispersion != "none") how += " with " + dispersion;
    if (!uff) how += ", basis " + basis_name;
    if (o.solvent.active()) how += ", solvent " + (o.solvent.name.empty() ? "eps " + text("%g", o.solvent.eps) : o.solvent.name);
    summary.push_back({"method", how});
    say("molecule", "%d atom%s, charge %d, multiplicity %d", (int)mol.atoms.size(), mol.atoms.size() > 1 ? "s" : "", charge, mult);
  }

  // ---- geometry optimisation: everything below runs at the final geometry ----
  dusk::EnergyGradientFunction add;  // D3 or D4 is added to the energy and gradient that the optimiser and the Hessian see
  if (dispersion == "d3bj" || dispersion == "d3zero")
    add = [&](const dusk::Molecule& at) {
      const dusk::D3Result d = dusk::d3_dispersion(at, d3_params, true);
      return dusk::EnergyGradient{d.energy, d.gradient};
    };
  if (dispersion == "d4")
    add = [&](const dusk::Molecule& at) {
      const dusk::D4Result d = dusk::d4_dispersion(at, d4_params, at.charge, true);
      return dusk::EnergyGradient{d.energy, d.gradient};
    };
  Obj opt_out;
  bool opt_converged = true;
  double opt_energy = 0;
  std::string optimised = "finished normally";
  std::optional<dusk::Wavefunction> opt_wfn;
  if (optimise) {
    std::ofstream traj;
    if (!opt_trajectory.empty()) {
      traj.open(opt_trajectory);
      if (!traj) fail("cannot write opt_trajectory '" + opt_trajectory + "'");
    }
    oo.on_step = [&](const dusk::OptStep& st) {
      if (!traj.is_open()) return;
      char c[160];
      std::snprintf(c, sizeof c, "step %d E = %.10f grms = %.3e gmax = %.3e%s", st.step, st.energy, st.grms, st.gmax,
                    st.rejected ? " rejected" : "");
      traj << xyz_text(st.molecule, c) << std::flush;
    };
    const dusk::OptResult opt = uff ? dusk::optimize_uff(mol, bond_text.empty() ? dusk::guess_bonds(mol) : dusk::parse_bonds(bond_text), oo)
                                    : dusk::optimize_scf(mol, build, oo, add);
    opt_converged = opt.converged, opt_energy = opt.energy;
    say("optimisation", "%s after %d steps", opt.converged ? "converged" : "NOT converged", opt.evaluations);
    optimised = opt.converged ? "finished normally: the structure is optimised" + (post.empty() ? "" : " with " + o.method + ", not with " + post.back()) : "NOT CONVERGED: the optimisation stopped before the forces were gone (" + opt.message + ")";
    mol = opt.molecule;
    if (opt.scf) opt_wfn = opt.scf->wfn;
    std::vector<double> e, gr, gm;
    int rejected = 0;
    for (const auto& st : opt.trajectory) e.push_back(st.energy), gr.push_back(st.grms), gm.push_back(st.gmax), rejected += st.rejected;
    std::string geo = "[";
    for (std::size_t a = 0; a < mol.atoms.size(); ++a)
      geo += (a ? ", " : "") + arr3({mol.atoms[a].position[0] / bite::bohr_per_angstrom, mol.atoms[a].position[1] / bite::bohr_per_angstrom,
                                    mol.atoms[a].position[2] / bite::bohr_per_angstrom});
    opt_out = {{"converged", boolean(opt.converged)}, {"message", str(opt.message)}, {"evaluations", num(opt.evaluations)},
               {"rejected_steps", num(rejected)}, {"cartesian", boolean(opt.cartesian)}, {"energy", num(opt.energy)},
               {"energies", arr(e)}, {"grms", arr(gr)}, {"gmax", arr(gm)}, {"final_geometry", geo + "]"}};
    if (!opt_xyz.empty()) {
      std::ofstream f(opt_xyz);
      if (!(f << xyz_text(mol, "dusk_cli task=opt, E = " + num(opt.energy)))) fail("cannot write opt_xyz '" + opt_xyz + "'");
    }
  }
  auto write_json = [&](const Obj& res) {
    const std::string json = obj(res) + "\n";
    if (out.empty()) std::fputs(json.c_str(), stdout);
    else if (std::ofstream f(out); !(f << json)) fail("cannot write out='" + out + "'");
  };
  const std::string program = str(std::string("dusk ") + dusk::version_string());
  auto input = [&] { Obj in; for (const auto& [k, v] : K.kv) in.push_back({k, str(v)}); return obj(in); };
  if (uff) {
    std::vector<int> z;
    for (const auto& a : mol.atoms) z.push_back(a.Z);
    write_json({{"program", program}, {"input", input()}, {"natoms", num(mol.atoms.size())}, {"atomic_numbers", arr(z)}, {"optimization", obj(opt_out)}, {"total_energy", num(opt_energy)}});
    say("total energy", "%.6f hartree (force field)", opt_energy);
    finish(optimised);
    return opt_converged ? 0 : 1;
  }
  Obj scan_out;
  bool search_now = searches, saddle_there = !searches;
  if (want_scan) {  // the rest runs at the last point
    const dusk::RelaxedScan r = dusk::relaxed_scan_scf(mol, build, sc, add);
    opt_converged = r.converged;
    std::vector<double> v, e, f;
    std::string frames, geo = "[";
    for (const auto& q : r.points) {
      v.push_back(q.value / scan_unit), e.push_back(q.energy), f.push_back(q.force);
      frames += xyz_text(q.molecule, "value = " + num(q.value / scan_unit) + ", E = " + num(q.energy) + (q.converged ? "" : ", not converged"));
      std::string one = "[";
      for (const auto& a : q.molecule.atoms)
        one += (one.size() > 1 ? ", " : "") + arr3({a.position[0] / bite::bohr_per_angstrom, a.position[1] / bite::bohr_per_angstrom, a.position[2] / bite::bohr_per_angstrom});
      geo += (geo.size() > 1 ? ", " : "") + one + "]";
      if (o.verbosity > 0) std::printf("scan: %10.4f  E %.8f  %d evaluations%s\n", v.back(), q.energy, q.evaluations, q.converged ? "" : ", not converged");
    }
    if (!path_files.empty()) dusk::write_scan_files(path_files, r, sc.atoms);
    if (!scan_xyz.empty()) {
      std::ofstream file(scan_xyz);
      if (!(file << frames)) fail("cannot write '" + scan_xyz + "'");
    }
    scan_out = {{"converged", boolean(r.converged)}, {"evaluations", num(r.evaluations)}, {"values", arr(v)}, {"energies", arr(e)}, {"forces", arr(f)}, {"geometries", geo + "]"}};
    mol = r.points.back().molecule;
    const auto [low, high] = std::minmax_element(e.begin(), e.end());
    const char* unit = sc.atoms.size() == 2 ? "angstrom" : "degrees";
    say("scan", "%d structures from %.4g to %.4g %s", (int)v.size(), v.front(), v.back(), unit);
    say("lowest energy", "%.6f hartree at %.4g %s", *low, v[low - e.begin()], unit);
    say("highest energy", "%.1f kcal/mol above it at %.4g %s", kcal * (*high - *low), v[high - e.begin()], unit);
    optimised = r.converged ? "finished normally: every structure is converged" : "NOT CONVERGED: a structure of the scan is not optimised";
    if (scan_saddle) {
      std::size_t k = 0;
      for (std::size_t i = 1; i < r.points.size(); ++i)
        if (r.points[i].energy > r.points[k].energy) k = i;
      if (k == 0 || k + 1 == r.points.size()) {
        std::fprintf(stderr, "dusk_cli: scan_saddle=true: the highest point of the scan is one of its ends, no search from there\n");
        search_now = false;
      } else {
        mol = r.points[k].molecule, ss.minimum = false, ss.along = {sc.atoms};
      }
    }
  }
  const auto vibrations = [&](const dusk::Frequencies& f, const dusk::Thermo& t) -> Obj {
    const Obj th = {{"temperature", num(t.temperature)}, {"pressure", num(t.pressure)},
                    {"symmetry_number", num(t.symmetry_number)}, {"symmetry_detected", boolean(t.symmetry_detected)},
                    {"qrrho_entropy", boolean(t.qrrho_entropy)}, {"qrrho_enthalpy", boolean(t.qrrho_enthalpy)},
                    {"qrrho_freq0", num(t.qrrho_freq0)}, {"qrrho_bav", num(t.qrrho_bav)},
                    {"rotational_constants", arr3(t.rotational_constants)},
                    {"energy", num(t.energy)}, {"zpe", num(t.zpe)}, {"e_trans", num(t.e_trans)}, {"e_rot", num(t.e_rot)},
                    {"e_vib", num(t.e_vib)}, {"s_elec", num(t.s_elec)}, {"s_trans", num(t.s_trans)},
                    {"s_rot", num(t.s_rot)}, {"s_vib", num(t.s_vib)}, {"cv", num(t.cv)}, {"u", num(t.u)},
                    {"h", num(t.h)}, {"s", num(t.s)}, {"g", num(t.g)}};
    return {{"linear", boolean(f.linear)}, {"imaginary", num(f.imaginary)},
            {"frequencies", arr(f.frequencies)}, {"reduced_masses", arr(f.reduced_masses)},
            {"masses", arr(f.masses)}, {"thermo", obj(th)}};
  };
  Obj path_out;
  if (search_now) {  // the rest runs at the highest transition state of the route, or the lowest one found
    const dusk::Options all = o;
    if (all.threads > 0) omp_set_num_threads(all.threads);  // the model's own work too
    if (po.workers > 1) o.threads = 0, o.memory_mb /= po.workers;  // the threads are those the search gives each worker
    if (!path_external.empty()) po.search = dusk::external_forces(path_external);
    else if (path_rough && lower(o.method) != "hf" && o.grid_level > 1)
      po.rough = [&](const dusk::Molecule& m) {
        dusk::SCF s = build(m);
        s.options() = dusk::rough_options(s.options());
        return s;
      };
    o.verbosity = std::max(0, o.verbosity - 1);
    std::ofstream points;
    if (!path_points.empty()) {
      points.open(path_points);
      if (!points) fail("cannot write path_points '" + path_points + "'");
      points.precision(12);
    }
    if (points.is_open())
      po.on_point = [&](const dusk::Molecule& m, const dusk::EnergyGradient& e) {  // energy; per atom Z, position, gradient (atomic units)
        points << m.atoms.size() << ' ' << e.energy << '\n';
        for (std::size_t a = 0; a < m.atoms.size(); ++a) {
          points << m.atoms[a].Z;
          for (int k = 0; k < 3; ++k) points << ' ' << m.atoms[a].position[k];
          for (int k = 0; k < 3; ++k) points << ' ' << e.gradient(a, k);
          points << '\n';
        }
        points.flush();
      };
    if (!path_start.empty()) {
      std::ifstream f(path_start);
      if (!f) fail("cannot open path_start '" + path_start + "'");
      for (std::string line; std::getline(f, line);) {
        if (trim(line).empty()) continue;
        const int n = std::atoi(line.c_str());
        std::string dummy;
        std::getline(f, dummy);
        dusk::Molecule m = mol;
        if (n != (int)mol.atoms.size()) fail(path_start + ": every structure needs the " + std::to_string(mol.atoms.size()) + " atoms of xyz=");
        for (auto& a : m.atoms) {
          std::string el;
          if (!(f >> el >> a.position[0] >> a.position[1] >> a.position[2])) fail(path_start + ": expected element x y z");
          if (bite::atomic_number(el) != a.Z) fail(path_start + ": the atoms are not in the order of xyz=");
          for (double& x : a.position) x *= bite::bohr_per_angstrom;
          std::getline(f, dummy);
        }
        po.start.push_back(std::move(m));
      }
      if (po.start.size() < 3) fail("path_start needs at least 3 structures");
    }
    po.frequencies = want_freq, po.thermo = to;
    dusk::Exploration ex;
    ex.ways = ss, ex.depth = explore_depth;
    const auto search_t0 = std::chrono::steady_clock::now();
    const dusk::PathResult r = want_explore ? dusk::explore_scf(mol, xyz_end.empty() ? std::optional<dusk::Molecule>() : mol_end, build, ex, po, add)
                               : want_path  ? dusk::find_path_scf(mol, mol_end, build, po, add)
                                            : dusk::find_saddles_scf(mol, build, ss, po, add);
    if (r.minima.empty() && r.saddles.empty()) path_files.clear();
    if (!path_files.empty())
      dusk::write_path_files(path_files, r, {task, o.method, basis_name, std::chrono::duration<double>(std::chrono::steady_clock::now() - search_t0).count()});
    o = all;
    opt_converged = opt_converged && r.connected;
    const auto geometry = [&](const dusk::Molecule& m) {
      std::string g = "[";
      for (const auto& a : m.atoms)
        g += (g.size() > 1 ? ", " : "") + arr3({a.position[0] / bite::bohr_per_angstrom, a.position[1] / bite::bohr_per_angstrom, a.position[2] / bite::bohr_per_angstrom});
      return g + "]";
    };
    const auto list = [](const std::vector<std::string>& v) {
      std::string t = "[";
      for (const std::string& x : v) t += (t.size() > 1 ? ", " : "") + x;
      return t + "]";
    };
    std::vector<std::string> minima, saddles, route, chosen;
    const auto pairs = [&](const std::vector<std::pair<int, int>>& v, bool names) {
      std::string t = names ? "" : "[";
      for (const auto& [i, j] : v) {
        const auto one = [&](int a) { return std::string(bite::element_symbol(mol.atoms[a].Z)) + std::to_string(a + 1); };
        t += names ? (t.empty() ? "" : ", ") + one(i) + "-" + one(j) : (t.size() > 1 ? ", [" : "[") + std::to_string(i + 1) + ", " + std::to_string(j + 1) + "]";
      }
      return names ? t : t + "]";
    };
    if (want_explore) {
      std::FILE* to = out.empty() ? stderr : stdout;
      const auto rel = [&](double e) { return kcal * (e - r.minima[0].energy); };
      const auto g = [&](const std::optional<dusk::Vibrations>& v) {
        char c[24];
        if (!v || !r.minima[0].vibrations) return std::string("       -");
        std::snprintf(c, sizeof c, "%8.1f", kcal * (v->thermo.g - r.minima[0].vibrations->thermo.g));
        return std::string(c);
      };
      std::fprintf(to, "\nMinima: %d. Transition states below %.0f kcal/mol: %d (kcal/mol above minimum 0; G at %.0f K)\n", (int)r.minima.size(), ts_max_barrier, (int)r.selection.size(), po.thermo.temperature);
      if (!r.selection.empty()) std::fprintf(to, "  ts  from   to         E        G  E(from)    E(to)  imaginary/cm-1  what happens\n");
      for (int k : r.selection) {
        const auto& t = r.saddles[k];
        std::string what = t.formed.empty() && t.broken.empty() ? "conformer change" : "", im = "-";
        if (!t.formed.empty()) what += "forms " + pairs(t.formed, true);
        if (!t.broken.empty()) what += (what.empty() ? "" : "; ") + std::string("breaks ") + pairs(t.broken, true);
        if (t.vibrations) {
          im.clear();
          for (double f : t.vibrations->frequencies.frequencies)
            if (f < 0) im += (im.empty() ? "" : ", ") + std::to_string((int)std::lround(f));
          if (im.empty()) im = "none";
        }
        std::fprintf(to, "%4d %5d %4d  %8.1f %s %8.1f %8.1f  %14s  %s\n", k, t.from, t.to, rel(t.energy), g(t.vibrations).c_str(), rel(r.minima[t.from].energy), rel(r.minima[t.to].energy), im.c_str(), what.c_str());
      }
      for (std::size_t k = 0; k < r.routes.size(); ++k) {
        std::string way = "0";
        for (const auto& s : r.routes[k].steps) way += (s.saddle >= 0 ? " -(ts " + std::to_string(s.saddle) + ")- " : " - ") + std::to_string(s.to);
        std::fprintf(to, "Route %d, barrier %.1f: %s\n", (int)k + 1, kcal * r.routes[k].barrier, way.c_str());
      }
      if (r.trivial > 0) std::fprintf(to, "%d trivial transition states left out: ts_trivial=true shows them.\n", r.trivial);
      if (!r.unconnected.empty()) {
        std::fprintf(to, "Reached uphill, but no transition state found on the way (minimum, kcal/mol):");
        for (int k : r.unconnected) std::fprintf(to, " %d, %.1f%s;", k, rel(r.minima[k].energy), r.minima[k].converged ? "" : " (not converged)");
        std::fprintf(to, "\n");
      }
      std::fprintf(to, "%s; %d energies and gradients\n\n", r.message.c_str(), r.evaluations);
    } else if (want_ts) {
      // stdout belongs to the JSON unless it goes to a file
      std::FILE* to = out.empty() ? stderr : stdout;
      std::fprintf(to, "\nTransition states out of this minimum below %.0f kcal/mol: %d (electronic energies; half-life at 298 K from the barrier alone)\n",
                   ts_max_barrier, (int)r.selection.size());
      if (!r.selection.empty()) std::fprintf(to, "  no  barrier  reaction  half-life  what happens (kcal/mol)\n");
      for (std::size_t k = 0; k < r.selection.size(); ++k) {
        const auto& t = r.saddles[r.selection[k]];
        const double up = kcal * (t.energy - r.minima[0].energy), dn = kcal * (r.minima[t.to].energy - r.minima[0].energy);
        const double half = std::log(2.0) / (6.2124e12 * std::exp(-up / 0.592484));  // Eyring, kT/h and RT at 298.15 K
        char time[32];
        const std::pair<double, const char*> units[] = {{3.156e7, "years"}, {86400, "days"}, {3600, "h"}, {60, "min"}, {1, "s"}, {1e-3, "ms"}, {1e-6, "us"}, {0, "< 1 us"}};
        for (const auto& [size, name] : units)
          if (half >= size) {
            size > 0 ? std::snprintf(time, sizeof time, half / size > 9999 ? "%.0e %s" : "%.3g %s", half / size, name) : std::snprintf(time, sizeof time, "%s", name);
            break;
          }
        std::string what = t.formed.empty() && t.broken.empty() ? "conformer change" : "";
        if (!t.formed.empty()) what += "forms " + pairs(t.formed, true);
        if (!t.broken.empty()) what += (what.empty() ? "" : "; ") + std::string("breaks ") + pairs(t.broken, true);
        std::fprintf(to, "  %2d  %7.1f  %8.1f  %-10s %s\n", (int)k + 1, up, dn, time, (what + (r.minima[t.to].converged ? "" : " (product not converged)")).c_str());
      }
      if (r.trivial > 0) std::fprintf(to, "%d trivial left out (equivalent atoms change places, below 10 kcal/mol): ts_trivial=true shows them.\n", r.trivial);
      if (!r.unconnected.empty()) {
        std::fprintf(to, "Reached uphill, but no transition state found on the way (reaction energy, kcal/mol):");
        for (int k : r.unconnected) std::fprintf(to, " %.1f%s", kcal * (r.minima[k].energy - r.minima[0].energy), r.minima[k].converged ? "" : " (not converged)");
        std::fprintf(to, "\n");
      }
      if (r.message != "transition state found") std::fprintf(to, "%s\n", r.message.c_str());
      std::fprintf(to, "A selection, not all there are: ts_directions and path_explore look further.\n\n");
    }
    for (int k : r.selection) chosen.push_back(num(k));
    std::vector<std::string> open;
    for (int k : r.unconnected) open.push_back(num(k));
    std::string frames, tops;
    const auto with_vibrations = [&](Obj one, const std::optional<dusk::Vibrations>& v) {
      if (v) one.push_back({"frequencies", obj(vibrations(v->frequencies, v->thermo))});
      return obj(one);
    };
    for (const auto& m : r.minima) minima.push_back(with_vibrations({{"energy", num(m.energy)}, {"converged", boolean(m.converged)}, {"geometry", geometry(m.molecule)}}, m.vibrations));
    for (const auto& t : r.saddles) {
      saddles.push_back(with_vibrations({{"energy", num(t.energy)}, {"curvature", num(t.curvature)}, {"from", num(t.from)}, {"to", num(t.to)}, {"formed", pairs(t.formed, false)}, {"broken", pairs(t.broken, false)}, {"geometry", geometry(t.molecule)}}, t.vibrations));
      if (!want_ts) tops += xyz_text(t.molecule, "transition state between minima " + std::to_string(t.from) + " and " + std::to_string(t.to) + ", E = " + num(t.energy));
    }
    for (int k : r.selection)
      if (want_ts) {
        const auto& t = r.saddles[k];
        tops += xyz_text(t.molecule, "barrier " + num(kcal * (t.energy - r.minima[0].energy)) + " kcal/mol, forms " + pairs(t.formed, true) + ", breaks " + pairs(t.broken, true));
      }
    for (const auto& t : r.route) route.push_back(obj({{"from", num(t.from)}, {"to", num(t.to)}, {"saddle", num(t.saddle)}}));
    std::vector<double> e, d, at;
    for (const auto& i : r.images) {
      e.push_back(i.energy), d.push_back(i.error), at.push_back(i.s);
      frames += xyz_text(i.molecule, "s = " + num(i.s) + " bohr, E = " + num(i.energy));
    }
    for (const auto& [name, text] : {std::pair{path_xyz, frames}, std::pair{path_saddles, tops}})
      if (!name.empty()) {
        std::ofstream f(name);
        if (!(f << text)) fail("cannot write '" + name + "'");
      }
    path_out = {{"connected", boolean(r.connected)}, {"message", str(r.message)}, {"barrier", num(r.barrier)}, {"evaluations", num(r.evaluations)},
                {"rounds", num(r.rounds)}, {"minima", list(minima)}, {"transition_states", list(saddles)}, {"route", list(route)}, {"selection", list(chosen)}, {"trivial_left_out", num(r.trivial)}, {"unconnected", list(open)},
                {"path_length", arr(at)}, {"path_energies", arr(e)}, {"path_errors", arr(d)}};
    const dusk::PathSaddle* ts = nullptr;
    if (want_ts && !r.selection.empty()) ts = &r.saddles[r.selection[0]];
    if (!want_path && !want_ts)
      for (const auto& t : r.saddles)
        if ((!ss.minimum || (t.from == 0 && t.to != 0)) && (!ts || t.energy < ts->energy)) ts = &t;
    bool on_route = false;
    for (const auto& t : r.route)
      if (t.saddle >= 0 && (!on_route || r.saddles[t.saddle].energy > ts->energy)) ts = &r.saddles[t.saddle], on_route = true;
    saddle_there = saddle_there || ts;
    if (ts) mol = ts->molecule;
    // energies of the summary: relative to the start, or for a guess of a transition state from the minimum on either side
    const auto above = [&](const auto& x, int k) {
      const dusk::PathMinimum& m = r.minima[k];
      std::string s = text("%.1f kcal/mol", kcal * (x.energy - m.energy));
      if (x.vibrations && m.vibrations) s += text(", free energy %.1f", kcal * (x.vibrations->thermo.g - m.vibrations->thermo.g)) + text(" at %.0f K", to.temperature);
      return s;
    };
    if (want_ts) say("transition states", "%d below %.0f kcal/mol", (int)r.selection.size(), ts_max_barrier);
    if (ts && ts->from >= 0 && ts->to >= 0) {
      if (!on_route && !ss.minimum) {
        summary.push_back({"barrier from one side", above(*ts, ts->from)});
        summary.push_back({"from the other side", above(*ts, ts->to)});
      } else {
        summary.push_back({on_route || !want_ts ? "barrier" : "lowest barrier", above(*ts, on_route ? 0 : ts->from)});
        summary.push_back({"reaction energy", above(r.minima[on_route ? r.route.back().to : ts->to], on_route ? 0 : ts->from)});
      }
      if (ts->vibrations) say("imaginary frequencies", "%d, lowest frequencies %s cm^-1", ts->vibrations->frequencies.imaginary, lowest(ts->vibrations->frequencies.frequencies).c_str());
    }
    optimised = !r.connected ? "NOT FOUND: " + r.message : want_path || on_route ? "finished normally: the two structures are connected"
              : "finished normally: " + (r.selection.size() > 1 ? std::to_string(r.selection.size()) + " transition states" : std::string("transition state")) + " found";
  }
  const bite::Basis basis = dusk::load_basis(mol, basis_name);
  dusk::SCF scf = build(mol);
  if (opt_wfn) scf.set_guess(*opt_wfn);

  // ---- SCF ----
  dusk::Result r = scf.run();
  const dusk::Molecule& m = scf.molecule();  // with the ECP cores
  if (!symmetry_ops.empty()) {
    std::fprintf(stderr, "dusk_cli: symmetry: order %d used in the SCF\n", r.symmetry_order);
    if (r.symmetry_broken)
      std::fprintf(stderr, "dusk_cli: warning: symmetry dropped during the SCF (a spin density does not have it)\n");
  }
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
  if (!symmetry_ops.empty())
    scf_out.insert(scf_out.end(), {{"symmetry_order", num(r.symmetry_order)}, {"symmetry_broken", boolean(r.symmetry_broken)}});
  std::vector<int> z, zeff;
  for (std::size_t a = 0; a < m.atoms.size(); ++a) z.push_back(m.atoms[a].Z), zeff.push_back(static_cast<int>(m.z_eff(a)));
  Obj res = {{"program", program},
             {"input", input()},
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
  if (optimise) res.push_back({"optimization", obj(opt_out)});
  if (search_now) res.push_back({want_explore ? "exploration" : want_path ? "reaction_path" : "saddle_search", obj(path_out)});
  if (want_scan) res.push_back({"scan", obj(scan_out)});
  const std::size_t details = summary.size();
  if (want_freq && !searches) {  // a search has those of all its transition states. At the final geometry; the reference SCF starts from the orbitals of the SCF above
    bool first = true;
    const auto freq_t0 = std::chrono::steady_clock::now();
    dusk::HessianResult h;
    if (freq_analytic) {
      h = dusk::hessian_analytic(scf, r, hao);
      if (add) {  // D3, D4: central differences of the analytic gradient (no SCF), silent: its lines would show the dispersion energy alone
        ho.verbosity = 0;
        const dusk::HessianResult d = dusk::hessian_fd(mol, add, ho);
        h.energy += d.energy;
        for (std::size_t k = 0; k < h.gradient.a.size(); ++k) h.gradient.a[k] += d.gradient.a[k];
        for (std::size_t k = 0; k < h.hessian.a.size(); ++k) h.hessian.a[k] += d.hessian.a[k];
      }
    } else {
      h = dusk::hessian_fd_scf(mol, [&](const dusk::Molecule& at) {
        dusk::SCF s = build(at);
        if (first) s.set_guess(r.wfn);
        first = false;
        return s;
      }, ho, add);
    }
    const double freq_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - freq_t0).count();
    const dusk::Frequencies f = dusk::frequencies(h.molecule, h.hessian);
    if (f.imaginary > 0)  // a saddle point or an unconverged optimisation: the thermochemistry leaves those modes out
      std::fprintf(stderr, "dusk_cli: warning: %d imaginary frequenc%s (not a minimum), left out of the thermochemistry\n",
                   f.imaginary, f.imaginary == 1 ? "y" : "ies");
    const dusk::Thermo t = dusk::thermo(h.molecule, f, h.energy, to);
    Obj fo = {{"method", str(freq_analytic ? "analytic" : "fd")}, {"step", num(ho.step)}, {"evaluations", num(h.evaluations)},
              {"cphf_iterations", num(h.cphf_iterations)}, {"cphf_residual", num(h.cphf_residual)}, {"seconds", num(freq_seconds)}, {"asymmetry", num(h.asymmetry)},
              {"energy", num(h.energy)}};
    for (auto& entry : vibrations(f, t)) fo.push_back(std::move(entry));
    if (freq_hessian) {
      std::string rows = "[";
      for (std::size_t i = 0; i < h.hessian.rows; ++i)
        rows += (i ? ", " : "") + arr(std::vector<double>(h.hessian.a.begin() + i * h.hessian.cols,
                                                          h.hessian.a.begin() + (i + 1) * h.hessian.cols));
      fo.push_back({"hessian", rows + "]"});
    }
    res.push_back({"frequencies", obj(fo)});
    if (!freq_molden.empty()) dusk::write_molden(freq_molden, h.molecule, f);
    summary.push_back({"imaginary frequencies", num(f.imaginary) + (f.imaginary == 0 ? "" : ", which atoms move: " + (freq_molden.empty() ? "run again with freq_molden=" : "the first in " + freq_molden))});
    if (!f.frequencies.empty()) say("lowest frequencies", "%s cm^-1", lowest(f.frequencies).c_str());
    say("H and G at " + text("%g K", t.temperature), "%.6f and %.6f hartree", t.h, t.g);
    double gmax = 0;
    for (std::size_t a = 0; a < h.gradient.rows; ++a) gmax = std::max(gmax, std::hypot(h.gradient(a, 0), h.gradient(a, 1), h.gradient(a, 2)));
    if (!opt_converged) {
    } else if (gmax > dusk::OptConvergence::loose().gmax) optimised = "finished, but the structure is not optimised: the frequencies mean little (task=opt+freq)";
    else if (f.frequencies.empty()) optimised = "finished normally: a single atom has no vibrations";
    else if (f.imaginary == 0) optimised = "finished normally: this is a minimum";
    else if (f.imaginary == 1) optimised = "finished normally: this is not a minimum but a transition state (one imaginary frequency)";
    else optimised = "finished normally: this is neither a minimum nor a transition state (" + std::to_string(f.imaginary) + " imaginary frequencies)";
  }

  double e_method = r.energy;  // the SCF energy, or the double-hybrid total
  if (dusk::is_double_hybrid(o.method)) {
    std::unique_ptr<bite::Basis> ri;
    if (lower(dh_aux) != "none") ri = std::make_unique<bite::Basis>(aux_by_name(mol, basis, dh_aux));
    const auto x =
        dusk::double_hybrid(scf, r, {.aux_basis = ri.get(), .frozen_core = frozen_core_in, .relaxed_density = want_relaxed});
    e_method = x.e_total;
    Obj dh = {{"e_scf", num(x.e_scf)}, {"e_mp2_os", num(x.e_mp2_os)}, {"e_mp2_ss", num(x.e_mp2_ss)},
              {"c_os", num(x.c_os)}, {"c_ss", num(x.c_ss)}, {"e_pt2", num(x.e_pt2)},
              {"e_dispersion", num(x.e_dispersion)}, {"e_total", num(x.e_total)},
              {"frozen_core", num(x.frozen_core)}, {"aux_basis", str(dh_aux)}};
    if (want_relaxed) {
      dh.push_back({"densities", obj({{"relaxed", P.density(sum(x.D_relaxed))}})});
      dump.add("double_hybrid_relaxed", x.D_relaxed);
    }
    res.push_back({"double_hybrid", obj(dh)});
  }
  res.push_back({"energy", num(e_method)});
  auto rows_of = [&](const dusk::Matrix& g) {
    std::string rows = "[";
    for (std::size_t a = 0; a < g.rows; ++a) rows += (a ? ", " : "") + arr3({g(a, 0), g(a, 1), g(a, 2)});
    return rows + "]";
  };
  dusk::Matrix g_disp;
  double e_disp = 0;
  if (dispersion == "d4") {
    const dusk::D4Result d4 = dusk::d4_dispersion(m, d4_params, m.charge, want_gradient);
    e_disp = d4.energy;
    Obj d4_out = {{"model", str("d4")}, {"parameters", str(d4_name)}, {"energy", num(d4.energy)}, {"e2", num(d4.e2)}, {"e3", num(d4.e3)}};
    if (want_gradient) g_disp = d4.gradient, d4_out.push_back({"gradient", rows_of(g_disp)});
    res.push_back({"dispersion", obj(d4_out)});
    res.push_back({"energy_with_dispersion", num(e_method + d4.energy)});
  }
  if (dispersion == "d3bj" || dispersion == "d3zero") {
    const dusk::D3Result d3 = dusk::d3_dispersion(m, d3_params, want_gradient);
    e_disp = d3.energy;
    Obj d3_out = {{"model", str(dispersion)}, {"parameters", str(d3_name)}, {"atm", d3_atm ? "true" : "false"},
                  {"energy", num(d3.energy)}, {"e2", num(d3.e2)}, {"e3", num(d3.e3)}};
    if (want_gradient) g_disp = d3.gradient, d3_out.push_back({"gradient", rows_of(g_disp)});
    res.push_back({"dispersion", obj(d3_out)});
    res.push_back({"energy_with_dispersion", num(e_method + d3.energy)});
  }
  if (want_eeq) res.push_back({"eeq_charges", arr(dusk::eeq_charges(m))});
  double e_total = e_method + e_disp;  // or that of the last method of post=, without dispersion
  if (want_gradient) {
    dusk::Matrix g = scf.gradient(r, grid_response);
    res.push_back({"gradient", rows_of(g)});
    if (!g_disp.a.empty()) {
      for (std::size_t k = 0; k < g.a.size(); ++k) g.a[k] += g_disp.a[k];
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
    std::vector<double> ev;
    for (const auto& s : x.states) ev.push_back(s.energy * 27.211386245988);
    summary.push_back({"excitation energies", lowest(ev, "%.2f") + " eV"});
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
  const int frozen_core = auto_core ? dusk::chemical_core(scf.molecule()) : frozen_core_in;
  cco.frozen_core = lo.frozen_core = frozen_core;
  if (!post.empty()) {
    if (auto_core && frozen_core >= std::min(r.wfn.nalpha, r.wfn.nbeta) && std::min(r.wfn.nalpha, r.wfn.nbeta) > 0)
      fail("frozen_core=auto leaves no electrons to correlate (" + std::to_string(frozen_core) + " core orbitals): set frozen_core=0");
    const bool moved = auto_core && r.converged && dusk::core_first(scf, r.wfn);  // the lowest orbitals are not always the core (Zn 3s below Si 2p)
    say("frozen core", "%d orbital%s%s", frozen_core, frozen_core == 1 ? "" : "s", !auto_core ? " (as given: the lowest)" : moved ? " (not the lowest: the core of each element)" : "");
    const std::string set = lower(basis_name);
    if (auto_core && frozen_core > 0 && (set.find("pcv") != std::string::npos || set.find("pwcv") != std::string::npos))
      summary.push_back({"", "this basis has functions for the core: frozen_core=0 correlates it"});
  }
  for (const auto& t : post) {
    Obj p;
    Obj dd;
    auto density = [&](const std::string& kind, const std::array<dusk::Matrix, 2>& Dm) {
      dd.push_back({kind, P.density(sum(Dm))});
      dump.add(t + "_" + kind, Dm);
    };
    if (t == "mp2") {
      const auto x = dusk::mp2(scf, r, {.frozen_core = frozen_core, .relaxed = want_relaxed});
      e_total = x.e_total;
      p = {{"e_hf", num(x.e_hf)}, {"e_corr", num(x.e_corr)}, {"e_same_spin", num(x.e_same_spin)},
           {"e_opposite_spin", num(x.e_opposite_spin)}, {"e_singles", num(x.e_singles)}, {"e_total", num(x.e_total)}};
      if (want_unrelaxed) density("unrelaxed", x.D_unrelaxed);
      if (want_relaxed) density("relaxed", x.D_relaxed);
    } else if (t.rfind("mp", 0) == 0) {
      const auto method = t == "mp3" ? dusk::MPnMethod::MP3 : t == "mp4sdq" ? dusk::MPnMethod::MP4SDQ : dusk::MPnMethod::MP4;
      const auto x = dusk::mpn(scf, r, {.method = method, .frozen_core = frozen_core, .density = want_unrelaxed});
      e_total = x.e_total;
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
      e_total = x.e_total;
      p = {{"e_hf", num(x.e_hf)}, {"e_ccsd_corr", num(x.e_ccsd_corr)}, {"e_triples", num(x.e_triples)},
           {"e_ccsd", num(x.e_ccsd)}, {"e_total", num(x.e_total)}, {"iterations", num(x.iterations)},
           {"iterations_lambda", num(x.iterations_lambda)}};
      if (want_unrelaxed) density("unrelaxed", x.D);
      if (want_relaxed) density("relaxed", x.D_relaxed);
    } else if (t == "df-mp2" && (want_unrelaxed || want_relaxed)) {  // RI-MP2 (MP2Options::aux_basis) with its densities
      const auto x = dusk::mp2(scf, r, {.frozen_core = frozen_core, .relaxed = want_relaxed, .aux_basis = caux.get()});
      e_total = x.e_total;
      p = {{"e_hf", num(x.e_hf)}, {"e_corr", num(x.e_corr)}, {"e_same_spin", num(x.e_same_spin)},
           {"e_opposite_spin", num(x.e_opposite_spin)}, {"e_singles", num(x.e_singles)}, {"e_total", num(x.e_total)},
           {"naux", num(caux->nbf())}};
      if (want_unrelaxed) density("unrelaxed", x.D_unrelaxed);
      if (want_relaxed) density("relaxed", x.D_relaxed);
    } else if (t[0] == 'd') {
      const bool df_density = t == "df-ccsd" && want_unrelaxed;
      const auto x = dusk::df_correlation(scf, r, {.aux_basis = caux.get(), .frozen_core = frozen_core,
                                                   .ccsd = t != "df-mp2", .triples = t == "df-ccsd(t)",
                                                   .conv_energy = cco.conv_energy, .conv_residual = cco.conv_residual,
                                                   .max_iter = cco.max_iter, .open_shell = open,
                                                   .density = df_density});
      if (df_density) density("unrelaxed", x.D);
      const double corr = t == "df-mp2" ? x.e_mp2 : x.e_ccsd + x.e_triples;
      p = {{"e_hf", num(x.e_hf)}, {"e_mp2", num(x.e_mp2)}, {"e_mp2_os", num(x.e_mp2_os)}, {"e_mp2_ss", num(x.e_mp2_ss)},
           {"e_mp2_singles", num(x.e_mp2_singles)}, {"e_ccsd", num(x.e_ccsd)}, {"e_triples", num(x.e_triples)}, {"e_total", num(e_total = x.e_hf + corr)},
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
           {"e_total", num(e_total = x.e_hf + corr)}, {"n_lno", arr(x.n_lno)}, {"nvir", num(x.nvir)}};
      if (want_unrelaxed) density("unrelaxed", t == "lmp2" ? x.D_mp2 : x.D_ccsd);
    }
    if (!dd.empty()) p.push_back({"densities", obj(dd)});
    p.push_back({"frozen_core", num(frozen_core)});
    post_out.push_back({t, obj(p)});
  }
  if (!post.empty()) res.push_back({"post", obj(post_out)});
  res.push_back({"total_energy", num(e_total)});

  write_json(res);
  if (!search_now && !want_scan) {
    const std::size_t end = summary.size();
    if (!optimise) say("SCF", "%s after %d iterations", r.converged ? "converged" : "NOT converged", r.iterations);
    say("total energy", "%.6f hartree%s", e_total, !post.empty() ? (" (" + post.back() + (dispersion != "none" ? ", without dispersion)" : ")")).c_str() : dispersion != "none" ? text(" (dispersion %.6f included)", e_disp).c_str() : "");
    const std::array<double, 3> mu = P.dipole(D);
    say(post.empty() ? "dipole moment" : "dipole moment (SCF)", "%.2f debye%s", 2.541746 * std::hypot(mu[0], mu[1], mu[2]), charge ? " (of an ion: depends on the origin)" : "");
    const auto& eps0 = r.wfn.eps[0];
    const auto& eps1 = r.wfn.eps[r.wfn.unrestricted];
    const int na = r.wfn.nalpha, nb = r.wfn.nbeta;
    const bool one_set = r.wfn.restricted_open;  // ROHF: the same energies in both spins, eps1[nb] is the singly occupied orbital
    if (na > 0 && na < (int)eps0.size())
      say("HOMO and LUMO", "%.2f and %.2f eV", 27.211386 * std::max(eps0[na - 1], nb > 0 ? eps1[nb - 1] : -1e300), 27.211386 * (one_set ? eps0[na] : std::min(eps0[na], eps1[nb])));
    if (r.wfn.unrestricted) say("S^2", "%.3f (%.3f without spin contamination)", std::abs(r.s_squared), 0.25 * (mult * mult - 1));
    std::rotate(summary.begin() + details, summary.begin() + end, summary.end());  // before the vibrations and excitations
  }
  finish(r.converged ? optimised : "NOT CONVERGED: the SCF stopped after " + std::to_string(r.iterations) + " iterations, do not use these numbers");
  return r.converged && opt_converged ? 0 : 1;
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
