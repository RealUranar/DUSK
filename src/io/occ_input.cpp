// Reader for occ's TOML input (include/dusk/occ_input.hpp). The key list is the one occ's reader takes
// (github.com/peterspackman/occ, src/io/occ_input.cpp and include/occ/io/occ_input.h at commit 3058350); only the
// format was taken from there, no code. The TOML parser below is DUSK's own and covers the subset such files use.
#include "dusk/occ_input.hpp"
#include "dusk/mp2.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>

#include <bite/basis_io.hpp>
#include <bite/ecp.hpp>

namespace dusk {
namespace detail {
std::filesystem::path basis_file(const std::string& name_or_file);  // src/core/molecule.cpp
}

namespace {

// ---------------------------------------------------------------- TOML subset

struct Value {
  enum Kind { String, Integer, Float, Boolean, Array } kind = String;
  std::string s;
  long long i = 0;
  double f = 0;
  bool b = false;
  std::vector<Value> items;
  int line = 0;
};

const char* kind_name(Value::Kind k) {
  switch (k) {
    case Value::String: return "a string";
    case Value::Integer: return "an integer";
    case Value::Float: return "a float";
    case Value::Boolean: return "a boolean";
    default: return "an array";
  }
}

using Table = std::map<std::string, Value>;

struct Document {
  std::map<std::string, Table> tables;      // "" is the top level; "a.b" a nested table
  std::map<std::string, int> header_line;   // tables that have a [header]
};

[[noreturn]] void fail_at(const std::string& label, int line, const std::string& what) {
  throw std::runtime_error(label + (line > 0 ? ":" + std::to_string(line) : "") + ": " + what);
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return (char)std::tolower(c); });
  return s;
}

class Parser {
 public:
  Parser(std::string_view text, const std::string& label) : text_(text), label_(label) {}

  Document parse() {
    Document doc;
    doc.tables[""];
    std::string table;
    for (;;) {
      skip_blank();
      if (eof()) break;
      if (peek() == '[') {
        const int at = line_;
        ++pos_;
        if (peek() == '[') fail("arrays of tables ([[name]]) are not supported by DUSK's TOML reader");
        table = join(key_path());
        skip_spaces();
        if (peek() != ']') fail("expected ']' after the table name");
        ++pos_;
        if (!doc.header_line.emplace(table, at).second) fail("table [" + table + "] is defined twice");
        doc.tables[table];
      } else {
        const int at = line_;
        const std::vector<std::string> path = key_path();
        skip_spaces();
        if (peek() != '=') fail("expected '=' after the key '" + join(path) + "'");
        ++pos_;
        skip_spaces();
        Value v = value();
        v.line = at;
        std::string t = table;
        for (std::size_t k = 0; k + 1 < path.size(); ++k) t += (t.empty() ? "" : ".") + path[k];
        if (!doc.tables[t].emplace(path.back(), std::move(v)).second)
          fail_at(label_, at, "the key '" + (t.empty() ? "" : t + ".") + path.back() + "' is set twice");
      }
      end_of_line();
    }
    return doc;
  }

 private:
  std::string_view text_;
  const std::string& label_;
  std::size_t pos_ = 0;
  int line_ = 1;

  [[noreturn]] void fail(const std::string& what) const { fail_at(label_, line_, what); }
  bool eof() const { return pos_ >= text_.size(); }
  char peek(std::size_t ahead = 0) const { return pos_ + ahead < text_.size() ? text_[pos_ + ahead] : '\0'; }

  static std::string join(const std::vector<std::string>& path) {
    std::string out;
    for (const std::string& p : path) out += (out.empty() ? "" : ".") + p;
    return out;
  }

  void skip_spaces() {
    while (peek() == ' ' || peek() == '\t' || peek() == '\r') ++pos_;
  }
  void skip_comment() {
    if (peek() == '#')
      while (!eof() && peek() != '\n') ++pos_;
  }
  // spaces, comments and line ends
  void skip_blank() {
    for (;;) {
      skip_spaces();
      skip_comment();
      if (peek() != '\n') return;
      ++pos_, ++line_;
    }
  }
  void end_of_line() {
    skip_spaces();
    skip_comment();
    if (eof()) return;
    if (peek() != '\n') {
      const std::size_t end = std::min(text_.find_first_of("\r\n", pos_), text_.size());
      fail("unexpected text after the value: '" + std::string(text_.substr(pos_, end - pos_)) + "'");
    }
  }

  std::vector<std::string> key_path() {
    std::vector<std::string> path;
    for (;;) {
      skip_spaces();
      if (peek() == '"' || peek() == '\'') {
        path.push_back(string());
      } else {
        std::string key;
        while (std::isalnum((unsigned char)peek()) || peek() == '_' || peek() == '-') key += text_[pos_++];
        if (key.empty()) fail("expected a key (letters, digits, '_' and '-', or a quoted string)");
        path.push_back(key);
      }
      skip_spaces();
      if (peek() != '.') return path;
      ++pos_;
    }
  }

  std::string string() {
    const char quote = text_[pos_];
    if (peek(1) == quote && peek(2) == quote) fail("multi-line strings are not supported by DUSK's TOML reader");
    ++pos_;
    std::string out;
    for (;;) {
      if (eof() || peek() == '\n') fail("a string is not closed");
      const char c = text_[pos_++];
      if (c == quote) return out;
      if (c != '\\' || quote == '\'') {
        out += c;
        continue;
      }
      const char e = eof() ? '\0' : text_[pos_++];
      switch (e) {
        case '"': out += '"'; break;
        case '\\': out += '\\'; break;
        case 'n': out += '\n'; break;
        case 't': out += '\t'; break;
        case 'r': out += '\r'; break;
        case 'b': out += '\b'; break;
        case 'f': out += '\f'; break;
        default:
          fail(std::string("the escape '\\") + e + "' is not supported in a string (write a path with '/' or in single quotes)");
      }
    }
  }

  Value value() {
    Value v;
    v.line = line_;
    const char c = peek();
    if (c == '"' || c == '\'') {
      v.kind = Value::String;
      v.s = string();
    } else if (c == '[') {
      v.kind = Value::Array;
      ++pos_;
      for (;;) {
        skip_blank();
        if (eof()) fail("an array is not closed");
        if (peek() == ']') break;
        v.items.push_back(value());
        skip_blank();
        if (peek() == ',') {
          ++pos_;
        } else if (peek() != ']') {
          fail(eof() ? "an array is not closed" : "expected ',' or ']' in an array");
        }
      }
      ++pos_;
    } else if (c == '{') {
      fail("inline tables ({ ... }) are not supported by DUSK's TOML reader");
    } else {
      std::string token;
      while (!eof() && std::string_view(" \t\r\n,]#").find(peek()) == std::string_view::npos) token += text_[pos_++];
      if (token.empty()) fail("expected a value");
      scalar(token, v);
    }
    return v;
  }

  void scalar(const std::string& token, Value& v) const {
    if (token == "true" || token == "false") {
      v.kind = Value::Boolean;
      v.b = token == "true";
      return;
    }
    auto digit = [&](std::size_t k) { return k < token.size() && std::isdigit((unsigned char)token[k]); };
    std::string s;
    for (std::size_t k = 0; k < token.size(); ++k) {
      if (token[k] != '_') {
        s += token[k];
      } else if (k == 0 || !digit(k - 1) || !digit(k + 1)) {
        fail("'" + token + "' is not a TOML value (an underscore in a number stands between two digits)");
      }
    }
    const std::string body = s[0] == '+' || s[0] == '-' ? s.substr(1) : s;
    if (body == "inf" || body == "nan") {
      v.kind = Value::Float;
      v.f = body == "nan" ? std::nan("") : (s[0] == '-' ? -HUGE_VAL : HUGE_VAL);
      return;
    }
    if (body.empty() || !std::isdigit((unsigned char)body[0]))
      fail("'" + token + "' is not a TOML value (a string needs quotes)");
    if (body.size() > 1 && body[0] == '0' && (body[1] == 'x' || body[1] == 'o' || body[1] == 'b'))
      fail("'" + token + "': hexadecimal, octal and binary numbers are not supported by DUSK's TOML reader");
    if (body.find(':') != std::string::npos || (body.size() > 4 && body[4] == '-' && digit(0) && digit(3)))
      fail("'" + token + "': dates and times are not supported by DUSK's TOML reader");
    if (body.find_first_not_of("0123456789") == std::string::npos) {
      v.kind = Value::Integer;
      errno = 0;
      v.i = std::strtoll(s.c_str(), nullptr, 10);
      if (errno != 0) fail("the integer '" + token + "' is out of range");
      return;
    }
    char* end = nullptr;
    v.kind = Value::Float;
    v.f = std::strtod(s.c_str(), &end);
    if (s.find_first_not_of("0123456789+-.eE") != std::string::npos || end != s.c_str() + s.size())
      fail("'" + token + "' is not a TOML value (a string needs quotes)");
  }
};

// ---------------------------------------------------------------- occ keys

// Tables of other occ programs: occ's reader refuses them too.
const char* const kOccTables[] = {"cg", "cube", "describe", "dimers", "dma", "elastic", "elat", "elastic_fit",
                                  "embed", "iso", "pair", "cuts"};

// [scf] keys that do not change an SCF energy calculation in DUSK: accepted, ignored, reported.
const std::map<std::string, const char*> kIgnored = {
    {"output", "DUSK's reader writes no files (dusk/io.hpp: write_json, write_molden)"},
    {"chelpg", "no CHELPG charges in DUSK"},
    {"solvent_file", "no solvent surface without a solvent"},
    {"solvent_radii_scaling", "no solvent model in DUSK"},
    {"xdm_a1", "no XDM dispersion in DUSK"},
    {"xdm_a2", "no XDM dispersion in DUSK"},
    {"use_direct_df_kernels", "a performance switch of occ; Options::jk and Options::memory_mb are DUSK's"},
    {"ri-basis", "the auxiliary basis of occ's RI-MP2; the SCF uses df-basis"},
    {"dft_grid_max_angular", "DUSK's grid is Options::grid_level (default 3)"},
    {"dft_grid_min_angular", "DUSK's grid is Options::grid_level (default 3)"},
    {"dft_grid_radial_precision", "DUSK's grid is Options::grid_level (default 3)"},
    {"dft_grid_reduce_light_elements", "DUSK's grid is Options::grid_level (default 3)"},
    {"project_tr_rot", "only read by occ's frequency calculation"},
    {"optimizer", "only read by occ's geometry optimiser"},
    {"ts_mode", "only read by occ's geometry optimiser"},
};
const char* const kIgnoredPrefixes[] = {"opt_", "lbfgs_", "neb_"};  // occ's geometry optimiser

struct Reader {
  const std::string& label;
  Table root, scf;
  std::vector<std::string> notes;

  [[noreturn]] void fail(int line, const std::string& what) const { fail_at(label, line, what); }
  [[noreturn]] void wrong_type(const std::string& name, const Value& v, const char* wanted) const {
    fail(v.line, "'" + name + "' must be " + wanted + ", got " + kind_name(v.kind));
  }

  // removes the key from its table: what is left at the end is unknown
  std::optional<Value> take(Table& t, const std::string& key) {
    const auto it = t.find(key);
    if (it == t.end()) return std::nullopt;
    Value v = std::move(it->second);
    t.erase(it);
    return v;
  }
  std::optional<Value> take(Table& t, const std::string& name, const std::string& key, Value::Kind kind) {
    std::optional<Value> v = take(t, key);
    if (v && v->kind == Value::Integer && kind == Value::Float) v->kind = Value::Float, v->f = (double)v->i;
    if (v && v->kind != kind) wrong_type(name, *v, kind == Value::Float ? "a number" : kind_name(kind));
    return v;
  }
  std::optional<Value> string(const std::string& key) { return take(scf, "scf." + key, key, Value::String); }
  std::optional<Value> number(const std::string& key) { return take(scf, "scf." + key, key, Value::Float); }
  std::optional<Value> boolean(const std::string& key) { return take(scf, "scf." + key, key, Value::Boolean); }
};

// The Gaussian94 file of a basis name: a file relative to the input, <basis_set_directory>/<name>.gbs, then what
// load_basis reads.
std::filesystem::path find_basis(const Reader& r, const Value& name, const std::filesystem::path& directory,
                                 const std::optional<std::filesystem::path>& basis_directory) {
  std::error_code ec;
  if (name.s.empty()) r.fail(name.line, "an empty basis name");
  std::filesystem::path file = directory / name.s;
  if (std::filesystem::is_regular_file(file, ec)) return file;
  if (basis_directory) {
    file = *basis_directory / (lower(name.s) + ".gbs");
    if (std::filesystem::is_regular_file(file, ec)) return file;
  }
  file = detail::basis_file(name.s);
  if (!std::filesystem::is_regular_file(file, ec))
    r.fail(name.line, "basis '" + name.s + "' not found: no file " + file.string() +
                          (basis_directory ? " and none in " + basis_directory->string() : "") +
                          " (DUSK reads Gaussian94 files; docs/user-guide.md lists the bundled sets)");
  return file;
}

BasisInput load_shells(const Reader& r, const Value& name, const std::filesystem::path& file, const Input& in,
                       bool spherical, int spherical_line) {
  bite::BasisSet set;
  std::string error;
  try {
    set = bite::load_gaussian94(file);
  } catch (const std::exception& e) {
    error = e.what();  // thrown below: a throw inside a handler crashes VCRUNTIME under AddressSanitizer
  }
  if (!error.empty()) r.fail(name.line, "basis '" + name.s + "': " + error);
  BasisInput out;
  for (int Z : in.atomic_numbers) {
    if (out.elements.count(Z)) continue;
    if (!set.has_element(Z))
      r.fail(name.line, "basis '" + name.s + "' (" + file.string() + ") has no shells for element " +
                            std::string(bite::element_symbol(Z)));
    for (const bite::ElementShell& s : set.shells(Z)) {
      if (!spherical && s.l >= 2)
        r.fail(spherical_line > 0 ? spherical_line : name.line,
               "basis '" + name.s + "' has d or higher shells and the input asks for cartesian functions (occ's "
               "default without 'spherical = true'): DUSK has spherical functions only, set scf.spherical = true");
      out.elements[Z].push_back({s.l, s.exponents, s.coefficients, s.ncontr});
    }
  }
  return out;
}

std::vector<EcpTerm> terms(const std::vector<bite::EcpTerm>& in) {
  std::vector<EcpTerm> out;
  for (const bite::EcpTerm& t : in) out.push_back({t.power, t.exponent, t.coefficient});
  return out;
}

Input build(const std::string& text, const std::string& label, const std::filesystem::path& directory,
            std::vector<std::string>* notes_out) {
  // a UTF-8 byte-order mark (written by editors on Windows) is not part of the TOML
  const std::string_view body = std::string_view(text).starts_with("\xEF\xBB\xBF") ? std::string_view(text).substr(3) : text;
  Document doc = Parser(body, label).parse();
  Reader r{label, std::move(doc.tables[""]), {}, {}};

  // tables: [scf] only
  for (const auto& [name, table] : doc.tables) {
    if (name.empty() || name == "scf") continue;
    const auto header = doc.header_line.find(name);
    const int line = header != doc.header_line.end() ? header->second : table.begin()->second.line;
    const bool occ_table = std::find(std::begin(kOccTables), std::end(kOccTables), name) != std::end(kOccTables);
    r.fail(line, "table [" + name + "] is " + (occ_table ? "an occ table DUSK does not run" : "not a table of an occ input") +
                     ": only [scf] is read");
  }
  if (!doc.tables.count("scf")) r.fail(0, "no [scf] table: nothing to run");
  r.scf = std::move(doc.tables["scf"]);

  Input in;
  Options& o = in.options;

  // top level
  if (const auto v = r.take(r.root, "threads", "threads", Value::Integer)) {
    if (v->i < 0 || v->i > 4096) r.fail(v->line, "'threads' must be 0 (OpenMP default) or a thread count, got " + std::to_string(v->i));
    o.threads = (int)v->i;
  }
  if (const auto v = r.take(r.root, "verbosity", "verbosity", Value::String)) {
    const std::string level = lower(v->s);
    if (level == "silent" || level == "minimal") {
      o.verbosity = 0;
    } else if (level == "verbose" || level == "debug") {
      o.verbosity = 2;
    } else {
      o.verbosity = 1;
      if (level != "normal") r.notes.push_back("verbosity = \"" + v->s + "\": not one of silent, minimal, normal, verbose, debug; taken as normal (as occ does)");
    }
  }
  if (!r.root.empty()) {
    const auto first = std::min_element(r.root.begin(), r.root.end(), [](const auto& a, const auto& b) { return a.second.line < b.second.line; });
    r.fail(first->second.line, "unknown top-level key '" + first->first + "' (occ reads 'threads' and 'verbosity' there; SCF settings belong under [scf])");
  }

  // what DUSK cannot do: refuse
  if (const auto v = r.string("driver"); v && lower(v->s) != "energy")
    r.fail(v->line, "scf.driver = \"" + v->s + "\" is not supported: DUSK's reader runs single-point energies (\"energy\") only");
  if (const auto v = r.number("orbital_smearing_sigma"); v && v->f != 0.0)
    r.fail(v->line, "scf.orbital_smearing_sigma is not supported: DUSK has no orbital smearing");
  if (const auto v = r.string("point_charge_file"); v && !v->s.empty())
    r.fail(v->line, "scf.point_charge_file is not supported by the reader: add dusk::point_charges (dusk/perturbation.hpp) to the SCF");
  if (const auto v = r.string("solvent_name"); v && !v->s.empty())
    r.fail(v->line, "scf.solvent_name is not supported: DUSK has no solvent model");
  if (const auto v = r.boolean("xdm"); v && v->b) r.fail(v->line, "scf.xdm is not supported: DUSK has no XDM dispersion correction");
  if (const auto v = r.boolean("frequencies"); v && v->b) r.fail(v->line, "scf.frequencies is not supported: DUSK has no nuclear derivatives");

  // molecule
  int charge = 0, multiplicity = 1;
  if (const auto v = r.number("charge")) {
    if (v->f != std::floor(v->f) || std::abs(v->f) > 1000) r.fail(v->line, "'scf.charge' must be a whole number");
    charge = (int)v->f;
  }
  if (const auto v = r.take(r.scf, "scf.multiplicity", "multiplicity", Value::Integer)) {
    if (v->i < 1 || v->i > 1000) r.fail(v->line, "'scf.multiplicity' (2S + 1) must be at least 1, got " + std::to_string(v->i));
    multiplicity = (int)v->i;
  }
  std::optional<Value> geometry = r.string("input");
  if (const auto alias = r.string("geometry_filename")) {
    if (geometry) r.fail(alias->line, "'scf.geometry_filename' and 'scf.input' both name the geometry file: give one");
    geometry = alias;
  }
  if (!geometry) r.fail(doc.header_line.count("scf") ? doc.header_line["scf"] : 0, "'scf.input' (the XYZ geometry file) is missing");
  const std::filesystem::path xyz = directory / geometry->s;
  if (lower(xyz.extension().string()) != ".xyz")
    r.fail(geometry->line, "geometry file '" + geometry->s + "': only XYZ files (.xyz) are read");
  std::error_code ec;
  if (!std::filesystem::is_regular_file(xyz, ec)) r.fail(geometry->line, "geometry file " + xyz.string() + " not found");
  const Molecule mol = read_xyz(xyz, charge, multiplicity);
  for (const bite::Atom& a : mol.atoms) in.atomic_numbers.push_back(a.Z), in.positions.push_back(a.position);
  in.charge = charge;
  in.multiplicity = multiplicity;

  // method and reference
  bool unrestricted = false;
  if (const auto v = r.boolean("unrestricted")) unrestricted = v->b;
  std::string method = "rhf";  // occ's default
  int method_line = 0;
  if (const auto v = r.string("method")) method = lower(v->s), method_line = v->line;
  if (method == "ghf" || method == "rohf" || method == "roks")
    r.fail(method_line, "scf.method = \"" + method + "\" is not supported: DUSK's reader sets up restricted and unrestricted references");
  if (method.rfind("mp2", 0) == 0 || method.rfind("ri-mp2", 0) == 0 || method.rfind("rimp2", 0) == 0 || method.rfind("ccsd", 0) == 0 ||
      method.rfind("dlpno", 0) == 0)
    r.fail(method_line, "scf.method = \"" + method + "\" is a correlated method: the reader sets up the SCF only (run \"rhf\" or \"uhf\", then dusk::mp2 or dusk::cc on the result)");
  if (method == "uhf" || method == "uks") unrestricted = true;
  if (method == "hf" || method == "rhf" || method == "uhf") {
    o.method = "hf";
  } else if (method == "rks" || method == "uks") {
    r.fail(method_line, "scf.method = \"" + method + "\" names no functional: give the functional (\"pbe\", \"b3lyp\", ...) and scf.unrestricted");
  } else {
    bool dh = false;  // an unknown functional passes here and is refused when the SCF is set up
    try { dh = dusk::is_double_hybrid(method); } catch (const std::invalid_argument&) {}
    if (dh)
      r.fail(method_line, "scf.method = \"" + method + "\" is a double hybrid: the reader sets up the SCF part only (set Options::method yourself, then dusk::double_hybrid on the result)");
    o.method = method;  // a functional: Options::method takes occ's common names and libxc names
  }
  if (multiplicity > 1 && !unrestricted) {
    unrestricted = true;
    r.notes.push_back("multiplicity " + std::to_string(multiplicity) + " without 'unrestricted = true': run as unrestricted (DUSK's restricted open-shell SCF is experimental)");
  }
  o.reference = unrestricted ? Reference::Unrestricted : Reference::Restricted;

  if (const auto v = r.number("integral_precision")) {
    if (!(v->f > 0) || !std::isfinite(v->f)) r.fail(v->line, "'scf.integral_precision' must be a positive number");
    o.integral_threshold = v->f;
  }

  // basis sets
  bool spherical = false;  // occ's default: cartesian
  int spherical_line = 0;
  if (const auto v = r.boolean("spherical")) spherical = v->b, spherical_line = v->line;
  std::optional<std::filesystem::path> basis_directory;
  if (const auto v = r.string("basis_set_directory"); v && !v->s.empty()) {
    basis_directory = directory / v->s;
    if (!std::filesystem::is_directory(*basis_directory, ec)) r.fail(v->line, "scf.basis_set_directory: " + basis_directory->string() + " is not a directory");
  }
  std::optional<Value> basis = r.string("basis");
  if (!basis) {
    basis = Value{};
    basis->s = "3-21G";  // occ's default
    basis->line = doc.header_line.count("scf") ? doc.header_line["scf"] : 0;
    r.notes.push_back("no 'scf.basis': occ's default 3-21G");
  }
  const std::filesystem::path basis_path = find_basis(r, *basis, directory, basis_directory);
  in.basis = load_shells(r, *basis, basis_path, in, spherical, spherical_line);
  if (const auto v = r.string("df-basis"); v && !v->s.empty())
    in.aux_basis = load_shells(r, *v, find_basis(r, *v, directory, basis_directory), in, spherical, spherical_line);

  // the ECP that comes with the orbital basis (def2 on Rb-Rn), as occ applies it
  bite::EcpSet ecp;
  std::string error;
  try {
    ecp = bite::load_gaussian94_ecp(basis_path);
  } catch (const std::exception& e) {
    error = e.what();
  }
  if (!error.empty()) r.fail(basis->line, "basis '" + basis->s + "': " + error);
  for (int Z : in.atomic_numbers) {
    if (in.ecp.count(Z) || !ecp.has_element(Z)) continue;
    const bite::EcpPotential& p = ecp.potential(Z);
    ElementEcp e;
    e.ncore = p.ncore;
    e.local = terms(p.local);
    for (const auto& l : p.semilocal) e.semilocal.push_back(terms(l));
    in.ecp[Z] = std::move(e);
    r.notes.push_back("ECP of basis '" + basis->s + "' on " + std::string(bite::element_symbol(Z)) + " (" + std::to_string(p.ncore) + " core electrons)");
  }

  // what is left: ignored keys of occ, then unknown ones
  const Value* unknown = nullptr;
  const std::string* unknown_key = nullptr;
  for (const auto& [key, v] : r.scf) {
    const auto it = kIgnored.find(key);
    const bool optimiser = std::any_of(std::begin(kIgnoredPrefixes), std::end(kIgnoredPrefixes), [&](const char* p) { return key.rfind(p, 0) == 0; });
    if (it != kIgnored.end()) {
      r.notes.push_back("scf." + key + " ignored: " + it->second);
    } else if (optimiser) {
      r.notes.push_back("scf." + key + " ignored: only read by occ's geometry optimiser");
    } else if (!unknown || v.line < unknown->line) {
      unknown = &v, unknown_key = &key;
    }
  }
  if (unknown)
    r.fail(unknown->line, "unknown key 'scf." + *unknown_key + "': not a key of occ's TOML reader (docs/user-guide.md lists the keys DUSK reads)");

  if (notes_out) *notes_out = std::move(r.notes);
  return in;
}

}  // namespace

Input parse_occ_input(const std::string& text, const std::filesystem::path& directory, std::vector<std::string>* notes) {
  static const std::string label = "occ input";
  return build(text, label, directory, notes);
}

Input read_occ_input(const std::filesystem::path& file, std::vector<std::string>* notes) {
  std::ifstream in(file, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + file.string());
  std::ostringstream text;
  text << in.rdbuf();
  const std::string label = file.string();
  const std::filesystem::path directory = file.has_parent_path() ? file.parent_path() : std::filesystem::path(".");
  return build(text.str(), label, directory, notes);
}

}  // namespace dusk
