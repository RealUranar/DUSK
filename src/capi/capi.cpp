// C ABI over dusk (see include/dusk/dusk.h). Thin layer: every function converts arguments, calls the C++ API
// inside guard() and maps exceptions to a status plus a thread-local message.
#include "dusk/dusk.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>

#include "dusk/autoaux.hpp"
#include "dusk/ecp.hpp"
#include "dusk/hessian.hpp"
#include "dusk/input.hpp"
#include "dusk/io.hpp"
#include "dusk/mp2.hpp"
#include "dusk/opt.hpp"
#include "dusk/scf.hpp"
#include "dusk/solvent.hpp"
#include "dusk/symmetry.hpp"

struct dusk_scf {
  std::unique_ptr<dusk::SCF> scf;
  dusk::Result res;
  bool has_res = false;
  // how the handle was built, to build the same SCF at another geometry (dusk_optimize, dusk_frequencies)
  std::string basis, aux;             // dusk_create: names or paths ("" = no aux)
  std::optional<dusk::Input> shells;  // dusk_create_shells: the input with its shells per atom
  std::string ecp, hessian_aux;       // dusk_set_ecp, dusk_set_hessian_aux_basis ("" = none)
};

namespace {

thread_local std::string g_error;

struct Status {  // thrown inside guard() to carry a specific status
  int code;
  std::string msg;
};

int fail(int code, std::string msg) {
  g_error = std::move(msg);
  return code;
}

template <class F>
int guard(F&& f) {
  try {
    return f();
  } catch (const Status& s) {
    return fail(s.code, s.msg);
  } catch (const std::exception& e) {
    return fail(DUSK_ERR_FAILED, e.what());
  } catch (...) {
    return fail(DUSK_ERR_FAILED, "unknown exception");
  }
}

[[noreturn]] void bad(std::string msg) { throw Status{DUSK_ERR_INVALID_ARGUMENT, std::move(msg)}; }

template <class T>
T& need(T* p) {
  if (!p) bad("null pointer argument");
  return *p;
}

const dusk::Result& result_of(const dusk_scf& h) {
  if (!h.has_res) throw Status{DUSK_ERR_NO_RESULT, "no finished run"};
  return h.res;
}

// Perturbation over C function pointers.
class CPerturbation : public dusk::Perturbation {
 public:
  CPerturbation(dusk_callback_fn f, dusk_response_fn r, void* u) : f_(f), r_(r), u_(u) {}
  double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override { return f_(u_, D.rows, D.data(), F.data()); }
  bool response(const dusk::Matrix& D, const dusk::Matrix& dD, dusk::Matrix& F1) override {
    if (!r_) return false;
    F1 = dusk::Matrix(D.rows, D.cols);
    return r_(u_, D.rows, D.data(), dD.data(), F1.data()) != 0;
  }

 private:
  dusk_callback_fn f_;
  dusk_response_fn r_;
  void* u_;
};

ptrdiff_t add(dusk_scf* h, double strength, auto&& make) {
  ptrdiff_t idx = -1;
  const int st = guard([&] {
    auto& s = *need(h).scf;
    idx = static_cast<ptrdiff_t>(s.add_perturbation(make(s), strength));
    return 0;
  });
  return st ? st : idx;
}

ptrdiff_t add_cb(dusk_scf* h, dusk_callback_fn fn, dusk_response_fn resp, void* user, double strength) {
  return add(h, strength, [&](dusk::SCF&) -> std::shared_ptr<dusk::Perturbation> {
    if (!fn) bad("null callback");
    return std::make_shared<CPerturbation>(fn, resp, user);
  });
}

// The SCF of handle h at the positions of m (dusk_optimize, dusk_frequencies): built as h was, with its current options.
dusk::SCF scf_at(const dusk_scf& h, const dusk::Molecule& m) {
  std::optional<dusk::SCF> s;
  if (h.shells) {
    dusk::Input g = *h.shells;
    for (size_t a = 0; a < m.atoms.size(); ++a) g.positions[a] = m.atoms[a].position;
    s.emplace(dusk::make_scf(g));
  } else {
    s.emplace(m, dusk::load_basis(m, h.basis));
    if (!h.aux.empty()) s->set_aux_basis(h.aux == "auto" ? dusk::auto_aux(m, s->basis()) : dusk::load_basis(m, h.aux));
  }
  s->options() = h.scf->options();
  if (!h.ecp.empty()) {
    auto c = dusk::load_ecp(m, h.ecp);
    if (!c.empty()) s->set_ecp(std::move(c));
  }
  if (!h.hessian_aux.empty())
    s->set_hessian_aux_basis(h.hessian_aux == "auto" ? dusk::auto_aux(m, s->basis()) : dusk::load_basis(m, h.hessian_aux));
  return std::move(*s);
}

// The handle's molecule as the start of dusk_optimize / dusk_frequencies (set_ecp sets ncore again).
dusk::Molecule start_of(const dusk_scf& h, const char* who) {
  if (h.scf->perturbation_count() > 0)
    bad(std::string(who) + ": the handle has perturbations (dusk_add_*); they hold data of one geometry");
  dusk::Molecule m = h.scf->molecule();
  m.ncore.clear();
  return m;
}

bool finite_positive(double x) { return std::isfinite(x) && x > 0; }

void write_out(double* out, size_t nout, const std::vector<double>& v) {
  if (out) std::copy(v.begin(), v.begin() + std::min(nout, v.size()), out);
}

void need_room(const double* out, size_t nout, size_t n, bool optional, const char* what) {
  if (optional && !out) return;
  if (!out || nout < n)
    throw Status{DUSK_ERR_BUFFER_TOO_SMALL, std::string(what) + ": buffer too small: need " + std::to_string(n) + " doubles"};
}

// *_options_init: the first `size` bytes of `full` (at most the library's sizeof(T)) into the caller's struct, which
// may be smaller (older header) or larger (newer header) than T; struct_size = size. Nothing beyond `size` is written.
// A struct_size below this (struct_size itself plus the first 8-byte member) is refused by the init and reading functions
// (DUSK_ERR_INVALID_ARGUMENT): no caller ever had a smaller struct, and a cut through the first member would be read as garbage.
constexpr size_t kMinStructSize = 2 * sizeof(size_t);

template <class T>
int init_sized(T* out, size_t size, const T& full) {
  if (!out) bad("null pointer argument");
  if (size < kMinStructSize) bad("struct_size too small (< 2 * sizeof(size_t))");
  std::memcpy(out, &full, std::min(size, sizeof(T)));
  std::memcpy(out, &size, sizeof size);  // struct_size is the first member; no member access into a smaller struct
  return 0;
}

constexpr size_t round_up(size_t n, size_t a) { return (n + a - 1) / a * a; }

// What the exported dusk_*_options_default(out) of older callers write: the struct of their first published header.
// dusk_options of main 6567afa ended with `int spill`; dusk_opt_options has not grown; dusk_freq_options ended with
// reserved0 before the qrrho fields were appended (2026-12-19). Never change these.
constexpr size_t kOptionsSize6567afa = round_up(offsetof(dusk_options, spill) + sizeof(int), alignof(dusk_options));
constexpr size_t kOptOptionsSizeV1 =
    round_up(offsetof(dusk_opt_options, verbosity) + sizeof(int), alignof(dusk_opt_options));
constexpr size_t kFreqOptionsSizeV1 =
    round_up(offsetof(dusk_freq_options, reserved0) + sizeof(int), alignof(dusk_freq_options));

}  // namespace

extern "C" {

const char* dusk_last_error(void) { return g_error.c_str(); }

dusk_scf* dusk_create(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity, const char* basis,
                          const char* aux) {
  std::unique_ptr<dusk_scf> h;
  const int st = guard([&] {
    if (!natom || !Z || !xyz || !basis) bad("natom must be > 0 and Z, xyz, basis must not be NULL");
    dusk::Molecule mol;
    mol.charge = charge;
    mol.multiplicity = multiplicity;
    for (size_t i = 0; i < natom; ++i) mol.atoms.push_back({Z[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    auto b = dusk::load_basis(mol, basis);
    h = std::make_unique<dusk_scf>();
    if (aux) {
      auto a = std::strcmp(aux, "auto") == 0 ? dusk::auto_aux(mol, b) : dusk::load_basis(mol, aux);
      h->scf = std::make_unique<dusk::SCF>(mol, std::move(b));
      h->scf->set_aux_basis(std::move(a));
    } else {
      h->scf = std::make_unique<dusk::SCF>(mol, std::move(b));
    }
    h->basis = basis;
    if (aux) h->aux = aux;
    return 0;
  });
  return st ? nullptr : h.release();
}

dusk_scf* dusk_create_shells(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity,
                             const dusk_shells* basis, const dusk_shells* aux) {
  std::unique_ptr<dusk_scf> h;
  const int st = guard([&] {
    if (!natom || !Z || !xyz || !basis) bad("natom must be > 0 and Z, xyz, basis must not be NULL");
    // the shells per atom of dusk::BasisInput, so dusk::make_scf checks them as for a C++ host
    auto shells = [&](const dusk_shells& b) {
      if (!b.nshell || !b.atom || !b.l || !b.nprim || !b.exponents || !b.coefficients)
        bad("dusk_shells: nshell must be > 0 and no array may be NULL");
      dusk::BasisInput in;
      in.atoms.resize(natom);
      size_t at = 0;
      for (size_t k = 0; k < b.nshell; ++k) {
        if (b.atom[k] < 0 || (size_t)b.atom[k] >= natom) bad("dusk_shells: shell " + std::to_string(k) + " on atom " + std::to_string(b.atom[k]));
        if (b.nprim[k] < 1) bad("dusk_shells: shell " + std::to_string(k) + " has no primitive");
        dusk::BasisShell s;
        s.l = b.l[k];
        s.exponents.assign(b.exponents + at, b.exponents + at + b.nprim[k]);
        s.coefficients.assign(b.coefficients + at, b.coefficients + at + b.nprim[k]);
        in.atoms[b.atom[k]].push_back(std::move(s));
        at += b.nprim[k];
      }
      return in;
    };
    dusk::Input in;
    in.atomic_numbers.assign(Z, Z + natom);
    for (size_t i = 0; i < natom; ++i) in.positions.push_back({xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]});
    in.charge = charge;
    in.multiplicity = multiplicity;
    in.basis = shells(*basis);
    if (aux) in.aux_basis = shells(*aux);
    h = std::make_unique<dusk_scf>();
    h->scf = std::make_unique<dusk::SCF>(dusk::make_scf(in));
    h->shells = std::move(in);
    return 0;
  });
  return st ? nullptr : h.release();
}

int dusk_set_ecp(dusk_scf* scf, const char* name_or_file) {
  return guard([&] {
    auto& s = *need(scf).scf;
    if (!name_or_file) bad("null ECP name");
    auto c = dusk::load_ecp(s.molecule(), name_or_file);
    const int n = static_cast<int>(c.size());
    s.set_ecp(std::move(c));
    if (n > 0) need(scf).ecp = name_or_file;  // 0 changes nothing (set_ecp ignores an empty list)
    return n;
  });
}

int dusk_set_hessian_aux_basis(dusk_scf* scf, const char* aux) {
  return guard([&] {
    if (!aux) bad("aux must not be NULL");
    auto& s = *need(scf).scf;
    auto a = std::strcmp(aux, "auto") == 0 ? dusk::auto_aux(s.molecule(), s.basis())
                                           : dusk::load_basis(s.molecule(), aux);
    s.set_hessian_aux_basis(std::move(a));
    need(scf).hessian_aux = aux;
    return 0;
  });
}

int dusk_find_symmetry(size_t natom, const int* Z, double* xyz, double tolerance, double* ops, size_t nops,
                       size_t* nop, double* shift) {
  return guard([&] {
    if (!natom || !Z || !xyz || !nop) bad("natom must be > 0 and Z, xyz, nop must not be NULL");
    if (!finite_positive(tolerance)) bad("invalid tolerance (finite and > 0)");
    dusk::Molecule mol;
    for (size_t i = 0; i < natom; ++i) mol.atoms.push_back({Z[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    double moved = 0;
    const auto found = dusk::find_symmetry(mol, tolerance, &moved);
    need_room(ops, nops, 12 * found.size(), false, "dusk_find_symmetry ops");
    for (const auto& g : found) {
      ops = std::copy(g.W.begin(), g.W.end(), ops);
      ops = std::copy(g.t.begin(), g.t.end(), ops);
    }
    for (size_t i = 0; i < natom; ++i) std::copy(mol.atoms[i].position.begin(), mol.atoms[i].position.end(), xyz + 3 * i);
    *nop = found.size();
    if (shift) *shift = moved;
    return 0;
  });
}

int dusk_symmetrise(size_t natom, const int* Z, double* xyz, size_t nop, double* ops, double* shift) {
  return guard([&] {
    if (!natom || !Z || !xyz || !nop || !ops) bad("natom and nop must be > 0 and Z, xyz, ops must not be NULL");
    dusk::Molecule mol;
    for (size_t i = 0; i < natom; ++i) mol.atoms.push_back({Z[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    std::vector<dusk::SymmetryOperation> g(nop);
    for (size_t k = 0; k < nop; ++k) {
      std::copy(ops + 12 * k, ops + 12 * k + 9, g[k].W.begin());
      std::copy(ops + 12 * k + 9, ops + 12 * k + 12, g[k].t.begin());
    }
    const double moved = dusk::symmetrise(mol, g);
    for (const auto& o : g) {
      ops = std::copy(o.W.begin(), o.W.end(), ops);
      ops = std::copy(o.t.begin(), o.t.end(), ops);
    }
    for (size_t i = 0; i < natom; ++i) std::copy(mol.atoms[i].position.begin(), mol.atoms[i].position.end(), xyz + 3 * i);
    if (shift) *shift = moved;
    return 0;
  });
}

int dusk_set_symmetry(dusk_scf* scf, size_t nop, const double* ops) {
  return guard([&] {
    auto& s = *need(scf).scf;
    if (nop && !ops) bad("ops is NULL");
    std::vector<dusk::SymmetryOperation> g(nop);
    for (size_t k = 0; k < nop; ++k) {
      std::copy(ops + 12 * k, ops + 12 * k + 9, g[k].W.begin());
      std::copy(ops + 12 * k + 9, ops + 12 * k + 12, g[k].t.begin());
    }
    s.set_symmetry(g);
    return 0;
  });
}

int dusk_destroy(dusk_scf* scf) {
  delete scf;
  return 0;
}

int dusk_options_init(dusk_options* out, size_t struct_size) {
  return guard([&] {
    const dusk::Options d;
    const dusk_options full{sizeof(dusk_options), "hf", DUSK_RESTRICTED, DUSK_JK_AUTO, DUSK_GUESS_SAD,
                               d.verbosity, "sto-3g", d.convergence.energy, d.convergence.commutator,
                               d.convergence.gradient, d.convergence.density_rms, d.convergence.density_max,
                               d.max_iterations, d.diis_size, d.adiis, d.adiis_threshold, d.damping, d.level_shift,
                               DUSK_SECOND_ORDER_AUTO, d.incremental_fock, d.full_rebuild_every,
                               d.integral_threshold, d.linear_dependence, d.grid_level, d.memory_mb, d.threads,
                               nullptr, d.warm_start_second_order, 0, d.stability_check, d.confirm_convergence, d.soscf,
                               d.soscf_start, d.second_order_start, d.rescues, d.level_shift_off, d.damping_off,
                               d.broken_symmetry, d.check_hessian, d.full_rebuild_drop, d.convergence.gradient_norm,
                               d.convergence.commutator_ao, d.damping_eases,
                               0, d.ri_single_precision, 0, nullptr, static_cast<int>(d.spill),
                               0, d.nl_grid_level, d.grid_radial_points, d.hessian_df, 0,
                               static_cast<int>(d.relativity), static_cast<int>(d.solvent.model), d.light_speed,
                               nullptr, d.solvent.eps, d.solvent.lebedev_points, d.cosx_grid_level,
                               d.solvent.radii_scale, d.solvent.probe_radius, d.cosx_overlap_fit,
                               d.ri_mixed_precision, static_cast<int>(d.grid_pruning), 0};
    return init_sized(out, struct_size, full);
  });
}

int(dusk_options_default)(dusk_options* out) { return dusk_options_init(out, kOptionsSize6567afa); }

int dusk_set_options(dusk_scf* scf, const dusk_options* opt) {
  return guard([&] {
    auto& o = need(opt);
    if (o.struct_size < kMinStructSize) bad("dusk_options.struct_size not set (use dusk_options_default)");
    dusk_options c;
    dusk_options_default(&c);
    std::memcpy(&c, &o, std::min(o.struct_size, sizeof c));  // an older caller's tail keeps the defaults
    auto in = [](int v, int hi, const char* what) {
      if (v < 0 || v > hi) bad(std::string("invalid ") + what);
      return v;
    };
    auto& target = need(scf).scf->options();
    dusk::Options m;  // filled completely before it replaces the live options: a rejected enum leaves them untouched
    m.method = c.method ? c.method : "hf";
    m.reference = static_cast<dusk::Reference>(in(c.reference, 2, "reference"));
    m.jk = static_cast<dusk::JKMethod>(in(c.jk, 4, "jk"));
    m.guess = static_cast<dusk::Guess>(in(c.guess, 3, "guess"));
    m.guess_basis = c.guess_basis ? c.guess_basis : "sto-3g";
    m.convergence = {c.conv_energy, c.conv_commutator, c.conv_gradient, c.conv_density_rms, c.conv_density_max,
                     c.conv_gradient_norm != 0, c.conv_commutator_ao != 0};
    m.max_iterations = c.max_iterations;
    m.diis_size = c.diis_size;
    m.adiis = c.adiis != 0;
    m.adiis_threshold = c.adiis_threshold;
    m.damping = c.damping;
    m.level_shift = c.level_shift;
    m.second_order = static_cast<dusk::SecondOrder>(in(c.second_order, 2, "second_order"));
    m.incremental_fock = c.incremental_fock != 0;
    m.full_rebuild_every = c.full_rebuild_every;
    m.integral_threshold = c.integral_threshold;
    m.linear_dependence = c.linear_dependence;
    m.grid_level = c.grid_level;
    m.nl_grid_level = c.nl_grid_level;
    m.grid_radial_points = c.grid_radial_points;
    m.hessian_df = c.hessian_df != 0;
    m.memory_mb = c.memory_mb;
    m.threads = c.threads;
    m.verbosity = c.verbosity;
    m.eri_file = c.eri_file ? c.eri_file : "";
    m.warm_start_second_order = c.warm_start_second_order != 0;
    m.stability_check = c.stability_check != 0;
    m.confirm_convergence = c.confirm_convergence != 0;
    m.soscf = c.soscf != 0;
    m.soscf_start = c.soscf_start;
    m.second_order_start = c.second_order_start;
    m.rescues = c.rescues;
    m.level_shift_off = c.level_shift_off;
    m.damping_off = c.damping_off;
    m.broken_symmetry = c.broken_symmetry;
    m.check_hessian = c.check_hessian != 0;
    m.full_rebuild_drop = c.full_rebuild_drop;
    m.damping_eases = c.damping_eases != 0;
    m.ri_single_precision = c.ri_single_precision != 0;
    m.scratch_dir = c.scratch_dir ? c.scratch_dir : "";
    m.spill = static_cast<dusk::Spill>(in(c.spill, 2, "spill"));
    m.relativity = static_cast<dusk::Relativity>(in(c.relativity, 1, "relativity"));
    if (!(std::isfinite(c.light_speed) && c.light_speed > 0)) bad("invalid light_speed (finite and > 0)");
    m.light_speed = c.light_speed;
    m.solvent.model = static_cast<dusk::SolventModel>(in(c.solvent_model, 2, "solvent_model"));
    m.solvent.name = c.solvent_name ? c.solvent_name : "";
    if (!(c.solvent_eps == 0 || c.solvent_eps > 1)) bad("invalid solvent_eps (0 or > 1)");
    m.solvent.eps = c.solvent_eps;
    switch (c.solvent_lebedev_points) {
      case 50: case 110: case 194: case 302: case 434: case 1454: break;
      default: bad("invalid solvent_lebedev_points (50, 110, 194, 302, 434 or 1454)");
    }
    m.solvent.lebedev_points = c.solvent_lebedev_points;
    if (!(std::isfinite(c.solvent_radii_scale) && c.solvent_radii_scale > 0)) bad("invalid solvent_radii_scale (> 0)");
    m.solvent.radii_scale = c.solvent_radii_scale;
    if (!(std::isfinite(c.solvent_probe_radius) && c.solvent_probe_radius >= 0)) bad("invalid solvent_probe_radius (>= 0)");
    m.solvent.probe_radius = c.solvent_probe_radius;
    if (m.solvent.active()) {
      try {
        dusk::solvent_eps(m.solvent);  // an unknown name
      } catch (const std::invalid_argument& e) {
        bad(e.what());
      }
    }
    m.cosx_grid_level = in(c.cosx_grid_level, 5, "cosx_grid_level");
    if (m.cosx_grid_level < 1) bad("invalid cosx_grid_level (1..5)");
    m.cosx_overlap_fit = c.cosx_overlap_fit != 0;
    m.ri_mixed_precision = c.ri_mixed_precision != 0;
    m.grid_pruning = static_cast<dusk::GridPruning>(in(c.grid_pruning, 2, "grid_pruning"));
    target = std::move(m);
    return 0;
  });
}

int dusk_run(dusk_scf* scf, dusk_result* result) {
  return guard([&] {
    auto& h = need(scf);
    h.has_res = false;
    h.res = h.scf->run();
    h.has_res = true;
    if (result) {
      dusk_result r{};
      r.struct_size = result->struct_size;  // the caller's size stays: the struct can be passed again
      r.energy = h.res.energy;
      r.iterations = h.res.iterations;
      r.converged = h.res.converged;
      auto comp = [&](const char* k) {
        auto it = h.res.components.find(k);
        return it == h.res.components.end() ? 0.0 : it->second;
      };
      r.e_nuclear = comp("nuclear");
      r.e_one_electron = comp("one_electron");
      r.e_coulomb = comp("coulomb");
      r.e_exchange = comp("exchange");
      r.e_xc = comp("xc");
      r.e_perturbation = comp("perturbation");
      r.lowest_hessian_eigenvalue = h.res.lowest_hessian_eigenvalue;
      r.fock_builds = h.res.fock_builds;
      r.response_builds = h.res.response_builds;
      r.s_squared = h.res.s_squared;
      r.stability_follows = h.res.stability_follows;
      r.rescues = h.res.rescues;
      r.hessian_check = h.res.hessian_check;
      const dusk::Criteria& q = h.res.criteria;
      r.crit_energy = q.energy, r.crit_commutator = q.commutator, r.crit_gradient = q.gradient;
      r.crit_density_rms = q.density_rms, r.crit_density_max = q.density_max;
      r.e_scf = h.res.energy;
      bool dh = false;
      try { dh = dusk::is_double_hybrid(h.scf->options().method); } catch (const std::invalid_argument&) {}
      if (dh && h.res.converged) {
        const dusk::DoubleHybridResult d = dusk::double_hybrid(*h.scf, h.res);
        r.double_hybrid = 1, r.frozen_core = d.frozen_core;
        r.energy = d.e_total;
        r.e_scf = d.e_scf, r.e_mp2_os = d.e_mp2_os, r.e_mp2_ss = d.e_mp2_ss;
        r.e_pt2 = d.e_pt2, r.e_dispersion = d.e_dispersion;
      }
      r.e_solvent = comp("solvent");
      r.hessian_eigenvalue_converged = h.res.hessian_eigenvalue_converged ? 1 : 0;
      r.symmetry_order = h.res.symmetry_order;
      r.symmetry_broken = h.res.symmetry_broken ? 1 : 0;
      std::memcpy(result, &r, std::min(result->struct_size, sizeof r));  // caller sets struct_size
    }
    return h.res.converged ? 0 : 1;
  });
}

int dusk_get_dims(const dusk_scf* scf, size_t* nbf, size_t* nmo, int* nalpha, int* nbeta) {
  return guard([&] {
    auto& h = need(scf);
    if (nbf) *nbf = h.scf->basis().nbf();
    if (nmo || nalpha || nbeta) {
      const auto& w = result_of(h).wfn;
      if (nmo) *nmo = w.nmo;
      if (nalpha) *nalpha = w.nalpha;
      if (nbeta) *nbeta = w.nbeta;
    }
    return 0;
  });
}

int dusk_get_matrix(const dusk_scf* scf, int what, int spin, double* out, size_t nout) {
  return guard([&] {
    auto& h = need(scf);
    if (spin != 0 && spin != 1) bad("spin must be 0 or 1");
    const double* src = nullptr;
    size_t n = 0;
    dusk::Matrix total;
    if (what == DUSK_Q_OVERLAP || what == DUSK_Q_CORE_H) {
      const auto& m = what == DUSK_Q_OVERLAP ? h.scf->overlap() : h.scf->core_hamiltonian();
      src = m.data(), n = m.size();
    } else {
      const auto& w = result_of(h).wfn;
      const int s = w.unrestricted ? spin : 0;
      switch (what) {
        case DUSK_Q_C: src = w.C[s].data(), n = w.C[s].size(); break;
        case DUSK_Q_EPS: src = w.eps[s].data(), n = w.eps[s].size(); break;
        case DUSK_Q_D: src = w.D[s].data(), n = w.D[s].size(); break;
        case DUSK_Q_F: src = w.F[s].data(), n = w.F[s].size(); break;
        case DUSK_Q_D_TOTAL: total = w.total_density(), src = total.data(), n = total.size(); break;
        default: bad("unknown quantity");
      }
    }
    if (!out || nout < n) throw Status{DUSK_ERR_BUFFER_TOO_SMALL, "buffer too small: need " + std::to_string(n) + " doubles"};
    std::copy(src, src + n, out);
    return 0;
  });
}

int dusk_nuclear_gradient(dusk_scf* scf, int grid_response, double* out, size_t nout) {
  return guard([&] {
    auto& h = need(scf);
    const dusk::Result& r = result_of(h);
    const size_t n = 3 * h.scf->molecule().atoms.size();
    if (!out || nout < n) throw Status{DUSK_ERR_BUFFER_TOO_SMALL, "buffer too small: need " + std::to_string(n) + " doubles"};
    const dusk::Matrix g = h.scf->gradient(r, grid_response != 0);  // throws before anything is written
    std::copy(g.a.begin(), g.a.end(), out);
    return 0;
  });
}

int dusk_source_gradient(dusk_scf* scf, size_t index, double* out, size_t nout) {
  return guard([&] {
    auto& h = need(scf);
    const dusk::Result& r = result_of(h);
    if (index >= h.scf->perturbation_count()) bad("perturbation index " + std::to_string(index) + " out of range");
    const dusk::Matrix g = h.scf->source_gradient(r, index);  // throws before anything is written
    if (g.a.empty()) return 0;
    if (!out || nout < g.a.size())
      throw Status{DUSK_ERR_BUFFER_TOO_SMALL, "buffer too small: need " + std::to_string(g.a.size()) + " doubles"};
    std::copy(g.a.begin(), g.a.end(), out);
    return 0;
  });
}

int dusk_opt_options_init(dusk_opt_options* out, size_t struct_size) {
  return guard([&] {
    const dusk::OptOptions d;
    const dusk::OptConvergence& c = d.convergence;
    const dusk_opt_options full{sizeof(dusk_opt_options), c.energy, c.grms, c.gmax, c.drms, c.dmax,
                                 static_cast<int>(d.coordinates), d.max_steps, d.trust, d.trust_max, d.trust_min,
                                 d.grid_response, d.verbosity};
    return init_sized(out, struct_size, full);
  });
}

int(dusk_opt_options_default)(dusk_opt_options* out) { return dusk_opt_options_init(out, kOptOptionsSizeV1); }

int dusk_optimize(dusk_scf* scf, const dusk_opt_options* opt, dusk_opt_result* result, double* xyz, size_t nxyz) {
  return guard([&] {
    auto& h = need(scf);
    dusk_opt_options c;
    dusk_opt_options_default(&c);
    if (opt) {
      if (opt->struct_size < kMinStructSize) bad("dusk_opt_options.struct_size not set (use dusk_opt_options_default)");
      std::memcpy(&c, opt, std::min(opt->struct_size, sizeof c));
    }
    dusk::OptOptions oo;
    if (!(c.conv_energy >= 0 && c.conv_grms >= 0 && c.conv_gmax >= 0 && c.conv_drms >= 0 && c.conv_dmax >= 0))
      bad("invalid dusk_opt_options: a convergence criterion is negative or NaN");
    oo.convergence = {c.conv_energy, c.conv_grms, c.conv_gmax, c.conv_drms, c.conv_dmax};
    if (c.coordinates != DUSK_OPT_REDUNDANT && c.coordinates != DUSK_OPT_CARTESIAN) bad("invalid dusk_opt_options.coordinates");
    oo.coordinates = static_cast<dusk::OptCoordinates>(c.coordinates);
    if (c.max_steps < 1) bad("invalid dusk_opt_options.max_steps (>= 1)");
    oo.max_steps = c.max_steps;
    if (!finite_positive(c.trust) || !finite_positive(c.trust_min) || !finite_positive(c.trust_max) ||
        c.trust_min > c.trust_max)
      bad("invalid dusk_opt_options trust radii (trust > 0, 0 < trust_min <= trust_max, finite)");
    oo.trust = c.trust, oo.trust_max = c.trust_max, oo.trust_min = c.trust_min;
    oo.grid_response = c.grid_response != 0;
    oo.verbosity = c.verbosity;
    const dusk::Molecule m0 = start_of(h, "dusk_optimize");
    const size_t n = 3 * m0.atoms.size();
    need_room(xyz, nxyz, n, false, "dusk_optimize xyz");
    const dusk::OptResult r = dusk::optimize_scf(m0, [&](const dusk::Molecule& m) { return scf_at(h, m); }, oo);
    std::vector<double> x;
    for (const auto& a : r.molecule.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
    write_out(xyz, nxyz, x);
    if (result) {
      dusk_opt_result o{};
      o.struct_size = result->struct_size;
      o.energy = r.energy;
      o.converged = r.converged;
      o.steps = r.evaluations;
      o.cartesian = r.cartesian;
      for (const auto& st : r.trajectory) o.scf_iterations += st.scf_iterations;
      double sum = 0, mx = 0;
      for (size_t a = 0; a < r.gradient.rows; ++a) {
        const double g2 = r.gradient(a, 0) * r.gradient(a, 0) + r.gradient(a, 1) * r.gradient(a, 1) +
                          r.gradient(a, 2) * r.gradient(a, 2);
        sum += g2, mx = std::max(mx, std::sqrt(g2));
      }
      o.grms = r.gradient.rows ? std::sqrt(sum / r.gradient.rows) : 0.0;
      o.gmax = mx;
      std::memcpy(result, &o, std::min(result->struct_size, sizeof o));
    }
    return r.converged ? 0 : 1;
  });
}

int dusk_freq_options_init(dusk_freq_options* out, size_t struct_size) {
  return guard([&] {
    const dusk::HessianOptions d;
    const dusk::ThermoOptions t;
    const dusk::HessianAnalyticOptions a;
    const dusk_freq_options full{sizeof(dusk_freq_options), d.step, t.temperature, t.pressure, t.symmetry_number,
                                  d.grid_response, d.verbosity, 0, t.qrrho_freq0, t.qrrho_bav, t.symmetry_tolerance, 0, 0,
                                  DUSK_FREQ_FD, a.cphf_max_iterations, a.cphf_tolerance, a.cphf_batch, 0};
    return init_sized(out, struct_size, full);
  });
}

int(dusk_freq_options_default)(dusk_freq_options* out) { return dusk_freq_options_init(out, kFreqOptionsSizeV1); }

int dusk_frequencies(dusk_scf* scf, const dusk_freq_options* freq, dusk_freq_result* result, double* frequencies,
                     size_t nfrequencies, double* hessian, size_t nhessian) {
  return guard([&] {
    auto& h = need(scf);
    dusk_freq_options c;
    dusk_freq_options_init(&c, sizeof c);  // every default: an older struct_size overwrites its own head only
    if (freq) {
      if (freq->struct_size < kMinStructSize) bad("dusk_freq_options.struct_size not set (use dusk_freq_options_default)");
      std::memcpy(&c, freq, std::min(freq->struct_size, sizeof c));
    }
    if (!finite_positive(c.step)) bad("invalid dusk_freq_options.step (finite and > 0)");
    if (!finite_positive(c.temperature)) bad("invalid dusk_freq_options.temperature (finite and > 0)");
    if (!finite_positive(c.pressure)) bad("invalid dusk_freq_options.pressure (finite and > 0)");
    if (c.symmetry_number < 0) bad("invalid dusk_freq_options.symmetry_number (>= 1, 0: detected)");
    if (c.qrrho & ~(DUSK_QRRHO_ENTROPY | DUSK_QRRHO_ENTHALPY)) bad("invalid dusk_freq_options.qrrho (DUSK_QRRHO_* bits)");
    if (!finite_positive(c.qrrho_freq0)) bad("invalid dusk_freq_options.qrrho_freq0 (finite and > 0)");
    if (!(c.qrrho_bav >= 0) || !std::isfinite(c.qrrho_bav)) bad("invalid dusk_freq_options.qrrho_bav (finite and >= 0)");
    if (!finite_positive(c.symmetry_tolerance)) bad("invalid dusk_freq_options.symmetry_tolerance (finite and > 0)");
    if (c.method != DUSK_FREQ_FD && c.method != DUSK_FREQ_ANALYTIC) bad("invalid dusk_freq_options.method (DUSK_FREQ_*)");
    if (c.cphf_max_iterations < 1) bad("invalid dusk_freq_options.cphf_max_iterations (>= 1)");
    if (!finite_positive(c.cphf_tolerance)) bad("invalid dusk_freq_options.cphf_tolerance (finite and > 0)");
    if (c.cphf_batch < 0) bad("invalid dusk_freq_options.cphf_batch (>= 0)");
    dusk::ThermoOptions to;
    to.temperature = c.temperature, to.pressure = c.pressure, to.symmetry_number = c.symmetry_number;
    to.symmetry_tolerance = c.symmetry_tolerance;
    to.qrrho_entropy = (c.qrrho & DUSK_QRRHO_ENTROPY) != 0, to.qrrho_enthalpy = (c.qrrho & DUSK_QRRHO_ENTHALPY) != 0;
    to.qrrho_freq0 = c.qrrho_freq0, to.qrrho_bav = c.qrrho_bav;
    dusk::HessianOptions ho;
    ho.step = c.step;
    ho.grid_response = c.grid_response != 0;
    ho.verbosity = c.verbosity;
    const dusk::Molecule m0 = start_of(h, "dusk_frequencies");
    const size_t n3 = 3 * m0.atoms.size();
    need_room(frequencies, nfrequencies, n3, true, "dusk_frequencies frequencies");
    need_room(hessian, nhessian, n3 * n3, true, "dusk_frequencies hessian");
    dusk::HessianResult hr;
    if (c.method == DUSK_FREQ_ANALYTIC) {
      dusk::HessianAnalyticOptions hao;
      hao.cphf_tolerance = c.cphf_tolerance, hao.cphf_max_iterations = c.cphf_max_iterations;
      hao.cphf_batch = c.cphf_batch, hao.verbosity = c.verbosity, hao.grid_response = c.grid_response != 0;
      hr = dusk::hessian_analytic(*h.scf, result_of(h), hao);  // the handle's geometry and last run
    } else {
      hr = dusk::hessian_fd_scf(m0, [&](const dusk::Molecule& m) { return scf_at(h, m); }, ho);
    }
    const dusk::Frequencies f = dusk::frequencies(hr.molecule, hr.hessian);
    const dusk::Thermo t = dusk::thermo(hr.molecule, f, hr.energy, to);
    write_out(frequencies, nfrequencies, f.frequencies);
    write_out(hessian, nhessian, hr.hessian.a);
    if (result) {
      dusk_freq_result o{};
      o.struct_size = result->struct_size;
      o.energy = hr.energy;
      o.nvib = static_cast<int>(f.frequencies.size());
      o.imaginary = f.imaginary;
      o.linear = f.linear;
      o.evaluations = hr.evaluations;
      o.cphf_iterations = hr.cphf_iterations;
      o.asymmetry = hr.asymmetry;
      o.zpe = t.zpe, o.e_trans = t.e_trans, o.e_rot = t.e_rot, o.e_vib = t.e_vib;
      o.s_elec = t.s_elec, o.s_trans = t.s_trans, o.s_rot = t.s_rot, o.s_vib = t.s_vib;
      o.cv = t.cv, o.u = t.u, o.h = t.h, o.s = t.s, o.g = t.g;
      for (int k = 0; k < 3; ++k) o.rotational_constants[k] = t.rotational_constants[k];
      o.symmetry_number = t.symmetry_number;
      o.symmetry_detected = t.symmetry_detected;
      std::memcpy(result, &o, std::min(result->struct_size, sizeof o));
    }
    return 0;
  });
}

ptrdiff_t dusk_add_callback(dusk_scf* scf, dusk_callback_fn fn, void* user, double strength) {
  return add_cb(scf, fn, nullptr, user, strength);
}

ptrdiff_t dusk_add_callback_response(dusk_scf* scf, dusk_callback_fn fn, dusk_response_fn response, void* user,
                                       double strength) {
  return add_cb(scf, fn, response, user, strength);
}

ptrdiff_t dusk_add_one_electron(dusk_scf* scf, const double* V, size_t nV, double strength) {
  return add(scf, strength, [&](dusk::SCF& s) {
    const size_t n = s.basis().nbf();
    if (!V || nV != n * n) bad("V must have nbf*nbf elements");
    dusk::Matrix M(n, n);
    std::copy(V, V + nV, M.a.begin());
    return dusk::one_electron_perturbation(std::move(M));
  });
}

ptrdiff_t dusk_add_electric_field(dusk_scf* scf, const double* field, const double* origin, double strength) {
  return add(scf, strength, [&](dusk::SCF& s) {
    if (!field) bad("field is NULL");
    std::array<double, 3> f{field[0], field[1], field[2]}, o{};
    if (origin) o = {origin[0], origin[1], origin[2]};
    return dusk::electric_field(s, f, o);
  });
}

ptrdiff_t dusk_add_point_charges(dusk_scf* scf, size_t ncharge, const double* charge, const double* xyz,
                                   double strength) {
  return add(scf, strength, [&](dusk::SCF& s) {
    if (!ncharge || !charge || !xyz) bad("ncharge must be > 0 and charge, xyz must not be NULL");
    std::vector<bite::PointCharge> q;
    for (size_t i = 0; i < ncharge; ++i) q.push_back({charge[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    return dusk::point_charges(s, std::move(q));
  });
}

int dusk_set_strength(dusk_scf* scf, size_t index, double strength) {
  return guard([&] {
    try {
      need(scf).scf->set_strength(index, strength);
    } catch (const std::out_of_range&) {
      bad("perturbation index " + std::to_string(index) + " out of range");
    }
    return 0;
  });
}

int dusk_set_iteration_callback(dusk_scf* scf, dusk_iteration_fn fn, void* user) {
  return guard([&] {
    std::function<void(const dusk::IterationInfo&)> f;
    if (fn)
      f = [fn, user](const dusk::IterationInfo& i) {
        fn(user, i.iteration, i.energy, i.energy_change, i.commutator, i.second_order, i.perturbation_energies.size(),
           i.perturbation_energies.data());
      };
    need(scf).scf->set_iteration_callback(std::move(f));
    return 0;
  });
}

int dusk_set_guess_from(dusk_scf* scf, const dusk_scf* other) {
  return guard([&] {
    need(scf).scf->set_guess(result_of(need(other)).wfn);
    return 0;
  });
}

int dusk_write_molden(const dusk_scf* scf, const char* path) {
  return guard([&] {
    auto& h = need(scf);
    if (!path) bad("path is NULL");
    dusk::write_molden(path, h.scf->molecule(), h.scf->basis(), result_of(h).wfn);
    return 0;
  });
}

int dusk_write_json(const dusk_scf* scf, const char* path, int matrices) {
  return guard([&] {
    auto& h = need(scf);
    if (!path) bad("path is NULL");
    dusk::write_json(path, result_of(h), matrices != 0);
    return 0;
  });
}

}  // extern "C"
