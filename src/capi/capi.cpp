// C ABI over dusk (see include/dusk/dusk.h). Thin layer: every function converts arguments, calls the C++ API
// inside guard() and maps exceptions to a status plus a thread-local message.
#include "dusk/dusk.h"

#include <algorithm>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#include "dusk/autoaux.hpp"
#include "dusk/ecp.hpp"
#include "dusk/input.hpp"
#include "dusk/io.hpp"
#include "dusk/mp2.hpp"
#include "dusk/scf.hpp"

struct dusk_scf {
  std::unique_ptr<dusk::SCF> scf;
  dusk::Result res;
  bool has_res = false;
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
    return n;
  });
}

int dusk_destroy(dusk_scf* scf) {
  delete scf;
  return 0;
}

int dusk_options_default(dusk_options* out) {
  return guard([&] {
    const dusk::Options d;
    need(out) = dusk_options{sizeof(dusk_options), "hf", DUSK_RESTRICTED, DUSK_JK_AUTO, DUSK_GUESS_SAD,
                               d.verbosity, "sto-3g", d.convergence.energy, d.convergence.commutator,
                               d.convergence.gradient, d.convergence.density_rms, d.convergence.density_max,
                               d.max_iterations, d.diis_size, d.adiis, d.adiis_threshold, d.damping, d.level_shift,
                               DUSK_SECOND_ORDER_AUTO, d.incremental_fock, d.full_rebuild_every,
                               d.integral_threshold, d.linear_dependence, d.grid_level, d.memory_mb, d.threads,
                               nullptr, d.warm_start_second_order, 0, d.stability_check, d.confirm_convergence, d.soscf,
                               d.soscf_start, d.second_order_start, d.rescues, d.level_shift_off, d.damping_off,
                               d.broken_symmetry, d.check_hessian, d.full_rebuild_drop, d.convergence.gradient_norm,
                               d.convergence.commutator_ao, d.damping_eases,
                               0, d.ri_single_precision, 0, nullptr, static_cast<int>(d.spill)};
    return 0;
  });
}

int dusk_set_options(dusk_scf* scf, const dusk_options* opt) {
  return guard([&] {
    auto& o = need(opt);
    if (o.struct_size < sizeof(size_t)) bad("dusk_options.struct_size not set (use dusk_options_default)");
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
    bool dh = false;  // an unknown method name is refused by dusk_run, as before
    try { dh = dusk::is_double_hybrid(m.method); } catch (const std::invalid_argument&) {}
    // shortcut: dusk_result.energy would be the SCF part only; add result fields filled by dusk::double_hybrid if needed
    if (dh) bad("double hybrids: the C API has no MP2 part (use dusk::double_hybrid in C++)");
    m.reference = static_cast<dusk::Reference>(in(c.reference, 2, "reference"));
    m.jk = static_cast<dusk::JKMethod>(in(c.jk, 3, "jk"));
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
      r.struct_size = sizeof r;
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

int dusk_get_matrix(const dusk_scf* scf, dusk_quantity what, int spin, double* out, size_t nout) {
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
