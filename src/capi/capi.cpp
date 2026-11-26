// C ABI over molscf (see include/molscf/molscf.h). Thin layer: every function converts arguments, calls the C++ API
// inside guard() and maps exceptions to a status plus a thread-local message.
#include "molscf/molscf.h"

#include <algorithm>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#include "molscf/autoaux.hpp"
#include "molscf/ecp.hpp"
#include "molscf/io.hpp"
#include "molscf/scf.hpp"

struct molscf_scf {
  std::unique_ptr<molscf::SCF> scf;
  molscf::Result res;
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
    return fail(MOLSCF_ERR_FAILED, e.what());
  } catch (...) {
    return fail(MOLSCF_ERR_FAILED, "unknown exception");
  }
}

[[noreturn]] void bad(std::string msg) { throw Status{MOLSCF_ERR_INVALID_ARGUMENT, std::move(msg)}; }

template <class T>
T& need(T* p) {
  if (!p) bad("null pointer argument");
  return *p;
}

const molscf::Result& result_of(const molscf_scf& h) {
  if (!h.has_res) throw Status{MOLSCF_ERR_NO_RESULT, "no finished run"};
  return h.res;
}

// Perturbation over C function pointers.
class CPerturbation : public molscf::Perturbation {
 public:
  CPerturbation(molscf_callback_fn f, molscf_response_fn r, void* u) : f_(f), r_(r), u_(u) {}
  double evaluate(const molscf::Matrix& D, molscf::Matrix& F) override { return f_(u_, D.rows, D.data(), F.data()); }
  bool response(const molscf::Matrix& D, const molscf::Matrix& dD, molscf::Matrix& F1) override {
    if (!r_) return false;
    F1 = molscf::Matrix(D.rows, D.cols);
    return r_(u_, D.rows, D.data(), dD.data(), F1.data()) != 0;
  }

 private:
  molscf_callback_fn f_;
  molscf_response_fn r_;
  void* u_;
};

ptrdiff_t add(molscf_scf* h, double strength, auto&& make) {
  ptrdiff_t idx = -1;
  const int st = guard([&] {
    auto& s = *need(h).scf;
    idx = static_cast<ptrdiff_t>(s.add_perturbation(make(s), strength));
    return 0;
  });
  return st ? st : idx;
}

ptrdiff_t add_cb(molscf_scf* h, molscf_callback_fn fn, molscf_response_fn resp, void* user, double strength) {
  return add(h, strength, [&](molscf::SCF&) -> std::shared_ptr<molscf::Perturbation> {
    if (!fn) bad("null callback");
    return std::make_shared<CPerturbation>(fn, resp, user);
  });
}

}  // namespace

extern "C" {

const char* molscf_last_error(void) { return g_error.c_str(); }

molscf_scf* molscf_create(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity, const char* basis,
                          const char* aux) {
  std::unique_ptr<molscf_scf> h;
  const int st = guard([&] {
    if (!natom || !Z || !xyz || !basis) bad("natom must be > 0 and Z, xyz, basis must not be NULL");
    molscf::Molecule mol;
    mol.charge = charge;
    mol.multiplicity = multiplicity;
    for (size_t i = 0; i < natom; ++i) mol.atoms.push_back({Z[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    auto b = molscf::load_basis(mol, basis);
    h = std::make_unique<molscf_scf>();
    if (aux) {
      auto a = std::strcmp(aux, "auto") == 0 ? molscf::auto_aux(mol, b) : molscf::load_basis(mol, aux);
      h->scf = std::make_unique<molscf::SCF>(mol, std::move(b));
      h->scf->set_aux_basis(std::move(a));
    } else {
      h->scf = std::make_unique<molscf::SCF>(mol, std::move(b));
    }
    return 0;
  });
  return st ? nullptr : h.release();
}

int molscf_set_ecp(molscf_scf* scf, const char* name_or_file) {
  return guard([&] {
    auto& s = *need(scf).scf;
    if (!name_or_file) bad("null ECP name");
    auto c = molscf::load_ecp(s.molecule(), name_or_file);
    const int n = static_cast<int>(c.size());
    s.set_ecp(std::move(c));
    return n;
  });
}

int molscf_destroy(molscf_scf* scf) {
  delete scf;
  return 0;
}

int molscf_options_default(molscf_options* out) {
  return guard([&] {
    const molscf::Options d;
    need(out) = molscf_options{sizeof(molscf_options), "hf", MOLSCF_RESTRICTED, MOLSCF_JK_AUTO, MOLSCF_GUESS_SAD,
                               d.verbosity, "sto-3g", d.convergence.energy, d.convergence.commutator,
                               d.convergence.gradient, d.convergence.density_rms, d.convergence.density_max,
                               d.max_iterations, d.diis_size, d.adiis, d.adiis_threshold, d.damping, d.level_shift,
                               MOLSCF_SECOND_ORDER_AUTO, d.incremental_fock, d.full_rebuild_every,
                               d.integral_threshold, d.linear_dependence, d.grid_level, d.memory_mb, d.threads};
    return 0;
  });
}

int molscf_set_options(molscf_scf* scf, const molscf_options* opt) {
  return guard([&] {
    auto& o = need(opt);
    if (o.struct_size < sizeof(size_t)) bad("molscf_options.struct_size not set (use molscf_options_default)");
    molscf_options c;
    molscf_options_default(&c);
    std::memcpy(&c, &o, std::min(o.struct_size, sizeof c));  // an older caller's tail keeps the defaults
    auto in = [](int v, int hi, const char* what) {
      if (v < 0 || v > hi) bad(std::string("invalid ") + what);
      return v;
    };
    auto& target = need(scf).scf->options();
    molscf::Options m;  // filled completely before it replaces the live options: a rejected enum leaves them untouched
    m.method = c.method ? c.method : "hf";
    m.reference = static_cast<molscf::Reference>(in(c.reference, 1, "reference"));
    m.jk = static_cast<molscf::JKMethod>(in(c.jk, 3, "jk"));
    m.guess = static_cast<molscf::Guess>(in(c.guess, 3, "guess"));
    m.guess_basis = c.guess_basis ? c.guess_basis : "sto-3g";
    m.convergence = {c.conv_energy, c.conv_commutator, c.conv_gradient, c.conv_density_rms, c.conv_density_max};
    m.max_iterations = c.max_iterations;
    m.diis_size = c.diis_size;
    m.adiis = c.adiis != 0;
    m.adiis_threshold = c.adiis_threshold;
    m.damping = c.damping;
    m.level_shift = c.level_shift;
    m.second_order = static_cast<molscf::SecondOrder>(in(c.second_order, 2, "second_order"));
    m.incremental_fock = c.incremental_fock != 0;
    m.full_rebuild_every = c.full_rebuild_every;
    m.integral_threshold = c.integral_threshold;
    m.linear_dependence = c.linear_dependence;
    m.grid_level = c.grid_level;
    m.memory_mb = c.memory_mb;
    m.threads = c.threads;
    m.verbosity = c.verbosity;
    target = std::move(m);
    return 0;
  });
}

int molscf_run(molscf_scf* scf, molscf_result* result) {
  return guard([&] {
    auto& h = need(scf);
    h.has_res = false;
    h.res = h.scf->run();
    h.has_res = true;
    if (result) {
      molscf_result r{};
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
      std::memcpy(result, &r, std::min(result->struct_size, sizeof r));  // caller sets struct_size
    }
    return h.res.converged ? 0 : 1;
  });
}

int molscf_get_dims(const molscf_scf* scf, size_t* nbf, size_t* nmo, int* nalpha, int* nbeta) {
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

int molscf_get_matrix(const molscf_scf* scf, molscf_quantity what, int spin, double* out, size_t nout) {
  return guard([&] {
    auto& h = need(scf);
    if (spin != 0 && spin != 1) bad("spin must be 0 or 1");
    const double* src = nullptr;
    size_t n = 0;
    molscf::Matrix total;
    if (what == MOLSCF_Q_OVERLAP || what == MOLSCF_Q_CORE_H) {
      const auto& m = what == MOLSCF_Q_OVERLAP ? h.scf->overlap() : h.scf->core_hamiltonian();
      src = m.data(), n = m.size();
    } else {
      const auto& w = result_of(h).wfn;
      const int s = w.unrestricted ? spin : 0;
      switch (what) {
        case MOLSCF_Q_C: src = w.C[s].data(), n = w.C[s].size(); break;
        case MOLSCF_Q_EPS: src = w.eps[s].data(), n = w.eps[s].size(); break;
        case MOLSCF_Q_D: src = w.D[s].data(), n = w.D[s].size(); break;
        case MOLSCF_Q_F: src = w.F[s].data(), n = w.F[s].size(); break;
        case MOLSCF_Q_D_TOTAL: total = w.total_density(), src = total.data(), n = total.size(); break;
        default: bad("unknown quantity");
      }
    }
    if (!out || nout < n) throw Status{MOLSCF_ERR_BUFFER_TOO_SMALL, "buffer too small: need " + std::to_string(n) + " doubles"};
    std::copy(src, src + n, out);
    return 0;
  });
}

ptrdiff_t molscf_add_callback(molscf_scf* scf, molscf_callback_fn fn, void* user, double strength) {
  return add_cb(scf, fn, nullptr, user, strength);
}

ptrdiff_t molscf_add_callback_response(molscf_scf* scf, molscf_callback_fn fn, molscf_response_fn response, void* user,
                                       double strength) {
  return add_cb(scf, fn, response, user, strength);
}

ptrdiff_t molscf_add_one_electron(molscf_scf* scf, const double* V, size_t nV, double strength) {
  return add(scf, strength, [&](molscf::SCF& s) {
    const size_t n = s.basis().nbf();
    if (!V || nV != n * n) bad("V must have nbf*nbf elements");
    molscf::Matrix M(n, n);
    std::copy(V, V + nV, M.a.begin());
    return molscf::one_electron_perturbation(std::move(M));
  });
}

ptrdiff_t molscf_add_electric_field(molscf_scf* scf, const double* field, const double* origin, double strength) {
  return add(scf, strength, [&](molscf::SCF& s) {
    if (!field) bad("field is NULL");
    std::array<double, 3> f{field[0], field[1], field[2]}, o{};
    if (origin) o = {origin[0], origin[1], origin[2]};
    return molscf::electric_field(s, f, o);
  });
}

ptrdiff_t molscf_add_point_charges(molscf_scf* scf, size_t ncharge, const double* charge, const double* xyz,
                                   double strength) {
  return add(scf, strength, [&](molscf::SCF& s) {
    if (!ncharge || !charge || !xyz) bad("ncharge must be > 0 and charge, xyz must not be NULL");
    std::vector<gtoint::PointCharge> q;
    for (size_t i = 0; i < ncharge; ++i) q.push_back({charge[i], {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}});
    return molscf::point_charges(s, std::move(q));
  });
}

int molscf_set_strength(molscf_scf* scf, size_t index, double strength) {
  return guard([&] {
    need(scf).scf->set_strength(index, strength);  // out_of_range -> MOLSCF_ERR_FAILED
    return 0;
  });
}

int molscf_set_guess_from(molscf_scf* scf, const molscf_scf* other) {
  return guard([&] {
    need(scf).scf->set_guess(result_of(need(other)).wfn);
    return 0;
  });
}

int molscf_write_molden(const molscf_scf* scf, const char* path) {
  return guard([&] {
    auto& h = need(scf);
    if (!path) bad("path is NULL");
    molscf::write_molden(path, h.scf->molecule(), h.scf->basis(), result_of(h).wfn);
    return 0;
  });
}

int molscf_write_json(const molscf_scf* scf, const char* path, int matrices) {
  return guard([&] {
    auto& h = need(scf);
    if (!path) bad("path is NULL");
    molscf::write_json(path, result_of(h), matrices != 0);
    return 0;
  });
}

}  // extern "C"
