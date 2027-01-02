#include "scf/fock.hpp"

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/symmetry.hpp"
#include "core/timer.hpp"
#include "cosx/cosx.hpp"
#include "dft/grid.hpp"
#include "integrals/jk_builders.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

#include <omp.h>

namespace dusk {

namespace {
constexpr double kMB = 1048576.0;
// Options for a builder that may hold `bytes` of the J/K share: the builders size themselves from 3/4 of
// Options::memory_mb (RI tensor or batches and Z, integral-direct buffers, COSX plan and batches within it), so they
// get the memory_mb whose 3/4 is their share (none left: 0, i.e. the smallest batches and buffers they allow)
Options with_jk_share(const Options& opt, double bytes) {
  Options o = opt;
  o.memory_mb = std::max(bytes, 0.0) / 0.75 / kMB;
  return o;
}
// the builder in double precision again, also when a build throws
struct LowOff {
  JKBuilder* jk;
  ~LowOff() { if (jk) jk->set_low_precision(false); }
};
// RIBuilder::set_invariant_density for a scope (null: nothing)
struct SkeletonJ {
  RIBuilder* ri;
  const bool on;
  explicit SkeletonJ(RIBuilder* b) : ri(b), on(b && b->set_invariant_density(true)) {}
  ~SkeletonJ() { if (ri) ri->set_invariant_density(false); }
};
// as make_jk
bool ri_single(const Options& opt) { return opt.ri_single_precision || std::getenv("DUSK_RI_SINGLE") != nullptr; }
// a reduced RI builder pays below this share of the auxiliary functions
constexpr double kReducedRi = 0.7;
// One atom's grid stands for the m equal atoms of its orbit, so its error adds up m times: C60 (m = 60) in def2-SVP was
// off by up to 0.9 mEh (PBE) and 4.9 mEh (HF COSX) at the default levels. Finer reduced grids from these m on (XC + 1;
// COSX + 1, above kHugeOrbit + 2), but never one with more points than the whole grid of the level asked for (the
// unpruned level 5 has ten times the points of level 4: ferrocene, 3 unique of 21 atoms, stays at 4)
constexpr std::size_t kLargeOrbit = 10, kHugeOrbit = 24;
}  // namespace

std::unique_ptr<JKBuilder> FockModel::make_full(const bite::Basis* aux, const Options& opt, const Molecule* mol, bool save) const {
  if (cx_op_.sr != 0) return make_cosx(*mol, *basis_, aux, opt, 0.0, nullptr, nullptr, nullptr, nullptr, cx_op_);
  if (one_tensor_)
    return std::make_unique<RIBuilder>(*basis_, *aux, opt, 0.0, ri_single(opt), nullptr, bx_ / ax_, omega_);
  return make_jk(*basis_, aux, opt, 0.0, mol, save);
}

FockModel::FockModel(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux, const Options& options,
                     const Matrix& H, const std::vector<Term>& terms, bool unrestricted, JKCallback external_jk,
                     const bite::Basis* hessian_aux, bool symmetric)
    : mol_(mol), aux_(aux), H_(H), terms_(terms), uhf_(unrestricted), enuc_(mol.nuclear_repulsion()), basis_(&basis),
      haux_(nullptr), opt_(options) {
  Options opt = options;
  const bool hooked = (bool)external_jk;
  hooked_ = hooked;
  // redundant when the Fock builds are RI already: then the response uses them (a host J/K hook is never RI)
  if (opt.hessian_df && hessian_aux && (hooked || resolve_jk_method(basis, aux != nullptr, opt, 0.0) != JKMethod::RI))
    haux_ = hessian_aux;
  opt_.jk = JKMethod::RI;
  // Kohn-Sham: exact exchange ax K(1/r) + bx K(erfc(omega r)/r), plus Vxc; HF is ax = 1
  std::string method_lc = opt.method;
  for (char& c : method_lc) c = (char)std::tolower((unsigned char)c);
  const bool ks = ks_ = method_lc != "hf";
  dft::Functional& fun = fun_;
  if (ks) {
    fun = dft::parse_functional(opt.method);
    ax_ = fun.alpha, bx_ = fun.beta;
    if (bx_ != 0 && hooked)
      throw std::invalid_argument("set_jk_builder: method '" + opt.method +
                                  "' has range-separated exact exchange, which needs a long-range K the external builder cannot give");
  }
  if (ax_ == 0 && bx_ == 0 && !hooked && opt.jk == JKMethod::COSX) opt.jk = JKMethod::Auto;  // no exact exchange: J alone, without the COSX grid
  method_ = opt.jk;
  cosx_ = !hooked && opt.jk == JKMethod::COSX;
  omega_ = -fun.omega;
  if (cosx_ && bx_ != 0 && !haux_ && opt.hessian_threshold <= opt.integral_threshold) {  // else the response has builders of its own
    const double kx = ax_ != 0 ? ax_ : bx_;
    cx_op_ = {ax_ / kx, bx_ / kx, fun.omega}, ax_ = kx, bx_ = 0;
  }
  one_tensor_ = opt.ri_rsh_one_tensor && bx_ != 0 && ax_ > 0 && ax_ + bx_ > 0.05 * ax_ && aux && !hooked &&
                resolve_jk_method(basis, true, opt, 0.0) == JKMethod::RI;
  // One budget for the SCF stage (MemoryPlan): the J/K builders within 3/4 of memory_mb - the K(1/r) builder first, as
  // it always was, the K(erfc) builder of a range-separated hybrid from what it leaves -, the XC object what is left
  // of memory_mb after them and the SCF's own matrices
  plan_.total = opt.memory_mb * kMB;
  const double jk_share = 0.75 * plan_.total;
  ri_ = aux && !hooked && (cosx_ || resolve_jk_method(basis, true, opt, 0.0) == JKMethod::RI);
  // in a symmetric run the whole RI builders are made on first use only; the plan reserves what they would take
  const bool later = ri_ && !cosx_ && symmetric;
  exact_ = !hooked && !cosx_ && (opt.jk == JKMethod::Auto ? !aux : opt.jk != JKMethod::RI);
  // as are the whole stored (or spilled) exact ones; an integral-direct one holds nothing and is made now
  auto exact_later = [&](const Options& o, double omega, double& planned) {
    if (!(symmetric && exact_ && opt.jk != JKMethod::Direct && opt.eri_file.empty())) return false;
    const double bytes = (double)stored_jk_bytes(basis, o, omega), mem = o.memory_mb * kMB;
    if (bytes > mem && o.spill == Spill::Never) return false;
    planned = bytes <= mem ? bytes : 0.75 * mem;  // on disk: the read buffer
    return true;
  };
  bool defer_jk = false, defer_sr = false;
  // a range-separated hybrid with RI: both tensors in core if they fit the J/K share together, else half of it each
  // (the K(1/r) builder alone in core would leave the other too little: many passes of integral-direct RI)
  bool& split = split_;
  if (short_range() && aux && !hooked && resolve_jk_method(basis, true, opt, 0.0) == JKMethod::RI) {
    Timer tm("jk_setup");
    split = (double)RIBuilder::in_core_bytes(basis, *aux, opt, 0.0) + (double)RIBuilder::in_core_bytes(basis, *aux, opt, -fun.omega) >
            jk_share;
  }
  if (!later) {
    Timer tm("jk_setup");
    if (hooked) {  // SCF::set_jk_builder replaces every builder; what it cannot express is refused
      if (opt.jk == JKMethod::RI)
        throw std::invalid_argument("set_jk_builder: Options::jk = RI is DUSK's own density fitting and bypasses the external builder");
      if (opt.jk == JKMethod::COSX)
        throw std::invalid_argument("set_jk_builder: Options::jk = COSX is DUSK's own semi-numerical exchange and bypasses the external builder");
      jk_ = make_callback_jk(std::move(external_jk), basis.nbf());
    } else if (!(cosx_ && symmetric) && !(defer_jk = exact_later(opt, 0.0, plan_.jk))) {  // COSX: in jk(), on the unique atoms
      // an eri_file computed here is written in the background; SCF::run waits for it (finish_eri_save)
      Options o = split ? with_jk_share(opt, jk_share / 2) : opt;
      jk_ = make_full(aux, o, &mol, true);
    }
  }
  const auto planned = [&](const JKBuilder& b) { return (double)(ax_ == 0 && !hooked ? b.coulomb_bytes() : b.memory_bytes()); };
  if (!defer_jk) plan_.jk = jk_ ? planned(*jk_) : 0.0;
  if (auto* cx = dynamic_cast<CosxBuilder*>(jk_.get()); cx && ks) cx->set_share(ax_);  // cosx() does it for those made later
  if (later) {
    Timer tm("jk_setup");
    plan_.jk = std::min((double)RIBuilder::in_core_bytes(basis, *aux, ri_options(false), 0.0), split ? jk_share / 2 : jk_share);
  } else if (ri_ && cosx_ && symmetric) {  // the tensor of its RI-J, if that will be in core
    if (const double b = (double)RIBuilder::in_core_bytes(basis, *aux, opt, 0.0); b <= jk_share) plan_.jk = b;
  }
  if (short_range()) {
    Timer tm("jk_setup");
    if (later) {
      plan_.jk_sr = std::min((double)RIBuilder::in_core_bytes(basis, *aux, ri_options(true), omega_),
                             split ? jk_share / 2 : jk_share - plan_.jk);
    } else if (!(cosx_ && symmetric) &&
               !(defer_sr = exact_later(with_jk_share(opt, jk_share - plan_.jk), omega_, plan_.jk_sr))) {
      jk_sr_ = make_jk(basis, aux, with_jk_share(opt, split ? jk_share / 2 : jk_share - plan_.jk), omega_, &mol);
      plan_.jk_sr = (double)jk_sr_->memory_bytes();
    }
  }
  // build_response's B Co (second-order steps; RI-K in core): only within what the builders leave of the J/K share
  if (ax_ != 0 && (jk_ || later)) {
    // the occupied columns of build_response's factors: both spins, or the alpha orbitals of a restricted reference
    const int ne = std::max(0, mol.nelectrons());
    const std::size_t r = (std::size_t)(unrestricted ? ne : std::max(0, (ne + mol.multiplicity - 1) / 2));
    double with = jk_ ? (double)jk_->memory_bytes(r) : plan_.jk + 8.0 * (double)basis.nbf() * (double)r * (double)aux->nbf();
    if (!jk_ && with > (split ? jk_share / 2 : jk_share)) with = plan_.jk;
    if (with > plan_.jk && with + plan_.jk_sr <= jk_share) plan_.response = with - plan_.jk;
  }
  if (jk_) jk_->limit_memory((std::size_t)std::max(0.0, jk_share - plan_.jk_sr));
  // The chunk buffers of integral-direct Fock builds are free again when a Hessian product runs, but the fitting tensor
  // stays allocated during the next Fock build: these buffers get what it leaves, at least a quarter of their window
  // (one buffer a thread)
  if (haux_) {
    double window = 0;
    for (const JKBuilder* b : {jk_.get(), jk_sr_.get()})
      if (b) window = std::max(window, (double)b->memory_bytes() - (double)b->held_bytes());
    plan_.reserved = std::max(0.0, jk_share - (jk_ ? (double)jk_->held_bytes() : defer_jk ? plan_.jk : 0.0) -
                                       (jk_sr_ ? (double)jk_sr_->held_bytes() : defer_sr ? plan_.jk_sr : 0.0) - plan_.response);
    const Options o = with_jk_share(opt_, plan_.reserved);
    double need = (double)RIBuilder::in_core_bytes(basis, *haux_, o, 0.0);
    if (short_range()) need += (double)RIBuilder::in_core_bytes(basis, *haux_, o, omega_);
    if (need + window / 4 > plan_.reserved) {  // batches would recompute the tensor several times per product
      if (opt.verbosity >= 1)
        std::printf("     hessian_df needs %.0f MB, memory_mb leaves %.0f: exact Hessian products\n", need / kMB, plan_.reserved / kMB);
      haux_ = nullptr;
      plan_.reserved = 0;
    } else {
      for (JKBuilder* b : {jk_.get(), jk_sr_.get()})
        if (b && b->memory_bytes() > b->held_bytes()) b->limit_memory((std::size_t)((double)b->held_bytes() + plan_.reserved - need));
      if (!defer_jk) plan_.jk = jk_ ? planned(*jk_) : 0.0;
      if (!defer_sr) plan_.jk_sr = jk_sr_ ? (double)jk_sr_->memory_bytes() : 0.0;
    }
  }
  // only integral-direct builders have working memory but hold none of it
  loose_ = opt.hessian_threshold > opt.integral_threshold && jk_ && jk_->memory_bytes() > 0 && jk_->held_bytes() == 0;
  // DIIS pairs, the accumulated J, K, K(erfc), Vxc and the built density, orbitals, overlap and orthogonaliser (estimate)
  const double n = (double)basis.nbf(), nd = unrestricted ? 2.0 : 1.0;
  plan_.scf = 8.0 * n * n * (nd * (2.0 * std::max(opt.diis_size, 0) + 5.0) + 10.0);
  // no more than a quarter of the total, so that it takes little from the AO cache
  if (solvent_only() && opt.reference != Reference::RestrictedOpen)
    make_model(std::min(0.25 * plan_.total, plan_.total - plan_.jk - plan_.jk_sr - plan_.response - plan_.reserved - plan_.scf));
  if (ks) {
    // with the hessian_df tensor the J/K part is the whole share: `reserved` counts the Fock builds' buffers as free
    const double jk_all = haux_ ? jk_share : plan_.jk + plan_.jk_sr + plan_.response;
    plan_.xc = std::max(0.0, plan_.total - jk_all - plan_.scf - plan_.model);
    if (!symmetric) xc();
  }
  if (auto* cx = dynamic_cast<CosxBuilder*>(jk_.get()); cx) store_potentials(*cx, true), whole_store_ = true;
  if (opt.verbosity >= 2) {
    char xc_use[96] = "";  // a symmetric model has no XC object yet
    if (xc_ || !ks)  // HF: zeros
      std::snprintf(xc_use, sizeof xc_use, " (AO cache %.0f, buffers %.0f, work %.0f)",
                    xc_ ? (double)xc_->ao_cache_bytes() / kMB : 0.0, xc_ ? (double)xc_->buffer_bytes() / kMB : 0.0,
                    xc_ ? (double)xc_->work_bytes() / kMB : 0.0);
    std::printf("     memory_mb %.0f: J/K %.0f MB%s, response %.0f, reserved %.0f, SCF matrices %.0f, model Hessian %.0f, XC %.0f%s, "
                "up to %.0f for the COSX potentials\n",
                opt.memory_mb, plan_.jk / kMB,
                short_range() ? (" + K(erfc) " + std::to_string((long long)(plan_.jk_sr / kMB)) + " MB").c_str() : "",
                plan_.response / kMB, plan_.reserved / kMB, plan_.scf / kMB, plan_.model / kMB, plan_.xc / kMB, xc_use, plan_.store / kMB);
  }
}

dft::XC* FockModel::xc(bool reduced) {
  if (!ks_) return nullptr;
  std::unique_ptr<dft::XC>& x = reduced ? xc_red_ : xc_;
  if (!x) {
    Timer tm("xc_setup");  // grid_build is timed inside
    dft::GridChoice choice;
    int level = opt_.grid_level, nl_level = opt_.nl_grid_level;
    if (reduced) {
      choice.symmetry = red_group_.get();
      ++reduced_setups;
      // the automatic VV10 grid stays that of Options::grid_level
      if (!nl_level) nl_level = dft::nl_grid_default(level);
      level = reduced_level(level, false, "XC");
    }
    double share = plan_.xc;
    // made after the reduced COSX builder: that has its potentials already
    if (const auto* cx = static_cast<const CosxBuilder*>(cx_red_.get()); cx && !reduced)
      share = std::clamp(left_with(*cx) - (double)cx->store_bytes(), 0.0, share);
    x = std::make_unique<dft::XC>(mol_, *basis_, opt_.method, level, opt_.threads,
                                  (!reduced && coarse_level() ? 0.75 : 1.0) * share / kMB,
                                  opt_.grid_radial_points, nl_level, opt_.incremental_fock, uhf_,
                                  opt_.grid_pruning, choice);
    if (reduced && opt_.verbosity >= 2)
      std::printf("     symmetry: XC on the %zu points of the unique atoms%s; AO cache %.0f MB, buffers %.0f, work %.0f\n",
                  x->grid().size(),
                  x->nl_grid().size() ? (", VV10 on " + std::to_string(x->nl_grid().size()) + " points").c_str() : "",
                  (double)x->ao_cache_bytes() / kMB, (double)x->buffer_bytes() / kMB, (double)x->work_bytes() / kMB);
  }
  // one AO cache at a time: the plan has memory for one
  dft::XC* other = (reduced ? xc_ : xc_red_).get();
  if (reduced != xc_last_red_ && other) other->suspend_ao_cache(true), x->suspend_ao_cache(false);
  xc_last_red_ = reduced;
  return x.get();
}

int FockModel::reduced_level(int level, bool cosx, const char* what) const {
  const std::vector<std::size_t>& sizes = red_group_->orbit_sizes();
  const std::size_t m = *std::max_element(sizes.begin(), sizes.end());
  if (m < kLargeOrbit || level < 1 || level >= 5) return level;  // an invalid level stays invalid
  int raised = std::min(5, level + (cosx && m > kHugeOrbit ? 2 : 1));
  auto points = [](int l, std::size_t atoms) { return dft::kLevelPoints[l - 1] * (double)atoms; };
  while (raised > level && points(raised, sizes.size()) > points(level, mol_.atoms.size())) --raised;
  if (raised == level) return level;
  if (opt_.verbosity >= 1)
    std::printf("     symmetry: %s grid level %d -> %d, %zu equal atoms share one atom's grid\n", what, level, raised, m);
  return raised;
}

JKBuilder* FockModel::jk(bool reduced) {
  if (cosx_) {
    std::shared_ptr<JKBuilder>* j = &cx_j_;
    // one RI-J tensor at a time: the whole one, once made, serves the reduced COSX as well
    if (!reduced && !jk_ && cx_j_red_) cx_red_.reset(), cx_j_red_.reset(), built_jk_ = built_sr_ = nullptr;
    if (!ri_ && reduced && !cx_red_ && !jk_ && reduced_exact && red_group_ && red_group_->order() > 1 &&
        opt_.eri_file.empty()) {  // without an auxiliary basis: the exact J of the unique quartets
      Timer tm("jk_setup");
      Options o = opt_;
      o.jk = JKMethod::Auto;
      if (!cx_j_red_)
        if (const double bytes = reduced_exact_bytes(o, 0.0); bytes >= 0) {
          cx_j_red_ = make_reduced_exact(o, 0.0, bytes);
          if (ks_) plan_.xc = std::min(plan_.xc, std::max(0.0, plan_.total - plan_.scf - plan_.model - (double)cx_j_red_->held_bytes()));
        }
      if (cx_j_red_) j = &cx_j_red_;
    }
    if (ri_ && reduced && !cx_red_ && !jk_ && reduced_ri && ri_reduced()) {  // the RI-J of the unique shells for the reduced COSX
      Timer tm("jk_setup");
      const RISymmetry sym{aux_sym_, false};
      if (!cx_j_red_) cx_j_red_ = std::make_shared<RIBuilder>(*basis_, *aux_, opt_, 0.0, ri_single(opt_), &sym);
      j = &cx_j_red_;
    }
    return cosx(reduced ? cx_red_ : jk_, reduced, 0.0, j, cx_plan_);
  }
  if (exact_) return exact(false, reduced);
  if (!ri_) return jk_.get();
  return ri(false, reduced && reduced_ri && ri_reduced());
}

JKBuilder* FockModel::jk_short(bool reduced) {
  if (!short_range()) return nullptr;
  if (cosx_) return cosx(reduced ? cx_sr_red_ : jk_sr_, reduced, omega_, nullptr, cx_sr_plan_);
  if (exact_) return exact(true, reduced);
  if (!ri_) return jk_sr_.get();
  return ri(true, reduced && reduced_ri && ri_reduced());
}

// the options of a whole or reduced RI builder: its part of the J/K share, as the constructor gives it
Options FockModel::ri_options(bool sr) const {
  const double share = 0.75 * plan_.total;
  if (cosx_ || (!sr && !split_)) return opt_;
  return with_jk_share(opt_, split_ ? share / 2 : share - plan_.jk);
}

bool FockModel::ri_reduced() {
  if (ri_red_ >= 0 || !red_group_) return ri_red_ == 1;
  ri_red_ = 0;
  if (one_tensor_) {  // its factor of the metric does not commute with the group (RIBuilder)
    if (opt_.verbosity >= 1) std::printf("     symmetry: RI from all auxiliary shells (ri_rsh_one_tensor)\n");
    return false;
  }
  Timer tm("jk_setup");
  try {
    aux_sym_ = std::make_shared<const BasisSymmetry>(*red_group_, *aux_);
  } catch (const std::invalid_argument& e) {  // equivalent atoms with different auxiliary functions
    if (opt_.verbosity >= 1) std::printf("     symmetry: RI from all auxiliary shells (%s)\n", e.what());
    return false;
  }
  std::size_t nu = 0;
  for (std::size_t s : aux_sym_->unique_shells()) nu += aux_->shell(s).nfunc;
  if ((double)nu > kReducedRi * (double)aux_->nbf()) return false;
  ri_red_bytes_ = 0;
  for (int sr = 0; sr < (bx_ != 0 && !cosx_ ? 2 : 1); ++sr) {  // both reduced, or both whole
    const Options o = ri_options(sr);
    const std::size_t bytes = RIBuilder::in_core_bytes(*basis_, *aux_, o, sr ? omega_ : 0.0, nu);
    if ((double)bytes > 0.75 * o.memory_mb * kMB) return false;
    ri_red_bytes_ += bytes;
  }
  ri_red_ = 1;
  return true;
}

RIBuilder* FockModel::pair_orbit_j(JKBuilder* jk, bool red) {
  if (!red || !direct_ri_j || !aux_) return nullptr;
  if (const auto* cx = dynamic_cast<const CosxBuilder*>(jk)) jk = cx->j_builder();
  auto* ri = dynamic_cast<RIBuilder*>(jk);
  if (!ri || ri->in_core() || ri->reduced()) return nullptr;
  if (!aux_sym_) {
    try {
      aux_sym_ = std::make_shared<const BasisSymmetry>(*red_group_, *aux_);
    } catch (const std::invalid_argument&) {  // equivalent atoms with different auxiliary functions
      return nullptr;
    }
  }
  ri->set_symmetry(red_sym_, aux_sym_);
  return ri;
}

double FockModel::reduced_exact_bytes(const Options& o, double omega) const {
  if (o.jk != JKMethod::Direct) {
    const double bytes = (double)stored_jk_bytes(*basis_, o, omega, red_sym_.get());
    if (bytes <= o.memory_mb * kMB) return bytes;
    // the whole one, which is larger, goes to disk then; there is no reduced builder on disk
    if (o.spill != Spill::Never) return -1;
  }
  return 0;
}

std::unique_ptr<JKBuilder> FockModel::make_reduced_exact(const Options& o, double omega, double bytes) const {
  if (opt_.verbosity >= 2)
    std::printf("     symmetry: %sJ/K from the unique shell quartets, %s %.0f MB\n", omega != 0 ? "short-range " : "",
                bytes > 0 ? "stored" : "integral-direct", bytes / kMB);
  if (bytes > 0) return std::make_unique<StoredJK>(*basis_, o, omega, red_sym_);
  return make_direct_jk(*basis_, o, omega, red_sym_);
}

JKBuilder* FockModel::exact(bool sr, bool reduced) {
  reduced = reduced && reduced_exact && red_group_ && red_group_->order() > 1 && opt_.eri_file.empty() && !no_red_[sr];
  if (reduced && !sr && bx_ != 0 && !jk_red_) {
    // both operators reduced or neither: a build holds jk() and jk_short() together, and one kind frees the other's
    Options p = opt_;
    p.jk = method_;
    const double r0 = reduced_exact_bytes(p, 0.0);
    if (r0 < 0 || reduced_exact_bytes(with_jk_share(p, 0.75 * plan_.total - r0), omega_) < 0) {
      no_red_[0] = no_red_[1] = true;
      return exact(sr, false);
    }
  }
  std::unique_ptr<JKBuilder>& own = reduced ? (sr ? jk_sr_red_ : jk_red_) : (sr ? jk_sr_ : jk_);
  if (own) return own.get();
  Timer tm("jk_setup");
  const double share = 0.75 * plan_.total, omega = sr ? omega_ : 0.0;
  std::unique_ptr<JKBuilder>&other = reduced ? jk_ : jk_red_, &other_sr = reduced ? jk_sr_ : jk_sr_red_;
  auto held = [](const std::unique_ptr<JKBuilder>& b) { return b ? (double)b->held_bytes() : 0.0; };
  Options o = opt_;
  o.jk = method_;
  // K(erfc) from what K(1/r) of its kind leaves of the J/K share
  if (sr) o = with_jk_share(o, share - (reduced ? held(jk_red_) : plan_.jk));
  double mine = sr ? plan_.jk_sr : plan_.jk;  // a whole one made here is stored or on disk, as planned
  if (reduced) {
    mine = reduced_exact_bytes(o, omega);
    if (mine < 0) {
      no_red_[sr] = true;
      return exact(sr, false);
    }
  }
  // as in ri(): the other kind goes when both do not fit the J/K share together, or what the plan of the XC object leaves
  // shortcut: an integral file on disk counts with its read buffer, so it is written again after the reduced builder
  // had to go; give it a smaller buffer when runs that alternate matter
  const double all = held(jk_) + held(jk_sr_) + held(jk_red_) + held(jk_sr_red_);
  if (mine > 0 && held(other) + held(other_sr) > 0 && all + mine > (ks_ ? plan_.total - plan_.scf - plan_.model - plan_.xc : share)) {
    if (held(other) > 0) other.reset();
    if (held(other_sr) > 0) other_sr.reset();
    built_jk_ = built_sr_ = nullptr;
  }
  if (reduced) {
    own = make_reduced_exact(o, omega, mine);
    // the XC object, made after the first J/K builder, gets what the reduced tensors leave
    if (ks_) plan_.xc = std::min(plan_.xc, std::max(0.0, plan_.total - plan_.scf - plan_.model - held(jk_red_) - held(jk_sr_red_)));
  } else {
    own = make_jk(*basis_, aux_, o, omega);
  }
  if (!sr) own->limit_memory((std::size_t)std::max(0.0, share - plan_.jk_sr));
  return own.get();
}

double FockModel::reduced_jk_bytes() const {
  return (jk_red_ ? (double)jk_red_->held_bytes() : 0.0) + (jk_sr_red_ ? (double)jk_sr_red_->held_bytes() : 0.0);
}

JKBuilder* FockModel::ri(bool sr, bool reduced) {
  std::unique_ptr<JKBuilder>& own = reduced ? (sr ? jk_sr_red_ : jk_red_) : (sr ? jk_sr_ : jk_);
  if (own) return own.get();
  // the other kind goes first when both do not fit the J/K share together, or (Kohn-Sham) what the plan of the XC object
  // leaves, which is one kind only; its next use makes it again
  // shortcut: that plan is a limit, a small molecule fills little of it; test the XC object's bytes when the repeated
  // tensors of runs that alternate cost too much
  std::unique_ptr<JKBuilder>&other = reduced ? jk_ : jk_red_, &other_sr = reduced ? jk_sr_ : jk_sr_red_;
  const double held = (other ? (double)other->held_bytes() : 0.0) + (other_sr ? (double)other_sr->held_bytes() : 0.0);
  const double mine = reduced ? (double)ri_red_bytes_ : plan_.jk + plan_.jk_sr;
  if (held > 0 && held + mine > (ks_ ? plan_.total - plan_.scf - plan_.model - plan_.xc : 0.75 * plan_.total)) other.reset(), other_sr.reset(), built_jk_ = built_sr_ = nullptr;
  Timer tm("jk_setup");
  const Options o = ri_options(sr);
  const double omega = sr ? omega_ : 0.0;
  if (reduced) {
    const RISymmetry sym{aux_sym_, sr || ax_ != 0};
    own = std::make_unique<RIBuilder>(*basis_, *aux_, o, omega, ri_single(opt_), &sym);
  } else {
    own = sr ? make_jk(*basis_, aux_, o, omega) : make_full(aux_, o);
    if (!sr) own->limit_memory((std::size_t)std::max(0.0, 0.75 * plan_.total - plan_.jk_sr));
  }
  if (opt_.verbosity >= 2) {
    const auto* b = static_cast<const RIBuilder*>(own.get());
    std::printf("     symmetry: %sRI builder from %zu of %zu auxiliary functions%s, %.0f MB\n", sr ? "short-range " : "",
                b->columns(), aux_->nbf(), b->in_core() ? "" : " (not in core)", (double)b->memory_bytes() / kMB);
  }
  return own.get();
}

JKBuilder* FockModel::cosx(std::unique_ptr<JKBuilder>& own, bool reduced, double omega, std::shared_ptr<JKBuilder>* j,
                           std::shared_ptr<const bite::PointPotentialPlan>& plan) {
  if (!own) {
    Timer tm("jk_setup");
    // the builder the constructor made for the whole grid (a model without a symmetry) has them already
    if (const auto* whole = static_cast<const CosxBuilder*>((omega == 0 ? jk_ : jk_sr_).get()); whole) {
      if (!plan) plan = whole->plan();
      if (j == &cx_j_ && !*j) *j = whole->shared_j();
    }
    Options o = cosx_options();
    if (reduced) {
      ++reduced_setups;
      o.cosx_grid_level = reduced_level(o.cosx_grid_level, true, omega == 0 ? "COSX" : "short-range COSX");
    }
    own = make_cosx(mol_, *basis_, aux_, o, omega, reduced ? red_group_.get() : nullptr, reduced ? red_sym_.get() : nullptr,
                    j ? *j : nullptr, plan, omega == 0 ? cx_op_ : KOperator{});
    auto* made = static_cast<CosxBuilder*>(own.get());
    if (omega == 0 && ks_) made->set_share(ax_);
    plan = made->plan();
    // the memory left holds the potentials of one builder: the reduced one, unless the constructor gave it to the whole one
    if (omega == 0 && reduced && !whole_store_) store_potentials(*made, false);
    if (j) *j = made->shared_j();
  }
  return own.get();
}

double FockModel::left_with(const CosxBuilder& cx) const {
  return plan_.total - (double)cx.base_bytes() - plan_.jk_sr - plan_.response - plan_.reserved - plan_.scf - plan_.model;
}

void FockModel::store_potentials(CosxBuilder& cx, bool whole) {
  if (!cx.coarse() || ax_ == 0) return;
  // the coarse XC grid is built later (coarse_grid()), but never with a symmetry
  const dft::XC* xc = ks_ ? this->xc(!whole) : nullptr;
  const double held = xc ? (double)(xc->ao_cache_bytes() + xc->buffer_bytes() + xc->work_bytes()) + (whole ? 0.25 * plan_.xc : 0.0) : 0.0;
  plan_.store = std::max(0.0, left_with(cx) - held);
  cx.set_store((std::size_t)plan_.store);
}

Options FockModel::cosx_options() const {
  Options o = opt_;
  o.jk = JKMethod::COSX;  // opt_.jk is that of the hessian_df builders
  return o;
}

void FockModel::set_symmetry(std::shared_ptr<const BasisSymmetry> s, std::shared_ptr<const SymmetryGroup> g) {
  sym_ = std::move(s), group_ = std::move(g), averaged = false;
}

void FockModel::adopt_group() {
  if (!group_ || (red_group_ && same_operations(*group_, *red_group_))) return;
  xc_red_.reset(), cx_red_.reset(), cx_sr_red_.reset();
  jk_red_.reset(), jk_sr_red_.reset(), cx_j_red_.reset(), aux_sym_.reset(), ri_red_ = -1;
  no_red_[0] = no_red_[1] = false;
  if (red_group_) built_red_x_ = -1, built_jk_ = built_sr_ = nullptr;
  if (xc_last_red_ && xc_) xc_->suspend_ao_cache(false);
  xc_last_red_ = false;
  red_group_ = group_, red_sym_ = sym_;
}

bool FockModel::reduced_run(const SymmetryGroup* run) const {
  if (!run || !reduced_quadratures) return false;
  if (!red_group_ || !same_operations(*run, *red_group_))
    throw std::logic_error("FockModel: the reduced quadratures belong to another symmetry group than the run");
  return true;
}

bool FockModel::made_full_objects() const {
  // a whole integral-direct builder holds nothing and is made with the model: not counted
  auto tensor = [](const JKBuilder* b) { return dynamic_cast<const StoredJK*>(b) || dynamic_cast<const SpilledJK*>(b); };
  return (ks_ && xc_) || ((cosx_ || (ri_ && ri_red_ == 1)) && (jk_ || jk_sr_)) ||
         (exact_ && red_group_ && (tensor(jk_.get()) || tensor(jk_sr_.get())));
}

bool FockModel::invariant(const std::vector<Matrix>& D) const {
  for (const Matrix& d : D)
    if (!(sym_->asymmetry(d, opt_.threads) <= kDensityAsymmetry)) return false;
  return true;
}

dft::XC* FockModel::active_xc(bool reduced) {
  if (coarse_xc && ks_ && !reduced) return coarse_grid();
  if (!coarse_response) xc_coarse_.reset();
  dvxc_.clear(), dexc_ = 0;
  return xc(reduced);
}

dft::XC* FockModel::coarse_grid() {
  if (!xc_coarse_) {
    Timer tm("xc_setup");
    // without VV10: its grid is the same coarse one in both objects, so it would cost here what it costs there
    xc_coarse_ = std::make_unique<dft::XC>(mol_, *basis_, opt_.method, opt_.xc_coarse_level, opt_.threads, 0.25 * plan_.xc / kMB, 0,
                                           -1, opt_.incremental_fock, uhf_, opt_.grid_pruning);
  }
  return xc_coarse_.get();
}

// J and K of the spin densities (from the orbitals Co if given, of a response density with Y); two equal ones (UHF at a
// closed-shell solution) take one build. Built together, single-precision K rounds them differently, and a run that stays
// at a spin-restricted saddle in double leaves it (Fe(II) complex under an XCW restraint: 5e-2 Eh).
// RI Fock builds: J of the total density alone, returned in J[0]
static void build_spins(JKBuilder& jk, const std::vector<Matrix>* Co, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                        std::vector<Matrix>* K, const std::vector<Matrix>* Y = nullptr) {
  auto build = [&](const std::vector<Matrix>* C, const std::vector<Matrix>* y, const std::vector<Matrix>& d) {
    if (C && y) jk.build_response(*C, *y, d, J, K);
    else if (C) jk.build_occ(*C, d, J, K);
    else jk.build(d, J, K);
  };
  if (D.size() != 2) return build(Co, Y, D);
  if (D[0].a != D[1].a || (Co && (*Co)[0].a != (*Co)[1].a)) {
    if (Y || !J || !jk.prefers_orbitals()) return build(Co, Y, D);
    Matrix Dt = D[0];
    la::axpy(Dt, 1.0, D[1]);
    if (K) Co ? jk.build_occ(*Co, D, nullptr, K) : jk.build(D, nullptr, K);
    jk.build({std::move(Dt)}, J, nullptr);
    J->push_back(Matrix(D[0].rows, D[0].cols));
    return;
  }
  const std::vector<Matrix> C1(Co ? 1 : 0, Co ? (*Co)[0] : Matrix()), Y1(Y ? 1 : 0, Y ? (*Y)[0] : Matrix());
  build(Co ? &C1 : nullptr, Y ? &Y1 : nullptr, {D[0]});
  for (std::vector<Matrix>* m : {J, K})
    if (m) m->push_back(Matrix((*m)[0]));
}

// response(): the reduced quadratures only for a step among the invariant densities
bool FockModel::reduced_step(const std::vector<Matrix>& D, const std::vector<Matrix>& dD) const {
  if (!(sym_ && group_ && reduced_quadratures && symmetric_response)) return false;
  Timer tm("symmetry");
  bool red = invariant(D);
  for (std::size_t s = 0; red && s < dD.size(); ++s)
    red = sym_->asymmetry(dD[s], opt_.threads) <= kDensityAsymmetry * la::maxabs(dD[s]);
  return red;
}

double FockModel::build(const std::vector<Matrix>& D, bool full, std::vector<Matrix>& F,
                        std::map<std::string, double>* parts, bool with_terms, const std::vector<Matrix>* Cocc, double mix) {
  const int ns = (int)D.size();
  const std::size_t n = H_.rows;
  const double w = uhf_ ? 1.0 : 2.0;  // restricted: the stored spin density stands for both spins
  bool inv = false;  // decides the quadratures here and the averaging below
  if (sym_) {
    Timer tm("symmetry");
    inv = invariant(D);
  }
  // the accumulated J/K and the incremental Vxc belong to one object: a switch between them forces a full pass
  const bool red = inv && group_ && reduced_quadratures;
  // skeletons are linear in what is left of D's asymmetry, and energies and averages inherit it (5e-9 Eh from 1e-11)
  std::vector<Matrix> Dinv;
  if (red) {
    Timer tm("symmetry");
    Dinv = D, symmetrise_matrices(Dinv);
  }
  const std::vector<Matrix>& Ds = red ? Dinv : D;
  if (red) adopt_group();  // before built_red_* is read: another group's objects force a full build
  const bool x_switched = ks_ && int(red) != built_red_x_;
  built_red_x_ = red && ks_;
  JKBuilder* const jk = this->jk(red);
  JKBuilder* const jk_sr = jk_short(red);
  const SkeletonJ skel(pair_orbit_j(jk, red));  // J of jk_sr is never asked for
  // a skeleton J and a whole one do not add up either
  const bool k_switched = jk != built_jk_ || jk_sr != built_sr_ || skel.on != built_skel_;
  built_jk_ = jk, built_sr_ = jk_sr, built_skel_ = skel.on, built_red_ = red;
  full = full || k_switched;
  // a damped density from the orbitals and the last J/K: those must come from the builders of this build (a skeleton and a whole
  // matrix do not mix), and the last K must be a K of all orbitals and at least of this build's precision
  const bool linear = mix > 0 && Cocc && !k_switched && (ax_ != 0 || jk_sr) && Dbuilt_.size() == D.size() && !last_occ && (!kacc_low_ || low_precision_k);
  const dft::XC::Blend blend_xc{Cocc, &Dlast_, mix, false};
  const dft::XC::Blend* const bxc = mix > 0 && Cocc ? &blend_xc : nullptr;
  if (mix > 0 && !linear) Cocc = nullptr;
  const bool occ = Cocc && (ax_ != 0 || jk_sr || !jk->incremental_coulomb()) && jk->prefers_orbitals() && (!jk_sr || jk_sr->prefers_orbitals());
  const bool xc_incremental = !full && !x_switched;  // the SCF's schedule of full rebuilds, whatever the J/K builder prefers
  // reuse_built: D is the density of the last build, whose J/K were a full double-precision build: keep them (and its
  // Vxc if that was a full evaluation)
  const bool mixed = std::exchange(mixed_, false);
  bool same = ((std::exchange(reuse_built, false) && jk_full_) || mixed) && Dbuilt_.size() == D.size() && !k_switched;
  for (int s = 0; same && s < ns; ++s) same = D[s].a == Dbuilt_[s].a;
  const bool low = !same && low_precision_k && ax_ != 0 && jk->set_low_precision(true);
  const LowOff low_off{low ? jk : nullptr};
  struct ScreenK {
    JKBuilder *a, *b;
    void set(bool on) const {
      if (a) a->set_screened_exchange(on);
      if (b) b->set_screened_exchange(on);
    }
    ~ScreenK() { set(false); }
  } const screen{same ? nullptr : jk, same ? nullptr : jk_sr};
  screen.set(true);
  const bool part = !same && occ_only_k && occ && !linear && ax_ != 0 && jk->set_occupied_only(true);
  struct OccOff {
    JKBuilder* jk;
    ~OccOff() { if (jk) jk->set_occupied_only(false); }
  } occ_off{part ? jk : nullptr};
  full = full || occ || last_occ || (kacc_low_ && !low);  // a double K after single-precision ones: not on top of them
  const bool diff = coarse_differences && !full && !same && !low && jk->set_differences(true);
  struct DiffOff {
    JKBuilder* jk;
    ~DiffOff() { if (jk) jk->set_differences(false); }
  } diff_off{diff ? jk : nullptr};
  std::vector<Matrix> dd = same ? std::vector<Matrix>() : full ? Ds : D, J, K, KS;
  if (occ && linear && !same)
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dd[s].a.size(); ++i) dd[s].a[i] = (dd[s].a[i] - mix * Dbuilt_[s].a[i]) / (1 - mix);  // Cocc Cocc^T
  else if (!full && !same)
    for (int s = 0; s < ns; ++s) la::axpy(dd[s], -1.0, Dbuilt_[s]);
  if (!same && red && (!full || (occ && linear))) symmetrise_matrices(dd);
  if (!same) {
    Timer tm("jk_build");
    build_spins(*jk, occ ? Cocc : nullptr, dd, &J, ax_ != 0 ? &K : nullptr);
    if (jk_sr) build_spins(*jk_sr, occ ? Cocc : nullptr, dd, nullptr, &KS);
  }
  last_low = same && mixed ? kacc_low_ : low;
  if (!same) last_occ = part;
  const bool blend = occ && linear;
  kacc_low_ = low || (kacc_low_ && (!full || same || blend));
  auto accumulate = [&](std::vector<Matrix>& acc, std::vector<Matrix>& part) {
    if (blend)
      for (std::size_t s = 0; s < part.size(); ++s)
        for (std::size_t i = 0; i < part[s].a.size(); ++i) acc[s].a[i] = mix * acc[s].a[i] + (1 - mix) * part[s].a[i];
    else if (full) acc = std::move(part);
    else for (std::size_t s = 0; s < part.size(); ++s) la::axpy(acc[s], 1.0, part[s]);
  };
  if (!same) {
    accumulate(Jacc_, J);
    accumulate(Kacc_, K);
    if (full) Dfine_.clear(), Kfine_.clear();
    accumulate(KSacc_, KS);
    Dbuilt_ = D;
    jk_full_ = full && !low && !part && (!blend || jk_full_);
  }
  double exc = exc_;
  if (ks_ && !(same && xc_full_ && !mixed && !x_switched)) {
    dft::XC* xc = active_xc(red);
    Timer tm("xc");
    // (with a symmetry both grids are never in use: SCF::Impl::run switches the schedule off, and active_xc(true) ignores it)
    const bool coarse = coarse_xc && !red;
    exc_ = xc->evaluate(Ds, Vxc_, xc_incremental, coarse && single_xc, bxc);
    Dlast_ = Ds;
    if (coarse) {
      std::vector<Matrix> Vc = Vxc_;
      const double ec = exc_;
      // the correction to first order in D, so that the energy fits its Fock matrix (a constant left 6e-6 Eh at a commutator of 1e-4)
      // (perturbed runs keep the constant: SCF::Impl::run, `plain`)
      const double first = solvent_only() ? w : 0;
      for (std::size_t s = 0; s < dvxc_.size(); ++s) la::axpy(Vxc_[s], 1.0, dvxc_[s]), exc_ += first * la::dot(dvxc_[s], D[s]);
      exc_ += dexc_;
      if (std::exchange(correct_xc, false)) {
        xc_shift = std::move(Vxc_);
        exc_shift = -exc_;
        exc_ = this->xc()->evaluate(D, Vxc_, xc_incremental, single_xc);
        dexc_ = exc_ - ec, exc_shift += exc_;
        dvxc_ = Vxc_;
        for (std::size_t s = 0; s < Vc.size(); ++s) {
          la::axpy(dvxc_[s], -1.0, Vc[s]);
          dexc_ -= first * la::dot(dvxc_[s], D[s]);
          for (std::size_t k = 0; k < Vc[s].a.size(); ++k) xc_shift[s].a[k] = Vxc_[s].a[k] - xc_shift[s].a[k];
        }
        if (project) project(xc_shift);  // it goes to the stored Fock matrices, which are projected
      }
    }
    exc = exc_;
    xc_full_ = !xc_incremental;
  }
  Matrix Jt = Jacc_[0];
  if (uhf_) la::axpy(Jt, 1.0, Jacc_[1]); else la::axpy(Jt, 1.0, Jacc_[0]);
  F.assign(ns, Matrix());
  for (int s = 0; s < ns; ++s) {
    F[s] = H_;
    la::axpy(F[s], 1.0, Jt);
    if (ax_ != 0) la::axpy(F[s], -ax_, Kacc_[s]);
    if (jk_sr) la::axpy(F[s], -bx_, KSacc_[s]);
    if (ks_) la::axpy(F[s], 1.0, Vxc_[s]);
  }
  ++builds;

  Matrix Dt = D[0];
  la::axpy(Dt, 1.0, D[uhf_ ? 1 : 0]);
  double e1 = 0, ex = 0;
  for (int s = 0; s < ns; ++s) {
    e1 += w * la::dot(Ds[s], H_);
    // K = Kf[Df] + Kc[D - Df]: Tr D K takes the coarse grid's error of a small change times all of D (476 atoms HF: 6e-6 Eh).
    // Tr Df Kf[D - Df] = Tr (D - Df) Kf[Df] is known on the final grid; only the quadratic term is left to the coarse one
    if (ax_ != 0) ex -= 0.5 * w * ax_ * (Kfine_.empty() ? la::dot(Ds[s], Kacc_[s])
                                                        : la::dot(Ds[s], Kfine_[s]) + la::dot(Ds[s], Kacc_[s]) - la::dot(Dfine_[s], Kacc_[s]));
    if (jk_sr) ex -= 0.5 * w * bx_ * la::dot(Ds[s], KSacc_[s]);
  }
  double epert = 0, esolv = 0;
  bool solvent = false;
  if (with_terms) term_energies.clear();
  for (const auto& t : terms_) {
    if (!with_terms) break;
    Timer tm(t.solvent ? "solvent" : "perturbation_eval");
    Matrix Fp(n, n);
    t.p->exact_evaluation(exact_terms);
    const double e = t.p->evaluate(Dt, Fp);
    if (t.solvent) {
      solvent = true;
      esolv += t.strength * e;
    } else {
      term_energies.push_back(e);
      epert += t.strength * e;
    }
    for (int s = 0; s < ns; ++s) la::axpy(F[s], t.strength, Fp);
  }
  // the average completes the skeletons, so it comes first; a projector that does not commute with the group makes the next
  // densities asymmetric, which ends the symmetry (SCF::Impl::run)
  averaged = false;
  if (inv) {
    Timer tm("symmetry");
    symmetrise_matrices(F), averaged = true;
  }
  if (project) project(F);
  double ec = red ? 0 : 0.5 * la::dot(Dt, Jt);  // without symmetry as before, bit for bit
  for (int s = 0; red && s < 2; ++s) ec += 0.5 * la::dot(Ds[uhf_ ? s : 0], Jt);
  double E = enuc_ + e1 + ec + ex + exc + epert;
  if (solvent) E += esolv;
  if (parts) {
    *parts = {{"nuclear", enuc_}, {"one_electron", e1}, {"coulomb", ec}, {"exchange", ex}, {"xc", exc}, {"perturbation", epert}};
    if (solvent) (*parts)["solvent"] = esolv;
  }
  return E;
}

double FockModel::final_exchange(const std::vector<Matrix>& D, std::vector<Matrix>& F, std::vector<Matrix>& shift) {
  // a skeleton needs the averaged density, as in build()
  std::vector<Matrix> Ds = D, K;
  if (built_red_) symmetrise_matrices(Ds);
  {
    Timer tm("jk_build");
    built_jk_->build(Ds, nullptr, &K);
  }
  double dE = 0;
  shift = std::move(Kacc_);
  for (std::size_t s = 0; s < K.size(); ++s) {
    la::axpy(shift[s], -1.0, K[s]);
    for (double& v : shift[s].a) v *= ax_;
    dE += 0.5 * (uhf_ ? 1.0 : 2.0) * la::dot(Ds[s], shift[s]);
  }
  // as build() does with the whole F: Kacc_ stays a skeleton if it was one
  if (averaged) symmetrise_matrices(shift);
  if (project) project(shift);
  for (std::size_t s = 0; s < K.size(); ++s) la::axpy(F[s], 1.0, shift[s]);
  Kacc_ = std::move(K);
  Dfine_ = std::move(Ds), Kfine_ = Kacc_;
  kacc_low_ = last_low = jk_full_ = false;
  return dE;
}

namespace {
// Slater's rules: n*^2 / Zeff (bohr) of the outermost s/p shell and, in the d block, of the d shell below it
std::vector<double> valence_radii(int Z) {
  const int order[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {4, 0}, {3, 2}, {4, 1}, {5, 0}, {4, 2},
                          {5, 1}, {6, 0}, {4, 3}, {5, 2}, {6, 1}, {7, 0}, {5, 3}, {6, 2}, {7, 1}};
  int occ[8][4] = {}, left = std::max(Z, 1), nv = 1;
  for (const auto& o : order) {
    const int k = std::min(left, 4 * o[1] + 2);
    occ[o[0]][o[1]] = k, left -= k;
    if (k && o[1] < 2) nv = std::max(nv, o[0]);
  }
  const double nstar[] = {0, 1, 2, 3, 3.7, 4, 4.2, 4.3};
  auto shell = [&](int n) { return occ[n][0] + occ[n][1] + occ[n][2] + occ[n][3]; };
  double s = (nv == 1 ? 0.30 : 0.35) * (occ[nv][0] + occ[nv][1] - 1) + 0.85 * shell(nv - 1);
  for (int n = 1; n < nv - 1; ++n) s += shell(n);
  std::vector<double> r{nstar[nv] * nstar[nv] / (Z - s)};
  if (nv >= 4 && occ[nv - 1][2] && !occ[nv][1]) {
    double sd = 0.35 * (occ[nv - 1][2] - 1) + occ[nv - 1][0] + occ[nv - 1][1];
    for (int n = 1; n < nv - 1; ++n) sd += shell(n);
    r.push_back(nstar[nv - 1] * nstar[nv - 1] / (Z - sd));
  }
  return r;
}

// the Coulomb builder of model_response: plain RI in memory, single precision
constexpr double kModelThreshold = 1e-8;  // of its integrals
Options model_options(Options o) {
  o.jk = JKMethod::RI, o.ri_single_precision = true, o.spill = Spill::Never, o.verbosity = 0;
  o.integral_threshold = std::max(o.integral_threshold, kModelThreshold);
  return o;
}
}  // namespace

// J and K of model_response with zero differential overlap between the Loewdin-orthogonalised functions S^1/2 C, as in simplified
// TD-DFT (doi:10.1063/1.4811331): (mn|ls) = d_mn d_ls g(shell of m, shell of l), g the repulsion of two s Gaussians with the
// <r^2> of the shells. Costs O(nbf^2 nocc) and needs neither integrals nor a tensor
struct FockModel::Zdo {
  Matrix R, J, K;                // S^1/2; g for J and, scaled by the exact exchange, for K, per pair of shells
  std::vector<std::size_t> sh;   // shell of each function
  std::vector<Matrix> C, c;      // per spin the orbitals and R C
  int threads;

  // X: the canonical orthogonaliser V w^-1/2, so S^1/2 = X w^3/2 X^T with w = 1 / |X_k|^2
  Zdo(const bite::Basis& basis, const Matrix& X, double ax, double bx, double omega, int nt)
      : J(basis.nshell(), basis.nshell()), K(J), sh(basis.nbf()), threads(nt > 0 ? nt : omp_get_max_threads()) {
    std::vector<double> w(X.cols), a(basis.nshell());
    for (std::size_t i = 0; i < X.a.size(); ++i) w[i % X.cols] += X.a[i] * X.a[i];
    Matrix Xw = X;
    for (std::size_t i = 0; i < X.a.size(); ++i) Xw.a[i] *= std::pow(w[i % X.cols], -1.5);
    R = la::gemm(Xw, false, X, true);
    for (std::size_t s = 0; s < a.size(); ++s) {
      const auto v = basis.shell(s);
      std::fill_n(sh.begin() + v.offset, v.nfunc, s);
      double norm = 0, r2 = 0;
      for (int p = 0; p < v.nprim; ++p)
        for (int q = 0; q < v.nprim; ++q) {
          const double e = v.exps[p] + v.exps[q], t = v.coefs[p] * v.coefs[q] * std::pow(e, -(v.l + 1.5));
          norm += t, r2 += t * (v.l + 1.5) / e;
        }
      a[s] = 1.5 * norm / r2;
    }
    const auto g = [](double q, double r) { return r < 1e-6 ? 2 * q / std::sqrt(std::numbers::pi) : std::erf(q * r) / r; };
    for (std::size_t s = 0; s < a.size(); ++s)
      for (std::size_t t = 0; t < a.size(); ++t) {
        const double *A = basis.shell(s).center, *B = basis.shell(t).center;
        const double r = std::hypot(A[0] - B[0], A[1] - B[1], A[2] - B[2]), q = std::sqrt(a[s] * a[t] / (a[s] + a[t]));
        J(s, t) = g(q, r);
        K(s, t) = (ax + bx) * J(s, t) - (bx != 0 ? bx * g(q * omega / std::hypot(q, omega), r) : 0);
      }
  }

  /// R[s] += (J[dD] - K[dD_s]) Co[s] for the first ns spins, dD_s = Co Y^T + Y Co^T; spins: how many each one stands for.
  /// J: only if with_j
  void add(bool with_j, double spins, const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, std::size_t ns, std::vector<Matrix>& out) {
    const std::size_t n = sh.size();
    C.resize(Co.size()), c.resize(Co.size());
    std::vector<Matrix> y;
    std::vector<double> q(J.rows), v(J.rows);
    for (std::size_t s = 0; s < Co.size(); ++s) {
      // rows: a spin without electrons (H, H2+) has as many numbers in Co as the empty C of the start, none
      if (C[s].rows != Co[s].rows || C[s].a != Co[s].a) C[s] = Co[s], c[s] = la::gemm(R, false, Co[s], false);
      y.push_back(la::gemm(R, false, Y[s], false));
      for (std::size_t m = 0; with_j && m < n; ++m) q[sh[m]] += 2 * spins * cblas_ddot((int)y[s].cols, &y[s].a[m * y[s].cols], 1, &c[s].a[m * y[s].cols], 1);
    }
    for (std::size_t s = 0; with_j && s < v.size(); ++s) v[s] = cblas_ddot((int)v.size(), &J.a[s * v.size()], 1, q.data(), 1);
    for (std::size_t s = 0; s < ns; ++s) {
      const Matrix P = la::gemm(y[s], false, c[s], true);
      Matrix F = P;
      la::add_transposed(F, 1.0, P);
#pragma omp parallel for schedule(static) num_threads(threads)
      for (std::ptrdiff_t m = 0; m < (std::ptrdiff_t)n; ++m) {
        for (std::size_t l = 0; l < n; ++l) F(m, l) *= -K(sh[m], sh[l]);
        F(m, m) += v[sh[m]];
      }
      la::axpy(out[s], 1.0, la::gemm(R, false, la::gemm(F, false, c[s], false), false));
    }
  }
};
FockModel::~FockModel() = default;

bool FockModel::solvent_only() const {
  return std::all_of(terms_.begin(), terms_.end(), [](const Term& t) { return t.solvent; });
}

// The model: J of a minimal auxiliary basis, exponents 0.2 / r^2 as in the "ris" papers (0.4 and d functions changed the iteration
// counts of 14 open-shell cases by less than 5 %), if it fits `bytes`, else of Zdo (about one iteration more); K of Zdo
void FockModel::make_model(double bytes) {
  std::vector<bite::Shell> js;
  for (std::size_t a = 0; a < mol_.atoms.size(); ++a)
    for (double r : valence_radii(mol_.atoms[a].Z))
      for (int l = 0; l <= (mol_.atoms[a].Z > 2 ? 1 : 0); ++l) js.push_back({l, mol_.atoms[a].position, {0.2 / (r * r)}, {1.0}, 1, (int)a});
  maux_ = std::make_unique<bite::Basis>(std::move(js), bite::Angular::Spherical);
  const double j = (double)RIBuilder::in_core_bytes(*basis_, *maux_, model_options(opt_), 0.0), n = (double)basis_->nbf();
  model_j_ = j <= bytes;
  plan_.model = (model_j_ ? j : 0) + 8 * n * n;
}

void FockModel::model_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                               std::vector<Matrix>& dFCo) {
  if (!mj_ && !zdo_) {
    Timer tm("jk_setup");
    if (model_j_) mj_ = make_jk(*basis_, maux_.get(), with_jk_share(model_options(opt_), plan_.model));
    if (!model_j_ || ax_ != 0 || bx_ != 0) {
      Matrix X(0, 0);
      if (!orthogonaliser) X = Matrix(basis_->nbf(), basis_->nbf()), X.a = bite::overlap(*basis_), X = la::orthogonalizer(X, opt_.linear_dependence);
      zdo_ = std::make_unique<Zdo>(*basis_, orthogonaliser ? *orthogonaliser : X, ks_ ? fun_.alpha : 1.0, ks_ ? fun_.beta : 0.0, std::abs(omega_), opt_.threads);
    }
  }
  Timer tm("model_response");
  const std::size_t ns = dD.size();
  const std::size_t own = ns == 2 && Co[0].a == Co[1].a && Y[0].a == Y[1].a ? 1 : ns;  // equal spins stay equal (build_spins)
  dFCo.clear();
  if (mj_) {
    Matrix dDt = dD[0];
    la::axpy(dDt, 1.0, dD[uhf_ ? 1 : 0]);
    std::vector<Matrix> J;
    mj_->build({std::move(dDt)}, &J, nullptr);
    for (std::size_t s = 0; s < own; ++s) dFCo.push_back(la::gemm(J[0], false, Co[s], false));
  } else
    for (std::size_t s = 0; s < own; ++s) dFCo.emplace_back(Co[s].rows, Co[s].cols);
  if (zdo_) zdo_->add(!mj_, uhf_ ? 1 : 2, Co, Y, own, dFCo);
  if (own < ns) dFCo.push_back(Matrix(dFCo[0]));
}

void FockModel::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD_in, std::vector<Matrix>& dF, bool exact,
                         double xc_secant, const std::vector<Matrix>* Co, const std::vector<Matrix>* Y, bool terms) {
  const int ns = (int)D.size();
  // dD is symmetric (C_o kappa C_v^T + transpose), so the symmetric-density K of the JK builders applies
  std::vector<Matrix> J, K, KS, dV;
  const bool df = haux_ && !exact, own = !exact && (haux_ || loose_);
  bool red = reduced_step(D, dD_in);
  // the rounding asymmetry of a symmetric step can grow above the limit (relative to a small dD): its average then, for
  // dF is averaged below and at an invariant D that is dF of the averaged dD. Without its factors, which are not averaged
  std::vector<Matrix> averaged_step;
  if (!red && sym_ && symmetric_response && group_ && reduced_quadratures && invariant(D)) {
    averaged_step = dD_in, symmetrise_matrices(averaged_step);
    Co = Y = nullptr, red = true;
  }
  const std::vector<Matrix>& dD = averaged_step.empty() ? dD_in : averaged_step;
  if (red) adopt_group();
  JKBuilder* const main_jk = own ? nullptr : jk(red);
  JKBuilder* const main_sr = own ? nullptr : jk_short(red);
  if (own && !hjk_) {
    Timer tm("jk_setup");
    Options o = opt_;
    if (df) o = with_jk_share(opt_, plan_.reserved);  // within what the Fock builders left of the J/K share
    else o.jk = JKMethod::Direct, o.integral_threshold = opt_.hessian_threshold;
    hjk_ = make_full(haux_, o);
    if (short_range()) {
      if (df) o = with_jk_share(opt_, plan_.reserved - (double)hjk_->memory_bytes());
      hjk_sr_ = make_jk(*basis_, haux_, o, omega_);
    }
  }
  {
    Timer tm("jk_build");
    // Hessian products need a self-adjoint K (JKBuilder::set_response_mode); an exact step change keeps the Fock build's K
    JKBuilder* const b = own ? hjk_.get() : main_jk;
    JKBuilder* const bs = own ? hjk_sr_.get() : main_sr;
    const ResponseModeScope rm{exact ? nullptr : b, exact ? nullptr : bs};
    // single precision: RI-K. For COSX it means the coarse grid, which a step length (exact) may ask for and which the response
    // mode of the Hessian products ignores
    const LowOff low_off{(exact ? low_precision_k : low_precision_response) && b->set_low_precision(true) ? b : nullptr};
    const SkeletonJ skel(own ? nullptr : pair_orbit_j(b, red));  // dF is averaged below
    build_spins(*b, Y ? Co : nullptr, dD, &J, ax_ != 0 ? &K : nullptr, Co ? Y : nullptr);
    if (bs) build_spins(*bs, nullptr, dD, nullptr, &KS);
  }
  if (df) ++responses_df;
  if (ks_) {
    dft::XC* xc = coarse_response && !exact && !red ? coarse_grid() : active_xc(red);
    Timer tm("xc_response");
    xc->response(D, dD, dV, xc_secant, Co, Y, nullptr, exact);  // exact: the first step's length
  }
  Matrix Jt = J[0];
  la::axpy(Jt, 1.0, J[uhf_ ? 1 : 0]);
  dF.assign(ns, Jt);
  for (int s = 0; s < ns; ++s) {
    if (ax_ != 0) la::axpy(dF[s], -ax_, K[s]);
    if (short_range()) la::axpy(dF[s], -bx_, KS[s]);
    if (ks_) la::axpy(dF[s], 1.0, dV[s]);
  }
  ++responses;
  // term_response averages the whole dF when a term had a response
  if (!(terms && term_response(D, dD, dF)) && sym_ && symmetric_response) symmetrise_matrices(dF);
  if (project) project(dF);
}

void FockModel::symmetrise_matrices(std::vector<Matrix>& F) const {
  for (Matrix& f : F) f = sym_->average(f, opt_.threads);
}

void FockModel::invariant_step(Matrix& X) const {
  if (symmetric_steps()) X = sym_->average(X, opt_.threads);
}

bool FockModel::occupied_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, const std::vector<Matrix>& Co,
                                  const std::vector<Matrix>* Y, bool low, bool coarse, std::vector<Matrix>& G) {
  const std::size_t ns = D.size(), n = H_.rows;
  // project and the average over a group need whole matrices; the products here are those of the whole builders and grids
  if (hooked_ || project || symmetric_steps() || (ks_ && !xc()->analytic_kernel())) return false;
  std::vector<Matrix> dF(ns, Matrix(n, n)), J, dV;
  if (term_response(D, dD, dF, false)) return false;
  auto exchange = [&](JKBuilder* jk, double w) {
    if (!jk || w == 0) return true;
    std::vector<Matrix> V;
    const bool ok = jk->exchange_occupied(Co, dD, Y, low, V);
    for (std::size_t s = 0; ok && s < ns; ++s) la::axpy(G[s], -w, V[s]);
    return ok;
  };
  G.clear();
  for (const Matrix& c : Co) G.emplace_back(n, c.cols);
  {
    Timer tm("jk_build");
    JKBuilder* const jk = this->jk();
    if (!jk->prefers_orbitals() || !exchange(jk, ax_) || !exchange(jk_short(), bx_)) return false;
    jk->build(dD, &J, nullptr);
  }
  term_response(D, dD, dF);
  if (ks_) {
    dft::XC* xc = coarse && opt_.xc_coarse_level > 0 ? coarse_grid() : this->xc();
    Timer tm("xc_response");
    xc->response(D, dD, dV, 0, Y ? &Co : nullptr, Y);
  }
  Matrix Jt = J[0];
  la::axpy(Jt, 1.0, J[uhf_ ? 1 : 0]);
  for (std::size_t s = 0; s < ns; ++s) {
    la::axpy(dF[s], 1.0, Jt);
    if (ks_) la::axpy(dF[s], 1.0, dV[s]);
    la::axpy(G[s], 1.0, la::gemm(dF[s], false, Co[s], false));
  }
  ++responses;
  return true;
}

bool FockModel::term_response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dF,
                              bool with_solvent) const {
  if (terms_.empty()) return false;
  const std::size_t n = H_.rows;
  Matrix Dt = D[0], dDt = dD[0];
  la::axpy(Dt, 1.0, D[uhf_ ? 1 : 0]);
  la::axpy(dDt, 1.0, dD[uhf_ ? 1 : 0]);
  bool any = false;
  for (const auto& t : terms_) {
    if (t.solvent && !with_solvent) continue;
    Timer tm(t.solvent ? "solvent_response" : "perturbation_response");
    Matrix F1(n, n);
    // false: no response available, the term counts as linear in D (zero second derivative)
    if (t.strength != 0 && t.p->response(Dt, dDt, F1)) {
      any = true;
      for (std::size_t s = 0; s < D.size(); ++s) la::axpy(dF[s], t.strength, F1);
    }
  }
  if (any && sym_ && symmetric_response) symmetrise_matrices(dF);
  return any;
}

bool FockModel::solvent_response(const Matrix& Dt, const Matrix& dDt, Matrix& F1) const {
  const std::size_t n = H_.rows;
  bool any = false;
  for (const auto& t : terms_) {
    Matrix R(n, n);
    if (t.solvent && t.strength != 0 && t.p->response(Dt, dDt, R)) {
      any = true;
      la::axpy(F1, t.strength, R);
    }
  }
  return any;
}

bool FockModel::step_response(const std::vector<Matrix>& D, const std::vector<Matrix>& Dn, const std::vector<Matrix>& Co,
                              std::vector<Matrix>& dF, double xc_secant) {
  if (!built_jk_ || last_occ || !terms_.empty() || Dbuilt_.size() != D.size()) return false;
  JKBuilder *const jk = built_jk_, *const jk_sr = built_sr_;  // mix_step adds the J/K of this step to theirs
  const bool orb = jk->prefers_orbitals() && (!jk_sr || jk_sr->prefers_orbitals());
  const std::size_t ns = D.size();
  for (std::size_t s = 0; s < ns; ++s)
    if (D[s].a != Dbuilt_[s].a) return false;
  std::vector<Matrix> step = Dn, dV, to = Dn;
  for (std::size_t s = 0; s < ns; ++s) la::axpy(step[s], -1.0, D[s]);
  // the J/K of the last build may be skeletons: only a step among the invariant densities gives others to add to them
  const bool red = reduced_step(D, step);
  if (built_red_ && !red) return false;
  if (red) symmetrise_matrices(step), symmetrise_matrices(to);  // as build() does with its densities
  {
    Timer tm("jk_build");
    const SkeletonJ skel(built_skel_ ? pair_orbit_j(jk, true) : nullptr);
    // the precision of Kacc_, also when the caller has switched the builder to single: mix_step adds the two
    const bool low = ax_ != 0 && jk->set_low_precision(kacc_low_);
    build_spins(*jk, orb ? &Co : nullptr, orb ? to : step, &dJ_, ax_ != 0 ? &dK_ : nullptr);
    if (low) jk->set_low_precision(false);
    if (jk_sr) build_spins(*jk_sr, orb ? &Co : nullptr, orb ? to : step, nullptr, &dKS_);
  }
  for (std::size_t s = 0; orb && s < ns; ++s) {
    la::axpy(dJ_[s], -1.0, Jacc_[s]);
    if (ax_ != 0) la::axpy(dK_[s], -1.0, Kacc_[s]);
    if (jk_sr) la::axpy(dKS_[s], -1.0, KSacc_[s]);
  }
  if (ks_) {
    if (red) adopt_group();
    dft::XC* xc = active_xc(red);
    Timer tm("xc_response");
    xc->response(red ? Dlast_ : D, step, dV, xc_secant, nullptr, nullptr, &Co, true);  // Dlast_: D as the last build averaged it
  }
  Matrix Jt = dJ_[0];
  la::axpy(Jt, 1.0, dJ_[uhf_ ? 1 : 0]);
  dF.assign(ns, Jt);
  for (std::size_t s = 0; s < ns; ++s) {
    if (ax_ != 0) la::axpy(dF[s], -ax_, dK_[s]);
    if (jk_sr) la::axpy(dF[s], -bx_, dKS_[s]);
    if (ks_) la::axpy(dF[s], 1.0, dV[s]);
  }
  if (sym_ && symmetric_response) symmetrise_matrices(dF);
  ++responses;
  return true;
}

void FockModel::mix_step(double lambda, const std::vector<Matrix>& Dm) {
  for (std::size_t s = 0; s < Dm.size(); ++s) {
    la::axpy(Jacc_[s], lambda, dJ_[s]);
    if (ax_ != 0) la::axpy(Kacc_[s], lambda, dK_[s]);
    if (short_range()) la::axpy(KSacc_[s], lambda, dKS_[s]);
  }
  dJ_.clear(), dK_.clear(), dKS_.clear();
  Dbuilt_ = Dm;
  mixed_ = true;
}

void FockModel::release_response() {
  mixed_ = false;
  xc_coarse_.reset(), dvxc_.clear(), dexc_ = 0, correct_xc = false;
  mj_.reset(), zdo_.reset();
  for (JKBuilder* b : {jk_.get(), jk_sr_.get(), hjk_.get(), hjk_sr_.get(), cx_red_.get(), cx_sr_red_.get(), jk_red_.get(),
                       jk_sr_red_.get()})
    if (b) b->release_response();
}

void FockModel::save_terms() {
  for (const auto& t : terms_) t.p->save();
}
void FockModel::restore_terms() {
  for (const auto& t : terms_) t.p->restore();
}

}  // namespace dusk
