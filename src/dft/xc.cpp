#include "dft/xc.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cmath>
#include <map>
#include <optional>
#include <stdexcept>

#include <omp.h>
#include <xc.h>

#include "core/blas.hpp"
#undef XC  // libxc's name-mangling macro would hide our class

#include <bite/grid.hpp>

#include "core/omp_exceptions.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk::dft {
namespace {

// the definitions occ uses (occ/src/dft/dft_method.cpp), so that energies compare: lda/svwn is VWN3 like Gaussian's
// SVWN, b3lyp is libxc's (VWN_RPA), pbe0 = PBEh
const std::map<std::string, std::string> kAlias = {
    {"lda", "lda_x,lda_c_vwn_3"},          {"svwn", "lda_x,lda_c_vwn_3"},       {"svwn5", "lda_x,lda_c_vwn"},
    {"pbe", "gga_x_pbe,gga_c_pbe"},        {"blyp", "gga_x_b88,gga_c_lyp"},     {"b3lyp", "hyb_gga_xc_b3lyp"},
    {"b3lyp5", "hyb_gga_xc_b3lyp5"},       {"pbe0", "hyb_gga_xc_pbeh"},         {"pbeh", "hyb_gga_xc_pbeh"},
    {"tpss", "mgga_x_tpss,mgga_c_tpss"},   {"scan", "mgga_x_scan,mgga_c_scan"}, {"r2scan", "mgga_x_r2scan,mgga_c_r2scan"},
    {"wb97x", "hyb_gga_xc_wb97x"},
    // VV10 non-local correlation (b and C from libxc) and laplacian-dependent (deorbitalised) meta-GGAs
    {"vv10", "gga_xc_vv10"},               {"lc-vv10", "hyb_gga_xc_lc_vv10"},   {"wb97x-v", "hyb_gga_xc_wb97x_v"},
    {"wb97m-v", "hyb_mgga_xc_wb97m_v"},    {"b97m-v", "mgga_xc_b97m_v"},        {"scan-l", "mgga_x_scanl,mgga_c_scanl"},
    {"r2scan-l", "mgga_x_r2scanl,mgga_c_r2scanl"}};

// VV10: points of the non-local grid whose total density is below this take no part in the double integral (the
// threshold of pyscf's numint._vv10nlc)
constexpr double kNlRho = 1e-8;

// Per-block buffers of one accumulation chunk: the blocks' compact Vxc triangles are written in parallel, then added to
// the global matrix in block order. shortcut: 64 MB chosen, not tuned (a chunk ends in two barriers; sucrose: about
// 20 chunks per pass); measure if the scatter shows up for many threads.
constexpr double kChunkBytes = 64.0 * 1048576;

// Incremental evaluate: a function's part of a block's Vxc change is left out when its bound is at most kIncTheta; a
// full pass follows once the bound on the accumulated error of any Vxc element exceeds kIncCap (100 x below the
// commutator threshold of Convergence::tight). shortcut: both fixed (sucrose PBE: 1e-11 / 1e-8 leave out about 5 % more
// of the assembly work than 1e-12 / 1e-9); tie them to the SCF thresholds if a looser convergence should buy more speed.
constexpr double kIncTheta = 1e-12, kIncCap = 1e-9;

int family_of(int libxc_family) {
  switch (libxc_family) {
    case XC_FAMILY_LDA: case XC_FAMILY_HYB_LDA: return 0;
    case XC_FAMILY_GGA: case XC_FAMILY_HYB_GGA: return 1;
    case XC_FAMILY_MGGA: case XC_FAMILY_HYB_MGGA: return 2;
  }
  return -1;
}

// libxc skips (leaves at exactly zero) every point whose total density is below a functional's dens_threshold; a mixed
// functional applies each component's own. Below the smallest of them every output is zero.
double zero_below(const xc_func_type* p) {
  double t = p->dens_threshold;
  for (int i = 0; i < p->n_func_aux; ++i) t = std::min(t, zero_below(p->func_aux[i]));
  return t;
}

std::string strip_dashes(const std::string& name) {
  std::string n;
  for (char c : name)
    if (c != '-' && c != '_') n += c;
  return n;
}

// Double hybrids (libxc 6.2.2 and 7.1.2 have none): exact exchange ax, semi-local components with weights (and libxc
// external parameters), MP2 scalings. Every number checked against the printout of ORCA 6.1.1 and, where it has the
// functional, psi4's dh_functionals.py (docs/double-hybrids.md has the table and the differences).
struct DHComponent {
  const char* libxc;
  double weight;
  std::vector<double> ext;
};
struct DHDef {
  const char* key;  // lower case, without '-' and '_'
  double ax;
  std::vector<DHComponent> comps;
  double c_os, c_ss;
  std::array<double, 5> d4;
};
constexpr double kX2S = 0.1282782438530421943;  // libxc's X2S = 1/(2 (6 pi^2)^(1/3)), the unit of mPW91's _alpha
const double kQidh = 0.69336127435063470;       // PBE-QIDH: ax = lambda^(1/3) with lambda = 1/3
const std::vector<DHDef>& dh_table() {
  static const std::vector<DHDef> t = {
      // Grimme, J. Chem. Phys. 124, 034108 (2006)
      {"b2plyp", 0.53, {{"gga_x_b88", 0.47, {}}, {"gga_c_lyp", 0.73, {}}}, 0.27, 0.27, {}},
      // Karton, Tarnopolsky, Lamere, Schatz, Martin, J. Phys. Chem. A 112, 12868 (2008)
      {"b2gpplyp", 0.65, {{"gga_x_b88", 0.35, {}}, {"gga_c_lyp", 0.64, {}}}, 0.36, 0.36, {}},
      // Schwabe, Grimme, Phys. Chem. Chem. Phys. 8, 4398 (2006); mPW91 exchange of Adamo, Barone (libxc's defaults)
      {"mpw2plyp", 0.55, {{"gga_x_mpw91", 0.45, {}}, {"gga_c_lyp", 0.75, {}}}, 0.25, 0.25, {}},
      // Kozuch, Martin, J. Comput. Chem. 34, 2327 (2013): the set fitted without dispersion (ORCA's DSD-PBEP86, psi4's
      // DSD-PBEP86, GMTKN55). P86 here and in revDSD: on PZ81 local correlation (gga_c_p86) as in Gaussian, Q-Chem,
      // psi4 and the parametrisations; ORCA's P86 is on VWN5 (gga_c_p86vwn), 2e-3 Eh away on water
      {"dsdpbep86", 0.72, {{"gga_x_pbe", 0.28, {}}, {"gga_c_p86", 0.44, {}}}, 0.51, 0.36, {}},
      // Santra, Sylvetsky, Martin, J. Phys. Chem. A 123, 5129 (2019), the PZ81-P86 set as restated in arXiv:2211.03105,
      // Table 1 (= ORCA's revDSD-PBEP86-D4/2021); the D4 (s6, s8, a1, a2, s9) is part of the functional
      {"revdsdpbep86d4", 0.69, {{"gga_x_pbe", 0.31, {}}, {"gga_c_p86", 0.4224, {}}}, 0.5935, 0.0566, {0.5917, 0.0, 0.371, 4.201, 1.0}},
      // Goerigk, Grimme, J. Chem. Theory Comput. 7, 291 (2011): mPW91-form exchange and B95 with re-fitted parameters,
      // spin-opposite MP2 only
      {"pwpb95", 0.50, {{"gga_x_mpw91", 0.50, {0.00444, 0.32620 / (kX2S * kX2S), 3.7868}}, {"mgga_c_bc95", 0.731, {0.03241, 0.00250}}},
       0.269, 0.0, {}},
      // Bremond, Adamo, J. Chem. Phys. 135, 024106 (2011)
      {"pbe0dh", 0.5, {{"gga_x_pbe", 0.5, {}}, {"gga_c_pbe", 0.875, {}}}, 0.125, 0.125, {}},
      // Bremond, Sancho-Garcia, Perez-Jimenez, Adamo, J. Chem. Phys. 141, 031101 (2014): lambda = 1/3, ax = lambda^(1/3)
      // (ORCA rounds to 0.69 / 0.67 / 0.33)
      {"pbeqidh", kQidh, {{"gga_x_pbe", 1 - kQidh, {}}, {"gga_c_pbe", 2.0 / 3.0, {}}}, 1.0 / 3.0, 1.0 / 3.0, {}},
  };
  return t;
}

// The double hybrids not in dh_table are refused by name, ignoring '-' and '_' (and so libxc's prefix), so that a later
// libxc or an alias cannot let one through as its SCF part alone
bool is_double_hybrid(const std::string& name) {
  const std::string n = strip_dashes(name);
  for (const char* dh : {"b2plyp", "b2gpplyp", "dsd", "pwpb95", "xyg3", "xyg7", "xygjos", "ptpss", "dodpbe", "dodblyp", "pbe0dh",
                         "pbeqidh", "b2tplyp", "b2kplyp", "b2nclyp", "sosblyp", "scsblyp"})
    if (n.find(dh) != std::string::npos) return true;
  return false;
}

}  // namespace

Functional parse_functional(const std::string& method) {
  std::string m;
  for (char c : method)
    if (!std::isspace((unsigned char)c)) m += (char)std::tolower((unsigned char)c);
  if (auto it = kAlias.find(m); it != kAlias.end()) m = it->second;
  Functional f;
  std::vector<double> weights;
  std::vector<std::vector<double>> ext;
  for (const DHDef& d : dh_table())
    if (strip_dashes(m) == d.key) {
      m.clear();
      for (const DHComponent& c : d.comps) {
        m += (m.empty() ? "" : ",") + std::string(c.libxc);
        weights.push_back(c.weight), ext.push_back(c.ext);
      }
      f.alpha = d.ax, f.pt2_os = d.c_os, f.pt2_ss = d.c_ss, f.d4 = d.d4;
    }
  for (std::size_t pos = 0; pos <= m.size();) {
    const std::size_t end = std::min(m.find(',', pos), m.size());
    const std::string name = m.substr(pos, end - pos);
    pos = end + 1;
    if (is_double_hybrid(name)) throw std::invalid_argument(name + " is a double hybrid (needs an MP2 part): not supported");
    const int id = xc_functional_get_number(name.c_str());
    if (id <= 0) throw std::invalid_argument("unknown functional '" + name + "' in method '" + method + "'");
    xc_func_type p;
    if (xc_func_init(&p, id, XC_UNPOLARIZED) != 0) throw std::invalid_argument("libxc cannot initialise " + name);
    const int flags = p.info->flags, fam = family_of(p.info->family);
    double om, a, b, nl_b = 0, nl_C = 0;
    xc_hyb_cam_coef(&p, &om, &a, &b);
    if (flags & XC_FLAGS_VV10) xc_nlc_coef(&p, &nl_b, &nl_C);
    xc_func_end(&p);
    if (!(flags & XC_FLAGS_HAVE_EXC) || !(flags & XC_FLAGS_HAVE_VXC))
      throw std::invalid_argument(name + " has no energy or no potential in libxc: not supported");
    if (flags & XC_FLAGS_VV10) {
      if (f.vv10_b != 0) throw std::invalid_argument("two VV10 components in method '" + method + "': not supported");
      if (!(nl_b > 0) || !(nl_C > 0)) throw std::invalid_argument(name + ": libxc gives no VV10 parameters");
      f.vv10_b = nl_b, f.vv10_C = nl_C;
    }
    if (fam == 2 && (flags & XC_FLAGS_NEEDS_LAPLACIAN)) f.laplacian = true;
    if (flags & (XC_FLAGS_HYB_CAMY | XC_FLAGS_HYB_LCY)) throw std::invalid_argument(name + ": Yukawa range separation not supported");
    if (fam < 0) throw std::invalid_argument(name + ": functional family not supported");
    if (b != 0 && f.beta != 0 && om != f.omega) throw std::invalid_argument("two different range-separation parameters");
    if (b != 0) f.omega = om;
    f.weights.push_back(weights.empty() ? 1.0 : weights[f.ids.size()]);
    f.ext.push_back(ext.empty() ? std::vector<double>{} : ext[f.ids.size()]);
    f.ids.push_back(id);
    f.family = std::max(f.family, fam);
    f.alpha += a;
    f.beta += b;
  }
  return f;
}

bool is_double_hybrid_method(const std::string& method) {
  std::string m;
  for (char c : method)
    if (!std::isspace((unsigned char)c)) m += (char)std::tolower((unsigned char)c);
  return m != "hf" && parse_functional(m).double_hybrid();
}

static Grid timed_grid(const Molecule& mol, int level, int threads, int radial_points) {
  Timer tm("grid_build");
  return make_grid(mol, level, threads, radial_points);
}

struct XC::Impl {
  const bite::Basis& basis;
  Functional f;
  Grid grid;
  int threads, deriv, ncomp;
  bool lapl = false;                                  // AO laplacians are kept as a fifth component
  std::vector<std::vector<std::size_t>> shells, bfs;  // per block: shells that reach it, their basis functions (ascending)
  // VV10: its own (coarser) grid with the same kind of lists; AO values and gradients are recomputed in every pass
  Grid nl_grid;
  std::vector<std::vector<std::size_t>> nl_shells, nl_bfs;
  std::vector<std::size_t> nl_chunk_end;
  double e_nl = 0;
  std::vector<xc_func_type> fun[2];                   // unpolarised, polarised
  double rho_zero[2] = {0, 0};                        // per polarisation: libxc returns zeros below this total density
  double nelec = 0;
  // AO values (and gradients) per block, density-independent: kept across calls when they fit the budget
  bool cache = false;
  std::size_t cache_bytes = 0;
  std::vector<std::vector<double>> ao;
  std::vector<std::size_t> chunk_end;  // accumulation chunks: blocks [chunk_end[i-1], chunk_end[i])
  // shortcut: the block triangles of one chunk (at most about kChunkBytes) stay allocated for the life of the XC object
  // and are not counted against memory_mb; free them after the SCF if a caller keeps the object for long
  std::vector<std::vector<double>> blockbuf;
  std::vector<Matrix> kern_D;               // reference density of the kept response kernel
  std::vector<std::vector<double>> kern;    // per block, see response()
  // incremental evaluate: Vref = the semi-local Vxc of the last evaluate; per block, vref = the potential quantities at
  // its points that Vref holds, drop = this pass's bound of the left-out contributions per function (drop_kind 1: lost
  // for good, 2: the block was skipped and keeps its old vref, so its error is redone next pass), sub_bf = the functions
  // kept, bprof = per function max_p and sum_p of b_m(p)^2 (see evaluate); err_acc = per function, the lost bounds
  // since the last full pass
  std::vector<Matrix> Vref;
  std::vector<std::vector<double>> vref, drop, bprof;
  std::vector<std::vector<std::size_t>> sub_bf;
  std::vector<char> drop_kind;
  std::vector<double> err_acc;
  double bound = 0;
  bool incremental = false;  // the state above is kept (and counted against cache_mb) only when this is set

  // Fills the per-block lists of one grid and its accumulation chunks; returns the bytes of its AO values (nc components)
  double block_lists(const Grid& g, const std::vector<double>& R, int nc, std::vector<std::vector<std::size_t>>& sh,
                     std::vector<std::vector<std::size_t>>& bf, std::vector<std::size_t>& chunks) const {
    const std::size_t nblk = g.nblocks();
    sh.resize(nblk);
    bf.resize(nblk);
    double bytes = 0, chunk = 0;
    for (std::size_t k = 0; k < nblk; ++k) {
      for (std::size_t i = 0; i < basis.nshell(); ++i) {
        const auto s = basis.shell(i);
        const double* c = &g.block_centre[3 * k];
        if (R[i] > 0 && std::hypot(s.center[0] - c[0], s.center[1] - c[1], s.center[2] - c[2]) <= R[i] + g.block_radius[k]) {
          sh[k].push_back(i);
          for (int j = 0; j < s.nfunc; ++j) bf[k].push_back(s.offset + j);
        }
      }
      // the compact triangles are scattered as upper triangles: local order must be global order
      if (!std::is_sorted(bf[k].begin(), bf[k].end())) throw std::logic_error("XC: basis functions out of order");
      const double nb = (double)bf[k].size();
      bytes += 8.0 * nc * nb * double(g.block[k + 1] - g.block[k]);
      chunk += 8.0 * 2 * nb * nb;  // two spins at most
      if (chunk > kChunkBytes) chunks.push_back(k), chunk = 8.0 * 2 * nb * nb;
    }
    chunks.push_back(nblk);
    return bytes;
  }

  Impl(const Molecule& mol, const bite::Basis& b, const std::string& method, int level, int nt, double cache_mb,
       int radial_points, int nl_level, bool inc)
      : basis(b), f(parse_functional(method)), grid(timed_grid(mol, level, nt, radial_points)), threads(nt),
        incremental(inc) {
    if (nl_level < 0 || nl_level > 5) throw std::invalid_argument("nl_grid_level must be 0 (automatic) or 1..5");
    // the laplacian needs the AO second derivatives; their six components are reduced to the laplacian at once
    deriv = f.family > 0 ? 1 : 0, lapl = f.laplacian, ncomp = lapl ? 5 : bite::ao_ncomp(deriv);
    for (int pol = 0; pol < 2; ++pol) {
      fun[pol].resize(f.ids.size());
      rho_zero[pol] = 1e300;
      for (std::size_t i = 0; i < f.ids.size(); ++i) {
        xc_func_init(&fun[pol][i], f.ids[i], pol ? XC_POLARIZED : XC_UNPOLARIZED);
        if (!f.ext[i].empty()) {
          if ((int)f.ext[i].size() != xc_func_info_get_n_ext_params(fun[pol][i].info))
            throw std::logic_error("XC: wrong number of libxc external parameters");
          xc_func_set_ext_params(&fun[pol][i], f.ext[i].data());
        }
        rho_zero[pol] = std::min(rho_zero[pol], zero_below(&fun[pol][i]));
      }
    }
    // tighter than the value threshold because gradients enter GGA and meta-GGA terms; with the laplacian the bound
    // covers the second derivatives themselves
    const std::vector<double> R = bite::ao_shell_radii(basis, 1e-12, lapl ? 2 : 0);
    const double bytes = block_lists(grid, R, ncomp, shells, bfs, chunk_end);
    cache_bytes = (std::size_t)bytes;
    // the incremental state comes out of the AO cache budget: per point the potential quantities of two spins, Vref and
    // the old Vref (two spins each), per block function bprof (2), drop (1) and sub_bf (1)
    double inc_bytes = 0;
    if (incremental) {
      double nbf_blocks = 0;
      for (const auto& bf : bfs) nbf_blocks += (double)bf.size();
      const double n = (double)basis.nbf();
      inc_bytes = 8.0 * (2.0 * (1 + 3 * deriv + (f.family == 2) + lapl) * grid.size() + 4 * n * n + 4 * nbf_blocks);
      vref.resize(grid.nblocks()), drop.resize(grid.nblocks()), bprof.resize(grid.nblocks()), sub_bf.resize(grid.nblocks());
    }
    drop_kind.assign(grid.nblocks(), 0);
    cache = bytes <= cache_mb * 1048576.0 - inc_bytes;
    if (cache) ao.resize(grid.nblocks());
    if (f.vv10_b != 0) {
      nl_grid = timed_grid(mol, nl_level > 0 ? nl_level : nl_grid_default(level), nt, 0);
      block_lists(nl_grid, R, 4, nl_shells, nl_bfs, nl_chunk_end);
    } else
      nl_grid.block.push_back(0);  // no blocks
  }
  ~Impl() {
    for (auto& v : fun)
      for (auto& p : v) xc_func_end(&p);
  }

  // AO values of block k: from the cache, or evaluated into buf (and kept when the cache is on)
  const double* ao_block(std::size_t k, std::vector<double>& buf) {
    const std::size_t p0 = grid.block[k], np = grid.block[k + 1] - p0, nb = bfs[k].size();
    if (cache && !ao[k].empty()) return ao[k].data();
    std::vector<double>& out = cache ? ao[k] : buf;  // each block is written by one thread per pass
    out.resize(ncomp * np * nb);
    if (!lapl) {
      bite::ao_values(basis, shells[k], np, &grid.xyz[3 * p0], deriv, out.data());
      return out.data();
    }
    // bite's order 2: value | x y z | xx xy xz yy yz zz. Kept: value | x y z | laplacian
    thread_local std::vector<double> d2;
    const std::size_t n = np * nb;
    d2.resize(10 * n);
    bite::ao_values(basis, shells[k], np, &grid.xyz[3 * p0], 2, d2.data());
    std::copy_n(d2.data(), 4 * n, out.data());
    const double *xx = &d2[4 * n], *yy = &d2[7 * n], *zz = &d2[9 * n];
    for (std::size_t i = 0; i < n; ++i) out[4 * n + i] = xx[i] + yy[i] + zz[i];
    return out.data();
  }

  double nl_evaluate(const XC& xc, const std::vector<Matrix>& D, std::vector<Matrix>& V);
};

XC::XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
       double cache_mb, int radial_points, int nl_grid_level, bool incremental)
    : impl_(std::make_unique<Impl>(mol, basis, method, grid_level, threads, cache_mb, radial_points, nl_grid_level,
                                   incremental)) {}
XC::~XC() = default;
const Functional& XC::functional() const { return impl_->f; }
const Grid& XC::grid() const { return impl_->grid; }
const Grid& XC::nl_grid() const { return impl_->nl_grid; }
double XC::nl_energy() const { return impl_->e_nl; }
double XC::electrons() const { return impl_->nelec; }
std::size_t XC::ao_cache_bytes() const { return impl_->cache ? impl_->cache_bytes : 0; }
double XC::incremental_bound() const { return impl_->bound; }

namespace {

// One grid block: AO values phi(c)[p * nb + j], c = 0 the value, 1..3 the gradient, 4 the laplacian (only with lapl)
struct Block {
  const double* ao;
  std::size_t np, nb;
  const std::vector<std::size_t>& bf;
  const double* w;
  int deriv;
  bool lapl = false;
  const double* phi(int c) const { return ao + c * np * nb; }
};

// rho[s][p], grad[s][c][p] and (with_tau) tau[s][p] of the matrices M[s] scaled by fac; returns max_p of the total rho.
// lap (needs with_tau and a block with laplacians): the laplacian of rho, lap[s][p]
double densities(const Block& B, const std::vector<Matrix>& M, double fac, bool with_tau, std::vector<double>& Dl,
                 std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad, std::vector<double>& tau,
                 std::vector<double>* lap = nullptr) {
  const std::size_t np = B.np, nb = B.nb, ns = M.size(), rows = with_tau ? 4 * np : np;
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  if (lap) lap->assign(ns * np, 0.0);
  Dl.resize(nb * nb), X.resize(rows * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t i = 0; i < nb; ++i) {
      const double* src = M[s].a.data() + B.bf[i] * M[s].cols;
      for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
    }
    // X_c = phi_c Dl for the value (and, for tau, the three gradient components) in one product
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb,
                Dl.data(), (int)nb, 0.0, X.data(), (int)nb);
    for (std::size_t p = 0; p < np; ++p) {
      const double *x = &X[p * nb], *f0 = B.phi(0) + p * nb;
      double r = 0, g[3] = {0, 0, 0};
      for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j];
      for (int c = 0; c < 3 * B.deriv; ++c) {
        const double* fc = B.phi(c + 1) + p * nb;
        for (std::size_t j = 0; j < nb; ++j) g[c] += x[j] * fc[j];
      }
      rho[s * np + p] = r;
      for (int c = 0; c < 3 * B.deriv; ++c) grad[(s * 3 + c) * np + p] = 2 * g[c];
    }
    for (int c = 1; with_tau && c < 4; ++c)
      for (std::size_t p = 0; p < np; ++p) {
        const double *x = &X[(c * np + p) * nb], *fc = B.phi(c) + p * nb;
        double t = 0;
        for (std::size_t j = 0; j < nb; ++j) t += x[j] * fc[j];
        tau[s * np + p] += 0.5 * t;
      }
    // lap rho = sum_ij D_ij (2 phi_i lap phi_j + 2 grad phi_i . grad phi_j) = 2 X_0 . lap phi + 4 tau
    for (std::size_t p = 0; lap && p < np; ++p) {
      const double *x = &X[p * nb], *fl = B.phi(4) + p * nb;
      double l = 0;
      for (std::size_t j = 0; j < nb; ++j) l += x[j] * fl[j];
      (*lap)[s * np + p] = 2 * l + 4 * tau[s * np + p];
    }
  }
  double m = 0;
  for (std::size_t p = 0; p < np; ++p) m = std::max(m, ns == 2 ? rho[p] + rho[np + p] : rho[p]);
  return m;
}

// Vb[s] (upper triangle, nb x nb) = phi0^T Z + Z^T phi0 (+ sum_c phi_c^T (w vt_s / 2) phi_c with tau),
// Z = w (vr_s/2 phi0 + g_s . grad phi); vr[p][s], g[s][c][p], vt[p][s] (null without tau). One dsyr2k over the
// stacked components: exactly symmetric, half the flops of the general product.
// vl[p][s] (null without the laplacian; needs vt): adds w vl_s (phi0^T lap phi + lap phi^T phi0 + 2 sum_c phi_c^T phi_c),
// the derivative of lap rho; its first part goes into Z, its second rides with the tau term.
void potential(const Block& B, std::size_t ns, const double* vr, const double* g, const double* vt, const double* vl,
               double* Vb, std::vector<double>& Z) {
  const std::size_t np = B.np, nb = B.nb, rows = vt ? 4 * np : np;
  Z.resize(rows * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t p = 0; p < np; ++p) {
      const double v = 0.5 * vr[p * ns + s], w = B.w[p];
      double gc[3] = {0, 0, 0};
      for (int c = 0; c < 3 * B.deriv; ++c) gc[c] = g[(s * 3 + c) * np + p];
      const double* f0 = B.phi(0) + p * nb;
      double* z = &Z[p * nb];
      if (B.deriv) {
        const double *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb, *fz = B.phi(3) + p * nb;
        for (std::size_t j = 0; j < nb; ++j) z[j] = w * (v * f0[j] + gc[0] * fx[j] + gc[1] * fy[j] + gc[2] * fz[j]);
      } else
        for (std::size_t j = 0; j < nb; ++j) z[j] = w * v * f0[j];
      if (vl) {
        const double l = w * vl[p * ns + s];
        const double* fl = B.phi(4) + p * nb;
        for (std::size_t j = 0; j < nb; ++j) z[j] += l * fl[j];
      }
    }
    for (int c = 1; vt && c < 4; ++c)
      for (std::size_t p = 0; p < np; ++p) {
        const double t = B.w[p] * (0.25 * vt[p * ns + s] + (vl ? vl[p * ns + s] : 0.0));  // syr2k doubles it
        const double* fc = B.phi(c) + p * nb;
        double* z = &Z[(c * np + p) * nb];
        for (std::size_t j = 0; j < nb; ++j) z[j] = t * fc[j];
      }
    cblas_dsyr2k(CblasRowMajor, CblasUpper, CblasTrans, (int)nb, (int)rows, 1.0, B.ao, (int)nb, Z.data(),
                 (int)nb, 0.0, Vb + s * nb * nb, (int)nb);
  }
}

// libxc input layout: rho[p][s], sigma[p][aa ab bb], tau[p][s]
void libxc_input(std::size_t np, std::size_t ns, const std::vector<double>& rho, const std::vector<double>& grad,
                 const std::vector<double>& tau, std::vector<double>& rin, std::vector<double>& sigma,
                 std::vector<double>& tin) {
  const bool pol = ns == 2;
  rin.resize(ns * np), tin.resize(ns * np);
  sigma.assign((pol ? 3 : 1) * np, 0.0);
  for (std::size_t p = 0; p < np; ++p) {
    for (std::size_t s = 0; s < ns; ++s) rin[p * ns + s] = rho[s * np + p], tin[p * ns + s] = tau[s * np + p];
    auto gdot = [&](int s, int t) {
      double v = 0;
      for (int c = 0; c < 3; ++c) v += grad[(s * 3 + c) * np + p] * grad[(t * 3 + c) * np + p];
      return v;
    };
    if (pol) sigma[3 * p] = gdot(0, 0), sigma[3 * p + 1] = gdot(0, 1), sigma[3 * p + 2] = gdot(1, 1);
    else sigma[p] = gdot(0, 0);
  }
}

using clk = std::chrono::steady_clock;
double secs(clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); }

// per-thread seconds in ao_values / density / libxc / Vxc assembly: one clock read per stage and block (blocks hold
// hundreds of points), summed after the region and reported as cpu entries
void report_cpu(const std::vector<std::array<double, 4>>& cpu) {
  if (TimerTable* tt = timing::current()) {
    double s[4] = {0, 0, 0, 0};
    for (const auto& c : cpu)
      for (int i = 0; i < 4; ++i) s[i] += c[i];
    tt->add_cpu("xc_cpu_ao_values", s[0]), tt->add_cpu("xc_cpu_density", s[1]), tt->add_cpu("xc_cpu_libxc", s[2]),
        tt->add_cpu("xc_cpu_vxc_assembly", s[3]);
  }
}

}  // namespace

// Runs body(tid, k, Vb) over the grid blocks; body writes the block's compact upper triangles Vb[s] (nb x nb each, nb =
// the size of the ascending function list it returns: bfs[k] or a subset) and returns null when the block contributes
// nothing. The triangles are added to V in block order: every element sees the same summation order whatever the
// thread count, and V is exactly symmetric. buf holds the triangles of one chunk; the caller keeps it across calls
// (freeing and re-faulting it on every call costs page faults; every body overwrites the upper triangle it returns, as
// it did when a buffer was reused between chunks).
template <class Body>
static std::vector<Matrix> over_blocks(std::vector<std::vector<double>>& buf, const std::vector<std::vector<std::size_t>>& bfs,
                                       const std::vector<std::size_t>& chunk_end, std::size_t n, int ns, int threads,
                                       Body body) {
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  std::optional<Timer> talloc(std::in_place, "xc_alloc");
  std::vector<Matrix> V(ns, Matrix(n, n));
  std::size_t maxc = 0;
  for (std::size_t i = 0, c0 = 0; i < chunk_end.size(); c0 = chunk_end[i++]) maxc = std::max(maxc, chunk_end[i] - c0);
  if (buf.size() < maxc) buf.resize(maxc);
  std::vector<const std::vector<std::size_t>*> used(maxc);
  talloc.reset();
  std::optional<Timer> tblocks(std::in_place, "xc_blocks");  // the parallel region, from outside
  OmpExceptions ex;  // bad_alloc of a block buffer, or a throwing body, ends the build with the exception, not the process
#pragma omp parallel num_threads(nt)
  {
    const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
    const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    std::size_t c0 = 0;
    for (const std::size_t c1 : chunk_end) {
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = (std::ptrdiff_t)c0; k < (std::ptrdiff_t)c1; ++k) {
        std::vector<double>& b = buf[k - c0];
        used[k - c0] = nullptr;
        ex.run([&] {
          omp_fault_point(2);
          b.resize(ns * bfs[k].size() * bfs[k].size());
          used[k - c0] = body(tid, (std::size_t)k, b.data());
        });
      }
      // scatter: this thread owns the global rows r with r % nth == tid
      for (std::size_t k = c0; k < c1; ++k) {
        if (!used[k - c0]) continue;
        const std::vector<std::size_t>& bf = *used[k - c0];
        const std::size_t nb = bf.size();
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0; i < nb; ++i) {
            if (bf[i] % nth != (std::size_t)tid) continue;
            double* row = &V[s](bf[i], 0);
            const double* src = &buf[k - c0][(s * nb + i) * nb];
            for (std::size_t j = i; j < nb; ++j) row[bf[j]] += src[j];
          }
      }
#pragma omp barrier
      c0 = c1;
    }
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  tblocks.reset();
  Timer treduce("xc_reduce");
  for (auto& M : V)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) M(i, j) = M(j, i);
  return V;
}

double XC::evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc, bool incremental) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::evaluate: one or two spin densities");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = I.deriv, nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  const std::size_t nblk = I.grid.nblocks();
  std::vector<double> Eb(nblk, 0.0), Nb(nblk, 0.0);  // per block, summed in block order: thread-count independent
  std::vector<std::array<double, 4>> cpu(nt, std::array<double, 4>{});
  const auto& funcs = I.fun[pol];
  const double cut = I.rho_zero[pol];
  const Grid& G = I.grid;
  const std::size_t n = I.basis.nbf(), nv = ns * (1 + 3 * deriv + (fam == 2) + I.lapl);  // potential quantities per point
  // incremental: only from a complete pass with the same spins, and a full pass once the bound has grown past kIncCap
  std::vector<Matrix> Vold = std::move(I.Vref);  // a pass that throws leaves no reference
  I.Vref.clear();
  const bool inc = I.incremental && incremental && Vold.size() == (std::size_t)ns && Vold[0].rows == n && I.bound <= kIncCap;

  Vxc = over_blocks(I.blockbuf, I.bfs, I.chunk_end, n, ns, I.threads, [&](int tid, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, lap, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau,
        vlapl, gv, z1, vr1, vs1, vl1, vt1, Z, sub;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    I.drop_kind[k] = 0;
    if (nb == 0) return nullptr;
    const auto c0 = clk::now();
    const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], deriv, I.lapl};
    if (I.incremental && I.bprof[k].empty()) {  // b_m(p) = max over the AO components: max_p b_m^2, sum_p b_m^2 (fixed, like the AO values)
      std::vector<double>& pr = I.bprof[k];
      pr.assign(2 * nb, 0.0);
      for (std::size_t p = 0; p < np; ++p)
        for (std::size_t j = 0; j < nb; ++j) {
          double b = 0;
          for (int c = 0; c < I.ncomp; ++c) b = std::max(b, std::abs(B.phi(c)[p * nb + j]));
          pr[j] = std::max(pr[j], b * b), pr[nb + j] += b * b;
        }
    }
    const auto c1 = clk::now();
    // restricted: the total density
    const double rmax = densities(B, D, pol ? 1.0 : 2.0, fam == 2, Dl, X, rho, grad, tau, I.lapl ? &lap : nullptr);
    for (std::size_t p = 0; p < np; ++p) Nb[k] += B.w[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
    // libxc would return zeros at every point: no energy, no potential (exact); incremental: the potential drops to zero
    const bool zero = rmax < cut;
    if (zero && !inc) {
      if (I.incremental) I.vref[k].assign(nv * np, 0.0);
      cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, clk::now());
      return nullptr;
    }
    if (!zero) libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
    const auto c2 = clk::now();
    zk.assign(np, 0.0), vrho.assign(ns * np, 0.0), vsigma.assign(nsig * np, 0.0), vtau.assign(ns * np, 0.0);
    lapl.assign(ns * np, 0.0), vl1.resize(ns * np), vlapl.assign(ns * np, 0.0);
    for (std::size_t p = 0; I.lapl && p < np; ++p)
      for (int s = 0; s < ns; ++s) lapl[p * ns + s] = lap[s * np + p];  // libxc's layout
    z1.resize(np), vr1.resize(ns * np), vs1.resize(nsig * np), vt1.resize(ns * np);
    for (std::size_t q = 0; q < funcs.size(); ++q) {
      if (zero) break;
      const auto& fn = funcs[q];
      const double wq = I.f.weights[q];
      const int ff = family_of(fn.info->family);
      if (ff == 0) xc_lda_exc_vxc(&fn, np, rin.data(), z1.data(), vr1.data());
      if (ff == 1) xc_gga_exc_vxc(&fn, np, rin.data(), sigma.data(), z1.data(), vr1.data(), vs1.data());
      if (ff == 2)
        xc_mgga_exc_vxc(&fn, np, rin.data(), sigma.data(), lapl.data(), tin.data(), z1.data(), vr1.data(), vs1.data(),
                        vl1.data(), vt1.data());
      for (std::size_t i = 0; i < np; ++i) zk[i] += wq * z1[i];
      for (std::size_t i = 0; i < ns * np; ++i) vrho[i] += wq * vr1[i];
      for (std::size_t i = 0; ff > 0 && i < nsig * np; ++i) vsigma[i] += wq * vs1[i];
      for (std::size_t i = 0; ff == 2 && i < ns * np; ++i) vtau[i] += wq * vt1[i];
      // libxc writes vlapl only for the functionals that use the laplacian
      if (ff == 2 && (fn.info->flags & XC_FLAGS_NEEDS_LAPLACIAN))
        for (std::size_t i = 0; i < ns * np; ++i) vlapl[i] += wq * vl1[i];
    }
    const auto c3 = clk::now();
    for (std::size_t p = 0; !zero && p < np; ++p) Eb[k] += B.w[p] * zk[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
    // g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other
    gv.assign(ns * 3 * np, 0.0);
    for (int s = 0; s < ns; ++s)
      for (std::size_t p = 0; p < np; ++p)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = pol ? 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] +
                                               vsigma[3 * p + 1] * grad[((1 - s) * 3 + c) * np + p]
                                         : 2 * vsigma[p] * grad[c * np + p];
    // the potential quantities potential() is linear in: vrho, g, vtau, vlapl (those the functional has)
    double* const vq[4] = {vrho.data(), gv.data(), vtau.data(), vlapl.data()};
    const std::size_t vlen[4] = {ns * np, deriv ? ns * 3 * np : 0, fam == 2 ? ns * np : 0, I.lapl ? ns * np : 0};
    const std::vector<std::size_t>* out = &I.bfs[k];
    std::optional<Block> Bsub;
    std::vector<double>* Rp = I.incremental ? &I.vref[k] : nullptr;
    if (!inc) {
      if (Rp) {
        Rp->resize(nv * np);
        for (std::size_t q = 0, at = 0; q < 4; at += vlen[q++]) std::copy_n(vq[q], vlen[q], Rp->data() + at);
      }
    } else {
      std::vector<double>& R = *Rp;
      // the change of the potential since vref, and a rigorous bound on what it adds to block k's Vxc. With
      // u_p = w_p (|dvrho| + 2 |dg|_1 + 1.5 |dvtau| + 8 |dvlapl|) (largest spin; the factors are those of potential())
      // and b_m(p) = the largest |AO value or derivative| of function m at p: |dV_mn| <= sum_p u_p b_m b_n <= q_m q_n,
      // q_m^2 = sum_p u_p b_m(p)^2 (Cauchy-Schwarz) <= min(sum_p u_p max_p b_m^2, max_p u_p sum_p b_m^2) (Hoelder;
      // the two b profiles are kept per block, so a pass does not read the AO values for the bound)
      for (std::size_t q = 0, at = 0; q < 4; at += vlen[q++])
        for (std::size_t i = 0; i < vlen[q]; ++i) vq[q][i] -= R[at + i];
      double usum = 0, umax = 0;
      for (std::size_t p = 0; p < np; ++p) {
        double u = 0;
        for (int s = 0; s < ns; ++s) {
          double t = std::abs(vrho[p * ns + s]);
          for (int c = 0; c < 3 * deriv; ++c) t += 2 * std::abs(gv[(s * 3 + c) * np + p]);
          if (fam == 2) t += 1.5 * std::abs(vtau[p * ns + s]);
          if (I.lapl) t += 8 * std::abs(vlapl[p * ns + s]);
          u = std::max(u, t);
        }
        usum += B.w[p] * u, umax = std::max(umax, B.w[p] * u);
      }
      const std::vector<double>& pr = I.bprof[k];
      std::vector<double>& qm = I.drop[k];
      qm.resize(nb);
      double Q = 0;
      for (std::size_t j = 0; j < nb; ++j) qm[j] = std::sqrt(std::min(usum * pr[j], umax * pr[nb + j])), Q = std::max(Q, qm[j]);
      std::vector<std::size_t>& kept = I.sub_bf[k];
      kept.clear();
      for (std::size_t j = 0; j < nb; ++j)
        if (qm[j] * Q > kIncTheta) kept.push_back(j);
      // a subset is gathered (one more pass over the block's AO values) only when it saves a fifth of the product
      if (5 * kept.size() * kept.size() > 4 * nb * nb) {
        kept.resize(nb);
        for (std::size_t j = 0; j < nb; ++j) kept[j] = j;
      }
      if (kept.size() < nb) {
        for (std::size_t j = 0; j < nb; ++j) qm[j] *= Q;  // the bound per function
        for (const std::size_t j : kept) qm[j] = 0;
        I.drop_kind[k] = kept.empty() ? 2 : 1;
      }
      if (kept.empty()) {  // vref stays: the next pass takes the change since then
        cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, clk::now());
        return nullptr;
      }
      // vref + dv: exactly what Vref holds after this pass
      for (std::size_t q = 0, at = 0; q < 4; at += vlen[q++])
        for (std::size_t i = 0; i < vlen[q]; ++i) R[at + i] += vq[q][i];
      if (kept.size() < nb) {
        const std::size_t nk = kept.size();
        sub.resize(I.ncomp * np * nk);
        for (int c = 0; c < I.ncomp; ++c)
          for (std::size_t p = 0; p < np; ++p) {
            const double* src = B.phi(c) + p * nb;
            double* dst = &sub[(c * np + p) * nk];
            for (std::size_t j = 0; j < nk; ++j) dst[j] = src[kept[j]];
          }
        for (std::size_t& j : kept) j = I.bfs[k][j];
        Bsub.emplace(Block{sub.data(), np, nk, kept, B.w, deriv, I.lapl});
        out = &kept;
      }
    }
    potential(Bsub ? *Bsub : B, ns, vrho.data(), gv.data(), fam == 2 ? vtau.data() : nullptr,
              I.lapl ? vlapl.data() : nullptr, Vb, Z);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, c4);
    return out;
  });
  report_cpu(cpu);
  if (inc) {
    // Vxc = Vref + the change; the left-out parts: an element (m, n) is off by at most e_m + e_n
    std::vector<double> cur(n, 0.0);
    for (std::size_t k = 0; k < nblk; ++k)
      for (std::size_t j = 0; I.drop_kind[k] && j < I.bfs[k].size(); ++j)
        (I.drop_kind[k] == 1 ? I.err_acc : cur)[I.bfs[k][j]] += I.drop[k][j];
    double m = 0;
    for (std::size_t j = 0; j < n; ++j) m = std::max(m, I.err_acc[j] + cur[j]);
    I.bound = 2 * m;
    for (int s = 0; s < ns; ++s) la::axpy(Vxc[s], 1.0, Vold[s]);
  } else {
    I.err_acc.assign(n, 0.0);
    I.bound = 0;
  }
  if (I.incremental) I.Vref = Vxc;
  double E = 0, N = 0;
  for (std::size_t k = 0; k < nblk; ++k) E += Eb[k], N += Nb[k];
  impl_->nelec = N;
  I.e_nl = 0;
  if (I.f.vv10_b != 0) {
    std::vector<Matrix> Vnl;
    I.e_nl = I.nl_evaluate(*this, D, Vnl);
    for (int s = 0; s < ns; ++s) la::axpy(Vxc[s], 1.0, Vnl[s]);
    E += I.e_nl;
  }
  return E;
}

std::vector<double> XC::gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::gradient: one or two spin densities");
  // neither term is differentiated below: the gradient would silently miss it
  if (I.f.vv10_b != 0) throw std::invalid_argument("XC::gradient: VV10 non-local correlation has no gradient");
  if (I.f.laplacian) throw std::invalid_argument("XC::gradient: functionals of the density laplacian have no gradient");
  const bool pol = ns == 2;
  // one derivative more than the energy: d/dR of chi (LDA), of grad chi (GGA, meta-GGA)
  const int fam = I.f.family, deriv = I.deriv, nc2 = bite::ao_ncomp(deriv + 1), nsig = pol ? 3 : 1;
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  const Grid& G = I.grid;
  const std::size_t na = mol.atoms.size(), nblk = G.nblocks(), nbf = I.basis.nbf();
  if (grid_response && G.atom.size() != G.size()) throw std::logic_error("XC::gradient: the grid has no atom indices");
  std::vector<int> bf_atom(nbf, -1);
  for (std::size_t i = 0; i < I.basis.nshell(); ++i) {
    const auto sh = I.basis.shell(i);
    if (sh.atom < 0 || sh.atom >= (int)na)
      throw std::invalid_argument("XC::gradient: basis shell " + std::to_string(i) + " carries no valid atom index");
    for (int j = 0; j < sh.nfunc; ++j) bf_atom[sh.offset + j] = sh.atom;
  }
  const auto& funcs = I.fun[pol];
  const double cut = I.rho_zero[pol], fac = pol ? 1.0 : 2.0;
  // per block and atom, summed in block order: independent of the thread count
  std::vector<double> gb(nblk * 3 * na, 0.0), eg(grid_response ? G.size() : 0, 0.0);
  static constexpr int hess[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};  // bite's order of the second derivatives
  OmpExceptions ex;
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<double> ao, Dl, X, rho, grad, tau, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau, gv, z1, vr1, vs1, vl1, vt1, fj;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t kk = 0; kk < (std::ptrdiff_t)nblk; ++kk)
      ex.run([&] {
        const std::size_t k = (std::size_t)kk, p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
        if (nb == 0) return;
        ao.resize(nc2 * np * nb);
        bite::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], deriv + 1, ao.data());
        const Block B{ao.data(), np, nb, I.bfs[k], &G.w[p0], deriv};
        if (densities(B, D, fac, fam == 2, Dl, X, rho, grad, tau) < cut) return;  // libxc returns zeros (exact)
        libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
        zk.assign(np, 0.0), vrho.assign(ns * np, 0.0), vsigma.assign(nsig * np, 0.0), vtau.assign(ns * np, 0.0);
        lapl.assign(ns * np, 0.0), vl1.resize(ns * np);
        z1.resize(np), vr1.resize(ns * np), vs1.resize(nsig * np), vt1.resize(ns * np);
        for (std::size_t q = 0; q < funcs.size(); ++q) {
          const auto& fn = funcs[q];
          const double wq = I.f.weights[q];
          const int ff = family_of(fn.info->family);
          if (ff == 0) xc_lda_exc_vxc(&fn, np, rin.data(), z1.data(), vr1.data());
          if (ff == 1) xc_gga_exc_vxc(&fn, np, rin.data(), sigma.data(), z1.data(), vr1.data(), vs1.data());
          if (ff == 2)
            xc_mgga_exc_vxc(&fn, np, rin.data(), sigma.data(), lapl.data(), tin.data(), z1.data(), vr1.data(), vs1.data(),
                            vl1.data(), vt1.data());
          for (std::size_t i = 0; i < np; ++i) zk[i] += wq * z1[i];
          for (std::size_t i = 0; i < ns * np; ++i) vrho[i] += wq * vr1[i];
          for (std::size_t i = 0; ff > 0 && i < nsig * np; ++i) vsigma[i] += wq * vs1[i];
          for (std::size_t i = 0; ff == 2 && i < ns * np; ++i) vtau[i] += wq * vt1[i];
        }
        for (std::size_t p = 0; grid_response && p < np; ++p) eg[p0 + p] = zk[p] * (pol ? rho[p] + rho[np + p] : rho[p]);
        // g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other, as in evaluate
        gv.assign(ns * 3 * np, 0.0);
        for (int s = 0; s < ns; ++s)
          for (std::size_t p = 0; p < np; ++p)
            for (int c = 0; c < 3 * deriv; ++c)
              gv[(s * 3 + c) * np + p] = pol ? 2 * vsigma[3 * p + 2 * s] * grad[(s * 3 + c) * np + p] +
                                                   vsigma[3 * p + 1] * grad[((1 - s) * 3 + c) * np + p]
                                             : 2 * vsigma[p] * grad[c * np + p];
        // dE/dA_x of function mu on A (the centre derivative of chi is minus its gradient), per spin with D_s (restricted:
        // the total density with the derivatives with respect to the total rho, sigma, tau):
        //   -2 sum_p w sum_nu D_mu,nu [ vrho d_x chi_mu chi_nu + g . grad(d_x chi_mu chi_nu) + vtau/2 grad d_x chi_mu . grad chi_nu ]
        // Y_c[p][mu] = sum_nu D_mu,nu d_c chi_nu(p) (c = 0: the value) is the row block c of X = phi D
        double* gk = &gb[k * 3 * na];
        const std::size_t rows = deriv ? 4 * np : np;
        fj.assign(3 * nb, 0.0), Dl.resize(nb * nb), X.resize(rows * nb);
        for (int s = 0; s < ns; ++s) {
          for (std::size_t i = 0; i < nb; ++i) {
            const double* src = D[s].a.data() + B.bf[i] * D[s].cols;
            for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
          }
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb, Dl.data(),
                      (int)nb, 0.0, X.data(), (int)nb);
          for (std::size_t p = 0; p < np; ++p) {
            const double w2 = -2 * B.w[p], vr = vrho[p * ns + s], vt = fam == 2 ? 0.5 * vtau[p * ns + s] : 0.0;
            const double g[3] = {gv[(s * 3 + 0) * np + p], gv[(s * 3 + 1) * np + p], gv[(s * 3 + 2) * np + p]};
            const double* y0 = &X[p * nb];
            double tot[3] = {0, 0, 0};
            for (int x = 0; x < 3; ++x) {
              const double* dx = B.phi(1 + x) + p * nb;
              double t = 0;
              if (!deriv) {
                for (std::size_t j = 0; j < nb; ++j) {
                  const double v = w2 * vr * dx[j] * y0[j];
                  fj[3 * j + x] += v, t += v;
                }
              } else {
                const double *y1 = &X[(np + p) * nb], *y2 = &X[(2 * np + p) * nb], *y3 = &X[(3 * np + p) * nb];
                const double *h1 = B.phi(hess[0][x]) + p * nb, *h2 = B.phi(hess[1][x]) + p * nb, *h3 = B.phi(hess[2][x]) + p * nb;
                for (std::size_t j = 0; j < nb; ++j) {
                  const double gh = g[0] * h1[j] + g[1] * h2[j] + g[2] * h3[j], gy = g[0] * y1[j] + g[1] * y2[j] + g[2] * y3[j];
                  const double v = w2 * (dx[j] * (vr * y0[j] + gy) + gh * y0[j] + vt * (h1[j] * y1[j] + h2[j] * y2[j] + h3[j] * y3[j]));
                  fj[3 * j + x] += v, t += v;
                }
              }
              tot[x] = t;
            }
            // the point moves with its atom: grad_r of the integrand is minus the sum of its centre derivatives
            if (grid_response)
              for (int x = 0; x < 3; ++x) gk[3 * G.atom[p0 + p] + x] -= tot[x];
          }
        }
        for (std::size_t j = 0; j < nb; ++j)
          for (int x = 0; x < 3; ++x) gk[3 * bf_atom[B.bf[j]] + x] += fj[3 * j + x];
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  std::vector<double> out(3 * na, 0.0);
  for (std::size_t k = 0; k < nblk; ++k)
    for (std::size_t i = 0; i < 3 * na; ++i) out[i] += gb[k * 3 * na + i];
  if (grid_response) becke_weight_gradient(mol, G, eg, I.threads, out.data());
  return out;
}

void XC::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dV, double secant) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if ((ns != 1 && ns != 2) || dD.size() != D.size()) throw std::invalid_argument("XC::response: one or two spin densities");
  if (!(secant >= 0)) throw std::invalid_argument("XC::response: secant must be >= 0");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = I.deriv, nsig = pol ? 3 : 1;
  const auto& funcs = I.fun[pol];
  bool analytic = fam < 2;
  for (const auto& fn : funcs) analytic = analytic && (fn.info->flags & XC_FLAGS_HAVE_FXC);
  if (!analytic) {
    // Meta-GGA: the tau kernel would need six more libxc second-derivative arrays and their cross terms with the
    // tau of dD, and libxc's SCAN-family second derivatives are noisy at small densities. Vxc along dD by a central
    // difference is O(h^2) exact for any functional at two XC evaluations; the trust region absorbs what remains.
    double m = 0;
    for (const Matrix& d : dD) m = std::max(m, la::maxabs(d));
    if (m == 0) {
      dV.assign(ns, Matrix(D[0].rows, D[0].cols));
      return;
    }
    const double h = secant > 0 ? secant : 1e-4 / m, nelec = impl_->nelec, e_nl = impl_->e_nl;
    std::vector<Matrix> Dp = D, Dm = D, Vp, Vm;
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < D[s].a.size(); ++i) Dp[s].a[i] += h * dD[s].a[i], Dm[s].a[i] -= h * dD[s].a[i];
    evaluate(Dp, Vp);
    evaluate(Dm, Vm);
    impl_->nelec = nelec, impl_->e_nl = e_nl;
    dV = std::move(Vp);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dV[s].a.size(); ++i) dV[s].a[i] = (dV[s].a[i] - Vm[s].a[i]) / (2 * h);
    return;
  }
  const std::size_t n2 = pol ? 3 : 1, nrs = pol ? 6 : 1, nss = pol ? 6 : 1;
  const Grid& G = I.grid;
  const double cut = I.rho_zero[pol];
  std::vector<std::array<double, 4>> cpu(I.threads > 0 ? I.threads : omp_get_max_threads(), std::array<double, 4>{});
  // the trust-region micro-iterations all ask at one reference density: its part of the kernel is kept until D changes
  bool same = I.kern_D.size() == D.size();
  for (int s = 0; same && s < ns; ++s) same = I.kern_D[s].a == D[s].a;
  if (!same) I.kern_D = D, I.kern.assign(G.nblocks(), {});
  dV = over_blocks(I.blockbuf, I.bfs, I.chunk_end, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, drho, dgrad, dtau, rin, sigma, tin, vr1, vs1, f1, f2,
        f3, vsigma, v2rr, v2rs, v2ss, dvr, gv, Z;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return nullptr;
    const auto c0 = clk::now();
    const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], deriv};
    const auto c1 = clk::now();
    const double fac = pol ? 1.0 : 2.0;
    std::vector<double>& K = I.kern[k];  // grad, vsigma, v2rr, v2rs, v2ss of D; one element: the kernel is zero
    std::vector<double>* part[5] = {&grad, &vsigma, &v2rr, &v2rs, &v2ss};
    const std::size_t len[5] = {ns * 3 * np, nsig * np, n2 * np, nrs * np, nss * np};
    auto c2 = clk::now();
    if (K.empty()) {
      if (densities(B, D, fac, false, Dl, X, rho, grad, tau) < cut) {  // libxc returns zeros at every point (exact)
        K.assign(1, 0.0);
        cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, clk::now());
        return nullptr;
      }
      libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
      c2 = clk::now();
      vsigma.assign(nsig * np, 0.0), v2rr.assign(n2 * np, 0.0), v2rs.assign(nrs * np, 0.0), v2ss.assign(nss * np, 0.0);
      vr1.resize(ns * np), vs1.resize(nsig * np), f1.resize(n2 * np), f2.resize(nrs * np), f3.resize(nss * np);
      for (std::size_t q = 0; q < funcs.size(); ++q) {
        const auto& fn = funcs[q];
        const double wq = I.f.weights[q];
        const int ff = family_of(fn.info->family);
        if (ff == 0) xc_lda_fxc(&fn, np, rin.data(), f1.data());
        if (ff == 1)
          xc_gga_vxc_fxc(&fn, np, rin.data(), sigma.data(), vr1.data(), vs1.data(), f1.data(), f2.data(), f3.data());
        for (std::size_t i = 0; i < n2 * np; ++i) v2rr[i] += wq * f1[i];
        for (std::size_t i = 0; ff == 1 && i < nsig * np; ++i) vsigma[i] += wq * vs1[i];
        for (std::size_t i = 0; ff == 1 && i < nrs * np; ++i) v2rs[i] += wq * f2[i];
        for (std::size_t i = 0; ff == 1 && i < nss * np; ++i) v2ss[i] += wq * f3[i];
      }
      for (int q = 0; q < 5; ++q) K.insert(K.end(), part[q]->begin(), part[q]->end());
    } else {
      if (K.size() == 1) return nullptr;
      for (std::size_t q = 0, at = 0; q < 5; at += len[q++]) part[q]->assign(K.begin() + at, K.begin() + at + len[q]);
    }
    const auto c3 = clk::now();
    densities(B, dD, fac, false, Dl, X, drho, dgrad, dtau);
    const auto c3d = clk::now();
    // first-order change of vrho_s and of g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other (evaluate's terms)
    dvr.assign(ns * np, 0.0), gv.assign(ns * 3 * np, 0.0);
    static constexpr int sym[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};  // libxc's packed v2sigma2
    for (std::size_t p = 0; p < np; ++p) {
      auto gr = [&](const std::vector<double>& v, int s, int c) { return deriv ? v[(s * 3 + c) * np + p] : 0.0; };
      auto gdot = [&](const std::vector<double>& a, int s, const std::vector<double>& b, int t) {
        double v = 0;
        for (int c = 0; c < 3; ++c) v += gr(a, s, c) * gr(b, t, c);
        return v;
      };
      if (!pol) {
        const double dr = drho[p], ds = 2 * gdot(grad, 0, dgrad, 0);
        dvr[p] = v2rr[p] * dr + v2rs[p] * ds;
        const double a = 2 * (v2rs[p] * dr + v2ss[p] * ds), b = 2 * vsigma[p];
        for (int c = 0; c < 3 * deriv; ++c) gv[c * np + p] = a * gr(grad, 0, c) + b * gr(dgrad, 0, c);
        continue;
      }
      const double dr[2] = {drho[p], drho[np + p]};
      const double ds[3] = {2 * gdot(grad, 0, dgrad, 0), gdot(dgrad, 0, grad, 1) + gdot(grad, 0, dgrad, 1),
                            2 * gdot(grad, 1, dgrad, 1)};
      double dvs[3];
      for (int s = 0; s < 2; ++s) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rr[3 * p + s + t] * dr[t];
        for (int q = 0; q < 3; ++q) v += v2rs[6 * p + 3 * s + q] * ds[q];
        dvr[p * 2 + s] = v;
      }
      for (int q = 0; q < 3; ++q) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rs[6 * p + 3 * t + q] * dr[t];
        for (int r = 0; r < 3; ++r) v += v2ss[6 * p + sym[q][r]] * ds[r];
        dvs[q] = v;
      }
      for (int s = 0; s < 2; ++s)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = 2 * dvs[2 * s] * gr(grad, s, c) + 2 * vsigma[3 * p + 2 * s] * gr(dgrad, s, c) +
                                     dvs[1] * gr(grad, 1 - s, c) + vsigma[3 * p + 1] * gr(dgrad, 1 - s, c);
    }
    potential(B, ns, dvr.data(), gv.data(), nullptr, nullptr, Vb, Z);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2) + secs(c3, c3d), cpu[tid][2] += secs(c2, c3),
        cpu[tid][3] += secs(c3d, c4);
    return &I.bfs[k];
  });
  report_cpu(cpu);
  if (I.f.vv10_b != 0) {
    // VV10: the kernel of the double integral is not coded; its potential along dD by a central difference (two
    // evaluations of the double integral per call), O(h^2) exact like the meta-GGA branch above
    double m = 0;
    for (const Matrix& d : dD) m = std::max(m, la::maxabs(d));
    if (m == 0) return;
    const double h = 1e-4 / m;
    std::vector<Matrix> Dp = D, Dm = D, Vp, Vm;
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < D[s].a.size(); ++i) Dp[s].a[i] += h * dD[s].a[i], Dm[s].a[i] -= h * dD[s].a[i];
    I.nl_evaluate(*this, Dp, Vp);
    I.nl_evaluate(*this, Dm, Vm);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dV[s].a.size(); ++i) dV[s].a[i] += (Vp[s].a[i] - Vm[s].a[i]) / (2 * h);
  }
}

// VV10 (Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010)) on the non-local grid, with the total density:
//   E = sum_i w_i rho_i (beta + 1/2 sum_j w_j rho_j Phi_ij),  Phi = -3 / (2 g g' (g + g')),  g = omega0(r) R^2 + kappa(r),
//   omega0 = sqrt(C |grad rho|^4 / rho^4 + 4 pi rho / 3),  kappa = b (3 pi / 2) (9 pi)^(-1/6) rho^(1/6),
//   beta = (3 / b^2)^(3/4) / 32.
// The sums run over the points with rho >= kNlRho, i = j included (formulas and threshold of pyscf's numint._vv10nlc).
// Cost: (number of such points)^2 kernel values per call. Returns E and V[s] = dE/dD_s in evaluate's convention; the
// potential is the same for both spins. Each point's sum is formed by one thread: independent of the thread count.
double XC::Impl::nl_evaluate(const XC&, const std::vector<Matrix>& D, std::vector<Matrix>& V) {
  Timer tm("xc_nl");
  const Grid& G = nl_grid;
  const int ns = (int)D.size(), nt = threads > 0 ? threads : omp_get_max_threads();
  const bool pol = ns == 2;
  const std::size_t N = G.size();
  const std::ptrdiff_t nblk = (std::ptrdiff_t)G.nblocks();
  std::vector<double> rho(N, 0.0), gr(3 * N, 0.0);  // total density and its gradient at every point
  {
    OmpExceptions ex;
#pragma omp parallel num_threads(nt)
    {
      const int saved = blas::set_num_threads_local(1);
      std::vector<double> aobuf, Dl, X, r, g, t;
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = 0; k < nblk; ++k)
        ex.run([&] {
          const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = nl_bfs[k].size();
          if (nb == 0) return;
          aobuf.resize(4 * np * nb);
          bite::ao_values(basis, nl_shells[k], np, &G.xyz[3 * p0], 1, aobuf.data());
          const Block B{aobuf.data(), np, nb, nl_bfs[k], &G.w[p0], 1};
          densities(B, D, pol ? 1.0 : 2.0, false, Dl, X, r, g, t);
          for (std::size_t p = 0; p < np; ++p) {
            rho[p0 + p] = pol ? r[p] + r[np + p] : r[p];
            for (int c = 0; c < 3; ++c) gr[3 * (p0 + p) + c] = g[c * np + p] + (pol ? g[(3 + c) * np + p] : 0.0);
          }
        });
      blas::set_num_threads_local(saved);
    }
    ex.rethrow();
  }
  std::vector<std::size_t> idx;
  for (std::size_t i = 0; i < N; ++i)
    if (rho[i] >= kNlRho) idx.push_back(i);
  const std::ptrdiff_t M = (std::ptrdiff_t)idx.size();
  const double pi = 3.14159265358979323846, pi43 = 4 * pi / 3, b = f.vv10_b, C = f.vv10_C;
  const double kvv = b * 1.5 * pi * std::pow(9 * pi, -1.0 / 6), beta = std::pow(3 / (b * b), 0.75) / 32;
  std::vector<double> x(M), y(M), z(M), w0(M), kap(M), rw(M), wg(M), g2(M), F(M), U(M), W(M);
  for (std::ptrdiff_t m = 0; m < M; ++m) {
    const std::size_t i = idx[m];
    const double R = rho[i], q = (gr[3 * i] * gr[3 * i] + gr[3 * i + 1] * gr[3 * i + 1] + gr[3 * i + 2] * gr[3 * i + 2]);
    x[m] = G.xyz[3 * i], y[m] = G.xyz[3 * i + 1], z[m] = G.xyz[3 * i + 2];
    g2[m] = q;
    wg[m] = C * (q / (R * R)) * (q / (R * R));
    w0[m] = std::sqrt(wg[m] + pi43 * R);
    kap[m] = kvv * std::pow(R, 1.0 / 6);
    rw[m] = G.w[i] * R;
  }
  {
    const double *px = x.data(), *py = y.data(), *pz = z.data(), *pw = w0.data(), *pk = kap.data(), *pr = rw.data();
#pragma omp parallel for schedule(static) num_threads(nt)
    for (std::ptrdiff_t i = 0; i < M; ++i) {
      const double xi = px[i], yi = py[i], zi = pz[i], wi = pw[i], ki = pk[i];
      double sf = 0, su = 0, sw = 0;
#pragma omp simd reduction(+ : sf, su, sw)
      for (std::ptrdiff_t j = 0; j < M; ++j) {
        const double dx = px[j] - xi, dy = py[j] - yi, dz = pz[j] - zi, r2 = dx * dx + dy * dy + dz * dz;
        const double gp = r2 * pw[j] + pk[j], g = r2 * wi + ki, gt = g + gp;
        double t = pr[j] / (g * gp * gt);
        sf += t;
        t *= 1 / g + 1 / gt;
        su += t;
        sw += t * r2;
      }
      F[i] = -1.5 * sf, U[i] = su, W[i] = sw;
    }
  }
  // per point: e = beta + F / 2, dE/d rho and dE/d sigma (sigma = |grad rho|^2 of the total density)
  std::vector<double> vr(N, 0.0), vs(N, 0.0);
  double E = 0;
  for (std::ptrdiff_t m = 0; m < M; ++m) {
    const std::size_t i = idx[m];
    const double R = rho[i];
    const double dw0_dr = (0.5 * pi43 * R - 2 * wg[m]) / w0[m];  // rho d omega0 / d rho
    const double dw0_dg = C * g2[m] / (R * R * R * w0[m]);       // rho d omega0 / d sigma
    E += rw[m] * (beta + 0.5 * F[m]);
    vr[i] = beta + F[m] + 1.5 * (U[m] * kap[m] / 6 + W[m] * dw0_dr);
    vs[i] = 1.5 * W[m] * dw0_dg;
  }
  V = over_blocks(blockbuf, nl_bfs, nl_chunk_end, basis.nbf(), ns, threads, [&](int, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, vrb, gv, Z;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = nl_bfs[k].size();
    if (nb == 0) return nullptr;
    bool any = false;
    for (std::size_t p = 0; p < np; ++p) any = any || rho[p0 + p] >= kNlRho;
    if (!any) return nullptr;
    aobuf.resize(4 * np * nb);
    bite::ao_values(basis, nl_shells[k], np, &G.xyz[3 * p0], 1, aobuf.data());
    const Block B{aobuf.data(), np, nb, nl_bfs[k], &G.w[p0], 1};
    vrb.resize(ns * np), gv.resize(ns * 3 * np);
    for (int s = 0; s < ns; ++s)
      for (std::size_t p = 0; p < np; ++p) {
        vrb[p * ns + s] = vr[p0 + p];
        for (int c = 0; c < 3; ++c) gv[(s * 3 + c) * np + p] = 2 * vs[p0 + p] * gr[3 * (p0 + p) + c];
      }
    potential(B, ns, vrb.data(), gv.data(), nullptr, nullptr, Vb, Z);
    return &nl_bfs[k];
  });
  return E;
}

}  // namespace dusk::dft
