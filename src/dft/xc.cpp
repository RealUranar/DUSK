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
#include "core/symmetry.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk::dft {
namespace {

// the definitions occ uses (occ/src/dft/dft_method.cpp), so that energies compare: lda/svwn is VWN3 like Gaussian's
// SVWN, b3lyp is libxc's (VWN_RPA), pbe0 = PBEh
// Keys in lower case without '-' and '_' (strip_dashes), as the names of libxc (pyscf's for the pairs). BP86 has P86 on PZ81 as Gaussian and
// pyscf; ORCA's is gga_x_b88,gga_c_p86vwn. Names with a dispersion term of their own (wB97X-D, B97-D) are not here: libxc leaves it out
const std::map<std::string, std::string> kAlias = {
    {"lda", "lda_x,lda_c_vwn_3"},
    {"svwn", "lda_x,lda_c_vwn_3"},
    {"svwn5", "lda_x,lda_c_vwn"},
    {"pbe", "gga_x_pbe,gga_c_pbe"},
    {"blyp", "gga_x_b88,gga_c_lyp"},
    {"bp86", "gga_x_b88,gga_c_p86"},
    {"pw91", "gga_x_pw91,gga_c_pw91"},
    {"revpbe", "gga_x_pbe_r,gga_c_pbe"},
    {"rpbe", "gga_x_rpbe,gga_c_pbe"},
    {"pbesol", "gga_x_pbe_sol,gga_c_pbe_sol"},
    {"olyp", "gga_x_optx,gga_c_lyp"},
    {"tpss", "mgga_x_tpss,mgga_c_tpss"},
    {"revtpss", "mgga_x_revtpss,mgga_c_revtpss"},
    {"scan", "mgga_x_scan,mgga_c_scan"},
    {"rscan", "mgga_x_rscan,mgga_c_rscan"},
    {"r2scan", "mgga_x_r2scan,mgga_c_r2scan"},
    {"m06l", "mgga_x_m06_l,mgga_c_m06_l"},
    {"m11l", "mgga_x_m11_l,mgga_c_m11_l"},
    {"mn15l", "mgga_x_mn15_l,mgga_c_mn15_l"},
    {"b3lyp", "hyb_gga_xc_b3lyp"},
    {"b3lyp5", "hyb_gga_xc_b3lyp5"},
    {"pbe0", "hyb_gga_xc_pbeh"},
    {"pbeh", "hyb_gga_xc_pbeh"},
    {"b3pw91", "hyb_gga_xc_b3pw91"},
    {"b3p86", "hyb_gga_xc_b3p86"},
    {"x3lyp", "hyb_gga_xc_x3lyp"},
    {"o3lyp", "hyb_gga_xc_o3lyp"},
    {"bhandhlyp", "hyb_gga_xc_bhandhlyp"},
    {"bhlyp", "hyb_gga_xc_bhandhlyp"},
    {"b971", "hyb_gga_xc_b97_1"},
    {"b972", "hyb_gga_xc_b97_2"},
    {"b973", "hyb_gga_xc_b97_3"},
    {"tpssh", "hyb_mgga_xc_tpssh"},
    {"tpss0", "hyb_mgga_xc_tpss0"},
    {"scan0", "hyb_mgga_x_scan0,mgga_c_scan"},
    {"r2scanh", "hyb_mgga_xc_r2scanh"},
    {"r2scan0", "hyb_mgga_xc_r2scan0"},
    {"r2scan50", "hyb_mgga_xc_r2scan50"},
    {"pw6b95", "hyb_mgga_xc_pw6b95"},
    {"m05", "hyb_mgga_x_m05,mgga_c_m05"},
    {"m052x", "hyb_mgga_x_m05_2x,mgga_c_m05_2x"},
    {"m06", "hyb_mgga_x_m06,mgga_c_m06"},
    {"m062x", "hyb_mgga_x_m06_2x,mgga_c_m06_2x"},
    {"m06hf", "hyb_mgga_x_m06_hf,mgga_c_m06_hf"},
    {"mn15", "hyb_mgga_x_mn15,mgga_c_mn15"},
    {"camb3lyp", "hyb_gga_xc_cam_b3lyp"},
    {"hse03", "hyb_gga_xc_hse03"},
    {"hse06", "hyb_gga_xc_hse06"},
    {"wb97", "hyb_gga_xc_wb97"},
    {"wb97x", "hyb_gga_xc_wb97x"},
    {"m11", "hyb_mgga_x_m11,mgga_c_m11"},
    // VV10 non-local correlation (b and C from libxc) and laplacian-dependent (deorbitalised) meta-GGAs
    {"vv10", "gga_xc_vv10"},
    {"lcvv10", "hyb_gga_xc_lc_vv10"},
    {"wb97xv", "hyb_gga_xc_wb97x_v"},
    {"wb97mv", "hyb_mgga_xc_wb97m_v"},
    {"b97mv", "mgga_xc_b97m_v"},
    {"scanl", "mgga_x_scanl,mgga_c_scanl"},
    {"r2scanl", "mgga_x_r2scanl,mgga_c_r2scanl"}};

// VV10: points of the non-local grid whose total density is below this take no part in the double integral (the
// threshold of pyscf's numint._vv10nlc)
constexpr double kNlRho = 1e-8;
// points per tile of the VV10 pair sums: a tile's single-precision sums stay this short
constexpr std::ptrdiff_t kNlTile = 256;
// rows of AO values (points, times 4 with tau) per piece of a block's matrix products: they and the products' other factor
// stay in the cache (see potential_impl)
constexpr std::size_t kPieceRows = 64;
// evaluate(.., single): a block's Vxc in single precision where the terms of no element add up to more than this. The cores
// of heavier atoms stay in double: their rounding, 1e-4 in Fe, sent ferrocene TPSS into second order
constexpr double kSingleMax = 0.3;
// evaluate(.., incremental) keeps the VV10 potential of an earlier density within this of every element of the new one
// (wB97M-V, 0 to 1e-4: water, alanine, sucrose and ferrocene the same to 3e-10 Eh; at 1e-4 the potential is off by up to 5e-7)
constexpr double kNlKeep = 3e-5;
// the pairs of tiles further apart than this (bohr) are summed in single precision always (E_nl of sucrose: 1e-11 Eh)
constexpr double kNlFar = 6;

// Per-block buffers of one accumulation chunk: the blocks' compact Vxc triangles are written in parallel, then added to
// the global matrix in block order. A chunk ends in two barriers, so it holds at least kChunkBlocksPerThread blocks per
// thread (else the dynamic schedule leaves threads idle: 64 MB were 11 def2-TZVP sucrose blocks for 23 threads) and
// beyond that at most about kChunkBytes; the buffers beyond kChunkBytes come out of cache_mb (at most half of it, before
// the AO cache). The chunking does not change any sum (each element is added in block order).
constexpr double kChunkBytes = 64.0 * 1048576;
constexpr std::size_t kChunkBlocksPerThread = 8;  // 8 against 4: 0.96x on sucrose PBE and r2SCAN

// Incremental evaluate: a function's part of a block's Vxc change is left out when its bound is at most kIncTheta; a
// full pass follows once the bound on the accumulated error of any Vxc element exceeds kIncCap (100 x below the
// commutator threshold of Convergence::tight). shortcut: both fixed (sucrose PBE: 1e-11 / 1e-8 leave out about 5 % more
// of the assembly work than 1e-12 / 1e-9); tie them to the SCF thresholds if a looser convergence should buy more speed.
// kSingleTheta, kSingleCap: the same for the passes of evaluate(.., single), also the full ones
constexpr double kIncTheta = 1e-12, kIncCap = 1e-9, kSingleTheta = 1e-8, kSingleCap = 1e-5;

// Block scratch that is overwritten before it is read: grown, never shrunk. vector::resize zero-fills every element it
// adds, so a thread_local buffer resized down and up again for blocks of varying size was zero-filled anew on most
// blocks (memset was a visible share of the XC pass). Capacity: at most the largest request (the same as before).
template <class T>
inline void grow(std::vector<T>& v, std::size_t n) {
  if (v.size() < n) v.resize(n);
}

// std::allocator that default-initialises: resize leaves new doubles unset (the AO cache, written whole right after)
template <class T>
struct NoInitAlloc : std::allocator<T> {
  template <class U>
  struct rebind {
    using other = NoInitAlloc<U>;
  };
  NoInitAlloc() = default;
  template <class U>
  NoInitAlloc(const NoInitAlloc<U>&) noexcept {}
  template <class U>
  void construct(U* p) noexcept {
    ::new ((void*)p) U;
  }
  template <class U, class... A>
  void construct(U* p, A&&... a) {
    ::new ((void*)p) U(std::forward<A>(a)...);
  }
  friend bool operator==(const NoInitAlloc&, const NoInitAlloc&) { return true; }
};
using AoVec = std::vector<double, NoInitAlloc<double>>;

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
  if (auto it = kAlias.find(strip_dashes(m)); it != kAlias.end()) m = it->second;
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
    if (id <= 0) {
      std::string known;
      for (const auto& k : kAlias) known += " " + k.first;
      throw std::invalid_argument("unknown functional '" + name + "' in method '" + method + "'; names of libxc, double hybrids (docs/double-hybrids.md) or" +
                                  known + " ('-' and '_' do not matter)");
    }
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

static Grid timed_grid(const Molecule& mol, int level, int threads, int radial_points,
                       GridPruning prune = GridPruning::On, const SymmetryGroup* sym = nullptr, bool all_radial = false) {
  Timer tm("grid_build");
  return make_grid(mol, level, threads, radial_points, prune, sym ? sym->atom_weights() : std::vector<double>{}, all_radial);
}

struct XC::Impl {
  bite::Basis basis;  // a copy: XC::hessian_displaced moves the shells of one atom and restores it
  // the constructor's grid and functional arguments (hessian_displaced builds XC objects at displaced geometries)
  std::string method;
  int level = 0, radial_points = 0, nl_level = 0;
  GridPruning prune = GridPruning::On;
  Functional f;
  Grid grid;
  int threads, deriv, ncomp;
  bool lapl = false;                                  // AO laplacians are kept as a fifth component
  std::vector<std::vector<std::size_t>> shells, bfs;  // per block: shells that reach it, their basis functions (ascending)
  // VV10: its own (coarser) grid with the same kind of lists; AO values and gradients are recomputed in every pass
  Grid nl_grid;
  std::vector<std::vector<std::size_t>> nl_shells, nl_bfs;
  std::vector<std::size_t> nl_chunk_end;
  // VV10 on the unique atoms' points: the operations whose images of nl_grid are the inner points of the double sum
  // (empty: nl_grid is the whole grid and its own inner one)
  std::vector<SymmetryOperation> nl_images;
  double e_nl = 0;
  std::vector<Matrix> nl_D, nl_V;                     // evaluate: the density of the last pass over the VV10 pairs,
  double nl_E = 0;                                    // its potential and energy, in single precision or not
  bool nl_single = false;
  std::vector<xc_func_type> fun[2];                   // unpolarised, polarised
  double rho_zero[2] = {0, 0};                        // per polarisation: libxc returns zeros below this total density
  double nelec = 0;
  // AO values (and gradients) per block, density-independent: kept across calls for the blocks that fit the budget
  // (in block order, each block whole or not at all)
  std::vector<char> keep;   // per block: its AO values are cached
  std::size_t cache_bytes = 0;
  bool cache_off = false;   // XC::suspend_ao_cache: nothing is kept or read from ao while set
  std::vector<AoVec> ao;
  std::vector<std::size_t> chunk_end;  // accumulation chunks: blocks [chunk_end[i-1], chunk_end[i])
  // the block triangles of one chunk stay allocated for the life of the XC object; buf_bytes (counted in cache_mb) is
  // what they can grow to. shortcut: a budget below kChunkBytes does not limit them (they may take about kChunkBytes
  // beyond it, as before chunks had a minimum size); free them after the SCF if a caller keeps the object for long
  std::vector<std::vector<double>> blockbuf;
  double buf_bytes = 0;
  // what evaluate()/response() hold beside the cache (counted in cache_mb before the buffers and the AO cache): the
  // thread_local block scratch of every thread (kept for the life of the thread) and the response kernel `kern`
  double work_bytes = 0;
  std::vector<Matrix> kern_D;               // reference density of the kept response kernel
  std::vector<std::vector<double>> kern;    // per block, see response()
  // incremental evaluate: Vref = the semi-local Vxc of the last evaluate; per block, vref = the potential quantities at
  // its points that Vref holds, drop = this pass's bound of the left-out contributions per function (drop_kind 1: lost
  // for good, 2: the block was skipped and keeps its old vref, so its error is redone next pass), sub_bf = the functions
  // kept, bprof = per function max_p and sum_p of b_m(p)^2 (see evaluate); err_acc = per function, the lost bounds
  // since the last full pass
  std::vector<Matrix> Vref;
  bool Vref_single = false;  // of a pass in single precision: an evaluate in double starts afresh
  std::vector<std::vector<double>> vref, drop, bprof;
  std::vector<std::vector<std::size_t>> sub_bf;
  std::vector<char> drop_kind;
  std::vector<double> err_acc;
  double bound = 0;
  bool incremental = false;  // the state above is kept (and counted against cache_mb) only when this is set
  // the density at the points of the last evaluate that kept it, per block rho, grad rho and tau, and its matrix: a density
  // that is a step from it towards orbitals C needs only C's at the points (XC::Blend)
  std::vector<std::vector<double>> dens;
  std::vector<Matrix> dens_D;
  bool low_rank_on = true;   // evaluate: densities from a low-rank factor of D where cheaper (set_low_rank)
  std::size_t low_rank_used = 0;

  // Fills the per-block shell and function lists of one grid
  void block_lists(const Grid& g, const std::vector<double>& R, std::vector<std::vector<std::size_t>>& sh,
                   std::vector<std::vector<std::size_t>>& bf) const {
    const std::size_t nblk = g.nblocks();
    sh.resize(nblk);
    bf.resize(nblk);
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
    }
  }

  // Splits one grid's blocks into accumulation chunks: a chunk is closed before a block that would take it above
  // kChunkBytes of block triangles (two spins) once it holds kChunkBlocksPerThread blocks per thread, or once that
  // block's buffer would take the buffers' total above cap. slot[j]: bytes of the j-th buffer of a chunk, the largest
  // triangle it holds in any chunk of any grid (over_blocks keeps each at that size).
  void chunk_blocks(const std::vector<std::vector<std::size_t>>& bf, double cap, std::vector<std::size_t>& chunks,
                    std::vector<double>& slot) const {
    const std::size_t min_blocks = kChunkBlocksPerThread * (std::size_t)(threads > 0 ? threads : omp_get_max_threads());
    double total = 0, chunk = 0;
    for (const double b : slot) total += b;
    for (std::size_t k = 0, c0 = 0; k < bf.size(); ++k) {
      const double b = 8.0 * 2 * (double)bf[k].size() * (double)bf[k].size();  // two spins at most
      if (k > c0 && chunk + b > kChunkBytes) {
        const std::size_t j = k - c0;
        const double grow = j < slot.size() ? std::max(0.0, b - slot[j]) : b;
        if (j >= min_blocks || total + grow > cap) chunks.push_back(k), c0 = k, chunk = 0;
      }
      const std::size_t j = k - c0;
      if (slot.size() <= j) slot.resize(j + 1, 0.0);
      if (b > slot[j]) total += b - slot[j], slot[j] = b;
      chunk += b;
    }
    chunks.push_back(bf.size());
  }

  Impl(const Molecule& mol, const bite::Basis& b, const std::string& method, int level, int nt, double cache_mb,
       int radial_points, int nl_level, bool inc, bool polarized, GridPruning prune, const GridChoice& choice)
      : basis(b), f(parse_functional(method)),
        // GridPruning::Light: r2SCAN is 3e-5 Eh per atom off with its radial points (TPSS and the GGAs 1e-6)
        grid(choice.grid ? *choice.grid : timed_grid(mol, level, nt, radial_points, prune, choice.symmetry,
                                                     f.family == 2 && method.find("tpss") == std::string::npos)),
        threads(nt),
        incremental(inc) {
    if (nl_level < -1 || nl_level > 5) throw std::invalid_argument("nl_grid_level must be 0 (automatic) or 1..5");
    if (nl_level < 0) f.vv10_b = f.vv10_C = 0;  // the semi-local part alone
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
    const std::vector<double> R = bite::ao_shell_radii(basis, 1e-9, lapl ? 2 : 0);
    block_lists(grid, R, shells, bfs);
    if (f.vv10_b != 0) {
      const int nll = nl_level > 0 ? nl_level : nl_grid_default(level);
      if (choice.nl_grid)
        nl_grid = *choice.nl_grid;
      else if (!choice.symmetry)
        nl_grid = timed_grid(mol, nll, nt, 0);
      else {
        // the double sum over the unique points costs h N_U^2 against (r N_U)^2 on the whole grid: the whole grid
        // (its matrix is averaged with the rest) where that is cheaper
        Grid full = timed_grid(mol, nll, nt, 0);
        nl_grid = timed_grid(mol, nll, nt, 0, GridPruning::On, choice.symmetry);
        const double r = (double)full.size() / (double)nl_grid.size();
        if (r * r <= (double)choice.symmetry->order())
          nl_grid = std::move(full);
        else
          nl_images = choice.symmetry->ops();
      }
      block_lists(nl_grid, R, nl_shells, nl_bfs);
    } else
      nl_grid.block.push_back(0);  // no blocks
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
    // per thread, the largest block's scratch of evaluate() and response() (both thread_local sets stay allocated):
    // two AO value arrays and the incremental pass's kept columns (ncomp np nb each), the density matrix block and
    // its copy and the Vxc product T of potential() (nb^2 each), the X and Z products (rows nb, twice each) and the
    // per-point arrays (64 np, both spins);
    // the VV10 blocks' four AO components and Z; times 1.5, as vector::resize grows a capacity up to twice the largest
    // request. Alanine def2-TZVP PBE, 16 threads: 6.2 MB a thread by this count and in a heap profile (docs/user-guide.md,
    // "Memory of the SCF")
    double per_thread = 0;
    for (std::size_t k = 0; k < grid.nblocks(); ++k) {
      const double np = double(grid.block[k + 1] - grid.block[k]), nb = (double)bfs[k].size(), rows = (f.family == 2 ? 4 : 1) * np;
      per_thread = std::max(per_thread, 8.0 * (3.0 * ncomp * np * nb + 3.0 * nb * nb + 4.0 * rows * nb + 64.0 * np));
    }
    for (std::size_t k = 0; k + 1 < nl_grid.block.size(); ++k) {
      const double np = double(nl_grid.block[k + 1] - nl_grid.block[k]), nb = (double)nl_bfs[k].size();
      per_thread = std::max(per_thread, 8.0 * (5.0 * np * nb + 16.0 * np));
    }
    work_bytes = 1.5 * per_thread * (threads > 0 ? threads : omp_get_max_threads());
    // response()'s kernel per point (grad, vsigma, v2rr, v2rs, v2ss, meta-GGA v2rt, v2st, v2tt): 7 / 24 doubles
    // unpolarised / polarised, 10 / 37 for a meta-GGA; never built with the laplacian (finite differences instead)
    if (!lapl) work_bytes += 8.0 * (double)grid.size() * (polarized ? (f.family == 2 ? 37 : 24) : (f.family == 2 ? 10 : 7));
    // a block's AO values cost the same to recompute per byte everywhere: cache every block that still fits, so a
    // budget below the whole grid saves its share of the ao_values time instead of nothing
    double budget = cache_mb * 1048576.0 - inc_bytes - work_bytes;
    // the Vxc accumulation buffers (shared by both grids) come first, up to half of what is left: kChunkBlocksPerThread
    // blocks per thread in a chunk saves more than the AO values those bytes would cache (def2-TZVP sucrose, 23 threads)
    std::vector<double> slot;
    chunk_blocks(bfs, 0.5 * budget, chunk_end, slot);
    if (f.vv10_b != 0) chunk_blocks(nl_bfs, 0.5 * budget, nl_chunk_end, slot);
    for (const double b : slot) buf_bytes += b;
    budget -= buf_bytes;
    keep.assign(grid.nblocks(), 0);
    double used = 0;
    for (std::size_t k = 0; k < grid.nblocks(); ++k) {
      const double b = 8.0 * ncomp * (double)bfs[k].size() * double(grid.block[k + 1] - grid.block[k]);
      if (b > 0 && used + b <= budget) keep[k] = 1, used += b;
    }
    cache_bytes = (std::size_t)used;
    if (cache_bytes > 0) ao.resize(grid.nblocks());
  }
  ~Impl() {
    for (auto& v : fun)
      for (auto& p : v) xc_func_end(&p);
  }

  // AO values of block k: from the cache, or evaluated into buf (and kept when the cache is on)
  const double* ao_block(std::size_t k, std::vector<double>& buf) {
    const std::size_t p0 = grid.block[k], np = grid.block[k + 1] - p0, nb = bfs[k].size();
    const bool kept = keep[k] && !cache_off;
    if (kept && !ao[k].empty()) return ao[k].data();
    // each block is written by one thread per pass; neither buffer is zero-filled (ao_values writes every element)
    double* out;
    if (kept) ao[k].resize(ncomp * np * nb), out = ao[k].data();
    else grow(buf, ncomp * np * nb), out = buf.data();
    if (!lapl) {
      bite::ao_values(basis, shells[k], np, &grid.xyz[3 * p0], deriv, out);
      return out;
    }
    // bite's order 2: value | x y z | xx xy xz yy yz zz. Kept: value | x y z | laplacian
    thread_local std::vector<double> d2;
    const std::size_t n = np * nb;
    grow(d2, 10 * n);
    bite::ao_values(basis, shells[k], np, &grid.xyz[3 * p0], 2, d2.data());
    std::copy_n(d2.data(), 4 * n, out);
    const double *xx = &d2[4 * n], *yy = &d2[7 * n], *zz = &d2[9 * n];
    for (std::size_t i = 0; i < n; ++i) out[4 * n + i] = xx[i] + yy[i] + zz[i];
    return out;
  }

  // XC::response_occ's screening: see occ_tails, which fills occ_tail for the scale of the call
  std::vector<double> occ_scale;
  std::vector<std::vector<float>> occ_tail;
  void occ_tails(const std::vector<double>& scale);

  double nl_evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& V, bool single);
  // VV10 pieces (see nl_evaluate): total density and its gradient at every point of the VV10 grid; the energy with
  // the potentials vr, vs per point, and with fr non-null eg[i] = dE/dw_i and fr[3 i + c] = the derivative of E with
  // respect to the position of point i through the kernel's distances (density and weights held fixed)
  void nl_density(const std::vector<Matrix>& D, std::vector<double>& rho, std::vector<double>& gr);
  double nl_kernel(const std::vector<double>& rho, const std::vector<double>& gr, std::vector<double>& vr,
                   std::vector<double>& vs, bool single, std::vector<double>* eg = nullptr, std::vector<double>* fr = nullptr);
  // adds dE_nl/dR to out (3 * natom), see XC::gradient
  void nl_gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response, const std::vector<int>& bf_atom,
                   double* out);
};

XC::XC(const Molecule& mol, const bite::Basis& basis, const std::string& method, int grid_level, int threads,
       double cache_mb, int radial_points, int nl_grid_level, bool incremental, bool polarized,
       GridPruning grid_pruning, const GridChoice& choice)
    : impl_(std::make_unique<Impl>(mol, basis, method, grid_level, threads, cache_mb, radial_points, nl_grid_level,
                                   incremental, polarized, grid_pruning, choice)) {
  impl_->method = method, impl_->level = grid_level, impl_->radial_points = radial_points, impl_->nl_level = nl_grid_level;
  impl_->prune = grid_pruning;
}
XC::~XC() = default;
const Functional& XC::functional() const { return impl_->f; }
const Grid& XC::grid() const { return impl_->grid; }
const Grid& XC::nl_grid() const { return impl_->nl_grid; }
double XC::nl_energy() const { return impl_->e_nl; }
double XC::electrons() const { return impl_->nelec; }
std::size_t XC::ao_cache_bytes() const { return impl_->cache_off ? 0 : impl_->cache_bytes; }
void XC::suspend_ao_cache(bool off) {
  impl_->cache_off = off;
  if (off)
    for (auto& v : impl_->ao) AoVec().swap(v);
}
std::size_t XC::buffer_bytes() const { return (std::size_t)impl_->buf_bytes; }
std::size_t XC::work_bytes() const { return (std::size_t)impl_->work_bytes; }
double XC::incremental_bound() const { return impl_->bound; }
std::size_t XC::low_rank() const { return impl_->low_rank_used; }
void XC::set_low_rank(bool on) { impl_->low_rank_on = on; }
bool XC::analytic_kernel() const {
  if (impl_->lapl) return false;
  for (const auto& fns : impl_->fun)
    for (const auto& fn : fns)
      if (!(fn.info->flags & XC_FLAGS_HAVE_FXC)) return false;
  return true;
}

namespace {

// One grid block: AO values phi(c)[p * nb + j], c = 0 the value, 1..3 the gradient, 4 the laplacian (only with lapl)
struct Block {
  const double* ao;
  std::size_t np, nb;
  const std::vector<std::size_t>& bf;
  const double* w;
  int deriv;
  bool lapl = false;
  // laplacian components when they are not phi(4) (XC::gradient: bite's order 3 in ao): lap chi, then lap d_x chi,
  // lap d_y chi, lap d_z chi (np x nb each); null: lphi(0) = phi(4)
  const double* lp = nullptr;
  const double* phi(int c) const { return ao + c * np * nb; }
  const double* lphi(int c) const { return (lp ? lp : ao + 4 * np * nb) + c * np * nb; }
};

// rho[s][p], grad[s][c][p] and (with_tau) tau[s][p] of the matrices M[s] scaled by fac; returns max_p of the total rho.
// lap (needs with_tau and a block with laplacians): the laplacian of rho, lap[s][p]
double densities(const Block& B, const std::vector<Matrix>& M, double fac, bool with_tau, std::vector<double>& Dl,
                 std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad, std::vector<double>& tau,
                 std::vector<double>* lap = nullptr) {
  const std::size_t np = B.np, nb = B.nb, ns = M.size(), rows = with_tau ? 4 * np : np;
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  if (lap) lap->assign(ns * np, 0.0);
  grow(Dl, nb * nb), grow(X, rows * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t i = 0; i < nb; ++i) {
      const double* src = M[s].a.data() + B.bf[i] * M[s].cols;
      for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
    }
    // X_c = phi_c Dl for the value (and, for tau, the three gradient components) in one product
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb,
                Dl.data(), (int)nb, 0.0, X.data(), (int)nb);
    // the dot products over the block's functions are simd reductions (several partial sums: the order of the
    // additions depends on the vector width, not on the thread count); value and gradient in one pass over X
    for (std::size_t p = 0; p < np; ++p) {
      const double *x = &X[p * nb], *f0 = B.phi(0) + p * nb;
      double r = 0;
      if (B.deriv) {
        const double *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb, *fz = B.phi(3) + p * nb;
        double gx = 0, gy = 0, gz = 0;
#pragma omp simd reduction(+ : r, gx, gy, gz)
        for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j], gx += x[j] * fx[j], gy += x[j] * fy[j], gz += x[j] * fz[j];
        grad[(s * 3 + 0) * np + p] = 2 * gx, grad[(s * 3 + 1) * np + p] = 2 * gy, grad[(s * 3 + 2) * np + p] = 2 * gz;
      } else {
#pragma omp simd reduction(+ : r)
        for (std::size_t j = 0; j < nb; ++j) r += x[j] * f0[j];
      }
      rho[s * np + p] = r;
    }
    for (std::size_t p = 0; with_tau && p < np; ++p) {
      const double *x1 = &X[(np + p) * nb], *x2 = &X[(2 * np + p) * nb], *x3 = &X[(3 * np + p) * nb];
      const double *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb, *fz = B.phi(3) + p * nb;
      double t = 0;
#pragma omp simd reduction(+ : t)
      for (std::size_t j = 0; j < nb; ++j) t += x1[j] * fx[j] + x2[j] * fy[j] + x3[j] * fz[j];
      tau[s * np + p] = 0.5 * t;
    }
    // lap rho = sum_ij D_ij (2 phi_i lap phi_j + 2 grad phi_i . grad phi_j) = 2 X_0 . lap phi + 4 tau
    for (std::size_t p = 0; lap && p < np; ++p) {
      const double *x = &X[p * nb], *fl = B.lphi(0) + p * nb;
      double l = 0;
#pragma omp simd reduction(+ : l)
      for (std::size_t j = 0; j < nb; ++j) l += x[j] * fl[j];
      (*lap)[s * np + p] = 2 * l + 4 * tau[s * np + p];
    }
  }
  double m = 0;
  for (std::size_t p = 0; p < np; ++p) m = std::max(m, ns == 2 ? rho[p] + rho[np + p] : rho[p]);
  return m;
}

// densities() of a change dD[s] = Co[s] Y[s]^T + Y[s] Co[s]^T (Co, Y: nbf x no_s) for a meta-GGA, from the orbital factors:
// A_c = phi_c Co, B_c = phi_c Y (c = 0 the value, 1..3 the gradient) in one product of 4 np x nb x 2 no instead of
// 4 np x nb x nb, then rho = 2 fac sum_i A0 B0, grad_c = 2 fac sum_i (A_c B0 + B_c A0), tau = fac sum_c sum_i A_c B_c
// (the terms of densities() written out for this dD). Same values up to rounding.
void densities_factored(const Block& B, const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, double fac,
                        std::vector<double>& L, std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad,
                        std::vector<double>& tau) {
  const std::size_t np = B.np, nb = B.nb, ns = Co.size(), rows = 4 * np;
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t no = Co[s].cols, w = 2 * no;
    if (no == 0) continue;
    L.resize(nb * w), X.resize(rows * w);
    for (std::size_t i = 0; i < nb; ++i) {
      const double *c = Co[s].a.data() + B.bf[i] * no, *y = Y[s].a.data() + B.bf[i] * no;
      for (std::size_t j = 0; j < no; ++j) L[i * w + j] = c[j], L[i * w + no + j] = y[j];
    }
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)w, (int)nb, 1.0, B.ao, (int)nb, L.data(),
                (int)w, 0.0, X.data(), (int)w);
    for (std::size_t p = 0; p < np; ++p) {
      const double* x0 = &X[p * w];
      double r = 0, t = 0, g[3] = {0, 0, 0};
      for (std::size_t i = 0; i < no; ++i) r += x0[i] * x0[no + i];
      for (int c = 0; c < 3; ++c) {
        const double* xc = &X[((c + 1) * np + p) * w];
        double gc = 0, tc = 0;
        for (std::size_t i = 0; i < no; ++i) gc += xc[i] * x0[no + i] + xc[no + i] * x0[i], tc += xc[i] * xc[no + i];
        g[c] = gc, t += tc;
      }
      rho[s * np + p] = 2 * fac * r, tau[s * np + p] = fac * t;
      for (int c = 0; c < 3; ++c) grad[(s * 3 + c) * np + p] = 2 * fac * g[c];
    }
  }
}

// D ~= L L^T (L: nbf x r, row-major) by Cholesky with complete pivoting: stops once the largest remaining diagonal is at
// most kLrStop max_i D_ii. Returns r, or 0 with L empty when more than rcap columns would be needed or, checked last, a
// remaining element exceeds kLrKeep max_i D_ii (D not positive semidefinite to that tolerance) or D is not symmetric to it.
// Left-looking: a density of too high a rank (every one of a large molecule) costs n rcap^2 and no copy of D. An SCF
// density C_occ C_occ^T gives r = nocc; a zero matrix r = 0 with L empty and true in `zero`.
constexpr double kLrStop = 1e-14, kLrKeep = 1e-13;
std::size_t low_rank_factor(const Matrix& D, std::size_t rcap, Matrix& L, bool& zero) {
  const std::size_t n = D.rows, w = std::min(rcap, n);
  L = Matrix();
  zero = false;
  std::vector<double> d(n);  // the remaining diagonal, 0 for the pivots
  for (std::size_t i = 0; i < n; ++i) d[i] = D(i, i);
  const double dmax = n ? *std::max_element(d.begin(), d.end()) : 0;
  if (!(dmax > 0)) {  // a zero (or not positive semidefinite) matrix: zero only if every element is
    zero = la::maxabs(D) == 0;
    return 0;
  }
  const double keep = kLrKeep * dmax;
  Matrix A(n, w);
  std::vector<char> used(n, 0);
  const auto dot = [&](std::size_t i, std::size_t j, std::size_t r) {
    const double *a = &A.a[i * w], *b = &A.a[j * w];
    double v = 0;
#pragma omp simd reduction(+ : v)
    for (std::size_t k = 0; k < r; ++k) v += a[k] * b[k];
    return v;
  };
  std::size_t r = 0;
  for (;; ++r) {
    const std::size_t q = std::max_element(d.begin(), d.end()) - d.begin();
    if (!(d[q] > kLrStop * dmax)) break;
    if (r == w) return 0;
    const double s = 1 / std::sqrt(d[q]);
#pragma omp parallel for schedule(static) if (n * r >= 1 << 16)
    for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)n; ++i)
      if (!used[i]) A(i, r) = (D(q, i) - dot(i, q, r)) * s;
    for (std::size_t i = 0; i < n; ++i)
      if (!used[i]) d[i] -= A(i, r) * A(i, r);
    used[q] = 1, d[q] = 0;
  }
  bool ok = *std::min_element(d.begin(), d.end()) >= -keep;
#pragma omp parallel for schedule(dynamic, 16) reduction(&& : ok)
  for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)n; ++i)
    for (std::size_t j = 0; ok && j < (std::size_t)i; ++j)
      ok = std::abs(D(i, j) - D(j, i)) <= keep && (used[i] || used[j] || std::abs(D(i, j) - dot(i, j, r)) <= keep);
  if (!ok) return 0;
  L = Matrix(n, r);
  for (std::size_t i = 0; i < n; ++i) std::copy_n(&A.a[i * w], r, &L.a[i * r]);
  return r;
}

// to precision R; float: zero where a product of two such numbers would be denormal (those made sgemm slower than dgemm)
template <class R>
inline R to(double x) {
  if constexpr (std::is_same_v<R, float>) return std::abs(x) < 1e-18 ? 0.0f : (float)x;
  else return x;
}

// C (m x m) := A^T B + beta C, row-major, A and B k x m
inline void product(std::size_t m, std::size_t k, const double* A, const double* B, double beta, double* C) {
  cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)m, (int)m, (int)k, 1.0, A, (int)m, B, (int)m, beta, C, (int)m);
}
inline void product(std::size_t m, std::size_t k, const float* A, const float* B, float beta, float* C) {
  cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)m, (int)m, (int)k, 1.0f, A, (int)m, B, (int)m, beta, C, (int)m);
}

// densities() of M[s] = L[s] L[s]^T (low_rank_factor; an empty L[s] is a zero matrix), L_b the block's rows of L.
// LDA, GGA: X0 = phi0 L_b (np x nb x r), rho = fac sum_i X0^2; GGA also Y = X0 L_b^T (np x r x nb, = phi0 M_b) and
// grad_c = 2 fac sum_j Y phi_c as densities() does: 2 np nb r against np nb^2. Meta-GGA: X_c = phi_c L_b for the value
// and the gradient (4 np x nb x r against 4 np x nb x nb), grad_c = 2 fac sum_i X0 Xc, tau = fac / 2 sum_c sum_i Xc^2.
// Same values up to rounding (and the factor's tolerance); no laplacian.
double densities_lr(const Block& B, const std::vector<Matrix>& L, double fac, bool with_tau, std::vector<double>& Lb,
                    std::vector<double>& X, std::vector<double>& rho, std::vector<double>& grad, std::vector<double>& tau) {
  const std::size_t np = B.np, nb = B.nb, ns = L.size(), rows = with_tau ? 4 * np : np;
  rho.assign(ns * np, 0.0), grad.assign(ns * 3 * np, 0.0), tau.assign(ns * np, 0.0);
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t r = L[s].cols;
    if (r == 0) continue;
    const bool gga = B.deriv && !with_tau;
    grow(Lb, nb * r), grow(X, gga ? kPieceRows * (r + nb) : rows * r);
    for (std::size_t i = 0; i < nb; ++i) std::copy_n(L[s].a.data() + B.bf[i] * r, r, &Lb[i * r]);
    const auto phi_l = [&](std::size_t p0, std::size_t rows) {
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)r, (int)nb, 1.0, B.ao + p0 * nb, (int)nb, Lb.data(),
                  (int)r, 0.0, X.data(), (int)r);
    };
    if (gga) for (std::size_t p0 = 0; p0 < np; p0 += kPieceRows) {
      const std::size_t q = std::min(kPieceRows, np - p0);
      phi_l(p0, q);
      double* Y = X.data() + q * r;
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)q, (int)nb, (int)r, 1.0, X.data(), (int)r, Lb.data(),
                  (int)r, 0.0, Y, (int)nb);
      for (std::size_t p = p0; p < p0 + q; ++p) {
        const double *x0 = &X[(p - p0) * r], *y = Y + (p - p0) * nb, *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb,
                     *fz = B.phi(3) + p * nb;
        double v = 0, gx = 0, gy = 0, gz = 0;
#pragma omp simd reduction(+ : v)
        for (std::size_t i = 0; i < r; ++i) v += x0[i] * x0[i];
#pragma omp simd reduction(+ : gx, gy, gz)
        for (std::size_t j = 0; j < nb; ++j) gx += y[j] * fx[j], gy += y[j] * fy[j], gz += y[j] * fz[j];
        rho[s * np + p] = fac * v;
        grad[(s * 3 + 0) * np + p] = 2 * fac * gx, grad[(s * 3 + 1) * np + p] = 2 * fac * gy,
                                grad[(s * 3 + 2) * np + p] = 2 * fac * gz;
      }
    }
    if (gga) continue;
    phi_l(0, rows);
    for (std::size_t p = 0; p < np; ++p) {
      const double* x0 = &X[p * r];
      double v = 0;
      if (B.deriv) {
        const double *x1 = &X[(np + p) * r], *x2 = &X[(2 * np + p) * r], *x3 = &X[(3 * np + p) * r];
        double gx = 0, gy = 0, gz = 0, t = 0;
#pragma omp simd reduction(+ : v, gx, gy, gz, t)
        for (std::size_t i = 0; i < r; ++i)
          v += x0[i] * x0[i], gx += x0[i] * x1[i], gy += x0[i] * x2[i], gz += x0[i] * x3[i],
              t += x1[i] * x1[i] + x2[i] * x2[i] + x3[i] * x3[i];
        grad[(s * 3 + 0) * np + p] = 2 * fac * gx, grad[(s * 3 + 1) * np + p] = 2 * fac * gy,
                                grad[(s * 3 + 2) * np + p] = 2 * fac * gz;
        if (with_tau) tau[s * np + p] = 0.5 * fac * t;
      } else {
#pragma omp simd reduction(+ : v)
        for (std::size_t i = 0; i < r; ++i) v += x0[i] * x0[i];
      }
      rho[s * np + p] = fac * v;
    }
  }
  double m = 0;
  for (std::size_t p = 0; p < np; ++p) m = std::max(m, ns == 2 ? rho[p] + rho[np + p] : rho[p]);
  return m;
}

// Vb[s] (upper triangle, nb x nb) = phi0^T Z + Z^T phi0 (+ sum_c phi_c^T (w vt_s / 2) phi_c with tau),
// Z = w (vr_s/2 phi0 + g_s . grad phi); vr[p][s], g[s][c][p], vt[p][s] (null without tau). One product over the
// stacked components: T = A^T Z (dgemm, the flops of dsyr2k; MKL's dsyr2k ran slower for these shapes, alanine
// PBE0/TZVP SCF 0.986x), Vb = the upper triangle of T + T^T: exactly symmetric.
// vl[p][s] (null without the laplacian; needs vt): adds w vl_s (phi0^T lap phi + lap phi^T phi0 + 2 sum_c phi_c^T phi_c),
// the derivative of lap rho; its first part goes into Z, its second rides with the tau term.
// sel (null: all of B's functions): only the functions B.bf[sel[i]] (sel ascending local indices; Vb is nsel x nsel).
// The points go through in pieces whose rows of phi and Z stay in the cache; a whole block of a meta-GGA (two arrays of
// 4 np nb) did not (sucrose def2-SVP r2SCAN, 4 cores with 8 MB: 30 -> 20 cpu-s; the tau part as a triangle won nothing more).
// R: precision of the products (float: XC::evaluate's `single`), each piece's sum added in it.
template <class R, class Col>
static void potential_impl(const Block& B, std::size_t ns, const double* vr, const double* g, const double* vt, const double* vl,
                           double* Vb, std::size_t m, Col col) {
  const std::size_t np = B.np, nb = B.nb, comps = vt ? 4 : 1, piece = kPieceRows / comps;
  thread_local std::vector<R> buf, T;
  grow(buf, 2 * kPieceRows * m), grow(T, m * m);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t p0 = 0; p0 < np; p0 += piece) {
      const std::size_t q = std::min(piece, np - p0);
      R *A = buf.data(), *Z = A + comps * q * m;
      for (std::size_t i = 0; i < q; ++i) {
        const std::size_t p = p0 + i;
        const double v = 0.5 * vr[p * ns + s], w = B.w[p];
        double gc[3] = {0, 0, 0};
        for (int c = 0; c < 3 * B.deriv; ++c) gc[c] = g[(s * 3 + c) * np + p];
        const double* f0 = B.phi(0) + p * nb;
        R *a = A + i * m, *z = Z + i * m;
        if (B.deriv) {
          const double *fx = B.phi(1) + p * nb, *fy = B.phi(2) + p * nb, *fz = B.phi(3) + p * nb;
          for (std::size_t j = 0; j < m; ++j) {
            const std::size_t k = col(j);
            a[j] = to<R>(f0[k]), z[j] = to<R>(w * (v * f0[k] + gc[0] * fx[k] + gc[1] * fy[k] + gc[2] * fz[k]));
          }
        } else
          for (std::size_t j = 0; j < m; ++j) a[j] = to<R>(f0[col(j)]), z[j] = to<R>(w * v * f0[col(j)]);
        if (vl) {
          const double l = w * vl[p * ns + s];
          const double* fl = B.phi(4) + p * nb;
          for (std::size_t j = 0; j < m; ++j) z[j] += to<R>(l * fl[col(j)]);
        }
        const double t = vt ? w * (0.25 * vt[p * ns + s] + (vl ? vl[p * ns + s] : 0.0)) : 0;  // T + T^T doubles it
        for (std::size_t c = 1; c < comps; ++c) {
          const double* fc = B.phi((int)c) + p * nb;
          R *ac = a + c * q * m, *zc = z + c * q * m;
          for (std::size_t j = 0; j < m; ++j) ac[j] = to<R>(fc[col(j)]), zc[j] = to<R>(t * fc[col(j)]);
        }
      }
      product(m, comps * q, A, Z, p0 ? 1 : 0, T.data());
    }
    double* V = Vb + s * m * m;
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = i; j < m; ++j) V[i * m + j] = (double)T[i * m + j] + T[j * m + i];
  }
}

template <class R = double>
void potential(const Block& B, std::size_t ns, const double* vr, const double* g, const double* vt, const double* vl, double* Vb,
               const std::vector<std::size_t>* sel = nullptr) {
  if (!sel) return potential_impl<R>(B, ns, vr, g, vt, vl, Vb, B.nb, [](std::size_t j) { return j; });
  const std::size_t* ix = sel->data();
  potential_impl<R>(B, ns, vr, g, vt, vl, Vb, sel->size(), [ix](std::size_t j) { return ix[j]; });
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

// Pulay term of one block of XC::gradient: B holds the AO values with one derivative order more than B.deriv (bite's
// order: value | x y z | xx xy xz yy yz zz), vrho[p][s], gv[s][c][p] (g_s of evaluate), vtau[p][s] (null without tau).
// dE/dA_x of function mu on A (the centre derivative of chi is minus its gradient), per spin with D_s (restricted:
// the total density with the derivatives with respect to the total rho, sigma, tau):
//   -2 sum_p w sum_nu D_mu,nu [ vrho d_x chi_mu chi_nu + g . grad(d_x chi_mu chi_nu) + vtau/2 grad d_x chi_mu . grad chi_nu ]
// goes to gk[3 bf_atom[mu] + x]. atom (per point of the block; null: points held fixed): the point moves with its
// atom, grad_r of the integrand is minus the sum of its centre derivatives, subtracted from gk[3 atom[p] + x].
// vlap[p][s] (null without the laplacian; needs vtau and B.lp): lap rho_s = 2 sum D (chi lap chi + grad chi . grad chi)
// adds to the bracket vlap [ d_x chi_mu lap chi_nu + lap(d_x chi_mu) chi_nu + 2 grad d_x chi_mu . grad chi_nu ], the
// last part riding with the tau term (vtau/2 + 2 vlap), the first two from Y_l = lap phi D and the third derivatives.
void pulay_block(const Block& B, const std::vector<Matrix>& D, double fac, const double* vrho, const double* gv,
                 const double* vtau, const std::vector<int>& bf_atom, const int* atom, double* gk, std::vector<double>& Dl,
                 std::vector<double>& X, std::vector<double>& fj, const double* vlap = nullptr) {
  static constexpr int hess[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};  // bite's order of the second derivatives
  const std::size_t np = B.np, nb = B.nb, ns = D.size();
  const int deriv = B.deriv;
  // Y_c[p][mu] = sum_nu D_mu,nu d_c chi_nu(p) (c = 0: the value) is the row block c of X = phi D
  const std::size_t rows = deriv ? 4 * np : np;
  if (vlap && (!vtau || !B.lp || !deriv)) throw std::logic_error("pulay_block: the laplacian term needs tau and B.lp");
  fj.assign(3 * nb, 0.0), Dl.resize(nb * nb), X.resize((rows + (vlap ? np : 0)) * nb);
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t i = 0; i < nb; ++i) {
      const double* src = D[s].a.data() + B.bf[i] * D[s].cols;
      for (std::size_t j = 0; j < nb; ++j) Dl[i * nb + j] = fac * src[B.bf[j]];
    }
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)nb, (int)nb, 1.0, B.ao, (int)nb, Dl.data(),
                (int)nb, 0.0, X.data(), (int)nb);
    if (vlap)  // Y_l = lap phi D, the rows after the four of X
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)np, (int)nb, (int)nb, 1.0, B.lphi(0), (int)nb,
                  Dl.data(), (int)nb, 0.0, X.data() + rows * nb, (int)nb);
    for (std::size_t p = 0; p < np; ++p) {
      const double w2 = -2 * B.w[p], vr = vrho[p * ns + s], vl = vlap ? vlap[p * ns + s] : 0.0;
      const double vt = (vtau ? 0.5 * vtau[p * ns + s] : 0.0) + 2 * vl;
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
          if (vlap) {
            const double *yl = &X[(rows + p) * nb], *lx = B.lphi(1 + x) + p * nb;
            double tl = 0;
            for (std::size_t j = 0; j < nb; ++j) {
              const double v = w2 * vl * (dx[j] * yl[j] + lx[j] * y0[j]);
              fj[3 * j + x] += v, tl += v;
            }
            t += tl;
          }
        }
        tot[x] = t;
      }
      if (atom)
        for (int x = 0; x < 3; ++x) gk[3 * atom[p] + x] -= tot[x];
    }
  }
  for (std::size_t j = 0; j < nb; ++j)
    for (int x = 0; x < 3; ++x) gk[3 * bf_atom[B.bf[j]] + x] += fj[3 * j + x];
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
  // processing order within each chunk: the largest blocks first (cost ~ nb^2), so the dynamic schedule does not end
  // a chunk on a large block while the other threads wait at its barrier. Which thread computes a block changes no sum
  // (each block writes its own buffer; the scatter adds them in block order)
  std::vector<std::size_t> order(bfs.size());
  for (std::size_t i = 0, c0 = 0; i < chunk_end.size(); c0 = chunk_end[i++]) {
    for (std::size_t k = c0; k < chunk_end[i]; ++k) order[k] = k;
    std::stable_sort(order.begin() + c0, order.begin() + chunk_end[i],
                     [&](std::size_t a, std::size_t b) { return bfs[a].size() > bfs[b].size(); });
  }
  talloc.reset();
  std::optional<Timer> tblocks(std::in_place, "xc_blocks");  // the parallel region, from outside
  OmpExceptions ex;  // bad_alloc of a block buffer, or a throwing body, ends the build with the exception, not the process
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
    const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    std::vector<std::size_t> rs;                       // runs of a block's functions (scatter)
    std::size_t c0 = 0;
    for (const std::size_t c1 : chunk_end) {
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t kk = (std::ptrdiff_t)c0; kk < (std::ptrdiff_t)c1; ++kk) {
        const std::size_t k = order[kk];
        std::vector<double>& b = buf[k - c0];
        used[k - c0] = nullptr;
        ex.run([&] {
          omp_fault_point(2);
          // grown to the exact size (resize may double the capacity): the buffers stay within what chunk_blocks counted;
          // never shrunk (a resize down and up again zero-filled it anew; every body overwrites what it returns)
          const std::size_t need = ns * bfs[k].size() * bfs[k].size();
          if (b.size() < need) std::vector<double>(need).swap(b);
          used[k - c0] = body(tid, (std::size_t)k, b.data());
        });
      }
      // scatter: this thread owns the global rows r with r % nth == tid. A block's functions come in runs of
      // consecutive global indices (whole shells): rs[r] = the first local index of run r (rs.back() = nb), each run
      // added as one contiguous (vectorised) piece of the row; the same additions as element by element
      for (std::size_t k = c0; k < c1; ++k) {
        if (!used[k - c0]) continue;
        const std::vector<std::size_t>& bf = *used[k - c0];
        const std::size_t nb = bf.size();
        rs.clear();
        for (std::size_t j = 0; j < nb; ++j)
          if (j == 0 || bf[j] != bf[j - 1] + 1) rs.push_back(j);
        rs.push_back(nb);
        for (int s = 0; s < ns; ++s)
          for (std::size_t i = 0, r0 = 0; i < nb; ++i) {
            while (rs[r0 + 1] <= i) ++r0;  // the run holding i
            if (bf[i] % nth != (std::size_t)tid) continue;
            double* row = &V[s](bf[i], 0);
            const double* src = &buf[k - c0][(s * nb + i) * nb];
            for (std::size_t r = r0; r + 1 < rs.size(); ++r) {
              const std::size_t a = std::max(rs[r], i), e = rs[r + 1];
              double* dst = row + bf[a];
#pragma omp simd
              for (std::size_t j = a; j < e; ++j) dst[j - a] += src[j];
            }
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

double XC::evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& Vxc, bool incremental, bool single, const Blend* blend) {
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
  const bool inc = I.incremental && incremental && Vold.size() == (std::size_t)ns && Vold[0].rows == n && I.bound <= (single ? kSingleCap : kIncCap) && (single || !I.Vref_single);
  const bool sp = single && !I.lapl;
  const double theta = single ? kSingleTheta : inc ? kIncTheta : 0;  // a full pass in double leaves nothing out

  // D[s] = L L^T of rank r (an SCF density: r = the occupied orbitals): a block's densities from L (densities_lr)
  // instead of phi D where that is the smaller product by kLrGain (the narrow products run slower per flop): LDA and
  // meta-GGA r against nb, GGA 2 r against nb. Not with the laplacian. lr: the factors; lr_r = the largest rank.
  constexpr double kLrGain = 1.25;
  const std::size_t rows_d = 1, rows_lr = deriv && fam != 2 ? 2 : 1;
  std::vector<Matrix> lr;
  std::size_t lr_r = 0;
  bool mixed = blend && !I.lapl && I.dens_D.size() == D.size() && I.dens.size() == nblk;
  for (int s = 0; mixed && s < ns; ++s) mixed = I.dens_D[s].a == (*blend->last)[s].a;
  const bool keep = !I.lapl && !(blend && blend->trial);
  if (keep) I.dens_D.clear(), I.dens.resize(nblk);  // not valid while it is written
  if (mixed) {
    lr = *blend->C;
    for (const Matrix& c : lr) lr_r = std::max(lr_r, c.cols);
  } else if (!I.lapl && I.low_rank_on) {
    std::size_t nbmax = 0;
    for (const auto& b : I.bfs) nbmax = std::max(nbmax, b.size());
    const std::size_t rcap = (std::size_t)(rows_d * nbmax / (kLrGain * rows_lr));
    lr.resize(ns);
    for (int s = 0; s < ns && !lr.empty(); ++s) {
      bool zero = false;
      const std::size_t r = low_rank_factor(D[s], rcap, lr[s], zero);
      if (r == 0 && !zero) lr.clear();
      lr_r = std::max(lr_r, r);
    }
  }
  I.low_rank_used = lr.empty() ? 0 : lr_r;
  Vxc = over_blocks(I.blockbuf, I.bfs, I.chunk_end, n, ns, I.threads, [&](int tid, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, lap, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau,
        vlapl, gv, z1, vr1, vs1, vl1, vt1;
    thread_local std::vector<std::size_t> sel;  // the kept functions, local indices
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
    const bool use_lr = !lr.empty() && kLrGain * rows_lr * lr_r < rows_d * nb;
    double rmax = use_lr ? densities_lr(B, lr, pol ? 1.0 : 2.0, fam == 2, Dl, X, rho, grad, tau)
                         : densities(B, D, pol ? 1.0 : 2.0, fam == 2, Dl, X, rho, grad, tau, I.lapl ? &lap : nullptr);
    std::vector<double>* const dv[3] = {&rho, &grad, &tau};
    if (mixed && use_lr) {  // D = (1 - mix) C C^T + mix last
      const double* old = I.dens[k].data();
      for (std::vector<double>* v : dv)
        for (double& x : *v) x = (1 - blend->mix) * x + blend->mix * *old++;
      rmax = 0;
      for (std::size_t p = 0; p < np; ++p) rmax = std::max(rmax, pol ? rho[p] + rho[np + p] : rho[p]);
    }
    if (keep) {
      I.dens[k].clear();
      for (const std::vector<double>* v : dv) I.dens[k].insert(I.dens[k].end(), v->begin(), v->end());
    }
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
    // sum and maximum over the points of u_p = w_p (|vrho| + 2 |g|_1 + 1.5 |vtau| + 8 |vlapl|) (largest spin; the factors are
    // those of potential()): with b_m(p) = the largest |AO value or derivative| of function m at p,
    //   sum_p |terms of V_mn| <= sum_p u_p b_m b_n <= q_m q_n, q_m^2 = sum_p u_p b_m(p)^2 (Cauchy-Schwarz)
    //   <= min(sum_p u_p max_p b_m^2, max_p u_p sum_p b_m^2) (Hoelder);
    // the two b profiles are kept per block, so a pass does not read the AO values for the bound
    double usum = 0, umax = 0;
    const auto weigh = [&] {
      usum = umax = 0;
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
    };
    const auto q2 = [&](std::size_t j) { return std::min(usum * I.bprof[k][j], umax * I.bprof[k][nb + j]); };
    const std::vector<std::size_t>* out = &I.bfs[k];
    std::vector<double>* Rp = I.incremental ? &I.vref[k] : nullptr;
    if (Rp) {
      std::vector<double>& R = *Rp;
      if (!inc) R.assign(nv * np, 0.0);
      // the change of the potential since vref (a full pass: since zero), and the bound q_m q_n on what it adds to block k's Vxc
      for (std::size_t q = 0, at = 0; q < 4; at += vlen[q++])
        for (std::size_t i = 0; i < vlen[q]; ++i) vq[q][i] -= R[at + i];
      weigh();
      std::vector<double>& qm = I.drop[k];
      qm.resize(nb);
      double Q = 0;
      for (std::size_t j = 0; j < nb; ++j) qm[j] = std::sqrt(q2(j)), Q = std::max(Q, qm[j]);
      std::vector<std::size_t>& kept = I.sub_bf[k];
      kept.clear();
      for (std::size_t j = 0; j < nb; ++j)
        if (qm[j] * Q > theta) kept.push_back(j);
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
      if (kept.size() < nb) {  // potential() of the subset; the returned list names the global functions
        sel.assign(kept.begin(), kept.end());
        for (std::size_t& j : kept) j = I.bfs[k][j];
        out = &kept;
      }
    }
    const std::vector<std::size_t>* const ps = out != &I.bfs[k] ? &sel : nullptr;
    const double *const vt = fam == 2 ? vtau.data() : nullptr, *const vl = I.lapl ? vlapl.data() : nullptr;
    bool low = sp && I.incremental;  // the b profiles are kept then
    for (std::size_t j = 0; low && j < nb; ++j) low = q2(j) < kSingleMax;
    if (low) potential<float>(B, ns, vrho.data(), gv.data(), vt, vl, Vb, ps);
    else potential(B, ns, vrho.data(), gv.data(), vt, vl, Vb, ps);
    const auto c4 = clk::now();
    cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, c2), cpu[tid][2] += secs(c2, c3), cpu[tid][3] += secs(c3, c4);
    return out;
  });
  report_cpu(cpu);
  if (keep) I.dens_D = D;
  if (!inc) I.err_acc.assign(n, 0.0);
  if (I.incremental) {
    // Vxc = Vref + the change; the left-out parts: an element (m, n) is off by at most e_m + e_n
    std::vector<double> cur(n, 0.0);
    for (std::size_t k = 0; k < nblk; ++k)
      for (std::size_t j = 0; I.drop_kind[k] && j < I.bfs[k].size(); ++j)
        (I.drop_kind[k] == 1 ? I.err_acc : cur)[I.bfs[k][j]] += I.drop[k][j];
    double m = 0;
    for (std::size_t j = 0; j < n; ++j) m = std::max(m, I.err_acc[j] + cur[j]);
    I.bound = 2 * m;
    for (int s = 0; inc && s < ns; ++s) la::axpy(Vxc[s], 1.0, Vold[s]);
  } else
    I.bound = 0;
  if (I.incremental) I.Vref = Vxc, I.Vref_single = single;
  double E = 0, N = 0;
  for (std::size_t k = 0; k < nblk; ++k) E += Eb[k], N += Nb[k];
  impl_->nelec = N;
  I.e_nl = 0;
  if (I.f.vv10_b != 0) {
    // near the density of the last pass its potential is kept, with the energy to first order (its derivative)
    double move = incremental && I.nl_D.size() == D.size() && (single || !I.nl_single) ? 0.0 : 1.0;
    for (int s = 0; s < ns && move < 1; ++s)
      for (std::size_t i = 0; i < D[s].a.size(); ++i) move = std::max(move, std::abs(D[s].a[i] - I.nl_D[s].a[i]));
    if (!(move <= kNlKeep)) I.nl_E = I.nl_evaluate(D, I.nl_V, single), I.nl_D = D, I.nl_single = single;
    I.e_nl = I.nl_E;
    for (int s = 0; s < ns; ++s) {
      la::axpy(Vxc[s], 1.0, I.nl_V[s]);
      I.e_nl += (pol ? 1 : 2) * (la::dot(D[s], I.nl_V[s]) - la::dot(I.nl_D[s], I.nl_V[s]));
    }
    E += I.e_nl;
  }
  return E;
}

std::vector<double> XC::gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if (ns != 1 && ns != 2) throw std::invalid_argument("XC::gradient: one or two spin densities");
  const bool pol = ns == 2, lap = I.lapl;
  // one derivative more than the energy: d/dR of chi (LDA), of grad chi (GGA, meta-GGA), of lap chi (bite's order 3)
  const int fam = I.f.family, deriv = I.deriv, order = lap ? 3 : deriv + 1, nc2 = bite::ao_ncomp(order);
  const int nsig = pol ? 3 : 1;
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
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<double> ao, Dl, X, rho, grad, tau, rin, sigma, tin, lapl, zk, vrho, vsigma, vtau, gv, z1, vr1, vs1, vl1, vt1, fj,
        lao, lp, vlapl;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t kk = 0; kk < (std::ptrdiff_t)nblk; ++kk)
      ex.run([&] {
        const std::size_t k = (std::size_t)kk, p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
        if (nb == 0) return;
        ao.resize(nc2 * np * nb);
        bite::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], order, ao.data());
        Block B{ao.data(), np, nb, I.bfs[k], &G.w[p0], deriv, lap};
        if (lap) {  // lap chi = xx + yy + zz; lap d_x chi = xxx + xyy + xzz, d_y: xxy + yyy + yzz, d_z: xxz + yyz + zzz
          static constexpr int terms[4][3] = {{4, 7, 9}, {10, 13, 15}, {11, 16, 18}, {12, 17, 19}};
          const std::size_t n = np * nb;
          lao.resize(4 * n);
          for (int c = 0; c < 4; ++c) {
            const double *a = B.phi(terms[c][0]), *b = B.phi(terms[c][1]), *d = B.phi(terms[c][2]);
            double* o = &lao[c * n];
            for (std::size_t i = 0; i < n; ++i) o[i] = a[i] + b[i] + d[i];
          }
          B.lp = lao.data();
        }
        if (densities(B, D, fac, fam == 2, Dl, X, rho, grad, tau, lap ? &lp : nullptr) < cut) return;  // libxc: zeros
        libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
        zk.assign(np, 0.0), vrho.assign(ns * np, 0.0), vsigma.assign(nsig * np, 0.0), vtau.assign(ns * np, 0.0);
        lapl.assign(ns * np, 0.0), vl1.assign(ns * np, 0.0), vlapl.assign(lap ? ns * np : 0, 0.0);
        for (std::size_t p = 0; lap && p < np; ++p)
          for (int s = 0; s < ns; ++s) lapl[p * ns + s] = lp[s * np + p];  // libxc's layout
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
          // libxc writes vlapl only for the functionals that use the laplacian
          if (lap && ff == 2 && (fn.info->flags & XC_FLAGS_NEEDS_LAPLACIAN))
            for (std::size_t i = 0; i < ns * np; ++i) vlapl[i] += wq * vl1[i];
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
        pulay_block(B, D, fac, vrho.data(), gv.data(), fam == 2 ? vtau.data() : nullptr, bf_atom,
                    grid_response ? &G.atom[p0] : nullptr, &gb[k * 3 * na], Dl, X, fj, lap ? vlapl.data() : nullptr);
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  std::vector<double> out(3 * na, 0.0);
  for (std::size_t k = 0; k < nblk; ++k)
    for (std::size_t i = 0; i < 3 * na; ++i) out[i] += gb[k * 3 * na + i];
  if (grid_response) becke_weight_gradient(mol, G, eg, I.threads, out.data());
  if (I.f.vv10_b != 0) I.nl_gradient(mol, D, grid_response, bf_atom, out.data());
  return out;
}

// Second derivatives for the analytic Hessian (docs/hessian-analytic.md, "XC"). Unpolarised: rho = the total density,
// sigma = |grad rho|^2, f = the energy density per volume; phi^x = -d_x phi for a function on the displaced atom.
//   rho^x = -2 sum_{mu on A} d_x phi_mu (P phi)_mu,  grad rho^x likewise with one derivative more,  sigma^x = 2 grad rho . grad rho^x
//   E^xy = sum_p w [ f_rr rho^x rho^y + f_rs (rho^x sigma^y + sigma^x rho^y) + f_ss sigma^x sigma^y + 2 f_s grad rho^x . grad rho^y
//                    + f_r rho^xy + 2 f_s grad rho . grad rho^xy ]
//   V^x_mn = sum_p w [ (f_rr rho^x + f_rs sigma^x) phi_m phi_n + (2 (f_rs rho^x + f_ss sigma^x) grad rho + 2 f_s grad rho^x) . grad(phi_m phi_n)
//                      + f_r (phi_m phi_n)^x + 2 f_s grad rho . grad (phi_m phi_n)^x ]
// Meta-GGA (tau = 1/2 sum_mn P_mn grad phi_m . grad phi_n, without the laplacian): tau joins rho and sigma in the kernel
// (f_rt, f_st, f_tt), V gains f_t 1/2 grad phi_m . grad phi_n, and
//   tau^x = -sum_c sum_{mu on A} d_cx phi_mu (d_c phi P)_mu,
//   tau^xy = sum_c [ sum_{mu on A} d_cxy phi_mu (d_c phi P)_mu  (A = B)  +  sum_{mu on A, nu on B} P_mu,nu d_cx phi_mu d_cy phi_nu ],
//   E^xy += sum_p w [ f_rt (rho^x tau^y + tau^x rho^y) + f_st (sigma^x tau^y + tau^x sigma^y) + f_tt tau^x tau^y + f_t tau^xy ],
//   V^x_mn += sum_p w [ (f_rt rho^x + f_st sigma^x + f_tt tau^x) 1/2 grad phi_m . grad phi_n + f_t 1/2 (grad phi_m . grad phi_n)^x ]
//             + (f_rt tau^x phi_m phi_n + 2 f_st tau^x grad rho . grad(phi_m phi_n)).
void XC::hessian(const Molecule& mol, const Matrix& D, double budget_bytes, std::vector<double>& H, std::vector<Matrix>& Vx, bool grid_response) {
  Impl& I = *impl_;
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("XC::hessian: " + what); };
  if (I.f.vv10_b != 0) refuse("VV10 has no analytic second derivatives here");
  if (grid_response || I.f.laplacian) {  // laplacian: no fourth AO derivatives in bite: differences of the analytic first derivatives (AG1)
    hessian_displaced(mol, {D}, H, Vx, nullptr, I.f.laplacian ? 1e-4 : 4e-5, true);
    return;
  }
  // AO values to the third derivative: GGA (grad rho^xy on one function) and meta-GGA (tau^xy) need the same
  const int fam = I.f.family, order = std::min(fam + 2, 3), nc = bite::ao_ncomp(order);
  const bool mg = fam == 2;
  const Grid& G = I.grid;
  const std::size_t na = mol.atoms.size(), n3 = 3 * na, nblk = G.nblocks(), n = I.basis.nbf(), nn = n * n;
  if (H.size() != n3 * n3 || Vx.size() != n3) refuse("H is not 3N x 3N or Vx not 3N matrices");
  std::vector<int> bf_atom(n, -1);
  for (std::size_t i = 0; i < I.basis.nshell(); ++i) {
    const auto sh = I.basis.shell(i);
    if (sh.atom < 0 || sh.atom >= static_cast<int>(na)) refuse("basis shell " + std::to_string(i) + " carries no valid atom index");
    for (int j = 0; j < sh.nfunc; ++j) bf_atom[sh.offset + j] = sh.atom;
  }
  const auto& funcs = I.fun[0];
  const double cut = I.rho_zero[0];
  for (const auto& fn : funcs)
    if (!(fn.info->flags & XC_FLAGS_HAVE_FXC)) refuse("libxc has no second derivatives of this functional");
  int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  // per thread: the 3N derivative matrices, the three Y matrices and the Hessian
  const double per_thread = 8.0 * (static_cast<double>(n3 + 3) * nn + static_cast<double>(n3 * n3));
  if (per_thread > budget_bytes) refuse("the derivative matrices of one thread do not fit the memory budget");
  nt = std::max(1, std::min<int>(nt, static_cast<int>(budget_bytes / per_thread)));
  std::vector<std::vector<double>> accV(nt), accY(nt), accH(nt);
  static constexpr int sym2[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
  // xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz
  static constexpr int sym3[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}}, {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}}, {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    const int tid = omp_get_thread_num();
    std::vector<double> ao, Pl, PF, PG, PN, rho, grad, sigma, vr1, vs1, f1, f2, f3, wv, ws, wrr, wrs, wss, gx, qv, rx, grx, sx, e0, e1,
        Xm, Vl, Cx, Ex, Bx, Nxy, col;
    // meta-GGA: tau, libxc's tau derivatives (the laplacian ones are never read), w f_t, w f_rt, w f_st, w f_tt, tau^x,
    // the stacked second derivatives S_x = [d_xx phi; d_xy phi; d_xz phi] (3 np x nb) and W_x = w f_t S_x
    std::vector<double> tau, lap, vl1, vt1, f4, f5, f6, fl1, fl2, fl3, fl4, wt, wrt, wst, wtt, tx, e2, Sx, Wx, Xt;
    std::vector<std::vector<std::size_t>> members;
    std::vector<int> slots;
    ex.run([&] { accV[tid].assign(n3 * nn, 0.0), accY[tid].assign(3 * nn, 0.0), accH[tid].assign(n3 * n3, 0.0); });
    double* const Hl = accH[tid].data();
#pragma omp for schedule(static, 1)  // fixed block -> thread map: per-thread sums, same bits every run
    for (std::ptrdiff_t kk = 0; kk < static_cast<std::ptrdiff_t>(nblk); ++kk)
      ex.run([&] {
        const std::size_t k = static_cast<std::size_t>(kk), p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
        if (nb == 0) return;
        const std::vector<std::size_t>& bf = I.bfs[k];
        const int inp = static_cast<int>(np), inb = static_cast<int>(nb);
        ao.resize(nc * np * nb);
        bite::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], order, ao.data());
        const auto phi = [&](int c) { return ao.data() + static_cast<std::size_t>(c) * np * nb; };
        Pl.resize(nb * nb);
        for (std::size_t i = 0; i < nb; ++i)
          for (std::size_t j = 0; j < nb; ++j) Pl[i * nb + j] = 2 * D(bf[i], bf[j]);
        // PF = phi P, PG_c = d_c phi P; rho and its gradient
        PF.resize(np * nb), rho.assign(np, 0.0), grad.assign(3 * np, 0.0), sigma.assign(np, 0.0);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, inp, inb, inb, 1.0, phi(0), inb, Pl.data(), inb, 0.0, PF.data(), inb);
        double rmax = 0;
        for (std::size_t p = 0; p < np; ++p) {
          double r = 0;
          for (std::size_t j = 0; j < nb; ++j) r += PF[p * nb + j] * phi(0)[p * nb + j];
          rho[p] = r, rmax = std::max(rmax, r);
          for (int c = 0; fam && c < 3; ++c) {
            double g = 0;
            for (std::size_t j = 0; j < nb; ++j) g += PF[p * nb + j] * phi(1 + c)[p * nb + j];
            grad[c * np + p] = 2 * g, sigma[p] += 4 * g * g;
          }
        }
        if (rmax < cut) return;  // libxc returns zeros (exact)
        if (fam) {
          PG.resize(3 * np * nb);
          for (int c = 0; c < 3; ++c)
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, inp, inb, inb, 1.0, phi(1 + c), inb, Pl.data(), inb, 0.0,
                        PG.data() + c * np * nb, inb);
        }
        if (mg) {  // tau = 1/2 sum_c d_c phi P d_c phi
          tau.assign(np, 0.0);
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p) {
              double t = 0;
              for (std::size_t j = 0; j < nb; ++j) t += PG[(c * np + p) * nb + j] * phi(1 + c)[p * nb + j];
              tau[p] += 0.5 * t;
            }
          lap.assign(np, 0.0), vl1.resize(np), vt1.resize(np), f4.resize(np), f5.resize(np), f6.resize(np), fl1.resize(np),
              fl2.resize(np), fl3.resize(np), fl4.resize(np);
          wt.assign(np, 0.0), wrt.assign(np, 0.0), wst.assign(np, 0.0), wtt.assign(np, 0.0);
        }
        wv.assign(np, 0.0), ws.assign(np, 0.0), wrr.assign(np, 0.0), wrs.assign(np, 0.0), wss.assign(np, 0.0);
        vr1.resize(np), vs1.resize(np), f1.resize(np), f2.resize(np), f3.resize(np);
        for (std::size_t q = 0; q < funcs.size(); ++q) {
          const auto& fn = funcs[q];
          const double wq = I.f.weights[q];
          const int ff = family_of(fn.info->family);
          if (ff == 0) {
            xc_lda_vxc(&fn, np, rho.data(), vr1.data());
            xc_lda_fxc(&fn, np, rho.data(), f1.data());
          }
          if (ff == 1) xc_gga_vxc_fxc(&fn, np, rho.data(), sigma.data(), vr1.data(), vs1.data(), f1.data(), f2.data(), f3.data());
          if (ff == 2)
            xc_mgga_vxc_fxc(&fn, np, rho.data(), sigma.data(), lap.data(), tau.data(), vr1.data(), vs1.data(), vl1.data(), vt1.data(),
                            f1.data(), f2.data(), fl1.data(), f4.data(), f3.data(), fl2.data(), f5.data(), fl3.data(), fl4.data(),
                            f6.data());
          for (std::size_t p = 0; p < np; ++p) {
            wv[p] += wq * vr1[p], wrr[p] += wq * f1[p];
            if (ff >= 1) ws[p] += wq * vs1[p], wrs[p] += wq * f2[p], wss[p] += wq * f3[p];
            if (ff == 2) wt[p] += wq * vt1[p], wrt[p] += wq * f4[p], wst[p] += wq * f5[p], wtt[p] += wq * f6[p];
          }
        }
        for (std::size_t p = 0; p < np; ++p) {
          const double w = G.w[p0 + p];
          wv[p] *= w, ws[p] *= w, wrr[p] *= w, wrs[p] *= w, wss[p] *= w;
          if (mg) wt[p] *= w, wrt[p] *= w, wst[p] *= w, wtt[p] *= w;
        }
        if (fam) {
          PN.assign(np * nb, 0.0), gx.assign(3 * np * nb, 0.0), qv.assign(np * nb, 0.0);
          // PN = grad rho . (d phi P), q = grad rho . d phi, g^x = grad rho . d d_x phi
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p) {
              const double g = grad[c * np + p];
              for (std::size_t j = 0; j < nb; ++j) {
                PN[p * nb + j] += g * PG[(c * np + p) * nb + j];
                qv[p * nb + j] += g * phi(1 + c)[p * nb + j];
                for (int x = 0; x < 3; ++x) gx[(x * np + p) * nb + j] += g * phi(4 + sym2[c][x])[p * nb + j];
              }
            }
        }
        // the atoms with functions in this block
        slots.clear(), members.clear();
        for (std::size_t j = 0; j < nb; ++j) {
          const int a = bf_atom[bf[j]];
          std::size_t u = 0;
          while (u < slots.size() && slots[u] != a) ++u;
          if (u == slots.size()) slots.push_back(a), members.emplace_back();
          members[u].push_back(j);
        }
        const std::size_t nu = slots.size();
        // (i) rho^x, grad rho^x, sigma^x of every atom and direction
        rx.assign(nu * 3 * np, 0.0), grx.assign(nu * 9 * np, 0.0), sx.assign(nu * 3 * np, 0.0);
        for (std::size_t u = 0; u < nu; ++u)
          for (int x = 0; x < 3; ++x) {
            double* r = &rx[(u * 3 + x) * np];
            for (std::size_t p = 0; p < np; ++p) {
              double s = 0;
              for (std::size_t j : members[u]) s += phi(1 + x)[p * nb + j] * PF[p * nb + j];
              r[p] = -2 * s;
            }
            for (int c = 0; fam && c < 3; ++c) {
              double* g = &grx[((u * 3 + x) * 3 + c) * np];
              const double *d2 = phi(4 + sym2[c][x]), *pg = PG.data() + c * np * nb;
              for (std::size_t p = 0; p < np; ++p) {
                double s = 0;
                for (std::size_t j : members[u]) s += d2[p * nb + j] * PF[p * nb + j] + phi(1 + x)[p * nb + j] * pg[p * nb + j];
                g[p] = -2 * s;
                sx[(u * 3 + x) * np + p] += 2 * grad[c * np + p] * g[p];
              }
            }
          }
        // meta-GGA: S_x, W_x and tau^x = -sum_c sum_{mu on A} (S_x)_c,mu (PG_c)_mu
        const std::size_t snb = 3 * np * nb;
        if (mg) {
          Sx.resize(3 * snb), Wx.resize(3 * snb), tx.assign(nu * 3 * np, 0.0);
          for (int x = 0; x < 3; ++x)
            for (int c = 0; c < 3; ++c) {
              const double* d2 = phi(4 + sym2[c][x]);
              double *S = &Sx[x * snb + c * np * nb], *W = &Wx[x * snb + c * np * nb];
              for (std::size_t p = 0; p < np; ++p)
                for (std::size_t j = 0; j < nb; ++j) S[p * nb + j] = d2[p * nb + j], W[p * nb + j] = wt[p] * d2[p * nb + j];
            }
          for (std::size_t u = 0; u < nu; ++u)
            for (int x = 0; x < 3; ++x)
              for (int c = 0; c < 3; ++c) {
                const double *S = &Sx[x * snb + c * np * nb], *pg = PG.data() + c * np * nb;
                double* t = &tx[(u * 3 + x) * np];
                for (std::size_t p = 0; p < np; ++p) {
                  double s = 0;
                  for (std::size_t j : members[u]) s += S[p * nb + j] * pg[p * nb + j];
                  t[p] -= s;
                }
              }
          e2.resize(np), Xt.resize(snb);
        }
        // (ii) the kernel terms of E^xy, and (iii) the kernel part of V^x
        e0.resize(np), e1.resize(np), Xm.resize(np * nb), Vl.resize(nb * nb);
        for (std::size_t u = 0; u < nu; ++u)
          for (int x = 0; x < 3; ++x) {
            const std::size_t kx = 3 * static_cast<std::size_t>(slots[u]) + x;
            const double *r = &rx[(u * 3 + x) * np], *s = &sx[(u * 3 + x) * np];
            for (std::size_t p = 0; p < np; ++p) e0[p] = wrr[p] * r[p] + wrs[p] * s[p], e1[p] = wrs[p] * r[p] + wss[p] * s[p];
            if (mg) {  // e2 = the change of w f_t
              const double* t = &tx[(u * 3 + x) * np];
              for (std::size_t p = 0; p < np; ++p) {
                e2[p] = wrt[p] * r[p] + wst[p] * s[p] + wtt[p] * t[p];
                e0[p] += wrt[p] * t[p], e1[p] += wst[p] * t[p];
              }
            }
            for (std::size_t v = 0; v < nu; ++v)
              for (int y = 0; y < 3; ++y) {
                const double *r2 = &rx[(v * 3 + y) * np], *s2 = &sx[(v * 3 + y) * np];
                double h = 0;
                for (std::size_t p = 0; p < np; ++p) h += e0[p] * r2[p] + e1[p] * s2[p];
                if (mg) {
                  const double* t2 = &tx[(v * 3 + y) * np];
                  for (std::size_t p = 0; p < np; ++p) h += e2[p] * t2[p];
                }
                for (int c = 0; fam && c < 3; ++c) {
                  const double *g1 = &grx[((u * 3 + x) * 3 + c) * np], *g2 = &grx[((v * 3 + y) * 3 + c) * np];
                  for (std::size_t p = 0; p < np; ++p) h += 2 * ws[p] * g1[p] * g2[p];
                }
                Hl[kx * n3 + 3 * static_cast<std::size_t>(slots[v]) + y] += h;
              }
            // X = 1/2 e0 phi + sum_c (2 e1 grad_c rho + 2 ws grad_c rho^x) d_c phi;  V = X^T phi + phi^T X
            for (std::size_t p = 0; p < np; ++p) {
              double wc[3] = {0, 0, 0};
              for (int c = 0; fam && c < 3; ++c) wc[c] = 2 * e1[p] * grad[c * np + p] + 2 * ws[p] * grx[((u * 3 + x) * 3 + c) * np + p];
              for (std::size_t j = 0; j < nb; ++j) {
                double v = 0.5 * e0[p] * phi(0)[p * nb + j];
                for (int c = 0; fam && c < 3; ++c) v += wc[c] * phi(1 + c)[p * nb + j];
                Xm[p * nb + j] = v;
              }
            }
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Xm.data(), inb, phi(0), inb, 0.0, Vl.data(), inb);
            if (mg) {  // + X_t^T d phi with X_t = 1/4 e2 d phi (all three components in one product of 3 np rows)
              for (int c = 0; c < 3; ++c)
                for (std::size_t p = 0; p < np; ++p)
                  for (std::size_t j = 0; j < nb; ++j) Xt[(c * np + p) * nb + j] = 0.25 * e2[p] * phi(1 + c)[p * nb + j];
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 1.0, Xt.data(), inb, phi(1), inb, 1.0, Vl.data(), inb);
            }
            double* V = accV[tid].data() + kx * nn;
            for (std::size_t i = 0; i < nb; ++i)
              for (std::size_t j = 0; j < nb; ++j) V[bf[i] * n + bf[j]] += Vl[i * nb + j] + Vl[j * nb + i];
          }
        // (iv) Y^x_mn = sum_p [ (wv d_x phi_m + 2 ws g^x_m) phi_n + 2 ws d_x phi_m q_n ]: the AO-derivative part of V^x,
        // and (v) N^xy = (B^x)^T d_y phi, B^x = 1/2 wv d_x phi + 2 ws g^x, for the pair term of rho^xy and grad rho^xy.
        // Meta-GGA: Y^x += 1/2 W_x^T d phi, N^xy += 1/4 W_x^T S_y (the pair term of tau^xy; N^xy enters twice, as rho's)
        Cx.resize(np * nb), Ex.resize(np * nb), Bx.resize(3 * np * nb), Nxy.resize(nb * nb);
        for (int x = 0; x < 3; ++x) {
          for (std::size_t p = 0; p < np; ++p)
            for (std::size_t j = 0; j < nb; ++j) {
              const double a = phi(1 + x)[p * nb + j], g = fam ? 2 * ws[p] * gx[(x * np + p) * nb + j] : 0.0;
              Cx[p * nb + j] = wv[p] * a + g;
              Ex[p * nb + j] = 2 * ws[p] * a;
              Bx[(x * np + p) * nb + j] = 0.5 * wv[p] * a + g;
            }
          cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Cx.data(), inb, phi(0), inb, 0.0, Vl.data(), inb);
          if (fam)
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Ex.data(), inb, qv.data(), inb, 1.0, Vl.data(), inb);
          if (mg)
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 0.5, Wx.data() + x * snb, inb, phi(1), inb, 1.0,
                        Vl.data(), inb);
          double* Y = accY[tid].data() + x * nn;
          for (std::size_t i = 0; i < nb; ++i)
            for (std::size_t j = 0; j < nb; ++j) Y[bf[i] * n + bf[j]] += Vl[i * nb + j];
        }
        for (int x = 0; x < 3; ++x)
          for (int y = 0; y < 3; ++y) {
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Bx.data() + x * np * nb, inb, phi(1 + y), inb, 0.0,
                        Nxy.data(), inb);
            if (mg)
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 0.25, Wx.data() + x * snb, inb, Sx.data() + y * snb,
                          inb, 1.0, Nxy.data(), inb);
            for (std::size_t u = 0; u < nu; ++u)
              for (std::size_t v = 0; v < nu; ++v) {
                double s = 0;
                for (std::size_t i : members[u])
                  for (std::size_t j : members[v]) s += Pl[i * nb + j] * Nxy[i * nb + j];
                const std::size_t kx = 3 * static_cast<std::size_t>(slots[u]) + x, ky = 3 * static_cast<std::size_t>(slots[v]) + y;
                Hl[kx * n3 + ky] += 2 * s, Hl[ky * n3 + kx] += 2 * s;
              }
          }
        // (vi) both derivatives on one function: 2 wv d_xy phi (P phi) + 4 ws (grad rho . d d_xy phi (P phi) + d_xy phi PN)
        for (std::size_t u = 0; u < nu; ++u)
          for (int x = 0; x < 3; ++x)
            for (int y = 0; y < 3; ++y) {
              const double* d2 = phi(4 + sym2[x][y]);
              double h = 0;
              for (std::size_t p = 0; p < np; ++p) {
                double s1 = 0, s2 = 0, s3 = 0;
                for (std::size_t j : members[u]) {
                  s1 += d2[p * nb + j] * PF[p * nb + j];
                  if (fam) {
                    s2 += d2[p * nb + j] * PN[p * nb + j];
                    double t3 = 0;
                    for (int c = 0; c < 3; ++c) t3 += grad[c * np + p] * phi(10 + sym3[c][x][y])[p * nb + j];
                    s3 += t3 * PF[p * nb + j];
                  }
                }
                h += 2 * wv[p] * s1 + 4 * ws[p] * (s2 + s3);
                if (mg) {  // f_t sum_c d_cxy phi (PG_c)
                  double s4 = 0;
                  for (int c = 0; c < 3; ++c) {
                    const double *d3 = phi(10 + sym3[c][x][y]), *pg = PG.data() + c * np * nb;
                    for (std::size_t j : members[u]) s4 += d3[p * nb + j] * pg[p * nb + j];
                  }
                  h += wt[p] * s4;
                }
              }
              const std::size_t ka = 3 * static_cast<std::size_t>(slots[u]);
              Hl[(ka + x) * n3 + ka + y] += h;
            }
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  while (nt > 1 && accH[nt - 1].empty()) --nt;  // a smaller team than nt (nested call, OMP_THREAD_LIMIT, OMP_DYNAMIC)
  for (int t = 0; t < nt; ++t) {
    for (std::size_t i = 0; i < n3 * n3; ++i) H[i] += accH[t][i];
    for (std::size_t k = 0; k < n3; ++k)
      for (std::size_t i = 0; i < nn; ++i) Vx[k].a[i] += accV[t][k * nn + i];
  }
  // the AO-derivative part: V^x_mn -= [m on A] Y^x_mn + [n on A] Y^x_nm
  for (int x = 0; x < 3; ++x) {
    std::vector<double> Y(nn, 0.0);
    for (int t = 0; t < nt; ++t)
      for (std::size_t i = 0; i < nn; ++i) Y[i] += accY[t][x * nn + i];
    for (std::size_t m = 0; m < n; ++m) {
      Matrix& V = Vx[3 * static_cast<std::size_t>(bf_atom[m]) + x];
      for (std::size_t l = 0; l < n; ++l) V(m, l) -= Y[m * n + l], V(l, m) -= Y[m * n + l];
    }
  }
}

// The second derivatives of hessian() / hessian_unrestricted() by differences of analytic first derivatives, with the
// density matrices fixed. grid_response false: only the shells of atom B move (by +-h, +-2h along y), the grid stays,
// and gradient(mol, D, false) (dE_xc/dR_A at fixed D and grid) and evaluate(D) (Vxc) give
//   E^{Ax,By} = d g_Ax / d h (symmetrised),  V^{By} = d Vxc / d h  (five-point differences),
// the fixed-grid quantities of hessian(). grid_response true: atom B moves with its shells and its grid points (a grid
// built for the displaced molecule, Becke weights included) and g is gradient(md, D, true): the derivatives of the
// quadrature that moves with the atoms, as differences of SCF gradients see them.
// Laplacian meta-GGAs need d^2/dR^2 of lap phi, fourth AO derivatives that bite does not evaluate (it stops at the third,
// which the analytic first derivatives use), and their fixed-grid Hessian is far from the moving-grid one (water
// r2SCAN-L def2-SVP grid 3: translation sums 1.3 Eh/bohr^2, bend 1635 against 1601 cm^-1 of differences of the SCF
// gradients), so hessian() takes grid_response true for them. The response (CPHF) part of these functionals is
// XC::response's central difference of evaluate along the trial density on the reference grid, as before.
void XC::hessian_displaced(const Molecule& mol, const std::vector<Matrix>& D, std::vector<double>& H, std::vector<Matrix>& Vxa,
                           std::vector<Matrix>* Vxb, double step, bool grid_response) {
  Impl& I = *impl_;
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("XC::hessian_displaced: " + what); };
  const std::size_t ns = D.size(), na = mol.atoms.size(), n3 = 3 * na, n = I.basis.nbf();
  if (ns != 1 && ns != 2) refuse("one or two spin densities");
  if ((ns == 2) != (Vxb != nullptr)) refuse("Vxb is given exactly for two spin densities");
  if (I.f.vv10_b != 0) refuse("VV10 is not covered");
  if (!(step > 0)) refuse("step must be > 0");
  if (H.size() != n3 * n3 || Vxa.size() != n3 || (Vxb && Vxb->size() != n3)) refuse("H is not 3N x 3N or Vx not 3N matrices");
  for (std::size_t s = 0; s < ns; ++s)
    if (D[s].rows != n || D[s].cols != n) refuse("a density matrix does not match the basis");
  for (std::size_t i = 0; i < I.basis.nshell(); ++i)
    if (I.basis.shell(i).atom < 0 || I.basis.shell(i).atom >= static_cast<int>(na))
      refuse("basis shell " + std::to_string(i) + " carries no valid atom index");
  const bite::Basis base = I.basis;
  const std::vector<bite::Shell> in(base.input_shells().begin(), base.input_shells().end());
  const bool cache_off = I.cache_off;
  const double nelec = I.nelec, e_nl = I.e_nl;
  std::vector<double> Hd(n3 * n3, 0.0);
  // the passes are independent: one thread each, 12 natom of them, scale better than threads inside passes of 10 ms. Every
  // element is written by one task, so the result does not depend on the schedule
  const int nt = I.threads > 0 ? I.threads : omp_get_max_threads(), tasks = static_cast<int>(n3);
  const bool outer = grid_response && tasks >= nt;
  const int npt = step < 5e-5 ? 2 : 4;  // the grid moves with the functions: two points at 4e-5 have no visible step error, and rounding / step is a quarter of that at 1e-5
  const auto moved = [&](std::size_t ky, int inner) {
    static constexpr double kOff[4] = {1, -1, 2, -2};
    std::vector<double> g[4];
    std::vector<Matrix> V[4];
    for (int k = 0; k < npt; ++k) {
      std::vector<bite::Shell> sh = in;
      for (bite::Shell& s : sh)
        if (s.atom == static_cast<int>(ky / 3)) s.center[ky % 3] += kOff[k] * step;
      const bite::Basis bd(std::move(sh), base.angular(), base.normalization());
      Molecule md = mol;
      md.atoms[ky / 3].position[ky % 3] += kOff[k] * step;
      XC t(md, bd, I.method, I.level, inner, 0, I.radial_points, I.nl_level, false, ns == 2, I.prune);
      g[k] = t.gradient(md, D, true);
      t.evaluate(D, V[k]);
    }
    const auto d5 = [&](double p1, double m1, double p2, double m2) { return (8 * (p1 - m1) - (p2 - m2)) / (12 * step); };
    for (std::size_t kx = 0; kx < n3; ++kx)
      Hd[kx * n3 + ky] = npt == 2 ? (g[0][kx] - g[1][kx]) / (2 * step) : d5(g[0][kx], g[1][kx], g[2][kx], g[3][kx]);
    for (std::size_t s = 0; s < ns; ++s) {
      Matrix& out = s ? (*Vxb)[ky] : Vxa[ky];
      if (npt == 2)
        for (std::size_t i = 0; i < out.a.size(); ++i) out.a[i] += (V[0][s].a[i] - V[1][s].a[i]) / (2 * step);
      else
        for (std::size_t i = 0; i < out.a.size(); ++i) out.a[i] += d5(V[0][s].a[i], V[1][s].a[i], V[2][s].a[i], V[3][s].a[i]);
    }
  };
  if (grid_response) {
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic) num_threads(outer ? nt : 1)
    for (int ky = 0; ky < tasks; ++ky) {
      try {
        moved(static_cast<std::size_t>(ky), outer ? 1 : nt);
      } catch (...) {
#pragma omp critical(dusk_hessian_displaced)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < n3; ++j) H[i * n3 + j] += 0.5 * (Hd[i * n3 + j] + Hd[j * n3 + i]);
    return;
  }
  const auto restore = [&] {
    I.basis = base, I.cache_off = cache_off;
    I.nelec = nelec, I.e_nl = e_nl;
  };
  try {
    I.cache_off = true;  // the cached AO values belong to the undisplaced shells
    for (std::size_t a = 0; a < na; ++a) {
      bool has = false;
      for (const bite::Shell& sh : in) has = has || sh.atom == static_cast<int>(a);
      if (!has) continue;  // no functions on the atom and a fixed grid: no explicit term
      for (int y = 0; y < 3; ++y) {
        // five-point stencil: f' = [8 (f(h) - f(-h)) - (f(2h) - f(-2h))] / 12h + O(h^4); the tight core functions make the
        // O(h^2) error of the three-point one large (water def2-SVP SCAN-L: 8e-4 at h = 1e-4, TPSS 9e-4 on the oxygen)
        static constexpr double kOff[4] = {1, -1, 2, -2};
        std::vector<double> g[4];
        std::vector<Matrix> V[4];
        for (int k = 0; k < 4; ++k) {
          std::vector<bite::Shell> sh = in;
          for (bite::Shell& s : sh)
            if (s.atom == static_cast<int>(a)) s.center[y] += kOff[k] * step;
          bite::Basis bd(std::move(sh), base.angular(), base.normalization());
          I.basis = std::move(bd);
          g[k] = gradient(mol, D, false);
          evaluate(D, V[k]);
        }
        const std::size_t ky = 3 * a + y;
        const auto d5 = [&](double p1, double m1, double p2, double m2) { return (8 * (p1 - m1) - (p2 - m2)) / (12 * step); };
        for (std::size_t kx = 0; kx < n3; ++kx) Hd[kx * n3 + ky] = d5(g[0][kx], g[1][kx], g[2][kx], g[3][kx]);
        for (std::size_t s = 0; s < ns; ++s) {
          Matrix& out = s ? (*Vxb)[ky] : Vxa[ky];
          for (std::size_t i = 0; i < out.a.size(); ++i) out.a[i] += d5(V[0][s].a[i], V[1][s].a[i], V[2][s].a[i], V[3][s].a[i]);
        }
      }
    }
  } catch (...) {
    restore();
    throw;
  }
  restore();
  std::vector<Matrix> V0;
  evaluate(D, V0);  // a full pass at the undisplaced shells: the incremental state (Vref) is that of D again
  I.nelec = nelec, I.e_nl = e_nl;
  for (std::size_t i = 0; i < n3; ++i)
    for (std::size_t j = 0; j < n3; ++j) H[i * n3 + j] += 0.5 * (Hd[i * n3 + j] + Hd[j * n3 + i]);
}

void XC::hessian_unrestricted(const Molecule& mol, const Matrix& Da, const Matrix& Db, double budget_bytes, std::vector<double>& H,
                              std::vector<Matrix>& Vxa, std::vector<Matrix>& Vxb, bool grid_response) {
  // The spin-polarised form of hessian() (docs/hessian-analytic.md, "XC"): u in {rho_a, rho_b, s_aa, s_ab, s_bb},
  //   E^xy = sum_p w [ sum_uv f_uv u^x v^y + 2 f_saa gr_a^x . gr_a^y + f_sab (gr_a^x . gr_b^y + gr_b^x . gr_a^y)
  //                    + 2 f_sbb gr_b^x . gr_b^y + sum_s (f_rs rho_s^xy + g_s . grad rho_s^xy) ],
  // g_s = 2 f_sss grad rho_s + f_sab grad rho_t (the gradient weight of V_s); V_s^x as hessian() per spin with the
  // spin's kernel A_u^x = sum_v f_uv v^x and the change of g_s.
  // Meta-GGA: u also in {tau_a, tau_b}; tau_s^x, tau_s^xy, the tau terms of E^xy and V_s^x as hessian() with P_s
  // (f_t -> the spin's vtau, the change of w f_t_s -> At_s = sum_v f_{t_s v} v^x).
  Impl& I = *impl_;
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("XC::hessian_unrestricted: " + what); };
  if (I.f.vv10_b != 0) refuse("VV10 has no analytic second derivatives here");
  if (grid_response || I.f.laplacian) {  // as in hessian()
    hessian_displaced(mol, {Da, Db}, H, Vxa, &Vxb, I.f.laplacian ? 1e-4 : 4e-5, true);
    return;
  }
  const int fam = I.f.family, order = std::min(fam + 2, 3), nc = bite::ao_ncomp(order);
  const bool mg = fam == 2;
  const Grid& G = I.grid;
  const std::size_t na = mol.atoms.size(), n3 = 3 * na, nblk = G.nblocks(), n = I.basis.nbf(), nn = n * n;
  if (H.size() != n3 * n3 || Vxa.size() != n3 || Vxb.size() != n3) refuse("H is not 3N x 3N or Vx not 3N matrices per spin");
  std::vector<int> bf_atom(n, -1);
  for (std::size_t i = 0; i < I.basis.nshell(); ++i) {
    const auto sh = I.basis.shell(i);
    if (sh.atom < 0 || sh.atom >= static_cast<int>(na)) refuse("basis shell " + std::to_string(i) + " carries no valid atom index");
    for (int j = 0; j < sh.nfunc; ++j) bf_atom[sh.offset + j] = sh.atom;
  }
  const auto& funcs = I.fun[1];
  const double cut = I.rho_zero[1];
  for (const auto& fn : funcs)
    if (!(fn.info->flags & XC_FLAGS_HAVE_FXC)) refuse("libxc has no second derivatives of this functional");
  int nt = I.threads > 0 ? I.threads : omp_get_max_threads();
  // per thread: the 2 x 3N derivative matrices, the 2 x 3 Y matrices and the Hessian
  const double per_thread = 8.0 * (static_cast<double>(2 * n3 + 6) * nn + static_cast<double>(n3 * n3));
  if (per_thread > budget_bytes) refuse("the derivative matrices of one thread do not fit the memory budget");
  nt = std::max(1, std::min<int>(nt, static_cast<int>(budget_bytes / per_thread)));
  std::vector<std::vector<double>> accV(nt), accY(nt), accH(nt);
  static constexpr int sym2[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
  static constexpr int sym3[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}}, {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}}, {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};
  // libxc's polarised second derivatives: v2rho2 (aa, ab, bb), v2rhosigma [rho_s][sigma_k], v2sigma2 (k <= l)
  static constexpr int rr2[2][2] = {{0, 1}, {1, 2}};
  static constexpr int ss2[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
  const Matrix* const Dm[2] = {&Da, &Db};
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    const int tid = omp_get_thread_num();
    std::vector<double> ao, Pl[2], PF[2], PG[2], PN[2], qv[2], gx[2], rho[2], grad[2], rin, sig, vr1, vs1, f1, f2, f3, vr[2], vs, frr, frs, fss,
        gw[2], rx[2], grx[2], sx, Ar[2], As, dg, Xm, Vl, Cx, Bx, Nxy;
    // meta-GGA: tau_s, libxc's tau derivatives (w vtau_s, w v2rhotau [2 s + t], w v2sigmatau [2 k + t], w v2tau2 packed;
    // the laplacian ones are never read), tau_s^x, At_s, S_x and W_x = w vtau_s S_x as in hessian()
    std::vector<double> tau[2], tin, lap, vl1, vt1, f4, f5, f6, fl1, fl2, fl3, fl4, vt[2], frt, fst, ftt, tx[2], At[2], Sx, Wx, Xt;
    std::vector<std::vector<std::size_t>> members;
    std::vector<int> slots;
    ex.run([&] { accV[tid].assign(2 * n3 * nn, 0.0), accY[tid].assign(6 * nn, 0.0), accH[tid].assign(n3 * n3, 0.0); });
    double* const Hl = accH[tid].data();
#pragma omp for schedule(static, 1)  // fixed block -> thread map: per-thread sums, same bits every run
    for (std::ptrdiff_t kk = 0; kk < static_cast<std::ptrdiff_t>(nblk); ++kk)
      ex.run([&] {
        const std::size_t k = static_cast<std::size_t>(kk), p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
        if (nb == 0) return;
        const std::vector<std::size_t>& bf = I.bfs[k];
        const int inp = static_cast<int>(np), inb = static_cast<int>(nb);
        ao.resize(nc * np * nb);
        bite::ao_values(I.basis, I.shells[k], np, &G.xyz[3 * p0], order, ao.data());
        const auto phi = [&](int c) { return ao.data() + static_cast<std::size_t>(c) * np * nb; };
        double rmax = 0;
        for (int s = 0; s < 2; ++s) {
          Pl[s].resize(nb * nb);
          for (std::size_t i = 0; i < nb; ++i)
            for (std::size_t j = 0; j < nb; ++j) Pl[s][i * nb + j] = (*Dm[s])(bf[i], bf[j]);
          PF[s].resize(np * nb), rho[s].assign(np, 0.0), grad[s].assign(3 * np, 0.0);
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, inp, inb, inb, 1.0, phi(0), inb, Pl[s].data(), inb, 0.0, PF[s].data(), inb);
          for (std::size_t p = 0; p < np; ++p) {
            double r = 0;
            for (std::size_t j = 0; j < nb; ++j) r += PF[s][p * nb + j] * phi(0)[p * nb + j];
            rho[s][p] = r;
            for (int c = 0; fam && c < 3; ++c) {
              double g = 0;
              for (std::size_t j = 0; j < nb; ++j) g += PF[s][p * nb + j] * phi(1 + c)[p * nb + j];
              grad[s][c * np + p] = 2 * g;
            }
          }
        }
        for (std::size_t p = 0; p < np; ++p) rmax = std::max(rmax, rho[0][p] + rho[1][p]);
        if (rmax < cut) return;  // libxc returns zeros (exact)
        // PG_s = d phi P_s; meta-GGA: tau_s = 1/2 sum_c d_c phi P_s d_c phi
        for (int s = 0; s < 2 && fam; ++s) {
          PG[s].resize(3 * np * nb);
          for (int c = 0; c < 3; ++c)
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, inp, inb, inb, 1.0, phi(1 + c), inb, Pl[s].data(), inb, 0.0,
                        PG[s].data() + c * np * nb, inb);
          if (!mg) continue;
          tau[s].assign(np, 0.0);
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p) {
              double t = 0;
              for (std::size_t j = 0; j < nb; ++j) t += PG[s][(c * np + p) * nb + j] * phi(1 + c)[p * nb + j];
              tau[s][p] += 0.5 * t;
            }
        }
        // libxc input (interleaved spins) and the weighted derivatives
        rin.resize(2 * np), sig.assign(3 * np, 0.0);
        for (std::size_t p = 0; p < np; ++p) {
          rin[2 * p] = rho[0][p], rin[2 * p + 1] = rho[1][p];
          for (int c = 0; fam && c < 3; ++c) {
            const double ga = grad[0][c * np + p], gb = grad[1][c * np + p];
            sig[3 * p] += ga * ga, sig[3 * p + 1] += ga * gb, sig[3 * p + 2] += gb * gb;
          }
        }
        vr[0].assign(np, 0.0), vr[1].assign(np, 0.0), vs.assign(3 * np, 0.0), frr.assign(3 * np, 0.0), frs.assign(6 * np, 0.0),
            fss.assign(6 * np, 0.0);
        vr1.resize(2 * np), vs1.resize(3 * np), f1.resize(3 * np), f2.resize(6 * np), f3.resize(6 * np);
        if (mg) {
          tin.resize(2 * np);
          for (std::size_t p = 0; p < np; ++p) tin[2 * p] = tau[0][p], tin[2 * p + 1] = tau[1][p];
          lap.assign(2 * np, 0.0), vl1.resize(2 * np), vt1.resize(2 * np), f4.resize(4 * np), f5.resize(6 * np), f6.resize(3 * np),
              fl1.resize(4 * np), fl2.resize(6 * np), fl3.resize(3 * np), fl4.resize(4 * np);
          vt[0].assign(np, 0.0), vt[1].assign(np, 0.0), frt.assign(4 * np, 0.0), fst.assign(6 * np, 0.0), ftt.assign(3 * np, 0.0);
        }
        for (std::size_t q = 0; q < funcs.size(); ++q) {
          const auto& fn = funcs[q];
          const double wq = I.f.weights[q];
          const int ff = family_of(fn.info->family);
          if (ff == 0) {
            xc_lda_vxc(&fn, np, rin.data(), vr1.data());
            xc_lda_fxc(&fn, np, rin.data(), f1.data());
          }
          if (ff == 1) xc_gga_vxc_fxc(&fn, np, rin.data(), sig.data(), vr1.data(), vs1.data(), f1.data(), f2.data(), f3.data());
          if (ff == 2)
            xc_mgga_vxc_fxc(&fn, np, rin.data(), sig.data(), lap.data(), tin.data(), vr1.data(), vs1.data(), vl1.data(), vt1.data(),
                            f1.data(), f2.data(), fl1.data(), f4.data(), f3.data(), fl2.data(), f5.data(), fl3.data(), fl4.data(),
                            f6.data());
          for (std::size_t p = 0; p < np; ++p) {
            for (int s = 0; s < 2; ++s) vr[s][p] += wq * vr1[2 * p + s];
            for (int i = 0; i < 3; ++i) frr[i * np + p] += wq * f1[3 * p + i];
            if (ff >= 1) {
              for (int i = 0; i < 3; ++i) vs[i * np + p] += wq * vs1[3 * p + i];
              for (int i = 0; i < 6; ++i) frs[i * np + p] += wq * f2[6 * p + i], fss[i * np + p] += wq * f3[6 * p + i];
            }
            if (ff == 2) {
              for (int s = 0; s < 2; ++s) vt[s][p] += wq * vt1[2 * p + s];
              for (int i = 0; i < 4; ++i) frt[i * np + p] += wq * f4[4 * p + i];
              for (int i = 0; i < 6; ++i) fst[i * np + p] += wq * f5[6 * p + i];
              for (int i = 0; i < 3; ++i) ftt[i * np + p] += wq * f6[3 * p + i];
            }
          }
        }
        for (std::size_t p = 0; p < np; ++p) {
          const double w = G.w[p0 + p];
          vr[0][p] *= w, vr[1][p] *= w;
          for (int i = 0; i < 3; ++i) vs[i * np + p] *= w, frr[i * np + p] *= w;
          for (int i = 0; i < 6; ++i) frs[i * np + p] *= w, fss[i * np + p] *= w;
          if (mg) {
            vt[0][p] *= w, vt[1][p] *= w;
            for (int i = 0; i < 4; ++i) frt[i * np + p] *= w;
            for (int i = 0; i < 6; ++i) fst[i * np + p] *= w;
            for (int i = 0; i < 3; ++i) ftt[i * np + p] *= w;
          }
        }
        // g_s = 2 vs_ss grad rho_s + vs_ab grad rho_t; PN_s = g_s . PG_s, q_s = g_s . d phi, gx_s = g_s . d d_x phi
        for (int s = 0; s < 2 && fam; ++s) {
          const int t = 1 - s;
          gw[s].resize(3 * np);
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p)
              gw[s][c * np + p] = 2 * vs[(2 * s) * np + p] * grad[s][c * np + p] + vs[np + p] * grad[t][c * np + p];
          PN[s].assign(np * nb, 0.0), gx[s].assign(3 * np * nb, 0.0), qv[s].assign(np * nb, 0.0);
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p) {
              const double g = gw[s][c * np + p];
              for (std::size_t j = 0; j < nb; ++j) {
                PN[s][p * nb + j] += g * PG[s][(c * np + p) * nb + j];
                qv[s][p * nb + j] += g * phi(1 + c)[p * nb + j];
                for (int x = 0; x < 3; ++x) gx[s][(x * np + p) * nb + j] += g * phi(4 + sym2[c][x])[p * nb + j];
              }
            }
        }
        // the atoms with functions in this block
        slots.clear(), members.clear();
        for (std::size_t j = 0; j < nb; ++j) {
          const int a = bf_atom[bf[j]];
          std::size_t u = 0;
          while (u < slots.size() && slots[u] != a) ++u;
          if (u == slots.size()) slots.push_back(a), members.emplace_back();
          members[u].push_back(j);
        }
        const std::size_t nu = slots.size();
        // (i) rho_s^x, grad rho_s^x of every atom and direction; sigma_k^x (aa, ab, bb)
        for (int s = 0; s < 2; ++s) {
          rx[s].assign(nu * 3 * np, 0.0), grx[s].assign(nu * 9 * np, 0.0);
          for (std::size_t u = 0; u < nu; ++u)
            for (int x = 0; x < 3; ++x) {
              double* r = &rx[s][(u * 3 + x) * np];
              for (std::size_t p = 0; p < np; ++p) {
                double v = 0;
                for (std::size_t j : members[u]) v += phi(1 + x)[p * nb + j] * PF[s][p * nb + j];
                r[p] = -2 * v;
              }
              for (int c = 0; fam && c < 3; ++c) {
                double* g = &grx[s][((u * 3 + x) * 3 + c) * np];
                const double *d2 = phi(4 + sym2[c][x]), *pg = PG[s].data() + c * np * nb;
                for (std::size_t p = 0; p < np; ++p) {
                  double v = 0;
                  for (std::size_t j : members[u]) v += d2[p * nb + j] * PF[s][p * nb + j] + phi(1 + x)[p * nb + j] * pg[p * nb + j];
                  g[p] = -2 * v;
                }
              }
            }
        }
        sx.assign(nu * 3 * 3 * np, 0.0);  // [u][x][k][p]
        for (std::size_t ux = 0; ux < nu * 3 && fam; ++ux)
          for (int c = 0; c < 3; ++c)
            for (std::size_t p = 0; p < np; ++p) {
              const double ga = grad[0][c * np + p], gb = grad[1][c * np + p];
              const double xa = grx[0][(ux * 3 + c) * np + p], xb = grx[1][(ux * 3 + c) * np + p];
              sx[(ux * 3 + 0) * np + p] += 2 * ga * xa;
              sx[(ux * 3 + 1) * np + p] += xa * gb + ga * xb;
              sx[(ux * 3 + 2) * np + p] += 2 * gb * xb;
            }
        // meta-GGA: S_x and tau_s^x = -sum_c sum_{mu on A} (S_x)_c,mu (PG_s,c)_mu
        const std::size_t snb = 3 * np * nb;
        if (mg) {
          Sx.resize(3 * snb), Wx.resize(3 * snb), Xt.resize(snb), At[0].resize(np), At[1].resize(np);
          for (int x = 0; x < 3; ++x)
            for (int c = 0; c < 3; ++c) {
              const double* d2 = phi(4 + sym2[c][x]);
              std::copy(d2, d2 + np * nb, &Sx[x * snb + c * np * nb]);
            }
          for (int s = 0; s < 2; ++s) {
            tx[s].assign(nu * 3 * np, 0.0);
            for (std::size_t u = 0; u < nu; ++u)
              for (int x = 0; x < 3; ++x)
                for (int c = 0; c < 3; ++c) {
                  const double *S = &Sx[x * snb + c * np * nb], *pg = PG[s].data() + c * np * nb;
                  double* t = &tx[s][(u * 3 + x) * np];
                  for (std::size_t p = 0; p < np; ++p) {
                    double v = 0;
                    for (std::size_t j : members[u]) v += S[p * nb + j] * pg[p * nb + j];
                    t[p] -= v;
                  }
                }
          }
        }
        // (ii) the kernel terms of E^xy, and (iii) the kernel part of V_s^x
        Ar[0].resize(np), Ar[1].resize(np), As.resize(3 * np), dg.resize(3 * np), Xm.resize(np * nb), Vl.resize(nb * nb);
        for (std::size_t u = 0; u < nu; ++u)
          for (int x = 0; x < 3; ++x) {
            const std::size_t ux = u * 3 + x, kx = 3 * static_cast<std::size_t>(slots[u]) + x;
            for (std::size_t p = 0; p < np; ++p) {
              const double ra = rx[0][ux * np + p], rb = rx[1][ux * np + p];
              const double ta = mg ? tx[0][ux * np + p] : 0.0, tb = mg ? tx[1][ux * np + p] : 0.0;
              for (int s = 0; s < 2; ++s) {
                double v = frr[rr2[s][0] * np + p] * ra + frr[rr2[s][1] * np + p] * rb;
                for (int kk2 = 0; fam && kk2 < 3; ++kk2) v += frs[(3 * s + kk2) * np + p] * sx[(ux * 3 + kk2) * np + p];
                if (mg) v += frt[(2 * s) * np + p] * ta + frt[(2 * s + 1) * np + p] * tb;
                Ar[s][p] = v;
              }
              for (int k1 = 0; fam && k1 < 3; ++k1) {
                double v = frs[k1 * np + p] * ra + frs[(3 + k1) * np + p] * rb;
                for (int k2 = 0; k2 < 3; ++k2) v += fss[ss2[k1][k2] * np + p] * sx[(ux * 3 + k2) * np + p];
                if (mg) v += fst[(2 * k1) * np + p] * ta + fst[(2 * k1 + 1) * np + p] * tb;
                As[k1 * np + p] = v;
              }
              for (int s = 0; mg && s < 2; ++s) {  // At_s = f_{t_s rho_a} rho_a^x + ... (v2rhotau [2 t + s], v2tau2 [s + t])
                double v = frt[s * np + p] * ra + frt[(2 + s) * np + p] * rb + ftt[s * np + p] * ta + ftt[(s + 1) * np + p] * tb;
                for (int k1 = 0; k1 < 3; ++k1) v += fst[(2 * k1 + s) * np + p] * sx[(ux * 3 + k1) * np + p];
                At[s][p] = v;
              }
            }
            for (std::size_t v = 0; v < nu; ++v)
              for (int y = 0; y < 3; ++y) {
                const std::size_t vy = v * 3 + y;
                double h = 0;
                for (std::size_t p = 0; p < np; ++p) {
                  h += Ar[0][p] * rx[0][vy * np + p] + Ar[1][p] * rx[1][vy * np + p];
                  for (int k1 = 0; fam && k1 < 3; ++k1) h += As[k1 * np + p] * sx[(vy * 3 + k1) * np + p];
                  if (mg) h += At[0][p] * tx[0][vy * np + p] + At[1][p] * tx[1][vy * np + p];
                }
                for (int c = 0; fam && c < 3; ++c) {
                  const double *a1 = &grx[0][(ux * 3 + c) * np], *b1 = &grx[1][(ux * 3 + c) * np];
                  const double *a2 = &grx[0][(vy * 3 + c) * np], *b2 = &grx[1][(vy * 3 + c) * np];
                  for (std::size_t p = 0; p < np; ++p)
                    h += 2 * vs[p] * a1[p] * a2[p] + vs[np + p] * (a1[p] * b2[p] + b1[p] * a2[p]) + 2 * vs[2 * np + p] * b1[p] * b2[p];
                }
                Hl[kx * n3 + 3 * static_cast<std::size_t>(slots[v]) + y] += h;
              }
            // V_s^x: X = 1/2 A_rho_s phi + dg_s . d phi, dg_s = 2 A_s_ss grad rho_s + A_s_ab grad rho_t + 2 vs_ss grad rho_s^x
            // + vs_ab grad rho_t^x;  V = X^T phi + phi^T X
            for (int s = 0; s < 2; ++s) {
              const int t = 1 - s;
              for (int c = 0; fam && c < 3; ++c)
                for (std::size_t p = 0; p < np; ++p)
                  dg[c * np + p] = 2 * As[(2 * s) * np + p] * grad[s][c * np + p] + As[np + p] * grad[t][c * np + p] +
                                   2 * vs[(2 * s) * np + p] * grx[s][(ux * 3 + c) * np + p] + vs[np + p] * grx[t][(ux * 3 + c) * np + p];
              for (std::size_t p = 0; p < np; ++p)
                for (std::size_t j = 0; j < nb; ++j) {
                  double v = 0.5 * Ar[s][p] * phi(0)[p * nb + j];
                  for (int c = 0; fam && c < 3; ++c) v += dg[c * np + p] * phi(1 + c)[p * nb + j];
                  Xm[p * nb + j] = v;
                }
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Xm.data(), inb, phi(0), inb, 0.0, Vl.data(), inb);
              if (mg) {  // + X_t^T d phi, X_t = 1/4 At_s d phi
                for (int c = 0; c < 3; ++c)
                  for (std::size_t p = 0; p < np; ++p)
                    for (std::size_t j = 0; j < nb; ++j) Xt[(c * np + p) * nb + j] = 0.25 * At[s][p] * phi(1 + c)[p * nb + j];
                cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 1.0, Xt.data(), inb, phi(1), inb, 1.0, Vl.data(),
                            inb);
              }
              double* V = accV[tid].data() + (s * n3 + kx) * nn;
              for (std::size_t i = 0; i < nb; ++i)
                for (std::size_t j = 0; j < nb; ++j) V[bf[i] * n + bf[j]] += Vl[i * nb + j] + Vl[j * nb + i];
            }
          }
        // (iv) Y_s^x = sum_p [ (vr_s d_x phi_m + gx_s,m) phi_n + d_x phi_m q_s,n ] (the AO-derivative part of V_s^x), and
        // (v) N_s^xy = (B_s^x)^T d_y phi, B_s^x = 1/2 vr_s d_x phi + gx_s, the pair term of rho_s^xy and grad rho_s^xy
        // Meta-GGA (as hessian()): Y_s^x += 1/2 W_x^T d phi, N_s^xy += 1/4 W_x^T S_y with W_x = w vtau_s S_x
        Cx.resize(np * nb), Bx.resize(3 * np * nb), Nxy.resize(nb * nb);
        for (int s = 0; s < 2; ++s) {
          for (int x = 0; mg && x < 3; ++x)
            for (int c = 0; c < 3; ++c) {
              const double* S = &Sx[x * snb + c * np * nb];
              double* W = &Wx[x * snb + c * np * nb];
              for (std::size_t p = 0; p < np; ++p)
                for (std::size_t j = 0; j < nb; ++j) W[p * nb + j] = vt[s][p] * S[p * nb + j];
            }
          for (int x = 0; x < 3; ++x) {
            for (std::size_t p = 0; p < np; ++p)
              for (std::size_t j = 0; j < nb; ++j) {
                const double a = phi(1 + x)[p * nb + j], g = fam ? gx[s][(x * np + p) * nb + j] : 0.0;
                Cx[p * nb + j] = vr[s][p] * a + g;
                Bx[(x * np + p) * nb + j] = 0.5 * vr[s][p] * a + g;
              }
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Cx.data(), inb, phi(0), inb, 0.0, Vl.data(), inb);
            if (fam)
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, phi(1 + x), inb, qv[s].data(), inb, 1.0, Vl.data(),
                          inb);
            if (mg)
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 0.5, Wx.data() + x * snb, inb, phi(1), inb, 1.0,
                          Vl.data(), inb);
            double* Y = accY[tid].data() + (3 * s + x) * nn;
            for (std::size_t i = 0; i < nb; ++i)
              for (std::size_t j = 0; j < nb; ++j) Y[bf[i] * n + bf[j]] += Vl[i * nb + j];
          }
          for (int x = 0; x < 3; ++x)
            for (int y = 0; y < 3; ++y) {
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, inp, 1.0, Bx.data() + x * np * nb, inb, phi(1 + y), inb, 0.0,
                          Nxy.data(), inb);
              if (mg)
                cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inb, inb, 3 * inp, 0.25, Wx.data() + x * snb, inb,
                            Sx.data() + y * snb, inb, 1.0, Nxy.data(), inb);
              for (std::size_t u = 0; u < nu; ++u)
                for (std::size_t v = 0; v < nu; ++v) {
                  double sum = 0;
                  for (std::size_t i : members[u])
                    for (std::size_t j : members[v]) sum += Pl[s][i * nb + j] * Nxy[i * nb + j];
                  const std::size_t kx = 3 * static_cast<std::size_t>(slots[u]) + x, ky = 3 * static_cast<std::size_t>(slots[v]) + y;
                  Hl[kx * n3 + ky] += 2 * sum, Hl[ky * n3 + kx] += 2 * sum;
                }
            }
          // (vi) both derivatives on one function: 2 vr_s d_xy phi (P_s phi) + 2 (g_s . grad d_xy phi (P_s phi) + d_xy phi PN_s)
          for (std::size_t u = 0; u < nu; ++u)
            for (int x = 0; x < 3; ++x)
              for (int y = 0; y < 3; ++y) {
                const double* d2 = phi(4 + sym2[x][y]);
                double h = 0;
                for (std::size_t p = 0; p < np; ++p) {
                  double s1 = 0, s2 = 0, s3 = 0;
                  for (std::size_t j : members[u]) {
                    s1 += d2[p * nb + j] * PF[s][p * nb + j];
                    if (fam) {
                      s2 += d2[p * nb + j] * PN[s][p * nb + j];
                      double t3 = 0;
                      for (int c = 0; c < 3; ++c) t3 += gw[s][c * np + p] * phi(10 + sym3[c][x][y])[p * nb + j];
                      s3 += t3 * PF[s][p * nb + j];
                    }
                  }
                  h += 2 * vr[s][p] * s1 + 2 * (s2 + s3);
                  if (mg) {  // vtau_s sum_c d_cxy phi (PG_s,c)
                    double s4 = 0;
                    for (int c = 0; c < 3; ++c) {
                      const double *d3 = phi(10 + sym3[c][x][y]), *pg = PG[s].data() + c * np * nb;
                      for (std::size_t j : members[u]) s4 += d3[p * nb + j] * pg[p * nb + j];
                    }
                    h += vt[s][p] * s4;
                  }
                }
                const std::size_t ka = 3 * static_cast<std::size_t>(slots[u]);
                Hl[(ka + x) * n3 + ka + y] += h;
              }
        }
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  std::vector<Matrix>* const Vx[2] = {&Vxa, &Vxb};
  while (nt > 1 && accH[nt - 1].empty()) --nt;  // a smaller team than nt, as in hessian()
  for (int t = 0; t < nt; ++t) {
    for (std::size_t i = 0; i < n3 * n3; ++i) H[i] += accH[t][i];
    for (int s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < n3; ++k)
        for (std::size_t i = 0; i < nn; ++i) (*Vx[s])[k].a[i] += accV[t][(s * n3 + k) * nn + i];
  }
  // the AO-derivative part: V_s^x_mn -= [m on A] Y_s^x_mn + [n on A] Y_s^x_nm
  for (int s = 0; s < 2; ++s)
    for (int x = 0; x < 3; ++x) {
      std::vector<double> Y(nn, 0.0);
      for (int t = 0; t < nt; ++t)
        for (std::size_t i = 0; i < nn; ++i) Y[i] += accY[t][(3 * s + x) * nn + i];
      for (std::size_t m = 0; m < n; ++m) {
        Matrix& V = (*Vx[s])[3 * static_cast<std::size_t>(bf_atom[m]) + x];
        for (std::size_t l = 0; l < n; ++l) V(m, l) -= Y[m * n + l], V(l, m) -= Y[m * n + l];
      }
    }
}

void XC::response(const std::vector<Matrix>& D, const std::vector<Matrix>& dD, std::vector<Matrix>& dV, double secant,
                  const std::vector<Matrix>* Co, const std::vector<Matrix>* Y, const std::vector<Matrix>* Cn, bool forward) {
  Impl& I = *impl_;
  const int ns = (int)D.size();
  if ((ns != 1 && ns != 2) || dD.size() != D.size()) throw std::invalid_argument("XC::response: one or two spin densities");
  if (!(secant >= 0)) throw std::invalid_argument("XC::response: secant must be >= 0");
  const bool pol = ns == 2;
  const int fam = I.f.family, deriv = I.deriv, nsig = pol ? 3 : 1;
  const auto& funcs = I.fun[pol];
  if (!analytic_kernel() || (fam == 2 && secant > 0)) {
    // the laplacian meta-GGAs, a libxc without second derivatives, and the secant of a finite part of dD (issue #37:
    // the local meta-GGA kernel can have the wrong curvature along a whole Roothaan step): Vxc along dD by a central
    // difference, O(h^2) exact for any functional at two XC evaluations. forward: from Vxc(D), for a density step: behind D lies no
    // density of orbitals, and TPSS there made the step 1e-4 of the right one (sucrose def2-TZVP: four iterations lost)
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
    // D +- h (Cn Cn^T - D)
    const Blend bp{Cn, &D, 1 - h, true}, bm{Cn, &D, 1 + h, true};
    const bool single = secant > 0 && I.Vref_single;
    if (forward) {
      bool last = I.f.vv10_b == 0 && I.Vref.size() == D.size() && I.dens_D.size() == D.size();  // Vref: Vxc(D) without VV10
      for (int s = 0; last && s < ns; ++s) last = I.dens_D[s].a == D[s].a;
      if (last) Vm = I.Vref;
      else evaluate(D, Vm, false, single);
    } else
      evaluate(Dm, Vm, false, single, Cn ? &bm : nullptr);
    evaluate(Dp, Vp, false, single, Cn ? &bp : nullptr);
    impl_->nelec = nelec, impl_->e_nl = e_nl;
    dV = std::move(Vp);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dV[s].a.size(); ++i) dV[s].a[i] = (dV[s].a[i] - Vm[s].a[i]) / (forward ? h : 2 * h);
    return;
  }
  // libxc's packed second derivatives per point: rho rho, rho sigma, sigma sigma, rho tau, sigma tau, tau tau
  const bool mg = fam == 2;
  const std::size_t n2 = pol ? 3 : 1, nrs = pol ? 6 : 1, nss = pol ? 6 : 1, nrt = mg ? (pol ? 4 : 1) : 0,
                    nst = mg ? (pol ? 6 : 1) : 0, ntt = mg ? (pol ? 3 : 1) : 0;
  const Grid& G = I.grid;
  const double cut = I.rho_zero[pol];
  std::vector<std::array<double, 4>> cpu(I.threads > 0 ? I.threads : omp_get_max_threads(), std::array<double, 4>{});
  // the trust-region micro-iterations all ask at one reference density: its part of the kernel is kept until D changes
  const bool factored = mg && Co && Y && Co->size() == D.size() && Y->size() == D.size();
  std::size_t nomax = 0;
  for (int s = 0; factored && s < ns; ++s) nomax = std::max(nomax, (*Co)[s].cols);
  bool same = I.kern_D.size() == D.size();
  for (int s = 0; same && s < ns; ++s) same = I.kern_D[s].a == D[s].a;
  if (!same) I.kern_D = D, I.kern.assign(G.nblocks(), {});
  dV = over_blocks(I.blockbuf, I.bfs, I.chunk_end, I.basis.nbf(), ns, I.threads, [&](int tid, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, Dl, X, rho, grad, tau, drho, dgrad, dtau, rin, sigma, tin, lin, vr1, vs1,
        vl1, vt1, f1, f2, f3, f4, f5, f6, fl1, fl2, fl3, fl4, vsigma, v2rr, v2rs, v2ss, v2rt, v2st, v2tt, dvr, gv, dvt, Z;
    const std::size_t p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
    if (nb == 0) return nullptr;
    const auto c0 = clk::now();
    const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], deriv};
    const auto c1 = clk::now();
    const double fac = pol ? 1.0 : 2.0;
    // grad, vsigma, v2rr, v2rs, v2ss (and for a meta-GGA v2rt, v2st, v2tt) of D; one element: the kernel is zero
    std::vector<double>& K = I.kern[k];
    std::vector<double>* part[8] = {&grad, &vsigma, &v2rr, &v2rs, &v2ss, &v2rt, &v2st, &v2tt};
    const std::size_t len[8] = {ns * 3 * np, nsig * np, n2 * np, nrs * np, nss * np, nrt * np, nst * np, ntt * np};
    auto c2 = clk::now();
    if (K.empty()) {
      if (densities(B, D, fac, mg, Dl, X, rho, grad, tau) < cut) {  // libxc returns zeros at every point (exact)
        K.assign(1, 0.0);
        cpu[tid][0] += secs(c0, c1), cpu[tid][1] += secs(c1, clk::now());
        return nullptr;
      }
      libxc_input(np, ns, rho, grad, tau, rin, sigma, tin);
      c2 = clk::now();
      for (int q = 1; q < 8; ++q) part[q]->assign(len[q], 0.0);
      vr1.resize(ns * np), vs1.resize(nsig * np), f1.resize(n2 * np), f2.resize(nrs * np), f3.resize(nss * np);
      if (mg) {
        // the laplacian arrays are never read (the laplacian functionals take the finite difference above)
        const std::size_t nl = pol ? 2 : 1;
        lin.assign(nl * np, 0.0), vl1.resize(nl * np), vt1.resize(nl * np), f4.resize(nrt * np), f5.resize(nst * np),
            f6.resize(ntt * np), fl1.resize((pol ? 4 : 1) * np), fl2.resize((pol ? 6 : 1) * np), fl3.resize(n2 * np),
            fl4.resize((pol ? 4 : 1) * np);
      }
      for (std::size_t q = 0; q < funcs.size(); ++q) {
        const auto& fn = funcs[q];
        const double wq = I.f.weights[q];
        const int ff = family_of(fn.info->family);
        if (ff == 0) xc_lda_fxc(&fn, np, rin.data(), f1.data());
        if (ff == 1)
          xc_gga_vxc_fxc(&fn, np, rin.data(), sigma.data(), vr1.data(), vs1.data(), f1.data(), f2.data(), f3.data());
        if (ff == 2)
          xc_mgga_vxc_fxc(&fn, np, rin.data(), sigma.data(), lin.data(), tin.data(), vr1.data(), vs1.data(), vl1.data(),
                          vt1.data(), f1.data(), f2.data(), fl1.data(), f4.data(), f3.data(), fl2.data(), f5.data(),
                          fl3.data(), fl4.data(), f6.data());
        for (std::size_t i = 0; i < n2 * np; ++i) v2rr[i] += wq * f1[i];
        for (std::size_t i = 0; ff >= 1 && i < nsig * np; ++i) vsigma[i] += wq * vs1[i];
        for (std::size_t i = 0; ff >= 1 && i < nrs * np; ++i) v2rs[i] += wq * f2[i];
        for (std::size_t i = 0; ff >= 1 && i < nss * np; ++i) v2ss[i] += wq * f3[i];
        for (std::size_t i = 0; ff == 2 && i < nrt * np; ++i) v2rt[i] += wq * f4[i];
        for (std::size_t i = 0; ff == 2 && i < nst * np; ++i) v2st[i] += wq * f5[i];
        for (std::size_t i = 0; ff == 2 && i < ntt * np; ++i) v2tt[i] += wq * f6[i];
      }
      for (int q = 0; q < 8; ++q) K.insert(K.end(), part[q]->begin(), part[q]->end());
    } else {
      if (K.size() == 1) return nullptr;
      for (std::size_t q = 0, at = 0; q < 8; at += len[q++]) part[q]->assign(K.begin() + at, K.begin() + at + len[q]);
    }
    const auto c3 = clk::now();
    // the orbital factors where they are narrower than the block (meta-GGA: all four rows of the product)
    if (factored && 2 * nomax < nb) densities_factored(B, *Co, *Y, fac, Dl, X, drho, dgrad, dtau);
    else densities(B, dD, fac, mg, Dl, X, drho, dgrad, dtau);
    const auto c3d = clk::now();
    // first-order change of vrho_s, of g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other and of vtau_s
    // (evaluate's terms)
    dvr.assign(ns * np, 0.0), gv.assign(ns * 3 * np, 0.0), dvt.assign(mg ? ns * np : 0, 0.0);
    static constexpr int sym[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};  // libxc's packed v2sigma2
    for (std::size_t p = 0; p < np; ++p) {
      auto gr = [&](const std::vector<double>& v, int s, int c) { return deriv ? v[(s * 3 + c) * np + p] : 0.0; };
      auto gdot = [&](const std::vector<double>& a, int s, const std::vector<double>& b, int t) {
        double v = 0;
        for (int c = 0; c < 3; ++c) v += gr(a, s, c) * gr(b, t, c);
        return v;
      };
      if (!pol) {
        const double dr = drho[p], ds = 2 * gdot(grad, 0, dgrad, 0), dt = mg ? dtau[p] : 0.0;
        dvr[p] = v2rr[p] * dr + v2rs[p] * ds + (mg ? v2rt[p] * dt : 0.0);
        const double a = 2 * (v2rs[p] * dr + v2ss[p] * ds + (mg ? v2st[p] * dt : 0.0)), b = 2 * vsigma[p];
        for (int c = 0; c < 3 * deriv; ++c) gv[c * np + p] = a * gr(grad, 0, c) + b * gr(dgrad, 0, c);
        if (mg) dvt[p] = v2rt[p] * dr + v2st[p] * ds + v2tt[p] * dt;
        continue;
      }
      const double dr[2] = {drho[p], drho[np + p]};
      const double ds[3] = {2 * gdot(grad, 0, dgrad, 0), gdot(dgrad, 0, grad, 1) + gdot(grad, 0, dgrad, 1),
                            2 * gdot(grad, 1, dgrad, 1)};
      const double dt[2] = {mg ? dtau[p] : 0.0, mg ? dtau[np + p] : 0.0};
      double dvs[3];
      // v2rhotau[2 s + t] (rho_s, tau_t), v2sigmatau[2 q + t] (sigma_q, tau_t), v2tau2 packed like v2rho2
      for (int s = 0; s < 2; ++s) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rr[3 * p + s + t] * dr[t];
        for (int q = 0; q < 3; ++q) v += v2rs[6 * p + 3 * s + q] * ds[q];
        for (int t = 0; mg && t < 2; ++t) v += v2rt[4 * p + 2 * s + t] * dt[t];
        dvr[p * 2 + s] = v;
      }
      for (int q = 0; q < 3; ++q) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rs[6 * p + 3 * t + q] * dr[t];
        for (int r = 0; r < 3; ++r) v += v2ss[6 * p + sym[q][r]] * ds[r];
        for (int t = 0; mg && t < 2; ++t) v += v2st[6 * p + 2 * q + t] * dt[t];
        dvs[q] = v;
      }
      for (int s = 0; mg && s < 2; ++s) {
        double v = 0;
        for (int t = 0; t < 2; ++t) v += v2rt[4 * p + 2 * t + s] * dr[t] + v2tt[3 * p + s + t] * dt[t];
        for (int q = 0; q < 3; ++q) v += v2st[6 * p + 2 * q + s] * ds[q];
        dvt[p * 2 + s] = v;
      }
      for (int s = 0; s < 2; ++s)
        for (int c = 0; c < 3 * deriv; ++c)
          gv[(s * 3 + c) * np + p] = 2 * dvs[2 * s] * gr(grad, s, c) + 2 * vsigma[3 * p + 2 * s] * gr(dgrad, s, c) +
                                     dvs[1] * gr(grad, 1 - s, c) + vsigma[3 * p + 1] * gr(dgrad, 1 - s, c);
    }
    potential(B, ns, dvr.data(), gv.data(), mg ? dvt.data() : nullptr, nullptr, Vb);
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
    I.nl_evaluate(Dp, Vp, false);
    I.nl_evaluate(Dm, Vm, false);
    for (int s = 0; s < ns; ++s)
      for (std::size_t i = 0; i < dV[s].a.size(); ++i) dV[s].a[i] += (Vp[s].a[i] - Vm[s].a[i]) / (2 * h);
  }
}

namespace {

// The response kernel of one grid block at the reference density: grad rho, vsigma and libxc's packed second derivatives
// (rho rho, rho sigma, sigma sigma; meta-GGA rho tau, sigma tau, tau tau), in the order XC::response keeps them
struct KernelView {
  const double *grad, *vsigma, *v2rr, *v2rs, *v2ss, *v2rt, *v2st, *v2tt;
  KernelView(const double* k, std::size_t np, bool pol, bool mg) {
    const auto next = [&](std::size_t per_point) {
      const double* p = k;
      k += per_point * np;
      return p;
    };
    grad = next(pol ? 6 : 3), vsigma = next(pol ? 3 : 1), v2rr = next(pol ? 3 : 1), v2rs = next(pol ? 6 : 1), v2ss = next(pol ? 6 : 1);
    v2rt = next(mg ? (pol ? 4 : 1) : 0), v2st = next(mg ? (pol ? 6 : 1) : 0), v2tt = next(mg ? (pol ? 3 : 1) : 0);
  }
};

// First-order change of vrho_s (dvr[p][s]), of g_s = 2 vsigma_ss grad rho_s + vsigma_ab grad rho_other (gv[s][c][p]) and
// of vtau_s (dvt[p][s], meta-GGA) for the density change drho[s][p], dgrad[s][c][p], dtau[s][p]: evaluate's terms
void kernel_change(const KernelView& K, std::size_t np, bool pol, int deriv, bool mg, const double* drho, const double* dgrad,
                   const double* dtau, std::vector<double>& dvr, std::vector<double>& gv, std::vector<double>& dvt) {
  const std::size_t ns = pol ? 2 : 1;
  const double *grad = K.grad, *vsigma = K.vsigma, *v2rr = K.v2rr, *v2rs = K.v2rs, *v2ss = K.v2ss, *v2rt = K.v2rt,
               *v2st = K.v2st, *v2tt = K.v2tt;
  dvr.assign(ns * np, 0.0), gv.assign(ns * 3 * np, 0.0), dvt.assign(mg ? ns * np : 0, 0.0);
  static constexpr int sym[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};  // libxc's packed v2sigma2
  for (std::size_t p = 0; p < np; ++p) {
    auto gr = [&](const double* v, int s, int c) { return deriv ? v[(s * 3 + c) * np + p] : 0.0; };
    auto gdot = [&](const double* a, int s, const double* b, int t) {
      double v = 0;
      for (int c = 0; c < 3; ++c) v += gr(a, s, c) * gr(b, t, c);
      return v;
    };
    if (!pol) {
      const double dr = drho[p], ds = 2 * gdot(grad, 0, dgrad, 0), dt = mg ? dtau[p] : 0.0;
      dvr[p] = v2rr[p] * dr + v2rs[p] * ds + (mg ? v2rt[p] * dt : 0.0);
      const double a = 2 * (v2rs[p] * dr + v2ss[p] * ds + (mg ? v2st[p] * dt : 0.0)), b = 2 * vsigma[p];
      for (int c = 0; c < 3 * deriv; ++c) gv[c * np + p] = a * gr(grad, 0, c) + b * gr(dgrad, 0, c);
      if (mg) dvt[p] = v2rt[p] * dr + v2st[p] * ds + v2tt[p] * dt;
      continue;
    }
    const double dr[2] = {drho[p], drho[np + p]};
    const double ds[3] = {2 * gdot(grad, 0, dgrad, 0), gdot(dgrad, 0, grad, 1) + gdot(grad, 0, dgrad, 1),
                          2 * gdot(grad, 1, dgrad, 1)};
    const double dt[2] = {mg ? dtau[p] : 0.0, mg ? dtau[np + p] : 0.0};
    double dvs[3];
    // v2rhotau[2 s + t] (rho_s, tau_t), v2sigmatau[2 q + t] (sigma_q, tau_t), v2tau2 packed like v2rho2
    for (int s = 0; s < 2; ++s) {
      double v = 0;
      for (int t = 0; t < 2; ++t) v += v2rr[3 * p + s + t] * dr[t];
      for (int q = 0; q < 3; ++q) v += v2rs[6 * p + 3 * s + q] * ds[q];
      for (int t = 0; mg && t < 2; ++t) v += v2rt[4 * p + 2 * s + t] * dt[t];
      dvr[p * 2 + s] = v;
    }
    for (int q = 0; q < 3; ++q) {
      double v = 0;
      for (int t = 0; t < 2; ++t) v += v2rs[6 * p + 3 * t + q] * dr[t];
      for (int r = 0; r < 3; ++r) v += v2ss[6 * p + sym[q][r]] * ds[r];
      for (int t = 0; mg && t < 2; ++t) v += v2st[6 * p + 2 * q + t] * dt[t];
      dvs[q] = v;
    }
    for (int s = 0; mg && s < 2; ++s) {
      double v = 0;
      for (int t = 0; t < 2; ++t) v += v2rt[4 * p + 2 * t + s] * dr[t] + v2tt[3 * p + s + t] * dt[t];
      for (int q = 0; q < 3; ++q) v += v2st[6 * p + 2 * q + s] * ds[q];
      dvt[p * 2 + s] = v;
    }
    for (int s = 0; s < 2; ++s)
      for (int c = 0; c < 3 * deriv; ++c)
        gv[(s * 3 + c) * np + p] = 2 * dvs[2 * s] * gr(grad, s, c) + 2 * vsigma[3 * p + 2 * s] * gr(dgrad, s, c) +
                                   dvs[1] * gr(grad, 1 - s, c) + vsigma[3 * p + 1] * gr(dgrad, 1 - s, c);
  }
}

// row-major C = op(A) op(B) + beta C in either precision
inline void gemm(bool ta, bool tb, std::size_t m, std::size_t n, std::size_t k, const double* a, std::size_t la, const double* b,
                 std::size_t lb, double beta, double* c, std::size_t lc) {
  cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, (int)m, (int)n, (int)k, 1.0, a, (int)la,
              b, (int)lb, beta, c, (int)lc);
}
inline void gemm(bool ta, bool tb, std::size_t m, std::size_t n, std::size_t k, const float* a, std::size_t la, const float* b,
                 std::size_t lb, float beta, float* c, std::size_t lc) {
  cblas_sgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, (int)m, (int)n, (int)k, 1.0f, a, (int)la,
              b, (int)lb, beta, c, (int)lc);
}

// Trials per product of response_occ: powers of two (so that the groups, and with them the shapes of the products, do not depend on
// how many trials a pass takes), at most kOccGroup, kOccColumns / nocc and, per block, kOccPoints / (points x functions).
constexpr double kOccSingle = 1e-5;
constexpr std::size_t kOccGroup = 16, kOccColumns = 512, kOccPoints = std::size_t(1) << 18;

// One thread's work space, freed with the call: T and Z at most kOccPoints numbers each (one trial if it is larger), and a few times
// the block's AO values.
template <class R>
struct OccScratch {
  std::vector<R> ao, psi[2], Yr, T, eta, Z, A;
  std::vector<double> Cb, drho, dgrad, dtau, dvr[kOccGroup], gv[kOccGroup], dvt[kOccGroup];
  std::vector<std::size_t> sel;
};

// XC::response_occ on one block, in the precision R, for the trials Y[t ns + s], t < m, in groups of `group`. tail, eps: the
// functions j with tail[j] <= eps are left out (tail null: none). rows: the functions kept (global indices, ascending; none: no
// contribution); out[t][j][i]: the result for function rows[j] and the occupied orbitals i of both spins one after the other.
//
// psi_c = phi_c Co (c = 0 the value, 1..3 the gradient) is made once for all trials; per trial, with eta_c = phi_c Y:
//   drho = 2 fac sum_i psi_0i eta_0i, dtau = fac sum_c sum_i psi_ci eta_ci,
//   d grad_c rho = 2 fac sum_i (psi_ci eta_0i + psi_0i eta_ci), for a GGA the second part as sum_j T_j phi_cj, T = psi_0 Y^T,
//   V Co = phi_0^T w (dvr psi_0 + sum_c dg_c psi_c) + sum_c phi_c^T w (dg_c psi_0 + dvt / 2 psi_c), for a GGA the dg_c psi_0
//     part as Z^T psi_0, Z = w sum_c dg_c phi_c.
// Flops: LDA 2, GGA 4, meta-GGA 8 times 2 np nb nocc, against 2, 2, 8 times 2 np nb^2 of densities() and potential().
template <class R>
void response_occ_block(const Block& B, const KernelView& K, const std::vector<Matrix>& Co, const Matrix* Y, std::size_t m,
                        std::size_t group, double eps, const float* tail, bool mg, std::vector<std::size_t>& rows, AoVec& out,
                        OccScratch<R>& S, std::array<double, 4>& cpu) {
  auto &drho = S.drho, &dgrad = S.dgrad, &dtau = S.dtau;
  auto &dvr = S.dvr, &gv = S.gv, &dvt = S.dvt;
  auto& sel = S.sel;
  const std::size_t np = B.np, ns = Co.size(), n4 = B.deriv ? 4 * np : np, eta_rows = mg ? n4 : np;
  const bool pol = ns == 2, gga = B.deriv && !mg;
  const auto c1 = clk::now();
  sel.clear();
  for (std::size_t j = 0; j < B.nb; ++j)
    if (!tail || tail[j] > eps) sel.push_back(j), rows.push_back(B.bf[j]);
  const std::size_t nb = sel.size();
  if (nb == 0) return;
  const auto need = [](std::vector<R>& v, std::size_t n) {
    if (v.size() < n) v.resize(n);
  };
  need(S.ao, n4 * nb);
  for (std::size_t q = 0; q < n4; ++q)
    for (std::size_t j = 0; j < nb; ++j) S.ao[q * nb + j] = (R)B.ao[q * B.nb + sel[j]];
  const R* ao = S.ao.data();
  std::size_t no[2] = {0, 0};
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t o = no[s] = Co[s].cols;
    if (o == 0) continue;
    need(S.Yr, nb * o), need(S.psi[s], n4 * o);
    for (std::size_t j = 0; j < nb; ++j) std::copy_n(&Co[s].a[rows[j] * o], o, &S.Yr[j * o]);
    gemm(false, false, n4, o, nb, ao, nb, S.Yr.data(), o, 0, S.psi[s].data(), o);
  }
  double tdens = secs(c1, clk::now()), tass = 0;
  const std::size_t w = no[0] + no[1];
  while (group > 1 && group * np * nb > kOccPoints) group /= 2;
  const double fac = pol ? 1.0 : 2.0;
  if (out.size() < m * nb * w) AoVec(m * nb * w).swap(out);
  for (std::size_t m0 = 0; m0 < m; m0 += group) {
    const std::size_t mt = std::min(group, m - m0);
    const auto d0 = clk::now();
    drho.assign(mt * ns * np, 0.0), dgrad.assign(mt * ns * 3 * np, 0.0), dtau.assign(mt * ns * np, 0.0);
    for (std::size_t s = 0; s < ns; ++s) {
      const std::size_t o = no[s];
      if (o == 0) continue;
      need(S.Yr, mt * nb * o);  // Yr[t][j][i]: the trials' rows of the block
      for (std::size_t t = 0; t < mt; ++t)
        for (std::size_t j = 0; j < nb; ++j) std::copy_n(&Y[(m0 + t) * ns + s].a[rows[j] * o], o, &S.Yr[(t * nb + j) * o]);
      const R *Yr = S.Yr.data(), *ps = S.psi[s].data();
      need(S.eta, eta_rows * o);
      if (gga) need(S.T, np * mt * nb), gemm(false, true, np, mt * nb, o, ps, o, Yr, o, 0, S.T.data(), mt * nb);
      for (std::size_t t = 0; t < mt; ++t) {
        gemm(false, false, eta_rows, o, nb, ao, nb, Yr + t * nb * o, o, 0, S.eta.data(), o);
        double *rh = &drho[(t * ns + s) * np], *g = &dgrad[(t * ns + s) * 3 * np], *ta_ = &dtau[(t * ns + s) * np];
        for (std::size_t p = 0; p < np; ++p) {
          const R *a0 = ps + p * o, *b0 = &S.eta[p * o];
          R v = 0, gx = 0, gy = 0, gz = 0, ta = 0;
          if (!B.deriv) {
#pragma omp simd reduction(+ : v)
            for (std::size_t i = 0; i < o; ++i) v += a0[i] * b0[i];
          } else {
            const R *ax = a0 + np * o, *ay = ax + np * o, *az = ay + np * o;
            if (gga) {
#pragma omp simd reduction(+ : v, gx, gy, gz)
              for (std::size_t i = 0; i < o; ++i) v += a0[i] * b0[i], gx += ax[i] * b0[i], gy += ay[i] * b0[i], gz += az[i] * b0[i];
            } else {
              const R *bx = b0 + np * o, *by = bx + np * o, *bz = by + np * o;
#pragma omp simd reduction(+ : v, gx, gy, gz, ta)
              for (std::size_t i = 0; i < o; ++i)
                v += a0[i] * b0[i], gx += ax[i] * b0[i] + a0[i] * bx[i], gy += ay[i] * b0[i] + a0[i] * by[i],
                    gz += az[i] * b0[i] + a0[i] * bz[i], ta += ax[i] * bx[i] + ay[i] * by[i] + az[i] * bz[i];
            }
          }
          rh[p] = 2 * fac * (double)v, g[p] = 2 * fac * (double)gx, g[np + p] = 2 * fac * (double)gy, g[2 * np + p] = 2 * fac * (double)gz;
          ta_[p] = fac * (double)ta;
        }
      }
      for (std::size_t p = 0; gga && p < np; ++p) {  // all trials at one point: phi's gradient rows stay in the first cache
        const R *fx = ao + (np + p) * nb, *fy = fx + np * nb, *fz = fy + np * nb;
        for (std::size_t t = 0; t < mt; ++t) {
          const R* x = &S.T[(p * mt + t) * nb];
          R gx = 0, gy = 0, gz = 0;
#pragma omp simd reduction(+ : gx, gy, gz)
          for (std::size_t j = 0; j < nb; ++j) gx += x[j] * fx[j], gy += x[j] * fy[j], gz += x[j] * fz[j];
          double* g = &dgrad[(t * ns + s) * 3 * np + p];
          g[0] += 2 * fac * (double)gx, g[np] += 2 * fac * (double)gy, g[2 * np] += 2 * fac * (double)gz;
        }
      }
    }
    const auto d1 = clk::now();
    for (std::size_t t = 0; t < mt; ++t)
      kernel_change(K, np, pol, B.deriv, mg, &drho[t * ns * np], &dgrad[t * ns * 3 * np], &dtau[t * ns * np], dvr[t], gv[t], dvt[t]);
    for (std::size_t s = 0, off = 0; s < ns; off += no[s++]) {
      const std::size_t o = no[s];
      if (o == 0) continue;
      const R* ps = S.psi[s].data();
      need(S.A, mt * nb * o), need(S.eta, eta_rows * o);
      if (gga) {
        need(S.Z, np * mt * nb);
        for (std::size_t p = 0; p < np; ++p) {
          const R *fx = ao + (np + p) * nb, *fy = fx + np * nb, *fz = fy + np * nb;
          for (std::size_t t = 0; t < mt; ++t) {
            const double* g = &gv[t][s * 3 * np + p];
            const R gx = (R)(B.w[p] * g[0]), gy = (R)(B.w[p] * g[np]), gz = (R)(B.w[p] * g[2 * np]);
            R* z = &S.Z[(p * mt + t) * nb];
#pragma omp simd
            for (std::size_t j = 0; j < nb; ++j) z[j] = gx * fx[j] + gy * fy[j] + gz * fz[j];
          }
        }
        gemm(true, false, mt * nb, o, np, S.Z.data(), mt * nb, ps, o, 0, S.A.data(), o);
      }
      for (std::size_t t = 0; t < mt; ++t) {
        for (std::size_t p = 0; p < np; ++p) {
          const double wp = B.w[p];
          const R v = (R)(wp * dvr[t][p * ns + s]);
          const R* a0 = ps + p * o;
          R* q = &S.eta[p * o];
          if (!B.deriv) {
            for (std::size_t i = 0; i < o; ++i) q[i] = v * a0[i];
            continue;
          }
          const double* g = &gv[t][s * 3 * np + p];
          const R *ax = a0 + np * o, *ay = ax + np * o, *az = ay + np * o;
          const R gx = (R)(wp * g[0]), gy = (R)(wp * g[np]), gz = (R)(wp * g[2 * np]);
#pragma omp simd
          for (std::size_t i = 0; i < o; ++i) q[i] = v * a0[i] + gx * ax[i] + gy * ay[i] + gz * az[i];
          if (mg) {
            const R h = (R)(0.5 * wp * dvt[t][p * ns + s]);
            R *qx = q + np * o, *qy = qx + np * o, *qz = qy + np * o;
#pragma omp simd
            for (std::size_t i = 0; i < o; ++i) qx[i] = gx * a0[i] + h * ax[i], qy[i] = gy * a0[i] + h * ay[i], qz[i] = gz * a0[i] + h * az[i];
          }
        }
        gemm(true, false, nb, o, eta_rows, ao, nb, S.eta.data(), o, gga ? 1 : 0, S.A.data() + t * nb * o, o);
      }
      for (std::size_t t = 0; t < mt; ++t)
        for (std::size_t j = 0; j < nb; ++j) {
          double* d = &out[((m0 + t) * nb + j) * w + off];
          const R* a = &S.A[(t * nb + j) * o];
          for (std::size_t i = 0; i < o; ++i) d[i] = a[i];
        }
    }
    tdens += secs(d0, d1), tass += secs(d1, clk::now());
  }
  cpu[1] += tdens, cpu[3] += tass;
}

}  // namespace

// occ_tail[k][j]: for function g = bfs[k][j], scale[g] times the norm that g has on block k and on all blocks where its norm is
// smaller. Norm: root of sum_p w_p (phi^2 + |grad phi|^2), the gradient for GGA and meta-GGA only. Leaving g out wherever
// occ_tail <= eps thus takes at most eps / scale[g] of its norm over the whole grid, however many blocks and points it is spread
// over: a sum over the grid, so a finer grid or a more diffuse function does not weaken it.
void XC::Impl::occ_tails(const std::vector<double>& scale) {
  if (occ_scale == scale) return;
  occ_scale.clear();
  const std::size_t nblk = grid.nblocks(), n = basis.nbf();
  std::vector<std::vector<float>> t(nblk);
  OmpExceptions ex;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads > 0 ? threads : omp_get_max_threads())
  for (std::ptrdiff_t kk = 0; kk < (std::ptrdiff_t)nblk; ++kk)
    ex.run([&] {
      thread_local std::vector<double> buf, sum;
      const std::size_t k = (std::size_t)kk, np = grid.block[k + 1] - grid.block[k], nb = bfs[k].size();
      if (nb == 0) return;
      const double *ao_k = ao_block(k, buf), *w = &grid.w[grid.block[k]];
      sum.assign(nb, 0.0);
      for (std::size_t q = 0; q < (deriv ? 4 : 1) * np; ++q)
#pragma omp simd
        for (std::size_t j = 0; j < nb; ++j) sum[j] += std::abs(w[q % np]) * ao_k[q * nb + j] * ao_k[q * nb + j];
      t[k].assign(sum.begin(), sum.begin() + nb);
    });
  ex.rethrow();
  std::vector<std::vector<std::pair<float, std::pair<std::size_t, std::size_t>>>> of(n);  // per function: norm^2, block, index in it
  for (std::size_t k = 0; k < nblk; ++k)
    for (std::size_t j = 0; j < t[k].size(); ++j) of[bfs[k][j]].push_back({t[k][j], {k, j}});
  for (std::size_t g = 0; g < n; ++g) {
    std::sort(of[g].begin(), of[g].end());
    double sum = 0;
    for (const auto& [norm2, at] : of[g]) sum += norm2, t[at.first][at.second] = (float)(scale[g] * std::sqrt(sum));
  }
  occ_tail = std::move(t), occ_scale = scale;
}

double XC::grid_products() const {
  double sum = 0;
  for (std::size_t k = 0; k < impl_->grid.nblocks(); ++k)
    sum += (double)(impl_->grid.block[k + 1] - impl_->grid.block[k]) * (double)impl_->bfs[k].size() * (double)impl_->bfs[k].size();
  return sum;
}

// Products of a pass of response_occ (setting the blocks up counts as 1.5 trials) against those of response() per trial, from the
// functions kept: 2 f np nb nocc against 2 np nb^2 per spin, f = 2 for a GGA, else 1 (measured on gly3, benzene and I2). Fewer than 8
// trials (diatomics, the last right-hand sides) gain nothing that the check of the result does not cost again.
bool XC::response_occ_pays(std::size_t trials, std::size_t nocc, std::size_t ns, double eps, const std::vector<double>& scale) const {
  Impl& I = *impl_;
  if (!analytic_kernel() || I.f.vv10_b != 0 || trials < 8) return false;
  if (eps > 0) I.occ_tails(scale);
  double occ = 0, full = 0;
  for (std::size_t k = 0; k < I.grid.nblocks(); ++k) {
    const double np = (double)(I.grid.block[k + 1] - I.grid.block[k]), nb = (double)I.bfs[k].size();
    double kept = nb;
    if (eps > 0) kept = (double)std::count_if(I.occ_tail[k].begin(), I.occ_tail[k].end(), [&](float t) { return t > eps; });
    occ += np * kept * (double)nocc, full += np * nb * nb * (double)ns;
  }
  return (I.f.family == 1 ? 2 : 1) * occ * ((double)trials + 1.5) < (eps > 0 ? 0.85 : 1.0) * full * (double)trials;
}

// See the header. Structure as response(): the blocks of one chunk are computed in parallel, each into its own buffer, then
// added to VCo in block order; the groups of trials (the shapes of the products) depend on neither the threads nor the passes.
bool XC::response_occ(const std::vector<Matrix>& D, const std::vector<Matrix>& Co, const std::vector<Matrix>& Y,
                      std::vector<Matrix>& VCo, double eps, const std::vector<double>& scale, double buffer_bytes) {
  Impl& I = *impl_;
  const std::size_t ns = D.size(), n = I.basis.nbf();
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("XC::response_occ: " + what); };
  if ((ns != 1 && ns != 2) || Co.size() != ns || Y.size() % ns) refuse("one or two spins, the same number in D, Co and each trial of Y");
  if (!(eps >= 0)) refuse("eps must be >= 0");
  if (eps > 0 && scale.size() != n) refuse("scale must have one number per basis function");
  for (std::size_t q = 0; q < Y.size(); ++q)
    if (Co[q % ns].rows != n || Y[q].rows != n || Y[q].cols != Co[q % ns].cols) refuse("Co and Y must be nbf x nocc");
  if (!analytic_kernel() || I.f.vv10_b != 0) return false;
  VCo.clear();
  for (const Matrix& y : Y) VCo.emplace_back(n, y.cols);
  const std::size_t nt = Y.size() / ns, w = Co[0].cols + (ns == 2 ? Co[1].cols : 0);
  if (nt == 0 || w == 0) return true;
  const bool mg = I.f.family == 2;
  const int threads = I.threads > 0 ? I.threads : omp_get_max_threads();
  const Grid& G = I.grid;
  const std::size_t nblk = G.nblocks();
  std::size_t group = kOccGroup;
  while (group > 1 && group * w > kOccColumns) group /= 2;
  // blocks per chunk and trials per pass over the grid that keep the chunk's buffers within buffer_bytes: whole groups, at
  // least one (then fewer blocks per thread, down to one)
  std::size_t per_chunk = kChunkBlocksPerThread * (std::size_t)threads, batch = 0;
  for (;; per_chunk /= 2) {
    double largest = 1;
    for (std::size_t c0 = 0; c0 < nblk; c0 += per_chunk) {
      double b = 0;
      for (std::size_t k = c0; k < std::min(nblk, c0 + per_chunk); ++k) b += 8.0 * (double)I.bfs[k].size() * (double)w;
      largest = std::max(largest, b);
    }
    batch = (std::size_t)std::min(buffer_bytes / largest, (double)(nt + group)) / group * group;
    if (batch >= group || per_chunk < 2 * (std::size_t)threads) break;
  }
  batch = std::max(batch, group);
  if (batch < nt) {  // equal passes instead of a short last one
    const std::size_t groups = (nt + group - 1) / group, passes = (groups * group + batch - 1) / batch;
    batch = (groups + passes - 1) / passes * group;
  }
  // the kernel at D: response()'s own, built by it (with a zero change) if it has not run at this D
  bool same = I.kern_D.size() == ns;
  for (std::size_t s = 0; same && s < ns; ++s) same = I.kern_D[s].a == D[s].a;
  for (std::size_t k = 0; same && k < nblk; ++k) same = I.bfs[k].empty() || !I.kern[k].empty();
  if (!same) {
    std::vector<Matrix> none;
    response(D, std::vector<Matrix>(ns, Matrix(n, n)), none);
  }
  if (eps > 0) I.occ_tails(scale);
  std::vector<std::array<double, 4>> cpu(threads, std::array<double, 4>{});
  std::vector<AoVec> buf(std::min(per_chunk, nblk));
  std::vector<std::vector<std::size_t>> rows(buf.size());  // the functions of each buffer
  std::vector<std::size_t> order(nblk);                    // the largest blocks of a chunk first, as in over_blocks
  for (std::size_t k = 0; k < nblk; ++k) order[k] = k;
  for (std::size_t c0 = 0; c0 < nblk; c0 += per_chunk)
    std::stable_sort(order.begin() + c0, order.begin() + std::min(nblk, c0 + per_chunk),
                     [&](std::size_t a, std::size_t b) { return I.bfs[a].size() > I.bfs[b].size(); });
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(threads)
  {
    const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
    const int saved = blas::set_num_threads_local(1);
    OccScratch<double> sd;
    OccScratch<float> sf;
    for (std::size_t t0 = 0; t0 < nt; t0 += batch) {
      const std::size_t m = std::min(batch, nt - t0);
      for (std::size_t c0 = 0; c0 < nblk; c0 += per_chunk) {
        const std::size_t c1 = std::min(nblk, c0 + per_chunk);
#pragma omp for schedule(dynamic, 1)
        for (std::ptrdiff_t kk = (std::ptrdiff_t)c0; kk < (std::ptrdiff_t)c1; ++kk) {
          const std::size_t k = order[kk], p0 = G.block[k], np = G.block[k + 1] - p0, nb = I.bfs[k].size();
          rows[k - c0].clear();
          if (nb == 0) continue;
          ex.run([&] {
            omp_fault_point(2);
            thread_local std::vector<double> aobuf;
            const auto a0 = clk::now();
            const Block B{I.ao_block(k, aobuf), np, nb, I.bfs[k], &G.w[p0], I.deriv};
            cpu[tid][0] += secs(a0, clk::now());
            if (I.kern[k].size() == 1) return;  // no density here
            const KernelView K(I.kern[k].data(), np, ns == 2, mg);
            try {
              if (eps >= kOccSingle)
                response_occ_block<float>(B, K, Co, &Y[t0 * ns], m, group, eps, eps > 0 ? I.occ_tail[k].data() : nullptr, mg,
                                          rows[k - c0], buf[k - c0], sf, cpu[tid]);
              else
                response_occ_block<double>(B, K, Co, &Y[t0 * ns], m, group, eps, eps > 0 ? I.occ_tail[k].data() : nullptr, mg,
                                           rows[k - c0], buf[k - c0], sd, cpu[tid]);
            } catch (...) {
              rows[k - c0].clear();  // nothing to add from a block that ran out of memory
              throw;
            }
          });
        }
        // this thread adds the global rows r with r % nth == tid
        for (std::size_t j = 0; j < c1 - c0; ++j)
          for (std::size_t i = 0; i < rows[j].size(); ++i) {
            const std::size_t r = rows[j][i];
            if (r % nth != (std::size_t)tid) continue;
            for (std::size_t t = 0; t < m; ++t) {
              const double* src = &buf[j][(t * rows[j].size() + i) * w];
              for (std::size_t s = 0; s < ns; src += Co[s++].cols) {
                double* dst = VCo[(t0 + t) * ns + s].a.data() + r * Co[s].cols;
#pragma omp simd
                for (std::size_t q = 0; q < Co[s].cols; ++q) dst[q] += src[q];
              }
            }
          }
#pragma omp barrier
      }
    }
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  report_cpu(cpu);
  return true;
}

// VV10 (Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010)) on the non-local grid, with the total density:
//   E = sum_i w_i rho_i (beta + 1/2 sum_j w_j rho_j Phi_ij),  Phi = -3 / (2 g g' (g + g')),  g = omega0(r) R^2 + kappa(r),
//   omega0 = sqrt(C |grad rho|^4 / rho^4 + 4 pi rho / 3),  kappa = b (3 pi / 2) (9 pi)^(-1/6) rho^(1/6),
//   beta = (3 / b^2)^(3/4) / 32.
// The sums run over the points with rho >= kNlRho, i = j included (formulas and threshold of pyscf's numint._vv10nlc).
// Cost: (number of such points)^2 / 2 pairs per call. Returns E and V[s] = dE/dD_s in
// evaluate's convention; the potential is the same for both spins. Independent of the thread count.
// single: the pairs in single precision, three times as fast; E of water off by 9e-11, of alanine by 6e-10 Eh, but with
// a noise that shows in differences of energies.
double XC::Impl::nl_evaluate(const std::vector<Matrix>& D, std::vector<Matrix>& V, bool single) {
  Timer tm("xc_nl");
  const Grid& G = nl_grid;
  const int ns = (int)D.size();
  std::vector<double> rho, gr, vr, vs;
  nl_density(D, rho, gr);
  const double E = nl_kernel(rho, gr, vr, vs, single);
  V = over_blocks(blockbuf, nl_bfs, nl_chunk_end, basis.nbf(), ns, threads, [&](int, std::size_t k, double* Vb) -> const std::vector<std::size_t>* {
    thread_local std::vector<double> aobuf, vrb, gv;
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
    potential(B, ns, vrb.data(), gv.data(), nullptr, nullptr, Vb);
    return &nl_bfs[k];
  });
  return E;
}

void XC::Impl::nl_density(const std::vector<Matrix>& D, std::vector<double>& rho, std::vector<double>& gr) {
  const Grid& G = nl_grid;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  const bool pol = D.size() == 2;
  const std::size_t N = G.size();
  const std::ptrdiff_t nblk = (std::ptrdiff_t)G.nblocks();
  rho.assign(N, 0.0), gr.assign(3 * N, 0.0);
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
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

// The VV10 sums of nl_kernel over the points i in [i0, i1) and j in [j0, j1), in the precision of f, added to A[3 i ..] and
// (B not null: the tiles differ) for j as the first point to B[3 j ..]. One division a pair: 1/g + 1/gt = q g' (g + gt)
// with q = 1 / (g g' gt); the products are ordered so that q^2 is never formed (it can underflow in float).
template <class R>
static void nl_tiles(const R* const* f, std::ptrdiff_t i0, std::ptrdiff_t i1, std::ptrdiff_t j0, std::ptrdiff_t j1,
                     double* A, double* B) {
  const std::ptrdiff_t n = j1 - j0;
  const R *px = f[0] + j0, *py = f[1] + j0, *pz = f[2] + j0, *pw = f[3] + j0, *pk = f[4] + j0, *pr = f[5] + j0;
  R bf[kNlTile] = {}, bu[kNlTile] = {}, bw[kNlTile] = {};
  for (std::ptrdiff_t i = i0; i < i1; ++i) {
    const R xi = f[0][i], yi = f[1][i], zi = f[2][i], wi = f[3][i], ki = f[4][i], ri = f[5][i];
    R sf = 0, su = 0, sw = 0;
#pragma omp simd reduction(+ : sf, su, sw)
    for (std::ptrdiff_t j = 0; j < n; ++j) {
      const R dx = px[j] - xi, dy = py[j] - yi, dz = pz[j] - zi, r2 = dx * dx + dy * dy + dz * dz;
      const R gp = r2 * pw[j] + pk[j], g = r2 * wi + ki, gt = g + gp;
      const R q = R(1) / (g * gp * gt), ti = pr[j] * q, tj = ri * q;
      const R ui = ti * gp * (q * (gt + g)), uj = tj * g * (q * (gt + gp));
      sf += ti, su += ui, sw += ui * r2;
      bf[j] += tj, bu[j] += uj, bw[j] += uj * r2;
    }
    A[3 * i] += sf, A[3 * i + 1] += su, A[3 * i + 2] += sw;
  }
  for (std::ptrdiff_t j = 0; B && j < n; ++j) B[3 * (j0 + j)] += bf[j], B[3 * (j0 + j) + 1] += bu[j], B[3 * (j0 + j) + 2] += bw[j];
}

// The position derivative (fr): with dx = r_j - r_i, R^2 = |dx|^2 and P = g g' (g + g'), Phi = -3 / (2 P) and
//   d Phi / d R^2 = 3 / (2 P) (omega0_i / g + omega0_j / g' + (omega0_i + omega0_j) / (g + g')),
// so dE/dr_i = sum_j w_i rho_i w_j rho_j d Phi_ij / d R^2 2 (r_i - r_j) (i in either slot of the symmetric double sum)
//            = -3 w_i rho_i sum_j q_ij dx,  q_ij = w_j rho_j / P (omega0_i / g + ...); the sum over i vanishes.
// dE/dw_i = rho_i (beta + 1/2 F_i) + 1/2 sum_j w_j rho_j rho_i Phi_ji = rho_i (beta + F_i).
double XC::Impl::nl_kernel(const std::vector<double>& rho, const std::vector<double>& gr, std::vector<double>& vr,
                           std::vector<double>& vs, bool single, std::vector<double>* eg, std::vector<double>* fr) {
  const Grid& G = nl_grid;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  const std::size_t N = G.size();
  std::vector<std::size_t> idx;
  for (std::size_t i = 0; i < N; ++i)
    if (rho[i] >= kNlRho) idx.push_back(i);
  const std::ptrdiff_t M = (std::ptrdiff_t)idx.size();
  const double pi = 3.14159265358979323846, pi43 = 4 * pi / 3, b = f.vv10_b, C = f.vv10_C;
  const double kvv = b * 1.5 * pi * std::pow(9 * pi, -1.0 / 6), beta = std::pow(3 / (b * b), 0.75) / 32;
  std::vector<double> x(M), y(M), z(M), w0(M), kap(M), rw(M), wg(M), g2(M), F(M), U(M), W(M), Q(fr ? 3 * M : 0);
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
  // the inner points: the outer ones, or with a symmetry their images under all h operations, each with 1/h of the
  // weight. |r_i - g r_j| = |g^-1 r_i - r_j| keeps the double sum symmetric in i and j, so the formulas of the
  // potential, dE/dw and dE/dr (with respect to the unique points) are the same with the inner sum over the images
  std::vector<double> xim, yim, zim, wim, kim, rim;
  if (!nl_images.empty()) {
    const double h = (double)nl_images.size();
    for (const SymmetryOperation& g : nl_images)
      for (std::ptrdiff_t m = 0; m < M; ++m) {
        std::vector<double>* const to[3] = {&xim, &yim, &zim};
        for (int c = 0; c < 3; ++c)
          to[c]->push_back(g.W[3 * c] * x[m] + g.W[3 * c + 1] * y[m] + g.W[3 * c + 2] * z[m] + g.t[c]);
        wim.push_back(w0[m]), kim.push_back(kap[m]), rim.push_back(rw[m] / h);
      }
  }
  {
    const double *px = x.data(), *py = y.data(), *pz = z.data(), *pw = w0.data(), *pk = kap.data();
    const bool img = !nl_images.empty();
    const double *jx = img ? xim.data() : px, *jy = img ? yim.data() : py, *jz = img ? zim.data() : pz,
                 *jw = img ? wim.data() : pw, *jk = img ? kim.data() : pk, *jr = img ? rim.data() : rw.data();
    const std::ptrdiff_t Mj = img ? (std::ptrdiff_t)rim.size() : M;
    if (img && !fr) {
      // images: the inner points are others than the outer ones, so each pair is summed for its outer point only, in double
#pragma omp parallel for schedule(static) num_threads(nt)
      for (std::ptrdiff_t i = 0; i < M; ++i) {
        const double xi = px[i], yi = py[i], zi = pz[i], wi = pw[i], ki = pk[i];
        double sf = 0, su = 0, sw = 0;
#pragma omp simd reduction(+ : sf, su, sw)
        for (std::ptrdiff_t j = 0; j < Mj; ++j) {
          const double dx = jx[j] - xi, dy = jy[j] - yi, dz = jz[j] - zi, r2 = dx * dx + dy * dy + dz * dz;
          const double gp = r2 * jw[j] + jk[j], g = r2 * wi + ki, gt = g + gp;
          double t = jr[j] / (g * gp * gt);
          sf += t;
          t *= 1 / g + 1 / gt;
          su += t;
          sw += t * r2;
        }
        F[i] = -1.5 * sf, U[i] = su, W[i] = sw;
      }
    } else if (!fr) {
      // each pair of tiles once, for both its points. Round d pairs tile a with tile a + d (cyclic): every tile is then
      // once the first (sums in A) and once the second (sums in B) of a pair, so no two threads write the same element
      // and the order of the additions does not depend on the thread count
      const double* src[6] = {px, py, pz, pw, pk, rw.data()};
      std::vector<float> f[6];
      const float* fs[6];
      for (int c = 0; c < 6; ++c) f[c].assign(src[c], src[c] + M), fs[c] = f[c].data();
      const std::ptrdiff_t T = (M + kNlTile - 1) / kNlTile;
      std::vector<double> A(3 * M, 0.0), B(3 * M, 0.0), box(6 * T);
      for (std::ptrdiff_t a = 0; a < T; ++a)
        for (int c = 0; c < 3; ++c) {
          const auto [lo, hi] = std::minmax_element(src[c] + a * kNlTile, src[c] + std::min(M, (a + 1) * kNlTile));
          box[6 * a + c] = *lo, box[6 * a + 3 + c] = *hi;
        }
      const auto far = [&](std::ptrdiff_t a, std::ptrdiff_t b) {
        double r2 = 0;
        for (int c = 0; c < 3; ++c) {
          const double d = std::max({0.0, box[6 * a + c] - box[6 * b + 3 + c], box[6 * b + c] - box[6 * a + 3 + c]});
          r2 += d * d;
        }
        return r2 > kNlFar * kNlFar;
      };
#pragma omp parallel num_threads(nt)
      for (std::ptrdiff_t d = 0; d <= T / 2; ++d) {
#pragma omp for schedule(static)
        for (std::ptrdiff_t a = 0; a < T; ++a) {
          const std::ptrdiff_t b = (a + d) % T;
          if (2 * d == T && a >= b) continue;  // the last round of an even T names every pair twice
          const std::ptrdiff_t i0 = a * kNlTile, i1 = std::min(M, i0 + kNlTile), j0 = b * kNlTile, j1 = std::min(M, j0 + kNlTile);
          if (single || far(a, b)) nl_tiles(fs, i0, i1, j0, j1, A.data(), d > 0 ? B.data() : nullptr);
          else nl_tiles(src, i0, i1, j0, j1, A.data(), d > 0 ? B.data() : nullptr);
        }
      }
      for (std::ptrdiff_t i = 0; i < M; ++i)
        F[i] = -1.5 * (A[3 * i] + B[3 * i]), U[i] = A[3 * i + 1] + B[3 * i + 1], W[i] = A[3 * i + 2] + B[3 * i + 2];
    } else {
      // the same sums and those of the position derivative (one pass per gradient: no need to share the loop above)
      double* pq = Q.data();
#pragma omp parallel for schedule(static) num_threads(nt)
      for (std::ptrdiff_t i = 0; i < M; ++i) {
        const double xi = px[i], yi = py[i], zi = pz[i], wi = pw[i], ki = pk[i];
        double sf = 0, su = 0, sw = 0, qx = 0, qy = 0, qz = 0;
#pragma omp simd reduction(+ : sf, su, sw, qx, qy, qz)
        for (std::ptrdiff_t j = 0; j < Mj; ++j) {
          const double dx = jx[j] - xi, dy = jy[j] - yi, dz = jz[j] - zi, r2 = dx * dx + dy * dy + dz * dz;
          const double gp = r2 * jw[j] + jk[j], g = r2 * wi + ki, gt = g + gp;
          const double t = jr[j] / (g * gp * gt), ig = 1 / g, igt = 1 / gt;
          sf += t;
          const double u = t * (ig + igt);
          su += u;
          sw += u * r2;
          const double q = t * (wi * ig + jw[j] / gp + (wi + jw[j]) * igt);
          qx += q * dx, qy += q * dy, qz += q * dz;
        }
        F[i] = -1.5 * sf, U[i] = su, W[i] = sw;
        pq[3 * i] = qx, pq[3 * i + 1] = qy, pq[3 * i + 2] = qz;
      }
    }
  }
  // per point: e = beta + F / 2, dE/d rho and dE/d sigma (sigma = |grad rho|^2 of the total density)
  vr.assign(N, 0.0), vs.assign(N, 0.0);
  if (eg) eg->assign(N, 0.0);
  if (fr) fr->assign(3 * N, 0.0);
  double E = 0;
  for (std::ptrdiff_t m = 0; m < M; ++m) {
    const std::size_t i = idx[m];
    const double R = rho[i];
    const double dw0_dr = (0.5 * pi43 * R - 2 * wg[m]) / w0[m];  // rho d omega0 / d rho
    const double dw0_dg = C * g2[m] / (R * R * R * w0[m]);       // rho d omega0 / d sigma
    E += rw[m] * (beta + 0.5 * F[m]);
    vr[i] = beta + F[m] + 1.5 * (U[m] * kap[m] / 6 + W[m] * dw0_dr);
    vs[i] = 1.5 * W[m] * dw0_dg;
    if (eg) (*eg)[i] = R * (beta + F[m]);
    for (int c = 0; fr && c < 3; ++c) (*fr)[3 * i + c] = -3 * rw[m] * Q[3 * m + c];
  }
  return E;
}

// dE_nl/dR at fixed D: the Pulay term of a GGA with vrho = vr, g_s = 2 vs grad rho (both spins), on the VV10 grid; with
// grid_response also the points moving with their atoms (through the density and the kernel's distances) and the
// Becke weights of the VV10 grid, i.e. the exact derivative of nl_evaluate's quadrature.
void XC::Impl::nl_gradient(const Molecule& mol, const std::vector<Matrix>& D, bool grid_response,
                           const std::vector<int>& bf_atom, double* out) {
  Timer tm("gradient_xc_nl");
  const Grid& G = nl_grid;
  if (grid_response && G.atom.size() != G.size()) throw std::logic_error("XC::gradient: the VV10 grid has no atom indices");
  const int ns = (int)D.size(), nt = threads > 0 ? threads : omp_get_max_threads();
  const std::size_t na = mol.atoms.size(), nblk = G.nblocks(), N = G.size();
  std::vector<double> rho, gr, vr, vs, eg, fr;
  nl_density(D, rho, gr);
  nl_kernel(rho, gr, vr, vs, false, grid_response ? &eg : nullptr, grid_response ? &fr : nullptr);
  std::vector<double> gb(nblk * 3 * na, 0.0);  // per block, summed in block order
  OmpExceptions ex;
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<double> ao, vrb, gv, Dl, X, fj;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t kk = 0; kk < (std::ptrdiff_t)nblk; ++kk)
      ex.run([&] {
        const std::size_t k = (std::size_t)kk, p0 = G.block[k], np = G.block[k + 1] - p0, nb = nl_bfs[k].size();
        if (nb == 0) return;
        bool any = false;
        for (std::size_t p = 0; p < np; ++p) any = any || rho[p0 + p] >= kNlRho;
        if (!any) return;  // vr = vs = 0 at every point
        ao.resize(bite::ao_ncomp(2) * np * nb);
        bite::ao_values(basis, nl_shells[k], np, &G.xyz[3 * p0], 2, ao.data());
        const Block B{ao.data(), np, nb, nl_bfs[k], &G.w[p0], 1};
        vrb.resize(ns * np), gv.resize(ns * 3 * np);
        for (int s = 0; s < ns; ++s)
          for (std::size_t p = 0; p < np; ++p) {
            vrb[p * ns + s] = vr[p0 + p];
            for (int c = 0; c < 3; ++c) gv[(s * 3 + c) * np + p] = 2 * vs[p0 + p] * gr[3 * (p0 + p) + c];
          }
        pulay_block(B, D, ns == 2 ? 1.0 : 2.0, vrb.data(), gv.data(), nullptr, bf_atom,
                    grid_response ? &G.atom[p0] : nullptr, &gb[k * 3 * na], Dl, X, fj);
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  for (std::size_t k = 0; k < nblk; ++k)
    for (std::size_t i = 0; i < 3 * na; ++i) out[i] += gb[k * 3 * na + i];
  if (!grid_response) return;
  for (std::size_t i = 0; i < N; ++i)
    for (int c = 0; c < 3; ++c) out[3 * G.atom[i] + c] += fr[3 * i + c];
  becke_weight_gradient(mol, G, eg, threads, out);
}

}  // namespace dusk::dft
