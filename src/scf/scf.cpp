#include "dusk/scf.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <tuple>
#include <utility>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"
#include "core/rss.hpp"
#include "core/symmetry.hpp"
#include "cosx/cosx.hpp"
#include "guess/sad.hpp"
#include "guess/small_basis.hpp"
#include "scf/diis.hpp"
#include "scf/fock.hpp"
#include "hessian/analytic_context.hpp"
#include "scf/gradient.hpp"
#include "integrals/jk_builders.hpp"
#include "scf/rohf.hpp"
#include "scf/soscf.hpp"
#include "scf/timers.hpp"
#include "scf/trah.hpp"
#include "solvent/pcm.hpp"

namespace dusk {
namespace {

// SecondOrder::Auto hands over to TRAH when DIIS has not halved the commutator in kPatience iterations, or when the
// energy is lost: kLostRise above the lowest energy of the run (NoSpherA2's rescue_rise_), or kQuadraticRise above
// it once the commutator has been below kQuadraticRegion, where a converging DIIS no longer climbs.
constexpr double kNearDependence = 1e-6;  // smallest kept overlap eigenvalue below which near_linear_dependence is set
// below it the density-change criteria are judged in the orthonormal basis: at s_kept = 1.4e-6 (two-centre test basis,
// threshold 1e-6) the AO measure still stalled at 8e-6 rms with E and the commutator converged. Of the fast tests only
// "input: per-atom shells" (water, 1.2e-5) lies between 1e-6 and 1e-4: same energy and iteration count with either measure
constexpr double kOrthonormalDensity = 1e-4;
// Options::xc_coarse_level: Hessian products take the coarse grid's kernel above this commutator only (below it the steps
// stalled at 3e-6 for a near-degenerate Fe(II) aqua ion); the coarse Fock matrices end after kCoarsePatience iterations
// that did not halve the commutator
constexpr double kCoarseHessian = 1e-3;
constexpr int kCoarsePatience = 4;
// below these commutators only: the stale rule for the COSX and XC grids (a metal complex may take iterations at 0.1 to 1 to
// get going) and no line search after a cleared history
constexpr double kCosxStale = 1e-2, kLineSearchComm = 1e-2;
// commutator thresholds from here on take K of the late density changes from the coarse COSX grid (FockModel::coarse_differences);
// tighter runs (finite differences, response) stay on the final grid
constexpr double kCosxDifferences = 1e-6;  // and stay with the coarse XC grid and its correction (Options::xc_grid_final)
constexpr int kPatience = 10;
// a cold start is not lost by kLostRise before iteration kLostFrom: ferrocene, Ni(CO)4 and MnO4- PBE overshoot once at
// iteration 3 and DIIS brings them back (24 s with the hand-over, 7 s without, ferrocene def2-TZVP)
constexpr int kLostFrom = 8;
constexpr double kLostRise = 1.0, kQuadraticRise = 1e-4, kQuadraticRegion = 1e-2;
// dynamic damping starts on an energy rise of more than this, or on a density change that reverses without shrinking
constexpr double kDampRise = 1e-4;
// a density that swings back and forth is damped only above this commutator: below it the damping saved no iteration in 40
// runs (HF, 7 functionals, 8 molecules), but its density of high rank made K and the density on the grid several times dearer.
// Closed shells without perturbations only: open shells may owe their state to the path (quintet Fe(H2O)6 2+ r2SCAN 3e-4 Eh higher)
constexpr double kSloshComm = 1e-3;
// the first step's line model, meta-GGA only: XC curvature as the secant from D over this fraction of the Roothaan step
// (about where the minimum lies: 0.07-0.09 of the step for alanine PBE and r2SCAN)
constexpr double kStepSecant = 0.1;
// NoSpherA2's SCF_solver: the energy rise a Fock build's noise explains (occ::qm::SecondOrderSettings::noise); the
// stability analysis (response builds at most, saddle points followed per run); TRAH -> DIIS hand-offs without a lower
// energy or a halved gradient that end the run; SOSCF entries per run; the hand-over commutator of check_hessian
constexpr double kNoise = 1e-8;
// COSX with the overlap fit: the fitted K is no derivative of its energy, which so rises next to the solution. CsF B3LYP/def2-TZVP:
// 1.2e-7 Eh from a commutator of 2e-4 to 2e-6, which the solvers took back every time, 54 iterations without convergence
constexpr double kCosxFitNoise = 3e-7;
constexpr int kStabilityProducts = 40, kStabilityFollows = 2, kStallHandoffs = 2, kSoscfEntries = 3;
// the residual at which the stability analysis accepts its lowest Ritz pair. A converged Ritz pair need not be the
// lowest: at the broken-symmetry UHF saddle of singlet O2 (def2-SVP, -149.4616539674) a residual of 1e-3 accepted the
// zero mode of the rotation about the bond (-3.7e-7, residual 5.4e-4) and missed the eigenvalue -0.073; at 1e-5 the
// search goes on and finds it (13 to 16 response builds instead of 7 to 12)
constexpr double kStabilityResidual = 1e-5;
constexpr double kCheckHessianStart = 1e-2;
constexpr double kPreviewSafety = 3;  // on the density change of the diagonal step to come where the model Hessian judges by it
constexpr double kModelShare = 0.6;   // SOSCF with the model Hessian ends at this share of max_iterations at the latest
constexpr double kModelStart = 3e-2;  // SOSCF with the model Hessian, closed shells: the commutator it starts at
// The resolution of the total energy, in units of the rounding of |E| (machine epsilon * |E|): E is a sum of terms of
// ~|E| each, and J/K and the dot products round in a thread-dependent order. Measured (#38, alanine RHF/def2-SVP,
// |E| = 321.6 Eh, 2 threads): with the density converged (commutator 1e-13) |dE| still scattered up to 2.0e-11 Eh
// (280 of these units) between iterations; this resolution is 7.1e-11 Eh there.
constexpr double kEnergyResolutionUlps = 1000;
// The noise floor of a model term (NoSpherA2's XCW criterion, SuperSugar def2-SVP at lambda 0.67): under second order
// the target quantity scattered by +-3e-7 Eh between iterations with steps predicted to gain 1e-11, and commutator,
// gradient and largest density change stayed at 1.2-1.6 times their thresholds for 100 iterations. A run whose worst
// criterion stays within kFloorFactor of its threshold for kFloorIterations such iterations, with the energy rising beyond
// ten times the predicted change at least twice there (a step without noise misses its prediction by less), stops there
constexpr int kFloorIterations = 4;
constexpr double kFloorFactor = 10;
// Options::ri_mixed_precision: single-precision K while the last commutator is above max(kMixedComm, kMixedFactor x its
// threshold); with perturbations above 1e-4 and 100 x. The K error (relative ~1e-6, a commutator error of ~1e-6 on sucrose) is then two orders below the commutator.
// kMixedEnergy: the allowance for the error of the energy of such a build in the kQuadraticRise test; kMixedStall: the
// single-precision Fock matrices leave the DIIS subspace after a double-precision iteration with commutator above
// kMixedStall x the previous one
constexpr double kMixedComm = 3e-5, kMixedFactor = 30, kMixedEnergy = 5e-5, kMixedStall = 0.8;
// Options::cosx_grid_schedule: COSX K on the coarse grid from a cold start until the commutator first falls below
// kCosxSwitch (or the run leaves DIIS), then on the final grid. The guess Fock matrix and the step length of the first
// iteration use the coarse grid too. Below 1e-4 the coarse-grid iterations stop helping: the first final-grid
// iteration starts at a commutator of 4e-5 (sucrose, alanine def2-SVP) to 3e-4 (water aug-cc-pVTZ) whatever came before
constexpr double kCosxSwitch = 1e-4;
// K of the final grid once more below this commutator if it was taken above 3 kCosxSwitch: the energy of MnO4- HF/def2-TZVP differed
// by 4e-6 Eh with the density it had been taken at
constexpr double kCosxRenew = 2e-5;
// FockModel::low_precision_k for a scope
struct LowK {
  FockModel& m;
  LowK(FockModel& model, bool on) : m(model) { m.low_precision_k = on; }
  ~LowK() { m.low_precision_k = false; }
  LowK(const LowK&) = delete;
  LowK& operator=(const LowK&) = delete;
};

// A density further from invariance than these drops the symmetry: kColdAsymmetry for a SAD or SmallBasis guess,
// kGuessAsymmetry for a read one (a real, weakly broken state had 5.6e-3, invariant states on a grid at most 2.7e-4); a
// run that dropped it for a density and converges below kGuessAsymmetry gets it back. A read guess above kStartAsymmetry
// is averaged: up to kDensityAsymmetry the warm start stays, above it DIIS starts from it.
constexpr double kColdAsymmetry = 1e-2, kGuessAsymmetry = 1e-3, kStartAsymmetry = 1e-10;
// An operation stays with a perturbation whose Fock matrix it changes by at most this times the largest element, and by
// at most this absolutely once multiplied by the strength; kTermNoise: a matrix that is zero to rounding is invariant
constexpr double kTermResidual = 1e-8, kTermNoise = 1e-12;
// FockModel::symmetric_response for a scope: the second-order steps stay among the invariant densities
struct SymmetricResponse {
  FockModel& m;
  explicit SymmetricResponse(FockModel& model) : m(model) { m.symmetric_response = true; }
  ~SymmetricResponse() { m.symmetric_response = false; }
  SymmetricResponse(const SymmetricResponse&) = delete;
  SymmetricResponse& operator=(const SymmetricResponse&) = delete;
};

// Result::run_stamp: a process-wide counter, so that no two run() calls of any SCF objects share a stamp
std::uint64_t next_run_stamp() {
  static std::atomic<std::uint64_t> counter{0};
  return ++counter;
}

Matrix occupied(const Matrix& C, int nocc) {
  Matrix Co(C.rows, nocc);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (int j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  return Co;
}

Matrix occupied_density(const Matrix& C, int nocc) {
  if (nocc == 0) return Matrix(C.rows, C.rows);
  const Matrix Co = occupied(C, nocc);
  return la::gemm(Co, false, Co, true);
}

// C (C^T S C)^-1/2: S-orthonormal orbitals closest to C (Loewdin)
Matrix orthonormalise(const Matrix& C, const Matrix& S) {
  std::vector<double> w;
  const Matrix U = la::eigh(la::gemm(la::gemm(C, true, S, false), false, C, false), w);
  Matrix Uw = U;
  for (std::size_t i = 0; i < Uw.rows; ++i)
    for (std::size_t j = 0; j < Uw.cols; ++j) Uw(i, j) /= std::sqrt(w[j]);
  return la::gemm(C, false, la::gemm(Uw, false, U, true), false);
}

// Orbitals diagonalising F within the occupied and within the virtual space (the density stays), eps per block
void canonicalise(Matrix& C, const Matrix& F, int nocc, std::vector<double>& eps) {
  eps.clear();
  Matrix out(C.rows, C.cols);
  for (int blk = 0; blk < 2; ++blk) {
    const std::size_t j0 = blk ? nocc : 0, j1 = blk ? C.cols : nocc;
    if (j1 == j0) continue;
    Matrix B(C.rows, j1 - j0);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) B(i, j - j0) = C(i, j);
    std::vector<double> w;
    const Matrix R = la::gemm(B, false, la::eigh(la::gemm(la::gemm(B, true, F, false), false, B, false), w), false);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) out(i, j) = R(i, j - j0);
    eps.insert(eps.end(), w.begin(), w.end());
  }
  C = std::move(out);
}

// Natural orbitals of the density D (S D S c = n S c through X, by decreasing occupation): with the first nocc of them
// occupied, the idempotent density closest to a damped D (NoSpherA2's natural_orbitals); the caller makes them
// semicanonical, so that their Fock diagonal preconditions the rotations
Matrix natural_orbitals(const Matrix& D, const Matrix& S, const Matrix& X) {
  const Matrix SX = la::gemm(S, false, X, false);
  std::vector<double> w;
  const Matrix V = la::eigh(la::gemm(la::gemm(SX, true, D, false), false, SX, false), w);
  Matrix Vr(V.rows, V.cols);
  for (std::size_t i = 0; i < V.rows; ++i)
    for (std::size_t j = 0; j < V.cols; ++j) Vr(i, j) = V(i, V.cols - 1 - j);
  return la::gemm(X, false, Vr, false);
}

// Options that would divide by zero, loop forever or silently mean something else are rejected here, for the C++ and the C API alike
void validate(const Options& o) {
  auto bad = [](const char* what) { throw std::invalid_argument(std::string("Options: ") + what); };
  if (o.max_iterations < 1) bad("max_iterations must be >= 1");
  if (o.diis_size < 1) bad("diis_size must be >= 1");
  if (o.full_rebuild_every < 1) bad("full_rebuild_every must be >= 1");  // (it - 1) % 0 otherwise
  if (!(o.damping >= 0 && o.damping < 1)) bad("damping must be in [0, 1)");
  if (!(o.level_shift >= 0)) bad("level_shift must be >= 0");
  if (o.threads < 0) bad("threads must be >= 0 (0 = OpenMP default)");
  if (!(o.memory_mb > 0)) bad("memory_mb must be > 0");
  if (!(o.spill_write_seconds >= 0)) bad("spill_write_seconds must be >= 0 (0 = no limit)");
  if (!(o.integral_threshold > 0)) bad("integral_threshold must be > 0");
  if (!(o.hessian_threshold >= 0)) bad("hessian_threshold must be >= 0 (0 = integral_threshold)");
  if (!(o.linear_dependence >= 0)) bad("linear_dependence must be >= 0");
  if (o.method.empty()) bad("method is empty");
  if (!(o.soscf_start > 0)) bad("soscf_start must be > 0");
  if (!(o.second_order_start >= 0)) bad("second_order_start must be >= 0");
  if (o.rescues < 0) bad("rescues must be >= 0");
  if (o.trah_refine_steps < 0) bad("trah_refine_steps must be >= 0");
  if (!(o.level_shift_off >= 0)) bad("level_shift_off must be >= 0");
  if (!(o.damping_off >= 0)) bad("damping_off must be >= 0");
  if (!(o.full_rebuild_drop == 0 || o.full_rebuild_drop > 1)) bad("full_rebuild_drop must be 0 (off) or > 1");
  if (!std::isfinite(o.broken_symmetry)) bad("broken_symmetry must be finite");
  if (o.solvent.active()) (void)solvent_eps(o.solvent);  // an unknown name or eps <= 1 throws std::invalid_argument
  if (!(std::isfinite(o.light_speed) && o.light_speed > 0)) bad("light_speed must be finite and > 0");
}

TimerTable& last_timers() {
  thread_local TimerTable t;
  return t;
}

void print_timers(const TimerTable& t) {
  std::printf("%-22s %8s %12s %12s\n", "section", "calls", "excl_s", "incl_s");
  for (const auto& e : t.entries())
    std::printf("%-22s %8ld %12.4f %12.4f%s\n", e.name, e.calls, e.excl, e.incl, e.cpu ? "  (cpu-s summed over threads)" : "");
}

}  // namespace

struct SCF::Impl {
  TimerTable timers;  // first member: used by the constructor body and by run()
  Molecule mol;
  bite::Basis basis;
  Options opt;
  Matrix S, H;
  int nalpha = 0, nbeta = 0;
  std::vector<Term> terms;
  // what the FockModel evaluates: `terms`, then the PCM term of Options::solvent (refreshed at the start of each run())
  std::vector<Term> model_terms;
  std::shared_ptr<Perturbation> pcm;
  std::tuple<std::string, double, SolventModel, int, double, double> pcm_key;
  std::optional<Wavefunction> start;
  std::optional<bite::Basis> aux, hessian_aux, guess_basis;
  std::function<void(const IterationInfo&)> on_iteration;
  JKCallback jk_hook;  // SCF::set_jk_builder; the FockModel is made with it, set_jk_builder drops the model
  std::function<void(std::vector<Matrix>&)> projector;  // SCF::set_fock_projector
  Trah::Memory trah_memory;  // the preconditioner's J/K part of the Hessian, carried to the next run of a scan
  // Result::run_stamp of the last run() that returned (0: none, or the last run() threw), and the perturbation
  // strengths it ran with; SCF::gradient compares both
  std::uint64_t run_stamp = 0;
  std::vector<double> run_strengths;

  std::vector<bite::EcpCenter> ecp;
  // SCF::set_symmetry (null: none), and the group the last run() ended with (null: none; what gradient() projects with)
  std::shared_ptr<const SymmetryGroup> group, run_group;
  std::shared_ptr<const BasisSymmetry> basis_symmetry;
  void set_symmetry(const std::vector<SymmetryOperation>& ops, const Molecule& m) {
    std::shared_ptr<const SymmetryGroup> g;
    std::shared_ptr<const BasisSymmetry> b;
    if (!ops.empty()) {
      g = std::make_shared<const SymmetryGroup>(ops, m);
      b = std::make_shared<const BasisSymmetry>(*g, basis);
    }
    group = std::move(g), basis_symmetry = std::move(b);
  }
  // Kept across run(): the J/K builders and XC grid (in the FockModel), rebuilt when the options they were made for
  // change; S and H, recomputed when the integral threshold changes. set_aux_basis and set_ecp drop the model.
  using ModelKey = std::tuple<std::string, Reference, JKMethod, double, double, std::string, int, int, int, bool, bool, int,
                              std::string, Spill, double, int, bool, bool, GridPruning, int, double, bool>;
  std::unique_ptr<FockModel> fock;
  ModelKey fock_key;
  double h_threshold = 0;
  // the one-electron Hamiltonian H was built for these (init() again when they change)
  Relativity h_relativity = Relativity::None;
  double h_light_speed = 0;
  static constexpr const char* kX2CEcp =
      "Relativity::X2C needs an all-electron basis: ECPs replace the core that X2C describes (docs/x2c.md)";
  bool h_stale() const {
    return opt.integral_threshold != h_threshold || opt.relativity != h_relativity ||
           (opt.relativity != Relativity::None && opt.light_speed != h_light_speed);
  }
  ModelKey model_key() const {
    return {opt.method, opt.reference, opt.jk, opt.integral_threshold, opt.memory_mb, opt.eri_file, opt.grid_level, opt.grid_radial_points,
            opt.threads, opt.ri_single_precision, opt.hessian_df, opt.nl_grid_level, opt.scratch_dir, opt.spill, opt.spill_write_seconds,
            opt.cosx_grid_level, opt.cosx_overlap_fit, opt.cosx_grid_schedule, opt.grid_pruning, opt.xc_coarse_level, opt.hessian_threshold,
            opt.ri_rsh_one_tensor};
  }

  Impl(Molecule m, bite::Basis b, Options o) : mol(std::move(m)), basis(std::move(b)), opt(std::move(o)) { init(); }

  /// The checks SCF::gradient and hessian_analytic share; `who` starts every message
  void check_derivative(const Result& r, const std::string& who);

  void set_ecp(std::vector<bite::EcpCenter> centers) {
    if (centers.empty()) return;  // nothing changes, not even the bits of H
    if (opt.relativity != Relativity::None) throw std::invalid_argument(kX2CEcp);
    std::vector<int> nc(mol.atoms.size(), 0);
    for (const auto& c : centers) {
      if (c.atom < 0 || c.atom >= (int)mol.atoms.size()) throw std::invalid_argument("set_ecp: EcpCenter::atom out of range");
      if (nc[c.atom] != 0) throw std::invalid_argument("set_ecp: two ECP centres on one atom");
      if (c.potential.ncore < 0 || c.potential.ncore > mol.atoms[c.atom].Z)
        throw std::invalid_argument("set_ecp: ncore exceeds the atomic number");
      nc[c.atom] = c.potential.ncore;
    }
    if (group) {  // the cores are part of what makes atoms equivalent
      Molecule m = mol;
      m.ncore = nc;
      set_symmetry(std::vector<SymmetryOperation>(group->ops()), m);
    }
    mol.ncore = std::move(nc);
    ecp = std::move(centers);
    init();
  }

  // electron counts, S, and H = T + V_nuc(z_eff) + ECP
  void init() {
    const int nel = mol.nelectrons(), unpaired = mol.multiplicity - 1;
    if (nel < 0 || unpaired < 0 || unpaired > nel || (nel + unpaired) % 2 != 0)
      throw std::invalid_argument("charge and multiplicity do not fit the number of electrons");
    nalpha = (nel + unpaired) / 2;
    nbeta = nel - nalpha;
    fock.reset();  // holds the nuclear repulsion and refers to H
    run_stamp = 0;  // H or z_eff (set_ecp) changed: no earlier Result fits any more (source_gradient checks only the stamp)
    h_threshold = opt.integral_threshold;
    if (opt.relativity != Relativity::None && !ecp.empty()) throw std::invalid_argument(kX2CEcp);
    h_relativity = opt.relativity;
    h_light_speed = opt.light_speed;
    for (std::size_t i = 0; i < mol.atoms.size(); ++i) {
      for (double x : mol.atoms[i].position)
        if (!std::isfinite(x)) throw std::invalid_argument("atom " + std::to_string(i) + " has a non-finite coordinate");
      for (std::size_t j = 0; j < i; ++j) {
        double r2 = 0;
        for (int k = 0; k < 3; ++k) r2 += std::pow(mol.atoms[i].position[k] - mol.atoms[j].position[k], 2);
        if (r2 < 1e-12) throw std::invalid_argument("atoms " + std::to_string(j) + " and " + std::to_string(i) + " coincide");
      }
    }
    std::vector<bite::PointCharge> nuclei;
    for (std::size_t i = 0; i < mol.atoms.size(); ++i) nuclei.push_back({mol.z_eff(i), mol.atoms[i].position});
    const TimerScope scope(timers);
    Timer tm("one_electron");
    OneElectron oe = one_electron(basis, nuclei, opt);
    S = std::move(oe.S);
    H = std::move(oe.T);
    la::axpy(H, 1.0, oe.V);
    if (!ecp.empty()) {
      Timer te("ecp");
      bite::ExecOptions e;
      e.nthreads = opt.threads;
      Matrix U(basis.nbf(), basis.nbf());
      U.a = bite::ecp(basis, ecp, e);
      la::axpy(H, 1.0, U);
    }
  }

  Result run();
};

Result SCF::Impl::run() {
  const TimerScope scope(timers);
  run_stamp = 0;  // a run() that throws leaves no Result that SCF::gradient accepts
  validate(opt);
  if (h_stale()) init();
  if (opt.hessian_df && !hessian_aux) throw std::invalid_argument("Options::hessian_df needs an auxiliary basis: call SCF::set_hessian_aux_basis");
  // ROHF: WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET; read the warning at the top of src/scf/rohf.hpp before
  // touching any rohf branch. Held as an unrestricted wavefunction whose spin blocks carry the same orbitals.
  const bool rohf = opt.reference == Reference::RestrictedOpen;
  const bool uhf = opt.reference != Reference::Restricted;
  if (!uhf && nalpha != nbeta) throw std::invalid_argument("RHF needs a closed shell, use Reference::Unrestricted (dusk_cli: reference=uhf)");
  if (opt.guess == Guess::Read && !start) throw std::invalid_argument("Guess::Read: no wavefunction, call SCF::set_guess");
  const int ns = uhf ? 2 : 1, nocc[2] = {nalpha, nbeta};
  const std::size_t n = basis.nbf();
  double s_kept = 0;
  const Matrix X = la::orthogonalizer(S, opt.linear_dependence, &s_kept);
  const bool near_dep = s_kept < kNearDependence;  // see Result::near_linear_dependence
  // P = X^T S D S X: the AO density amplifies rounding noise along overlap eigenvectors of eigenvalue s by 1/s, and
  // with s ~ 1e-7 its change never fell below 1e-4 (rms) although P, E and the commutator had converged (#18)
  const bool ortho_dP = s_kept < kOrthonormalDensity;
  const Matrix SX = ortho_dP ? la::gemm(S, false, X, false) : Matrix();
  if (near_dep && opt.verbosity >= 1)
    std::printf("     warning: the overlap matrix is nearly singular (smallest kept eigenvalue %.1e): density changes are judged in the orthonormal basis, rounding noise in E and the commutator grows as 1/eigenvalue\n", s_kept);
  if (X.cols < (std::size_t)nalpha) throw std::runtime_error("fewer orbitals than electrons");
  if (opt.solvent.active()) {  // made again when its options change; reads z_eff and the thread count at each call
    const auto key = std::make_tuple(opt.solvent.name, opt.solvent.eps, opt.solvent.model, opt.solvent.lebedev_points,
                                     opt.solvent.radii_scale, opt.solvent.probe_radius);
    if (!pcm || key != pcm_key) {
      pcm.reset();
      pcm = make_pcm(mol, basis, opt, opt.solvent);
      pcm_key = key;
    }
  } else {
    pcm.reset();
  }
  model_terms = terms;
  if (pcm) model_terms.push_back({pcm, 1.0, true});
  if (!fock || fock_key != model_key()) {
    fock.reset();  // free the old integrals before the new ones are made
    fock = std::make_unique<FockModel>(mol, basis, aux ? &*aux : nullptr, opt, H, model_terms, uhf, jk_hook,
                                       hessian_aux ? &*hessian_aux : nullptr,
                                       group && group->order() > 1 && !jk_hook && opt.broken_symmetry == 0 && !rohf);
    fock_key = model_key();
  }
  FockModel& model = *fock;
  // Symmetry (docs/symmetry.md): the group of this run, which perturbations and densities can only shrink or end
  const std::shared_ptr<const SymmetryGroup> memory_group = std::move(run_group);  // of the run trah_memory is from; leaves it null
  std::shared_ptr<const SymmetryGroup> run_ops = group;
  // a group of order 1 is no symmetry
  std::shared_ptr<const BasisSymmetry> sym = group && group->order() > 1 ? basis_symmetry : nullptr;
  if (sym && (jk_hook || opt.broken_symmetry != 0 || rohf)) {
    if (opt.verbosity >= 1)
      std::printf("     symmetry ignored: %s\n", jk_hook ? "J/K come from set_jk_builder"
                  : rohf ? "Reference::RestrictedOpen" : "broken_symmetry is set");
    sym.reset();
  }
  // a symmetry was asked for: the checks for a saddle point are stricter, also if the run ends without it
  const bool symmetry_set = bool(sym);
  if (sym) {
    const double s = sym->asymmetry(S, opt.threads), h = sym->asymmetry(H, opt.threads);
    auto text = [](double v) { char b[32]; std::snprintf(b, sizeof b, "%.2e", v); return std::string(b); };
    const std::string what = " is not invariant under the symmetry, residual ";
    if (!(s <= 1e-10)) throw std::invalid_argument("the overlap matrix" + what + text(s));
    if (!(h <= 1e-8)) throw std::invalid_argument("the core Hamiltonian" + what + text(h));
  }
  model.set_symmetry(sym, run_ops);
  model.orthogonaliser = &X;
  model.symmetric_response = false;
  struct Unset {  // the model outlives this run, the group of the run does not
    FockModel& m;
    ~Unset() { m.set_symmetry(nullptr), m.orthogonaliser = nullptr; }
  } unset{model};
  Result r;
  r.smallest_overlap_eigenvalue = s_kept, r.near_linear_dependence = near_dep;
  auto asymmetry = [&](const std::vector<Matrix>& Ds) {
    double a = 0;
    for (const Matrix& d : Ds) {
      const double x = sym->asymmetry(d, opt.threads);
      if (!std::isfinite(x)) return x;  // std::max would lose it
      a = std::max(a, x);
    }
    return a;
  };
  auto average = [&](std::vector<Matrix>& Ds) {
    for (Matrix& d : Ds) d = sym->average(d, opt.threads);
  };
  // the group a density ended the use of, kept until the run converges to an invariant density again (once per run)
  std::shared_ptr<const BasisSymmetry> restorable;
  bool restored = false;  // or the drop is final for another reason (a term)
  // A non-finite density is not a matter of symmetry: it goes on, silently, as a run without one does
  auto drop_symmetry = [&](double a, const char* what = "a spin density has asymmetry",
                           const char* why = "a partly filled degenerate level or a broken-symmetry spin state is the usual reason") {
    r.symmetry_broken = std::isfinite(a);
    if (r.symmetry_broken && opt.verbosity >= 1)
      std::printf("     warning: symmetry dropped for the rest of the run: %s %.1e (%s)\n", what, a, why);
    if (r.symmetry_broken && !restored) restorable = sym;
    model.set_symmetry(nullptr);
    sym.reset();
  };
  // Options::xc_coarse_level; not with a symmetry: the unique atoms' grid is small already, and the fixed correction
  // between the two grids is made for whole ones
  const bool xc_schedule = model.has_xc() && opt.xc_coarse_level > 0 && opt.xc_coarse_level < opt.grid_level && !symmetry_set;
  const bool occ_k = opt.ri_occ_k_from > 0 && (int)basis.nbf() >= opt.ri_occ_k_from;
  model.low_precision_response = opt.ri_mixed_precision;
  model.project = projector;
  const int builds0 = model.builds, responses0 = model.responses, responses_df0 = model.responses_df;
  for (const Term& t : model_terms) t.p->strength_changed(t.strength);

  std::vector<Matrix> D(ns), C(ns), F(ns);
  std::vector<std::vector<double>> eps(ns);

  auto diagonalise = [&](int s, const Matrix& Fs, double shift) {
    Timer tm("fock_diag");
    Matrix Fl = Fs;
    if (shift != 0.0) {
      // raise the virtual space: S - S P S, P = C_occ C_occ^T of the orbitals of the last diagonalisation (NoSpherA2:
      // S C_v C_v^T S). The density D can be a damped mix, not idempotent; S - S D S then also shifts part of the occupied
      // space and slows the convergence
      const bool own = C[s].rows == n && C[s].cols >= (std::size_t)nocc[s] && nocc[s] > 0;
      const Matrix SD = la::gemm(S, false, own ? occupied_density(C[s], nocc[s]) : D[s], false);
      la::axpy(Fl, shift, S);
      la::axpy(Fl, -shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[s], C[s]);
    for (std::size_t i = nocc[s]; shift != 0.0 && i < eps[s].size(); ++i) eps[s][i] -= shift;
  };
  // ROHF (experimental, see rohf.hpp): F C = S C eps for the effective Fock matrix Fe, the same orbitals in both spin
  // blocks; a level shift raises the virtuals of each spin by half of it (NoSpherA2: both blocks shifted, then their mean)
  auto diagonalise_rohf = [&](const Matrix& Fe, double shift) {
    Timer tm("fock_diag");
    Matrix Fl = Fe;
    for (int s = 0; s < 2 && shift != 0.0; ++s) {
      const Matrix SD = la::gemm(S, false, D[s], false);
      la::axpy(Fl, 0.5 * shift, S);
      la::axpy(Fl, -0.5 * shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[0], C[0]);
    C[1] = C[0], eps[1] = eps[0];
  };
  auto effective_fock = [&] { return rohf::effective_fock(F, C[0], S, nalpha, nbeta); };
  auto mean_fock = [&](const std::vector<Matrix>& Fs) {
    Matrix Fm = Fs[0];
    la::axpy(Fm, 1.0, Fs[1]);
    for (double& v : Fm.a) v *= 0.5;
    return Fm;
  };
  // C semicanonical in F within the occupied and the virtual block; ROHF: in the mean Fock matrix within c, o, v
  auto semicanonical = [&] {
    if (rohf) {
      rohf::canonicalise(C[0], mean_fock(F), nalpha, nbeta, eps[0]);
      C[1] = C[0], eps[1] = eps[0];
    } else
      for (int s = 0; s < ns; ++s) canonicalise(C[s], F[s], nocc[s], eps[s]);
  };
  // the start of a hand-over to SOSCF or second order: the natural orbitals of the densities Ds, semicanonical in the
  // current F; ROHF: of the total density (occupations 2, 1, 0)
  auto natural_start = [&](const std::vector<Matrix>& Ds) {
    if (rohf) {
      Matrix Dt = Ds[0];
      la::axpy(Dt, 1.0, Ds[1]);
      C[0] = C[1] = natural_orbitals(Dt, S, X);
    } else
      for (int s = 0; s < ns; ++s) C[s] = natural_orbitals(Ds[s], S, X);
    semicanonical();
    for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
  };
  // TRAH rotates the whole orbital set, which must be S-orthonormal (a scan's extrapolated guess is not)
  auto full_orbitals = [&](int s) {
    if (C[s].cols == X.cols) C[s] = orthonormalise(C[s], S);
    else diagonalise(s, F[s], 0.0);
    D[s] = occupied_density(C[s], nocc[s]);
  };

  bool second = opt.second_order == SecondOrder::On;
  const bool started = bool(start);
  if (start && opt.second_order == SecondOrder::Auto && opt.warm_start_second_order) {
    second = true;  // needs all orbitals; a guess without the virtuals starts under DIIS
    for (int s = 0; s < ns; ++s) second = second && (start->C[s].size() && !rohf ? start->C[s] : start->C[0]).cols == X.cols;
  }
  // Auto and the model Hessian: quasi-Newton steps. From a warm start at once (one Fock build a step, where the second-order
  // solver takes several response builds). Not with a nearly singular overlap: the noise of its Fock matrices, which DIIS
  // averages, kept tight runs from converging
  const bool model_steps = opt.second_order == SecondOrder::Auto && model.has_model() && !near_dep;
  const bool warm_qn = second && model_steps;
  if (warm_qn) second = false;
  bool used_second = second, warm = second && opt.second_order == SecondOrder::Auto;
  if (start) {
    for (int s = 0; s < ns; ++s) {
      const Matrix& Cg = start->C[s].size() && !rohf ? start->C[s] : start->C[0];  // ROHF: one orbital set
      if (Cg.rows != n || Cg.cols < (std::size_t)nocc[s]) throw std::invalid_argument("set_guess: orbitals do not fit");
      C[s] = Cg;
      eps[s] = start->eps[s].size() && !rohf ? start->eps[s] : start->eps[0];
      D[s] = occupied_density(C[s], nocc[s]);
      if (second && Cg.cols != X.cols) throw std::invalid_argument("set_guess: second-order SCF needs all orbitals");
      if (second || warm_qn) full_orbitals(s);
    }
  } else {
    Timer tm("guess");  // includes the guess Fock build; its jk_build, xc, ... are timed inside as well
    if (opt.guess == Guess::SAD) {
      std::vector<int> fallback;
      const Matrix Dt = sad_density(mol, basis, opt, ecp, &fallback);
      for (int a : fallback)
        if (opt.verbosity >= 1) std::printf("     SAD: atom %d (Z = %d) did not converge, core-Hamiltonian density for it\n", a, mol.atoms[a].Z);
      for (int s = 0; s < ns; ++s) {
        D[s] = Dt;
        for (double& v : D[s].a) v *= 0.5;
      }
    } else if (opt.guess == Guess::SmallBasis)
      D = small_basis_density(mol, basis, S, X, opt, ecp, guess_basis ? &*guess_basis : nullptr);
    if (sym && opt.guess != Guess::Core) {
      const double a = asymmetry(D);
      if (a <= kColdAsymmetry) average(D);  // false for a NaN
      else drop_symmetry(a);
    }
    if (opt.guess == Guess::Core) F.assign(ns, H);
    else {
      model.low_precision_k = opt.jk == JKMethod::COSX && opt.cosx_grid_schedule;  // the coarse grid (cosx_coarse below)
      model.release_response();  // no grid correction of a run that ended before its final grid
      model.coarse_xc = model.single_xc = xc_schedule;  // xc_coarse below
      // RI-K costs its rank, and the SAD density (two spins' atomic orbitals, the damping's history) has several times nocc
      std::vector<Matrix> Cg;
      const bool cheap = opt.guess_rank_cut > 0 && opt.jk != JKMethod::COSX && model.prefers_orbitals() &&
                         (model.exchange_full() != 0 || model.exchange_short() != 0);
      for (int s = 0; cheap && s < ns; ++s) {
        std::vector<double> w;
        const Matrix V = la::eigh(D[s], w);
        const double cut = opt.guess_rank_cut * *std::max_element(w.begin(), w.end());
        std::vector<std::size_t> keep;
        for (std::size_t i = 0; i < w.size(); ++i)
          if (w[i] > cut) keep.push_back(i);
        Matrix Cs(n, keep.size());
        for (std::size_t m = 0; m < n; ++m)
          for (std::size_t i = 0; i < keep.size(); ++i) Cs(m, i) = V(m, keep[i]) * std::sqrt(w[keep[i]]);
        if (opt.verbosity >= 2) std::printf("     guess: K from %zu of %zu eigenvectors (%d occupied)\n", keep.size(), n, nocc[s]);
        Cg.push_back(std::move(Cs));
      }
      if (cheap) model.low_precision_k = true;
      model.occ_only_k = cheap && occ_k;
      model.build(D, true, F, nullptr, false, cheap ? &Cg : nullptr);
      model.low_precision_k = false;
    }
    const std::vector<Matrix> Fg = F;
    if (rohf) {  // ROHF (experimental, see rohf.hpp): the orbitals of the mean of the guess Fock matrices
      la::solve_fock(mean_fock(Fg), X, eps[0], C[0]);
      C[1] = C[0], eps[1] = eps[0];
    }
    for (int s = 0; s < ns; ++s) {
      if (!rohf) diagonalise(s, Fg[s], 0.0);
      D[s] = occupied_density(C[s], nocc[s]);
    }
    if (uhf && !rohf && opt.broken_symmetry != 0 && nalpha == nbeta && nalpha > 0 && C[0].cols > (std::size_t)nalpha) {
      // ORCA's GuessMix (NoSpherA2's broken_symmetry): the alpha HOMO and LUMO rotated, the beta orbitals left
      const double t = opt.broken_symmetry * 3.14159265358979323846 / 180, ct = std::cos(t), st = std::sin(t);
      const std::size_t h = nalpha - 1;
      for (std::size_t i = 0; i < n; ++i) {
        const double a = C[0](i, h), b = C[0](i, h + 1);
        C[0](i, h) = ct * a + st * b, C[0](i, h + 1) = -st * a + ct * b;
      }
      D[0] = occupied_density(C[0], nocc[0]);
      if (opt.verbosity >= 1) std::printf("     broken-symmetry guess: alpha HOMO and LUMO rotated by %.1f degrees\n", opt.broken_symmetry);
    }
    if (projector) projector(D);
  }

  // Perturbations: keep the operations that leave the Fock matrix of every external term unchanged, tested at the guess
  // density. PCM is not tested: its surface is only approximately invariant and its F is averaged with the rest.
  // Every term is tested whatever its strength and unit, so that the points of a scan through 0 share one group and quadrature
  if (const auto full_group = sym ? sym : restorable; full_group && !terms.empty()) {
    std::vector<Matrix> Da = D;
    for (Matrix& d : Da) d = full_group->average(d, opt.threads);
    Matrix Dt = Da[0];
    la::axpy(Dt, 1.0, Da[uhf ? 1 : 0]);
    std::vector<char> kept(run_ops->order(), 1);
    bool finite = true;
    model.save_terms();
    for (const Term& t : terms) {
      Matrix Fp(n, n);
      t.p->exact_evaluation(true);
      t.p->evaluate(Dt, Fp);
      const double shape = std::max(kTermNoise, kTermResidual * la::maxabs(Fp));
      for (std::size_t g = 0; g < kept.size(); ++g) {
        if (!kept[g]) continue;
        const double e = full_group->residual(g, Fp);
        finite = finite && std::isfinite(e);
        if (!(e <= shape && std::abs(t.strength) * e <= kTermResidual)) kept[g] = 0;
      }
    }
    model.restore_terms();
    std::vector<SymmetryOperation> survivors;
    std::string dropped;
    for (std::size_t g = 0; g < kept.size(); ++g)
      if (kept[g]) survivors.push_back(run_ops->ops()[g]);
      else dropped += " " + std::to_string(g);
    if (!finite) {
      if (sym) drop_symmetry(std::numeric_limits<double>::quiet_NaN());
      restorable.reset();
    } else if (!dropped.empty()) {
      if (opt.verbosity >= 1)
        std::printf("     symmetry: a perturbation does not have the operations%s: %zu of %zu left\n", dropped.c_str(),
                    survivors.size(), kept.size());
      std::shared_ptr<const BasisSymmetry> reduced;
      try {
        if (survivors.size() > 1) {
          run_ops = std::make_shared<const SymmetryGroup>(std::move(survivors), mol);
          reduced = std::make_shared<const BasisSymmetry>(*run_ops, basis);
        }
      } catch (const std::invalid_argument& e) {  // the survivors are not a group
        if (opt.verbosity >= 1) std::printf("     symmetry ignored: %s\n", e.what());
      }
      if (sym) sym = std::move(reduced), model.set_symmetry(sym, run_ops);
      else restorable = std::move(reduced);
    }
  }
  // the micro-iterations stop at a residual below the gradient AND commutator thresholds: a coarser Newton step
  // leaves the commutator creeping to its threshold one diagonal step per Fock build
  Trah trah(model, std::vector<int>(nocc, nocc + ns), std::min(opt.convergence.gradient, opt.convergence.commutator), &S, rohf);
  trah.set_refine_steps(opt.trah_refine_steps);
  // the stored vectors of a run with other operations (or none) are not invariant under these; the trust radius stays
  if (sym && !(memory_group && same_operations(*memory_group, *run_ops)))
    trah_memory.Q.clear(), trah_memory.W.clear(), trah_memory.C.clear();
  trah.recall(std::move(trah_memory));
  Soscf qn(trah);
  Diis diis(opt.diis_size);
  const Convergence& c = opt.convergence;
  const bool dynamic = opt.damping == 0 && opt.second_order != SecondOrder::On;
  const double inf = std::numeric_limits<double>::infinity();
  const double fit_noise = opt.jk == JKMethod::COSX && opt.cosx_overlap_fit ? kCosxFitNoise : 0;
  auto noise = [&](double E) { return std::max({kNoise, 1e-10 * std::abs(E), fit_noise}); };
  double Eprev = 0, bestE = inf, patience_comm = inf, min_comm = inf, alpha = 0, comm_last = 0, next_full = 0;
  int patience_it = 1;
  std::vector<Matrix> Dprev, dDprev, bestC, bestD, bestF;
  int it = 1;
  bool d_from_c = true;  // D[s] = occupied_density(C[s]) (false after a damped step)
  double last_damp = 0;  // of the last step: D[s] = (1 - last_damp) occupied_density(C[s]) + last_damp x the density before
  // NoSpherA2's ladder DIIS < SOSCF < TRAH and its safeguards. cold: no orbitals to start from (rescues allowed);
  // canonical: C diagonalises F (after a confirmation iteration)
  bool soscf_on = warm_qn, cold = !started, canonical = false, checked = false;
  bool cosx_coarse = opt.jk == JKMethod::COSX && opt.cosx_grid_schedule && model.exchange_full() != 0;  // Options::cosx_grid_schedule
  bool xc_coarse = xc_schedule && !started;
  model.coarse_differences = false;
  model.coarse_xc = model.single_xc = xc_coarse;  // Options::xc_coarse_level
  bool xc_corrected = false;
  double cosx_taken = 0;  // the commutator at which K of the final grid was taken
  bool full_k = false;  // Options::ri_occ_k_from: the stability analysis has built the full K, the virtual orbitals are not of it
  bool cosx_first_fine = false;                                                       // its first final-grid iteration
  int it_full0 = 1;  // the periodic full Fock rebuilds count from here (the COSX grid switch rebuilds in full)
  int soscf_entries = warm_qn, stalled = 0;
  double handoff_E = inf, handoff_g = inf;
  // the density the perturbations last saw when it is not D (after a confirmation iteration): Perturbation::response()
  // is promised it, so it is the reference density of every Hessian taken afterwards
  std::vector<Matrix> Deval;
  bool best_low = false;    // bestE is the energy of a single-precision K build (Options::ri_mixed_precision)
  bool diis_ran = false;    // an iteration took the DIIS branch: level_shift, damping and the DIIS options were used
  bool low_last = false;    // the last build used single-precision K
  bool newton_ran = false;  // an iteration took a second-order or SOSCF step
  bool qn_rescued = false;  // the model's steps took over a run DIIS had lost or stalled on, as the second-order solver did
  bool qn_gave_up = false;  // SOSCF gave up: the next DIIS iteration does not hand back to it (NoSpherA2)
  // the stabilisers of this run: the options, raised by a rescue, each off for good below its commutator threshold
  double shift = opt.level_shift, fixed_damp = opt.damping, shift_off = opt.level_shift_off, damp_off = opt.damping_off;
  double ease_ref = -1;  // |dE| at the last easing of a fixed damping (damping_eases), < 0 before the first
  const bool to_second = opt.second_order != SecondOrder::Off;
  // the grid schedule of perturbed runs stays as it was: which of several states such a run ends in (XCW of open-shell metal
  // complexes) depends on its path
  const bool plain = terms.empty();
  // Auto without perturbations: the SOSCF rung of the ladder with a model Hessian, one Fock build per step. It takes the runs
  // that DIIS loses or stalls on (TRAH, 10 to 40 response builds, only if it gives up too) and the end of all others, in one
  // to five iterations less than DIIS. Open shells start later: from 1e-2 on gly3+ B3LYP walked through 26 more iterations
  qn.set_model(model_steps), qn.reset();
  const bool use_qn = opt.soscf || qn.model();
  const double qn_start = qn.model() && !uhf ? std::max(kModelStart, opt.soscf_start) : opt.soscf_start;

  // Orbitals of a run without (this) symmetry: no warm second-order start from them, but the averaged density and DIIS
  // (SecondOrder::On: the natural orbitals of that density, semicanonical in its Fock matrix)
  if (sym && start) {
    const double a = asymmetry(D);
    if (!(a <= kGuessAsymmetry)) drop_symmetry(a);
    else if (!(a <= kStartAsymmetry)) {
      if (opt.verbosity >= 1) std::printf("     symmetry: guess density averaged (asymmetry %.1e)\n", a);
      average(D);
      d_from_c = false;
      // close to invariant: the warm start stays as it is (DIIS would lose second order and can land elsewhere)
      const bool near_invariant = a <= kDensityAsymmetry;
      if (!near_invariant) {
        warm = soscf_on = false, soscf_entries = 0;
        second = used_second = opt.second_order == SecondOrder::On;
      }
      if (near_invariant || second) {  // natural orbitals, semicanonical in the Fock matrix of the averaged density
        model.build(D, true, F, nullptr, false);
        natural_start(std::vector<Matrix>(D));
        d_from_c = true;
      }
    }
  }

  // An energy threshold below the resolution of E (Convergence::energy) cannot be met except by chance (#38): with the
  // other four criteria met, |dE| at or below the resolution counts as met; r.energy_resolution_limited says so
  auto resolution = [](double E) { return kEnergyResolutionUlps * std::numeric_limits<double>::epsilon() * std::abs(E); };
  auto passes = [&](const Criteria& q, double E) {
    const bool rest = q.commutator < c.commutator && q.gradient < c.gradient && q.density_rms < c.density_rms &&
                      q.density_max < c.density_max;
    if (!rest) return false;
    if (q.energy < c.energy) return r.energy_resolution_limited = false, true;
    const double res = resolution(E);
    return r.energy_resolution_limited = c.energy < res && q.energy <= res;
  };
  // at the noise floor: the energy met, the other four within kFloorFactor of their thresholds
  auto near = [&](const Criteria& q) {
    const double w = std::max({q.commutator / c.commutator, q.gradient / c.gradient, q.density_rms / c.density_rms,
                               q.density_max / c.density_max});
    return q.energy < c.energy && w < kFloorFactor ? w : inf;
  };
  double floor_worst = inf;
  int floor_count = 0, floor_rises = 0;
  // commutator FDS - SDF (orthogonal basis, or AO basis with commutator_ao) with its orthogonal-basis DIIS error
  // vector, and the orbital gradient from the occupied-virtual block of C^T F C (largest element, or NoSpherA2's norm)
  auto measure = [&](std::vector<double>* evec, double& comm, double& grad) {
    Timer tm("commutator");
    double gmax = 0, gsq = 0;
    comm = 0;
    const Matrix Fe = rohf ? effective_fock() : Matrix();  // ROHF (experimental): the commutator of Fe with each spin density
    for (int s = 0; s < ns; ++s) {
      if (d_from_c && !rohf && !c.commutator_ao) {  // D = Co Co^T: products over the occupied orbitals only
        const Matrix Co = occupied(C[s], nocc[s]), FC = la::gemm(F[s], false, Co, false);
        const Matrix A = la::gemm(la::gemm(X, true, FC, false), false, la::gemm(X, true, la::gemm(S, false, Co, false), false), true);
        Matrix err = A;
        la::add_transposed(err, -1.0, A);
        comm = std::max(comm, la::maxabs(err));
        if (evec) evec->insert(evec->end(), err.a.begin(), err.a.end());
        const Matrix M = la::gemm(FC, true, C[s], false);
        double gs = 0;
        for (int i = 0; i < nocc[s]; ++i)
          for (std::size_t a = nocc[s]; a < M.cols; ++a) gmax = std::max(gmax, std::abs(M(i, a))), gs += M(i, a) * M(i, a);
        gsq += uhf ? gs : 4 * gs;
        continue;
      }
      const Matrix FDS = la::gemm(la::gemm(rohf ? Fe : F[s], false, D[s], false), false, S, false);
      Matrix err = FDS;
      la::add_transposed(err, -1.0, FDS);
      if (c.commutator_ao) comm = std::max(comm, la::maxabs(err));
      if (evec || !c.commutator_ao) {
        err = la::gemm(la::gemm(X, true, err, false), false, X, false);
        if (!c.commutator_ao) comm = std::max(comm, la::maxabs(err));
        if (evec) evec->insert(evec->end(), err.a.begin(), err.a.end());
      }
      if (rohf) continue;
      const Matrix M = la::gemm(la::gemm(F[s], false, occupied(C[s], nocc[s]), false), true, C[s], false);
      double gs = 0;
      for (int i = 0; i < nocc[s]; ++i)
        for (std::size_t a = nocc[s]; a < M.cols; ++a) gmax = std::max(gmax, std::abs(M(i, a))), gs += M(i, a) * M(i, a);
      gsq += uhf ? gs : 4 * gs;
    }
    if (rohf)  // NoSpherA2: half the ROHF parameter gradient (P^T of the unrestricted one)
      for (double g : trah.gradient(C, F)) gmax = std::max(gmax, 0.5 * std::abs(g)), gsq += 0.25 * g * g;
    grad = c.gradient_norm ? std::sqrt(gsq) : gmax;
  };
  auto density_change = [&](const std::vector<Matrix>& Da, const std::vector<Matrix>& Db, double& drms, double& dmax,
                            std::vector<Matrix>* dD) {
    double sq = 0;
    dmax = 0;
    for (int s = 0; s < ns; ++s) {
      Matrix d = Da[s];
      la::axpy(d, -1.0, Db[s]);
      if (ortho_dP) d = la::gemm(la::gemm(SX, true, d, false), false, SX, false);
      for (double v : d.a) sq += v * v, dmax = std::max(dmax, std::abs(v));
      if (dD) (*dD)[s] = std::move(d);
    }
    drms = std::sqrt(sq / (double(ns) * (ortho_dP ? X.cols * X.cols : n * n)));
  };
  // the run goes on from C as from a warm start: second order unless it is off (NoSpherA2 after a confirmation iteration
  // that did not hold, or a saddle point followed)
  auto restart_warm = [&] {
    trah.reset(), qn.reset(), diis.clear();
    soscf_on = cold = false;
    second = used_second = to_second;
    warm = second && opt.second_order == SecondOrder::Auto;
    for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
    d_from_c = true;
    Dprev.clear(), dDprev.clear();
    alpha = 0, bestE = min_comm = patience_comm = inf, patience_it = it;
  };
  // the search for the lowest point starts afresh (after a dropped symmetry: other quadratures, another energy)
  auto reset_search = [&] {
    bestE = patience_comm = min_comm = handoff_E = handoff_g = floor_worst = inf, patience_it = it, stalled = 0;
    bestC.clear(), bestD.clear(), bestF.clear(), diis.clear(), trah.reset(), qn.reset();
  };
  // |H v - FD| / |FD| for a random direction v, FD the central difference of the gradient along C exp(+-h v)
  auto hessian_check = [&]() {
    model.coarse_response = false;
    trah.set_reference(C, D, F);
    std::vector<double> v = trah.gradient(C, F);
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::mt19937 rng(7);
    std::normal_distribution<double> gauss;
    double nv = 0;
    for (double& x : v) x = gauss(rng), nv += x * x;
    for (double& x : v) x /= std::sqrt(nv);
    const std::vector<double> Hv = trah.hessian_vector(v);
    model.save_terms();
    model.exact_terms = true;
    const double h = 1e-4;
    std::vector<double> g[2];
    for (int k = 0; k < 2; ++k) {
      std::vector<double> hv = v;
      for (double& x : hv) x *= k ? -h : h;
      const std::vector<Matrix> Ck = trah.rotate(C, hv);
      std::vector<Matrix> Dk(ns), Fk;
      for (int s = 0; s < ns; ++s) Dk[s] = occupied_density(Ck[s], nocc[s]);
      model.build(Dk, true, Fk);
      g[k] = trah.gradient(Ck, Fk);
    }
    model.restore_terms();
    // back at C: Perturbation::response() is promised the density of the last evaluate()
    model.build(D, true, F, &r.components);
    double num = 0, den = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
      const double fd = (g[0][i] - g[1][i]) / (2 * h);
      num += (Hv[i] - fd) * (Hv[i] - fd), den += fd * fd;
    }
    const double err = std::sqrt(num / den);
    if (opt.verbosity >= 1) std::printf("     Hessian check: |Hv - FD| / |FD| = %.2e\n", err);
    return err;
  };

  for (;; ++it) {
    canonical = false;
    Deval.clear();
    // Every Fock matrix of the loop is averaged, so every density must be invariant. The first iterations of a cold
    // DIIS start may not be yet (a level filled by halves at the guess): they use the averaged density, which is never
    // accepted as converged. Later the symmetry ends, and the search starts afresh (the energy changes by a grid error)
    bool averaged_D = false;
    if (sym) {
      const double a = asymmetry(D);
      const bool invariant = a <= kDensityAsymmetry;
      if (!invariant && std::isfinite(a) && cold && !second && !soscf_on && (it <= 3 || (ns == 1 && it <= 10 && comm_last > 1e-2))) {
        average(D);
        d_from_c = false;
        last_damp = 0;  // D is no longer the mix of C's density and the one before
        averaged_D = true;
        if (opt.verbosity >= 1) std::printf("     symmetry: density averaged (asymmetry %.1e)\n", a);
      } else if (!invariant) {
        std::vector<Matrix> Da = D;
        if (std::isfinite(a)) average(Da);
        drop_symmetry(a);
        if (std::isfinite(a)) reset_search();  // no restart for a NaN: the run without a symmetry has none
        // D has picked one orientation of a partly filled level by rounding; the occupied orbitals of the plain Fock
        // matrix of the averaged density pick the one the molecule asks for
        if (std::isfinite(a) && !soscf_on) {
          model.low_precision_k = cosx_coarse;
          model.build(Da, true, F, nullptr, true);
          model.low_precision_k = false;
          for (int s = 0; s < ns; ++s) {
            diagonalise(s, F[s], 0.0);
            D[s] = occupied_density(C[s], nocc[s]);
          }
          d_from_c = true;
          last_damp = 0;
        }
      }
    }
    // full double-precision builds on the final grids; a quasi-Newton run with the model Hessian builds as DIIS does
    const bool newton = second || (soscf_on && !qn.model());
    model.exact_terms = second;  // DIIS and SOSCF iterations may let a perturbation update from its last evaluation
    const bool full = newton || !opt.incremental_fock || it == 1 || (it - it_full0) % opt.full_rebuild_every == 0 ||
                      (opt.full_rebuild_drop > 0 && comm_last < next_full);
    if (full && opt.full_rebuild_drop > 0) next_full = comm_last / opt.full_rebuild_drop;
    std::vector<Matrix> Co;
    const double mix = std::exchange(last_damp, 0.0);
    for (int s = 0; s < ns && (d_from_c || mix > 0); ++s) Co.push_back(occupied(C[s], nocc[s]));
    // Options::ri_mixed_precision: single-precision K in DIIS iterations while the last commutator was far above its
    // threshold (the first iteration of a cold start too); such an iteration is never the converged one
    model.low_precision_k = opt.ri_mixed_precision && opt.jk != JKMethod::COSX && !newton &&
                            (it == 1 ? !started : comm_last > (plain ? std::max(kMixedComm, kMixedFactor * c.commutator) : std::max(1e-4, 100 * c.commutator)));
    // Options::cosx_grid_schedule: the coarse grid ends for good; the final grid's energies start a new search for the
    // lowest one (the two grids differ by more than the energy-rise checks allow)
    const bool stale = it - patience_it >= kCoarsePatience;
    if (cosx_coarse && newton) {
      cosx_coarse = false;
      bestE = patience_comm = min_comm = inf, patience_it = it;
      cosx_first_fine = true;
      it_full0 = it;
      if (opt.verbosity >= 1) std::printf("     COSX: final grid from here on\n");
    }
    if (cosx_coarse) model.low_precision_k = true;
    // Options::xc_grid_final: this iteration evaluates both grids (shifted); the coarse one goes on with the difference as a
    // fixed correction (first order in D), or ends here (last_coarse). Renewing the correction instead when the commutator
    // stops falling cycled for 100 iterations on a soft mode of a distorted Fe(II) aqua ion
    const bool xc_shifts = opt.xc_grid_final > 0 && !rohf && !newton;
    bool shifted = false, last_coarse = false, settled = false;
    // (also when the run leaves the neighbourhood of the last correction: a saddle point)
    if (newton || (!xc_coarse && it > 1 && comm_last > 10 * opt.xc_grid_final)) model.coarse_xc = false;
    if (xc_coarse && xc_shifts && it > 1 && ((stale && (comm_last < kCosxStale || !plain)) || comm_last <= (xc_corrected ? opt.xc_grid_final : opt.xc_grid_switch))) {
      settled = comm_last <= opt.xc_grid_final;
      last_coarse = xc_corrected || settled || (stale && !plain);
      model.correct_xc = shifted = xc_corrected = true;
      model.single_xc = !last_coarse;
      bestE = patience_comm = min_comm = inf, patience_it = it;
      if (opt.verbosity >= 1) std::printf("     XC: %s\n", last_coarse ? "final grid from here on" : "coarse grid corrected to the final one");
    } else if (xc_coarse && (newton || (!xc_shifts && it > 1 && comm_last <= opt.xc_grid_switch))) {
      xc_coarse = model.coarse_xc = false;
      bestE = patience_comm = min_comm = inf, patience_it = it;
      cosx_first_fine = true;
      qn.reset();  // its energy and gradient are of the coarse grid
      if (opt.verbosity >= 1) std::printf("     XC: final grid from here on\n");
    }
    // the first step needs all of K(D), and so do the quasi-Newton steps: DIIS on the occupied part alone hands over virtual
    // orbitals a level shift too high (56 cases: 620 iterations against 548; adding the virtual block of the last full K: 661)
    model.occ_only_k = occ_k && !qn.model() && !second && !soscf_on && it > 1;
    double E = model.build(D, full, F, &r.components, true, Co.empty() ? nullptr : &Co, mix);
    // the full build of the coarse COSX grid drops what the screening of the difference builds has left: 476 atoms HF/def2-SVP rose by
    // 1.3e-4 Eh there, the solver took that for a bad step, cut its trust radius and gave up five steps later
    if (full && cosx_coarse && soscf_on && it > 2) qn.renewed();
    model.low_precision_k = model.occ_only_k = false;
    const bool low_prev = std::exchange(low_last, model.last_low);
    bool built_low = model.last_low;

    auto shift_diis = [&](const std::vector<Matrix>& dF) {  // the stored Fock matrices and their commutators as the final grid would have given them
      std::vector<double> df;
      for (const Matrix& v : dF) df.insert(df.end(), v.a.begin(), v.a.end());
      diis.shift(df, [&](const std::vector<double>& d, std::vector<double>& e) {
        std::size_t at = 0;
        for (int s = 0; s < ns; ++s) {
          Matrix Ds(n, n);
          std::copy(d.begin() + s * n * n, d.begin() + (s + 1) * n * n, Ds.a.begin());
          const Matrix V = la::gemm(la::gemm(dF[s], false, Ds, false), false, S, false);
          Matrix err = V;
          la::add_transposed(err, -1.0, V);
          err = la::gemm(la::gemm(X, true, err, false), false, X, false);
          for (double v : err.a) e[at++] += v;
        }
      });
    };
    double regrid = 0;  // the part of the energy change that is the switch of a grid at this density
    if (shifted) {
      shift_diis(model.xc_shift);
      if (plain) regrid = model.exc_shift;
      qn.rebase(regrid, model.xc_shift);
      // the correction of a commutator at xc_grid_final is good to 1e-8 Eh for the changes left: the final grid is not
      // evaluated again unless the thresholds are tight
      if (last_coarse) xc_coarse = false, model.coarse_xc = plain && settled && !uhf && c.commutator >= kCosxDifferences;
    }
    std::vector<double> fvec, dvec, evec;
    double comm = 0, grad = 0;
    measure(&evec, comm, grad);
    // Options::cosx_grid_schedule: at this density K once in full on the final grid; later changes of it come from the
    // coarse one again (their first-order energy from this K: FockModel::build). Below kCosxSwitch when it no longer falls to 0.4 of the last (at 0.5 and 0.3 kCosxSwitch 100 atoms HF/def2-TZVP missed both by 1 % and drifted on the noise of the coarse grid: 21 iterations instead of 12), and when the commutator has stopped falling below kCosxStale: the coarse grid's screening noise
    // grows with S^-1/2 (1.2e-4 for 1700 functions def2-TZVP, above kCosxSwitch: HF went to second order, 4022 s)
    // 198 atoms HF/def2-SVP stopped falling at 1.16e-4 and took 15 iterations instead of 10: hence up to 3 kCosxSwitch
    const bool renew = !cosx_coarse && model.coarse_differences && cosx_taken > 3 * kCosxSwitch && comm <= kCosxRenew;
    if (renew || (cosx_coarse && it > 1 && (comm <= 0.5 * kCosxSwitch || (comm <= 3 * kCosxSwitch && comm > 0.4 * comm_last) || (stale && comm < kCosxStale)))) {
      std::vector<Matrix> dF;
      cosx_taken = comm;
      const double de = model.final_exchange(D, F, dF);
      E += de, r.components["exchange"] += de;
      if (plain) regrid += de;
      shift_diis(dF);
      qn.rebase(de, dF);
      evec.clear();
      measure(&evec, comm, grad);
      cosx_coarse = built_low = false;
      model.coarse_differences = c.commutator >= kCosxDifferences;
      bestE = patience_comm = min_comm = inf, patience_it = it_full0 = it;
      if (opt.verbosity >= 1) std::printf("     COSX: exchange of the final grid%s\n", renew ? " renewed" : "");
    }
    // Options::cosx_grid_schedule: the coarse-grid Fock matrices leave the DIIS subspace when the first final-grid
    // iteration did not lower the commutator by a fifth (the grids differ by more than the commutator left: water
    // aug-cc-pVTZ, kept, held it at 3e-4 for three iterations; alanine def2-SVP, dropped, cost one iteration)
    const bool first_fine = std::exchange(cosx_first_fine, false);
    if (first_fine && comm > 0.8 * comm_last) {
      diis.clear();
      if (opt.verbosity >= 1) std::printf("     final grid: DIIS subspace cleared\n");
    }
    const Matrix Fe = rohf ? effective_fock() : Matrix();  // ROHF (experimental): DIIS extrapolates Fe in both blocks
    for (int s = 0; s < ns; ++s) {
      const Matrix& Fs = rohf ? Fe : F[s];
      fvec.insert(fvec.end(), Fs.a.begin(), Fs.a.end());
      dvec.insert(dvec.end(), D[s].a.begin(), D[s].a.end());
    }
    const double comm_prev = comm_last;
    comm_last = comm;
    model.coarse_response = xc_schedule && comm > kCoarseHessian;
    // density change: under DIIS and SOSCF from the previous iteration, under second order (and, once the commutator is
    // converged, with the model Hessian; not for tight thresholds, whose runs are differentiated: 2e-8 in the forces of water)
    // the step still to come
    // (NoSpherA2: the last rotation says nothing about how far the density is from converged)
    std::vector<Matrix> dD(ns);
    double drms = 1, dmax = 1;
    if (second || (soscf_on && qn.model() && comm < c.commutator && c.commutator >= kCosxDifferences)) {
      Timer tprev("second_order");
      density_change(trah.preview(C, F), D, drms, dmax, &dD);
      if (!second) drms *= kPreviewSafety, dmax *= kPreviewSafety;
    } else if (!Dprev.empty())
      density_change(D, Dprev, drms, dmax, &dD);
    const double dE = E - Eprev - regrid;
    if (opt.verbosity >= 1)
      std::printf("%4d %18.10f %12.3e %12.3e%s\n", it, E, dE, comm, second ? "  2nd" : soscf_on ? "  qn" : built_low ? "  sp" : "");
    if (on_iteration) on_iteration({it, E, dE, comm, second, model.term_energies, grad, soscf_on, false, built_low});

    // the first double-precision energy after a single-precision one: the change the last quasi-Newton step predicted
    r.criteria = {std::abs(soscf_on && qn.model() && low_prev && !built_low ? qn.predicted() : dE), comm, grad, drms, dmax};
    bool converged = it > 1 && !built_low && !averaged_D && !xc_coarse && passes(r.criteria, E);
    r.noise_floor_limited = false;
    // the noise floor: under second order, steps predicted to gain less than the noise of a Fock build, the worst
    // criterion near its threshold and neither halved nor doubled in kFloorIterations iterations, and the energy rising
    // by ten times the predicted change at least twice there: a step without noise misses its prediction by less
    const double pred = trah.predicted(), fw = second && trah.stepped() && -pred < noise(E) ? near(r.criteria) : inf;
    if (fw == inf || fw < 0.5 * floor_worst || fw > 2 * floor_worst) floor_worst = fw, floor_count = floor_rises = 0;
    else ++floor_count, floor_rises += dE > 10 * std::abs(pred) + resolution(E);
    const bool at_floor = !converged && floor_count >= kFloorIterations && floor_rises >= 2;
    if (at_floor) {
      converged = r.noise_floor_limited = true, r.energy_resolution_limited = false;
      if (opt.verbosity >= 1)
        std::printf("     noise floor: criteria within %.0f of their thresholds for %d steps, the energy rising %d times\n",
                    kFloorFactor, kFloorIterations, floor_rises);
    }
    r.energy = E;
    if (converged && opt.confirm_convergence) {
      // NoSpherA2's confirmation iteration: a full Fock build at the converged density, then F C = S C eps without
      // shift or damping; the orbitals are canonical and every criterion is judged as an iteration from that density
      ++it;
      model.exact_terms = true;
      // J/K of the last iteration when that was a full double-precision build at this density (second order, SOSCF,
      // RI from orbitals): the same matrices again (an RI-K build from the occupied orbitals instead of a factored D,
      // equal to rounding); the terms are evaluated again
      model.reuse_built = true;
      const double E1 = model.build(D, true, F, &r.components, true, nullptr);
      measure(nullptr, comm, grad);
      const std::vector<Matrix> Dc = D;
      Deval = Dc;
      if (rohf) diagonalise_rohf(effective_fock(), 0.0);
      for (int s = 0; s < ns; ++s) {
        if (!rohf) diagonalise(s, F[s], 0.0);
        D[s] = occupied_density(C[s], nocc[s]);
      }
      density_change(D, Dc, drms, dmax, nullptr);
      r.criteria = {std::abs(E1 - E), comm, grad, drms, dmax};
      const bool met = passes(r.criteria, E1);
      converged = met || (at_floor && near(r.criteria) < inf);
      if (sym) {  // the next iteration drops the symmetry
        const double a = asymmetry(D);
        if (std::isfinite(a) && !(a <= kDensityAsymmetry)) converged = false;
      }
      r.noise_floor_limited = converged && !met;
      if (!met) r.energy_resolution_limited = false;
      if (opt.verbosity >= 1) std::printf("%4d %18.10f %12.3e %12.3e  confirmation%s\n", it, E1, E1 - E, comm, converged ? "" : ", not converged");
      if (on_iteration) on_iteration({it, E1, E1 - E, comm, false, model.term_energies, grad, false, true});
      E = Eprev = r.energy = E1;
      d_from_c = canonical = true;
      if (!converged) {
        if (it >= opt.max_iterations) break;
        if (opt.verbosity >= 1) std::printf("     on from the canonical orbitals of the confirmation iteration\n");
        restart_warm();
        continue;
      }
    }
    // the run start tests the terms at the guess density only; a density-dependent one can change: tested again here
    if (converged && sym && std::any_of(terms.begin(), terms.end(), [](const Term& t) { return t.strength != 0; })) {
      Matrix Dt = D[0];
      la::axpy(Dt, 1.0, D[uhf ? 1 : 0]);
      double worst = 0;
      model.save_terms();
      for (const Term& t : terms) {
        if (t.strength == 0) continue;
        Matrix Fp(n, n);
        t.p->exact_evaluation(true);
        t.p->evaluate(Dt, Fp);
        const double a = std::abs(t.strength) * sym->asymmetry(Fp, opt.threads);
        if (!(a <= worst)) worst = a;  // keeps a NaN
      }
      model.restore_terms();
      if (!(worst <= kTermResidual)) {
        restored = true;  // final
        drop_symmetry(worst, "a perturbation's Fock matrix times its strength has asymmetry", "it depends on the density");
        reset_search();
        Dprev.clear(), dDprev.clear(), alpha = 0;  // no density change across the drop
        converged = false, Eprev = E;
        if (it >= opt.max_iterations) break;
        continue;
      }
    }
    // the density that ended the symmetry may only have passed through: converged and invariant again, the run gets it
    // back and goes on as from a warm start
    if (converged && !sym && restorable && !restored && it + 2 <= opt.max_iterations) {
      sym = restorable;
      const double a = asymmetry(D);
      if (a <= kGuessAsymmetry) {
        if (opt.verbosity >= 1) std::printf("     symmetry restored (asymmetry of the converged density %.1e)\n", a);
        restored = true, r.symmetry_broken = false;
        model.set_symmetry(sym, run_ops);
        std::vector<Matrix> Da = D;
        average(Da);
        natural_start(Da);
        restart_warm();
        converged = false, Eprev = E;
        continue;
      }
      sym.reset();
    }
    if (converged && opt.stability_check) {
      model.coarse_xc = false;  // its energies are far from the density of the grid correction
      // NoSpherA2's stability_analysis: the lowest eigenpair of the orbital Hessian; a saddle point is followed
      // along its eigenvector to the lowest point found there, and the run goes on from it
      std::optional<Timer> tso(std::in_place, "second_order");
      const bool inexact_terms = !terms.empty() && !model.exact_terms;
      if (inexact_terms || model.last_occ) {
        // the line search below compares exact evaluations: the baseline must be one too; the Hessian needs the virtual
        // block of F, which Options::ri_occ_k_from leaves approximate
        if (inexact_terms) model.exact_terms = true;
        full_k = full_k || model.last_occ;
        std::vector<Matrix> Co;
        for (int s = 0; s < ns && d_from_c; ++s) Co.push_back(occupied(C[s], nocc[s]));
        E = r.energy = model.build(D, true, F, &r.components, true, d_from_c ? &Co : nullptr);
      }
      trah.set_reference(C, Deval.empty() ? D : Deval, F);
      model.coarse_response = model.coarse_xc = false;  // the Hessian of the final grid
      // With a symmetry set the products of the checks stay out of the memory the next run of a scan starts from: those
      // of the noisy start vectors are not invariant and would take that run's steps out of the symmetry
      Trah::Memory before;
      if (symmetry_set) before = trah.memory();
      const Trah::Mode m = trah.lowest_mode(symmetry_set ? 6 : 3, kStabilityResidual, kStabilityProducts, true);
      if (symmetry_set) trah.recall(std::move(before));
      r.lowest_hessian_eigenvalue = m.value;
      r.hessian_eigenvalue_converged = !(m.residual >= kStabilityResidual) || m.value < -1e-4;
      const bool saddle = m.value < -1e-4;
      if (opt.verbosity >= 1)
        std::printf("     stability: lowest orbital Hessian eigenvalue %.3e (residual %.1e, %d response builds): %s\n", m.value,
                    m.residual, m.products, saddle ? "a saddle point" : m.residual < kStabilityResidual ? "a minimum" : "no negative eigenvalue found");
      if (saddle && r.stability_follows >= kStabilityFollows) {
        if (opt.verbosity >= 1) std::printf("     saddle point found twice already in this run: not followed again\n");
      } else if (saddle) {
        const std::vector<Matrix> C0 = C;
        model.exact_terms = true;
        std::vector<Matrix> Fsym;
        std::map<std::string, double> comp_sym;
        const double Esym = E;
        if (sym) {  // the line search leaves the invariant densities: the whole of it without symmetry, its grids too
          Fsym = F, comp_sym = r.components;
          model.set_symmetry(nullptr);
          E = r.energy = model.build(D, true, F, &r.components);
        }
        model.save_terms();
        double best = E, s_best = 0;
        std::vector<Matrix> Cb, Db, Fb;
        std::map<std::string, double> comp_b;
        for (double sign = 1; sign > -2 && s_best == 0; sign -= 2)
          for (double step = 0.1; step < 1.0; step *= 2) {
            std::vector<double> k = m.vector;
            for (double& x : k) x *= sign * step;
            std::vector<Matrix> Cs = trah.rotate(C0, k), Ds(ns), Fs;
            for (int s = 0; s < ns; ++s) Ds[s] = occupied_density(Cs[s], nocc[s]);
            std::map<std::string, double> comp;
            const double Es = model.build(Ds, true, Fs, &comp, true, nullptr);
            if (opt.verbosity >= 1) std::printf("     along the eigenvector by %4.1f: %18.10f\n", sign * step, Es);
            if (!(Es < best - noise(E))) break;
            best = Es, s_best = sign * step;
            Cb = std::move(Cs), Db = std::move(Ds), Fb = std::move(Fs), comp_b = std::move(comp);
          }
        if (sym) model.set_symmetry(sym, run_ops);
        if (s_best == 0) {
          model.restore_terms();
          if (sym) F = std::move(Fsym), r.components = std::move(comp_sym), E = r.energy = Esym;
          if (opt.verbosity >= 1) std::printf("     no lower point along the eigenvector: the run ends here\n");
        } else {
          ++r.stability_follows;
          if (opt.verbosity >= 1)
            std::printf("     saddle point: on from the orbitals %.1f along its eigenvector, %.3e Eh lower\n", s_best, E - best);
          C = std::move(Cb), F = std::move(Fb), r.components = std::move(comp_b);
          // a point that stays invariant goes on with the symmetric quadrature's energy and averaged F; any other ends the
          // symmetry here: the loop would average the density, back to the saddle
          if (const double a = sym ? asymmetry(Db) : 0; sym && a <= kDensityAsymmetry) {
            best = model.build(Db, true, F, &r.components);
          } else if (sym) {
            drop_symmetry(a, "the point below the saddle has asymmetry", "the symmetric solution is not the lowest");
            reset_search();
          }
          r.energy = Eprev = best;
          r.lowest_hessian_eigenvalue = std::numeric_limits<double>::quiet_NaN();
          r.hessian_eigenvalue_converged = true;  // no value, nothing to flag
          if (it >= opt.max_iterations) {
            semicanonical();
            for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
            canonical = true;
            break;
          }
          restart_warm();
          continue;
        }
      }
    }
    r.converged = converged;
    if (converged || it >= opt.max_iterations) break;
    Eprev = E;

    // a warm start went to second order on trust: a perturbation without response() leaves its model Hessian wrong
    // and the steps cycle at the noise, so it gets the DIIS patience and hands over to DIIS like DIIS does to it
    if (warm) {
      if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;
      if (it - patience_it >= kPatience) {
        if (opt.verbosity >= 1) std::printf("     commutator not halved under second order from the warm start: DIIS\n");
        second = warm = false;
        patience_comm = comm, patience_it = it;
        diis.clear();
      }
    }
    // one second-order step and one SOSCF step from the orbitals C with D, F and E built from them; second_step returns
    // true when the run ends (TRAH stalled)
    auto second_step = [&]() {
      newton_ran = true;
      if (opt.check_hessian && !checked) {
        Timer tso("second_order");
        checked = true;
        r.hessian_check = hessian_check();
      }
      std::optional<Timer> tso(std::in_place, "second_order");
      Trah::Outcome o;
      {
        const SymmetricResponse steps(model);
        o = trah.step(E, C, D, F, fit_noise);
      }
      tso.reset();
      for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
      d_from_c = true;
      Dprev.clear(), dDprev.clear();
      if (o == Trah::Outcome::GiveUp) {
        // NoSpherA2: progress since the last hand-off is a lower energy beyond the noise or a halved gradient; without
        // either, DIIS and TRAH are passing the same orbitals back and forth and the run ends (a scan halves its step)
        const double Eh = trah.reference_energy(), gh = trah.reference_gradient();
        if (Eh < handoff_E - noise(Eh) || gh < 0.5 * handoff_g) handoff_E = Eh, handoff_g = gh, stalled = 0;
        else if (++stalled >= kStallHandoffs) {
          if (opt.verbosity >= 1)
            std::printf("     %d hand-offs to DIIS without a lower energy or a halved gradient: giving up this SCF\n", stalled + 1);
          // F, the components and the energy at the orbitals handed back, not at the rejected trial
          model.exact_terms = true;
          r.energy = model.build(D, true, F, &r.components);
          return true;
        }
        if (opt.verbosity >= 1) std::printf("     second order: no decrease at the smallest trust radius, back to DIIS\n");
        second = warm = false;
        bestE = min_comm = inf, patience_comm = comm, patience_it = it;
        diis.clear();
      }
      return false;
    };
    auto soscf_step = [&]() {
      newton_ran = true;
      if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;  // for the coarse grids' stale rule
      if (E < bestE) bestE = E, bestC = C, bestD = D, best_low = built_low;  // the accepted SOSCF steps, for the hand-over below
      std::optional<Timer> tqn(std::in_place, "soscf");
      // a soft mode may take the model steps more iterations than are left: TRAH, which resolves it, keeps the last part
      const bool late = qn.model() && to_second && it >= kModelShare * opt.max_iterations;
      Soscf::Outcome o = Soscf::Outcome::GiveUp;
      if (!late) {
        const SymmetricResponse steps(model);
        o = qn.step(E, it, C, D, F, std::max(fit_noise, qn.model() ? kMixedEnergy * (int(built_low) + int(low_prev)) : 0.0));
      }
      tqn.reset();
      if (o != Soscf::Outcome::GiveUp) {
        Dprev = D, dDprev = dD;
        for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
        d_from_c = true;
        return;
      }
      // NoSpherA2: SOSCF giving up hands its last accepted orbitals to the second-order solver, or back to DIIS
      soscf_on = false;
      qn_gave_up = true;
      patience_comm = comm, patience_it = it;
      if (opt.verbosity >= 1)
        std::printf("     SOSCF gave up (a second rise, or the gradient not halved in 8 steps): %s\n", to_second ? "second order" : "DIIS");
      diis.clear();
      for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
      if (to_second) {  // as from DIIS: the natural orbitals of the lowest density of the run, semicanonical
        second = used_second = true, trah.reset();
        natural_start(bestD.empty() ? std::vector<Matrix>(D) : bestD);
      }
      d_from_c = true;
      Dprev.clear(), dDprev.clear();
      alpha = 0;
    };
    if (second) {
      if (second_step()) break;
      continue;
    }
    if (soscf_on) {
      soscf_step();
      continue;
    }

    // DIIS: is the run stuck or lost (SecondOrder::Auto, or On after a fall-back)?
    diis_ran = true;
    bool oscillating = false;
    if (!dDprev.empty() && !dDprev[0].a.empty() && !dD[0].a.empty()) {
      double d01 = 0, n0 = 0, n1 = 0;
      for (int s = 0; s < ns; ++s)
        for (std::size_t k = 0; k < dD[s].a.size(); ++k)
          d01 += dD[s].a[k] * dDprev[s].a[k], n0 += dDprev[s].a[k] * dDprev[s].a[k], n1 += dD[s].a[k] * dD[s].a[k];
      oscillating = d01 < 0 && n1 >= n0 && (comm > kSloshComm || uhf || !terms.empty());
    }
    if (E < bestE && !averaged_D) bestE = E, bestC = C, bestD = D, best_low = built_low, bestF = qn.model() ? F : std::vector<Matrix>();
    min_comm = std::min(min_comm, comm);
    if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;
    // NoSpherA2's rescue of a lost cold start: back to the lowest point of the run with DIIS cleared, a stronger level
    // shift and damping held longer; the start state with the start settings would only repeat the failure
    if (cold && r.rescues < opt.rescues && E > bestE + kLostRise) {
      ++r.rescues;
      const double k2 = std::pow(2.0, r.rescues), k10 = std::pow(10.0, r.rescues);
      shift = std::max(opt.level_shift, 0.25) * k2;
      fixed_damp = 1 - (1 - opt.damping) / k2;
      shift_off = (opt.level_shift_off > 0 ? opt.level_shift_off : 1e-2) / k10;
      damp_off = (opt.damping_off > 0 ? opt.damping_off : 1e-3) / k10;
      ease_ref = -1;
      if (opt.verbosity >= 1)
        std::printf("     energy %.3f Eh above its lowest: rescue %d/%d from the lowest point, level shift %.2f, damping %.2f until "
                    "commutator %.0e / %.0e\n", E - bestE, r.rescues, opt.rescues, shift, fixed_damp, shift_off, damp_off);
      C = bestC, D = bestD;
      d_from_c = false;
      diis.clear();
      Dprev.clear(), dDprev.clear();
      alpha = 0;
      continue;
    }
    if ((to_second || use_qn) && !averaged_D) {
      const bool stuck = it - patience_it >= kPatience;
      // a single-precision K energy (Options::ri_mixed_precision) is off by up to ~3e-5 Eh (FeCl4-): kMixedEnergy more
      // rise for each of E and bestE that is one
      const double rise = kQuadraticRise + kMixedEnergy * (int(built_low) + int(best_low));
      const bool lost = (E > bestE + kLostRise && (!cold || it >= kLostFrom)) || (min_comm < kQuadraticRegion && E > bestE + rise);
      const bool can_qn = use_qn && soscf_entries < kSoscfEntries && !std::exchange(qn_gave_up, false);
      const double so_start = std::max(opt.second_order_start, opt.check_hessian ? kCheckHessianStart : 0.0);
      // the ladder DIIS < SOSCF < TRAH: stuck or lost goes to second order (SOSCF without it); otherwise SOSCF once the
      // commutator is below soscf_start, second order (Auto) below second_order_start
      enum class To { None, Soscf, Second } to = To::None;
      if (stuck || lost) to = qn.model() && can_qn ? To::Soscf : to_second ? To::Second : can_qn ? To::Soscf : To::None;
      else if (opt.second_order == SecondOrder::Auto && comm < so_start) to = To::Second;
      else if (can_qn && comm < qn_start && (d_from_c || !qn.model())) to = To::Soscf;
      if (to != To::None) {
        const bool worse = E > bestE + noise(E);
        if (opt.verbosity >= 1)
          std::printf("     %s: %s steps from the natural orbitals of the %s density\n",
                      stuck ? "commutator not halved" : lost ? "energy rose" : "commutator below the hand-over",
                      to == To::Second ? "second-order" : "quasi-Newton (SOSCF)", worse ? "best" : "current");
        // from the natural orbitals of the lowest density of the run, not from wherever DIIS left the orbitals (which
        // can be far uphill), nor from orbitals whose density the damping never used
        const bool model_qn = to == To::Soscf && qn.model();
        qn_rescued |= model_qn && (stuck || lost);
        const bool back = worse && model_qn && !bestF.empty();  // to a density whose Fock matrix is still here
        if (back) D = bestD, F = bestF, E = Eprev = bestE;
        const std::vector<Matrix> Dbuilt = D;
        natural_start(worse ? bestD : Dbuilt);
        d_from_c = true;
        if (to == To::Second) second = used_second = true, trah.reset();
        else soscf_on = true, ++soscf_entries, qn.reset();
        diis.clear();
        Dprev.clear(), dDprev.clear();
        alpha = 0;
        // NoSpherA2's fresh start: natural orbitals that reproduce the density this iteration's Fock matrix was built
        // from take their first step now; otherwise the next iteration builds it at them. NoSpherA2 asks for a full
        // build; a difference build is exact to ~1e-11 Eh here (alanine HF), far below the 1e-8 the steps are judged by,
        // but model terms evaluated incrementally in this DIIS iteration (exact_evaluation(false)) are not
        bool fresh = (!worse || back) && ((!xc_coarse && !model.last_occ) || model_qn) && (terms.empty() || model.exact_terms);
        for (int s = 0; s < ns && fresh; ++s) {
          Matrix d = D[s];
          la::axpy(d, -1.0, Dbuilt[s]);
          fresh = la::maxabs(d) < 1e-10;
        }
        if (fresh && to == To::Second && second_step()) break;
        if (fresh && to == To::Soscf) soscf_step();
        continue;
      }
    }
    // the stabilisers off for good once the commutator is below their thresholds (NoSpherA2's diis_stop_shift/_damping)
    if (shift > 0 && comm < shift_off) {
      shift = 0;
      if (opt.verbosity >= 1) std::printf("     level shift off\n");
    }
    if (fixed_damp > 0 && comm < damp_off) {
      fixed_damp = 0;
      if (opt.verbosity >= 1) std::printf("     damping off\n");
    }
    // NoSpherA2's dynamic_damping of a fixed damping: eased by a quarter whenever |dE| has fallen tenfold
    if (opt.damping_eases && fixed_damp > 0 && it > 1) {
      const double adE = std::abs(dE);
      if (ease_ref < 0) ease_ref = adE;
      else if (adE < ease_ref / 10) {
        ease_ref = adE;
        fixed_damp = adE < 10 * c.energy ? 0.0 : 0.75 * fixed_damp;
        if (opt.verbosity >= 1) std::printf("     damping %s\n", fixed_damp > 0 ? std::to_string(fixed_damp).c_str() : "off");
      }
    }
    // Dynamic damping: on when the energy rises or the density sloshes (each repeat halves the undamped share, as
    // NoSpherA2's rescue does), halved by every iteration that lowers the energy, off once |dE| is near the energy
    // threshold. NoSpherA2 eases it only when |dE| has fallen tenfold: measured here, that kept a 0.5 damping on
    // for the whole run after the usual rise of the second iteration and doubled the DFT iteration counts.
    if (dynamic && it > 1 && !first_fine && !shifted) {  // the grids' energies differ by more than kDampRise
      const double adE = std::abs(dE);
      if ((dE > kDampRise || oscillating) && adE > 10 * c.energy) alpha = alpha == 0 ? 0.5 : std::min(0.9, 1 - 0.5 * (1 - alpha));
      else if (dE < 0) alpha = alpha < 0.2 ? 0 : 0.5 * alpha;
      if (adE < 10 * c.energy) alpha = 0;
    }
    Dprev = D;
    dDprev = dD;

    std::optional<Timer> tdiis(std::in_place, "diis");
    // Options::ri_mixed_precision: the single-precision Fock matrices leave the subspace once a double-precision
    // iteration does not lower the commutator by a fifth (kMixedStall): their errors then dominate the extrapolation.
    // Kept, they held the commutator at ~5e-7 (water, damped: 20 iterations instead of 18); dropped at the first double
    // iteration, the restarted subspace cost 1-2 iterations where they did no harm (ferrocene B3LYP: 16 instead of 14)
    if (!built_low && !xc_coarse && diis.has_rough() && comm > kMixedStall * comm_prev) diis.drop_rough();
    diis.push(std::move(fvec), std::move(dvec), std::move(evec), built_low && opt.jk != JKMethod::COSX);
    // ROHF: CDIIS alone, ADIIS's energy model takes F as dE/dD
    const std::vector<double> fx = opt.adiis && !rohf && comm > opt.adiis_threshold ? diis.adiis() : diis.cdiis();
    tdiis.reset();
    const double damp = fixed_damp > 0 ? fixed_damp : alpha;
    d_from_c = damp == 0, last_damp = damp;
    std::vector<Matrix> Dn(ns);
    for (int s = 0; s < ns; ++s) {
      Matrix Fs(n, n);
      std::copy(fx.begin() + s * n * n, fx.begin() + (s + 1) * n * n, Fs.a.begin());
      if (!rohf) diagonalise(s, Fs, shift);
      else if (s == 0) diagonalise_rohf(Fs, shift);
      Dn[s] = occupied_density(C[s], nocc[s]);
    }
    // A one-vector DIIS history makes this a bare Roothaan step, whose length nothing controls: for a small gap it
    // overshoots far (alanine zwitterion PBE/def2-SVP: 1.1 eV gap at the guess-derived density, E rises 8.6 Eh
    // along the full step, the minimum lies at 0.07 of it). Take the minimum of E's second-order model along the
    // step instead (optimal damping, Cances & Le Bris 2000): one response build, exact for HF.
    // Meta-GGA (issue #37): the XC kernel is the secant from D to D + kStepSecant step, not the local derivative at D,
    // which for r2SCAN (alanine def2-TZVP) gives a curvature of -3.3 along a step whose energy curvature is +15;
    // the full step then raised E by 7 Eh and sent the run to second order (25x the time). LDA/GGA keep fxc.
    // Near convergence (a history cleared at a grid switch) the full step is right and the response build only costs.
    if (diis.size() == 1 && damp == 0 && (it == 1 || comm > kLineSearchComm || opt.diis_size == 1)) {
      std::vector<Matrix> step = Dn, dF, Cn;
      for (int s = 0; s < ns; ++s) Cn.push_back(occupied(C[s], nocc[s]));
      bool stepped = false;
      for (int s = 0; s < ns; ++s) la::axpy(step[s], -1.0, D[s]);
      {
        const LowK low{model, cosx_coarse || (opt.guess_rank_cut > 0 && opt.jk != JKMethod::COSX && model.prefers_orbitals())};  // Options::cosx_grid_schedule: the coarse grid's K
        const SymmetricResponse steps(model);
        stepped = model.step_response(D, Dn, Cn, dF, kStepSecant);
        if (!stepped) model.response(D, step, dF, true, kStepSecant);  // a step length: exact, not part of the Hessian products
      }
      double slope = 0, curv = 0;
      for (int s = 0; s < ns; ++s) slope += (uhf ? 1 : 2) * la::dot(F[s], step[s]), curv += (uhf ? 1 : 2) * la::dot(dF[s], step[s]);
      const double lambda = slope < 0 && curv > 0 ? std::min(1.0, -slope / curv) : 1.0;
      if (opt.verbosity >= 1 && lambda < 1) std::printf("     first step: %.3f of the Roothaan step\n", lambda);
      for (int s = 0; lambda < 1 && s < ns; ++s) Dn[s] = D[s], la::axpy(Dn[s], lambda, step[s]);
      if (stepped) model.mix_step(lambda, Dn);
      if (lambda < 1) d_from_c = false, last_damp = 1 - lambda;  // a mixed density is not C_occ C_occ^T: builders must take D
    }
    for (int s = 0; s < ns; ++s) {
      if (damp > 0) {
        for (double& v : Dn[s].a) v *= 1.0 - damp;
        la::axpy(Dn[s], damp, D[s]);
      }
      D[s] = std::move(Dn[s]);
    }
  }
  r.iterations = it;
  if (!r.converged) r.energy_resolution_limited = r.noise_floor_limited = false;
  if (opt.verbosity >= 1 && r.energy_resolution_limited)
    std::printf("     note: energy threshold %.1e is below the resolution of the energy (%.1e Eh = %.0f x machine epsilon x |E|): "
                "met with |dE| = %.1e, the other four criteria met\n", c.energy, resolution(r.energy), kEnergyResolutionUlps,
                r.criteria.energy);
  if (opt.verbosity >= 1 && r.noise_floor_limited)
    std::printf("     note: converged at the noise floor: commutator %.1e, gradient %.1e, density change rms %.1e max %.1e\n",
                r.criteria.commutator, r.criteria.gradient, r.criteria.density_rms, r.criteria.density_max);
  if (newton_ran && !diis_ran) {
    // the second-order solver (or SOSCF) took every step (SecondOrder::On, or a warm start that never fell back to DIIS):
    // the stabilisers and DIIS options the caller changed were not used (not an error: the values are valid). A run that
    // took no step at all (converged on its first iteration) used neither and is not reported.
    const Options def;
    std::string names;
    auto note = [&](bool set, const char* name) {
      if (set) r.ignored_options.push_back(name), names += (names.empty() ? "" : ", ") + std::string(name);
    };
    note(opt.level_shift != def.level_shift, "level_shift"), note(opt.damping != def.damping, "damping");
    note(opt.diis_size != def.diis_size, "diis_size"), note(opt.adiis != def.adiis, "adiis");
    note(opt.adiis_threshold != def.adiis_threshold, "adiis_threshold");
    note(opt.level_shift_off != def.level_shift_off, "level_shift_off"), note(opt.damping_off != def.damping_off, "damping_off");
    note(opt.damping_eases != def.damping_eases, "damping_eases"), note(opt.rescues != def.rescues, "rescues");
    if (opt.verbosity >= 1 && !names.empty())
      std::printf("     warning: the run used only the second-order solver, which ignores %s\n", names.c_str());
  }
  if (opt.verbosity >= 1 && !r.converged && near_dep)
    std::printf("     not converged with a nearly singular overlap matrix: criteria below its noise floor? Options::linear_dependence = 1e-5 lowers it\n");
  if (opt.verbosity >= 1 && !r.converged) {
    const struct { const char* what; double target, current; } rows[] = {
        {"energy change", c.energy, r.criteria.energy}, {"commutator", c.commutator, r.criteria.commutator},
        {"orbital gradient", c.gradient, r.criteria.gradient}, {"RMS density change", c.density_rms, r.criteria.density_rms},
        {"largest density change", c.density_max, r.criteria.density_max}};
    for (const auto& q : rows)
      std::printf("     %s for %s: %.1e (current %.3e)\n", q.current < q.target ? "CONVERGED" : "NOT CONVERGED", q.what, q.target, q.current);
  }
  if (opt.verbosity >= 2) print_timers(timers);
  // rotated orbitals are not canonical; ROHF orbitals are returned semicanonical in the mean Fock matrix (c, o, v)
  // Options::ri_occ_k_from: the full K once at the final density, for the virtual orbitals and their energies
  if (model.last_occ) {
    std::vector<Matrix> Co;
    for (int s = 0; s < ns && d_from_c; ++s) Co.push_back(occupied(C[s], nocc[s]));
    model.build(D, true, F, &r.components, true, d_from_c ? &Co : nullptr);
    semicanonical();
  } else if (rohf || full_k || ((second || soscf_on) && !canonical)) semicanonical();
  model.coarse_xc = false;
  // stability of a second-order solution within its own parametrisation (RHF->RHF, UHF->UHF): a negative lowest
  // eigenvalue marks a saddle point (Options::stability_check has done this already). Also where quasi-Newton steps took over
  // from a DIIS that was stuck or lost: such runs end on saddle points most often (NiO, CrO). With a symmetry also an
  // unrestricted DIIS or SOSCF solution: a symmetric one can be a saddle point that a run without would leave by itself
  model.coarse_response = false;
  const bool check_saddle = used_second || (qn_rescued && to_second) || (symmetry_set && opt.reference == Reference::Unrestricted);
  if (symmetry_set) trah_memory = trah.memory();  // before the check below, as in the stability check
  if (r.converged && check_saddle && !opt.stability_check && (!started || opt.warm_start_eigenvalue_check)) {
    Timer tso("second_order");
    trah.set_reference(C, Deval.empty() ? D : Deval, F);
    // DUSK_HESSIAN_CHECK_PRODUCTS: TEST-ONLY hook (undocumented for users, no Options field on purpose): a smaller cap than
    // the 60 products, so that a test can force the unconverged report
    int cap = 60;
    if (const char* e = std::getenv("DUSK_HESSIAN_CHECK_PRODUCTS")) cap = std::max(1, std::atoi(e));
    bool ok = false;
    if (symmetry_set) {  // one start vector stays in one irreducible representation and can miss the lowest
      const Trah::Mode m = trah.lowest_mode(6, kStabilityResidual, cap, true);
      r.lowest_hessian_eigenvalue = m.value;
      ok = !(m.residual >= kStabilityResidual) || m.value < -1e-4;
    } else
      r.lowest_hessian_eigenvalue = trah.lowest_eigenvalue(&ok, cap);
    r.hessian_eigenvalue_converged = ok;
    if (!ok && opt.verbosity >= 1)
      std::printf("     warning: the lowest-Hessian-eigenvalue check stopped at its %d-product cap without converging: %.3e is only an upper bound\n",
                  cap, r.lowest_hessian_eigenvalue);
    if (!rohf && r.lowest_hessian_eigenvalue < -1e-4 && opt.verbosity >= 1)
      std::printf("     warning: the solution is a saddle point (lowest Hessian eigenvalue %.3e); "
                  "Options::stability_check finds the lower one\n", r.lowest_hessian_eigenvalue);
  }
  // a run that ends without converging can end on a density the loop has not tested
  if (sym) {
    const double a = asymmetry(D);
    if (!(a <= kDensityAsymmetry)) {
      drop_symmetry(a);
      r.energy = model.build(D, true, F, &r.components);  // of the whole grid, as the gradient of this run will be
    }
  }
  if (sym) r.symmetry_order = static_cast<int>(run_ops->order()), run_group = run_ops;
  if (!symmetry_set) trah_memory = trah.memory();
  model.release_response();  // RI-K's B C_occ (nbf nocc naux doubles): the next run has other orbitals
  r.fock_builds = model.builds - builds0;
  r.response_builds = model.responses - responses0;
  r.response_builds_df = model.responses_df - responses_df0;
  // <S^2> = sz^2 + (N_alpha + N_beta) / 2 - sum_ij |<i_alpha|S|j_beta>|^2 over the occupied orbitals
  const double sz = 0.5 * (nalpha - nbeta);
  r.s_squared = sz * (sz + 1);
  if (uhf && nbeta > 0) {
    const Matrix O = la::gemm(la::gemm(occupied(C[0], nalpha), true, S, false), false, occupied(C[1], nbeta), false);
    r.s_squared = sz * sz + 0.5 * (nalpha + nbeta) - la::dot(O, O);
    if (opt.verbosity >= 1) std::printf("     <S^2> = %.4f (exact %.4f)\n", r.s_squared, sz * (sz + 1));
  }
  // an unrestricted singlet that stayed on the spin-restricted solution may be a saddle point of the UHF energy
  if (opt.verbosity >= 1 && uhf && !rohf && r.converged && nalpha == nbeta && nalpha > 0 && !opt.stability_check &&
      opt.broken_symmetry == 0 && D[0].size() == D[1].size()) {
    double dmax = 0;
    for (std::size_t i = 0; i < D[0].size(); ++i) dmax = std::max(dmax, std::abs(D[0].a[i] - D[1].a[i]));
    if (dmax < 1e-8)
      std::printf("     UHF converged to the restricted solution; stability_check = true (or broken_symmetry) looks for a lower broken-symmetry one\n");
  }

  Wavefunction& wf = r.wfn;
  wf.nbf = n;
  wf.nmo = X.cols;
  wf.nalpha = nalpha;
  wf.nbeta = nbeta;
  wf.unrestricted = uhf;
  wf.restricted_open = rohf;
  for (int s = 0; s < ns; ++s) wf.C[s] = C[s], wf.eps[s] = eps[s], wf.D[s] = D[s], wf.F[s] = F[s];
  start = wf;
  r.run_stamp = run_stamp = next_run_stamp();
  run_strengths.clear();
  for (const Term& t : terms) run_strengths.push_back(t.strength);
  if (opt.verbosity >= 2) {
    const std::string m = rss_note();
    if (!m.empty()) std::printf("     memory at the end of run(): %s (memory_mb %.0f)\n", m.c_str(), opt.memory_mb);
  }
  return r;
}

SCF::SCF(Molecule mol, bite::Basis basis, Options options)
    : impl_(std::make_unique<Impl>(std::move(mol), std::move(basis), std::move(options))) {}
SCF::~SCF() = default;
SCF::SCF(SCF&&) noexcept = default;
SCF& SCF::operator=(SCF&&) noexcept = default;

Options& SCF::options() { return impl_->opt; }
const Options& SCF::options() const { return impl_->opt; }
void SCF::set_aux_basis(bite::Basis aux) {
  impl_->fock.reset();  // its RI builder refers to the old auxiliary basis
  impl_->aux = std::move(aux);
}
bool SCF::density_fitted() const {
  return impl_->opt.jk == JKMethod::RI || (impl_->opt.jk == JKMethod::Auto && impl_->aux && !impl_->jk_hook);
}
void SCF::set_jk_builder(JKCallback jk) {
  impl_->fock.reset();  // the model holds the builder
  impl_->jk_hook = std::move(jk);
}

void SCF::set_symmetry(const std::vector<SymmetryOperation>& ops) { impl_->set_symmetry(ops, impl_->mol); }

void SCF::set_hessian_aux_basis(bite::Basis aux) {
  impl_->fock.reset();  // its RI builders refer to the old auxiliary basis
  impl_->hessian_aux = std::move(aux);
}
void SCF::set_guess_basis(bite::Basis guess_basis) { impl_->guess_basis = std::move(guess_basis); }
void SCF::set_fock_projector(std::function<void(std::vector<Matrix>&)> project) { impl_->projector = std::move(project); }
void SCF::set_iteration_callback(std::function<void(const IterationInfo&)> f) { impl_->on_iteration = std::move(f); }
void SCF::set_ecp(std::vector<bite::EcpCenter> centers) { impl_->set_ecp(std::move(centers)); }
const std::vector<bite::EcpCenter>& SCF::ecp() const { return impl_->ecp; }
void SCF::set_guess(const Wavefunction& wfn) {
  // a wavefunction of another basis (e.g. after a geometry or basis change) is refused here, not in run()
  const std::size_t n = impl_->basis.nbf();
  for (int s = 0; s < (wfn.unrestricted ? 2 : 1); ++s) {
    const Matrix& C = wfn.C[s];
    if (C.rows != n || C.a.size() != C.rows * C.cols || C.cols < (std::size_t)(s ? impl_->nbeta : impl_->nalpha))
      throw std::invalid_argument("set_guess: orbitals have " + std::to_string(C.rows) + " x " + std::to_string(C.cols) +
                                  " coefficients, this SCF has nbf = " + std::to_string(n) + " and needs at least " +
                                  std::to_string(s ? impl_->nbeta : impl_->nalpha) + " orbitals");
  }
  impl_->start = wfn;
}
std::size_t SCF::add_perturbation(std::shared_ptr<Perturbation> p, double strength) {
  p->strength_changed(strength);
  impl_->terms.push_back({std::move(p), strength});
  return impl_->terms.size() - 1;
}
void SCF::set_strength(std::size_t i, double strength) {
  Term& t = impl_->terms.at(i);
  t.strength = strength;
  t.p->strength_changed(strength);
}
double SCF::strength(std::size_t i) const { return impl_->terms.at(i).strength; }
std::size_t SCF::perturbation_count() const { return impl_->terms.size(); }
Result SCF::run() {
  // Options::eri_file computed by this run is written in the background (make_jk); it is complete when run() returns,
  // and a write error is thrown from here as the synchronous save did (the builder goes, so the next run writes again)
  Result r;
  try {
    r = impl_->run();
  } catch (...) {
    if (!impl_->opt.eri_file.empty()) {
      try {
        finish_eri_save(impl_->opt.eri_file);
      } catch (const std::exception& e) {  // the run's own error goes on
        if (impl_->opt.verbosity >= 1) std::printf("     integral file %s not written: %s\n", impl_->opt.eri_file.c_str(), e.what());
        impl_->fock.reset();
      }
    }
    throw;
  }
  if (!impl_->opt.eri_file.empty()) {
    const TimerScope scope(impl_->timers);
    Timer tm("eri_file_wait");
    try {
      const double s = finish_eri_save(impl_->opt.eri_file);
      if (s >= 0 && impl_->opt.verbosity >= 2) std::printf("     integral file written in the background in %.2f s\n", s);
    } catch (...) {
      impl_->fock.reset();
      impl_->run_stamp = 0;
      throw;
    }
  }
  last_timers() = impl_->timers;  // copy for scf_last_timers(); the public header stays unchanged
  return r;
}
void SCF::Impl::check_derivative(const Result& r, const std::string& who) {
  Impl& I = *this;
  const auto unsupported = [&](const std::string& what) { throw std::invalid_argument(who + ": " + what); };
  // what is differentiated, for the messages: SCF::gradient's first or hessian_analytic's second derivative
  const bool hess = who.rfind("hessian", 0) == 0;
  const std::string deriv = hess ? "analytic Hessian" : "analytic gradient", derivs = hess ? "analytic Hessians" : "gradients";
  if (!I.fock || I.fock_key != I.model_key() || I.h_stale())
    throw std::logic_error(who + ": call run() first, and do not change the method, integral, relativity or grid options after it");
  // the gradient differentiates the X2C correction numerically (docs/x2c.md); a second derivative would need its
  // second derivatives (hessian_fd differences these gradients instead)
  if (I.opt.relativity != Relativity::None && hess)
    unsupported("Relativity::X2C has no analytic Hessian (the gradient's X2C term is a finite difference; use hessian_fd; "
                "docs/x2c.md)");
  // run stamp: only the Result of this object's last run() is differentiated with this object's integrals
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    unsupported("the Result is not the one this SCF object's last run() returned (run stamp " + std::to_string(r.run_stamp) +
                ", last run() " + std::to_string(I.run_stamp) + "; 0 = not returned by run()): a Result of another SCF "
                "object or of an earlier run() would be differentiated with the wrong molecule, basis or method");
  {
    bool same = I.run_strengths.size() == I.terms.size();
    for (std::size_t i = 0; same && i < I.terms.size(); ++i) same = I.terms[i].strength == I.run_strengths[i];
    if (!same)
      throw std::logic_error(who + ": a perturbation was added or its strength changed after run(); call run() again");
  }
  const Wavefunction& wf = r.wfn;
  const std::size_t n = I.basis.nbf();
  const int ns = wf.unrestricted ? 2 : 1;
  if (wf.nbf != n || wf.nalpha != I.nalpha || wf.nbeta != I.nbeta || wf.unrestricted != (I.opt.reference != Reference::Restricted))
    unsupported("the Result does not belong to this SCF object");
  for (int s = 0; s < ns; ++s)
    if (wf.D[s].a.size() != n * n || wf.F[s].a.size() != n * n) unsupported("the Result holds no density or Fock matrix");
  if (wf.restricted_open) unsupported("ROHF / ROKS " + derivs + " are not implemented (Reference::RestrictedOpen is experimental); use Reference::Unrestricted" +
                std::string(hess ? " or hessian_fd" : ""));
  // shortcut: no double-hybrid gradient (it needs the relaxed MP2 density on the KS reference with the XC kernel in the
  // Z-vector); implement that before lifting this
  if (I.fock->has_xc() && I.fock->functional().double_hybrid())
    unsupported("double hybrids (" + I.opt.method + ") have no " + deriv + ": the MP2 part is not differentiated");
  // the gradient differentiates DUSK's exact integrals, not what the host's builder computed
  if (I.jk_hook) unsupported("a run with set_jk_builder has no " + deriv + " (the host's J/K are not differentiated)");
  if (I.opt.jk == JKMethod::COSX && hess)
    unsupported("COSX exchange (jk = COSX) has no analytic Hessian (use hessian_fd with cosx_overlap_fit = false, or jk = "
                "RI or Direct)");
  // COSX gradient: K of the final grid is differentiated without the overlap fit only (the fitted K is not
  // self-adjoint, so the energy is not stationary in the orbitals: that gradient needs a Z-vector term, not implemented)
  if (I.opt.jk == JKMethod::COSX && I.fock) {
    const bool red = I.fock->reduced_run(I.run_group.get());  // the builders the gradient will differentiate
    for (JKBuilder* b : {I.fock->jk(red), I.fock->jk_short(red)})
      if (const auto* cx = dynamic_cast<const CosxBuilder*>(b); cx && cx->fitted())
        unsupported("COSX with the overlap fit (cosx_overlap_fit, the default) has no gradient: the fitted K is not "
                    "self-adjoint, so the energy is not stationary in the orbitals; set cosx_overlap_fit = false");
  }
  if (!r.converged) throw std::runtime_error(who + ": the SCF did not converge; the " + std::string(hess ? "Hessian" : "gradient") + " formula needs a stationary energy");
  if (wf.nmo != n)
    unsupported("linear dependencies were projected out (nmo < nbf); the " + std::string(hess ? "Hessian" : "gradient") +
                " of the projected energy is not implemented");
}

Matrix SCF::gradient(const Result& r, bool grid_response) {
  Impl& I = *impl_;
  const auto unsupported = [](const std::string& what) { throw std::invalid_argument("SCF::gradient: " + what); };
  I.check_derivative(r, "SCF::gradient");
  const Wavefunction& wf = r.wfn;
  const TimerScope scope(I.timers);
  Timer tm("gradient");
  // the perturbations at fixed density first (cheap, and a term without a gradient refuses before the costly part)
  Matrix gp(I.mol.atoms.size(), 3), gsolvent(I.mol.atoms.size(), 3);
  const Matrix Dt = wf.total_density();
  for (const Term& t : I.model_terms) {  // the user's terms and the solvent of the run
    if (t.strength == 0) continue;
    Matrix gt(I.mol.atoms.size(), 3);
    if (!t.p->nuclear_gradient(Dt, gt))
      unsupported("a perturbation without a gradient (one-electron matrix, callback, constraint) has a non-zero strength; "
                  "electric_field and point_charges are differentiated, set the strength of the others to 0");
    la::axpy(t.solvent && I.run_group ? gsolvent : gp, t.strength, gt);  // without a symmetry one sum, in the order of the terms
  }
  Matrix g = scf_gradient(I.mol, I.basis, I.opt, I.ecp, *I.fock, wf, grid_response,
                          I.fock->reduced_run(I.run_group.get()));
  la::axpy(g, 1.0, gsolvent);
  if (I.run_group) g = I.run_group->project_gradient(g);
  // the user's terms need not have the symmetry of the nuclei (only their Fock matrices are tested): not projected
  la::axpy(g, 1.0, gp);
  return g;
}
Matrix SCF::source_gradient(const Result& r, std::size_t term) {
  Impl& I = *impl_;
  const Term& t = I.terms.at(term);
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    throw std::invalid_argument("SCF::source_gradient: the Result is not the one this SCF object's last run() returned");
  bool same = I.run_strengths.size() == I.terms.size();
  for (std::size_t i = 0; same && i < I.terms.size(); ++i) same = I.terms[i].strength == I.run_strengths[i];
  if (!same) throw std::logic_error("SCF::source_gradient: a perturbation was added or its strength changed after run(); call run() again");
  if (!r.converged) throw std::runtime_error("SCF::source_gradient: the SCF did not converge; the gradient formula needs a stationary energy");
  // Hellmann-Feynman: the basis does not move with the sources, so the stationary energy needs no Pulay or response term
  Matrix g = t.p->source_gradient(r.wfn.total_density());
  for (double& x : g.a) x *= t.strength;
  return g;
}
namespace {
thread_local int scf_part_response_depth = 0;
}  // namespace
ScfPartResponse::ScfPartResponse() { ++scf_part_response_depth; }
ScfPartResponse::~ScfPartResponse() { --scf_part_response_depth; }
bool ScfPartResponse::active() { return scf_part_response_depth > 0; }

FockModel& response_model(SCF& scf, const Result& r) {
  SCF::Impl& I = *scf.impl_;
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("response_products: " + what); };
  if (!I.fock || I.fock_key != I.model_key() || I.h_stale())
    throw std::logic_error("response_products: call run() first, and do not change the method, integral or grid options after it");
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    refuse("the Result is not the one this SCF object's last run() returned (its integrals and grid would not match)");
  const Wavefunction& wf = r.wfn;
  const std::size_t n = I.basis.nbf();
  if (wf.nbf != n || wf.unrestricted != (I.opt.reference != Reference::Restricted)) refuse("the Result does not belong to this SCF object");
  if (wf.restricted_open) refuse("Reference::RestrictedOpen is not covered; use Reference::Unrestricted");
  // shortcut: the products would be those of the SCF part alone, without the MP2 response; add it with DH gradients
  if (I.fock->has_xc() && I.fock->functional().double_hybrid() && !ScfPartResponse::active())
    refuse("double hybrids (" + I.opt.method + ") are not covered: the MP2 part has no response here");
  return *I.fock;
}

AnalyticHessianContext analytic_hessian_context(SCF& scf, const Result& r) {
  SCF::Impl& I = *scf.impl_;
  const std::string who = "hessian_analytic";
  I.check_derivative(r, who);
  std::vector<Term> terms;
  for (const Term& t : I.model_terms) {
    if (t.strength == 0) continue;
    if (t.solvent) throw std::invalid_argument(who + ": Options::solvent is not differentiated twice; use hessian_fd (dusk_cli: freq_method=fd) or strength 0");
    terms.push_back(t);
  }
  return {I.mol, I.basis, I.opt, I.ecp, *I.fock, std::move(terms)};
}

const TimerTable& scf_last_timers() { return last_timers(); }
const Molecule& SCF::molecule() const { return impl_->mol; }
const bite::Basis& SCF::basis() const { return impl_->basis; }
const Matrix& SCF::overlap() const { return impl_->S; }
const Matrix& SCF::core_hamiltonian() const { return impl_->H; }

}  // namespace dusk
