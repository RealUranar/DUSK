// Reaction paths and transition states between two structures (dusk/path.hpp, docs/reaction-path.md).
//
// Bands of images are relaxed on a Gaussian process of the energy (opt/surrogate.hpp). Every round asks for a batch of
// computed points: the model's transition state of each band and, for the other workers, the images it is least sure of.
#include "dusk/path.hpp"

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <random>
#include <map>
#include <set>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <utility>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "dusk/ecp.hpp"
#include "opt/internals.hpp"
#include "opt/surrogate.hpp"
#include "opt/warm_start.hpp"

namespace dusk {
namespace {

using Vec = std::vector<double>;
constexpr double kTrust = 0.03;       // hartree: images do not move where the model is less sure than this
constexpr double kHigh = 0.1;         // hartree above its minimum: starts of a minimisation the model does not learn from
constexpr double kUnsure = 0.01;      // hartree: above this the model's transition state is not worth a computation yet
constexpr double kSameSaddle = 0.03, kSameMinimum = 0.06;  // Surrogate::difference
constexpr double kSameEnergy = 1e-3;  // hartree, for two minima
// bohr after superposition, RMS and largest of an atom: distances do not tell mirror images apart, and the inversion of one group
// of a large molecule hardly changes the RMS
constexpr double kSameAtoms = 0.4, kSameAtom = 0.8;
constexpr double kPull = 0.02;        // of a starting path towards the middle of its neighbours in space, 1/bohr^2
constexpr int kImageRounds = 25;       // batches of points for the images of the route
constexpr double kTurned = 0.005;      // hartree, two arrangements of the same separate molecules
constexpr int kTries = 3;             // starting paths for two minima that are not connected
constexpr int kRounds = 20, kWayRounds = 30;  // for one band, for one way uphill
constexpr double kNudge = 0.05;        // bohr, random and the same in every run, on every third point of such a scan
constexpr double kOver = 0.005;        // hartree below its highest point: a scan is over the top
constexpr int kScan = 24;              // points of a relaxed scan uphill
constexpr double kOvershoot = 0.05;    // hartree a way uphill may be above max_barrier: it is not relaxed on the way
// along a way uphill from one computed point to the next: a direction or a bond (bohr), an angle, a dihedral (radian)
constexpr double kStride = 0.3, kAngleStride = 0.15, kTurnStride = 0.25;
// bohr an atom may move in one climb on the model before a point is computed: inverse distances hardly change any more where atoms
// drift apart, and the model stays sure of itself there
constexpr double kFar = 0.8;
constexpr double kPyramid = 0.3;       // bohr: the height above which three bonds are a pyramid
constexpr double kTrivial = 0.016;     // hartree, 10 kcal/mol: the barrier of a trivial exchange of equivalent atoms
constexpr int kFollow = 40;             // steps of a way uphill along a mode, which has arrived at a force below
constexpr int kRenew = 12;              // of them on one Hessian
constexpr double kArrived = 3e-3;
constexpr double kNear = 1e-2;
constexpr double kNoise = 1.5e-3;         // of a gradient on the coarse grid: a transition state below that is one
constexpr double kDifference = 0.01;  // bohr, for a Hessian from gradients
constexpr double kModeStep = 0.05;    // bohr, for the curvature along the reaction
constexpr double kBeside = 0.1;       // bohr along the reaction: points beside a transition state for workers without another task
constexpr double kProbe = 0.1;        // bohr along a soft mode of a new minimum: does the energy rise?
constexpr double kDownhill = 0.25;    // bohr, first step from a saddle to its two sides

double dotv(const Vec& a, const Vec& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}
double normv(const Vec& a) { return std::sqrt(dotv(a, a)); }
Vec moved(Vec x, double c, const Vec& d) {
  for (std::size_t i = 0; i < x.size(); ++i) x[i] += c * d[i];
  return x;
}
Vec positions(const Molecule& m) {
  Vec x;
  for (const auto& a : m.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
  return x;
}
Molecule at_positions(Molecule m, const Vec& x) {
  for (std::size_t i = 0; i < m.atoms.size(); ++i)
    for (int k = 0; k < 3; ++k) m.atoms[i].position[k] = x[3 * i + k];
  return m;
}
std::vector<int> charges(const Molecule& m) {
  std::vector<int> z;
  for (const auto& a : m.atoms) z.push_back(a.Z);
  return z;
}
/// RMS and largest per-atom norm, as OptConvergence measures a gradient
std::pair<double, double> per_atom(const Vec& v) {
  double s = 0, m = 0;
  for (std::size_t i = 0; i < v.size(); i += 3) {
    const double a = v[i] * v[i] + v[i + 1] * v[i + 1] + v[i + 2] * v[i + 2];
    s += a, m = std::max(m, a);
  }
  return {std::sqrt(3 * s / (double)v.size()), std::sqrt(m)};
}

/// The workers of a search: threads that stay until its end, the calling thread among them. New threads for every batch each brought an
/// OpenMP team of their own, and the idle ones of the old teams took the processors from the working ones
class Crew {
 public:
  explicit Crew(int workers) : workers_(std::max(1, workers)), all_(omp_get_max_threads()) {
    try {
      for (int w = 1; w < workers_; ++w) pool_.emplace_back([this] { wait(); });
    } catch (const std::system_error&) {  // no more threads: the ones there are do it
    }
  }
  ~Crew() {
    {
      const std::lock_guard<std::mutex> l(m_);
      end_ = true;
    }
    go_.notify_all();
    for (auto& t : pool_) t.join();
  }
  Crew(const Crew&) = delete;
  Crew& operator=(const Crew&) = delete;
  /// The threads for one more calculation of the calling worker: at the end of a batch those left take the threads of the others. Where
  /// every worker has one it stays at one: the results then repeat bit for bit
  void adapt() {
    if (share_ > 1) omp_set_num_threads(std::max(share_, all_ / std::max(1, active_.load())));
  }
  /// fn(0) ... fn(n - 1), each on one worker with its share of the threads; the first exception by index is thrown again at the end
  void run(int n, const std::function<void(int)>& fn) {
    if (n <= 0) return;
    if (n == 1) {  // on the threads there are: another worker would bring as many again
      share_ = all_ <= workers_ ? 1 : all_;
      omp_set_num_threads(share_);
      const blas::ThreadScope blas_threads(share_);
      const struct Back {
        Crew& c;
        ~Back() { omp_set_num_threads(c.all_), c.active_ = 0; }
      } back{*this};
      active_ = 1;
      fn(0);
      return;
    }
    const blas::ThreadScope after(all_);  // OpenBLAS has one count for all: back to the old one at the end
    {
      const std::lock_guard<std::mutex> l(m_);
      fn_ = &fn, n_ = n, next_ = 0, err_.assign((std::size_t)n, nullptr), busy_ = (int)pool_.size(), ++batch_;
      // no more threads than workers: one each also in a short batch, for a result that does not depend on who ends first
      share_ = all_ <= workers_ ? 1 : std::max(1, all_ / std::min(n, (int)pool_.size() + 1));
    }
    go_.notify_all();
    work();
    omp_set_num_threads(all_);
    std::unique_lock<std::mutex> l(m_);
    done_.wait(l, [&] { return busy_ == 0; });
    for (const auto& e : err_)
      if (e) std::rethrow_exception(e);
  }

 private:
  void work() {
    omp_set_num_threads(share_);
    const blas::ThreadScope blas_threads(share_);
    ++active_;
    for (int i; (i = next_++) < n_;) {
      try {
        (*fn_)(i);
      } catch (...) {
        err_[(std::size_t)i] = std::current_exception();
      }
    }
    --active_;
  }
  void wait() {
    for (int seen = 0;;) {
      {
        std::unique_lock<std::mutex> l(m_);
        go_.wait(l, [&] { return end_ || batch_ != seen; });
        if (end_) return;
        seen = batch_;
      }
      work();
      {
        const std::lock_guard<std::mutex> l(m_);
        --busy_;
      }
      done_.notify_one();
    }
  }
  const int workers_, all_;
  std::vector<std::thread> pool_;
  std::mutex m_;
  std::condition_variable go_, done_;
  const std::function<void(int)>* fn_ = nullptr;
  std::vector<std::exception_ptr> err_;
  std::atomic<int> next_{0}, active_{0};
  int n_ = 0, share_ = 1, busy_ = 0, batch_ = 0;
  bool end_ = false;
};

// Starting paths: geodesics in q_ij = exp(-1.7 (r/R - 1)) + 0.01 R/r, X. Zhu, K. C. Thompson, T. J. Martinez, J. Chem. Phys.
// 150, 164103 (2019). Distances then change evenly along the path and no two atoms run into each other.
struct Geodesic {
  std::size_t n = 0;       // atoms
  std::vector<double> r0;  // per pair i > j

  explicit Geodesic(const std::vector<int>& Z) : n(Z.size()) {
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) r0.push_back(opt::covalent_radius(Z[i]) + opt::covalent_radius(Z[j]));
  }
  /// q at x; with the last three arguments also J^T J and J^T (target - q), added
  Vec q(const Vec& x, Matrix* JtJ = nullptr, const Vec* target = nullptr, Vec* Jtd = nullptr) const {
    Vec v(r0.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j, ++k) {
        double u[3], r = 0;
        for (int c = 0; c < 3; ++c) u[c] = x[3 * i + c] - x[3 * j + c], r += u[c] * u[c];
        r = std::max(std::sqrt(r), 1e-2);
        const double e = std::exp(-1.7 * (r / r0[k] - 1));
        v[k] = e + 0.01 * r0[k] / r;
        if (!JtJ) continue;
        const double f = (-1.7 * e / r0[k] - 0.01 * r0[k] / (r * r)) / r, d = (*target)[k] - v[k];
        for (int c = 0; c < 3; ++c) {
          (*Jtd)[3 * i + c] += f * u[c] * d, (*Jtd)[3 * j + c] -= f * u[c] * d;
          for (int b = 0; b < 3; ++b) {
            const double t = f * f * u[c] * u[b];
            (*JtJ)(3 * i + c, 3 * i + b) += t, (*JtJ)(3 * j + c, 3 * j + b) += t;
            (*JtJ)(3 * i + c, 3 * j + b) -= t, (*JtJ)(3 * j + c, 3 * i + b) -= t;
          }
        }
      }
    return v;
  }
  /// Moves x to the structure closest to `target`, held loosely at `centre` (default: where it is); returns the largest move
  double towards(Vec& x, const Vec& target, const Vec* centre = nullptr) const {
    double most = 0;
    for (int it = 0; it < 8; ++it) {
      Matrix A(3 * n, 3 * n);
      Vec b(3 * n, 0.0);
      q(x, &A, &target, &b);
      for (std::size_t i = 0; i < 3 * n; ++i) {  // for the overall position and flat directions
        A(i, i) += centre ? kPull : 1e-4;
        if (centre) b[i] += kPull * ((*centre)[i] - x[i]);
      }
      const Vec d = la::lstsq(std::move(A), std::move(b));
      const double m = per_atom(d).second, c = std::min(1.0, 0.3 / std::max(m, 1e-12));
      x = moved(std::move(x), c, d);
      most = std::max(most, c * m);
      if (m < 1e-3) break;
    }
    return most;
  }
  /// a, `images` structures and b
  std::vector<Vec> path(const Vec& a, const Vec& b, int images) const {
    const auto between = [](const Vec& u, const Vec& v) {
      Vec m(u);
      for (std::size_t i = 0; i < m.size(); ++i) m[i] = 0.5 * (u[i] + v[i]);
      return m;
    };
    std::vector<Vec> x{a, opt::superimpose(a, b)}, p{q(x[0]), q(x[1])};
    // the middle of the neighbours, in the coordinates q and loosely in space: distances alone do not tell a structure from its
    // mirror image, and the path from one to the other (ammonia) would jump
    const auto settle = [&](std::size_t k) {
      const Vec c = between(x[k - 1], x[k + 1]);
      const double m = towards(x[k], between(p[k - 1], p[k + 1]), &c);
      p[k] = q(x[k]);
      return m;
    };
    std::mt19937 rng(7);
    while ((int)x.size() < images + 2) {
      std::size_t gap = 0;
      double most = -1;
      for (std::size_t k = 0; k + 1 < x.size(); ++k) {
        const double d = normv(moved(p[k + 1], -1, p[k])) + std::sqrt(kPull) * normv(moved(x[k + 1], -1, x[k]));
        if (d > most) most = d, gap = k;
      }
      Vec y = between(x[gap], x[gap + 1]);
      for (double& v : y) v += 0.02 * (rng() / 4294967296.0 - 0.5);  // off a plane or line that both ends share
      x.insert(x.begin() + (std::ptrdiff_t)gap + 1, y), p.insert(p.begin() + (std::ptrdiff_t)gap + 1, Vec());
      settle(gap + 1);
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
      double most = 0;
      for (std::size_t s = 1; s + 1 < x.size(); ++s) {
        const std::size_t k = sweep % 2 ? x.size() - 1 - s : s;
        most = std::max(most, settle(k));
      }
      if (most < 5e-3) break;
    }
    for (std::size_t k = 1; k < x.size(); ++k) x[k] = opt::superimpose(x[k - 1], x[k]);
    return x;
  }
};

/// Energies and gradients for the search: f(molecule, task of the batch); begin(tasks) before and commit() after every batch,
/// from one thread
struct Engine {
  std::function<EnergyGradient(const Molecule&, int)> f;
  std::function<void(int)> begin;
  std::function<void()> commit;
  std::function<HessianResult(const Molecule&)> hessian;
  std::function<EnergyGradient(const Molecule&, int)> fine;  // empty: f is all there is. The search uses f, the end this one
  std::function<HessianResult(const Molecule&)> curvature;       // the Hessian for the search; empty: from differences of f
};
/// Ends a minimisation that has come to the known minimum k
struct Reached {
  int k;
};

/// A starting path between two minima; without images a single point on its way uphill (find_saddles)
struct Band {
  int from = -1, to = -1;  // minima; -1 for the halves of a route, which end at a saddle
  std::vector<Vec> x;
  Vec E, sd;
  std::vector<Vec> wish;   // where images wanted to go when the model stopped being sure (empty: not stopped)
  Vec wish_sd;
  bool settled = false;    // relaxed without leaving the region the model knows
  bool has_saddle = false;
  Vec saddle, mode;        // the model's transition state
  double saddle_sd = 0;
  int rounds = 0;
  int origin = 0;          // a way uphill: the minimum it left
  // the way uphill: along a coordinate (sign: which way) or a direction in space, until a negative curvature takes over
  std::optional<opt::Ic> along;
  std::vector<int> atoms;  // of `along`
  double sign = 1, start_energy = 0;
  Vec direction;
  bool over = false;
  double value = 0;        // of the coordinate at the start
  Matrix curvature;        // at the start of a way along a mode
  int closing = 0;         // a scan that closes a bond (forming): how often it may go on
  int worse = 0;           // rounds since `best`
  bool linking = false;    // only there to connect the two ends (link)
  int arrived = 0;         // 1: a way along a mode has ended at a transition state, to be confirmed without a search on the model; 2: asked for
  bool followed = false;   // a band that has stalled goes on as a way from its highest point, once
  // the last part, find_saddle: the computed point with the smallest gradient, and how far the next may be from it
  Vec best, best_mode;
  double best_gradient = std::numeric_limits<double>::infinity(), reach = 0.4;
  int high = 0;            // computed points in a row above the highest barrier asked for
  Vec last;                // the transition state computed last
  int tries = 0;           // stationary points computed for it that were no transition states
  bool done = false;
};

/// A point to compute; band: whose transition state it is, -1: only to learn from; way: the way uphill it belongs to
struct Want {
  Vec x;
  int band;
  int way = -1;
};
using Unsure = std::vector<std::pair<double, const Vec*>>;  // error of the model, point

class Search {
 public:
  Search(const Molecule& a, const Molecule& b, Engine e, const PathOptions& po)
      : po_(po), engine_(std::move(e)), mol_(a), model_(charges(a)), geo_(charges(a)) {
    if (po.images < 3 || po.workers < 1 || po.explore < 1 || po.max_evaluations < 1 || po.max_minima < 2 || !(po.detour > 0) || !(po.max_barrier > 0) ||
        !(po.path_error > 0))
      throw std::invalid_argument("find_path: images >= 3, workers, explore, max_evaluations >= 1, max_minima >= 2, detour, path_error and max_barrier > 0");
    if (charges(a) != charges(b)) throw std::invalid_argument("find_path: the two structures need the same atoms in the same order");
    if (a.charge != b.charge || a.multiplicity != b.multiplicity)
      throw std::invalid_argument("find_path: the two structures need the same charge and multiplicity");
  }

  /// Up to n pairs of atoms that could make a bond: two bonds or more apart, the closest relative to their radii first; two hydrogen
  /// atoms count as further apart. Pairs with the same surroundings (equivalent atoms) once
  std::vector<std::vector<int>> contacts(const Vec& x, int n) const {
    const std::vector<char> b = bonds(x);
    const std::vector<int> Z = charges(mol_);
    const auto distance = [&](std::size_t i, std::size_t j) {
      return std::sqrt((x[3 * i] - x[3 * j]) * (x[3 * i] - x[3 * j]) + (x[3 * i + 1] - x[3 * j + 1]) * (x[3 * i + 1] - x[3 * j + 1]) +
                       (x[3 * i + 2] - x[3 * j + 2]) * (x[3 * i + 2] - x[3 * j + 2]));
    };
    struct Pair {
      double far;
      int i, j;
    };
    std::vector<Pair> pairs;
    std::size_t k = 0;
    for (std::size_t i = 0; i < geo_.n; ++i)
      for (std::size_t j = 0; j < i; ++j, ++k) {
        const double far = distance(i, j) / geo_.r0[k];
        if (!b[k] && far < 3.5) pairs.push_back({Z[i] == 1 && Z[j] == 1 ? 1.4 * far : far, (int)i, (int)j});
      }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair& p, const Pair& q) { return p.far < q.far; });
    std::vector<std::vector<int>> out;
    std::vector<Pair> kept;
    for (const Pair& p : pairs) {
      if ((int)out.size() >= n) break;
      const bool twice = std::any_of(kept.begin(), kept.end(), [&](const Pair& q) {
        return std::abs(p.far - q.far) < 0.05 && twins(x, {p.i, p.j}, {q.i, q.j});
      });
      if (twice) continue;
      kept.push_back(p), out.push_back({p.i, p.j});
    }
    return out;
  }
  /// Two pairs of atoms that see the same elements at the same distances
  bool twins(const Vec& x, std::pair<int, int> p, std::pair<int, int> q) const {
    const std::vector<int> Z = charges(mol_);
    const auto around = [&](int i) {
      std::vector<std::pair<int, double>> v;
      for (int j = 0; j < (int)geo_.n; ++j) v.emplace_back(Z[(std::size_t)j], normv(between(x, i, j)));
      std::sort(v.begin(), v.end());
      return v;
    };
    const auto alike = [&](int i, int j) {
      const auto a = around(i), b = around(j);
      for (std::size_t m = 0; m < a.size(); ++m)
        if (a[m].first != b[m].first || std::abs(a[m].second - b[m].second) > 0.1) return false;
      return true;
    };
    return std::abs(normv(between(x, p.first, p.second)) - normv(between(x, q.first, q.second))) < 0.1 &&
           ((alike(p.first, q.first) && alike(p.second, q.second)) || (alike(p.first, q.second) && alike(p.second, q.first)));
  }
  /// From atom i to atom j
  static Vec between(const Vec& x, int i, int j) {
    Vec d(3);
    for (std::size_t c = 0; c < 3; ++c) d[c] = x[3 * (std::size_t)j + c] - x[3 * (std::size_t)i + c];
    return d;
  }
  static Vec unit(Vec d) {
    const double n = std::max(normv(d), 1e-12);
    for (double& c : d) c /= n;
    return d;
  }
  std::vector<std::vector<int>> neighbours(const Vec& x) const {
    const std::vector<char> b = bonds(x);
    std::vector<std::vector<int>> to(geo_.n);
    std::size_t k = 0;
    for (int i = 0; i < (int)geo_.n; ++i)
      for (int j = 0; j < i; ++j, ++k)
        if (b[k]) to[(std::size_t)i].push_back(j), to[(std::size_t)j].push_back(i);
    return to;
  }
  /// The atoms on the side of j when the bond i-j is cut; with i among them: a ring
  std::vector<char> beyond_bond(const std::vector<std::vector<int>>& to, int i, int j) const {
    std::vector<char> seen(geo_.n, 0);
    std::vector<int> next{j};
    seen[(std::size_t)j] = 1;
    while (!next.empty()) {
      const int a = next.back();
      next.pop_back();
      for (int c : to[(std::size_t)a])
        if (!(a == j && c == i) && !seen[(std::size_t)c]) seen[(std::size_t)c] = 1, next.push_back(c);
    }
    return seen;
  }
  /// Ring bonds without a hydrogen, those of equivalent atoms once
  std::vector<std::vector<int>> rings(const Vec& x, int n) const {
    const std::vector<int> Z = charges(mol_);
    const auto to = neighbours(x);
    std::vector<std::vector<int>> out;
    for (int i = 0; i < (int)geo_.n; ++i)
      for (int j : to[(std::size_t)i])
        if (j < i && Z[(std::size_t)i] > 1 && Z[(std::size_t)j] > 1 && (int)out.size() < n && beyond_bond(to, i, j)[(std::size_t)i] &&
            std::none_of(out.begin(), out.end(), [&](const auto& o) { return twins(x, {o[0], o[1]}, {i, j}); }))
          out.push_back({i, j});
    return out;
  }
  /// The height of every atom with three neighbours above their plane (bohr, with a sign by the order of the neighbours) and the
  /// direction of that; 0 for the others
  std::vector<std::pair<double, Vec>> heights(const Vec& x, const std::vector<std::vector<int>>& to) const {
    std::vector<std::pair<double, Vec>> h(geo_.n);
    for (int i = 0; i < (int)geo_.n; ++i) {
      const auto& v = to[(std::size_t)i];
      if (v.size() != 3) continue;
      const Vec a = between(x, v[0], v[1]), b = between(x, v[0], v[2]);
      Vec m = unit({a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]});
      const double d = dotv(m, between(x, v[0], i));
      h[(std::size_t)i] = {d, std::move(m)};
    }
    return h;
  }
  /// Did a pyramid turn inside out from x to y?
  bool inverted(const Vec& x, const Vec& y) const {
    const auto to = neighbours(x);
    const auto a = heights(x, to), b = heights(y, to);
    for (std::size_t i = 0; i < geo_.n; ++i)
      if (a[i].first * b[i].first < 0 && std::min(std::abs(a[i].first), std::abs(b[i].first)) > kPyramid) return true;
    return false;
  }
  /// Structures close to products that pushing two atoms together does not reach: a hydrogen on a neighbour of its atom (on a saturated
  /// one: with the bond between the two cut, CH3CHO to CH4 + CO), two hydrogens of one atom or of neighbours off as H2, a pyramid inside out
  std::vector<Vec> rearranged(const Vec& x, int n) const {
    const std::vector<int> Z = charges(mol_);
    const auto to = neighbours(x);
    const auto put = [](Vec& y, int i, int from, const Vec& d, double far) {
      for (std::size_t c = 0; c < 3; ++c) y[3 * (std::size_t)i + c] = y[3 * (std::size_t)from + c] + far * d[c];
    };
    std::vector<Vec> out;
    std::vector<std::pair<int, int>> kept;
    const auto fresh = [&](int i, int j) {
      if ((int)out.size() >= n || std::any_of(kept.begin(), kept.end(), [&](const auto& q) { return twins(x, q, {i, j}); })) return false;
      kept.push_back({i, j});
      return true;
    };
    const auto height = heights(x, to);
    for (std::size_t i = 0; i < geo_.n && (int)out.size() < n; ++i) {  // pyramids inside out: the atom on the other side of its neighbours
      if (std::abs(height[i].first) < kPyramid) continue;
      Vec y(x);
      for (std::size_t c = 0; c < 3; ++c) y[3 * i + c] -= 2 * height[i].first * height[i].second[c];
      out.push_back(std::move(y));
    }
    for (int h = 0; h < (int)geo_.n; ++h) {
      if (Z[(std::size_t)h] != 1 || to[(std::size_t)h].size() != 1 || Z[(std::size_t)to[(std::size_t)h][0]] == 1) continue;
      const int a = to[(std::size_t)h][0];
      for (int b : to[(std::size_t)a]) {
        if (Z[(std::size_t)b] == 1 || !fresh(h, b)) continue;
        const double r = opt::covalent_radius(1) + opt::covalent_radius(Z[(std::size_t)b]);
        const auto& v = to[(std::size_t)b];
        Vec y(x), d(3, 0.0);
        if (v.size() >= 4) {
          const std::vector<char> side = beyond_bond(to, b, a);
          if (side[(std::size_t)b]) continue;
          d = unit(between(x, b, a));
          for (std::size_t i = 0; i < geo_.n; ++i)
            for (std::size_t c = 0; side[i] && c < 3; ++c) y[3 * i + c] += 3.0 * d[c];
        } else {
          for (int c : v) {
            const Vec u = unit(between(x, b, c));
            for (std::size_t k = 0; k < 3; ++k) d[k] -= u[k];
          }
          Vec across = between(x, b, h);  // the part of the way to the hydrogen now that is perpendicular to d
          const double p = dotv(across, unit(d));
          if (normv(d) > 0.3)
            for (std::size_t k = 0; k < 3; ++k) across[k] -= p * unit(d)[k];
          across = unit(across);
          if (v.size() == 1 || normv(d) <= 0.3)
            for (std::size_t k = 0; k < 3; ++k) d[k] = (normv(d) > 0.3 ? 0.35 * d[k] : 0.0) + across[k];
          d = unit(d);
        }
        put(y, h, b, d, r);
        out.push_back(std::move(y));
      }
    }
    for (int h = 0; h < (int)geo_.n; ++h)
      for (int g = 0; g < h; ++g) {
        if (Z[(std::size_t)h] != 1 || Z[(std::size_t)g] != 1 || to[(std::size_t)h].size() != 1 || to[(std::size_t)g].size() != 1) continue;
        const int a = to[(std::size_t)h][0], b = to[(std::size_t)g][0];
        if (Z[(std::size_t)a] == 1 || (a != b && std::find(to[(std::size_t)a].begin(), to[(std::size_t)a].end(), b) == to[(std::size_t)a].end()) || !fresh(h, g)) continue;
        const Vec apart = unit(between(x, h, g));
        Vec y(x), off(3);
        for (std::size_t c = 0; c < 3; ++c)
          off[c] = 0.5 * (x[3 * (std::size_t)h + c] + x[3 * (std::size_t)g + c] - x[3 * (std::size_t)a + c] - x[3 * (std::size_t)b + c]);
        off = unit(off);
        for (std::size_t c = 0; c < 3; ++c) {
          const double m = 0.5 * (x[3 * (std::size_t)h + c] + x[3 * (std::size_t)g + c]) + 2.5 * off[c];
          y[3 * (std::size_t)h + c] = m - 0.72 * apart[c], y[3 * (std::size_t)g + c] = m + 0.72 * apart[c];
        }
        out.push_back(std::move(y));
      }
    return out;
  }
  /// Paths from minimum `o` to those of them that are minima below the highest barrier asked for
  void rearrange(int o, int n) {
    const std::vector<Vec> start = rearranged(at(o), n);
    if (start.empty()) return;
    int found = 0;
    for (const OptResult& r : minimise(start, {}, 40, 0, true)) {
      // not converged: separate molecules, or almost there (minimum() goes on)
      if (!r.converged && fragments(positions(r.molecule)) == 1 && (r.trajectory.empty() || std::abs(r.trajectory.back().energy_change) > 2e-4)) continue;
      if (r.energy > res_.minima[0].energy + po_.max_barrier) continue;
      const int k = minimum(r);
      if (k < 0 || k == o || (alike(o, k) && !inverted(at(o), at(k))) || std::any_of(products_.begin(), products_.end(), [&](const auto& p) { return p.first == o && alike(p.second, k); })) continue;
      products_.push_back({o, k}), ++tried_[{std::min(o, k), std::max(o, k)}], ++found;
      add_band(o, k, geo_.path(at(o), opt::superimpose(at(o), at(k)), po_.images));
    }
    say("path: %d products built, %d of them new, %d evaluations\n", (int)start.size(), found, res_.evaluations);
  }
  /// One dihedral about every bond that parts of the molecule can turn about; `tops`: also groups of three or more equal end atoms (CH3)
  std::vector<std::vector<int>> rotors(const Vec& x, bool tops) const {
    std::vector<std::vector<int>> out;
    const std::vector<int> Z = charges(mol_);
    const std::vector<opt::Ic> all = opt::build_internals(Z, x);
    std::vector<std::vector<int>> next_to(geo_.n);
    for (const opt::Ic& b : all)
      if (b.type == opt::IcType::Bond) next_to[(std::size_t)b.a].push_back(b.b), next_to[(std::size_t)b.b].push_back(b.a);
    const auto top = [&](int centre, int other) {
      const auto& v = next_to[(std::size_t)centre];
      int first = -1;
      for (int i : v)
        if (i != other) {
          if (next_to[(std::size_t)i].size() != 1 || (first >= 0 && Z[(std::size_t)i] != Z[(std::size_t)first])) return false;
          first = i;
        }
      return v.size() >= 4;
    };
    for (const opt::Ic& d : all) {
      if (d.type == opt::IcType::Dihedral && !tops && (top(d.b, d.c) || top(d.c, d.b))) continue;
      if (d.type != opt::IcType::Dihedral || std::any_of(out.begin(), out.end(), [&](const auto& o) { return o[1] == d.b && o[2] == d.c; })) continue;
      // a ring: the far side of the bond is reached without it
      std::vector<char> seen(geo_.n, 0);
      std::vector<int> next{d.c};
      seen[(std::size_t)d.c] = 1;
      while (!next.empty()) {
        const int i = next.back();
        next.pop_back();
        for (const opt::Ic& b : all) {
          if (b.type != opt::IcType::Bond || (b.a != i && b.b != i)) continue;
          const int j = b.a == i ? b.b : b.a;
          if ((i == d.c && j == d.b) || seen[(std::size_t)j]) continue;
          seen[(std::size_t)j] = 1, next.push_back(j);
        }
      }
      if (!seen[(std::size_t)d.b]) out.push_back({d.a, d.b, d.c, d.d});
    }
    return out;
  }
  /// y is x with equivalent atoms exchanged; mirror: or the mirror image of that. Atoms are assigned one by one, each to one with the
  /// same distances to those before; a complete assignment counts when the two structures then lie on each other
  bool exchanged(const Vec& x, const Vec& y, bool mirror) const {
    const std::vector<int> Z = charges(mol_);
    const auto r = [](const Vec& a, std::size_t i, std::size_t j) {
      return std::hypot(a[3 * i] - a[3 * j], a[3 * i + 1] - a[3 * j + 1], a[3 * i + 2] - a[3 * j + 2]);
    };
    const bool rough = engine_.fine && !refined_;  // flat torsions (CH3) end a few tenths of a bohr apart
    std::vector<std::size_t> to(geo_.n);
    std::vector<char> taken(geo_.n, 0);
    int tries = 0;
    const std::function<bool(std::size_t)> assign = [&](std::size_t i) {
      if (++tries > 200000) return false;
      if (i == geo_.n) {
        if (mirror) return true;
        Vec z(x.size());
        for (std::size_t a = 0; a < geo_.n; ++a)
          for (std::size_t c = 0; c < 3; ++c) z[3 * a + c] = y[3 * to[a] + c];
        return per_atom(moved(opt::superimpose(x, z), -1, x)).second < (rough ? 0.6 : 0.3);
      }
      for (std::size_t j = 0; j < geo_.n; ++j) {
        if (taken[j] || Z[i] != Z[j]) continue;
        bool fits = true;
        for (std::size_t a = 0; a < i && fits; ++a) fits = std::abs(r(x, i, a) - r(y, j, to[a])) < (rough ? 0.4 : 0.15);
        if (!fits) continue;
        taken[j] = 1, to[i] = j;
        if (assign(i + 1)) return true;
        taken[j] = 0;
      }
      return false;
    };
    return assign(0);
  }
  /// The start, or the start with equivalent atoms exchanged or mirrored, which a rotation on the way may have done
  bool home(int m) const { return alike(0, m); }
  /// Energies of structures that differ by equivalent atoms or a mirror image agree to this: the coarse grid of the search is not invariant
  double equal() const { return engine_.fine && !refined_ ? 3e-4 : 5e-5; }
  /// The same minimum but for equivalent atoms exchanged, or its mirror image
  bool alike(int o, int m) const {
    return m == o || (m >= 0 && o >= 0 && std::abs(res_.minima[(std::size_t)m].energy - res_.minima[(std::size_t)o].energy) < equal() && exchanged(at(o), at(m), true));
  }
  /// Per product of a way uphill: is it connected to where the way began by what was found?
  std::vector<char> reached() const {
    const std::vector<int> c = parts();
    std::map<int, std::set<int>> from;  // per origin the parts of the graph it is in, as itself or as one like it
    std::vector<char> r;
    for (const auto& [o, k] : products_) {
      if (!from.count(o))
        for (int m = 0; m < (int)c.size(); ++m)
          if (alike(o, m)) from[o].insert(c[(std::size_t)m]);
      bool in = false;
      for (int m = 0; m < (int)c.size() && !in; ++m) in = from[o].count(c[(std::size_t)m]) > 0 && (alike(k, m) || turned(k, m));
      r.push_back(in);
    }
    return r;
  }
  /// Another path, by a detour, to products without a transition state on the way there. False: none left to try
  bool again() {
    const std::vector<char> r = reached();
    bool any = false;
    for (std::size_t i = 0; i < r.size(); ++i) {
      const auto [o, k] = products_[i];
      int& tried = tried_[{std::min(o, k), std::max(o, k)}];
      if (r[i] || tried >= kTries) continue;
      const Vec a = at(o), b = at(k);
      const std::vector<Vec> way = geo_.path(a, b, po_.images);
      std::mt19937 rng(po_.seed + (unsigned)bands_.size());
      add_band(o, k, tried++ == 1 ? way : detoured(a, way[way.size() / 2], b, rng));
      say("path: new band %d between minima %d and %d\n", (int)bands_.size() - 1, o, k);
      any = true;
    }
    return any;
  }
  /// No bond changes, equivalent atoms change places over less than kTrivial, and no pyramid turns inside out
  bool trivial(const PathSaddle& t) const {
    if (t.from < 0 || t.to < 0 || !t.formed.empty() || !t.broken.empty()) return false;
    const PathMinimum &a = res_.minima[(std::size_t)t.from], &b = res_.minima[(std::size_t)t.to];
    return t.energy - a.energy < kTrivial && std::abs(a.energy - b.energy) < equal() && exchanged(at(t.from), at(t.to), false) && !inverted(at(t.from), at(t.to));
  }
  /// PathResult::selection
  void select(bool all_of_them) {
    hide_ = !all_of_them;
    const auto product = [&](const PathSaddle& t) { return res_.minima[(std::size_t)t.to].energy; };
    std::vector<int> all;
    for (std::size_t k = 0; k < res_.saddles.size(); ++k) {
      PathSaddle& t = res_.saddles[k];
      if (t.from < 0 || t.to < 0 || t.from == t.to) continue;
      if (!home(t.from) && home(t.to)) {
        std::swap(t.from, t.to), std::swap(t.formed, t.broken);
        for (double& v : t.mode) v = -v;
      }
      if (home(t.from)) all.push_back((int)k);
    }
    std::stable_sort(all.begin(), all.end(), [&](int a, int b) { return res_.saddles[(std::size_t)a].energy < res_.saddles[(std::size_t)b].energy; });
    for (int k : all) {
      const PathSaddle& t = res_.saddles[(std::size_t)k];
      const bool twice = std::any_of(res_.selection.begin(), res_.selection.end(), [&](int o) {  // the same with equivalent atoms
        const PathSaddle& u = res_.saddles[(std::size_t)o];
        return std::abs(u.energy - t.energy) < equal() && std::abs(product(u) - product(t)) < equal() && u.formed.size() == t.formed.size();
      });
      if (twice || t.energy - res_.minima[0].energy > po_.max_barrier + margin()) continue;
      if (hide_ && trivial(t)) ++res_.trivial;
      else res_.selection.push_back(k);
    }
  }

  PathResult climb_from(const Vec& x0, const SaddleStart& s) {
    Vec x = x0;
    for (const auto& atoms : s.along) (void)opt::coordinate(atoms, x);  // refused before anything is computed
    double E = 0;
    if (s.minimum) {
      const OptResult o = minimise({x}).front();
      if (!o.converged) throw std::runtime_error("find_saddles: the minimisation of the structure did not converge");
      minimum(o);
      x = at(0), E = res_.minima[0].energy;
      say("path: minimised, E %.6f, %d evaluations\n", E, res_.evaluations);
    } else {
      E = compute({x}).front().energy;
    }
    ways(x, E, 0, s);
    try {
      climb_all();
    } catch (const std::exception& e) {  // an SCF that does not converge, a coordinate that is not defined: what was found before is worth keeping
      if (res_.saddles.empty() || dynamic_cast<const std::bad_alloc*>(&e)) throw;
      note_ = std::string("; ended early: ") + e.what();
    }
    if (s.minimum) {
      select(s.trivial || s.directions == 0);
      open_ends();
    }
    double low = res_.selection.empty() ? std::numeric_limits<double>::infinity() : res_.saddles[(std::size_t)res_.selection[0]].energy;
    for (const PathSaddle& t : res_.saddles)
      if (!s.minimum || (s.directions == 0 && t.from == 0 && t.to != 0)) low = std::min(low, t.energy);
    res_.connected = std::isfinite(low);
    if (res_.connected && s.minimum) res_.barrier = low - res_.minima[0].energy;
    refine();
    vibrate();
    res_.message = full() ? "limit of evaluations or minima reached" : res_.connected ? "transition state found" : "no transition state found";
    return finished();
  }

  PathResult explore(const Vec& a, const Vec* b, const Exploration& e) {
    SaddleStart s = e.ways;
    s.minimum = true;
    if (s.directions == 0) s.directions = 16;
    if (b) {
      ends(a, opt::superimpose(a, *b));
      if (same(at(0), at(1), 1e-2)) b = nullptr, res_.minima.pop_back(), note_ = "; both structures are the same minimum";
    } else {
      const OptResult o = minimise({a}).front();
      if (!o.converged) throw std::runtime_error("explore: the minimisation of the structure did not converge");
      minimum(o);
    }
    try {
      if (b) first_bands(), between();
      std::set<int> left;  // uphill already
      while (!full()) {
        const std::vector<int> d = steps(b ? 2 : 1);
        int next = -1;
        for (int m = 0; m < (int)d.size(); ++m) {
          const PathMinimum& p = res_.minima[(std::size_t)m];
          if (d[(std::size_t)m] > e.depth || !p.converged || p.energy > res_.minima[0].energy + po_.max_barrier || fragments(at(m)) > 1) continue;
          if (std::any_of(left.begin(), left.end(), [&](int o) { return alike(o, m); })) continue;
          if (next < 0 || std::pair(d[(std::size_t)m], p.energy) < std::pair(d[(std::size_t)next], res_.minima[(std::size_t)next].energy)) next = m;
        }
        if (next < 0) break;
        left.insert(next);
        say("path: uphill from minimum %d, E %.6f, %d evaluations\n", next, res_.minima[(std::size_t)next].energy, res_.evaluations);
        ways(at(next), res_.minima[(std::size_t)next].energy, next, s);
        climb_all();
        if (b) between();
      }
    } catch (const std::exception& err) {
      if (res_.saddles.empty() || dynamic_cast<const std::bad_alloc*>(&err)) throw;
      note_ += std::string("; ended early: ") + err.what();
    }
    if (b) route();
    if (res_.connected && !full()) images();
    network(s.trivial);
    open_ends();
    refine();
    vibrate();
    res_.message = full() ? "limit of evaluations or minima reached" : b ? res_.connected ? "connected" : "no path between the two structures" : res_.selection.empty() ? "no transition state found" : "explored";
    if (!b) res_.connected = !res_.selection.empty();
    return finished();
  }

  PathResult run(const Vec& a, const Vec& b) {
    ends(a, opt::superimpose(a, b));
    if (same(at(0), at(1), 1e-2)) {
      res_.message = "both structures are the same minimum";
      return res_;
    }
    first_bands();
    between();
    route();
    if (res_.connected && !full()) images();
    if (po_.relax_images && !res_.images.empty() && !full()) relax_images();
    refine();
    vibrate();
    res_.message = full() ? "limit of evaluations or minima reached" : res_.connected ? "connected" : "no further path found";
    for (const PathStep& s : res_.route)
      if (s.saddle < 0)
        note_ += swapped(s.from, s.to) ? "; minimum " + std::to_string(s.to) + " is minimum " + std::to_string(s.from) + " with equivalent end atoms exchanged"
                 : turned(s.from, s.to) ? "; minima " + std::to_string(s.from) + " and " + std::to_string(s.to) + " are the same separate molecules in two arrangements"
                                      : "; no transition state found between minima " + std::to_string(s.from) + " and " + std::to_string(s.to);
    return finished();
  }

 private:
  PathResult finished() {
    res_.message += note_;
    say("path: %.1f s, %.1f of them for %d energies and gradients, %.1f for frequencies\n", omp_get_wtime() - begun_, energies_, res_.evaluations, vibrations_);
    return res_;
  }
  /// The highest energy a way uphill may have: above the first structure, or above the guess it began at
  double ceiling(const Band& b) const {
    if (b.followed) return std::numeric_limits<double>::infinity();
    return (res_.minima.empty() ? b.start_energy : res_.minima[0].energy) + po_.max_barrier;
  }
  /// Bands whose search on the model has stalled: from where they are, step by computed step on a computed Hessian
  void rescue() {
    if (stalled_.empty()) return;
    for (const std::size_t i : std::exchange(stalled_, {})) {
      const std::pair<int, int> ends{bands_[i].from, bands_[i].to};
      // the scans that came to one of them have closed those bonds
      if (!aside_.count(i) && ends.first >= 0 && ends.second >= 0 && std::find(products_.begin(), products_.end(), ends) == products_.end() && close_once(ends.first, ends.second) && forming(ends.first, ends.second)) continue;
      if (!aside_.count(i) && (exchange_ends(ends.first, ends.second) || turning(ends.first, ends.second))) continue;
      Band& b = bands_[i];
      b.followed = true, b.done = b.over = false, b.x.clear(), b.last.clear(), b.rounds = 0;
      b.curvature = exact(b.saddle), b.direction = b.mode, b.sign = 1;
      say("path: band %d goes on with computed curvatures\n", (int)i);
    }
    scan_ways();
  }
  /// Until minima 0 and 1 are connected or nothing is left to try
  void between() {
    while (!full()) {
      if (std::all_of(bands_.begin(), bands_.end(), [](const Band& s) { return s.done; }) && !link()) break;
      round();
      if (const std::vector<int> c = parts(); c[0] == c[1]) {
        for (Band& b : bands_) b.done = b.done || b.linking;
        std::erase_if(stalled_, [&](std::size_t i) { return bands_[i].linking; });
      }
      rescue();
    }
  }
  void climb_all() {
    scan_ways();
    if (const auto [o, n] = std::exchange(build_, {-1, 0}); o >= 0) rearrange(o, n);
    while (!full() && (std::any_of(bands_.begin(), bands_.end(), [](const Band& b) { return !b.done; }) || again())) round(), rescue();
  }
  /// PathResult::unconnected
  void open_ends() {
    const std::vector<char> r = reached();
    for (std::size_t k = 0; k < r.size(); ++k)
      if (!r[k] && std::find(res_.unconnected.begin(), res_.unconnected.end(), products_[k].second) == res_.unconnected.end())
        res_.unconnected.push_back(products_[k].second);
  }
  /// Per minimum the number of steps from the structures given (the first `given` minima) over what was found; many: none
  std::vector<int> steps(int given) const {
    std::vector<int> d(res_.minima.size(), 1 << 20);
    for (int m = 0; m < given && m < (int)d.size(); ++m) d[(std::size_t)m] = 0;
    for (bool more = true; more;) {
      more = false;
      for (const PathStep& e : edges_) {
        int &u = d[(std::size_t)e.from], &v = d[(std::size_t)e.to];
        if (u > v + 1) u = v + 1, more = true;
        if (v > u + 1) v = u + 1, more = true;
      }
    }
    return d;
  }
  /// PathResult::selection of an exploration: every kind of transition state below max_barrier once
  void network(bool all_of_them) {
    hide_ = !all_of_them;
    const auto E = [&](int m) { return res_.minima[(std::size_t)m].energy; };
    std::vector<int> all;
    for (std::size_t k = 0; k < res_.saddles.size(); ++k)
      if (res_.saddles[k].from >= 0 && res_.saddles[k].to >= 0 && res_.saddles[k].from != res_.saddles[k].to) all.push_back((int)k);
    std::stable_sort(all.begin(), all.end(), [&](int a, int b) { return res_.saddles[(std::size_t)a].energy < res_.saddles[(std::size_t)b].energy; });
    for (int k : all) {
      const PathSaddle& t = res_.saddles[(std::size_t)k];
      if (t.energy - E(0) > po_.max_barrier + margin()) continue;
      const bool twice = std::any_of(res_.selection.begin(), res_.selection.end(), [&](int o) {
        const PathSaddle& u = res_.saddles[(std::size_t)o];
        const auto [a, b] = std::minmax(E(u.from), E(u.to));
        const auto [c, d] = std::minmax(E(t.from), E(t.to));
        return std::abs(u.energy - t.energy) < equal() && std::abs(a - c) < equal() && std::abs(b - d) < equal() && u.formed.size() + u.broken.size() == t.formed.size() + t.broken.size();
      });
      if (twice) continue;
      if (hide_ && trivial(t)) ++res_.trivial;
      else res_.selection.push_back(k);
    }
  }
  /// The search level may put a transition state above max_barrier that belongs below: refine() decides
  double margin() const { return engine_.fine ? 0.003 : 0.0; }
  /// The transition states in the result and the minima beside them
  std::pair<std::set<int>, std::set<int>> shown() const {
    std::set<int> s(res_.selection.begin(), res_.selection.end()), m;
    for (const PathRoute& r : res_.routes)
      for (const PathStep& p : r.steps) {
        if (p.saddle >= 0) s.insert(p.saddle);
        m.insert(p.from), m.insert(p.to);
      }
    if (res_.selection.empty() && res_.routes.empty())
      for (std::size_t k = 0; k < res_.saddles.size(); ++k) s.insert((int)k);
    for (int k : s)
      for (const int e : {res_.saddles[(std::size_t)k].from, res_.saddles[(std::size_t)k].to})
        if (e >= 0) m.insert(e);
    for (int k : res_.unconnected) m.insert(k);
    if (!res_.minima.empty()) m.insert(0);
    return {s, m};
  }
  /// What was found with PathOptions::rough, once more with the calculation asked for
  void refine() {
    if (!engine_.fine) return;
    const auto [s, m] = shown();
    const std::vector<int> saddles(s.begin(), s.end()), minima(m.begin(), m.end());
    std::vector<Vec> focus;
    for (int k : saddles) focus.push_back(positions(res_.saddles[(std::size_t)k].molecule));
    for (int k : minima) focus.push_back(at(k));
    if (focus.empty()) return;
    const double t = omp_get_wtime();
    const int before = res_.evaluations;
    std::vector<Matrix> H;
    for (const Vec& x : focus) model_.fit({x}), H.push_back(hessian(x));
    fine_ = true;
    if (engine_.begin) engine_.begin((int)focus.size());
    std::vector<int> n(focus.size(), 0);
    std::vector<char> ok(focus.size(), 0);  // 1: converged; 2: not, but its energy is that of the calculation asked for
    std::vector<double> rough;
    for (int k : saddles) rough.push_back(res_.saddles[(std::size_t)k].energy);
    for (int k : minima) rough.push_back(res_.minima[(std::size_t)k].energy);
    busy([&] {
      crew_.run((int)focus.size(), [&](int i) {
        const std::size_t u = (std::size_t)i;
        try {
          if (u < saddles.size()) {
            PathSaddle& p = res_.saddles[(std::size_t)saddles[u]];
            const double e = p.energy;
            try {
              ok[u] = refine_saddle(p, H[u], n[u], i);
              if (!ok[u] && engine_.curvature) ok[u] = refine_saddle(p, projected(engine_.curvature(p.molecule).hessian, positions(p.molecule)), n[u], i);
            } catch (const std::runtime_error&) {
            }
            if (!ok[u] && p.energy != e) ok[u] = 2;
          } else {
            PathMinimum& p = res_.minima[(std::size_t)minima[u - saddles.size()]];
            OptOptions oo;
            oo.convergence = po_.convergence, oo.max_steps = 60, oo.hessian = curved(H[u]);
            const OptResult o = optimize(p.molecule, [&](const Molecule& q) { return ++n[u], checked(q, i); }, oo);
            p.molecule = o.molecule, p.energy = o.energy, p.converged = o.converged, ok[u] = o.converged ? 1 : 2;
          }
        } catch (const std::runtime_error&) {
        }
      });
    });
    if (engine_.commit) engine_.commit();
    fine_ = false, refined_ = true;
    double shift = 0;
    int failed = 0;
    std::vector<char> done_s(res_.saddles.size(), 0), done_m(res_.minima.size(), 0);
    for (std::size_t u = 0; u < focus.size(); ++u) {
      res_.evaluations += n[u];
      if (ok[u] != 1) ++failed;
      if (!ok[u]) continue;
      if (ok[u] == 2) (u < saddles.size() ? res_.saddles[(std::size_t)saddles[u]].refined : res_.minima[(std::size_t)minima[u - saddles.size()]].refined) = false;
      if (u < saddles.size()) done_s[(std::size_t)saddles[u]] = 1;
      else done_m[(std::size_t)minima[u - saddles.size()]] = 1;
      if (u >= saddles.size() && minima[u - saddles.size()] == 0) shift = res_.minima[0].energy - rough[u];
    }
    if (minima.empty() && !saddles.empty()) shift = res_.saddles[(std::size_t)saddles[0]].energy - rough[0];
    for (std::size_t k = 0; k < done_s.size(); ++k)
      if (!done_s[k]) {
        PathSaddle& p = res_.saddles[k];
        const auto i = std::find(saddles.begin(), saddles.end(), (int)k);
        p.refined = false, p.energy = (i == saddles.end() ? p.energy : rough[(std::size_t)(i - saddles.begin())]) + shift;
      }
    for (std::size_t k = 0; k < done_m.size(); ++k)
      if (!done_m[k]) {
        PathMinimum& p = res_.minima[k];
        const auto i = std::find(minima.begin(), minima.end(), (int)k);
        p.refined = false, p.energy = (i == minima.end() ? p.energy : rough[saddles.size() + (std::size_t)(i - minima.begin())]) + shift;
      }
    if (failed > 0) note_ += "; " + std::to_string(failed) + " structures did not converge in the refinement";
    // the images: the difference at the stationary points, between them in proportion
    for (PathImage& i : res_.images) i.energy += shift;
    std::erase_if(res_.selection, [&](int k) { return res_.saddles[(std::size_t)k].energy - res_.minima[0].energy > po_.max_barrier; });
    if (hide_) res_.trivial += (int)std::erase_if(res_.selection, [&](int k) { return trivial(res_.saddles[(std::size_t)k]); });
    std::stable_sort(res_.selection.begin(), res_.selection.end(), [&](int a, int b) { return res_.saddles[(std::size_t)a].energy < res_.saddles[(std::size_t)b].energy; });
    if (!res_.routes.empty()) route();
    say("path: %d structures refined, %d energies and gradients, %.1f s\n", (int)focus.size(), res_.evaluations - before, omp_get_wtime() - t);
  }
  /// H after a step that changed the gradient by d (R. H. Bofill, J. Comput. Chem. 15, 1 (1994))
  static void bofill(Matrix& H, const Vec& step, Vec d) {
    const std::size_t n3 = step.size();
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < n3; ++j) d[i] -= H(i, j) * step[j];
    const double ds = dotv(d, step), ss = dotv(step, step), dd = dotv(d, d), phi = dd > 0 ? ds * ds / (dd * ss) : 0;
    if (std::abs(ds) <= 1e-14) return;
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < n3; ++j)
        H(i, j) += phi * d[i] * d[j] / ds + (1 - phi) * ((d[i] * step[j] + step[i] * d[j]) / ss - ds * step[i] * step[j] / (ss * ss));
  }
  /// The step uphill along the curvature closest to `mode` (which becomes it) and downhill along the rest, whatever their signs, each at
  /// most `longest`. stride > 0: that far along the mode as long as its curvature is not negative
  static Vec uphill(const Matrix& H, const Vec& g, Vec& mode, double stride, double longest, double* curvature = nullptr) {
    const std::size_t n3 = g.size();
    Vec w, step(n3, 0.0);
    const Matrix V = la::eigh(H, w);
    const Vec o = columns(V, mode), gt = columns(V, g);
    std::size_t up = 0;
    for (std::size_t k = 1; k < n3; ++k)
      if (w[k] < 500 && std::abs(o[k]) > std::abs(o[up])) up = k;
    Vec s(n3, 0.0);
    s[up] = gt[up] / std::max(std::abs(w[up]), 0.005);
    if (stride > 0 && w[up] > -5e-3) s[up] = o[up] < 0 ? -stride : stride;
    s[up] = std::clamp(s[up], -longest, longest);
    // the rest within the same length by a level shift: scaled down instead, the soft torsions left nothing for the bonds
    const auto rest = [&](double shift) {
      double ss = 0;
      for (std::size_t k = 0; k < n3; ++k)
        if (k != up && w[k] < 500) s[k] = -gt[k] / (std::max(std::abs(w[k]), 0.005) + shift), ss += s[k] * s[k];
      return std::sqrt(ss);
    };
    if (rest(0) > longest) {
      double lo = 0, hi = normv(g) / longest;
      for (int r = 0; r < 60; ++r) (rest(0.5 * (lo + hi)) > longest ? lo : hi) = 0.5 * (lo + hi);
      rest(hi);
    }
    for (std::size_t k = 0; k < n3; ++k)
      for (std::size_t i = 0; s[k] != 0 && i < n3; ++i) step[i] += s[k] * V(i, k);
    for (std::size_t i = 0; i < n3; ++i) mode[i] = V(i, up) * (o[up] < 0 ? -1 : 1);
    if (curvature) *curvature = w[up];
    return step;
  }
  /// The computed Hessian at x, overall motions far above the rest; from differences of gradients (which the model learns) without an
  /// analytic one
  Matrix exact(const Vec& x) {
    const std::size_t n3 = x.size();
    Matrix H(n3, n3);
    const double t = omp_get_wtime();
    if (engine_.curvature) {
      crew_.run(1, [&](int) {
        crew_.adapt();
        H = engine_.curvature(at_positions(mol_, x)).hessian;
      });
      vibrations_ += omp_get_wtime() - t;
    } else {
      std::vector<Vec> y;
      for (const double h : {kDifference, -kDifference})
        for (std::size_t i = 0; i < n3; ++i) y.push_back(x), y.back()[i] += h;
      const auto r = compute(y);
      for (std::size_t i = 0; i < n3; ++i)
        for (std::size_t j = 0; j < n3; ++j) H(i, j) = (r[i].gradient.a[j] - r[n3 + i].gradient.a[j]) / (2 * kDifference);
    }
    return projected(H, x);
  }
  static Matrix projected(Matrix H, const Vec& x) {
    const std::size_t n3 = x.size();
    Matrix P(n3, n3), S(n3, n3);
    for (std::size_t i = 0; i < n3; ++i) P(i, i) = 1;
    const auto rigid = opt::rigid_motions(x);
    for (const Vec& v : rigid)
      for (std::size_t i = 0; i < n3; ++i)
        for (std::size_t j = 0; j < n3; ++j) P(i, j) -= v[i] * v[j];
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < n3; ++j) S(i, j) = 0.5 * (H(i, j) + H(j, i));
    H = la::gemm(P, false, la::gemm(S, false, P, false), false);
    for (const Vec& v : rigid)
      for (std::size_t i = 0; i < n3; ++i)
        for (std::size_t j = 0; j < n3; ++j) H(i, j) += 1000.0 * v[i] * v[j];
    return H;
  }
  /// Partitioned RFO steps along the reaction with a Hessian updated on the way, from close by
  bool refine_saddle(PathSaddle& p, Matrix H, int& n, int task) {
    Vec x = positions(p.molecule), mode = p.mode, g, last, step;
    const std::size_t n3 = x.size();
    for (int it = 0; it < 25; ++it) {
      const EnergyGradient e = checked(at_positions(mol_, x), task);
      ++n;
      g = internal(x, e.gradient.a);
      p.molecule = at_positions(mol_, x), p.energy = e.energy, p.gradient = e.gradient;
      const auto [rms, max] = per_atom(g);
      if (rms <= po_.convergence.grms && max <= po_.convergence.gmax) {
        p.mode = mode;
        return true;
      }
      if (it > 0) bofill(H, step, moved(g, -1, last));
      step = uphill(H, g, mode, 0.0, 0.15);
      last = g, x = moved(std::move(x), 1, step);
    }
    return false;
  }
  /// Frequencies of what is shown
  void vibrate() {
    if (!po_.frequencies || !engine_.hessian) return;
    const auto [s, m] = shown();
    struct Job {
      const Molecule* at;
      std::optional<Vibrations>* to;
      double energy;
      PathSaddle* saddle = nullptr;
    };
    std::vector<Job> job;
    for (int k : s) job.push_back({&res_.saddles[(std::size_t)k].molecule, &res_.saddles[(std::size_t)k].vibrations, res_.saddles[(std::size_t)k].energy, &res_.saddles[(std::size_t)k]});
    for (int k : m)
      if (res_.minima[(std::size_t)k].converged) job.push_back({&res_.minima[(std::size_t)k].molecule, &res_.minima[(std::size_t)k].vibrations, res_.minima[(std::size_t)k].energy});
    const double t = omp_get_wtime();
    std::atomic<int> failed{0}, extra{0};
    if (engine_.begin) engine_.begin((int)job.size());
    fine_ = (bool)engine_.fine;
    crew_.run((int)job.size(), [&](int i) {
      const Job& j = job[(std::size_t)i];
      const auto at = [&](const Molecule& m, const Matrix& H, double E) {
        Vibrations v;
        v.frequencies = frequencies(m, H), v.thermo = thermo(m, v.frequencies, E, po_.thermo);
        return v;
      };
      try {
        crew_.adapt();
        const HessianResult h = engine_.hessian(*j.at);
        *j.to = at(*j.at, h.hessian, j.energy);
        // a top between two transition states: the threshold was met beside the true one (triazole, 0.03 kcal/mol higher)
        for (int again = 0; j.saddle && (*j.to)->frequencies.imaginary > 1 && again < 1; ++again) {
          PathSaddle p = *j.saddle;
          const Vec x = positions(p.molecule);
          const Matrix H = projected(h.hessian, x);
          Vec w, side(x.size());
          const Matrix V = la::eigh(H, w);
          const Vec o = columns(V, p.mode);
          const std::size_t k = std::abs(o[0]) > std::abs(o[1]) ? 1 : 0;
          for (std::size_t c = 0; c < x.size(); ++c) side[c] = V(c, k);
          int n = 0;
          p.molecule = at_positions(mol_, moved(x, 0.3, side));
          const bool there = refine_saddle(p, H, n, i);
          extra += n;
          if (po_.verbosity > 1) std::printf("path:   beside a second-order point: %d steps, %s, E %.7f, before %.7f, moved %.3f\n", n, there ? "converged" : "not converged", p.energy, j.energy, per_atom(moved(positions(p.molecule), -1, x)).second);
          if (!there || p.energy > j.energy + 1e-5) break;
          Vibrations v = at(p.molecule, engine_.hessian(p.molecule).hessian, p.energy);
          if (v.frequencies.imaginary != 1) break;
          p.vibrations = std::move(v);
          *j.saddle = std::move(p);
        }
      } catch (const std::runtime_error&) {
        ++failed;
      }
    });
    fine_ = false;
    if (engine_.commit) engine_.commit();
    res_.evaluations += extra;
    if (extra > 0 && !res_.routes.empty()) route();
    vibrations_ += omp_get_wtime() - t;
    int more = 0;
    for (int k : s)
      if (const auto& v = res_.saddles[(std::size_t)k].vibrations; v && v->frequencies.imaginary != 1) ++more;
    if (more > 0) note_ += "; " + std::to_string(more) + " of the transition states do not have exactly one imaginary frequency";
    if (failed > 0) note_ += "; " + std::to_string(failed) + " frequency calculations failed";
    say("path: frequencies of %d structures, %.1f s\n", (int)job.size(), vibrations_);
  }
  /// Ways uphill out of x (minimum `origin`), or from a guess
  void ways(const Vec& x, double E, int origin, const SaddleStart& s) {
    Matrix H;
    const auto add = [&](std::optional<opt::Ic> ic, Vec d, double sign, bool over, std::vector<int> atoms = {}) {
      Band b;
      b.origin = origin;
      b.atoms = std::move(atoms);
      b.along = ic, b.direction = std::move(d), b.sign = sign, b.start_energy = E, b.saddle = x, b.value = ic ? opt::ic_value(*ic, x) : 0.0, b.mode = b.direction, b.over = over;
      if (!ic) b.curvature = H;
      bands_.push_back(std::move(b));
    };
    std::vector<std::pair<double, Vec>> soft;
    const auto modes = [&] {
      H = exact(x);
      Vec w;
      const Matrix V = la::eigh(H, w);
      for (std::size_t k = 0; k < x.size() && w[k] < 500; ++k) {
        Vec m(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) m[i] = V(i, k);
        soft.emplace_back(w[k], std::move(m));
      }
    };
    bool over = false;  // a guess near the top: along the negative curvature that has most of the coordinate
    if (!s.minimum) {
      modes();
      for (const auto& atoms : s.along) {
        Vec t(x.size(), 0.0);
        opt::ic_derivative(opt::coordinate(atoms, x), x, t.data());
        const Vec* best = nullptr;
        double most = 0.1;
        for (const auto& [c, m] : soft)
          if (const double o = std::abs(dotv(m, t)) / normv(t); c < -5e-4 && o > most) most = o, best = &m;
        if (best) add({}, *best, 1.0, false), over = true;
      }
    }
    for (const auto& atoms : s.along)
      for (const double sign : {1.0, -1.0})
        if (!over) add(opt::coordinate(atoms, x), Vec(), sign, false, atoms);
    if (s.minimum && s.directions > 0) {
      for (const auto& atoms : rotors(x, s.trivial))
        for (const double sign : {1.0, -1.0}) add(opt::coordinate(atoms, x), Vec(), sign, false, atoms);
      for (const auto& atoms : contacts(x, s.directions)) add(opt::coordinate(atoms, x), Vec(), -1.0, false, atoms);
      for (const auto& atoms : rings(x, s.directions)) add(opt::coordinate(atoms, x), Vec(), 1.0, false, atoms);
      build_ = {origin, s.directions};
    }
    if (s.along.empty() || s.directions > 0) {
      if (s.minimum && po_.explore > 0) modes();
      const std::size_t n = std::min<std::size_t>(soft.size(), s.minimum ? (std::size_t)po_.explore : 1);
      for (std::size_t k = 0; k < n; ++k) {
        const bool over = soft[k].first < -5e-4;
        for (const double sign : {1.0, -1.0})
          if (!over || sign > 0) add({}, soft[k].second, sign, false);
      }
    }
  }

  bool full() const { return res_.evaluations >= po_.max_evaluations || (int)res_.minima.size() > po_.max_minima; }
  bool same(const Vec& x, const Vec& y, double least) const {
    if (!(model_.difference(x, y) < least)) return false;
    const auto [rms, max] = per_atom(moved(opt::superimpose(x, y), -1, x));
    return rms < kSameAtoms && max < kSameAtom;
  }
  Vec at(int minimum) const { return positions(res_.minima[(std::size_t)minimum].molecule); }
  template <class... A>
  void say(const char* fmt, A... a) const {
    if (po_.log) {
      char line[512];
      std::snprintf(line, sizeof line, fmt, a...);
      po_.log(line);
    } else if (po_.verbosity > 0) {
      std::printf(fmt, a...), std::fflush(stdout);
    }
  }

  /// Time spent on energies and gradients, for the last line of the output
  template <class F>
  void busy(const F& f) {
    const double t = omp_get_wtime();
    f();
    energies_ += omp_get_wtime() - t;
  }
  EnergyGradient checked(const Molecule& m, int w) {
    crew_.adapt();
    EnergyGradient e = fine_ ? engine_.fine(m, w) : engine_.f(m, w);
    bool ok = std::isfinite(e.energy) && e.gradient.rows == m.atoms.size() && e.gradient.cols == 3;
    for (double v : e.gradient.a) ok = ok && std::isfinite(v);
    if (!ok) throw std::invalid_argument("find_path: the energy or gradient is not finite, or the gradient not natom x 3");
    return e;
  }
  /// failed: points without an SCF solution get their reason there and an infinite energy instead of ending the search
  std::vector<EnergyGradient> compute(const std::vector<Vec>& x, std::vector<std::string>* failed = nullptr) {
    std::vector<EnergyGradient> r(x.size());
    if (failed) failed->assign(x.size(), "");
    if (engine_.begin) engine_.begin((int)x.size());
    busy([&] {
      crew_.run((int)x.size(), [&](int i) {
        try {
          r[(std::size_t)i] = checked(at_positions(mol_, x[(std::size_t)i]), i);
        } catch (const std::runtime_error& e) {
          if (!failed) throw;
          (*failed)[(std::size_t)i] = e.what(), r[(std::size_t)i].energy = std::numeric_limits<double>::infinity();
        }
      });
    });
    if (engine_.commit) engine_.commit();
    res_.evaluations += (int)x.size();
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (failed && !(*failed)[i].empty()) continue;
      model_.add(x[i], r[i].energy, r[i].gradient.a);
      if (po_.on_point) po_.on_point(at_positions(mol_, x[i]), r[i]);
    }
    return r;
  }
  /// Minimises from every start at the same time; the model learns the points that are new to it
  std::vector<OptResult> minimise(const std::vector<Vec>& start, const std::vector<Matrix>& curvature = {}, int steps = 100, double trust = 0, bool may_fail = false) {
    std::vector<OptResult> r(start.size());
    if (engine_.begin) engine_.begin((int)start.size());
    busy([&] { crew_.run((int)start.size(), [&](int i) {
      OptResult& o = r[(std::size_t)i];
      OptOptions oo;
      oo.convergence = po_.convergence, oo.max_steps = steps;
      if (!curvature.empty()) oo.hessian = curvature[(std::size_t)i];
      if (trust > 0) oo.trust = oo.trust_max = trust;
      oo.on_step = [&](const OptStep& s) {
        const int k = minimum_at(positions(s.molecule), s.energy, 0.5 * kSameMinimum);
        o.trajectory.push_back(s);
        if (k >= 0) throw Reached{k};
        // a built product that levels off above the highest barrier asked for
        if (may_fail && s.step > 5 && std::abs(s.energy_change) < 2e-3 && s.energy > res_.minima[0].energy + po_.max_barrier + 0.02) throw std::runtime_error("too high");
      };
      try {
        o = optimize(at_positions(mol_, start[(std::size_t)i]), [&](const Molecule& m) { return checked(m, i); }, oo);
      } catch (const Reached& at_minimum) {  // a minimum that is known already: the rest of the way tells nothing new
        const PathMinimum& m = res_.minima[(std::size_t)at_minimum.k];
        o.converged = true, o.gradient = o.trajectory.back().gradient, o.molecule = m.molecule, o.energy = m.energy;
        o.evaluations = (int)o.trajectory.size();
      } catch (const std::runtime_error&) {  // no SCF solution on the way down: as far as it came
        if (o.trajectory.empty() && !may_fail) throw;
        o.converged = false;
        if (o.trajectory.empty()) {
          o.molecule = at_positions(mol_, start[(std::size_t)i]), o.energy = std::numeric_limits<double>::infinity();
          return;
        }
        const OptStep& s = o.trajectory.back();
        o.gradient = s.gradient, o.molecule = s.molecule, o.energy = s.energy;
        o.evaluations = (int)o.trajectory.size();
      }
    }); });
    if (engine_.commit) engine_.commit();
    for (const OptResult& o : r) {
      res_.evaluations += o.evaluations;
      if (po_.on_point)
        for (const OptStep& s : o.trajectory) po_.on_point(s.molecule, {s.energy, s.gradient, 0});
      for (auto s = o.trajectory.rbegin(); s != o.trajectory.rend(); ++s) {
        const Vec x = positions(s->molecule);
        bool known = s->energy > o.energy + kHigh;
        for (std::size_t a = 0; a < model_.size() && !known; ++a) known = model_.difference(x, model_.point(a)) < 0.02;
        if (!known) model_.add(x, s->energy, s->gradient.a);
      }
    }
    return r;
  }

  /// A way uphill along a mode: computed step by computed step, everything across it downhill, on the Hessian of the start, which is updated.
  /// Until the force is small where the curvature along it is negative. (On the model alone such a walk went to and fro by
  /// 60 kcal/mol for ammonia, and whether it arrived depended on the rounding of the BLAS)
  template <class Learn>
  void follow(Band& b, int task, int name, std::atomic<int>& total, int& evaluations, std::string& why, const Learn& learn) {
    Matrix H = std::move(b.curvature);
    Vec x = b.saddle, mode = moved(Vec(x.size(), 0.0), b.sign, b.direction), last, step;
    double c = 0, reach = kStride, before = 0, expected = 0;  // the change of energy the Hessian predicts for the last step
    uphill(H, Vec(x.size(), 0.0), mode, 0, 1, &c);
    if (c > -5e-4) x = moved(std::move(x), kStride, mode), step = moved(Vec(x.size(), 0.0), kStride, mode), last.assign(x.size(), 0.0);
    why = "no transition state on the way";
    int close = 0;
    for (int k = 0; k < kFollow; ++k) {
      if (total >= po_.max_evaluations) {
        why = "limit of evaluations";
        break;
      }
      EnergyGradient e;
      try {
        ++total, ++evaluations;
        e = checked(at_positions(mol_, x), task);
      } catch (const std::runtime_error& error) {  // no SCF solution here
        why = error.what();
        break;
      }
      learn(x, e);
      const Vec g = internal(x, e.gradient.a);
      if (!step.empty()) bofill(H, step, moved(g, -1, last));
      if (k > 0) {
        const double off = std::abs(e.energy - before - expected) / std::max({std::abs(expected), std::abs(e.energy - before), 1e-5});
        reach = off > 0.6 ? std::max(0.1, 0.5 * reach) : off < 0.25 ? std::min(2 * kStride, 1.5 * reach) : reach;
      }
      if (k > 0 && k % kRenew == 0 && engine_.curvature) try {
          H = projected(engine_.curvature(at_positions(mol_, x)).hessian, x);
        } catch (const std::runtime_error&) {  // the updated one has to do
        }
      step = uphill(H, g, mode, std::min(kStride, reach), reach, &c);
      before = e.energy, expected = dotv(g, step);
      for (std::size_t i = 0; i < x.size(); ++i)
        for (std::size_t j = 0; j < x.size(); ++j)
          expected += 0.5 * step[i] * H(i, j) * step[j];
      const auto [rms, max] = per_atom(g);
      if (po_.verbosity > 1) std::printf("path:   way %d: E %.6f (%+.1f kcal/mol), gmax %.1e, curvature %.4f\n", name, e.energy, 627.5095 * (e.energy - b.start_energy), max, c);
      b.saddle = b.best = x, b.mode = b.best_mode = mode;
      if (max < kArrived && c < -1e-4) {
        why.clear();
        const bool there = rms <= po_.convergence.grms && max <= po_.convergence.gmax;
        if (there || ++close > 4) {
          b.arrived = there || (engine_.fine && max < kNoise);
          break;
        }
      }
      if (e.energy > ceiling(b) + kOvershoot) {
        why = "above the highest barrier asked for";
        break;
      }
      last = g, x = moved(std::move(x), 1, step);
    }
    b.over = true, b.best_gradient = std::numeric_limits<double>::infinity();
  }
  /// The ways uphill along a coordinate: relaxed scans, every one until the force along it changes its sign (then halfway back
  /// twice), the energy is above the highest barrier asked for or the coordinate ends. What lies behind the top is minimised: a
  /// new minimum is connected by a band that starts as the scan, else find_saddle goes on from the highest point
  void scan_ways() {
    std::vector<std::size_t> ways;
    for (std::size_t i = 0; i < bands_.size(); ++i)
      if (bands_[i].x.empty() && !bands_[i].over && !bands_[i].done) ways.push_back(i);
    if (ways.empty()) return;
    const std::vector<int> Z = charges(mol_);
    struct Learnt {
      Vec x;
      EnergyGradient e;
    };
    std::vector<std::vector<Learnt>> learnt(ways.size());
    std::vector<int> evaluations(ways.size(), 0);
    std::atomic<int> total{res_.evaluations};
    std::vector<std::string> why(ways.size());
    std::vector<std::vector<Vec>> path(ways.size());  // up to the highest point
    std::vector<Vec> beyond(ways.size());
    if (engine_.begin) engine_.begin((int)ways.size());
    busy([&] { crew_.run((int)ways.size(), [&](int i) {
      Band& b = bands_[ways[(std::size_t)i]];
      if (!b.along) {
        follow(b, i, (int)ways[(std::size_t)i], total, evaluations[(std::size_t)i], why[(std::size_t)i], [&](const Vec& x, const EnergyGradient& e) { learnt[(std::size_t)i].push_back({x, e}); });
        return;
      }
      const opt::Ic& ic = *b.along;
      const bool bond = ic.type == opt::IcType::Bond, angle = ic.type == opt::IcType::Angle;
      double stride = b.sign * (bond ? kStride : angle ? kAngleStride : kTurnStride), value = b.value;
      Vec x = b.saddle, last = x;
      path[(std::size_t)i] = {x};
      std::mt19937 rng(po_.seed + (unsigned)i);
      double steepest = 0, top = b.start_energy, before = value;
      int halved = 0;
      for (int k = 0; k < kScan && why[(std::size_t)i].empty(); ++k) {
        const double v = value + stride;
        if (total >= po_.max_evaluations) {
          why[(std::size_t)i] = "limit of evaluations";
          break;
        }
        if ((bond && v < 0.9) || (angle && !(v > 0.1 && v < 3.0)) || (!bond && !angle && std::abs(v - b.value) > 3.5)) {
          why[(std::size_t)i] = "the coordinate ends";
          break;
        }
        OptOptions oo;
        oo.hold = b.atoms, oo.max_steps = 25;
        oo.convergence.grms = 1e-3, oo.convergence.gmax = 2e-3, oo.convergence.drms = oo.convergence.dmax = 1, oo.convergence.energy = 1;
        // off a symmetric structure: its gradient keeps the symmetry, and the way up would too (H2 leaving H2CO)
        Vec from(x);
        // on along the way so far: what follows the coordinate is mostly there already
        if (path[(std::size_t)i].size() > 1) {
          const double gone = angle || bond ? value - before : opt::ic_difference(ic, value, before);
          const Vec d = moved(x, -1, opt::superimpose(x, last));
          if (std::abs(gone) > 1e-6 && per_atom(d).second < 1.0) from = moved(std::move(from), stride / gone, d);
        }
        if (k % 3 == 0)  // every point costs a step or two more with it
          for (double& c : from) c += kNudge * (rng() / 2147483648.0 - 1);
        OptResult o;
        OptStep now;
        oo.on_step = [&](const OptStep& s) {  // over the top for certain: the rest of the way down is not relaxed at this value
          now = s;
          if (s.step > 0 && top > b.start_energy + 3e-4 && s.energy < top - kOver) throw Reached{0};
        };
        bool energy = false;  // failed, not the coordinate
        const auto f = [&](const Molecule& m) {
          ++total, energy = true;
          EnergyGradient e = checked(m, i);
          energy = false;
          return e;
        };
        try {
          o = optimize(at_positions(mol_, opt::with_value(ic, v, Z, from)), f, oo);
        } catch (const Reached&) {
          o.molecule = now.molecule, o.energy = now.energy, o.gradient = now.gradient, o.evaluations = now.step + 1;
        } catch (const std::invalid_argument& e) {  // the coordinate is not defined here (a dihedral of three atoms in line)
          if (energy) throw;
          why[(std::size_t)i] = e.what();
          break;
        } catch (const std::runtime_error& e) {  // no SCF solution here
          why[(std::size_t)i] = e.what();
          break;
        }
        evaluations[(std::size_t)i] += o.evaluations;
        const Vec y = positions(o.molecule);
        learnt[(std::size_t)i].push_back({y, {o.energy, o.gradient, 0}});
        Vec d(y.size(), 0.0);
        opt::ic_derivative(ic, y, d.data());
        const double force = b.sign * dotv(o.gradient.a, d) / normv(d);
        if (po_.verbosity > 1)
          std::printf("path:   scan %d: value %.3f, E %.6f (%+.1f kcal/mol), force %.4f, %d evaluations\n", (int)ways[(std::size_t)i], v, o.energy, 627.5095 * (o.energy - b.start_energy), force, o.evaluations);
        // over the top: also of a low barrier, whose force hardly shows (0.7 kcal/mol for hydrogen peroxide)
        if ((steepest > 5e-4 && force < 0) || (top > b.start_energy + 3e-4 && o.energy < top - 1e-4)) {
          beyond[(std::size_t)i] = y;
          if (halved == 2) break;
          ++halved, stride *= 0.5;
          continue;
        }
        if (halved == 0 && o.energy > ceiling(b) + kOvershoot) why[(std::size_t)i] = "above the highest barrier asked for";
        steepest = std::max(steepest, force), top = o.energy, before = value, value = v;
        last = std::move(x), x = y;
        path[(std::size_t)i].push_back(x);
        if (halved == 2) break;
      }
      if (why[(std::size_t)i].empty() && halved == 0) why[(std::size_t)i] = "no top within the scan";
      // the way at its highest point
      Vec t = moved(x, -1, opt::superimpose(x, last));
      if (per_atom(t).second < 1e-3) t.assign(x.size(), 0.0), opt::ic_derivative(ic, x, t.data()), t = moved(Vec(x.size(), 0.0), b.sign, t);
      const double n = normv(t);
      for (double& c : t) c /= n;
      b.saddle = b.best = x, b.mode = b.best_mode = t, b.over = true;
      b.best_gradient = std::numeric_limits<double>::infinity();
    }); });
    if (engine_.commit) engine_.commit();
    for (std::size_t i = 0; i < ways.size(); ++i) {
      res_.evaluations += evaluations[i];
      const auto& all = learnt[i];
      const bool lost = !why[i].empty();
      for (std::size_t k = 0; k < all.size(); ++k) {
        if (po_.on_point) po_.on_point(at_positions(mol_, all[k].x), all[k].e);
        bool known = all[k].e.energy > ceiling(bands_[ways[i]]) + kOvershoot;
        for (std::size_t a = 0; a < model_.size() && !known; ++a) known = model_.difference(all[k].x, model_.point(a)) < 0.02;
        if (!known) model_.add(all[k].x, all[k].e.energy, all[k].e.gradient.a);
      }
      if (lost) bands_[ways[i]].done = true, say("path: way uphill %d given up: %s\n", (int)ways[i], why[i].c_str());
    }
    say("path: %d ways uphill, %d evaluations\n", (int)ways.size(), res_.evaluations);
    if (res_.minima.empty()) return;  // from a guess
    std::vector<std::size_t> over;
    std::vector<Vec> start;
    for (std::size_t i = 0; i < ways.size(); ++i)
      if (why[i].empty() && !beyond[i].empty()) over.push_back(i), start.push_back(beyond[i]);
    const auto down = minimise(start);
    bool on = false;
    for (std::size_t m = 0; m < over.size(); ++m) {
      const int k = minimum(down[m]), o = bands_[ways[over[m]]].origin;
      // a scan that closes a bond goes on: over a rise that leads nowhere from behind it, from another conformer from there
      const auto further = [&](const Vec& from) {
        const Band w = bands_[ways[over[m]]];
        if (w.closing == 0) return false;
        Band b;
        b.origin = k, b.atoms = w.atoms, b.saddle = from, b.sign = w.sign, b.closing = w.closing - 1;
        if (!(b.along = defined(b.atoms, b.saddle))) return false;
        b.value = opt::ic_value(*b.along, b.saddle), b.start_energy = res_.minima[(std::size_t)k].energy;
        if (b.sign * opt::ic_difference(*b.along, b.value, w.value) < 0.1) return false;
        bands_[ways[over[m]]].done = true;
        bands_.push_back(std::move(b));
        return on = true;
      };
      if (k == o) {
        further(beyond[over[m]]);
        continue;
      }
      if (res_.minima[(std::size_t)k].energy > res_.minima[0].energy + po_.max_barrier) {
        bands_[ways[over[m]]].done = true;
        continue;
      }
      if (const std::pair<int, int> p{o, k}; std::find(products_.begin(), products_.end(), p) == products_.end() && !alike(o, k))
        products_.push_back(p), ++tried_[{std::min(o, k), std::max(o, k)}];
      std::vector<Vec>& x = path[over[m]];
      if (per_atom(moved(opt::superimpose(at(o), x[0]), -1, at(o))).second > 0.05) {  // it did not start in the minimum
        const std::vector<Vec> first = geo_.path(at(o), opt::superimpose(at(o), x[0]), 3);
        x.insert(x.begin(), first.begin(), first.end() - 1);
      }
      // on to the product as a starting path goes: on a straight line atoms can run into each other
      const std::vector<Vec> rest = geo_.path(beyond[over[m]], opt::superimpose(beyond[over[m]], at(k)), 3);
      x.insert(x.end(), rest.begin(), rest.end());
      for (std::size_t j = 1; j < x.size(); ++j) x[j] = opt::superimpose(x[j - 1], x[j]);
      spread(x, (std::size_t)po_.images + 2);
      say("path: way uphill %d leads to minimum %d, E %.6f\n", (int)ways[over[m]], k, res_.minima[(std::size_t)k].energy);
      bands_[ways[over[m]]].done = true;
      add_band(o, k, std::move(x));
      if (bonds(at(o)) == bonds(at(k))) further(at(k));
    }
    if (on) scan_ways();
  }

  void ends(const Vec& a, const Vec& b) {
    if (!po_.optimize_ends) {
      const auto r = compute({a, b});
      res_.minima = {{at_positions(mol_, a), r[0].energy}, {at_positions(mol_, b), r[1].energy}};
      return;
    }
    for (const OptResult& o : minimise({a, b})) {
      if (!o.converged) throw std::runtime_error("find_path: the minimisation of one of the two structures did not converge");
      res_.minima.push_back({o.molecule, o.energy});
    }
    say("path: ends minimised, E %.6f and %.6f, %d evaluations\n", res_.minima[0].energy, res_.minima[1].energy, res_.evaluations);
  }

  void add_band(int from, int to, std::vector<Vec> x) {
    Band b;
    b.from = from, b.to = to, b.x = std::move(x);
    bands_.push_back(std::move(b));
  }
  void first_bands() {
    const Vec a = at(0), b = at(1);
    tried_[{0, 1}] = kTries;  // explore says how many
    std::vector<Vec> direct;
    if (!po_.start.empty() && po_.start.size() < 3) throw std::invalid_argument("find_path: PathOptions::start needs at least 3 structures");
    if (!po_.start.empty()) {
      for (const Molecule& m : po_.start) {
        if (charges(m) != charges(mol_)) throw std::invalid_argument("find_path: PathOptions::start needs the atoms of the two structures in the same order");
        direct.push_back(opt::superimpose(direct.empty() ? a : direct.back(), positions(m)));
      }
      direct.front() = a, direct.back() = opt::superimpose(direct[direct.size() - 2], b);
      spread(direct, (std::size_t)po_.images + 2);
    } else {
      direct = geo_.path(a, b, po_.images);
    }
    std::mt19937 rng(po_.seed);
    add_band(0, 1, direct);
    for (int k = 1; k < po_.explore; ++k) add_band(0, 1, detoured(a, direct[direct.size() / 2], b, rng));
  }
  /// A path from a to b over a randomly displaced `centre`
  std::vector<Vec> detoured(const Vec& a, const Vec& centre, const Vec& b, std::mt19937& rng) const {
    const auto normal = [&] {  // Box-Muller: the same numbers with every library
      const double u = (rng() + 1.0) / 4294967297.0, v = rng() / 4294967296.0;
      return std::sqrt(-2 * std::log(u)) * std::cos(6.283185307179586 * v);
    };
    Vec m = centre;
    for (double& v : m) v += po_.detour / std::sqrt(3.0) * normal();
    // back to distances atoms can have: halfway to the undisturbed structure, nothing closer than there or a bond
    const Vec q0 = geo_.q(centre), q1 = geo_.q(m);
    Vec t(q0);
    for (std::size_t i = 0; i < t.size(); ++i) t[i] = std::min(0.5 * (q0[i] + q1[i]), std::max(q0[i], 1.1));
    geo_.towards(m, t);
    const int half = (po_.images - 1) / 2;
    std::vector<Vec> p = geo_.path(a, m, half);
    const std::vector<Vec> r = geo_.path(p.back(), b, po_.images - 1 - half);
    p.insert(p.end(), r.begin() + 1, r.end());
    return p;
  }

  // ---- on the model

  /// Images move against the part of the gradient across the path and are spread evenly along it again every few steps (a
  /// string: with springs a whole band slid to one side of the barrier). Its highest point is found between them later (summit)
  void relax(Band& b) const {
    const int slot = model_.slot();
    spread(b.x);
    const std::size_t P = b.x.size(), n3 = b.x[0].size();
    const std::ptrdiff_t last = (std::ptrdiff_t)P - 1;
    b.E.assign(P, 0.0), b.sd.assign(P, 0.0);
    b.E[0] = model_.energy(b.x[0]), b.E[P - 1] = model_.energy(b.x[P - 1]);
    std::vector<Vec> g(P), v(P, Vec(n3, 0.0)), F(P, Vec(n3, 0.0));
    std::vector<char> held(P, 0);
    std::vector<Vec> good(b.x);  // the last place of every image where the model was sure enough
    b.wish.assign(P, Vec()), b.wish_sd.assign(P, 0.0);
    const auto check = [&] {
#pragma omp parallel for schedule(dynamic, 1)
      for (std::ptrdiff_t kk = 1; kk < last; ++kk) {
        model_.use(slot);
        const std::size_t k = (std::size_t)kk;
        if (held[k]) continue;
        double sd = 0;
        model_.energy(b.x[k], nullptr, &sd);
        if (sd < kTrust) {
          good[k] = b.x[k];
          continue;
        }
        // stopped at the last sure place, the wish just beyond the edge of the known region: data there let it go on
        const Vec step = moved(b.x[k], -1, good[k]);
        double lo = 0, hi = 1;
        for (int c = 0; c < 6 && sd > 2 * kTrust; ++c) {
          const double mid = 0.5 * (lo + hi);
          model_.energy(moved(good[k], mid, step), nullptr, &sd);
          (sd < kTrust ? lo : hi) = mid;
          if (sd < kTrust) sd = 1;
        }
        b.wish[k] = moved(good[k], hi, step);
        model_.energy(b.wish[k], nullptr, &b.wish_sd[k]);
        b.x[k] = good[k], held[k] = 1;
      }
    };
    check();
    double dt = 0.3, mix = 0.1;
    int up = 0;
    b.settled = false;
    for (int it = 0; it < 600; ++it) {
#pragma omp parallel for schedule(dynamic, 1)
      for (std::ptrdiff_t k = 1; k < last; ++k) model_.use(slot), b.E[(std::size_t)k] = model_.energy(b.x[(std::size_t)k], &g[(std::size_t)k]);
      double worst = 0, power = 0, vv = 0, ff = 0;
      for (std::size_t k = 1; k + 1 < P; ++k) {
        const Vec tau = tangent(b, k);
        const double gt = dotv(g[k], tau);
        for (std::size_t i = 0; i < n3; ++i) F[k][i] = -g[k][i] + gt * tau[i];
        if (!held[k]) worst = std::max(worst, per_atom(F[k]).second);
        if (held[k]) std::fill(F[k].begin(), F[k].end(), 0.0), std::fill(v[k].begin(), v[k].end(), 0.0);
        power += dotv(F[k], v[k]), vv += dotv(v[k], v[k]), ff += dotv(F[k], F[k]);
      }
      if (worst < 5e-4 && it > 60) {
        b.settled = true;
        break;
      }
      if (power > 0) {  // FIRE
        const double c = mix * std::sqrt(vv / std::max(ff, 1e-300));
        for (std::size_t k = 1; k + 1 < P; ++k)
          for (std::size_t i = 0; i < n3; ++i) v[k][i] = (1 - mix) * v[k][i] + c * F[k][i];
        if (++up > 5) dt = std::min(1.1 * dt, 1.2), mix *= 0.99;
      } else {
        for (Vec& w : v) std::fill(w.begin(), w.end(), 0.0);
        dt *= 0.5, mix = 0.1, up = 0;
      }
#pragma omp parallel for schedule(dynamic, 1)
      for (std::ptrdiff_t kk = 1; kk < last; ++kk) {
        model_.use(slot);
        const std::size_t k = (std::size_t)kk;
        if (held[k]) continue;
        for (std::size_t i = 0; i < n3; ++i) v[k][i] += dt * F[k][i];
        const double m = dt * per_atom(v[k]).second;
        b.x[k] = moved(std::move(b.x[k]), dt * std::min(1.0, 0.1 / std::max(m, 1e-12)), v[k]);
      }
      if (it % 5 == 4) {
        spread(b.x);
        for (std::size_t k = 1; k + 1 < P; ++k)
          if (held[k]) b.x[k] = good[k];
      }
      if (it % 10 == 9) check();
    }
    check();
    b.settled = b.settled && std::none_of(held.begin(), held.end(), [](char c) { return c != 0; });
#pragma omp parallel for schedule(dynamic, 1)
    for (std::ptrdiff_t k = 1; k < last; ++k) model_.use(slot), b.E[(std::size_t)k] = model_.energy(b.x[(std::size_t)k], nullptr, &b.sd[(std::size_t)k]);
  }
  /// The largest error of the images and of the places they were stopped on the way to
  static double most(const Band& b) {
    if (b.x.empty()) return 0;
    return std::max(*std::max_element(b.sd.begin(), b.sd.end()), *std::max_element(b.wish_sd.begin(), b.wish_sd.end()));
  }
  /// Moves the images to equal distances along the lines between them
  static void spread(std::vector<Vec>& x, std::size_t n = 0) {  // n: to so many, ends included
    Vec at(x.size(), 0.0);
    for (std::size_t k = 1; k < x.size(); ++k) at[k] = at[k - 1] + normv(moved(x[k], -1, x[k - 1]));
    const std::vector<Vec> old(x);
    if (n > 0) x.resize(n, old.back()), x.back() = old.back();
    for (std::size_t k = 1, seg = 1; k + 1 < x.size(); ++k) {
      const double s = at.back() * (double)k / (double)(x.size() - 1);
      while (seg + 1 < old.size() && at[seg] < s) ++seg;
      const double t = (s - at[seg - 1]) / std::max(at[seg] - at[seg - 1], 1e-300);
      x[k] = moved(old[seg - 1], t, moved(old[seg], -1, old[seg - 1]));
    }
  }
  /// The highest point of the model on the band, between the images too, and the direction of the path there
  double summit(const Band& b, Vec& x, Vec& along) const {
    double top = -std::numeric_limits<double>::infinity();
    for (std::size_t k = 1; k < b.x.size(); ++k) {
      const Vec step = moved(b.x[k], -1, b.x[k - 1]);
      for (int m = 0; m < 4; ++m) {
        if (k == 1 && m == 0) continue;  // the end itself
        Vec y = moved(b.x[k - 1], 0.25 * m, step);
        const double e = model_.energy(y);
        if (e > top) top = e, x = std::move(y), along = moved(step, 1 / std::max(normv(step), 1e-300) - 1, step);
      }
    }
    return top;
  }
  /// The improved tangent, G. Henkelman, H. Jonsson, J. Chem. Phys. 113, 9978 (2000)
  static Vec tangent(const Band& b, std::size_t k) {
    const Vec p = moved(b.x[k + 1], -1, b.x[k]), m = moved(b.x[k], -1, b.x[k - 1]);
    const double up = b.E[k + 1] - b.E[k], dn = b.E[k] - b.E[k - 1];
    Vec t(p.size());
    if (up > 0 && dn > 0) t = p;
    else if (up < 0 && dn < 0) t = m;
    else {
      const double hi = std::max(std::abs(up), std::abs(dn)), lo = std::min(std::abs(up), std::abs(dn));
      const double cp = up + dn > 0 ? hi : lo, cm = up + dn > 0 ? lo : hi;
      for (std::size_t i = 0; i < t.size(); ++i) t[i] = cp * p[i] + cm * m[i];
    }
    const double n = normv(t);
    if (n < 1e-14) t = moved(p, 1, m);
    const double c = 1 / std::max(normv(t), 1e-300);
    for (double& e : t) e *= c;
    return t;
  }

  /// Hessian of the model at x, overall translations and rotations moved to a high curvature
  Matrix hessian(const Vec& x) const {
    const int slot = model_.slot();
    const std::size_t n3 = x.size();
    Matrix H(n3, n3);
#pragma omp parallel for schedule(dynamic, 1)
    for (std::ptrdiff_t cc = 0; cc < (std::ptrdiff_t)n3; ++cc) {
        model_.use(slot);
      const std::size_t c = (std::size_t)cc;
      Vec p(x), m(x), gp, gm;
      p[c] += 2e-3, m[c] -= 2e-3;
      model_.energy(p, &gp), model_.energy(m, &gm);
      for (std::size_t i = 0; i < n3; ++i) H(i, c) = (gp[i] - gm[i]) / 4e-3;
    }
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < i; ++j) H(i, j) = H(j, i) = 0.5 * (H(i, j) + H(j, i));
    const std::vector<Vec> rigid = opt::rigid_motions(x);
    Matrix P(n3, n3);
    for (std::size_t i = 0; i < n3; ++i) {
      P(i, i) = 1;
      for (std::size_t j = 0; j < n3; ++j)
        for (const Vec& r : rigid) P(i, j) -= r[i] * r[j];
    }
    H = la::gemm(P, false, la::gemm(H, false, P, false), false);
    for (std::size_t i = 0; i < n3; ++i)
      for (std::size_t j = 0; j < n3; ++j)
        for (const Vec& r : rigid) H(i, j) += 1e3 * r[i] * r[j];
    return H;
  }

  /// Follows the mode closest to `mode` uphill and all others downhill (partitioned RFO). False: it left the known region or
  /// did not end where exactly one curvature is negative.
  bool find_saddle(Vec& x, Vec& mode, double far = kFar) const {
    const std::size_t n3 = x.size();
    const Vec x0 = x;
    int aside = 0;
    for (int it = 0; it < 60; ++it) {
      Vec g, w;
      model_.energy(x, &g);
      const Matrix V = la::eigh(hessian(x), w);
      const Vec o = columns(V, mode), gt = columns(V, g);
      std::size_t up = 0;  // of the negative curvatures: with all to choose from it climbed the wall of a bond
      for (std::size_t k = 1; k < n3 && w[k] < 0; ++k)
        if (std::abs(o[k]) > std::abs(o[up])) up = k;
      for (std::size_t i = 0; i < n3; ++i) mode[i] = V(i, up);
      if (po_.verbosity > 1)
        std::printf("path:   climb %d: E %.6f, gmax %.1e, curvatures %.4f %.4f %.4f, uphill %d\n", it, model_.energy(x), per_atom(g).second, w[0], w[1], w[2], (int)up);
      if (per_atom(g).second < std::min(2e-5, 0.2 * std::min(po_.convergence.grms, po_.convergence.gmax))) {
        if (w[0] < -1e-4 && w[1] < -1e-4 && aside < 3) {  // a ridge between two saddles: off it
          for (std::size_t i = 0; i < n3; ++i) x[i] += 0.15 * V(i, up == 0 ? 1 : 0);
          ++aside;
          continue;
        }
        return w[0] < -1e-4 && w[1] > -1e-4;
      }
      // two level shifts: the highest root along `up`, the lowest one for the rest (w > 500: rigid motions)
      const double lup = 0.5 * (w[up] + std::sqrt(w[up] * w[up] + 4 * gt[up] * gt[up])), top = std::min(0.0, w[up == 0 ? 1 : 0]);
      const auto excess = [&](double l) {  // rises with l: sum gt^2 / (l - w) = l at the root
        double s = l;
        for (std::size_t k = 0; k < n3; ++k)
          if (k != up && w[k] < 500) s -= gt[k] * gt[k] / (l - w[k]);
        return s;
      };
      double lo = top - normv(gt) - 1e-6, hi = top - 1e-10;
      for (int r = 0; r < 80; ++r) {
        const double mid = 0.5 * (lo + hi);
        (excess(mid) < 0 ? lo : hi) = mid;
      }
      Vec s(n3, 0.0);
      for (std::size_t k = 0; k < n3; ++k) {
        const double den = w[k] - (k == up ? lup : lo);
        if (w[k] > 500 || std::abs(den) < 1e-12) continue;
        for (std::size_t i = 0; i < n3; ++i) s[i] -= gt[k] / den * V(i, k);
      }
      x = moved(std::move(x), std::min(1.0, 0.2 / std::max(normv(s), 1e-300)), s);
      double sd = 0;
      model_.energy(x, nullptr, &sd);
      if (sd > kTrust || per_atom(moved(x, -1, x0)).second > far) return false;
    }
    return false;
  }
  static Vec columns(const Matrix& V, const Vec& a) {  // V^T a
    Vec r(V.cols, 0.0);
    for (std::size_t i = 0; i < V.rows; ++i)
      for (std::size_t k = 0; k < V.cols; ++k) r[k] += V(i, k) * a[i];
    return r;
  }

  // ---- one round

  /// What one band or way uphill asks for in a round
  struct Turn {
    std::optional<Want> want;
    Unsure unsure;
    bool leave = false, flat = false;
    std::string said;
  };
  /// One round of band i on the model of the calling worker; changes nothing but the band
  void advance(std::size_t i, Turn& t) {
    Band& b = bands_[i];
    char c[160];
    if (b.rounds >= (b.x.empty() ? kWayRounds : kRounds)) {
      std::snprintf(c, sizeof c, "path: %s %d given up after %d rounds\n", b.x.empty() ? "way uphill" : "band", (int)i, b.rounds);
      t.said = c, t.leave = true, b.done = true;
      return;
    }
    model_.fit(b.x.empty() ? std::vector<Vec>{b.saddle} : b.x);
    ++b.rounds;
    if (b.x.empty() && b.arrived == 1) {
      b.arrived = 2, b.has_saddle = true;
      if (known_saddle(b.saddle)) b.done = true;
      else t.want = Want{b.saddle, (int)i, (int)i};
      return;
    }
    if (b.x.empty()) {
      const Vec before = b.saddle;
      b.has_saddle = find_saddle(b.saddle, b.mode, b.reach);
      const bool lost = !b.has_saddle && normv(moved(b.saddle, -1, before)) < 1e-6;
      if (lost) std::snprintf(c, sizeof c, "path: way uphill %d given up: it does not move any more, E %.6f\n", (int)i, model_.energy(b.saddle)), t.said = c;
      if (lost || (b.has_saddle && known_saddle(b.saddle))) b.done = true;
      else t.want = Want{b.saddle, b.has_saddle ? (int)i : -1, (int)i};
      return;
    }
    relax(b);
    Vec x, along;
    const double top = summit(b, x, along);
    // nothing to climb over between the two; after ten rounds a rise the model can hardly tell from its error (two molecules that
    // turn beside each other: the search for its top went round in circles)
    if ((b.rounds > 2 && b.settled && most(b) < 0.5 * po_.path_error && top < std::max(b.E.front(), b.E.back()) + 1e-5) || (b.rounds > 10 && level(b, x, top))) {
      t.flat = b.done = true;
      return;
    }
    // from the last one if there was one: the band may lose a saddle that is all but found
    b.has_saddle = b.has_saddle && find_saddle(b.saddle, b.mode);
    if (!b.has_saddle) {
      b.saddle = std::move(x), b.mode = std::move(along);
      b.has_saddle = find_saddle(b.saddle, b.mode);
    }
    if (b.has_saddle && known_saddle(b.saddle)) {
      b.done = true;
      return;
    }
    if (b.has_saddle) {
      model_.energy(b.saddle, nullptr, &b.saddle_sd);
      if (b.saddle_sd < kUnsure) t.want = Want{b.saddle, (int)i};
      else t.unsure.push_back({b.saddle_sd, &b.saddle});
    } else if (most(b) < kUnsure) {  // the search went where the model knows too little, or in circles: that point tells it the most
      t.want = Want{b.saddle, -1};
    }
    ask(b, t.unsure);
  }
  void round() {
    ++res_.rounds;
    // at most one per worker at a time, those between two minima first: the others would use up their rounds waiting
    std::vector<char> turn(bands_.size(), 0);
    int active = 0;
    for (const bool point : {false, true})
      for (std::size_t i = 0; i < bands_.size() && active < po_.workers; ++i)
        if (!bands_[i].done && bands_[i].x.empty() == point) turn[i] = 1, ++active;
    // each on a model of its own, from the points closest to it
    std::vector<std::size_t> on;
    for (std::size_t i = 0; i < bands_.size(); ++i)
      if (turn[i]) on.push_back(i);
    std::vector<Turn> did(on.size());
    model_.slots((int)on.size());
    crew_.run((int)on.size(), [&](int j) {
      model_.use(j);
      advance(on[(std::size_t)j], did[(std::size_t)j]);
      model_.use(0);
    });
    std::vector<Want> want;
    Unsure unsure;
    for (std::size_t j = 0; j < on.size(); ++j) {
      Turn& t = did[j];
      if (!t.said.empty()) say("%s", t.said.c_str());
      if (t.leave) leave(bands_[on[j]]);
      if (t.flat) edges_.push_back({bands_[on[j]].from, bands_[on[j]].to, -1});
      if (t.want && (int)want.size() < po_.workers && std::none_of(want.begin(), want.end(), [&](const Want& w) { return same(w.x, t.want->x, kSameSaddle); }))
        want.push_back(std::move(*t.want));
      unsure.insert(unsure.end(), t.unsure.begin(), t.unsure.end());
    }
    if (std::all_of(bands_.begin(), bands_.end(), [](const Band& b) { return b.done; })) return;
    std::vector<Vec> x;
    for (const Want& w : want) x.push_back(w.x);
    fill(x, unsure, 0.5 * po_.path_error);
    for (const Want& w : want)
      for (const double c : {kBeside, -kBeside})
        if (w.band >= 0 && (int)x.size() < po_.workers) x.push_back(moved(w.x, c, bands_[(std::size_t)w.band].mode));
    if (x.empty()) {  // nothing left to learn and no transition state
      for (std::size_t i = 0; i < bands_.size(); ++i) bands_[i].done = bands_[i].done || turn[i];
      return;
    }
    std::vector<std::string> failed;
    const auto r = compute(x, &failed);
    for (std::size_t k = 0; k < x.size(); ++k) {
      if (failed[k].empty()) continue;
      for (std::size_t i = 0; i < bands_.size(); ++i) {  // whose point was it?
        Band& b = bands_[i];
        const auto is = [&](const Vec& y) { return y == x[k]; };
        const bool its = k < want.size() ? (want[k].way >= 0 ? want[k].way : want[k].band) == (int)i || (b.x.size() > 0 && b.saddle == x[k])
                                         : std::any_of(b.x.begin(), b.x.end(), is) || std::any_of(b.wish.begin(), b.wish.end(), is);
        if (its && turn[i]) b.done = true, say("path: %s %d given up: %s\n", b.x.empty() ? "way uphill" : "band", (int)i, failed[k].c_str());
      }
    }
    std::string line;
    std::vector<std::size_t> hit;
    for (std::size_t k = 0; k < want.size(); ++k) {
      if (!failed[k].empty()) continue;
      if (want[k].way >= 0) {  // the computed energy decides, not the model's, and not at once: the next climb lets the rest settle
        Band& b = bands_[(std::size_t)want[k].way];
        b.high = r[k].energy > ceiling(b) + kOvershoot ? b.high + 1 : 0;
        // a trust radius for the last part: back to the best point with a shorter reach when the computed gradient has grown
        if (b.over && !b.best.empty()) {
          const double now = per_atom(internal(want[k].x, r[k].gradient.a)).second;
          if (now < b.best_gradient) {
            b.best = want[k].x, b.best_mode = b.mode, b.best_gradient = now, b.reach = std::min(1.5 * b.reach, kFar);
          } else {
            b.saddle = b.best, b.mode = b.best_mode, b.reach *= 0.4;
            if (b.reach < 0.01) b.high = 99;
          }
        }
        if (b.high > 3) {
          say("path: way uphill %d given up: %s, E %.6f\n", want[k].way, b.high < 99 ? "above the highest barrier asked for" : "no transition state near its top", r[k].energy);
          b.done = true;
        }
        if (po_.verbosity > 1) std::printf("path:   way %d: E %.6f (%+.1f kcal/mol)%s\n", want[k].way, r[k].energy, 627.5095 * (r[k].energy - b.start_energy), b.over ? ", over" : "");
      }
      if (want[k].band < 0) continue;
      const auto [rms, max] = per_atom(internal(want[k].x, r[k].gradient.a));
      char c[96];
      std::snprintf(c, sizeof c, "; saddle of band %d: E %.6f, gmax %.1e", want[k].band, r[k].energy, max);
      line += c;
      const bool was = bands_[(std::size_t)want[k].band].arrived == 2;
      if ((rms <= po_.convergence.grms && max <= po_.convergence.gmax) || (was && engine_.fine && max < kNoise)) {
        hit.push_back(k);
        continue;
      }
      bands_[(std::size_t)want[k].band].arrived = 0;
      // the same point twice: the model cannot do better, for thresholds below the noise of the gradients
      Band& b = bands_[(std::size_t)want[k].band];
      if (!b.last.empty() && per_atom(moved(want[k].x, -1, b.last)).second < 1e-4) {
        if (engine_.fine && max < kNoise) {  // the settings asked for refine it; dropped, triazole went on to another route 11 kcal/mol higher
          hit.push_back(k);
          continue;
        }
        say("path: band %d: the transition state does not reach the thresholds on the model, gmax %.1e\n", want[k].band, max);
        leave(b);
      } else if (!b.x.empty()) {
        if (max < b.best_gradient) b.best = want[k].x, b.best_mode = b.mode, b.best_gradient = max, b.worse = 0;
        else if (++b.worse >= 3 && b.best_gradient < kNear) leave(b);  // it was closer before: a flat top the model cannot tell apart
      }
      b.last = want[k].x;
    }
    double error = 0;
    int left = 0;
    for (const Band& b : bands_)
      if (!b.done) error = b.sd.empty() ? error : std::max(error, most(b)), ++left;  // no sd: its turn has not come
    char sure[48] = "";
    if (error > 0) std::snprintf(sure, sizeof sure, ", model error %.1e", error);
    say("path: round %d, %d evaluations, %d open%s%s\n", res_.rounds, res_.evaluations, left, sure, line.c_str());
    if (!hit.empty()) confirm(want, r, hit);
  }

  static void ask(const Band& b, Unsure& unsure) {
    for (std::size_t k = 1; k + 1 < b.x.size(); ++k)
      if (b.wish[k].empty()) unsure.push_back({b.sd[k], &b.x[k]});
      else unsure.push_back({b.wish_sd[k], &b.wish[k]});
  }
  /// Adds the points of the largest error to x until every worker has one; none that a point of x already explains
  void fill(std::vector<Vec>& x, Unsure unsure, double least) const {
    const auto discount = [&](const Vec& y) {
      for (auto& [sd, p] : unsure) {
        const double c = model_.correlation(*p, y);
        sd *= std::sqrt(std::max(1 - c * c, 0.0));
      }
    };
    for (const Vec& y : x) discount(y);
    while ((int)x.size() < po_.workers && !unsure.empty()) {
      const auto b = std::max_element(unsure.begin(), unsure.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
      if (b->first < least) break;
      x.push_back(*b->second);
      discount(*b->second);
    }
  }

  /// g without the overall translation and rotation a DFT grid leaves in it, which no step can remove
  static Vec internal(const Vec& x, Vec g) {
    for (const Vec& v : opt::rigid_motions(x)) {
      const double c = dotv(v, g);  // not as an argument beside std::move(g): their order is the compiler's
      g = moved(std::move(g), -c, v);
    }
    return g;
  }
  bool known_saddle(const Vec& x) const {
    return std::any_of(res_.saddles.begin(), res_.saddles.end(),
                       [&](const PathSaddle& s) { return same(x, positions(s.molecule), kSameSaddle); });
  }

  /// The highest point x of a band, `top`, is hardly above its ends, and the model is sure of that. The search level's grid has noise of 1e-4 hartree
  bool level(const Band& b, const Vec& x, double top) const {
    double sd = 0;
    model_.energy(x, nullptr, &sd);
    // sure of all of it: the highest point can be an end, with a barrier unseen in between (Diels-Alder)
    return sd < po_.path_error && most(b) < 5 * po_.path_error && top < std::max(b.E.front(), b.E.back()) + po_.path_error;
  }
  /// A band that found no transition state. Two minima with hardly a rise between them, less than path_error, are neighbours all the same
  void leave(Band& b) {
    b.done = true;
    if (b.x.empty() || b.from < 0 || b.to < 0 || b.from == b.to || b.E.size() != b.x.size()) return;
    Vec x, along;
    if (const double top = summit(b, x, along); !level(b, x, top)) {
      if (!b.has_saddle || b.tries >= 3) b.saddle = x, b.mode = along;
      if (b.best_gradient < kNear && b.tries < 3) {  // all but there: on from the best point, not by other ways
        b.saddle = b.best, b.mode = b.best_mode;
        aside_.insert((std::size_t)(&b - bands_.data()));
      }
      if (!b.followed && !full()) stalled_.push_back((std::size_t)(&b - bands_.data()));
      return;
    }
    edges_.push_back({b.from, b.to, -1});
    say("path: no barrier above the error of the model between minima %d and %d\n", b.from, b.to);
  }
  /// The computed gradients vanish at the points `hit`: the curvature along the reaction, then both sides downhill
  void confirm(const std::vector<Want>& want, const std::vector<EnergyGradient>& r, const std::vector<std::size_t>& hit) {
    std::vector<Vec> focus;
    for (std::size_t k : hit) focus.push_back(want[k].x);
    model_.fit(focus);
    std::vector<Vec> x, mode, other;
    for (std::size_t k : hit) {
      Vec w;
      const Matrix V = la::eigh(hessian(want[k].x), w);
      Vec m(V.rows), n(V.rows);
      for (std::size_t i = 0; i < V.rows; ++i) m[i] = V(i, 0), n[i] = V(i, 1);
      if (Band& b = bands_[(std::size_t)want[k].band]; b.arrived == 2) {  // the reaction by its computed Hessian; of the model's two softest what is left beside it
        const double om = dotv(m, b.mode), on = dotv(n, b.mode);
        if (std::abs(om) < std::abs(on)) std::swap(m, n);
        n = moved(n, -dotv(n, b.mode), b.mode), m = b.mode, n = moved(Vec(n.size(), 0.0), 1 / normv(n), n), b.arrived = 0;
      }
      for (const Vec& v : {m, n}) x.push_back(moved(want[k].x, kModeStep, v)), x.push_back(moved(want[k].x, -kModeStep, v));
      mode.push_back(std::move(m)), other.push_back(std::move(n));
    }
    const auto side = compute(x);
    std::vector<Vec> start;
    std::vector<Matrix> curvature;
    std::vector<std::size_t> of;
    std::vector<int> on;  // the band of each
    for (std::size_t h = 0; h < hit.size(); ++h) {
      const Want& w = want[hit[h]];
      Band& b = bands_[(std::size_t)w.band];
      const double c = (dotv(side[4 * h].gradient.a, mode[h]) - dotv(side[4 * h + 1].gradient.a, mode[h])) / (2 * kModeStep);
      const double c2 = (dotv(side[4 * h + 2].gradient.a, other[h]) - dotv(side[4 * h + 3].gradient.a, other[h])) / (2 * kModeStep);
      if (!(c < -1e-4)) {  // a minimum or a shoulder, which the model has learned now
        say("path: band %d: curvature %.1e at the stationary point, no transition state\n", w.band, c);
        b.best_gradient = std::numeric_limits<double>::infinity();
        if (++b.tries >= 3) leave(b);
        continue;
      }
      b.done = true;
      if (known_saddle(w.x)) continue;
      if (c2 < -2e-3 && !b.followed) {  // a top between two transition states: beside it, one of them
        say("path: band %d: a second negative curvature, %.4f\n", w.band, c2);
        b.saddle = moved(w.x, 0.2, other[h]), b.mode = mode[h], b.has_saddle = true;
        stalled_.push_back((std::size_t)w.band), aside_.insert((std::size_t)w.band);
        continue;
      }
      if (b.x.empty() && r[hit[h]].energy > ceiling(b)) {
        say("path: transition state at E %.6f is above the highest barrier asked for\n", r[hit[h]].energy);
        continue;
      }
      PathSaddle s;
      s.molecule = at_positions(mol_, w.x), s.energy = r[hit[h]].energy, s.gradient = r[hit[h]].gradient;
      s.mode = mode[h], s.curvature = c;
      of.push_back(res_.saddles.size());
      on.push_back(w.band);
      res_.saddles.push_back(std::move(s));
      const double d = std::clamp(2 * po_.convergence.gmax / -c, kDownhill, 0.6);  // far enough for a force above the criteria
      start.push_back(moved(w.x, d, mode[h])), start.push_back(moved(w.x, -d, mode[h]));
      curvature.insert(curvature.end(), 2, positive(w.x));
    }
    auto down = minimise(start, curvature, 60);
    struct Next {
      int from, to;
      std::vector<Vec> x;
    };
    std::vector<Next> beyond;
    for (std::size_t h = 0; h < of.size(); ++h) {
      int from = minimum(down[2 * h + 1]), to = minimum(down[2 * h]);  // these may add to res_.saddles
      if (from == to) {  // or a shallow minimum beside it that the first steps went over
        const Vec x = positions(res_.saddles[of[h]].molecule), m = res_.saddles[of[h]].mode;
        const Matrix H = positive(x);
        const auto slow = minimise({moved(x, 0.4 * kDownhill, m), moved(x, -0.4 * kDownhill, m)}, {H, H}, 100, 0.05);
        for (std::size_t k = 0; k < 2; ++k)
          if (slow[k].converged) down[2 * h + k] = slow[k];
        from = minimum(down[2 * h + 1]), to = minimum(down[2 * h]);
      }
      PathSaddle& s = res_.saddles[of[h]];
      s.from = from, s.to = to;
      sides(s);
      if (s.from >= 0 && s.from != s.to) edges_.push_back({s.from, s.to, (int)of[h]});
      // a transition state between a minimum and itself (its mirror image, equivalent atoms exchanged): the way to the other end of the band goes
      // on from the side closer to it
      const Band& way = bands_[(std::size_t)on[h]];
      if (const int m = s.from, other = way.from == m ? way.to : way.to == m ? way.from : -1; m >= 0 && m == s.to && other >= 0 && other != m) {
        const Vec end = at(other), qe = geo_.q(end);
        const Vec u = positions(down[2 * h].molecule), v = positions(down[2 * h + 1].molecule);
        const Vec& side = normv(moved(geo_.q(u), -1, qe)) < normv(moved(geo_.q(v), -1, qe)) ? u : v;
        beyond.push_back({m, other, geo_.path(side, opt::superimpose(side, end), po_.images)});
      }
      say("path: transition state %d, E %.6f, curvature %.4f, between minima %d and %d, %d evaluations\n", (int)of[h], s.energy, s.curvature,
          s.from, s.to, res_.evaluations);
    }
    for (Next& n : beyond) {
      add_band(n.from, n.to, std::move(n.x));
      say("path: new band %d between minima %d and %d, from the other side\n", (int)bands_.size() - 1, n.from, n.to);
    }
  }
  /// A direction in which the energy falls from the stationary point x with the gradient g; empty if none is found
  std::pair<double, Vec> descent(const Vec& x, const Vec& g) {
    const auto soft = softest(x, g);
    return !soft.empty() && soft[0].first < -5e-4 ? soft[0] : std::pair<double, Vec>();
  }
  /// The gradient computed at x
  Vec computed(const Vec& x) {
    model_.fit({x});
    Vec g;
    model_.energy(x, &g);
    return g;
  }
  /// Curvatures at x (gradient g) and their directions, the lowest first: the softest modes of the model are computed. Those it
  /// knows nothing about are soft for it, so that they come first. Ends with the first negative one
  std::vector<std::pair<double, Vec>> softest(const Vec& x, const Vec& g, int least = 2) {
    std::vector<std::pair<double, Vec>> found;
    std::vector<Vec> seen;
    for (int turn = 0; turn < 3; ++turn) {
      model_.fit({x});
      Vec w;
      const Matrix V = la::eigh(hessian(x), w);
      std::vector<Vec> v, y;
      for (std::size_t k = 0; k < V.cols && (int)v.size() < std::max({po_.workers, 2, least}); ++k) {
        Vec m(V.rows);
        for (std::size_t i = 0; i < V.rows; ++i) m[i] = V(i, k);
        double known = 0;
        for (const Vec& s : seen) known += dotv(s, m) * dotv(s, m);
        if (known > 0.5 || w[k] > 0.1) continue;
        y.push_back(moved(x, kProbe, m)), v.push_back(std::move(m));
      }
      if (v.empty()) break;
      const auto r = compute(y);
      for (std::size_t k = 0; k < v.size(); ++k) {
        seen.push_back(v[k]);
        found.emplace_back((dotv(r[k].gradient.a, v[k]) - dotv(g, v[k])) / kProbe, v[k]);
      }
      std::stable_sort(found.begin(), found.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
      if (found[0].first < -5e-4) break;
    }
    return found;
  }
  /// The minimum known at x, -1: none
  int minimum_at(const Vec& x, double energy, double least) const {
    int best = -1;
    double far = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < res_.minima.size(); ++k) {
      if (!(std::abs(res_.minima[k].energy - energy) < kSameEnergy) || !same(x, at((int)k), least)) continue;
      const double d = per_atom(moved(opt::superimpose(x, at((int)k)), -1, x)).first;
      if (d < far) far = d, best = (int)k;
    }
    return best;
  }
  /// Bonds of x, by the rule of the internal coordinates
  std::vector<char> bonds(const Vec& x) const {
    const Vec q = geo_.q(x);
    std::vector<char> b(q.size());
    for (std::size_t k = 0; k < q.size(); ++k) b[k] = q[k] > std::exp(-1.7 * 0.3);
    return b;
  }
  /// Number of molecules those bonds make of x
  int fragments(const Vec& x) const {
    const std::vector<char> b = bonds(x);
    std::vector<std::size_t> c(geo_.n);
    for (std::size_t i = 0; i < c.size(); ++i) c[i] = i;
    int left = (int)c.size();
    std::size_t k = 0;
    for (std::size_t i = 0; i < geo_.n; ++i)
      for (std::size_t j = 0; j < i; ++j, ++k)
        if (b[k] && c[i] != c[j]) {
          const std::size_t from = c[i], to = c[j];
          for (std::size_t& v : c)
            if (v == from) v = to;
          --left;
        }
    return left;
  }
  /// PathSaddle::from below to, formed, broken
  void sides(PathSaddle& s) const {
    if (s.from > s.to) {
      std::swap(s.from, s.to);
      for (double& v : s.mode) v = -v;
    }
    const std::vector<char> a = bonds(at(s.from)), b = bonds(at(s.to));
    std::size_t k = 0;
    for (int i = 0; i < (int)geo_.n; ++i)
      for (int j = 0; j < i; ++j, ++k) {
        if (b[k] && !a[k]) s.formed.emplace_back(j, i);
        if (a[k] && !b[k]) s.broken.emplace_back(j, i);
      }
  }
  /// The end of a way downhill as a minimum: a known one or a new one. May add to res_.saddles
  int minimum(OptResult o, int depth = 0) {
    if (!o.converged && fragments(positions(o.molecule)) == 1) o = minimise({positions(o.molecule)}).front();
    Vec x = positions(o.molecule);
    int k = minimum_at(x, o.energy, kSameMinimum);
    if (k >= 0) return k;
    if (!o.converged && fragments(x) > 1) {  // molecules drifting apart: the known minimum with the same bonds, if there is one
      double best = std::numeric_limits<double>::infinity();
      for (std::size_t m = 0; m < res_.minima.size(); ++m) {
        const double d = model_.difference(x, at((int)m));
        if (bonds(x) == bonds(at((int)m)) && d < best) best = d, k = (int)m;
      }
      if (k >= 0) {
        say("path: E %.6f, not converged: separate molecules, taken as minimum %d with the same bonds\n", o.energy, k);
        return k;
      }
    }
    // a way that keeps a symmetry can end on a ridge (the boat of cyclohexene): a transition state itself when its two sides differ
    if (o.converged && depth < 3) {
      const auto [curvature, off] = descent(x, o.gradient.a);
      if (!off.empty()) {
        say("path: E %.6f is no minimum, on along a soft mode\n", o.energy);
        const auto r = minimise({moved(x, 3 * kProbe, off), moved(x, -3 * kProbe, off)});
        const int u = minimum(r[0], depth + 1), v = minimum(r[1], depth + 1);
        if (u != v && !known_saddle(x)) {
          PathSaddle t;
          t.molecule = o.molecule, t.energy = o.energy, t.gradient = o.gradient, t.mode = off, t.curvature = curvature, t.from = v, t.to = u;
          sides(t);
          edges_.push_back({t.from, t.to, (int)res_.saddles.size()});
          say("path: transition state %d, E %.6f, curvature %.4f, between minima %d and %d\n", (int)res_.saddles.size(), t.energy, t.curvature, t.from, t.to);
          res_.saddles.push_back(std::move(t));
        }
        return res_.minima[(std::size_t)u].energy < res_.minima[(std::size_t)v].energy ? u : v;
      }
    }
    res_.minima.push_back({o.molecule, o.energy, o.converged});
    say("path: new minimum %d, E %.6f%s\n", (int)res_.minima.size() - 1, o.energy, o.converged ? "" : ", not converged");
    return (int)res_.minima.size() - 1;
  }

  // ---- the minima as a graph

  /// Per minimum the lowest one it is connected to
  std::vector<int> parts() const {
    std::vector<int> c(res_.minima.size());
    for (std::size_t i = 0; i < c.size(); ++i) c[i] = (int)i;
    for (bool again = true; again;) {
      again = false;
      for (const PathStep& e : edges_) {
        int &u = c[(std::size_t)e.from], &v = c[(std::size_t)e.to];
        if (u != v) u = v = std::min(u, v), again = true;
      }
    }
    return c;
  }
  /// i and j are the same separate molecules, each with its structure, only beside each other in another way
  bool turned(int i, int j) const {
    const Vec x = at(i), y = at(j);
    const std::vector<char> b = bonds(x);
    if (std::abs(res_.minima[(std::size_t)i].energy - res_.minima[(std::size_t)j].energy) > kTurned || b != bonds(y)) return false;
    std::vector<std::size_t> c(geo_.n);  // the molecule of every atom
    for (std::size_t a = 0; a < geo_.n; ++a) c[a] = a;
    for (bool more = true; more;) {
      more = false;
      std::size_t k = 0;
      for (std::size_t a = 0; a < geo_.n; ++a)
        for (std::size_t e = 0; e < a; ++e, ++k)
          if (b[k] && c[a] != c[e]) c[a] = c[e] = std::min(c[a], c[e]), more = true;
    }
    bool several = false;
    for (std::size_t a = 0; a < geo_.n; ++a)
      for (std::size_t e = 0; e < a; ++e) {
        if (c[a] != c[e]) several = true;
        else if (std::abs(std::hypot(x[3 * a] - x[3 * e], x[3 * a + 1] - x[3 * e + 1], x[3 * a + 2] - x[3 * e + 2]) -
                          std::hypot(y[3 * a] - y[3 * e], y[3 * a + 1] - y[3 * e + 1], y[3 * a + 2] - y[3 * e + 2])) > 0.3)
          return false;
      }
    return several;
  }
  /// Steps without a transition state between minima of that kind. The search for one went on for hundreds of points between butadiene and ethylene
  void join_turned() {
    const int n = (int)res_.minima.size();
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j) {
        const std::vector<int> c = parts();
        if (c[(std::size_t)i] != c[(std::size_t)j] && turned(i, j)) {
          edges_.push_back({i, j, -1});
          say("path: minima %d and %d are the same separate molecules, beside each other in another way\n", i, j);
        }
      }
  }
  /// Two minima with the same bonds that a path did not connect: equal end atoms of one atom (the hydrogens of CH3) may have to change places, which no turn
  /// does where the four neighbours of an atom are in the opposite order. Then j with them exchanged counts as j, and a path goes there. False: not so
  /// The coordinate, where it is one: no angle or dihedral over three atoms in line
  static std::optional<opt::Ic> defined(const std::vector<int>& atoms, const Vec& x) {
    try {
      return opt::coordinate(atoms, x);
    } catch (const std::invalid_argument&) {
      return {};
    }
  }
  bool swapped(int i, int j) const { return exchanged_.count({std::min(i, j), std::max(i, j)}) > 0; }
  bool exchange_ends(int i, int j) {
    if (i < 0 || j < 0 || i == j || !relabelled_.insert({i, j}).second || bonds(at(i)) != bonds(at(j))) return false;
    const std::vector<int> Z = charges(mol_);
    const Vec x = at(i);
    Vec y = at(j);
    const auto to = neighbours(x);
    const auto swap = [](Vec& v, int a, int b) { std::swap_ranges(v.begin() + 3 * a, v.begin() + 3 * a + 3, v.begin() + 3 * b); };
    const auto order = [&](const Vec& v, const std::vector<int>& n) {
      const Vec a = between(v, n[3], n[0]), b = between(v, n[3], n[1]), c = between(v, n[3], n[2]);
      return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
    };
    const Vec q = geo_.q(x);
    int swaps = 0;
    for (std::size_t c = 0; c < geo_.n; ++c) {
      const auto& n = to[c];
      if (n.size() != 3 && n.size() != 4) continue;
      int a = -1, b = -1;
      for (std::size_t u = 0; u < n.size() && a < 0; ++u)
        for (std::size_t v = u + 1; v < n.size() && a < 0; ++v)
          if (Z[(std::size_t)n[u]] == Z[(std::size_t)n[v]] && to[(std::size_t)n[u]].size() == 1 && to[(std::size_t)n[v]].size() == 1) a = n[u], b = n[v];
      if (a < 0) continue;
      Vec z(y);
      swap(z, a, b);
      if (n.size() == 4 ? order(x, n) * order(y, n) < 0 : normv(moved(geo_.q(z), -1, q)) < 0.9 * normv(moved(geo_.q(y), -1, q))) y = std::move(z), ++swaps;
    }
    if (swaps == 0) return false;
    PathMinimum p = res_.minima[(std::size_t)j];
    p.molecule = at_positions(mol_, y);
    int k = minimum_at(y, p.energy, kSameMinimum);
    if (k < 0) k = (int)res_.minima.size(), res_.minima.push_back(std::move(p));
    say("path: minimum %d is minimum %d with equivalent end atoms exchanged\n", k, j);
    exchanged_.insert({std::min(j, k), std::max(j, k)});
    if (k != j) edges_.push_back({std::min(j, k), std::max(j, k), -1});
    if (k != i && parts()[(std::size_t)k] != parts()[(std::size_t)i]) {
      ++tried_[{std::min(i, k), std::max(i, k)}];
      add_band(i, k, geo_.path(x, opt::superimpose(x, y), po_.images));
    }
    return true;
  }
  /// New bands from what is reached from each end to the closest minimum outside. False: connected, or nothing left to try
  /// A pair that a first path did not connect (it ended at a transition state beside it) gets kTries, the later ones by a detour
  bool link() {
    join_turned();
    const std::vector<int> c = parts();
    if (c[0] == c[1]) return false;
    std::pair<int, int> last{-1, -1};
    for (const int end : {0, 1}) {
      std::pair<int, double> best{kTries, 0.0};  // the pairs tried least first, of those the closest
      std::pair<int, int> p{-1, -1};
      for (int i = 0; i < (int)c.size(); ++i)
        for (int j = 0; j < (int)c.size(); ++j) {
          const std::pair<int, int> ij{std::min(i, j), std::max(i, j)};
          if (c[(std::size_t)i] != c[(std::size_t)end] || c[(std::size_t)j] == c[(std::size_t)end]) continue;
          const auto t = tried_.find(ij);
          const std::pair<int, double> d{t == tried_.end() ? 0 : t->second, normv(moved(geo_.q(at(i)), -1, geo_.q(at(j))))};
          if (d < best) best = d, p = ij;
        }
      if (p.first < 0 || p == last) continue;  // the closest from both ends
      last = p;
      const int before = tried_[p]++;
      if (before > 0 && exchange_ends(p.first, p.second)) continue;
      const Vec a = at(p.first), b = at(p.second);
      std::vector<Vec> way = geo_.path(a, b, po_.images);
      std::mt19937 rng(po_.seed + (unsigned)bands_.size());
      if (before > 0) way = detoured(a, Vec(way[way.size() / 2]), b, rng);
      add_band(p.first, p.second, std::move(way));
      bands_.back().linking = true;
      say("path: new band %d between minima %d and %d\n", (int)bands_.size() - 1, p.first, p.second);
    }
    if (last.first >= 0) return true;
    // no path left to try: the bonds that differ, closest pair first
    std::vector<std::tuple<double, int, int>> left;
    for (int i = 0; i < (int)c.size(); ++i)
      for (int j = 0; j < (int)c.size(); ++j)
        if (c[(std::size_t)i] == c[0] && c[(std::size_t)j] == c[1]) left.emplace_back(normv(moved(geo_.q(at(i)), -1, geo_.q(at(j)))), i, j);
    std::sort(left.begin(), left.end());
    for (const auto& [d, i, j] : left)
      if (exchange_ends(i, j)) return true;
    for (const auto& [d, i, j] : left)
      if (turning(i, j)) return scan_ways(), true;
    for (const auto& [d, i, j] : left) {
      if (close_once(i, j) && forming(i, j)) return scan_ways(), true;
    }
    return false;
  }
  /// Two minima a path between them did not connect: relaxed scans that close the bonds the other one has, from each. What has to turn
  /// first turns on the way (the chain of pentadiene for its hydrogen shift, which a path in between tore off). False: no such bond
  /// Two minima with the same bonds: a relaxed scan from i about the bond whose dihedral differs most (the N=N of azobenzene; the path in
  /// between had swung both rings around). False: none differs by more than 60 degrees, or done before
  bool turning(int i, int j) {
    if (i < 0 || j < 0 || i == j || !turned_.insert({i, j}).second || bonds(at(i)) != bonds(at(j))) return false;
    const Vec x = at(i), y = at(j);
    Band b;
    double most = 1.05;
    for (const auto& atoms : rotors(x, false)) {
      const auto def = defined(atoms, x);
      if (!def || !defined(atoms, y)) continue;
      const opt::Ic ic = *def;
      const double d = opt::ic_difference(ic, opt::ic_value(ic, y), opt::ic_value(ic, x));
      if (std::abs(d) > most) most = std::abs(d), b.along = ic, b.atoms = atoms, b.sign = d < 0 ? -1.0 : 1.0;
    }
    if (!b.along) return false;
    b.origin = i, b.saddle = x, b.value = opt::ic_value(*b.along, x), b.start_energy = res_.minima[(std::size_t)i].energy, b.closing = 2;
    say("path: from minimum %d to %d about the bond %d-%d, %.0f degrees\n", i, j, b.atoms[1] + 1, b.atoms[2] + 1, most * 57.29578);
    const std::vector<int> a = b.atoms, Z = charges(mol_);
    const std::size_t before = bands_.size();
    // a bent nitrogen (azo compounds, imines) also gets there in the plane, through a straight one; half way about the double bond
    // a closed shell has a crest and no transition state
    const auto to = neighbours(x);
    for (const auto& [end, n, other] : {std::array{a[0], a[1], a[2]}, std::array{a[3], a[2], a[1]}}) {
      const bool dbl = normv(between(x, n, other)) < 0.92 * (opt::covalent_radius(7) + opt::covalent_radius(Z[(std::size_t)other]));  // C6H5-N: 0.97, N=N: 0.88
      if (Z[(std::size_t)n] != 7 || to[(std::size_t)n].size() != 2 || !dbl) continue;
      const auto def = defined({end, n, other}, x);
      if (!def) continue;
      const opt::Ic angle = *def;
      Band w;
      w.origin = i, w.start_energy = res_.minima[(std::size_t)i].energy, w.followed = true, w.sign = 1;
      w.saddle = opt::with_value(angle, 3.05, Z, x), w.direction.assign(x.size(), 0.0);
      opt::ic_derivative(angle, w.saddle, w.direction.data());
      w.direction = moved(Vec(x.size(), 0.0), 1 / normv(w.direction), w.direction), w.mode = w.direction, w.curvature = exact(w.saddle);
      bands_.push_back(std::move(w));
    }
    if (bands_.size() == before) bands_.push_back(std::move(b));
    return true;
  }
  bool close_once(int i, int j) {  // the same change of bonds from another conformer is no new idea
    std::vector<char> a = bonds(at(i)), b = bonds(at(j));
    return closed_.insert({b, a}).second && closed_.insert({std::move(a), std::move(b)}).second;
  }
  bool forming(int i, int j) {
    const std::vector<char> bi = bonds(at(i)), bj = bonds(at(j));
    const std::size_t before = bands_.size();
    std::size_t k = 0, differ = 0;
    for (std::size_t c = 0; c < bi.size(); ++c) differ += bi[c] != bj[c];
    if (differ > 4) return false;  // more than one step
    for (int u = 0; u < (int)geo_.n; ++u)
      for (int v = 0; v < u; ++v, ++k) {
        if (bi[k] == bj[k]) continue;
        Band b;
        b.origin = bi[k] ? j : i, b.atoms = {v, u};
        b.saddle = at(b.origin), b.along = opt::coordinate(b.atoms, b.saddle), b.value = opt::ic_value(*b.along, b.saddle);
        b.sign = -1.0, b.start_energy = res_.minima[(std::size_t)b.origin].energy, b.closing = 6;
        bands_.push_back(std::move(b));
      }
    if (bands_.size() == before) return false;
    say("path: %d bonds closed between minima %d and %d\n", (int)(bands_.size() - before), i, j);
    return true;
  }
  double height(const PathStep& e) const {
    return e.saddle >= 0 ? res_.saddles[(std::size_t)e.saddle].energy
                         : std::max(res_.minima[(std::size_t)e.from].energy, res_.minima[(std::size_t)e.to].energy);
  }
  /// The way from minimum 0 to 1 with every part of it as low as possible, not over the transition states `without`: the one in the
  /// tree that takes the lowest edges first. Empty: none
  /// Equivalent end atoms exchanged on the way only where there is no other
  PathRoute lowest(const std::set<int>& without, bool swaps = false) const {
    std::vector<std::size_t> order;
    for (std::size_t e = 0; e < edges_.size(); ++e)
      if (!swaps && edges_[e].saddle < 0 && swapped(edges_[e].from, edges_[e].to)) continue;
      else if (edges_[e].saddle < 0 || !without.count(edges_[e].saddle)) order.push_back(e);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return height(edges_[a]) < height(edges_[b]); });
    std::vector<int> part(res_.minima.size());
    for (std::size_t i = 0; i < part.size(); ++i) part[i] = (int)i;
    std::vector<PathStep> tree;
    for (std::size_t e : order) {
      const int u = part[(std::size_t)edges_[e].from], v = part[(std::size_t)edges_[e].to];
      if (u == v) continue;
      for (int& p : part)
        if (p == v) p = u;
      tree.push_back(edges_[e]);
    }
    PathRoute r;
    if (part[0] != part[1]) return swaps ? r : lowest(without, true);
    const std::function<bool(int, int)> walk = [&](int at, int before) {
      if (at == 1) return true;
      for (const PathStep& e : tree) {
        const int next = e.from == at ? e.to : e.to == at ? e.from : -1;
        if (next < 0 || next == before) continue;
        r.steps.push_back({at, next, e.saddle});
        if (walk(next, at)) return true;
        r.steps.pop_back();
      }
      return false;
    };
    walk(0, -1);
    double top = -std::numeric_limits<double>::infinity();
    for (const PathStep& s : r.steps) top = std::max(top, height(s));
    r.barrier = top - res_.minima[0].energy;
    return r;
  }
  /// PathResult::route, routes
  void route() {
    std::set<int> without;
    res_.routes.clear();
    for (int tries = 0; (int)res_.routes.size() < std::max(1, po_.routes) && tries < 50; ++tries) {
      PathRoute r = lowest(without);
      if (r.steps.empty()) break;
      if (!res_.routes.empty() && r.barrier > po_.max_barrier) break;
      const PathStep* top = nullptr;
      for (const PathStep& s : r.steps)
        if (s.saddle >= 0 && (!top || height(s) > height(*top))) top = &s;
      const int highest = top ? top->saddle : -1;
      // one that differs only by equivalent atoms, or by a mirror image on the way, is no other route
      const bool twice = std::any_of(res_.routes.begin(), res_.routes.end(), [&](const PathRoute& o) { return std::abs(o.barrier - r.barrier) < equal(); });
      if (!twice) res_.routes.push_back(std::move(r));
      if (highest < 0) break;
      without.insert(highest);
    }
    res_.connected = !res_.routes.empty();
    if (!res_.connected) return;
    res_.route = res_.routes[0].steps, res_.barrier = res_.routes[0].barrier;
  }

  /// The images along the route: bands between its minima and saddles, more points computed where the model is not sure
  void images() {
    bands_.clear();
    for (const PathStep& s : res_.route) {
      if (s.saddle < 0 && (swapped(s.from, s.to) || turned(s.from, s.to))) continue;  // no images of molecules that turn beside each other
      std::vector<Vec> stop{at(s.from)};
      if (s.saddle >= 0) stop.push_back(positions(res_.saddles[(std::size_t)s.saddle].molecule));
      stop.push_back(at(s.to));
      for (std::size_t k = 0; k + 1 < stop.size(); ++k) {
        add_band(-1, -1, geo_.path(stop[k], stop[k + 1], std::max(1, po_.images / (int)(stop.size() - 1))));
      }
    }
    if (bands_.empty()) return;
    for (int turn = 0; turn < kImageRounds; ++turn) {
      model_.slots(po_.workers);
      crew_.run((int)bands_.size(), [&](int i) {
        Band& b = bands_[(std::size_t)i];
        model_.use(i % po_.workers);
        const std::lock_guard<std::mutex> one(slot_[(std::size_t)(i % po_.workers)]);
        model_.fit(b.x);
        relax(b);
        model_.use(0);
      });
      Unsure unsure;
      double error = 0;
      for (Band& b : bands_) ask(b, unsure), error = std::max(error, most(b));
      if (error < po_.path_error || full()) break;
      std::vector<Vec> x;
      fill(x, unsure, 0.5 * po_.path_error);
      if (x.empty()) break;
      ++res_.rounds;
      compute(x);
      say("path: images, %d evaluations, model error %.1e\n", res_.evaluations, error);
    }
    double s = 0;
    for (const Band& b : bands_)
      for (std::size_t k = res_.images.empty() ? 0 : 1; k < b.x.size(); ++k) {
        Vec x = b.x[k];
        if (!res_.images.empty()) {
          const Vec before = positions(res_.images.back().molecule);
          x = opt::superimpose(before, x);
          s += normv(moved(x, -1, before));
        }
        res_.images.push_back({at_positions(mol_, x), b.E[k], b.sd[k], s});
      }
  }

  /// Every image between two stops of the route minimised across the path
  void relax_images() {
    std::vector<std::size_t> of;
    for (std::size_t k = 1; k + 1 < res_.images.size(); ++k)
      if (res_.images[k].error > 0) of.push_back(k);
    std::vector<Vec> x;
    for (const PathImage& i : res_.images) x.push_back(positions(i.molecule));
    std::vector<Matrix> curvature;
    for (std::size_t k : of) curvature.push_back(positive(x[k]));
    std::vector<OptResult> r(of.size());
    if (engine_.begin) engine_.begin((int)of.size());
    busy([&] { crew_.run((int)of.size(), [&](int i) {
      const std::size_t k = of[(std::size_t)i];
      OptOptions oo;
      oo.convergence = po_.convergence, oo.hessian = curvature[(std::size_t)i], oo.max_steps = 40;
      oo.hold_direction = moved(x[k + 1], -1, x[k - 1]);
      r[(std::size_t)i] = optimize(at_positions(mol_, x[k]), [&](const Molecule& m) { return checked(m, i); }, oo);
    }); });
    if (engine_.commit) engine_.commit();
    int left = 0;
    for (std::size_t i = 0; i < of.size(); ++i) {
      PathImage& p = res_.images[of[i]];
      res_.evaluations += r[i].evaluations, left += !r[i].converged;
      if (po_.on_point)
        for (const OptStep& s : r[i].trajectory) po_.on_point(s.molecule, {s.energy, s.gradient, 0});
      p.molecule = r[i].molecule, p.energy = r[i].energy, p.error = 0;
    }
    for (std::size_t k = 1; k < res_.images.size(); ++k)
      res_.images[k].s = res_.images[k - 1].s + normv(moved(positions(res_.images[k].molecule), -1, positions(res_.images[k - 1].molecule)));
    if (left > 0) note_ = "; " + std::to_string(left) + " images not converged";
    say("path: %d images minimised across the path, %d not converged, %d evaluations\n", (int)of.size(), left, res_.evaluations);
  }
  /// The model's Hessian at x with every curvature positive, to start a minimisation
  Matrix positive(const Vec& x) const { return curved(hessian(x)); }
  static Matrix curved(const Matrix& H) {
    Vec e;
    const Matrix V = la::eigh(H, e);
    Matrix A(V);
    for (std::size_t i = 0; i < V.rows; ++i)
      for (std::size_t k = 0; k < V.cols; ++k) A(i, k) *= std::min(std::max(std::abs(e[k]), 0.01), 10.0);
    return la::gemm(A, false, V, true);
  }

  PathOptions po_;
  Engine engine_;
  Molecule mol_;
  opt::Surrogate model_;
  Crew crew_{po_.workers};  // after po_
  Geodesic geo_;
  std::vector<Band> bands_;
  std::vector<PathStep> edges_;
  std::vector<std::pair<int, int>> products_;  // minima behind the top of a scan uphill: from which minimum, which
  std::map<std::pair<int, int>, int> tried_;  // paths started between two minima
  PathResult res_;
  bool fine_ = false, refined_ = false;  // refine
  bool hide_ = false;                    // select, network: trivial transitions
  std::vector<std::size_t> stalled_;  // rescue
  std::set<std::pair<int, int>> turned_;      // turning
  std::set<std::pair<int, int>> relabelled_, exchanged_;  // exchange_ends: tried; the same minimum
  std::set<std::size_t> aside_;       // of them those beside a transition state
  std::set<std::pair<std::vector<char>, std::vector<char>>> closed_;  // forming: the bonds of the two minima
  std::pair<int, int> build_{-1, 0};      // rearrange: from which minimum, how many
  std::vector<std::mutex> slot_{(std::size_t)po_.workers};
  double vibrations_ = 0, energies_ = 0, begun_ = omp_get_wtime();
  std::string note_;
};

}  // namespace

PathResult find_path(const Molecule& a, const Molecule& b, const EnergyGradientFunction& f, const PathOptions& po) {
  if (!f) throw std::invalid_argument("find_path: no energy function");
  return Search(a, b, {[&](const Molecule& m, int) { return f(m); }, {}, {}, [&](const Molecule& m) { return hessian_fd(m, f); }}, po).run(positions(a), positions(b));
}

namespace {
/// Energies and gradients of make(m) for a search
Engine scf_engine(const SCFFactory& make, const PathOptions& po, const EnergyGradientFunction& add) {
  if (!make) throw std::invalid_argument("reaction path: no SCF factory");
  // Orbitals to start from: those of finished batches and the task's own of this one, not those of other tasks, whose order in
  // time varies from run to run
  using Start = std::pair<Vec, Wavefunction>;
  constexpr std::size_t kKept = 60;
  struct Store {
    std::vector<Start> known;
    std::vector<std::vector<Start>> fresh;
  };
  const auto store = std::make_shared<Store>();
  Engine e;
  const auto level = [store, add, response = po.grid_response](const SCFFactory& make) {
    return [store, make, add, response](const Molecule& m, int task) {
    SCF scf = make(m);
    opt::check_factory_atoms(scf, m, "reaction path");
    const Vec x = positions(m);
    std::vector<Start>& own = store->fresh[(std::size_t)task];
    const Start* best = nullptr;
    double least = std::sqrt((double)m.atoms.size());  // further away than an RMS of 1 bohr: a new guess
    for (const std::vector<Start>* v : {&store->known, &own})
      for (const Start& s : *v) {
        const double d = normv(moved(s.first, -1, x));
        if (d < least) least = d, best = &s;
      }
    if (best) {
      Wavefunction g = best->second;
      if (opt::reorthonormalise(g, scf.overlap())) scf.set_guess(g);
    }
    Result r = scf.run();
    EnergyGradient eg{r.energy, {}, r.iterations};
    try {
      eg.gradient = scf.gradient(r, response);
    } catch (const std::invalid_argument& e) {  // wrong options show at the first structure; later it is the structure (atoms too close)
      if (store->known.empty() && own.empty()) throw;
      throw std::runtime_error(e.what());
    }
    if (add) {
      const EnergyGradient d = add(m);
      if (d.gradient.a.size() != eg.gradient.a.size()) throw std::invalid_argument("reaction path: the added gradient is not natom x 3");
      eg.energy += d.energy;
      for (std::size_t k = 0; k < d.gradient.a.size(); ++k) eg.gradient.a[k] += d.gradient.a[k];
    }
    if (own.size() >= 4) own.erase(own.begin());
    own.emplace_back(x, std::move(r.wfn));
    return eg;
    };
  };
  if (po.search) e.f = [f = po.search](const Molecule& m, int) { return f(m); };
  else e.f = level(po.rough ? po.rough : make);
  if (po.search || po.rough) e.fine = level(make);
  e.begin = [store](int tasks) { store->fresh.assign((std::size_t)tasks, {}); };
  e.commit = [store] {
    auto& [known, fresh] = *store;
    for (auto& v : fresh) {
      for (Start& s : v) known.push_back(std::move(s));
      v.clear();
    }
    if (known.size() > kKept) known.erase(known.begin(), known.end() - (std::ptrdiff_t)kKept);
  };
  const auto second = [store, add, response = po.grid_response](const SCFFactory& make, double tolerance) { return [store, make, add, response, tolerance](const Molecule& m) {
    const auto start = [&](SCF& scf) {  // the orbitals of the closest structure
      const Start* best = nullptr;
      double least = std::sqrt((double)m.atoms.size());
      for (const Start& s : store->known)
        if (const double d = normv(moved(s.first, -1, positions(m))); d < least) least = d, best = &s;
      if (!best) return;
      Wavefunction g = best->second;
      if (opt::reorthonormalise(g, scf.overlap())) scf.set_guess(g);
    };
    SCF scf = make(m);
    opt::check_factory_atoms(scf, m, "reaction path");
    start(scf);
    const Result r = scf.run();
    HessianResult h;
    try {
      HessianAnalyticOptions ho;
      ho.cphf_tolerance = tolerance, ho.cphf_grid_level = 1, ho.grid_response = response;  // 0.1 cm^-1 at a fifth of the time
      h = hessian_analytic(scf, r, ho);
    } catch (const std::invalid_argument&) {  // a method without one
      HessianOptions ho;
      ho.grid_response = response;
      return hessian_fd_scf(m, [&](const Molecule& at) {
        SCF s = make(at);
        s.set_guess(r.wfn);
        return s;
      }, ho, add);
    }
    if (add) {
      const HessianResult d = hessian_fd(m, add);
      for (std::size_t k = 0; k < h.hessian.a.size(); ++k) h.hessian.a[k] += d.hessian.a[k];
    }
    return h;
  }; };
  e.hessian = second(make, 1e-6);
  if (po.search) e.curvature = [f = po.search](const Molecule& m) { return hessian_fd(m, f); };
  else e.curvature = second(po.rough ? po.rough : make, 1e-4);
  return e;
}
/// The options and the factory of the overloads with a basis: threads and memory shared by the workers
SCFFactory shared(const std::string& basis, Options o, const PathOptions& po) {
  if (po.workers > 1) o.threads = 0;  // those the crew gives
  o.memory_mb /= std::max(1, po.workers);
  return [basis, o](const Molecule& m) {
    SCF scf(m, load_basis(m, basis), o);
    std::vector<bite::EcpCenter> ecp = load_ecp(m, basis);
    if (!ecp.empty()) scf.set_ecp(std::move(ecp));
    return scf;
  };
}
/// PathOptions::rough for a functional with a finer grid, unless the caller has set it
PathOptions two_levels(const std::string& basis, const Options& o, PathOptions po) {
  std::string m = o.method;
  for (char& c : m) c = (char)std::tolower((unsigned char)c);
  if (!po.rough && m != "hf" && o.grid_level > 1) po.rough = shared(basis, rough_options(o), po);
  return po;
}
Molecule no_cores(Molecule m) {  // set_ecp sets them again
  m.ncore.clear();
  return m;
}
}  // namespace

Options rough_options(Options o) {
  o.grid_level = 1, o.xc_coarse_level = 0, o.convergence = Convergence();
  return o;
}

PathResult find_path_scf(const Molecule& a, const Molecule& b, const SCFFactory& make, const PathOptions& po, const EnergyGradientFunction& add) {
  return Search(a, b, scf_engine(make, po, add), po).run(positions(a), positions(b));
}

PathResult find_path(const Molecule& a, const Molecule& b, const std::string& basis, const Options& o, const PathOptions& po) {
  return find_path_scf(no_cores(a), no_cores(b), shared(basis, o, po), two_levels(basis, o, po));
}

PathResult find_saddles(const Molecule& start, const EnergyGradientFunction& f, const SaddleStart& s, const PathOptions& po) {
  if (!f) throw std::invalid_argument("find_saddles: no energy function");
  return Search(start, start, {[&](const Molecule& m, int) { return f(m); }, {}, {}, [&](const Molecule& m) { return hessian_fd(m, f); }}, po).climb_from(positions(start), s);
}

PathResult find_saddles_scf(const Molecule& start, const SCFFactory& make, const SaddleStart& s, const PathOptions& po, const EnergyGradientFunction& add) {
  return Search(start, start, scf_engine(make, po, add), po).climb_from(positions(start), s);
}

PathResult find_saddles(const Molecule& start, const std::string& basis, const Options& o, const SaddleStart& s, const PathOptions& po) {
  return find_saddles_scf(no_cores(start), shared(basis, o, po), s, two_levels(basis, o, po));
}

PathResult explore(const Molecule& a, const std::optional<Molecule>& b, const EnergyGradientFunction& f, const Exploration& e, const PathOptions& po) {
  if (!f) throw std::invalid_argument("explore: no energy function");
  const Vec end = b ? positions(*b) : Vec();
  return Search(a, b ? *b : a, {[&](const Molecule& m, int) { return f(m); }, {}, {}, [&](const Molecule& m) { return hessian_fd(m, f); }}, po).explore(positions(a), b ? &end : nullptr, e);
}

PathResult explore_scf(const Molecule& a, const std::optional<Molecule>& b, const SCFFactory& make, const Exploration& e, const PathOptions& po, const EnergyGradientFunction& add) {
  const Vec end = b ? positions(*b) : Vec();
  return Search(a, b ? *b : a, scf_engine(make, po, add), po).explore(positions(a), b ? &end : nullptr, e);
}

}  // namespace dusk
