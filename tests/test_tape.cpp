// The tensor kernels of the coupled-cluster code (src/post/tape.hpp) against their first versions, which stay in the
// library behind tn::reference_kernels (issue #12).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <future>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "dusk/cc.hpp"
#include "dusk/mpn.hpp"
#include "post/cc_internal.hpp"
#include "post/tape.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances, fixed before any number was seen
constexpr double kKernelTol = 1e-13;   // one einsum on numbers of size 1
constexpr double kEnergyTol = 1e-10;   // CCSD correlation energy and (T), new kernels minus first version
constexpr double kDensityTol = 1e-9;   // largest element of the density difference

struct ReferenceKernels {  // switches the first versions on for its scope
  ReferenceKernels() { tn::reference_kernels = true; }
  ~ReferenceKernels() { tn::reference_kernels = false; }
};

tn::Tensor random_tensor(const std::string& labels, unsigned& seed) {
  std::vector<std::size_t> dim;
  for (char ch : labels) dim.push_back(ch >= 'i' ? 3 + (ch - 'i') % 2 : 5 + (ch - 'a') % 3);  // i.. occupied-like, a.. virtual-like
  tn::Tensor t = tn::make(dim);
  for (double& x : t.d) {
    seed = seed * 1664525u + 1013904223u;
    x = (seed >> 8) / 16777216.0 - 0.5;
  }
  return t;
}

double max_diff(const tn::Tensor& a, const tn::Tensor& b) {
  REQUIRE(a.dim == b.dim);
  double m = 0;
  for (std::size_t i = 0; i < a.d.size(); ++i) m = std::max(m, std::abs(a.d[i] - b.d[i]));
  return m;
}

}  // namespace

TEST_CASE("cc: einsum and the tape reproduce their first versions on random tensors") {
  // every shape of contraction in cc.cpp and cc_rhf.cpp: operands usable as they are, transposed, or only after a
  // permutation; output in product order or not; outer products, full contractions, plain permutations
  const char* specs[] = {"ijef,abef->ijab", "mnab,mnef->abef", "mb,amef->abef", "ijef,ijab->abef", "abef,amef->mb",
                         "abcd,ijcd->ijab", "ijab,abcd->ijcd", "kdac,ijcd->kaij", "akic,kjcb->ijab", "bkci,kjac->ijab",
                         "imae,mbej->ijab", "kcld,ilcd->ki", "kcld,klad->ac", "kc,ikac->ia", "ia,jb->ijab",
                         "id,la->ilda", "ia,ia->", "iajb,ijab->", "ijab,ijab->", "kc,ka->ac",
                         "klij,klab->ijab", "ma,mbij->ijab", "ie,abej->ijab", "jb,ia->ijab", "ijab,ia->jb"};
  unsigned seed = 12345u;
  double worst = 0;
  for (const char* spec : specs) {
    const std::string s = spec, sa = s.substr(0, s.find(',')), sb = s.substr(s.find(',') + 1, s.find("->") - s.find(',') - 1);
    const tn::Tensor A = random_tensor(sa, seed), B = random_tensor(sb, seed);
    const tn::Tensor fast = tn::einsum(s, A, &B, -0.5);
    const tn::Tensor ref = tn::einsum_reference(s, A, &B, -0.5);
    const double d = max_diff(fast, ref);
    INFO(s << ": " << d);
    CHECK(d < kKernelTol);
    worst = std::max(worst, d);
  }
  for (const char* spec : {"ijab->jiba", "abef->baef", "kcai->akic", "iajm->ijam", "ijab->ijab", "ijkabc->kjicba"}) {
    const std::string s = spec, from = s.substr(0, s.find("->")), to = s.substr(s.find("->") + 2);
    const tn::Tensor A = random_tensor(from, seed);
    const tn::Tensor fast = tn::permute(A, from, to);
    tn::Tensor ref;
    {
      ReferenceKernels on;
      ref = tn::permute(A, from, to);
    }
    CHECK(max_diff(fast, ref) == 0.0);
  }
  // a recorded function of two variables and its gradient, both ways
  auto run = [&](std::vector<tn::Tensor>& grad) {
    unsigned sd = 777u;
    tn::Tape T;
    // o = 3, v = 5 for every label ('i' and 'a' are the labels of those sizes)
    const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("aaaa", sd), false);
    const int tau = T.add({{y, 1}, {T.ein("ia,jb->ijab", x, x), 0.5}});
    const int z = T.add({{T.ein("abcd,ijcd->ijab", w, tau), 0.5}, {T.perm("ijab->jiba", tau), -2}, {y, 0.25}});
    const int f = T.add({{T.ein("ijab,ijab->", z, tau), 1}, {T.ein("ia,ia->", T.ein("ijab,jb->ia", z, x), x), 3}});
    T.backward(f);
    grad = {T.g[x], T.g[y]};
    return T.v[f].d[0];
  };
  std::vector<tn::Tensor> g_fast, g_ref;
  const double f_fast = run(g_fast);
  double f_ref;
  {
    ReferenceKernels on;
    f_ref = run(g_ref);
  }
  CHECK(std::abs(f_fast - f_ref) < 1e-11 * std::max(1.0, std::abs(f_ref)));
  for (int k = 0; k < 2; ++k) CHECK(max_diff(g_fast[k], g_ref[k]) < 1e-11);
  std::printf("cc PRINT einsum vs first version: largest element difference %.2e over %zu contractions; tape value %.12f (diff %.2e)\n",
              worst, sizeof specs / sizeof specs[0], f_fast, f_fast - f_ref);
}

TEST_CASE("cc: backward keeps only the leaves' gradients, and they match finite differences") {
  // the function of the case above; backward() gives back each intermediate's gradient once used (Lambda's peak)
  unsigned sd = 777u;
  tn::Tape T;
  const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("aaaa", sd), false);
  const std::size_t base = T.v.size();
  const tn::Tensor x0 = T.v[x];
  auto record = [&] {
    T.reset(base);
    const int tau = T.add({{y, 1}, {T.ein("ia,jb->ijab", x, x), 0.5}});
    const int z = T.add({{T.ein("abcd,ijcd->ijab", w, tau), 0.5}, {T.perm("ijab->jiba", tau), -2}, {y, 0.25}});
    return T.add({{T.ein("ijab,ijab->", z, tau), 1}, {T.ein("ia,ia->", T.ein("ijab,jb->ia", z, x), x), 3}});
  };
  const int f = record();
  T.backward(f);
  const tn::Tensor gx = T.g[x], gy = T.g[y];
  for (std::size_t k = base; k < T.v.size(); ++k) CHECK(T.g[k].d.empty());  // no intermediate's gradient is held
  T.backward(f);  // again on the same tape: the same gradients
  CHECK(max_diff(T.g[x], gx) == 0.0);
  CHECK(max_diff(T.g[y], gy) == 0.0);
  // directional derivative along a fixed direction of x, central differences (f is a polynomial of degree 4 in x)
  unsigned sd2 = 4242u;
  const tn::Tensor dir = random_tensor("ia", sd2);
  const double h = 1e-4;
  auto value_at = [&](double s) {
    for (std::size_t m = 0; m < x0.d.size(); ++m) T.v[x].d[m] = x0.d[m] + s * dir.d[m];
    return T.v[record()].d[0];
  };
  const double fd = (value_at(h) - value_at(-h)) / (2 * h);
  double an = 0;
  for (std::size_t m = 0; m < dir.d.size(); ++m) an += gx.d[m] * dir.d[m];
  CHECK(std::abs(fd - an) < 1e-6 * std::max(1.0, std::abs(an)));
}

TEST_CASE("cc: release_unread_values keeps the gradients and stops recording") {
  unsigned sd = 777u;
  tn::Tape T;
  const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("aaaa", sd), false);
  const int tau = T.add({{y, 1}, {T.ein("ia,jb->ijab", x, x), 0.5}});
  const int z = T.add({{T.ein("abcd,ijcd->ijab", w, tau), 0.5}, {T.perm("ijab->jiba", tau), -2}, {y, 0.25}});
  const int f = T.add({{T.ein("ijab,ijab->", z, tau), 1}, {T.ein("ia,ia->", T.ein("ijab,jb->ia", z, x), x), 3}});
  T.backward(f);
  const tn::Tensor gx = T.g[x], gy = T.g[y];
  const double held = T.bytes();
  const double freed = T.release_unread_values();
  CHECK(freed > 0);  // e.g. x (x) x, w (x) tau and the permuted tau: read by no backward step
  CHECK(T.bytes() == doctest::Approx(held - freed));
  CHECK_FALSE(T.v[tau].d.empty());  // read: the other operand of z . tau
  CHECK_FALSE(T.v[w].d.empty());    // a leaf
  T.backward(f);
  CHECK(max_diff(T.g[x], gx) == 0.0);
  CHECK(max_diff(T.g[y], gy) == 0.0);
  CHECK_THROWS_AS(T.ein("ia,ia->", x, x), std::logic_error);  // no recording on the released tape
  T.nograd[w] = 0;  // its gradient would need values given back
  CHECK_THROWS_AS(T.backward(f), std::logic_error);
  T.nograd[w] = 1;
  {  // a value a backward step reads that is missing (as if released by mistake) is an error, not a silent read
    tn::Tensor keep = T.v[tau];
    T.v[tau].d = std::vector<double>();
    CHECK_THROWS_AS(T.backward(f), std::logic_error);
    T.v[tau] = std::move(keep);
  }
  T.reset(3);  // records again after reset
  CHECK(T.v[T.ein("ia,ia->", x, x)].d.size() == 1);
}

TEST_CASE("cc: the tensor kernels reproduce their first versions, OH UHF with a frozen core") {
  const Molecule mol = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2);
  const auto basis = load_basis(mol, "def2-svp");
  Options o = tight(true);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  SCF scf(mol, basis, o);
  const Result hf = scf.run();
  REQUIRE(hf.converged);
  const CCOptions co{.frozen_core = 1, .conv_energy = 1e-13, .conv_residual = 1e-12};
  const CCResult a = cc(scf, hf, co);
  CCResult b;
  {
    ReferenceKernels on;
    b = cc(scf, hf, co);
  }
  double dd = 0;
  for (int s = 0; s < 2; ++s)
    for (std::size_t i = 0; i < a.D[s].size(); ++i) dd = std::max(dd, std::abs(a.D[s].a[i] - b.D[s].a[i]));
  std::printf("cc PRINT new kernels vs first version, OH UHF def2-svp, 1 frozen: E_CCSD,c %.12f (diff %.2e), E_(T) %.12f (diff %.2e), "
              "density max diff %.2e\n", a.e_ccsd_corr, a.e_ccsd_corr - b.e_ccsd_corr, a.e_triples, a.e_triples - b.e_triples, dd);
  CHECK(std::abs(a.e_ccsd_corr - b.e_ccsd_corr) < kEnergyTol);
  CHECK(std::abs(a.e_triples - b.e_triples) < kEnergyTol);
  CHECK(dd < kDensityTol);
}

// The tape's buffer pool is counted against memory_mb (tape.hpp: pool_budget, pool_trim; issue backlog C6a). First the
// pool's rules on buffers of known size; then cc() on its three paths (closed-shell water, spin-orbital water, spin-blocked
// CH3) and mpn() (water MP4), all with (T) and density, def2-SVP: at the default memory_mb (the cap does not bite) and at
// memory_mb = what the call holds plus that run's pool peak, so the cap (half of what memory_mb leaves) is half the
// uncapped peak; Spill::Never keeps the blocks in memory. The pool's peak stays within its cap, and the energies agree
// to 1e-10 (the integral route may change with memory_mb, so not bit for bit; tolerance fixed before the run).
TEST_CASE("cc: the tape pool stays within memory_mb") {
  {
    const std::size_t n = tn::kPoolMin;
    const double b = 8.0 * double(n);
    {
      const tn::PoolScope scope(0, 0.0);
      tn::give(std::vector<double>(n));
      CHECK(tn::pool_stats().bytes == 0);  // cap 0 until pool_budget
      tn::pool_budget(10 * b, 4 * b);      // half of 6 buffers
      CHECK(tn::pool_stats().cap == 3 * b);
      for (int k = 0; k < 5; ++k) tn::give(std::vector<double>(n));
      CHECK(tn::pool_stats().bytes == 3 * b);  // the other two freed
      const std::vector<double> x = tn::take(n);
      CHECK(tn::pool_stats().bytes == 2 * b);
      {
        const tn::PoolScope inner(0, 1.5 * b);  // a nested scope lowers the cap (and frees what is over it)
        CHECK(tn::pool_stats().cap == 1.5 * b);
        CHECK(tn::pool_stats().bytes == b);
      }
      CHECK(tn::pool_stats().cap == 3 * b);
      tn::pool_trim();
      CHECK(tn::pool_stats().bytes == 0);
    }
    const tn::PoolStats s = tn::pool_stats();
    CHECK(s.bytes == 0);
    CHECK(s.peak == 3 * b);
    CHECK(s.cap_min == 3 * b);

    // two calls on two threads whose scopes do not nest (A opens first, ends first): the pool's cap is the smaller of
    // the two budgets while both are open and B's own budget after A ended (a cap restored per scope gave no cap here)
    double both = 0, after_a = 0, bytes_b = 0;
    {
      std::optional<tn::PoolScope> a;
      a.emplace(0, 0.0);
      tn::pool_budget(10 * b, 4 * b);  // A: 3 buffers
      std::promise<void> b_budget, a_ended;
      std::thread t([&, a_gone = a_ended.get_future()]() mutable {
        const tn::PoolScope sb(0, 0.0);
        tn::pool_budget(20 * b, 4 * b);  // B: 8 buffers
        b_budget.set_value();
        a_gone.wait();
        after_a = tn::pool_stats().cap;
        for (int k = 0; k < 10; ++k) tn::give(std::vector<double>(n));
        bytes_b = tn::pool_stats().bytes;
      });
      b_budget.get_future().wait();
      both = tn::pool_stats().cap;
      a.reset();
      a_ended.set_value();
      t.join();
    }
    CHECK(both == 3 * b);
    CHECK(after_a == 8 * b);
    CHECK(bytes_b == 8 * b);
    CHECK(tn::pool_stats().bytes == 0);
  }

  struct Case {
    const char* name;
    bool uhf;
    int kind;  // 0 cc closed-shell, 1 cc spin-orbital, 2 mpn MP4
  };
  const Case cases[] = {{"water RHF CCSD(T), closed-shell", false, 0},
                        {"water RHF CCSD(T), spin orbitals", false, 1},
                        {"CH3 UHF CCSD(T), spin blocks", true, 0},
                        {"water RHF MP4", false, 2}};
  for (const Case& k : cases) {
    const Molecule mol = k.uhf ? methyl() : water();
    Options o = tight(k.uhf);
    o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    auto energy = [&] {
      if (k.kind == 2) return mpn(scf, hf, {.method = MPnMethod::MP4}).e_corr;
      const CCResult r = cc(scf, hf, {.conv_energy = 1e-13, .conv_residual = 1e-12, .spin_adapted = k.kind == 0});
      return r.e_ccsd_corr + r.e_triples;
    };
    const double e_free = energy();
    const tn::PoolStats free = tn::pool_stats();
    // twice, since with a small memory_mb cc() holds smaller forms of its integral blocks: held from the small run itself
    double e_capped = 0;
    tn::PoolStats capped = free;
    for (int pass = 0; pass < 2; ++pass) {
      const double held = scf.options().memory_mb * 1048576.0 - 2 * capped.cap_min;  // pool_budget's held_bytes
      scf.options().memory_mb = (held + free.peak) / 1048576.0;
      scf.options().spill = Spill::Never;
      e_capped = energy();
      capped = tn::pool_stats();
    }
    std::printf("cc PRINT tape pool, %s: default memory_mb peak %.2f MB (cap %.0f MB); memory_mb %.2f: peak %.2f MB, cap %.2f MB; "
                "energy diff %.2e\n", k.name, free.peak / 1048576.0, free.cap_min / 1048576.0, scf.options().memory_mb,
                capped.peak / 1048576.0, capped.cap_min / 1048576.0, e_capped - e_free);
    CHECK(free.peak > 0);
    CHECK(free.peak <= free.cap_min);
    CHECK(capped.cap_min > 0);
    CHECK(capped.cap_min < free.peak);
    CHECK(capped.peak <= capped.cap_min);
    CHECK(std::abs(e_capped - e_free) < 1e-10);
  }
}

// Tape passes (begin_plan / begin_pass, the CCSD amplitude iterations): a Forward pass computes the recorded values and
// gives every intermediate but the output back after its last read (nothing to differentiate: backward throws); a Lean
// pass keeps what backward reads and gives the same gradients; a pass that leaves its plan throws. Bit for bit: the
// same operations on the same numbers (a sum that takes over a term's buffer adds in the same order).
TEST_CASE("cc: a tape pass gives intermediates back after their last read and computes what recording computes") {
  unsigned sd = 777u;
  tn::Tape T;
  const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("aaaa", sd), false);
  const std::size_t base = T.v.size();
  int tau = -1;
  auto chain = [&] {
    tau = T.add({{T.ein("ia,jb->ijab", x, x), 0.5}, {y, 1}});
    const int z = T.add({{T.ein("abcd,ijcd->ijab", w, tau), 0.5}, {T.perm("ijab->jiba", tau), -2}, {y, 0.25}});
    const int u = T.add({{y, 2}, {T.perm("ijab->ijba", z), 1}});  // the second term's buffer taken over
    return T.add({{T.ein("ijab,ijab->", z, tau), 1}, {T.ein("ia,ia->", T.ein("ijab,jb->ia", u, x), x), 3}});
  };
  const int f = chain();
  const double f0 = T.v[f].d[0];
  T.backward(f);
  const tn::Tensor gx = T.g[x], gy = T.g[y];
  T.reset(base);
  T.begin_plan();
  const int fp = chain();
  T.end_plan({fp});
  CHECK(T.v.size() == base);
  T.begin_pass(tn::Tape::Pass::Forward);
  CHECK(chain() == fp);
  T.end_pass();
  CHECK(T.v[fp].d[0] == f0);
  std::size_t held = 0;
  for (std::size_t k = base; k < T.v.size(); ++k) held += !T.v[k].d.empty();
  CHECK(held == 1);  // the output only
  CHECK(T.pass_peak_bytes() > 0);
  CHECK_THROWS_AS(T.backward(fp), std::logic_error);
  T.reset(base);
  T.begin_pass(tn::Tape::Pass::Lean);
  chain();
  T.end_pass();
  CHECK(T.v[fp].d[0] == f0);
  CHECK_FALSE(T.v[tau].d.empty());  // backward reads it (z . tau)
  T.backward(fp);
  CHECK(max_diff(T.g[x], gx) == 0.0);
  CHECK(max_diff(T.g[y], gy) == 0.0);
  CHECK(T.planned_peak_bytes(tn::Tape::Pass::Lean) >= T.pass_peak_bytes());  // a bound (a taken-over buffer counted twice)
  T.reset(base);
  T.begin_pass(tn::Tape::Pass::Forward);
  chain();
  CHECK(T.planned_peak_bytes(tn::Tape::Pass::Forward) >= T.pass_peak_bytes());
  CHECK_THROWS_AS(T.ein("ia,ia->", x, x), std::logic_error);  // not in the plan
  T.reset(base);
  T.begin_pass(tn::Tape::Pass::Forward);
  T.ein("ia,jb->ijab", x, x);  // the pass stops early
  CHECK_THROWS_AS(T.end_pass(), std::logic_error);
  T.reset(base);
  CHECK_THROWS_AS(T.begin_pass(tn::Tape::Pass::Record), std::logic_error);
}

// The amplitude iterations as passes (intermediates given back after their last read; recorded only when Lambda
// follows) against every intermediate recorded and kept (tn::keep_pass_values): water RHF with the blocks in memory
// and with (ia|bc) streamed from disk (memory_mb 2.8, as "cc: ovvv on disk ..."), OH UHF with a frozen core; CCSD,
// (T) and density. The same operations on the same numbers: bit for bit expected, 1e-12 allowed (fixed before the run).
TEST_CASE("cc: amplitudes without recording equal the recorded iterations (energy, density; closed and open shell)") {
  struct KeepPassValues {
    KeepPassValues() { tn::keep_pass_values = true; }
    ~KeepPassValues() { tn::keep_pass_values = false; }
  };
  const Molecule water = read_xyz(std::string(DUSK_TEST_DIR) + "/ref/geom/water.xyz", 0, 1);
  const Molecule oh = make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2);
  struct Case {
    const char* label;
    const Molecule* mol;
    bool uhf;
    double memory_mb;  // 0: default
    int frozen;
  };
  for (const Case& k : {Case{"water RHF", &water, false, 0, 0}, Case{"water RHF, ovvv on disk", &water, false, 2.8, 0},
                        Case{"OH UHF, 1 frozen", &oh, true, 0, 1}}) {
    const auto basis = load_basis(*k.mol, "def2-svp");
    Options o = tight(k.uhf);
    o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
    SCF scf(*k.mol, basis, o);
    const Result hf = scf.run();
    REQUIRE(hf.converged);
    if (k.memory_mb > 0) {
      scf.options().memory_mb = k.memory_mb;
      scf.options().scratch_dir = temp_dir().string();  // not the working directory: tests run in parallel there
      const std::size_t no = static_cast<std::size_t>(hf.wfn.nalpha), nv = hf.wfn.nmo - no;
      REQUIRE(ccdetail::ccsd_ovvv_on_disk(no, nv, scf.options()));
    }
    const CCOptions co{.frozen_core = k.frozen, .triples = true, .density = true};
    const CCResult a = cc(scf, hf, co);
    CCResult b;
    {
      KeepPassValues on;
      b = cc(scf, hf, co);
    }
    double dd = 0;
    for (int s = 0; s < 2; ++s)
      for (std::size_t i = 0; i < a.D[s].size(); ++i) dd = std::max(dd, std::abs(a.D[s].a[i] - b.D[s].a[i]));
    std::printf("cc PRINT passes vs recorded iterations, %s def2-svp: E_CCSD,c diff %.2e, E_(T) diff %.2e, density max diff %.2e, "
                "iterations %d/%d, Lambda %d/%d\n", k.label, a.e_ccsd_corr - b.e_ccsd_corr, a.e_triples - b.e_triples, dd,
                a.iterations, b.iterations, a.iterations_lambda, b.iterations_lambda);
    CHECK(a.iterations == b.iterations);
    CHECK(std::abs(a.e_ccsd_corr - b.e_ccsd_corr) <= 1e-12);
    CHECK(std::abs(a.e_triples - b.e_triples) <= 1e-12);
    CHECK(dd <= 1e-12);
    // without density the iterations are not recorded at all: the same energies
    CCOptions ce = co;
    ce.density = false;
    const CCResult e = cc(scf, hf, ce);
    CHECK(std::abs(e.e_ccsd_corr - b.e_ccsd_corr) <= 1e-12);
    CHECK(std::abs(e.e_triples - b.e_triples) <= 1e-12);
  }
}

// Buffer take-over in a pass (V2 review): a sum takes over a term's buffer only at that term's last read in the pass.
// A term read by two sums, by a sum and a later contraction, twice in one sum, or kept for a backward step keeps its
// value for every read: Forward and Lean passes equal recording bit for bit (values and gradients). A value a backward
// step reads that the plan did not keep (here: nograd of w switched off after the pass) makes backward throw instead of
// reading an empty buffer, also when a sum took that value's buffer over.
TEST_CASE("cc: a tape pass takes over a sum term's buffer only at its last read; backward refuses a taken-over value") {
  unsigned sd = 4242u;
  tn::Tape T;
  const int x = T.leaf(random_tensor("ia", sd)), y = T.leaf(random_tensor("iiaa", sd)), w = T.leaf(random_tensor("iiaa", sd), false);
  const std::size_t base = T.v.size();
  int s5 = -1;
  auto chain = [&] {
    const int a = T.ein("ia,jb->ijab", x, x);
    const int s1 = T.add({{a, 1}, {y, 0.5}});            // a is read again by s2: copied, not taken over
    const int s2 = T.add({{a, 2}, {s1, 0.25}});          // a's last read: taken over; s1 is read again by b
    const int b = T.ein("ijab,jb->ia", s1, x);           // s1's last read is a contraction
    const int c = T.perm("ijab->jiba", y, 0.5);
    const int s3 = T.add({{c, 1}, {c, -0.5}});           // c twice in one sum: its first term is not its last read
    const int e = T.ein("ia,jb->ijab", b, x);
    const int s4 = T.add({{e, 0.5}, {s3, 4}});           // e read again below; s3's last read, powers of two: its buffer
    s5 = T.add({{e, 0.3}, {s4, 1}, {e, 0.7}});           // e twice; s4's last read, 0.3 not a power of two: copied
    const int d1 = T.ein("ijab,ijab->", s2, w);          // w has no gradient: s2 is not kept for a backward step
    const int s6 = T.add({{s2, 1}, {s5, -1}});           // s2's last read: taken over; s5 is read again (and kept)
    return T.add({{d1, 1}, {T.ein("ijab,ijab->", s6, s6), 0.5}, {T.ein("ijab,ijab->", s5, y), 1}});
  };
  const int f = chain();
  const double f0 = T.v[f].d[0];
  const tn::Tensor v5 = T.v[s5];
  T.backward(f);
  const tn::Tensor gx = T.g[x], gy = T.g[y];
  T.reset(base);
  T.begin_plan();
  const int fp = chain();
  T.end_plan({fp});
  for (const tn::Tape::Pass mode : {tn::Tape::Pass::Forward, tn::Tape::Pass::Lean}) {
    CAPTURE(int(mode));
    T.reset(base);
    T.begin_pass(mode);
    CHECK(chain() == fp);
    T.end_pass();
    CHECK(T.v[fp].d[0] == f0);
    CHECK(T.planned_peak_bytes(mode) >= T.pass_peak_bytes());
  }
  // Lean: the kept values and the gradients are those of recording
  CHECK(max_diff(T.v[s5], v5) == 0.0);
  T.backward(fp);
  CHECK(max_diff(T.g[x], gx) == 0.0);
  CHECK(max_diff(T.g[y], gy) == 0.0);
  // a backward step that reads a value the plan gave back (s2: its buffer went to s6) throws
  T.reset(base);
  T.begin_pass(tn::Tape::Pass::Lean);
  chain();
  T.end_pass();
  T.nograd[w] = 0;
  CHECK_THROWS_AS(T.backward(fp), std::logic_error);
  T.nograd[w] = 1;
  T.reset(base);
}

TEST_CASE("cc: permute_add, the streamed sums and the fused gradient adds equal permuted copies added, bit for bit (all orders of a 4-index tensor)") {
  unsigned seed = 4242u;
  auto fill = [&seed](tn::Tensor& t) {
    for (double& x : t.d) seed = seed * 1664525u + 1013904223u, x = (seed >> 8) / 16777216.0 - 0.5;
  };
  // every order of a 4-index tensor: C + permute(A) against permute_add, whole and into the rows 1.. of each axis of a
  // tensor one row longer on that axis
  std::string to = "abij";
  int orders = 0;
  do {
    const tn::Tensor A = random_tensor("aibj", seed), C0 = random_tensor(to, seed);
    tn::Tensor fused = C0, ref = C0;
    tn::permute_add(A, "aibj", to, fused);
    tn::axpy(1.0, tn::permute(A, "aibj", to).d, ref.d);
    CHECK(fused.d == ref.d);
    for (std::size_t axis = 0; axis < 4; ++axis) {
      std::vector<std::size_t> bd = C0.dim;
      bd[axis] += 1;
      tn::Tensor big = tn::make(bd);
      fill(big);
      tn::Tensor f2 = big, r2 = big;
      tn::permute_add_axis(f2, axis, 1, A, "aibj", to);
      tn::add_axis(r2, axis, 1, tn::permute(A, "aibj", to));
      CHECK(f2.d == r2.d);
    }
    ++orders;
  } while (std::next_permutation(to.begin(), to.end()));
  CHECK(orders == 24);

  // streamed contractions (integrals on disk) against the per-batch einsum added into the output as before: the
  // streamed label summed (the product order kept across batches) or in the output (added into its rows); uneven batches
  for (const char* spec : {"kdac,kaij->ijcd", "kdac,ikcd->ia", "kdac,akci->id", "kdac,ia->ikcd", "iacb,jc->ijab", "kcad,id->akic"}) {
    const std::string s = spec, sa = s.substr(0, s.find(',')), sb = s.substr(s.find(',') + 1, s.find("->") - s.find(',') - 1);
    const std::string sc = s.substr(s.find("->") + 2);
    const tn::Tensor Cfull = random_tensor(sa, seed), X = random_tensor(sb, seed);
    for (std::size_t batch : {1u, 2u, 3u}) {
      tn::Streamed S;
      S.dim = Cfull.dim, S.batch = batch;
      S.slices = [&Cfull](std::size_t k0, std::size_t nk) { return tn::slice_axis(Cfull, 0, k0, nk); };
      const tn::Tensor fast = tn::streamed_einsum(s, S, X);
      tn::Tensor ref = tn::streamed_out(s, S.dim, X);
      const std::size_t xa = sb.find(s[0]), oa = sc.find(s[0]);
      for (std::size_t k0 = 0; k0 < S.dim[0]; k0 += batch) {
        const std::size_t nk = std::min(batch, S.dim[0] - k0);
        const tn::Tensor Ck = tn::slice_axis(Cfull, 0, k0, nk);
        const tn::Tensor Xk = xa != std::string::npos ? tn::slice_axis(X, xa, k0, nk) : X;
        const tn::Tensor part = tn::einsum(s, Ck, &Xk, 1.0);
        if (oa == std::string::npos) tn::axpy(1.0, part.d, ref.d);
        else tn::add_axis(ref, oa, k0, part);
      }
      INFO(s << " batch " << batch);
      CHECK(fast.dim == ref.dim);
      CHECK(fast.d == ref.d);
    }
  }

  // a gradient with two contributions whose products are not in the variable's order: the second is permuted straight
  // into the first (Tape::acc_einsum), against einsum + axpy. x [x1], z1 = x (x) Y1, z2 = x (x) Y2, f = (z1 + z2) . W
  for (const auto& [x1, y1, y2] : std::vector<std::array<std::string, 3>>{
           {"kica", "kjcb", "jkbc"}, {"ikac", "kjcb", "kcjb"}, {"cika", "ckjb", "kjcb"}}) {
    unsigned sd = 99u;
    tn::Tape T;
    const int x = T.leaf(random_tensor(x1, sd));
    const tn::Tensor Y1 = random_tensor(y1, sd), Y2 = random_tensor(y2, sd), W = random_tensor("ijab", sd);
    const int y1v = T.leaf(Y1, false), y2v = T.leaf(Y2, false), w = T.leaf(W, false);
    const int z1 = T.ein(x1 + "," + y1 + "->ijab", x, y1v), z2 = T.ein(x1 + "," + y2 + "->ijab", x, y2v);
    const int f = T.ein("ijab,ijab->", T.add({{z1, 1}, {z2, 1}}), w);
    T.backward(f);
    // backward runs z2's step first (it starts g[x]), then z1's (added into it); both read g = W
    tn::Tensor ref = tn::einsum("ijab," + y2 + "->" + x1, W, &Y2, 1.0);
    tn::axpy(1.0, tn::einsum("ijab," + y1 + "->" + x1, W, &Y1, 1.0).d, ref.d);
    INFO(x1 << "," << y1 << " + " << x1 << "," << y2);
    CHECK(T.g[x].dim == ref.dim);
    CHECK(T.g[x].d == ref.d);
  }
}

TEST_CASE("cc: einsum through strided dgemm loops equals the permuted-copy path to 1e-14 (all 4-index orders)") {
  // every order of the 4-index operand of the contraction shapes the CC tape copies into dgemm order (an o v^3
  // integral against singles and doubles, a doubles amplitude against an o^2 v^2 integral), forced through the loop
  // plans (strided_gemm 2: blocks or summed chunks in parallel; 3: one dgemm after the other) and against the one-dgemm
  // path with permuted copies (strided_gemm 0)
  struct Restore {
    ~Restore() { tn::strided_gemm = 1; }
  } restore;
  {
    std::lock_guard<std::mutex> lk(tn::detail::plan_mutex());
    tn::detail::plan_cache().clear();
  }
  const char* shapes[][3] = {{"kdac", "id", "akci"},   {"kdac", "ijcd", "kaij"}, {"kdac", "ikcd", "ia"},
                             {"kdac", "akci", "id"},   {"kdac", "kaij", "ijcd"}, {"kdac", "ia", "ikcd"},
                             {"ilad", "ldkc", "akic"}, {"kjac", "bkci", "ijab"}, {"ijab", "kjcb", "akic"}};
  unsigned seed = 4242u;
  double worst = 0;
  std::size_t total = 0;
  for (const auto& sh : shapes) {
    std::string perm = sh[0];
    std::sort(perm.begin(), perm.end());
    do {
      const std::string s = perm + "," + sh[1] + "->" + sh[2];
      tn::Tensor A = random_tensor(perm, seed), B = random_tensor(sh[1], seed);
      for (double& x : A.d) x *= 1.2345678901234567;  // full mantissas: the products and sums round
      for (double& x : B.d) x *= 0.7071067811865476;
      tn::strided_gemm = 0;
      const tn::Tensor ref = tn::einsum(s, A, &B, -0.5), refT = tn::einsum(std::string(sh[1]) + "," + perm + "->" + sh[2], B, &A, 1.5);
      for (int how : {2, 3}) {
        tn::strided_gemm = how;
        const tn::Tensor got = tn::einsum(s, A, &B, -0.5), gotT = tn::einsum(std::string(sh[1]) + "," + perm + "->" + sh[2], B, &A, 1.5);
        auto scale = [](const tn::Tensor& t) {
          double x = 1;
          for (double y : t.d) x = std::max(x, std::abs(y));
          return x;
        };
        const double d = std::max(max_diff(got, ref) / scale(ref), max_diff(gotT, refT) / scale(refT));
        INFO(s << " strided_gemm " << how << ": " << d);
        CHECK(d < 1e-14);  // relative to the largest element (at least 1)
        worst = std::max(worst, d);
      }
      total += 2;
    } while (std::next_permutation(perm.begin(), perm.end()));
  }
  // the loop plans were taken: count them by mode
  std::size_t used[3] = {0, 0, 0};
  {
    std::lock_guard<std::mutex> lk(tn::detail::plan_mutex());
    for (const auto& [key, p] : tn::detail::plan_cache())
      if (p.use) ++used[p.mode];
  }
  CHECK(used[0] > 20);
  CHECK(used[1] > 20);
  CHECK(used[2] > 5);
  std::printf("cc PRINT strided dgemm loops: %zu contractions, loop plans by mode %zu/%zu/%zu, largest difference %.2e\n", total,
              used[0], used[1], used[2], worst);
}

namespace {
// a tensor with the given extent of each label and random entries with full mantissas
tn::Tensor random_extents(const std::string& labels, std::size_t (*ext)(char), unsigned& seed) {
  std::vector<std::size_t> dim;
  for (char ch : labels) dim.push_back(ext(ch));
  tn::Tensor t = tn::make(dim);
  for (double& x : t.d) {
    seed = seed * 1664525u + 1013904223u;
    x = ((seed >> 8) / 16777216.0 - 0.5) * 1.2345678901234567;
  }
  return t;
}
std::size_t plans_used(int mode) {
  std::lock_guard<std::mutex> lk(tn::detail::plan_mutex());
  std::size_t n = 0;
  for (const auto& [key, p] : tn::detail::plan_cache())
    if (p.use && (mode < 0 || p.mode == mode)) ++n;
  return n;
}
}  // namespace

TEST_CASE("cc: strided dgemm loops over labels of extent 1 and odd extents equal the permuted-copy path to 1e-14") {
  // leading dimensions of strided views where a row or column run is empty or of extent 1 (lda >= max(1, columns)),
  // loop labels of extent 1, odd extents; forced loop plans (strided_gemm 2, 3) against the one-dgemm path (0)
  struct Restore {
    ~Restore() { tn::strided_gemm = 1; }
  } restore;
  {
    std::lock_guard<std::mutex> lk(tn::detail::plan_mutex());
    tn::detail::plan_cache().clear();
  }
  std::size_t (*sets[])(char) = {
      [](char) -> std::size_t { return 1; },                                         // every extent 1
      [](char ch) -> std::size_t { return ch >= 'i' ? 1 : 7; },                      // one occupied orbital
      [](char ch) -> std::size_t { return ch >= 'i' ? 5 : 1; },                      // one virtual orbital
      [](char ch) -> std::size_t {  // mixed: a b c d = 1 3 9 1, i j k l = 7 1 5 3
        static const std::size_t e[8] = {1, 3, 9, 1, 7, 1, 5, 3};
        return e[ch >= 'i' ? 4 + (ch - 'i') : ch - 'a'];
      },
      [](char ch) -> std::size_t {  // mixed: a b c d = 13 1 3 11, i j k l = 1 2 1 7
        static const std::size_t e[8] = {13, 1, 3, 11, 1, 2, 1, 7};
        return e[ch >= 'i' ? 4 + (ch - 'i') : ch - 'a'];
      }};
  const char* shapes[][3] = {{"kdac", "id", "akci"}, {"kdac", "ijcd", "kaij"}, {"kdac", "ikcd", "ia"},
                             {"kdac", "akci", "id"}, {"ilad", "ldkc", "akic"}, {"ijab", "kjcb", "akic"}};
  unsigned seed = 777u;
  double worst = 0;
  for (auto ext : sets)
    for (const auto& sh : shapes) {
      std::string perm = sh[0];
      std::sort(perm.begin(), perm.end());
      do {
        const std::string s = perm + "," + sh[1] + "->" + sh[2];
        const tn::Tensor A = random_extents(perm, ext, seed), B = random_extents(sh[1], ext, seed);
        tn::strided_gemm = 0;
        const tn::Tensor ref = tn::einsum(s, A, &B, -0.5);
        for (int how : {2, 3}) {
          tn::strided_gemm = how;
          const tn::Tensor got = tn::einsum(s, A, &B, -0.5);
          double scale = 1;
          for (double y : ref.d) scale = std::max(scale, std::abs(y));
          const double d = max_diff(got, ref) / scale;
          INFO(s << " extents " << A.dim[0] << "," << A.dim[1] << "," << A.dim[2] << "," << A.dim[3] << " strided_gemm " << how << ": " << d);
          CHECK(d < 1e-14);
          worst = std::max(worst, d);
        }
      } while (std::next_permutation(perm.begin(), perm.end()));
    }
  CHECK(plans_used(-1) > 20);
  std::printf("cc PRINT strided dgemm loops, extents 1 and odd: %zu loop plans, largest difference %.2e\n", plans_used(-1), worst);
}

#if defined(DUSK_OPENBLAS_CALLBACK)
TEST_CASE("cc: strided dgemm loops make no threaded OpenBLAS call from inside their OpenMP regions (config B)") {
  // the blocks (mode 1) and chunks (mode 2) of a loop run their dgemms on one thread each; OpenBLAS's count is global and
  // must be 1 before the region, else each dgemm above its threading threshold (m n k > 262144) is threaded on its own
  // std::threads, one call at a time (blas::detail::openblas_jobs_on_openmp). o 10, v 40: dgemms of 40 x 100 x 1600.
  struct Restore {
    ~Restore() { tn::strided_gemm = 1; }
  } restore;
  {
    std::lock_guard<std::mutex> lk(tn::detail::plan_mutex());
    tn::detail::plan_cache().clear();
  }
  auto ext = [](char ch) -> std::size_t { return ch >= 'i' ? 10 : 40; };
  blas::ThreadScope four(4);
  unsigned seed = 99u;
  const long before = blas::detail::nested_calls.load();
  double worst = 0;
  for (const char* sh : {"kdac,ijcd->kaij", "kdac,id->akci", "kdac,akci->id"}) {
    const std::string s = sh, sa = s.substr(0, 4), sb = s.substr(5, s.find("->") - 5);
    std::string perm = sa;
    std::sort(perm.begin(), perm.end());
    do {
      const std::string sp = perm + "," + sb + s.substr(s.find("->"));
      const tn::Tensor A = random_extents(perm, ext, seed), B = random_extents(sb, ext, seed);
      tn::strided_gemm = 0;
      const tn::Tensor ref = tn::einsum(sp, A, &B, 1.0);
      tn::strided_gemm = 2;
      const tn::Tensor got = tn::einsum(sp, A, &B, 1.0);
      double scale = 1;
      for (double y : ref.d) scale = std::max(scale, std::abs(y));
      worst = std::max(worst, max_diff(got, ref) / scale);
    } while (std::next_permutation(perm.begin(), perm.end()));
  }
  MESSAGE("threaded OpenBLAS calls from inside a parallel region: ", blas::detail::nested_calls.load() - before, ", loop plans in parallel ",
          plans_used(1) + plans_used(2));
  CHECK(plans_used(1) > 5);
  CHECK(blas::detail::nested_calls.load() == before);
  CHECK(worst < 1e-13);
}
#endif
