#include "guess/sad.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>

#include <omp.h>

#include <bite/ecp.hpp>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "integrals/jk.hpp"

namespace dusk {
namespace {

// electrons per subshell, per l in order of n (the k-th entry of a channel is the k-th orbital of that l among the
// valence orbitals: with an ECP the core subshells are removed first)
std::array<std::vector<int>, 4> aufbau(int Z, int ncore) {
  if (Z < 1 || Z > 86) throw std::invalid_argument("SAD: occupations are tabulated for Z = 1..86 only");
  struct Sub { int n, l, e; };
  static constexpr int madelung[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {4, 0}, {3, 2}, {4, 1},
                                        {5, 0}, {4, 2}, {5, 1}, {6, 0}, {4, 3}, {5, 2}, {6, 1}};
  std::vector<Sub> cfg;
  int left = Z;
  for (auto [n, l] : madelung) {
    const int e = std::min(left, 2 * (2 * l + 1));
    if (e == 0) break;
    cfg.push_back({n, l, e});
    left -= e;
  }
  // ground-state exceptions (n, l, electrons) that replace the Madelung occupation of that subshell
  static const std::map<int, std::vector<Sub>> exceptions = {
      {24, {{4, 0, 1}, {3, 2, 5}}},  {29, {{4, 0, 1}, {3, 2, 10}}}, {41, {{5, 0, 1}, {4, 2, 4}}},
      {42, {{5, 0, 1}, {4, 2, 5}}},  {44, {{5, 0, 1}, {4, 2, 7}}},  {45, {{5, 0, 1}, {4, 2, 8}}},
      {46, {{5, 0, 0}, {4, 2, 10}}}, {47, {{5, 0, 1}, {4, 2, 10}}}, {57, {{4, 3, 0}, {5, 2, 1}}},
      {58, {{4, 3, 1}, {5, 2, 1}}},  {64, {{4, 3, 7}, {5, 2, 1}}},  {78, {{6, 0, 1}, {5, 2, 9}}},
      {79, {{6, 0, 1}, {5, 2, 10}}}};
  if (auto it = exceptions.find(Z); it != exceptions.end())
    for (const Sub& x : it->second) {
      auto s = std::find_if(cfg.begin(), cfg.end(), [&](const Sub& c) { return c.n == x.n && c.l == x.l; });
      if (s != cfg.end()) s->e = x.e;
      else cfg.push_back(x);
    }
  int total = 0;
  for (const Sub& s : cfg) total += s.e;
  if (total != Z) throw std::logic_error("SAD: occupation table does not add up to Z");
  // core: subshells completed in this order until ncore electrons are removed
  static constexpr int core_order[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {3, 2}, {4, 0},
                                          {4, 1}, {4, 2}, {4, 3}, {5, 0}, {5, 1}, {5, 2}, {5, 3}};
  int removed = 0;
  for (auto [n, l] : core_order) {
    if (removed == ncore) break;
    auto s = std::find_if(cfg.begin(), cfg.end(), [&](const Sub& c) { return c.n == n && c.l == l; });
    if (s == cfg.end() || s->e != 2 * (2 * l + 1)) throw std::invalid_argument("SAD: ncore does not match filled core shells of this element");
    removed += s->e;
    s->e = 0;
  }
  if (removed != ncore) throw std::invalid_argument("SAD: ncore is not a sum of filled shells (1s2s2p3s3p3d4s4p4d4f...)");
  std::array<std::vector<int>, 4> occ;
  for (const Sub& s : cfg)
    if (s.e > 0) occ[s.l].push_back(s.e);
  return occ;
}

// Spin-polarised (Hund: alpha first), spherically averaged atomic SCF with fixed subshell occupations.
// `nucleus` carries z_eff; `ecp` (may be null) is this atom's potential, Z the true atomic number.
Matrix atomic_density(const bite::Basis& ab, const bite::PointCharge& nucleus, int Z, const bite::EcpCenter* ecp,
                      const Options& opt, bool* converged) {
  const std::size_t n = ab.nbf();
  const auto occ = aufbau(Z, ecp ? ecp->potential.ncore : 0);
  const auto one = one_electron(ab, std::span(&nucleus, 1), opt);
  Matrix H = one.T;
  la::axpy(H, 1.0, one.V);
  if (ecp) {
    bite::ExecOptions e;
    e.nthreads = opt.threads;
    Matrix U(n, n);
    U.a = bite::ecp(ab, std::span(ecp, 1), e);
    la::axpy(H, 1.0, U);
  }
  Options atom_opt = opt;
  // stored: the atomic SCF takes tens of damped iterations, integral-direct recomputed the ERIs in each (alanine
  // def2-TZVP: guess 4.7x faster, docs/performance.md); the integrals of one atom are a few MB
  atom_opt.jk = JKMethod::Stored;
  atom_opt.eri_file.clear();       // never the molecule's integral file
  atom_opt.spill = Spill::Never;   // over memory_mb: integral-direct, never a scratch file
  atom_opt.verbosity = 0;          // no "stored integrals need ..." line per atom kind for a guess the user did not set up
  auto jk = make_jk(ab, nullptr, atom_opt);

  // radial functions of each l: first AO index of (shell, contraction); AO of magnetic component m is base + m
  std::array<std::vector<std::size_t>, 4> base;
  for (std::size_t i = 0; i < ab.nshell(); ++i) {
    const auto sh = ab.shell(i);
    if (sh.l > 3) continue;
    for (int k = 0; k < sh.ncontr; ++k) base[sh.l].push_back(sh.offset + k * sh.nfunc_per_contr);
  }
  std::array<Matrix, 4> Xl;
  std::array<Matrix, 4> Sl;
  for (int l = 0; l < 4; ++l) {
    if (occ[l].empty()) continue;
    const std::size_t nl = base[l].size();
    Sl[l] = Matrix(nl, nl);
    for (std::size_t a = 0; a < nl; ++a)
      for (std::size_t b = 0; b < nl; ++b) Sl[l](a, b) = one.S(base[l][a], base[l][b]);
    Xl[l] = la::orthogonalizer(Sl[l], opt.linear_dependence);
  }

  auto new_density = [&](const std::vector<Matrix>& F) {
    std::vector<Matrix> D(2, Matrix(n, n));
    for (int s = 0; s < 2; ++s)
      for (int l = 0; l < 4; ++l) {
        if (occ[l].empty()) continue;
        const int nm = 2 * l + 1;
        const std::size_t nl = base[l].size();
        Matrix Fl(nl, nl);  // m-average: the density is spherical, so this only removes noise
        for (std::size_t a = 0; a < nl; ++a)
          for (std::size_t b = 0; b < nl; ++b)
            for (int m = 0; m < nm; ++m) Fl(a, b) += F[s](base[l][a] + m, base[l][b] + m) / nm;
        std::vector<double> eps;
        Matrix C;
        la::solve_fock(Fl, Xl[l], eps, C);
        if (occ[l].size() > C.cols) throw std::runtime_error("SAD: basis too small for the atomic configuration");
        for (std::size_t o = 0; o < occ[l].size(); ++o) {
          const int na = std::min(occ[l][o], nm), ne = s == 0 ? na : occ[l][o] - na;
          for (std::size_t a = 0; a < nl; ++a)
            for (std::size_t b = 0; b < nl; ++b)
              for (int m = 0; m < nm; ++m) D[s](base[l][a] + m, base[l][b] + m) += double(ne) / nm * C(a, o) * C(b, o);
        }
      }
    return D;
  };

  std::vector<Matrix> D = new_density({H, H});
  const std::vector<Matrix> D0 = D;
  bool done = false;
  for (int it = 0; it < 100 && !done; ++it) {
    std::vector<Matrix> J, K;
    jk->build(D, &J, &K);
    std::vector<Matrix> F(2, H);
    for (int s = 0; s < 2; ++s) la::axpy(F[s], 1.0, J[0]), la::axpy(F[s], 1.0, J[1]), la::axpy(F[s], -1.0, K[s]);
    std::vector<Matrix> Dn = new_density(F);
    double delta = 0;
    for (int s = 0; s < 2; ++s) {
      la::axpy(Dn[s], -1.0, D[s]);
      delta = std::max(delta, la::maxabs(Dn[s]));
      la::axpy(D[s], 0.5, Dn[s]);  // damping 0.5
    }
    done = delta < 1e-6;
  }
  *converged = done;
  // shortcut: only ECP atoms fall back (all-electron atoms keep returning the last iterate, as before); upgrade if a
  // non-converging all-electron atom shows up
  if (!done && ecp) D = D0;
  Matrix Dt = D[0];
  la::axpy(Dt, 1.0, D[1]);
  return Dt;
}

}  // namespace

Matrix sad_density(const Molecule& mol, const bite::Basis& basis, const Options& opt,
                   const std::vector<bite::EcpCenter>& ecp, std::vector<int>* fallback) {
  if (basis.angular() != bite::Angular::Spherical) throw std::invalid_argument("SAD needs a spherical basis");
  Matrix D(basis.nbf(), basis.nbf());
  // one atomic calculation per element, shell set and ECP: atoms of one element may carry different shells (a per-atom
  // basis, dusk::BasisInput::atoms) and the density block of one would not fit the other
  struct Atomic {
    Matrix D;
    bool failed;
  };
  std::map<std::vector<double>, Atomic> cache;
  struct Place {
    std::size_t first, count;
    Atomic* atomic;
  };
  std::vector<Place> place;
  struct Job {
    std::size_t atom;  // first atom of the kind
    Atomic* out;
    bite::Basis basis;
    const bite::EcpCenter* ecp;
  };
  std::vector<Job> todo;
  for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
    std::vector<bite::Shell> shells;
    std::size_t first = 0, count = 0;
    for (std::size_t i = 0; i < basis.nshell(); ++i)
      if (basis.input_shells()[i].atom == (int)a) {
        if (shells.empty()) first = basis.offset(i);
        shells.push_back(basis.input_shells()[i]);
        count += basis.shell(i).nfunc;
      }
    if (shells.empty()) throw std::runtime_error("SAD: basis shells carry no atom index");
    const int Z = mol.atoms[a].Z;
    const bite::EcpCenter* mine = nullptr;
    for (const auto& c : ecp)
      if (c.atom == (int)a) mine = &c;
    std::vector<double> key = {double(Z), double(shells.size())};
    for (const bite::Shell& s : shells) {
      key.insert(key.end(), {double(s.l), double(s.ncontr), double(s.exponents.size())});
      key.insert(key.end(), s.exponents.begin(), s.exponents.end());
      key.insert(key.end(), s.coefficients.begin(), s.coefficients.end());
    }
    if (mine) {
      const bite::EcpPotential& p = mine->potential;
      key.insert(key.end(), {double(p.ncore), double(p.lmax)});
      for (const auto& t : p.local) key.insert(key.end(), {double(t.power), t.exponent, t.coefficient});
      for (const auto& l : p.semilocal)
        for (const auto& t : l) key.insert(key.end(), {double(t.power), t.exponent, t.coefficient});
    }
    auto it = cache.find(key);
    if (it == cache.end()) {
      it = cache.emplace(std::move(key), Atomic{Matrix(), false}).first;
      todo.push_back({a, &it->second, bite::Basis(shells, basis.angular(), basis.normalization()), mine});
    }
    place.push_back({first, count, &it->second});
  }
  // the atoms of different kinds in parallel, each with one thread: a threaded atomic SCF (5-30 functions) spends its
  // time in thread start-up and barriers, the more so on a loaded machine
  const int workers = std::max(1, std::min<int>(opt.threads > 0 ? opt.threads : omp_get_max_threads(), (int)todo.size()));
  Options atom_opt = opt;
  atom_opt.threads = 1;
  // the molecule's J/K builder already holds its share of memory_mb when the guess runs (FockModel is built first), so
  // the atoms get a fixed 1/16 of it on top, split among the workers.
  // shortcut: fixed 1/16 instead of what the builder left over, upgrade if a heavy-atom guess must store its integrals
  // at a small memory_mb (over its share an atom only runs integral-direct, same density)
  atom_opt.memory_mb = opt.memory_mb / 16 / workers;
  OmpExceptions ex;
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
  for (std::ptrdiff_t t = 0; t < (std::ptrdiff_t)todo.size(); ++t)
    ex.run([&] {
      const int old = blas::set_num_threads_local(1);
      TimerTable discard;  // the atoms on the master thread would otherwise add stored_eri_setup etc. to the SCF's table
      const TimerScope scope(discard);
      Job& j = todo[t];
      bool ok = true;
      try {
        j.out->D = atomic_density(j.basis, {mol.z_eff(j.atom), mol.atoms[j.atom].position}, mol.atoms[j.atom].Z, j.ecp, atom_opt, &ok);
      } catch (...) {
        blas::set_num_threads_local(old);
        throw;
      }
      j.out->failed = !ok && j.ecp;
      blas::set_num_threads_local(old);
    });
  ex.rethrow();
  for (std::size_t a = 0; a < place.size(); ++a) {
    const Place& p = place[a];
    if (p.atomic->failed && fallback) fallback->push_back((int)a);
    for (std::size_t i = 0; i < p.count; ++i)
      for (std::size_t j = 0; j < p.count; ++j) D(p.first + i, p.first + j) = p.atomic->D(i, j);
  }
  return D;
}

}  // namespace dusk
