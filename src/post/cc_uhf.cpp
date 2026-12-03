// Spin-blocked CCSD, (T) and the unrelaxed CCSD density for an unrestricted reference.
//
// The equations are the spin-orbital ones of cc.cpp (Stanton, Gauss, Watts, Bartlett, J. Chem. Phys. 94, 4334 (1991),
// antisymmetrised integrals <pq||rs>), evaluated block by block: every tensor is kept as its non-zero spin blocks,
// named by the spins of its indices ("abab": alpha, beta, alpha, beta). `Blocks` below takes the chain of einsum
// calls of the spin-orbital residual and, for each block of the result that is asked for, sums the products of the
// operand blocks over the spins of the contracted indices. Two things keep the work near that of hand-written
// unrestricted equations:
//   - a tensor known to be antisymmetric in a pair of indices keeps only the blocks with (alpha, beta) order in that
//     pair; the other order is the permuted block with the opposite sign;
//   - a contracted pair that is antisymmetric in both operands is summed over (alpha, alpha), (beta, beta) and
//     2 x (alpha, beta).
// Stored: t1 (a, b), t2 (aaaa, bbbb, abab), the integral blocks per spin pattern (v^4: aaaa, bbbb, abab). The o^2 v^4
// ladder is three dgemm calls, one per t2 block.
// The products are recorded on the same tape as in cc.cpp (tape.hpp), so the Lambda equations and the density are
// again one reverse pass: L = E + sum lam_ia Omega_ia (both spins) + 1/4 sum lam_ijab Omega_ijab (aaaa, bbbb)
// + sum lam_iJaB Omega_iJaB (abab; it stands for the four mixed blocks of the spin-orbital sum).
// (T): the spin-orbital formula of cc.cpp for the spin classes aaa, bbb, aab, abb of (i, j, k) and (a, b, c); the
// nine equivalent placements of the odd spin and the orderings of the like-spin occupied indices become weights.
#include <omp.h>

#include <algorithm>
#include <array>
#include <optional>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"
#include "post/cc_internal.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {
namespace {

using tn::Tape;
using tn::Tensor;
using Vec = std::vector<double>;
using Pair = std::pair<int, double>;
using Pairs = std::vector<std::pair<int, int>>;  // index positions (p < q) in which a tensor is antisymmetric

// A leaf of the block expansion: the tape variables of its stored spin blocks.
struct LeafDef {
  int rank = 0;
  Pairs asym;
  std::map<std::string, int> block;
};

// Spin-orbital tensors as sets of spin blocks. ein/perm/add only note the operation; get(variable, spins) records on
// the tape what that block needs and returns its tape variable, or -1 for a block that is zero by spin.
class Blocks {
 public:
  explicit Blocks(Tape& tape) : T(tape) {}

  int leaf(const LeafDef& d) {
    Sym x;
    x.rank = d.rank, x.asym = d.asym, x.block = d.block;
    s.push_back(std::move(x));
    return static_cast<int>(s.size()) - 1;
  }
  int ein(const char* spec, int a, int b, double alpha = 1.0) {
    Sym x;
    x.kind = Sym::Ein, x.spec = spec, x.a = a, x.b = b, x.alpha = alpha;
    const auto arrow = x.spec.find("->"), comma = x.spec.find(',');
    x.sc = x.spec.substr(arrow + 2);
    x.sa = x.spec.substr(0, b < 0 ? arrow : comma);
    if (b >= 0) x.sb = x.spec.substr(comma + 1, arrow - comma - 1);
    x.rank = static_cast<int>(x.sc.size());
    // a pair of output indices that is an antisymmetric pair of one operand stays one
    for (int p = 0; p < x.rank; ++p)
      for (int q = p + 1; q < x.rank; ++q)
        if (pair_in(s[a], x.sa, x.sc[p], x.sc[q]) || (b >= 0 && pair_in(s[b], x.sb, x.sc[p], x.sc[q]))) x.asym.push_back({p, q});
    s.push_back(std::move(x));
    return static_cast<int>(s.size()) - 1;
  }
  int perm(const char* spec, int a) { return ein(spec, a, -1); }
  int add(std::initializer_list<Pair> terms) {
    Sym x;
    x.kind = Sym::Add, x.terms.assign(terms.begin(), terms.end());
    x.rank = s[x.terms[0].first].rank;
    for (const auto& pq : s[x.terms[0].first].asym) {  // antisymmetric where every term is
      bool all = true;
      for (const auto& t : x.terms) all = all && has(s[t.first].asym, pq.first, pq.second);
      if (all) x.asym.push_back(pq);
    }
    s.push_back(std::move(x));
    return static_cast<int>(s.size()) - 1;
  }
  /// States that variable v is antisymmetric in these index pairs, where the rules above cannot see it.
  void antisymmetric(int v, Pairs pairs) { s[v].asym = std::move(pairs); }

  int get(int v, const std::string& spins) {
    {
      const auto it = s[v].block.find(spins);
      if (it != s[v].block.end()) return it->second;
    }
    const int r = make(v, spins);
    s[v].block[spins] = r;
    return r;
  }

 private:
  struct Sym {
    enum Kind { Leaf, Ein, Add } kind = Leaf;
    int rank = 0;
    std::string spec, sa, sb, sc;  // Ein; b < 0: a permutation
    int a = -1, b = -1;
    double alpha = 1.0;
    std::vector<Pair> terms;  // Add
    Pairs asym;
    std::map<std::string, int> block;  // spins -> tape variable or -1 (stored blocks of a leaf; otherwise what get made)
  };
  Tape& T;
  std::vector<Sym> s;

  static bool has(const Pairs& l, int p, int q) {
    if (p > q) std::swap(p, q);
    return std::find(l.begin(), l.end(), std::make_pair(p, q)) != l.end();
  }
  static bool pair_in(const Sym& x, const std::string& labels, char c1, char c2) {
    const auto p = labels.find(c1), q = labels.find(c2);
    return p != std::string::npos && q != std::string::npos && has(x.asym, static_cast<int>(p), static_cast<int>(q));
  }

  int make(int v, const std::string& spins) {
    // the other order of an antisymmetric pair: minus the permuted block
    for (const auto& [p, q] : s[v].asym)
      if (spins[p] > spins[q]) {
        std::string c = spins;
        std::swap(c[p], c[q]);
        const int id = get(v, c);
        if (id < 0) return -1;
        const std::string from = std::string("pqrs").substr(0, s[v].rank);
        std::string to = from;
        std::swap(to[p], to[q]);
        return T.perm(from + "->" + to, id, -1.0);
      }
    const Sym::Kind kind = s[v].kind;
    if (kind == Sym::Leaf) return -1;
    if (kind == Sym::Add) {
      const std::vector<Pair> terms = s[v].terms;
      std::vector<Pair> list;
      for (const auto& [var, coef] : terms) {
        const int id = get(var, spins);
        if (id >= 0) list.push_back({id, coef});
      }
      if (list.empty()) return -1;
      if (list.size() == 1 && list[0].second == 1.0) return list[0].first;
      return T.sum(list);
    }
    const std::string spec = s[v].spec, sa = s[v].sa, sb = s[v].sb, sc = s[v].sc;
    const int a = s[v].a, b = s[v].b;
    const double alpha = s[v].alpha;
    auto spin_of_output = [&](char ch) { return spins[sc.find(ch)]; };
    if (b < 0) {
      std::string in(sa.size(), 'a');
      for (std::size_t k = 0; k < sa.size(); ++k) in[k] = spin_of_output(sa[k]);
      const int id = get(a, in);
      return id < 0 ? -1 : T.ein(spec, id, -1, alpha);
    }
    std::string contracted;
    for (char ch : sa)
      if (sc.find(ch) == std::string::npos) contracted += ch;
    // contracted pairs that are antisymmetric in both operands: their (beta, alpha) part equals the (alpha, beta) part
    std::vector<std::pair<std::size_t, std::size_t>> twice;
    for (std::size_t i = 0; i < contracted.size(); ++i)
      for (std::size_t j = i + 1; j < contracted.size(); ++j)
        if (pair_in(s[a], sa, contracted[i], contracted[j]) && pair_in(s[b], sb, contracted[i], contracted[j])) twice.push_back({i, j});
    std::vector<Pair> list;
    for (unsigned mask = 0; mask < (1u << contracted.size()); ++mask) {
      auto spin = [&](char ch) {
        const auto k = contracted.find(ch);
        return k == std::string::npos ? spin_of_output(ch) : ((mask >> k) & 1u) ? 'b' : 'a';
      };
      double f = alpha;
      bool skip = false;
      for (const auto& [i, j] : twice) {
        const char si = spin(contracted[i]), sj = spin(contracted[j]);
        if (si > sj) skip = true;
        else if (si != sj) f *= 2;
      }
      if (skip) continue;
      std::string pa(sa.size(), 'a'), pb(sb.size(), 'a');
      for (std::size_t k = 0; k < sa.size(); ++k) pa[k] = spin(sa[k]);
      for (std::size_t k = 0; k < sb.size(); ++k) pb[k] = spin(sb[k]);
      const int ia = get(a, pa);
      if (ia < 0) continue;
      const int ib = get(b, pb);
      if (ib < 0) continue;
      list.push_back({T.ein(spec, ia, ib, f), 1.0});
    }
    if (list.empty()) return -1;
    if (list.size() == 1) return list[0].first;
    return T.sum(list);
  }
};

enum Const { FOO, FVV, FOV, F1, OOVV, OOOV, OVVV, VOVV, VVVV, OVVO, OOVO, OVOV, VVVO, OVOO, OOOO, NCONST };
struct Res {
  int E, Om1, Om2;
};

// The spin-orbital residual of cc.cpp (the version without the v^4 intermediate), noted on `B`.
Res residual(Blocks& B, const int* c, int t1, int t2) {
  auto ei = [&](const char* s, int a, int b, double al = 1.0) { return B.ein(s, a, b, al); };
  auto pm = [&](const char* s, int a) { return B.perm(s, a); };
  auto ad = [&](std::initializer_list<Pair> l) { return B.add(l); };

  const int tta = [&] {
    const int tt = ei("ia,jb->ijab", t1, t1);
    return ad({{tt, 1}, {pm("ijab->ijba", tt), -1}});
  }();
  B.antisymmetric(tta, {{0, 1}, {2, 3}});  // t_ia t_jb - t_ib t_ja
  const int taut = ad({{t2, 1}, {tta, 0.5}}), tau = ad({{t2, 1}, {tta, 1}});

  const int Fae = ad({{c[FVV], 1}, {ei("me,ma->ae", c[FOV], t1), -0.5}, {ei("mf,mafe->ae", t1, c[OVVV]), 1},
                      {ei("mnaf,mnef->ae", taut, c[OOVV]), -0.5}});
  const int Fmi = ad({{c[FOO], 1}, {ei("ie,me->mi", t1, c[FOV]), 0.5}, {ei("ne,mnie->mi", t1, c[OOOV]), 1},
                      {ei("inef,mnef->mi", taut, c[OOVV]), 0.5}});
  const int Fme = ad({{c[FOV], 1}, {ei("nf,mnef->me", t1, c[OOVV]), 1}});
  const int Wmnij = [&] {
    const int X = ei("je,mnie->mnij", t1, c[OOOV]);
    return ad({{c[OOOO], 1}, {X, 1}, {pm("mnij->mnji", X), -1}, {ei("ijef,mnef->mnij", tau, c[OOVV]), 0.5}});
  }();
  const int ladder = [&] {
    const int N = ei("mb,amij->ijab", t1, ei("ijef,amef->amij", tau, c[VOVV]));
    return ad({{ei("ijef,abef->ijab", tau, c[VVVV]), 0.5}, {N, -0.5}, {pm("ijab->ijba", N), 0.5}});
  }();
  const int Wmbej = [&] {
    const int Z = ad({{ei("jf,nb->jnfb", t1, t1), 1}, {t2, 0.5}});
    return ad({{c[OVVO], 1}, {ei("jf,mbef->mbej", t1, c[OVVV]), 1}, {ei("nb,mnej->mbej", t1, c[OOVO]), -1},
               {ei("jnfb,mnef->mbej", Z, c[OOVV]), -1}});
  }();

  Res r;
  r.Om1 = ad({{c[F1], 1}, {ei("ie,ae->ia", t1, Fae), 1}, {ei("ma,mi->ia", t1, Fmi), -1}, {ei("imae,me->ia", t2, Fme), 1},
              {ei("nf,naif->ia", t1, c[OVOV]), -1}, {ei("imef,maef->ia", t2, c[OVVV]), -0.5},
              {ei("mnae,nmei->ia", t2, c[OOVO]), -0.5}});

  const int Fbe = ad({{Fae, 1}, {ei("mb,me->be", t1, Fme), -0.5}});
  const int Fmj = ad({{Fmi, 1}, {ei("je,me->mj", t1, Fme), 0.5}});
  const int A1 = ei("ijae,be->ijab", t2, Fbe), A2 = ei("imab,mj->ijab", t2, Fmj);
  const int U = ei("ie,mbej->ibmj", t1, c[OVVO]);
  const int B0 = ad({{ei("imae,mbej->ijab", t2, Wmbej), 1}, {ei("ma,ibmj->ijab", t1, U), -1}});
  const int B1 = ad({{B0, 1}, {pm("ijab->jiab", B0), -1}});
  const int B2 = ad({{B1, 1}, {pm("ijab->ijba", B1), -1}});
  const int C0 = ei("ie,abej->ijab", t1, c[VVVO]), D0 = ei("ma,mbij->ijab", t1, c[OVOO]);
  r.Om2 = ad({{c[OOVV], 1}, {A1, 1}, {pm("ijab->ijba", A1), -1}, {A2, -1}, {pm("ijab->jiab", A2), 1},
              {ei("mnab,mnij->ijab", tau, Wmnij), 0.5}, {ladder, 1}, {B2, 1},
              {C0, 1}, {pm("ijab->jiab", C0), -1}, {D0, -1}, {pm("ijab->ijba", D0), 1}});

  r.E = ad({{ei("ia,ia->", c[FOV], t1), 1}, {ei("ijab,ijab->", c[OOVV], t2), 0.25},
            {ei("jb,jb->", ei("ijab,ia->jb", c[OOVV], t1), t1), 0.5}});
  return r;
}

double max_abs(const Tensor& t) {
  double m = 0;
  for (double x : t.d) m = std::max(m, std::abs(x));
  return m;
}

int key(int s0, int s1, int s2, int s3) { return ((s0 * 2 + s1) * 2 + s2) * 2 + s3; }

// The blocks (T) reads, each stored so that a dgemm operand is contiguous. Index: key() of the spins in stored order.
struct TriplesBlocks {
  std::array<Tensor, 16> t2;    // [y][z][p][e] = t_yz^pe, all six spin patterns
  std::array<Tensor, 16> vovv;  // [x][e][q][r] = <e x||q r>
  std::array<Tensor, 16> ovoo;  // [y][z][p][m] = <m p||y z>
  std::array<Tensor, 16> oovv;  // [y][z][q][r] = <y z||q r>
};

// (T) for canonical orbitals, see cc.cpp:
//   E = 1/36 sum_ijkabc W (W + V) / D,  W = P(i/jk) P(a/bc) [ sum_e t_jk^ae <ei||bc> - sum_m t_im^bc <ma||jk> ],
//   V = P(i/jk) P(a/bc) t_i^a <jk||bc>,  P(i/jk) f(ijk) = f(ijk) - f(jik) - f(kji).
// Spin classes (spins of the three slots, the same for occupied and virtual): aaa and bbb over i < j < k (weight 6/36);
// aab over i < j and abb over j < k (weight 9 * 2 / 36: nine placements of the odd spin among ijk and abc).
double triples(const std::array<Tensor, 2>& t1, const TriplesBlocks& I, const std::array<Vec, 2>& eo, const std::array<Vec, 2>& ev,
               int threads) {
  const std::size_t o[2] = {eo[0].size(), eo[1].size()}, v[2] = {ev[0].size(), ev[1].size()};
  static const int cls[4][3] = {{0, 0, 0}, {1, 1, 1}, {0, 0, 1}, {0, 1, 1}};
  static const double weight[4] = {1.0 / 6, 1.0 / 6, 0.5, 0.5};
  struct Task {
    int c;
    std::size_t i[3];
  };
  std::vector<Task> tasks;
  for (int c = 0; c < 4; ++c) {
    const int* cs = cls[c];
    if (v[cs[0]] * v[cs[1]] * v[cs[2]] == 0) continue;
    for (std::size_t i = 0; i < o[cs[0]]; ++i)
      for (std::size_t j = (cs[0] == cs[1] ? i + 1 : 0); j < o[cs[1]]; ++j)
        for (std::size_t k = (cs[1] == cs[2] ? j + 1 : 0); k < o[cs[2]]; ++k) tasks.push_back({c, {i, j, k}});
  }
  const std::size_t vmax = std::max(v[0], v[1]), v3 = vmax * vmax * vmax;
  Vec et(tasks.size(), 0.0);  // per triple, summed in a fixed order afterwards
  OmpExceptions ex;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
#pragma omp parallel num_threads(nt)
  {
    const int saved = blas::set_num_threads_local(1);  // sequential BLAS inside our own parallel region
    Vec H, W, Wd;
    ex.run([&] { H.resize(v3), W.resize(v3), Wd.resize(v3); });
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t n = 0; n < (std::ptrdiff_t)tasks.size(); ++n)
      ex.run([&] {
        const int* cs = cls[tasks[n].c];
        const std::size_t* ix = tasks[n].i;
        const std::size_t V[3] = {v[cs[0]], v[cs[1]], v[cs[2]]};
        const std::size_t st[3] = {V[1] * V[2], V[2], 1}, size = V[0] * V[1] * V[2];
        std::fill(W.begin(), W.begin() + size, 0.0);
        std::fill(Wd.begin(), Wd.begin() + size, 0.0);
        static const int perm[3][3] = {{0, 1, 2}, {1, 0, 2}, {2, 1, 0}};
        static const double sgn[3] = {1.0, -1.0, -1.0};
        for (int P = 0; P < 3; ++P)
          for (int Q = 0; Q < 3; ++Q) {
            const int x = perm[P][0], y = perm[P][1], z = perm[P][2], p = perm[Q][0], q = perm[Q][1], r = perm[Q][2];
            const int sx = cs[x], sy = cs[y], sz = cs[z], sp = cs[p], sq = cs[q], sr = cs[r];
            const std::size_t vp = V[p], vq = V[q], vr = V[r], vqr = vq * vr;
            const std::size_t yz = ix[y] * o[sz] + ix[z];
            const double sign = sgn[P] * sgn[Q];
            bool any = false;
            // H[p][q][r] = sum_e t_yz^pe <e x||q r> - sum_m <m p||y z> t_xm^qr
            const int se = sy + sz - sp;
            if ((se == 0 || se == 1) && v[se] > 0) {
              const std::size_t ve = v[se];
              cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)vp, (int)vqr, (int)ve, 1.0,
                          &I.t2[key(sy, sz, sp, se)].d[yz * vp * ve], (int)ve, &I.vovv[key(sx, se, sq, sr)].d[ix[x] * ve * vqr], (int)vqr,
                          0.0, H.data(), (int)vqr);
              any = true;
            }
            const int sm = sq + sr - sx;
            if ((sm == 0 || sm == 1) && o[sm] > 0) {
              const std::size_t om = o[sm];
              cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)vp, (int)vqr, (int)om, -1.0,
                          &I.ovoo[key(sy, sz, sp, sm)].d[yz * vp * om], (int)om, &I.t2[key(sx, sm, sq, sr)].d[ix[x] * om * vqr], (int)vqr,
                          any ? 1.0 : 0.0, H.data(), (int)vqr);
              any = true;
            }
            if (any)
              for (std::size_t a = 0; a < vp; ++a)
                for (std::size_t b = 0; b < vq; ++b) {
                  const double* h = &H[(a * vq + b) * vr];
                  double* w = &W[a * st[p] + b * st[q]];
                  for (std::size_t c = 0; c < vr; ++c) w[c * st[r]] += sign * h[c];
                }
            if (sx == sp) {  // sign * t_x^p <y z||q r>
              const double* t = &t1[sx].d[ix[x] * vp];
              const double* g = &I.oovv[key(sy, sz, sq, sr)].d[yz * vqr];
              for (std::size_t a = 0; a < vp; ++a)
                for (std::size_t b = 0; b < vq; ++b) {
                  const double ta = sign * t[a];
                  double* w = &Wd[a * st[p] + b * st[q]];
                  for (std::size_t c = 0; c < vr; ++c) w[c * st[r]] += ta * g[b * vr + c];
                }
            }
          }
        const double dijk = eo[cs[0]][ix[0]] + eo[cs[1]][ix[1]] + eo[cs[2]][ix[2]];
        const Vec &e0 = ev[cs[0]], &e1 = ev[cs[1]], &e2 = ev[cs[2]];
        double e = 0;
        for (std::size_t a = 0; a < V[0]; ++a)
          for (std::size_t b = 0; b < V[1]; ++b) {
            const double dab = dijk - e0[a] - e1[b];
            const double *w = &W[(a * V[1] + b) * V[2]], *wd = &Wd[(a * V[1] + b) * V[2]];
            for (std::size_t c = 0; c < V[2]; ++c) e += w[c] * (w[c] + wd[c]) / (dab - e2[c]);
          }
        et[n] = weight[tasks[n].c] * e;
      });
    blas::set_num_threads_local(saved);
  }
  ex.rethrow();
  double e = 0;
  for (double x : et) e += x;
  return e;
}

}  // namespace

namespace ccdetail {
double ccsd_uhf_vvvv_budget(const std::size_t* no, const std::size_t* nv, const Options& opt) {
  // spin-orbital counts; the other blocks about 3 O V^3 / 2 + 3 O^2 V^2 / 4 + O^3 V, the working set about 30 O^2 V^2 / 4
  const double O = static_cast<double>(no[0] + no[1]), V = static_cast<double>(nv[0] + nv[1]);
  return opt.memory_mb * 1048576.0 - 8 * (1.5 * O * V * V * V + 0.75 * O * O * V * V + O * O * O * V) - 8 * 7.5 * O * O * V * V;
}
bool ccsd_uhf_ovvv_on_disk(const std::size_t* no, const std::size_t* nv, const Options& opt) {
  // the vvvv budget is memory_mb less these blocks and the rest: negative when they do not fit what the rest leaves
  return opt.spill != Spill::Never && ccsd_uhf_vvvv_budget(no, nv, opt) < 0;
}
}  // namespace ccdetail

CCResult cc_spin_blocked(SCF& scf, const Result& hf, const CCOptions& opt) {
  const Wavefunction& w = hf.wfn;
  const std::size_t n = w.nmo, nfc = static_cast<std::size_t>(opt.frozen_core);
  const std::size_t nocc[2] = {static_cast<std::size_t>(w.nalpha), static_cast<std::size_t>(w.nbeta)};
  const std::size_t no[2] = {nocc[0] - nfc, nocc[1] - nfc}, nv[2] = {n - nocc[0], n - nocc[1]};
  if (no[0] + no[1] == 0 || nv[0] + nv[1] == 0) throw std::invalid_argument("cc: no correlated electrons or no virtual orbitals");
  const Vec* eps[2] = {&w.eps[0], &w.eps[w.unrestricted ? 1 : 0]};
  std::array<Vec, 2> eo, ev;  // orbital energies of the active occupied and the virtual orbitals
  for (int s = 0; s < 2; ++s) {
    eo[s].assign(eps[s]->begin() + nfc, eps[s]->begin() + nocc[s]);
    ev[s].assign(eps[s]->begin() + nocc[s], eps[s]->end());
  }
  static const char* const kSpin1[2] = {"aa", "bb"};
  static const char* const kSpin2[3] = {"aaaa", "bbbb", "abab"};
  static const int kPair[3][2] = {{0, 0}, {1, 1}, {0, 1}};  // spins of (i, a) and (j, b) in the three t2 blocks

  Tape T;
  std::array<LeafDef, NCONST> defs;
  TriplesBlocks tb;
  bool ovvv_disk = false;  // ovvv, vovv and vvvo streamed from disk
  {
    Timer tm("cc_integrals");
    // the chemists' blocks with active occupied / virtual columns of the right spins straight from the AO tensor or
    // bite::mo_eri (MOSource), never all nmo^4 of the three spin pairs. Bytes of the blocks below (the AO route needs
    // three nbf^4 more): about the spin-orbital count (no + nv)^4 / 4 times two (direct and exchange term).
    const double nso = static_cast<double>(no[0] + no[1] + nv[0] + nv[1]);
    // main's route while it fits memory_mb: the three nmo^4 spin-pair blocks once (mo_integrals), the blocks cut from
    // them; else the blocks one by one (MOSource), which transforms the AO tensor once per block
    const double nb = static_cast<double>(scf.basis().nbf()), nn = static_cast<double>(n);
    const bool full_route = 8 * (3 * nb * nb * nb * nb + 3 * nn * nn * nn * nn) + 2.0 * nso * nso * nso * nso / 4 * sizeof(double) <=
                            scf.options().memory_mb * 1048576.0;
    std::optional<MOIntegrals> mo;
    if (full_route) mo = mo_integrals(scf.basis(), w, scf.options());
    const MOSource source(scf.basis(), scf.options(), mo ? 0.0 : 2.0 * nso * nso * nso * nso / 4 * sizeof(double), !mo);
    std::array<std::array<Matrix, 2>, 2> Cs;  // [spin][0 occupied, 1 virtual]
    for (int s = 0; s < 2; ++s) {
      const Matrix& C = w.C[w.unrestricted ? s : 0];
      for (int t = 0; t < 2; ++t) {
        const std::size_t c0 = t == 0 ? nfc : nocc[s], nc = t == 0 ? no[s] : nv[s];
        Cs[s][t] = Matrix(C.rows, nc);
        for (std::size_t r = 0; r < C.rows; ++r)
          for (std::size_t k = 0; k < nc; ++k) Cs[s][t](r, k) = C(r, c0 + k);
      }
    }
    // <pq||rs> = (pr|qs) [s_p = s_r, s_q = s_s] - (ps|qr) [s_p = s_s, s_q = s_r] for the given types (o, v) and spins
    auto block = [&](const char* types, const int* sp) {
      std::size_t dim[4];
      const Matrix* C[4];
      for (int k = 0; k < 4; ++k) dim[k] = types[k] == 'o' ? no[sp[k]] : nv[sp[k]], C[k] = &Cs[sp[k]][types[k] == 'o' ? 0 : 1];
      Tensor t = tn::make({dim[0], dim[1], dim[2], dim[3]});
      const bool direct = sp[0] == sp[2] && sp[1] == sp[3], exchange = sp[0] == sp[3] && sp[1] == sp[2];
      if (mo) {  // cut from the spin-pair blocks
        std::size_t off[4];
        for (int k = 0; k < 4; ++k) off[k] = types[k] == 'o' ? nfc : nocc[sp[k]];
        const std::size_t slab = dim[1] * dim[2] * dim[3];
#pragma omp parallel for schedule(static) if (t.d.size() >= 262144)
        for (std::ptrdiff_t pp = 0; pp < (std::ptrdiff_t)dim[0]; ++pp) {
          const std::size_t p = off[0] + (std::size_t)pp;
          double* out = t.d.data() + (std::size_t)pp * slab;
          for (std::size_t q = off[1]; q < off[1] + dim[1]; ++q)
            for (std::size_t r = off[2]; r < off[2] + dim[2]; ++r)
              for (std::size_t s = off[3]; s < off[3] + dim[3]; ++s) {
                double x = 0;
                if (direct) x += (*mo)(sp[0], sp[1], p, r, q, s);
                if (exchange) x -= (*mo)(sp[0], sp[1], p, s, q, r);
                *out++ = x;
              }
        }
        return t;
      }
      if (direct) {  // (pr|qs) as [p][r][q][s]
        Tensor g = tn::make({dim[0], dim[2], dim[1], dim[3]});
        g.d = source(*C[0], *C[2], *C[1], *C[3]);
        t = tn::permute(g, "prqs", "pqrs");
      }
      if (exchange) {  // (ps|qr) as [p][s][q][r]
        Tensor g = tn::make({dim[0], dim[3], dim[1], dim[2]});
        g.d = source(*C[0], *C[3], *C[1], *C[2]);
        const Tensor x = tn::permute(g, "psqr", "pqrs");
        for (std::size_t m = 0; m < t.d.size(); ++m) t.d[m] -= x.d[m];
      }
      return t;
    };
    for (int k : {FOO, FVV, FOV, F1}) {
      defs[k].rank = 2;
      for (int s = 0; s < 2; ++s) {
        Tensor f = tn::make({k == FVV ? nv[s] : no[s], k == FOO ? no[s] : nv[s]});
        if (k == FOO)
          for (std::size_t i = 0; i < no[s]; ++i) f.d[i * no[s] + i] = eo[s][i];
        if (k == FVV)
          for (std::size_t a = 0; a < nv[s]; ++a) f.d[a * nv[s] + a] = ev[s][a];
        defs[k].block[kSpin1[s]] = T.leaf(std::move(f));
      }
    }
    static const std::pair<Const, const char*> kTypes[] = {{OOVV, "oovv"}, {OOOV, "ooov"}, {OVVV, "ovvv"}, {VOVV, "vovv"},
                                                           {VVVV, "vvvv"}, {OVVO, "ovvo"}, {OOVO, "oovo"}, {OVOV, "ovov"},
                                                           {VVVO, "vvvo"}, {OVOO, "ovoo"}, {OOOO, "oooo"}};
    // On disk when they do not fit (per-block route only): <ab||cd> first, then also the three blocks with one occupied
    // index (ovvv, vovv, vvvo). Every spin block of such a constant that is not zero by spin is a streamed leaf
    // (Tape::stream_leaf), each slice of its first index made from the rows of (pr|qs) and (ps|qr) (MOBlock).
    const std::size_t nvs[2] = {nv[0], nv[1]};
    ovvv_disk = !mo && ccdetail::ccsd_uhf_ovvv_on_disk(no, nvs, scf.options());
    const double O = static_cast<double>(no[0] + no[1]), V = static_cast<double>(nv[0] + nv[1]);
    // read buffers: what the blocks on disk leave of memory_mb
    const double vb = ccdetail::ccsd_uhf_vvvv_budget(no, nvs, scf.options()) + (ovvv_disk ? 8 * 1.5 * O * V * V * V : 0.0);
    const bool vvvv_disk = !mo && scf.options().spill != Spill::Never &&
                           8.0 * (std::pow(nv[0], 4.0) + std::pow(nv[1], 4.0) + std::pow(nv[0] * nv[1], 2.0)) > vb;
    // each of the row blocks (4 for vvvv, 16 for the other three) gets an equal share of vb: in memory if it fits that
    // share, and its read buffer (which it keeps) of that share
    const double share = std::max(vb, 0.0) / ((vvvv_disk ? 4 : 0) + (ovvv_disk ? 16 : 0) + 1e-300);
    std::map<std::array<const Matrix*, 4>, std::shared_ptr<MOBlock>> rows;  // (C1 C2|C3 C4) -> its rows of C1
    auto rows_of = [&](const Matrix* C1, const Matrix* C2, const Matrix* C3, const Matrix* C4) {
      auto& p = rows[{C1, C2, C3, C4}];
      if (!p) p = std::make_shared<MOBlock>(scf.basis(), scf.options(), share / 2, *C1, *C2, *C3, *C4);
      return p;
    };
    auto streamed = [&](const char* types, const int* sp) {
      const bool direct = sp[0] == sp[2] && sp[1] == sp[3], exchange = sp[0] == sp[3] && sp[1] == sp[2];
      std::size_t dim[4];
      const Matrix* C[4];
      for (int k = 0; k < 4; ++k) dim[k] = types[k] == 'o' ? no[sp[k]] : nv[sp[k]], C[k] = &Cs[sp[k]][types[k] == 'o' ? 0 : 1];
      // direct: (pr|qs), rows [p][r][q][s]; exchange: (ps|qr), rows [p][s][q][r] (often the same block)
      const std::shared_ptr<MOBlock> Rd = direct ? rows_of(C[0], C[2], C[1], C[3]) : nullptr;
      const std::shared_ptr<MOBlock> Re = exchange ? rows_of(C[0], C[3], C[1], C[2]) : nullptr;
      tn::Streamed s;
      s.dim = {dim[0], dim[1], dim[2], dim[3]};
      s.batch = (Rd ? Rd : Re)->batch(share / 2);
      s.slices = [Rd, Re, d1 = dim[1], d2 = dim[2], d3 = dim[3]](std::size_t k0, std::size_t nk) {
        Tensor t = tn::make({nk, d1, d2, d3});
        // threaded over (a, q) (benchmark: these reorderings on one thread were most of t_tn_streamed)
        const std::ptrdiff_t aq = static_cast<std::ptrdiff_t>(nk * d1);
        if (Rd) {
          const double* r = Rd->rows_at(k0, nk);
#pragma omp parallel for schedule(static)
          for (std::ptrdiff_t m = 0; m < aq; ++m) {
            const std::size_t a = static_cast<std::size_t>(m) / d1, q = static_cast<std::size_t>(m) % d1;
            for (std::size_t x = 0; x < d2; ++x)
              std::copy_n(r + ((a * d2 + x) * d1 + q) * d3, d3, t.d.data() + ((a * d1 + q) * d2 + x) * d3);
          }
        }
        if (Re) {  // read after Rd: rows_at of the same block overwrites its buffer
          const double* r = Re->rows_at(k0, nk);
#pragma omp parallel for schedule(static)
          for (std::ptrdiff_t m = 0; m < aq; ++m) {
            const std::size_t a = static_cast<std::size_t>(m) / d1, q = static_cast<std::size_t>(m) % d1;
            for (std::size_t y = 0; y < d3; ++y) {
              const double* src = r + ((a * d3 + y) * d1 + q) * d2;
              double* dst = t.d.data() + (a * d1 + q) * d2 * d3 + y;
              for (std::size_t x = 0; x < d2; ++x) dst[x * d3] -= src[x];
            }
          }
        }
        return t;
      };
      return T.stream_leaf(std::make_shared<const tn::Streamed>(std::move(s)));
    };
    for (const auto& [k, types] : kTypes) {
      LeafDef& d = defs[k];
      d.rank = 4;
      if (types[0] == types[1]) d.asym.push_back({0, 1});
      if (types[2] == types[3]) d.asym.push_back({2, 3});
      if ((k == VVVV && vvvv_disk) || ((k == OVVV || k == VOVV || k == VVVO) && ovvv_disk)) {
        for (int m = 0; m < 16; ++m) {  // every nonzero spin block stored (a streamed leaf cannot be permuted)
          const int sp[4] = {(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1};
          if (sp[0] + sp[1] != sp[2] + sp[3]) continue;
          std::string name(4, 'a');
          for (int x = 0; x < 4; ++x) name[x] = sp[x] ? 'b' : 'a';
          d.block[name] = streamed(types, sp);
        }
        continue;
      }
      for (int m = 0; m < 16; ++m) {
        const int sp[4] = {(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1};
        if (sp[0] + sp[1] != sp[2] + sp[3]) continue;  // zero by spin
        bool stored = true;  // of an antisymmetric pair only the (alpha, beta) order
        for (const auto& [p, q] : d.asym) stored = stored && sp[p] <= sp[q];
        if (!stored) continue;
        std::string name(4, 'a');
        for (int x = 0; x < 4; ++x) name[x] = sp[x] ? 'b' : 'a';
        d.block[name] = T.leaf(block(types, sp), false);
      }
    }
    if (opt.triples)
      for (int m = 0; m < 16; ++m) {
        const int sp[4] = {(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1};
        if (sp[0] + sp[1] != sp[2] + sp[3]) continue;
        const int exqr[4] = {sp[1], sp[0], sp[2], sp[3]}, mpyz[4] = {sp[3], sp[2], sp[0], sp[1]};
        if (!ovvv_disk) tb.vovv[m] = tn::permute(block("vovv", exqr), "exqr", "xeqr");  // else after CCSD, see below
        tb.ovoo[m] = tn::permute(block("ovoo", mpyz), "mpyz", "yzpm");
        tb.oovv[m] = block("oovv", sp);
      }
  }
  const std::size_t base = T.v.size();

  // denominators and amplitudes: t1 [i][a] per spin; t2 [i][j][a][b] for aaaa, bbbb and abab
  std::array<Vec, 2> D1;
  std::array<Vec, 3> D2;
  std::array<Tensor, 2> t1;
  std::array<Tensor, 3> t2;
  for (int s = 0; s < 2; ++s) {
    t1[s] = tn::make({no[s], nv[s]});
    D1[s].resize(no[s] * nv[s]);
    for (std::size_t i = 0; i < no[s]; ++i)
      for (std::size_t a = 0; a < nv[s]; ++a) D1[s][i * nv[s] + a] = eo[s][i] - ev[s][a];
  }
  for (int k = 0; k < 3; ++k) {
    const int s1 = kPair[k][0], s2 = kPair[k][1];
    t2[k] = T.v[defs[OOVV].block.at(kSpin2[k])];
    D2[k].resize(t2[k].d.size());
    std::size_t m = 0;
    for (std::size_t i = 0; i < no[s1]; ++i)
      for (std::size_t j = 0; j < no[s2]; ++j)
        for (std::size_t a = 0; a < nv[s1]; ++a)
          for (std::size_t b = 0; b < nv[s2]; ++b, ++m) {
            D2[k][m] = eo[s1][i] + eo[s2][j] - ev[s1][a] - ev[s2][b];
            t2[k].d[m] /= D2[k][m];
          }
  }
  // the five blocks as one vector for DIIS, and x += r / D on it
  auto flat = [](const std::array<Tensor, 2>& a, const std::array<Tensor, 3>& b) {
    Vec x;
    for (const Tensor& t : a) x.insert(x.end(), t.d.begin(), t.d.end());
    for (const Tensor& t : b) x.insert(x.end(), t.d.begin(), t.d.end());
    return x;
  };
  auto unflat = [](const Vec& x, std::array<Tensor, 2>& a, std::array<Tensor, 3>& b) {
    std::size_t off = 0;
    for (Tensor& t : a) std::copy(x.begin() + off, x.begin() + off + t.d.size(), t.d.begin()), off += t.d.size();
    for (Tensor& t : b) std::copy(x.begin() + off, x.begin() + off + t.d.size(), t.d.begin()), off += t.d.size();
  };
  auto jacobi_step = [&](const std::array<const Vec*, 2>& r1, const std::array<const Vec*, 3>& r2) {
    Vec e;
    for (int s = 0; s < 2; ++s)
      for (std::size_t m = 0; m < D1[s].size(); ++m) e.push_back((*r1[s])[m] / D1[s][m]);
    for (int k = 0; k < 3; ++k)
      for (std::size_t m = 0; m < D2[k].size(); ++m) e.push_back((*r2[k])[m] / D2[k][m]);
    return e;
  };

  CCResult res;
  res.e_hf = hf.energy;

  // ---- amplitudes ----
  int a1[2] = {0, 0}, a2[3] = {0, 0, 0}, vE = 0, vO1[2] = {0, 0}, vO2[3] = {0, 0, 0};
  {
    Timer tm("cc_amplitudes");
    ccdetail::Diis diis;
    if (ovvv_disk) diis.disk_dir = scf.options().scratch_dir;  // memory this tight: the history on disk too
    double eprev = 0;
    bool ok = false;
    for (int it = 1; it <= opt.max_iter && !ok; ++it) {
      T.reset(base);
      LeafDef d1, d2;
      d1.rank = 2, d2.rank = 4, d2.asym = {{0, 1}, {2, 3}};
      for (int s = 0; s < 2; ++s) d1.block[kSpin1[s]] = a1[s] = T.leaf(t1[s]);
      for (int k = 0; k < 3; ++k) d2.block[kSpin2[k]] = a2[k] = T.leaf(t2[k]);
      Blocks B(T);
      int c[NCONST];
      for (int k = 0; k < NCONST; ++k) c[k] = B.leaf(defs[k]);
      const Res out = residual(B, c, B.leaf(d1), B.leaf(d2));
      vE = B.get(out.E, "");
      for (int s = 0; s < 2; ++s) vO1[s] = B.get(out.Om1, kSpin1[s]);
      for (int k = 0; k < 3; ++k) vO2[k] = B.get(out.Om2, kSpin2[k]);
      const double e = T.v[vE].d[0];
      double rmax = 0;
      for (int s = 0; s < 2; ++s) rmax = std::max(rmax, max_abs(T.v[vO1[s]]));
      for (int k = 0; k < 3; ++k) rmax = std::max(rmax, max_abs(T.v[vO2[k]]));
      res.iterations = it;
      res.e_ccsd_corr = e;
      if (rmax < opt.conv_residual && std::abs(e - eprev) < opt.conv_energy) {
        ok = true;
        break;
      }
      eprev = e;
      Vec x = flat(t1, t2);
      const Vec err = jacobi_step({&T.v[vO1[0]].d, &T.v[vO1[1]].d}, {&T.v[vO2[0]].d, &T.v[vO2[1]].d, &T.v[vO2[2]].d});
      for (std::size_t m = 0; m < x.size(); ++m) x[m] += err[m];
      unflat(diis.next(x, err), t1, t2);
    }
    if (!ok) throw std::runtime_error("cc: the CCSD amplitude equations did not converge");
  }
  res.e_ccsd = res.e_hf + res.e_ccsd_corr;
  res.e_total = res.e_ccsd;

  if (opt.triples) {
    Timer tm("cc_triples");
    tb.t2[key(0, 0, 0, 0)] = t2[0];
    tb.t2[key(1, 1, 1, 1)] = t2[1];
    tb.t2[key(0, 1, 0, 1)] = t2[2];
    tb.t2[key(1, 0, 0, 1)] = tn::einsum("ijab->jiab", t2[2], nullptr, -1.0);
    tb.t2[key(0, 1, 1, 0)] = tn::einsum("ijab->ijba", t2[2], nullptr, -1.0);
    tb.t2[key(1, 0, 1, 0)] = tn::einsum("ijab->jiba", t2[2], nullptr, 1.0);
    if (ovvv_disk)  // vovv read whole from its streamed blocks now that the CCSD working set is gone
      for (int m = 0; m < 16; ++m) {
        const int sp[4] = {(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1};
        if (sp[0] + sp[1] != sp[2] + sp[3]) continue;
        std::string name = {sp[1] ? 'b' : 'a', sp[0] ? 'b' : 'a', sp[2] ? 'b' : 'a', sp[3] ? 'b' : 'a'};  // exqr
        const tn::Streamed& S = *T.streamed.at(defs[VOVV].block.at(name));
        Tensor whole = tn::make(S.dim);  // read in its batches: a read of all rows at once would leave the row block
        const std::size_t row = whole.d.size() / std::max<std::size_t>(S.dim[0], 1);  // a buffer of the whole size
        for (std::size_t k0 = 0; k0 < S.dim[0]; k0 += S.batch) {
          const Tensor part = tn::read(S, k0, std::min(S.batch, S.dim[0] - k0));
          std::copy(part.d.begin(), part.d.end(), whole.d.begin() + k0 * row);
        }
        tb.vovv[m] = tn::permute(whole, "exqr", "xeqr");
      }
    res.e_triples = triples(t1, tb, eo, ev, scf.options().threads);
    res.e_total += res.e_triples;
  }
  tb = TriplesBlocks();
  if (!opt.density) return res;

  // ---- Lambda: stationarity of L in t, Jacobi + DIIS on lam = lam + dL/dt / D ----
  std::array<Tensor, 2> l1 = t1;
  std::array<Tensor, 3> l2 = t2;
  int vl1[2], vl2[3];
  for (int s = 0; s < 2; ++s) vl1[s] = T.leaf(l1[s], false);
  for (int k = 0; k < 3; ++k) vl2[k] = T.leaf(l2[k], false);
  std::vector<Pair> lagrangian = {{vE, 1.0}};
  for (int s = 0; s < 2; ++s) lagrangian.push_back({T.ein("ia,ia->", vl1[s], vO1[s]), 1.0});
  for (int k = 0; k < 3; ++k) lagrangian.push_back({T.ein("ijab,ijab->", vl2[k], vO2[k]), k < 2 ? 0.25 : 1.0});
  const int L = T.sum(lagrangian);
  // dL/d(leaf); a leaf nothing depends on (an empty block) has no entry on the tape
  auto grad = [&](int leaf) {
    Vec g = T.g[leaf].d;
    g.resize(T.v[leaf].d.size(), 0.0);
    return g;
  };
  {
    Timer tm("cc_lambda");
    ccdetail::Diis diis;
    if (ovvv_disk) diis.disk_dir = scf.options().scratch_dir;  // memory this tight: the history on disk too
    bool ok = false;
    for (int it = 1; it <= opt.max_iter; ++it) {
      for (int s = 0; s < 2; ++s) T.v[vl1[s]] = l1[s];
      for (int k = 0; k < 3; ++k) T.v[vl2[k]] = l2[k];
      T.backward(L);
      // like-spin blocks: 4 * antisymmetrised dL/dt2 as in cc.cpp; abab: dL/dt2 as it is (the tape has already
      // summed the four mixed blocks, which all hang on the stored one)
      std::array<Vec, 2> r1 = {grad(a1[0]), grad(a1[1])};
      std::array<Vec, 3> r2 = {Vec(), Vec(), grad(a2[2])};
      for (int k = 0; k < 2; ++k) {
        const Vec g = grad(a2[k]);
        const std::size_t o = no[k], v = nv[k];
        r2[k].resize(g.size());
        for (std::size_t i = 0; i < o; ++i)
          for (std::size_t j = 0; j < o; ++j)
            for (std::size_t a = 0; a < v; ++a)
              for (std::size_t b = 0; b < v; ++b)
                r2[k][((i * o + j) * v + a) * v + b] = g[((i * o + j) * v + a) * v + b] - g[((j * o + i) * v + a) * v + b] -
                                                       g[((i * o + j) * v + b) * v + a] + g[((j * o + i) * v + b) * v + a];
      }
      double rmax = 0;
      for (const Vec& r : r1)
        for (double x : r) rmax = std::max(rmax, std::abs(x));
      for (const Vec& r : r2)
        for (double x : r) rmax = std::max(rmax, std::abs(x));
      res.iterations_lambda = it;
      if (rmax < opt.conv_residual) {
        ok = true;
        break;
      }
      Vec x = flat(l1, l2);
      const Vec err = jacobi_step({&r1[0], &r1[1]}, {&r2[0], &r2[1], &r2[2]});
      for (std::size_t m = 0; m < x.size(); ++m) x[m] += err[m];
      unflat(diis.next(x, err), l1, l2);
    }
    if (!ok) throw std::runtime_error("cc: the CCSD Lambda equations did not converge");
  }

  // ---- density: gamma_pq = dL/df_pq at the converged t and lam (T.g holds it from the last backward pass) ----
  Timer tm_density("cc_density");
  for (int s = 0; s < 2; ++s) {
    const std::size_t o = no[s], v = nv[s];
    const Vec goo = grad(defs[FOO].block.at(kSpin1[s])), gvv = grad(defs[FVV].block.at(kSpin1[s]));
    const Vec gov = grad(defs[FOV].block.at(kSpin1[s])), gvo = grad(defs[F1].block.at(kSpin1[s]));
    Matrix M(n, n);
    for (std::size_t p = 0; p < nocc[s]; ++p) M(p, p) = 1.0;  // HF occupations, frozen core included
    for (std::size_t i = 0; i < o; ++i)
      for (std::size_t j = 0; j < o; ++j) M(nfc + i, nfc + j) += 0.5 * (goo[i * o + j] + goo[j * o + i]);
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) M(nocc[s] + a, nocc[s] + b) += 0.5 * (gvv[a * v + b] + gvv[b * v + a]);
    for (std::size_t i = 0; i < o; ++i)
      for (std::size_t a = 0; a < v; ++a) M(nfc + i, nocc[s] + a) = M(nocc[s] + a, nfc + i) = 0.5 * (gov[i * v + a] + gvo[i * v + a]);
    const Matrix& C = w.C[w.unrestricted ? s : 0];
    res.D[s] = la::gemm(la::gemm(C, false, M, false), false, C, true);
  }
  return res;
}

}  // namespace dusk
