#include "dusk/tddft.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "dft/xc.hpp"
#include "scf/fock.hpp"

// Relaxed difference density (Furche and Ahlrichs, J. Chem. Phys. 117, 7433 (2002), per spin, real orbitals).
// With U = X + Y, V = X - Y (TDA: U = V = X) and per-spin AO matrices M_U = C_o U C_v^T, the excitation energy is
//   w = sum_pq P_pq F_pq + 1/4 <S_U, dF[S_U]> + 1/4 <A_V, dF[A_V]>,  S_U = M_U + M_U^T, A_V = M_V - M_V^T,
// P the unrelaxed difference density (oo, vv blocks), dF the response products. Its derivative with respect to the
// rotation c_i -> c_i + x c_a, c_a -> c_a - x c_i at fixed U, V (both stationary) is
//   R_ia = sum_b (U_ib H+_ab + V_ib H-_ab) - sum_j (H+_ji U_ja + H-_ji V_ja) + 2 (C^T dF[P] C)_ia + 1/2 (C^T V''_xc[S_U] C)_ia
// with H+ = C^T dF[S_U] C, H- = C^T dF[A_V] C and V''_xc[S] the second derivative of the XC potential along S. The
// Lagrangian w + sum Z_ia F_ia is stationary for (A + B) Z = -R (z_vector), and the relaxed difference density is
// P + (C_o Z C_v^T + its transpose) / 2. tests/test_tddft.cpp checks it against the finite field derivative of w.

namespace dusk {
namespace {

using Vec = std::vector<double>;

double dot(const Vec& a, const Vec& b) { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }

Matrix transpose(const Matrix& A) {
  Matrix t(A.cols, A.rows);
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < A.cols; ++j) t(j, i) = A(i, j);
  return t;
}

Matrix columns(const Matrix& C, std::size_t first, std::size_t count) {
  Matrix out(C.rows, count);
  for (std::size_t m = 0; m < C.rows; ++m)
    for (std::size_t k = 0; k < count; ++k) out(m, k) = C(m, first + k);
  return out;
}

// The occupied-virtual space of a reference: a flat vector holds one block (restricted Singlet / Triplet) or the
// alpha and beta blocks (Unrestricted), each nocc x nvir row by row.
struct Space {
  ResponseSpin spin = ResponseSpin::Singlet;
  int nblocks = 1;
  std::array<std::size_t, 2> no{}, nv{}, off{};
  std::size_t N = 0;
  std::array<Matrix, 2> Co, Cv;
  Vec de;  ///< e_a - e_i
};

Space make_space(const Wavefunction& w, ResponseSpin spin) {
  Space sp;
  sp.spin = spin;
  sp.nblocks = spin == ResponseSpin::Unrestricted ? 2 : 1;
  for (int s = 0; s < sp.nblocks; ++s) {
    const int t = w.unrestricted ? s : 0;
    sp.no[s] = s ? w.nbeta : w.nalpha;
    sp.nv[s] = w.nmo - sp.no[s];
    sp.off[s] = sp.N;
    sp.N += sp.no[s] * sp.nv[s];
    sp.Co[s] = columns(w.C[t], 0, sp.no[s]);
    sp.Cv[s] = columns(w.C[t], sp.no[s], sp.nv[s]);
    for (std::size_t i = 0; i < sp.no[s]; ++i)
      for (std::size_t a = 0; a < sp.nv[s]; ++a) sp.de.push_back(w.eps[t][sp.no[s] + a] - w.eps[t][i]);
  }
  return sp;
}

Matrix block(const Space& sp, const Vec& v, int s) {
  Matrix B(sp.no[s], sp.nv[s]);
  std::copy(v.begin() + sp.off[s], v.begin() + sp.off[s] + B.a.size(), B.a.begin());
  return B;
}

// C_o B C_v^T
Matrix ao(const Space& sp, int s, const Matrix& B) { return la::gemm(la::gemm(sp.Co[s], false, B, false), false, sp.Cv[s], true); }
// X^T F Y
Matrix proj(const Matrix& X, const Matrix& F, const Matrix& Y) { return la::gemm(la::gemm(X, true, F, false), false, Y, false); }

Matrix dF_of(const ResponseProducts& p, std::size_t t) {
  Matrix d = p.J[t];
  la::axpy(d, -1.0, p.K[t]);
  la::axpy(d, 1.0, p.fxc[t]);
  return d;
}

enum class Op { A, Plus, Minus };  // A (TDA), A + B, A - B

struct Ctx {
  SCF& scf;
  const Result& r;
  Space sp;
  bool exx = false;  ///< exact exchange (else A - B is diagonal)
  int products = 0;
};

// bytes the solver's own vectors may take: half of Options::memory_mb (the rest for the SCF's builders and grid)
double budget(const Ctx& c) { return c.scf.options().memory_mb * 1048576.0 / 2; }

// op applied to each vector: de v + C_o^T dF[trial] C_v, trial = M, M + M^T or M - M^T with M = C_o v C_v^T per spin
std::vector<Vec> apply(Ctx& c, const std::vector<Vec>& vs, Op op) {
  const Space& sp = c.sp;
  std::vector<Vec> out(vs.size(), Vec(sp.N, 0.0));
  for (std::size_t k = 0; k < vs.size(); ++k)
    for (std::size_t m = 0; m < sp.N; ++m) out[k][m] = sp.de[m] * vs[k][m];
  if (op == Op::Minus && !c.exx) return out;  // J and fxc vanish for antisymmetric trials
  // vectors per response_products call: each holds about 5 nbf^2 doubles per spin (trial, its symmetric part, J, K, fxc)
  const double nbf = (double)sp.Co[0].rows, per = 5.0 * sp.nblocks * nbf * nbf * 8;
  const std::size_t chunk = (std::size_t)std::clamp(budget(c) / per, 1.0, 32.0);
  for (std::size_t k0 = 0; k0 < vs.size(); k0 += chunk) {
    const std::size_t k1 = std::min(vs.size(), k0 + chunk);
    std::vector<Matrix> trial;
    for (std::size_t k = k0; k < k1; ++k)
      for (int s = 0; s < sp.nblocks; ++s) {
        Matrix M = ao(sp, s, block(sp, vs[k], s));
        if (op != Op::A) {
          const Matrix t = transpose(M);
          la::axpy(M, op == Op::Plus ? 1.0 : -1.0, t);
        }
        trial.push_back(std::move(M));
      }
    // meta-GGA (FD kernel): step 1e-5, as relax(). At 1e-4 the O(h^2) error left the products asymmetric by ~2e-8 of a
    // residual (water r2SCAN RPA), which no correction removes: the Davidson stalled above 1e-8; at 1e-5 it reached 3e-10
    const ResponseProducts p = response_products(c.scf, c.r, trial, sp.spin, 1e-5);
    c.products += (int)trial.size();
    for (std::size_t k = k0; k < k1; ++k)
      for (int s = 0; s < sp.nblocks; ++s) {
        const Matrix G = proj(sp.Co[s], dF_of(p, (k - k0) * sp.nblocks + s), sp.Cv[s]);
        for (std::size_t m = 0; m < G.a.size(); ++m) out[k][sp.off[s] + m] += G.a[m];
      }
  }
  return out;
}

// Eigenpairs in the full space: U = X + Y, V = X - Y (TDA: U = V = X), (U . V) = 1
struct Eig {
  std::vector<double> w;
  std::vector<Vec> U, V;
};

Matrix symmetrised(const Matrix& M) {
  Matrix s = M;
  for (std::size_t i = 0; i < M.rows; ++i)
    for (std::size_t j = 0; j < M.cols; ++j) s(i, j) = 0.5 * (M(i, j) + M(j, i));
  return s;
}

// W^(1/2) of a symmetric positive definite M
Matrix sqrtm(const Matrix& M, const char* what) {
  std::vector<double> e;
  const Matrix U = la::eigh(M, e);
  if (e.front() <= 0)
    throw std::runtime_error(std::string("tddft: ") + what + " is not positive definite (lowest eigenvalue " +
                             std::to_string(e.front()) + "): the reference is unstable, use TDA");
  Matrix Ue = U;
  for (std::size_t i = 0; i < U.rows; ++i)
    for (std::size_t k = 0; k < U.cols; ++k) Ue(i, k) *= std::sqrt(e[k]);
  return la::gemm(Ue, false, U, true);
}

// RPA roots with w^2 at or below this (w <= 1e-3 Eh, pyscf's positive_eig_threshold) are imaginary or zero: skipped
constexpr double kRealW2 = 1e-6;

// Solves the projected problem on subspace matrices P = (A + B) (or A for TDA) and M = (A - B): the lowest k roots w
// (fewer when the subspace has fewer real ones) and coefficient vectors u, v (columns) of U and V; skipped counts the RPA
// roots with w^2 <= kRealW2 below them
void small_problem(TDKind kind, const Matrix& P, const Matrix& M, std::size_t k, std::vector<double>& w, Matrix& u, Matrix& v,
                   std::size_t& skipped) {
  const std::size_t m = P.rows;
  std::vector<double> e;
  skipped = 0;
  if (kind == TDKind::TDA) {
    u = la::eigh(symmetrised(P), e);
    v = u;
    w.assign(e.begin(), e.begin() + k);
    return;
  }
  const Matrix h = sqrtm(symmetrised(M), "A - B");
  const Matrix Ps = symmetrised(P);
  const Matrix T = la::eigh(la::gemm(la::gemm(h, false, Ps, false), false, h, false), e);
  while (skipped < m && e[skipped] <= kRealW2) ++skipped;
  const std::size_t nk = std::min(k, m - skipped);
  w.resize(nk);
  for (std::size_t j = 0; j < nk; ++j) w[j] = std::sqrt(e[skipped + j]);
  const Matrix hT = la::gemm(h, false, T, false);
  u = Matrix(m, nk);
  for (std::size_t i = 0; i < m; ++i)
    for (std::size_t j = 0; j < nk; ++j) u(i, j) = hT(i, skipped + j) / std::sqrt(w[j]);
  v = la::gemm(Ps, false, u, false);
  for (std::size_t i = 0; i < m; ++i)
    for (std::size_t j = 0; j < nk; ++j) v(i, j) /= w[j];
}

// sum_j B[j] c(j, col)
Vec combine(const std::vector<Vec>& B, const Matrix& c, std::size_t col) {
  Vec x(B.front().size(), 0.0);
  for (std::size_t j = 0; j < B.size(); ++j) {
    const double f = c(j, col);
    for (std::size_t m = 0; m < x.size(); ++m) x[m] += f * B[j][m];
  }
  return x;
}

Matrix gram(const std::vector<Vec>& B, const std::vector<Vec>& AB) {
  Matrix G(B.size(), B.size());
  for (std::size_t i = 0; i < B.size(); ++i)
    for (std::size_t j = 0; j < B.size(); ++j) G(i, j) = dot(B[i], AB[j]);
  return G;
}

Eig dense(Ctx& c, TDKind kind, std::size_t k, std::size_t& skipped) {
  const std::size_t N = c.sp.N;
  std::vector<Vec> I(N, Vec(N, 0.0));
  for (std::size_t m = 0; m < N; ++m) I[m][m] = 1;
  const std::vector<Vec> P = apply(c, I, kind == TDKind::TDA ? Op::A : Op::Plus);
  const std::vector<Vec> M = kind == TDKind::TDA ? std::vector<Vec>() : apply(c, I, Op::Minus);
  Matrix Pm = gram(I, P), Mm = kind == TDKind::TDA ? Matrix() : gram(I, M);
  Eig e;
  Matrix u, v;
  small_problem(kind, Pm, Mm, k, e.w, u, v, skipped);
  for (std::size_t j = 0; j < e.w.size(); ++j) e.U.push_back(combine(I, u, j)), e.V.push_back(combine(I, v, j));
  return e;
}

// Gram-Schmidt (twice) of x against B; appended when its norm after projection is at least 1e-6 of its norm before
bool add_orthonormal(std::vector<Vec>& B, Vec x) {
  const double n0 = std::sqrt(dot(x, x));
  if (n0 == 0) return false;
  for (int pass = 0; pass < 2; ++pass)
    for (const Vec& b : B) {
      const double d = dot(b, x);
      for (std::size_t m = 0; m < x.size(); ++m) x[m] -= d * b[m];
    }
  const double n1 = std::sqrt(dot(x, x));
  if (n1 < 1e-6 * n0) return false;
  for (double& v : x) v /= n1;
  B.push_back(std::move(x));
  return true;
}

Eig davidson(Ctx& c, TDKind kind, std::size_t k, const TDOptions& opt, int& iterations, std::size_t& skipped) {
  const Space& sp = c.sp;
  const std::size_t N = sp.N;
  const bool rpa = kind == TDKind::RPA;
  // guesses: unit vectors of the lowest e_a - e_i, a degenerate group never cut
  std::vector<std::size_t> order(N);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return sp.de[a] < sp.de[b]; });
  std::size_t n0 = std::min(N, std::max(2 * k, k + 3));
  while (n0 < N && sp.de[order[n0]] - sp.de[order[n0 - 1]] < 1e-8) ++n0;
  // corrections go to n0 roots, k converge: a root whose leading pair is in the guess but whose Ritz value starts above
  // the k lowest (ethylene PBE's bright pi pi*) never got one, and the k converged without it
  const std::size_t kw = n0;
  // subspace vectors B, AP (and AM for RPA) of N doubles each, within budget(); after a collapse it holds up to 2 kw
  // (TDA: kw) Ritz vectors plus as many corrections
  const std::size_t fit = (std::size_t)(budget(c) / ((rpa ? 3.0 : 2.0) * 8 * N));
  const std::size_t max_space = std::min({N, std::max<std::size_t>(20 * k, 60), fit});
  if (fit < std::min(N, (rpa ? 4 : 2) * kw))
    throw std::invalid_argument("tddft: the Davidson subspace of " + std::to_string(k) + " roots does not fit memory_mb (" +
                                std::to_string(fit) + " vectors of " + std::to_string(N) + " pairs)");
  std::vector<Vec> B, AP, AM, fresh;
  for (std::size_t j = 0; j < n0; ++j) {
    Vec e(N, 0.0);
    e[order[j]] = 1;
    fresh.push_back(std::move(e));
  }
  Eig out;
  skipped = 0;
  for (iterations = 1; iterations <= opt.max_iterations; ++iterations) {
    const std::vector<Vec> p = apply(c, fresh, rpa ? Op::Plus : Op::A);
    AP.insert(AP.end(), p.begin(), p.end());
    if (rpa) {
      const std::vector<Vec> m = apply(c, fresh, Op::Minus);
      AM.insert(AM.end(), m.begin(), m.end());
    }
    B.insert(B.end(), fresh.begin(), fresh.end());
    fresh.clear();
    Matrix u, v;
    std::vector<double> w;
    // a collapse keeps the real roots only, so an imaginary one leaves the subspace: count the most seen
    std::size_t sk = 0;
    small_problem(kind, gram(B, AP), rpa ? gram(B, AM) : Matrix(), kw, w, u, v, sk);
    skipped = std::max(skipped, sk);
    out = Eig{std::vector<double>(w.begin(), w.begin() + std::min(k, w.size())), {}, {}};
    std::vector<Vec> corrections;
    double worst = 0;
    for (std::size_t j = 0; j < w.size(); ++j) {
      Vec U = combine(B, u, j), V = rpa ? combine(B, v, j) : U;
      // residuals: (A + B) U - w V and (A - B) V - w U (TDA: A X - w X)
      Vec r1 = combine(AP, u, j), r2;
      for (std::size_t m = 0; m < N; ++m) r1[m] -= w[j] * V[m];
      double rn = dot(r1, r1);
      if (rpa) {
        r2 = combine(AM, v, j);
        for (std::size_t m = 0; m < N; ++m) r2[m] -= w[j] * U[m];
        rn += dot(r2, r2);
      }
      rn = std::sqrt(rn);
      if (j < k) worst = std::max(worst, rn), out.U.push_back(std::move(U)), out.V.push_back(std::move(V));
      if (rn <= opt.residual) continue;
      for (Vec* r : {&r1, rpa ? &r2 : nullptr}) {
        if (!r) continue;
        for (std::size_t m = 0; m < N; ++m) {
          const double d = sp.de[m] - w[j];
          (*r)[m] /= std::abs(d) < 1e-8 ? (d < 0 ? -1e-8 : 1e-8) : d;
        }
        corrections.push_back(std::move(*r));
      }
    }
    if (worst <= opt.residual && out.w.size() == k) return out;
    if (B.size() + corrections.size() > max_space) {
      // collapse onto the current Ritz vectors (U and V of every root); the products transform with them
      std::vector<Vec> coef;  // in subspace coordinates, orthonormal there because B is
      for (std::size_t j = 0; j < w.size(); ++j) {
        Vec cu(B.size()), cv(B.size());
        for (std::size_t i = 0; i < B.size(); ++i) cu[i] = u(i, j), cv[i] = v(i, j);
        add_orthonormal(coef, cu);
        if (rpa) add_orthonormal(coef, cv);
      }
      Matrix Q(B.size(), coef.size());
      for (std::size_t i = 0; i < B.size(); ++i)
        for (std::size_t j = 0; j < coef.size(); ++j) Q(i, j) = coef[j][i];
      auto rotate = [&](std::vector<Vec>& S) {
        std::vector<Vec> t;
        for (std::size_t j = 0; j < coef.size(); ++j) t.push_back(combine(S, Q, j));
        S = std::move(t);
      };
      rotate(B), rotate(AP);
      if (rpa) rotate(AM);
    }
    std::vector<Vec> Bnew = B;
    for (Vec& x : corrections) add_orthonormal(Bnew, std::move(x));
    fresh.assign(Bnew.begin() + B.size(), Bnew.end());
    if (fresh.empty())
      throw std::runtime_error("tddft: Davidson stalled (no new direction) at residual " + std::to_string(worst));
  }
  throw std::runtime_error("tddft: Davidson did not converge in " + std::to_string(opt.max_iterations) +
                           " iterations (TDOptions::max_iterations)");
}

std::array<Matrix, 3> dipole_matrices(const bite::Basis& basis) {
  const std::size_t n = basis.nbf();
  const std::vector<double> r = bite::multipole(basis, {0, 0, 0}, 1);
  std::array<Matrix, 3> out;
  for (int x = 0; x < 3; ++x) {
    out[x] = Matrix(n, n);
    std::copy(r.begin() + x * n * n, r.begin() + (x + 1) * n * n, out[x].a.begin());
  }
  return out;
}

// z_vector on the space and products of c
std::vector<Matrix> z_solve(Ctx& c, std::span<const Matrix> rhs, double tol, int max_iterations) {
  const Space& sp = c.sp;
  const std::size_t per = sp.nblocks;
  if (rhs.size() % per) throw std::invalid_argument("z_vector: ResponseSpin::Unrestricted takes two matrices per right-hand side");
  const std::size_t nr = rhs.size() / per;
  std::vector<Vec> b(nr, Vec(sp.N, 0.0)), x = b, res, z, p;
  for (std::size_t k = 0; k < nr; ++k)
    for (std::size_t s = 0; s < per; ++s) {
      const Matrix& m = rhs[k * per + s];
      if (m.rows != sp.no[s] || m.cols != sp.nv[s]) throw std::invalid_argument("z_vector: a right-hand side is not nocc x nvir");
      std::copy(m.a.begin(), m.a.end(), b[k].begin() + sp.off[s]);
    }
  res = b, z = b;
  std::vector<double> rz(nr), bn(nr);
  std::vector<std::size_t> active;
  for (std::size_t k = 0; k < nr; ++k) {
    for (std::size_t m = 0; m < sp.N; ++m) z[k][m] = res[k][m] / sp.de[m];
    rz[k] = dot(res[k], z[k]);
    bn[k] = std::sqrt(dot(b[k], b[k]));
    if (bn[k] > 0) active.push_back(k);
  }
  p = z;
  for (int it = 0; it < max_iterations && !active.empty(); ++it) {
    std::vector<Vec> pa;
    for (std::size_t k : active) pa.push_back(p[k]);
    const std::vector<Vec> Ap = apply(c, pa, Op::Plus);
    std::vector<std::size_t> still;
    for (std::size_t q = 0; q < active.size(); ++q) {
      const std::size_t k = active[q];
      const double pAp = dot(p[k], Ap[q]);
      if (!(pAp > 0)) throw std::runtime_error("z_vector: A + B is not positive definite (unstable reference)");
      const double alpha = rz[k] / pAp;
      for (std::size_t m = 0; m < sp.N; ++m) x[k][m] += alpha * p[k][m], res[k][m] -= alpha * Ap[q][m];
      if (std::sqrt(dot(res[k], res[k])) <= tol * bn[k]) continue;
      for (std::size_t m = 0; m < sp.N; ++m) z[k][m] = res[k][m] / sp.de[m];
      const double rz_new = dot(res[k], z[k]);
      for (std::size_t m = 0; m < sp.N; ++m) p[k][m] = z[k][m] + rz_new / rz[k] * p[k][m];
      rz[k] = rz_new;
      still.push_back(k);
    }
    active = std::move(still);
  }
  if (!active.empty())
    throw std::runtime_error("z_vector: not converged in " + std::to_string(max_iterations) + " iterations");
  std::vector<Matrix> out;
  for (std::size_t k = 0; k < nr; ++k)
    for (std::size_t s = 0; s < per; ++s) out.push_back(block(sp, x[k], (int)s));
  return out;
}

// relaxed difference densities of all states (see the comment at the top)
void relax(Ctx& c, std::vector<ExcitedState>& states, bool tda, const TDOptions& opt) {
  const Wavefunction& w = c.r.wfn;
  const Space full = make_space(w, ResponseSpin::Unrestricted);  // per-spin blocks, also for a restricted reference
  FockModel& fm = response_model(c.scf, c.r);
  std::vector<Matrix> rhs;
  for (ExcitedState& st : states) {
    std::array<Matrix, 2> U, V, SU, AV;
    std::vector<Matrix> trial;
    for (int s = 0; s < 2; ++s) {
      U[s] = st.X[s], V[s] = st.X[s];
      if (!tda) la::axpy(U[s], 1.0, st.Y[s]), la::axpy(V[s], -1.0, st.Y[s]);
      const Matrix Mu = ao(full, s, U[s]), Mv = ao(full, s, V[s]);
      SU[s] = Mu, AV[s] = Mv;
      la::axpy(SU[s], 1.0, transpose(Mu));
      la::axpy(AV[s], -1.0, transpose(Mv));
    }
    trial = {SU[0], SU[1], st.difference_density[0], st.difference_density[1]};
    if (c.exx) trial.push_back(AV[0]), trial.push_back(AV[1]);
    // meta-GGA: the finite-difference kernel at relative step 1e-5, not the default 1e-4. Its O(h^2) error put the
    // relaxed dipole of r2SCAN 3e-5 au off -dw/dF (TPSS 3e-7); at 1e-5, 6e-7 and 6e-9 (docs/user-guide.md 15)
    const ResponseProducts p = response_products(c.scf, c.r, trial, ResponseSpin::Unrestricted, 1e-5);
    c.products += (int)trial.size();
    // V''_xc[S_U] by a central difference of the kernel product along S_U
    // shortcut: third functional derivative by a central difference of libxc's fxc (meta-GGA: a second difference of
    // Vxc, step 2e-4 relative; 1e-4 to 3e-4 move the r2SCAN relaxed dipole by < 1e-6 au); upgrade to libxc's kxc if a
    // meta-GGA relaxed density needs better than ~1e-6 au
    std::array<Matrix, 2> gxc;
    if (dft::XC* xc = fm.xc()) {
      const double h = 1e-4 / std::max(la::maxabs(SU[0]), la::maxabs(SU[1]));
      std::vector<Matrix> dV[2];
      for (int sign = 0; sign < 2; ++sign) {
        std::vector<Matrix> D{w.D[0], w.D[w.unrestricted ? 1 : 0]};
        for (int s = 0; s < 2; ++s) la::axpy(D[s], sign ? -h : h, SU[s]);
        xc->response(D, {SU[0], SU[1]}, dV[sign]);
      }
      for (int s = 0; s < 2; ++s) {
        gxc[s] = dV[0][s];
        la::axpy(gxc[s], -1.0, dV[1][s]);
        for (double& x : gxc[s].a) x /= 2 * h;
      }
    }
    std::array<Matrix, 2> R;
    for (int s = 0; s < 2; ++s) {
      const Matrix &Co = full.Co[s], &Cv = full.Cv[s];
      const Matrix Hp = dF_of(p, s);
      // sum_b U_ib H_ab - sum_j H_ji U_ja (H- is antisymmetric: the order of its indices matters)
      R[s] = la::gemm(U[s], false, proj(Cv, Hp, Cv), true);
      la::axpy(R[s], -1.0, la::gemm(proj(Co, Hp, Co), true, U[s], false));
      if (c.exx) {
        const Matrix Hm = dF_of(p, 4 + s);
        la::axpy(R[s], 1.0, la::gemm(V[s], false, proj(Cv, Hm, Cv), true));
        la::axpy(R[s], -1.0, la::gemm(proj(Co, Hm, Co), true, V[s], false));
      }
      la::axpy(R[s], 2.0, proj(Co, dF_of(p, 2 + s), Cv));
      if (!gxc[s].a.empty()) la::axpy(R[s], 0.5, proj(Co, gxc[s], Cv));
      for (double& x : R[s].a) x = -x;
    }
    if (w.unrestricted) {
      rhs.push_back(R[0]), rhs.push_back(R[1]);
    } else {  // alpha and beta agree for singlets and triplets; the relaxation is spin-symmetric
      la::axpy(R[0], 1.0, R[1]);
      for (double& x : R[0].a) x *= 0.5;
      rhs.push_back(R[0]);
    }
  }
  Ctx zc{c.scf, c.r, make_space(w, w.unrestricted ? ResponseSpin::Unrestricted : ResponseSpin::Singlet), c.exx};
  const std::vector<Matrix> Z = z_solve(zc, rhs, opt.z_residual, opt.max_iterations);
  c.products += zc.products;
  for (std::size_t k = 0; k < states.size(); ++k)
    for (int s = 0; s < 2; ++s) {
      const Matrix Za = ao(full, s, Z[w.unrestricted ? 2 * k + s : k]);
      Matrix P = states[k].difference_density[s];
      la::axpy(P, 0.5, Za);
      la::axpy(P, 0.5, transpose(Za));
      states[k].relaxed_difference_density[s] = std::move(P);
    }
}

}  // namespace

std::vector<Matrix> z_vector(SCF& scf, const Result& r, std::span<const Matrix> rhs, ResponseSpin spin, double tol,
                             int max_iterations) {
  const Wavefunction& w = r.wfn;
  if (spin != ResponseSpin::Unrestricted && w.unrestricted)
    throw std::invalid_argument("z_vector: Singlet and Triplet need a restricted reference; use ResponseSpin::Unrestricted");
  FockModel& fm = response_model(scf, r);
  Ctx c{scf, r, make_space(w, spin), fm.exchange_full() != 0 || fm.jk_short() != nullptr};
  return z_solve(c, rhs, tol, max_iterations);
}

TDResult tddft(SCF& scf, const Result& r, const TDOptions& opt) {
  const Wavefunction& w = r.wfn;
  if (opt.triplet && w.unrestricted)
    throw std::invalid_argument("tddft: triplet needs a restricted reference (unrestricted states are not spin-adapted)");
  const ResponseSpin spin = w.unrestricted ? ResponseSpin::Unrestricted : opt.triplet ? ResponseSpin::Triplet : ResponseSpin::Singlet;
  FockModel& fm = response_model(scf, r);  // also refuses a Result that is not the last run()
  Ctx c{scf, r, make_space(w, spin), fm.exchange_full() != 0 || fm.jk_short() != nullptr};
  TDResult out;
  out.pairs = c.sp.N;
  if (opt.nroots < 1 || (std::size_t)opt.nroots > c.sp.N)
    throw std::invalid_argument("tddft: nroots must be between 1 and the number of occupied-virtual pairs (" +
                                std::to_string(c.sp.N) + ")");
  const std::size_t k = opt.nroots;
  // dense: the unit vectors, their products (A + B and A - B for RPA) and the subspace matrices, N^2 doubles each
  const bool fits = (opt.kind == TDKind::TDA ? 3.0 : 5.0) * 8 * (double)c.sp.N * (double)c.sp.N <= budget(c);
  if (opt.solver == TDSolver::Dense && !fits)
    throw std::invalid_argument("tddft: the dense solver for " + std::to_string(c.sp.N) + " pairs does not fit memory_mb");
  out.dense = opt.solver == TDSolver::Dense || (opt.solver == TDSolver::Auto && c.sp.N <= opt.dense_max_pairs && fits);
  Eig e;
  {
    Timer tm("tddft_solve");
    e = out.dense ? dense(c, opt.kind, k, out.skipped) : davidson(c, opt.kind, k, opt, out.iterations, out.skipped);
  }
  if (out.skipped && scf.options().verbosity >= 1)
    std::printf("     warning: tddft skipped %zu RPA root(s) with w^2 <= 1e-6 (imaginary: the reference is unstable)%s\n",
                out.skipped, e.w.size() < k ? ", fewer roots than asked for" : "");
  const bool tda = opt.kind == TDKind::TDA;
  const std::array<Matrix, 3> dip = dipole_matrices(scf.basis());
  const double spin_factor = spin == ResponseSpin::Unrestricted ? 1.0 : 1.0 / std::sqrt(2.0);
  for (std::size_t j = 0; j < e.w.size(); ++j) {
    ExcitedState st;
    st.energy = e.w[j];
    for (int s = 0; s < 2; ++s) {
      const int b = spin == ResponseSpin::Unrestricted ? s : 0;
      const double f = spin_factor * (spin == ResponseSpin::Triplet && s == 1 ? -1.0 : 1.0);
      Matrix U = block(c.sp, e.U[j], b), V = block(c.sp, e.V[j], b);
      for (double& x : U.a) x *= f;
      for (double& x : V.a) x *= f;
      const Space& sp = c.sp;
      st.X[s] = U;
      if (!tda) {
        la::axpy(st.X[s], 1.0, V);
        for (double& x : st.X[s].a) x *= 0.5;
        st.Y[s] = U;
        la::axpy(st.Y[s], -1.0, V);
        for (double& x : st.Y[s].a) x *= 0.5;
      }
      st.transition_density[s] = ao(sp, b, U);
      for (int x = 0; x < 3; ++x) st.transition_dipole[x] += la::dot(st.transition_density[s], dip[x]);
      // C_v (X^T X + Y^T Y) C_v^T - C_o (X X^T + Y Y^T) C_o^T = 1/2 of the same with U and V
      Matrix vv = la::gemm(U, true, U, false), oo = la::gemm(U, false, U, true);
      la::axpy(vv, 1.0, la::gemm(V, true, V, false));
      la::axpy(oo, 1.0, la::gemm(V, false, V, true));
      Matrix P = la::gemm(la::gemm(sp.Cv[b], false, vv, false), false, sp.Cv[b], true);
      la::axpy(P, -1.0, la::gemm(la::gemm(sp.Co[b], false, oo, false), false, sp.Co[b], true));
      for (double& x : P.a) x *= 0.5;
      st.difference_density[s] = std::move(P);
    }
    double d2 = 0;
    for (double d : st.transition_dipole) d2 += d * d;
    st.oscillator_strength = 2.0 / 3.0 * st.energy * d2;
    out.states.push_back(std::move(st));
  }
  if (opt.relaxed) {
    Timer tm("tddft_relax");
    relax(c, out.states, tda, opt);
  }
  out.products = c.products;
  return out;
}

}  // namespace dusk
