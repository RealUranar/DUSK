// Localisation of the doubly occupied orbitals by Jacobi sweeps of 2x2 rotations (issue #10).
//
// Both functionals have the form F = sum_k sum_i (O_k,ii)^2 with symmetric matrices O_k in the occupied space:
//   Foster-Boys (Rev. Mod. Phys. 32, 300 (1960)): O_k = <i|r_k|j>, k = x, y, z (origin 0);
//   Pipek-Mezey (J. Chem. Phys. 90, 4916 (1989)): O_A = Mulliken charge matrix of atom A,
//     Q_A,ij = 1/2 sum_{mu on A} (C_mu,i (S C)_mu,j + C_mu,j (S C)_mu,i).
// Rotating orbitals s, t by theta (s' = c s + sn t, t' = -sn s + c t) changes F by
//   dF = A (1 - cos 4 theta) + B sin 4 theta,  A = sum_k [O_st^2 - (O_ss - O_tt)^2 / 4],  B = sum_k O_st (O_ss - O_tt),
// which is largest (A + sqrt(A^2 + B^2) >= 0) at 4 theta = atan2(B, -A) (the formula of both papers). A sweep visits
// every pair once; F never decreases. Start: the canonical orbitals.
// Second-order steps (2026-12-02): Jacobi sweeps only see one pair at a time. Near a saddle point whose unstable
// direction mixes several pairs and is nearly flat they creep: Foster-Boys on the UHF OH alpha orbitals stalled at a
// point whose orbital Hessian has one eigenvalue +8.5e-5 (the others -2 to -7.5), F rising by 1.9e-11 per sweep for
// thousands of sweeps (the three lone-pair-like orbitals turning about the bond axis, nearly a symmetry). So once the
// pair gains stop halving near a stationary point (largest gain < kNear max(1, F)), and always when the pair test is
// met, the whole Hessian is used. With U = exp(X), X antisymmetric, x_p = X_st = -X_ts (p = (s, t), s < t),
// O -> exp(X)^T O exp(X) = O + [O, X] + [[O, X], X] / 2 + ..., and per matrix O (summed over k):
//   g_p  = -4 O_st (O_ss - O_tt)
//   H_pq = 8 O_st O_uw (d_su - d_sw - d_tu + d_tw) + B(p, q) + B(q, p),  q = (u, w),
//   B(p, q) = 2 sum_i O_ii [(O E_p E_q)_ii - (E_p O E_q)_ii],  E_p the generator of pair p
// (H_pp = 16 A, the curvature of the 2x2 formula). The step: Newton in the eigendirections of negative curvature
// (backtracking until F rises), then, if an eigenvalue is >= 0, a line search along its eigenvector (both signs, pi/4
// 2^-k). Converged = no pair rotation and no such step raises F by more than conv * max(1, F); a gain at rounding level
// along an exactly flat (symmetry) direction is not taken. The Hessian is (n(n-1)/2)^2: cheap for the molecules here,
// its eigendecomposition would dominate from about 100 active orbitals.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <string>
#include <vector>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "dusk/local.hpp"

namespace dusk {
namespace {

constexpr std::array<double, 3> kOrigin{0.0, 0.0, 0.0};
constexpr double kNear = 1e-6;     // second-order steps only once the largest pair gain is below kNear * max(1, F)
constexpr double kFlat = 1e-12;    // Hessian eigenvalues within kFlat * max|eigenvalue| of zero count as flat
constexpr double kMaxStep = 0.5;   // largest pair angle (rad) of a Newton step before backtracking

// C^T A C for the nbf x nbf block A (row-major, at `a`) and C nbf x n.
Matrix project(const double* a, std::size_t nbf, const Matrix& C) {
  Matrix A(nbf, nbf);
  std::copy(a, a + nbf * nbf, A.a.begin());
  return la::gemm(C, true, la::gemm(A, false, C, false), false);
}

// Atom of each basis function: the atom at the centre of its shell.
std::vector<int> function_atoms(const bite::Basis& basis, const Molecule& mol) {
  std::vector<int> atom(basis.nbf(), -1);
  for (std::size_t s = 0; s < basis.nshell(); ++s) {
    const bite::ShellView sh = basis.shell(s);
    int best = -1;
    double dmin = std::numeric_limits<double>::max();
    for (std::size_t A = 0; A < mol.atoms.size(); ++A) {
      const auto& p = mol.atoms[A].position;
      const double d = std::hypot(sh.center[0] - p[0], sh.center[1] - p[1], sh.center[2] - p[2]);
      if (d < dmin) dmin = d, best = static_cast<int>(A);
    }
    if (best < 0 || dmin > 1e-6)
      throw std::invalid_argument("localize_occupied: a basis shell is not centred on an atom (Pipek-Mezey needs atoms)");
    for (int f = 0; f < sh.nfunc; ++f) atom[sh.offset + f] = best;
  }
  return atom;
}

// Mulliken charge matrices Q_A (n x n) of the orbitals C (nbf x n), one per atom.
std::vector<Matrix> mulliken(const Matrix& C, const Matrix& S, const std::vector<int>& atom, std::size_t natom) {
  const std::size_t nbf = C.rows, n = C.cols;
  const Matrix SC = la::gemm(S, false, C, false);
  std::vector<Matrix> Q(natom, Matrix(n, n));
  for (std::size_t mu = 0; mu < nbf; ++mu) {
    Matrix& q = Q[atom[mu]];
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) q(i, j) += 0.5 * (C(mu, i) * SC(mu, j) + C(mu, j) * SC(mu, i));
  }
  return Q;
}

double functional(const std::vector<Matrix>& O) {
  double f = 0;
  for (const Matrix& M : O)
    for (std::size_t i = 0; i < M.rows; ++i) f += M(i, i) * M(i, i);
  return f;
}

// rows and columns s, t of the symmetric M rotated: M <- G^T M G
void rotate(Matrix& M, std::size_t s, std::size_t t, double c, double sn) {
  const std::size_t n = M.rows;
  for (std::size_t p = 0; p < n; ++p) {
    const double a = M(s, p), b = M(t, p);
    M(s, p) = c * a + sn * b, M(t, p) = -sn * a + c * b;
  }
  for (std::size_t p = 0; p < n; ++p) {
    const double a = M(p, s), b = M(p, t);
    M(p, s) = c * a + sn * b, M(p, t) = -sn * a + c * b;
  }
}

// One Jacobi sweep over all pairs (O and U updated); returns the largest gain of a single rotation.
double jacobi_sweep(std::vector<Matrix>& O, Matrix& U) {
  const std::size_t na = U.rows;
  double gain_max = 0;
  for (std::size_t s = 0; s < na; ++s)
    for (std::size_t t = s + 1; t < na; ++t) {
      double A = 0, B = 0;
      for (const Matrix& M : O) {
        const double d = M(s, s) - M(t, t), x = M(s, t);
        A += x * x - 0.25 * d * d;
        B += x * d;
      }
      const double R = std::hypot(A, B);
      if (R == 0) continue;
      const double gain = A + R;
      const double theta = 0.25 * std::atan2(B, -A);
      if (theta == 0) continue;
      gain_max = std::max(gain_max, gain);
      const double c = std::cos(theta), sn = std::sin(theta);
      for (Matrix& M : O) rotate(M, s, t, c, sn);
      for (std::size_t p = 0; p < na; ++p) {
        const double a = U(p, s), b = U(p, t);
        U(p, s) = c * a + sn * b, U(p, t) = -sn * a + c * b;
      }
    }
  return gain_max;
}

// Gradient g_p = dF/dx_p and Hessian H_pq of F(exp(X)^T O exp(X)) at X = 0, with X antisymmetric, X_st = x_p =
// -X_ts for the pair p = (s, t), s < t (formulae at the top of the file).
void gradient_hessian(const std::vector<Matrix>& O, std::size_t n, std::vector<double>& g, Matrix& H) {
  std::vector<std::pair<std::size_t, std::size_t>> pr;
  for (std::size_t s = 0; s < n; ++s)
    for (std::size_t t = s + 1; t < n; ++t) pr.emplace_back(s, t);
  const std::size_t np = pr.size();
  g.assign(np, 0.0);
  H = Matrix(np, np);
  auto d = [](std::size_t a, std::size_t b) { return a == b ? 1.0 : 0.0; };
  for (const Matrix& M : O) {
    // B(p, q) = 2 sum_i O_ii [(O E_p E_q)_ii - (E_p O E_q)_ii]
    auto bpq = [&](std::size_t s, std::size_t t, std::size_t u, std::size_t w) {
      const double first = d(t, u) * M(w, w) * M(w, s) - d(t, w) * M(u, u) * M(u, s) - d(s, u) * M(w, w) * M(w, t) + d(s, w) * M(u, u) * M(u, t);
      const double second = d(s, w) * M(s, s) * M(t, u) - d(s, u) * M(s, s) * M(t, w) - d(t, w) * M(t, t) * M(s, u) + d(t, u) * M(t, t) * M(s, w);
      return 2 * (first - second);
    };
    for (std::size_t p = 0; p < np; ++p) {
      const auto [s, t] = pr[p];
      g[p] += -4 * M(s, t) * (M(s, s) - M(t, t));
      for (std::size_t q = 0; q < np; ++q) {
        const auto [u, w] = pr[q];
        if (s != u && s != w && t != u && t != w) continue;  // no shared orbital: every term vanishes
        H(p, q) += 8 * M(s, t) * M(u, w) * (d(s, u) - d(s, w) - d(t, u) + d(t, w)) + bpq(s, t, u, w) + bpq(u, w, s, t);
      }
    }
  }
}

// exp(X) of the antisymmetric n x n X given by the pair vector x (X_st = x_p, s < t): scaling and squaring of the
// Taylor series, then symmetric re-orthonormalisation (removes the rounding of the series).
Matrix rotation_from_pairs(const std::vector<double>& x, std::size_t n) {
  Matrix X(n, n);
  std::size_t p = 0;
  for (std::size_t s = 0; s < n; ++s)
    for (std::size_t t = s + 1; t < n; ++t, ++p) X(s, t) = x[p], X(t, s) = -x[p];
  double nrm = 0;
  for (double v : X.a) nrm = std::max(nrm, std::abs(v));
  nrm *= static_cast<double>(n);
  int squarings = 0;
  while (nrm > 0.05) nrm *= 0.5, ++squarings;
  const double scale = std::ldexp(1.0, -squarings);
  for (double& v : X.a) v *= scale;
  Matrix E(n, n), term(n, n);
  for (std::size_t i = 0; i < n; ++i) E(i, i) = term(i, i) = 1.0;
  for (int k = 1; k <= 12; ++k) {
    term = la::gemm(term, false, X, false);
    for (double& v : term.a) v /= k;
    la::axpy(E, 1.0, term);
  }
  for (int k = 0; k < squarings; ++k) E = la::gemm(E, false, E, false);
  std::vector<double> w;
  const Matrix V = la::eigh(la::gemm(E, true, E, false), w);
  Matrix Sm(n, n);  // (E^T E)^-1/2
  for (std::size_t r = 0; r < n; ++r)
    for (std::size_t c = 0; c < n; ++c) {
      double s = 0;
      for (std::size_t k = 0; k < n; ++k) s += V(r, k) * V(c, k) / std::sqrt(w[k]);
      Sm(r, c) = s;
    }
  return la::gemm(E, false, Sm, false);
}

// F after the rotation R: sum_k sum_i ((R^T O_k R)_ii)^2
double functional_after(const std::vector<Matrix>& O, const Matrix& R) {
  double f = 0;
  for (const Matrix& M : O) {
    const Matrix MR = la::gemm(M, false, R, false);
    for (std::size_t i = 0; i < R.cols; ++i) {
      double x = 0;
      for (std::size_t r = 0; r < R.rows; ++r) x += R(r, i) * MR(r, i);
      f += x * x;
    }
  }
  return f;
}

void apply_rotation(std::vector<Matrix>& O, Matrix& U, const Matrix& R) {
  for (Matrix& M : O) M = la::gemm(R, true, la::gemm(M, false, R, false), false);
  U = la::gemm(U, false, R, false);
}

// Second-order step near a stationary point (see the top of the file): the Newton step in the directions of negative
// curvature (backtracking until F rises), then, if the Hessian has a direction of non-negative curvature, a line search
// along the eigenvector of its largest eigenvalue (a saddle point or a nearly flat direction). Returns true when F rose
// by more than tol in total.
bool second_order_step(std::vector<Matrix>& O, Matrix& U, double tol) {
  const std::size_t n = U.rows;
  if (n < 2) return false;
  std::vector<double> g, w;
  Matrix H;
  gradient_hessian(O, n, g, H);
  const Matrix V = la::eigh(H, w);  // ascending
  const std::size_t np = g.size();
  const double hmax = std::max(std::abs(w.front()), std::abs(w.back())), flat = kFlat * hmax;
  const double F0 = functional(O);
  double F = F0;
  // Newton: x = -sum_k v_k (v_k . g) / w_k over w_k < -flat
  std::vector<double> x(np, 0.0);
  bool any = false;
  for (std::size_t k = 0; k < np; ++k) {
    if (w[k] >= -flat) continue;
    double vg = 0;
    for (std::size_t p = 0; p < np; ++p) vg += V(p, k) * g[p];
    for (std::size_t p = 0; p < np; ++p) x[p] -= V(p, k) * vg / w[k];
    any = true;
  }
  if (any) {
    double xn = 0;
    for (double v : x) xn = std::max(xn, std::abs(v));
    double a = xn > kMaxStep ? kMaxStep / xn : 1.0;
    for (int k = 0; k < 30; ++k, a *= 0.5) {
      std::vector<double> xs(np);
      for (std::size_t p = 0; p < np; ++p) xs[p] = a * x[p];
      const Matrix R = rotation_from_pairs(xs, n);
      const double Fn = functional_after(O, R);
      if (Fn > F) {
        apply_rotation(O, U, R);
        F = Fn;
        break;
      }
    }
  }
  // non-negative curvature: line search along the top eigenvector (both signs, steps pi/4 2^-k)
  if (w.back() >= -flat) {
    std::vector<double> v(np);
    for (std::size_t p = 0; p < np; ++p) v[p] = V(p, np - 1);
    double best = F, best_a = 0;
    for (int k = 0; k <= 40; ++k)
      for (double sg : {1.0, -1.0}) {
        const double a = sg * std::ldexp(std::atan(1.0), -k);
        std::vector<double> xs(np);
        for (std::size_t p = 0; p < np; ++p) xs[p] = a * v[p];
        const double Fn = functional_after(O, rotation_from_pairs(xs, n));
        if (Fn > best) best = Fn, best_a = a;
      }
    if (best - F > tol) {  // a rounding-level gain along an exactly flat direction (a symmetry) is not taken
      std::vector<double> xs(np);
      for (std::size_t p = 0; p < np; ++p) xs[p] = best_a * v[p];
      apply_rotation(O, U, rotation_from_pairs(xs, n));
      F = best;
    }
  }
  return F - F0 > tol;
}

}  // namespace

LocalizedOrbitals localize_occupied(SCF& scf, const Result& hf, const LocalizeOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (opt.spin < 0) {
    if (w.unrestricted || w.restricted_open || w.nalpha != w.nbeta)
      throw std::invalid_argument("localize_occupied: only restricted closed-shell references are supported without LocalizeOptions::spin "
                                  "(set spin = 0 or 1 for an unrestricted reference)");
  } else if (opt.spin > 1 || !w.unrestricted) {
    throw std::invalid_argument("localize_occupied: spin = 0 / 1 needs an unrestricted reference (and nothing else than 0 or 1)");
  }
  if (!hf.converged) throw std::invalid_argument("localize_occupied: the SCF did not converge");
  const int s = opt.spin < 0 ? 0 : opt.spin;
  const int nocc = s == 0 ? w.nalpha : w.nbeta, nfc = opt.frozen_core;
  if (nfc < 0 || nfc >= nocc) throw std::invalid_argument("localize_occupied: bad number of frozen core orbitals");
  const std::size_t nbf = w.nbf, na = static_cast<std::size_t>(nocc - nfc);
  const Molecule& mol = scf.molecule();
  const bite::Basis& basis = scf.basis();
  const Matrix& C0 = w.C[s];

  Matrix Ca(nbf, na);
  for (std::size_t m = 0; m < nbf; ++m)
    for (std::size_t i = 0; i < na; ++i) Ca(m, i) = C0(m, nfc + i);

  const std::vector<double> r1 = bite::multipole(basis, kOrigin, 1);  // x, y, z
  const std::vector<int> atom = function_atoms(basis, mol);
  std::vector<Matrix> O;
  if (opt.method == Localization::Boys)
    for (int k = 0; k < 3; ++k) O.push_back(project(&r1[k * nbf * nbf], nbf, Ca));
  else
    O = mulliken(Ca, scf.overlap(), atom, mol.atoms.size());

  LocalizedOrbitals out;
  out.functional_canonical = functional(O);
  Matrix U(na, na);
  for (std::size_t i = 0; i < na; ++i) U(i, i) = 1.0;

  double F = out.functional_canonical;
  double gain_prev = std::numeric_limits<double>::infinity();
  for (int sweep = 1; sweep <= opt.max_sweeps; ++sweep) {
    const double gain_max = jacobi_sweep(O, U);
    F = functional(O);
    out.sweeps = sweep;
    const double tol = opt.conv * std::max(1.0, F);
    const bool done = gain_max < tol, stalled = gain_max < kNear * std::max(1.0, F) && gain_max > 0.5 * gain_prev;
    gain_prev = gain_max;
    if (!done && !stalled) continue;  // Jacobi sweeps alone while they make progress
    // Converged by the pair test (stability check) or stalled near a stationary point: second-order step on the
    // whole orbital Hessian (see the top of the file).
    const bool moved = second_order_step(O, U, tol);
    F = functional(O);
    if (done && !moved) {  // no pair rotation and no Hessian direction raises F by more than tol
      out.converged = true;
      break;
    }
    gain_prev = std::numeric_limits<double>::infinity();
  }
  if (!out.converged) throw std::runtime_error("localize_occupied: the Jacobi sweeps did not converge");
  out.functional = F;
  out.U = U;

  const Matrix L = la::gemm(Ca, false, U, false);
  out.C = Matrix(nbf, static_cast<std::size_t>(nocc));
  for (std::size_t m = 0; m < nbf; ++m) {
    for (int i = 0; i < nfc; ++i) out.C(m, i) = C0(m, i);
    for (std::size_t i = 0; i < na; ++i) out.C(m, nfc + i) = L(m, i);
  }

  // per-orbital diagnostics of the localised orbitals
  const std::vector<double> r2 = bite::multipole(basis, kOrigin, 2);  // xx, xy, xz, yy, yz, zz
  std::vector<Matrix> R1, R2;
  for (int k = 0; k < 3; ++k) R1.push_back(project(&r1[k * nbf * nbf], nbf, L));
  const int diag2[3] = {bite::cart_index(2, 0, 0), bite::cart_index(0, 2, 0), bite::cart_index(0, 0, 2)};
  for (int k : diag2) R2.push_back(project(&r2[static_cast<std::size_t>(k) * nbf * nbf], nbf, L));
  const std::vector<Matrix> Q = mulliken(L, scf.overlap(), atom, mol.atoms.size());
  out.centroid.resize(na), out.spread.resize(na), out.charges.assign(na, std::vector<double>(mol.atoms.size()));
  for (std::size_t i = 0; i < na; ++i) {
    double r2sum = 0, c2 = 0;
    for (int k = 0; k < 3; ++k) {
      out.centroid[i][k] = R1[k](i, i);
      c2 += R1[k](i, i) * R1[k](i, i);
      r2sum += R2[k](i, i);
    }
    out.spread[i] = r2sum - c2;
    for (std::size_t A = 0; A < Q.size(); ++A) out.charges[i][A] = Q[A](i, i);
  }
  return out;
}

}  // namespace dusk
