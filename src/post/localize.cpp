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
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "dusk/local.hpp"

namespace dusk {
namespace {

constexpr std::array<double, 3> kOrigin{0.0, 0.0, 0.0};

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
  for (int sweep = 1; sweep <= opt.max_sweeps; ++sweep) {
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
    F = functional(O);
    out.sweeps = sweep;
    if (gain_max < opt.conv * std::max(1.0, F)) {
      out.converged = true;
      break;
    }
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
