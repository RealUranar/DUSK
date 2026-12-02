// Local MP2 / CCSD / (T) with local natural orbitals, cluster-in-molecule style (issue #10, stages 1-5): closed shell
// (with unrelaxed densities, stage 5a) and, further down (local_correlation_open_shell), UHF in spin orbitals (5b, 5c).
// The scheme and the references are at the top of include/dusk/local.hpp; the staged plan is in docs/HANDOVER.md.
//
// Indices: i, j, k, l localised active occupied orbitals (o); a, b, c virtual orbitals (canonical or, inside the space
// of one localised orbital, semicanonical LNOs). K[i][a][j][b] = (ia|jb), amplitudes T[i][j][a][b] (alpha-beta).
// Full-molecule MP2 in the localised occupied orbitals (full_lmp2): the canonical amplitudes turned to the localised
// orbitals, which is the solution of the local MP2 equations of Pulay, Saebo (1986) for all pairs and the full virtual
// space.  e_ij = sum_ab K_iajb (2 T_ijab - T_ijba), E_i = sum_j e_ij.
// Density fitting (stage 4, aux_basis): (pq|rs) = sum_P B_pq^P B_rs^P (src/post/df_ints.hpp) for the full-molecule
// (ia|jb) and for every cluster; with a domain the cluster is fitted with the auxiliary functions on its domain atoms
// only (local fitting domain, metric of that subset).
// Virtual density of orbital i, from its strong pairs: D(i) = sum_{j strong} sym(T^ij^T X^ij + T^ij X^ij^T), T^ij the
// v x v matrix [a][b], X^ij = 2 T^ij - T^ij^T. Summed over i with all pairs it is the spin-summed MP2 virtual density
// (pyscf's rmp2 make_rdm1 vv block).
//
// Cluster of i (stage 2): occupied = the localised orbitals S(i) = {i} + strong partners, virtual = the LNOs of i.
// Both are semicanonicalised (occupied: eigenvectors V of the Fock block over S(i)), MP2 and CCSD are solved in the
// semicanonical basis and the energy of i is taken with the first occupied index turned back to the localised orbital:
//   E_i = sum_j sum_ab Kr_jab (2 tr_jab - tr_jba),  Kr_jab = sum_k V_ik (ka|jb),  tr_jab = sum_k V_ik tau_kjab
// (j, a, b semicanonical: the sum over j is invariant under the rotation of j).
// Atomic domain (domain_threshold > 0): the cluster orbitals C (nbf x n) are fitted in the basis functions d of the
// domain atoms, C_d = S_dd^-1 S_d. C (least squares in the overlap metric), the occupied ones orthonormalised
// (Loewdin), the virtual ones orthogonalised to them and orthonormalised (Loewdin), the Fock blocks taken from the AO
// Fock matrix restricted to d (the occupied-virtual block is neglected), then the cluster integrals come from the AO
// integrals of the domain basis only. Li, Piecuch, Gour, Li, J. Chem. Phys. 131, 114109 (2009) build cluster orbitals
// in an atom subset the same way in spirit; nothing was copied.
// Singles correction of the CCSD density (option density_singles_correction -> D_ccsd_corrected, 2026-12-02;
// experimental: better at tight thresholds, worse at some loose ones, numbers in local.hpp). Water dimer def2-SVP: the
// occupied-virtual block of the truncated D_ccsd (its t1 and Lambda1 terms; the Lambda2 terms behave like MP2)
// converges much more slowly with lno_threshold than the energy; the t1 of i in its cluster depends on the singles and pairs of the other orbitals,
// which the LNOs of i describe poorly, and adding the exact t1 direction of i to its LNOs did not help (measured; see
// docs/HANDOVER.md). Remedy in the spirit of the MP2 energy correction: a cheap model of the singles, the CCSD T1
// equation with T2 = MP2 amplitudes kept to the terms linear in T1 (model_singles), solved once for the whole molecule
// (turned to the localised orbitals: s_i) and once in each cluster (first index turned to i: s_i^cl, in the LNOs). At
// second order the spin-summed ov block is t1 + Lambda1 / 2 with Lambda1 = 2 t1 (the factor 2 of E = 2 f_ia t_ia, as
// Lambda2 = 2 t2 - t2^T for MP2), i.e. 2 t1, so D += 2 sym(|i> s_i - |i> s_i^cl) (AO, spin-summed; a factor 1 was also
// measured: dimer lno 1e-6 dipole error 7.0e-4 au against 2.8e-4 au with 2). Without truncation s_i^cl = s_i.
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <bite/basis.hpp>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "dusk/local.hpp"
#include "post/cc_internal.hpp"
#include "post/df_ints.hpp"
#include "post/spin_ints.hpp"
#include "post/mo_integrals.hpp"

namespace dusk {
namespace {

using Vec = std::vector<double>;
using Idx = std::vector<std::size_t>;

struct Lmp2 {
  Vec K;     // [i][a][j][b] = (ia|jb), localised occupied
  Vec T;     // [i][j][a][b]
  Matrix e;  // e_ij
};

// X [p][rest] (p = 0..o-1, rest = X.size() / o) -> sum_k U_kp X [k][rest]
void rotate_first(Vec& X, const Matrix& U) {
  const std::size_t o = U.rows;
  Matrix M;
  M.rows = o, M.cols = X.size() / o, M.a = std::move(X);
  X = std::move(la::gemm(U, true, M, false).a);
}
// X [outer][q][inner] with q = 0..o-1: q -> sum_l U_lq X [outer][l][inner]
void rotate_middle(Vec& X, const Matrix& U, std::size_t inner) {
  const std::size_t o = U.rows, outer = X.size() / (o * inner);
  Matrix blk(o, inner);
  for (std::size_t r = 0; r < outer; ++r) {
    double* x = &X[r * o * inner];
    std::copy(x, x + o * inner, blk.a.begin());
    const Matrix y = la::gemm(U, true, blk, false);
    std::copy(y.a.begin(), y.a.end(), x);
  }
}

// MP2 of the whole molecule in the localised occupied orbitals. With every pair and the full canonical virtual space
// the local MP2 equations (Pulay, Saebo 1986; stages 1-3 solved them iteratively) have the canonical MP2 amplitudes,
// turned to the localised occupied orbitals, as their solution: T_ij = sum_kl U_ki U_lj T_kl(canonical). That is what
// is computed here (non-iterative, exact). Kc [k][a][l][b] in the canonical active occupied orbitals (eo), virtual ev;
// L = C_canonical U.
Lmp2 full_lmp2(Vec Kc, const Vec& eo, const Vec& ev, const Matrix& U) {
  Timer tm("local_mp2_full");
  const std::size_t o = eo.size(), v = ev.size(), vv = v * v;
  Lmp2 r;
  r.T.assign(o * o * vv, 0.0);
  for (std::size_t k = 0; k < o; ++k)
    for (std::size_t l = 0; l < o; ++l)
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b)
          r.T[((k * o + l) * v + a) * v + b] = Kc[((k * v + a) * o + l) * v + b] / (eo[k] + eo[l] - ev[a] - ev[b]);
  rotate_first(r.T, U);
  rotate_middle(r.T, U, vv);
  rotate_first(Kc, U);
  rotate_middle(Kc, U, v);
  r.K = std::move(Kc);
  r.e = Matrix(o, o);
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j) {
      double s = 0;
      for (std::size_t a = 0; a < v; ++a)
        for (std::size_t b = 0; b < v; ++b)
          s += r.K[((i * v + a) * o + j) * v + b] * (2 * r.T[((i * o + j) * v + a) * v + b] - r.T[((i * o + j) * v + b) * v + a]);
      r.e(i, j) = s;
    }
  return r;
}

// Virtual density D(i) of localised orbital i from its pairs ij, j in S (see the top of the file).
Matrix virtual_density(const Vec& T, std::size_t o, std::size_t v, std::size_t i, const Idx& S) {
  Matrix D(v, v);
  Matrix Tij(v, v), X(v, v);
  for (std::size_t j : S) {
    const double* t = &T[((i * o + j) * v) * v];
    std::copy(t, t + v * v, Tij.a.begin());
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t b = 0; b < v; ++b) X(a, b) = 2 * Tij(a, b) - Tij(b, a);
    la::axpy(D, 1.0, la::gemm(Tij, true, X, false));
    la::axpy(D, 1.0, la::gemm(Tij, false, X, true));
  }
  for (std::size_t a = 0; a < v; ++a)
    for (std::size_t b = 0; b < a; ++b) D(a, b) = D(b, a) = 0.5 * (D(a, b) + D(b, a));
  return D;
}

Matrix columns(const Matrix& C, std::size_t first, std::size_t count) {
  Matrix out(C.rows, count);
  for (std::size_t r = 0; r < C.rows; ++r)
    for (std::size_t c = 0; c < count; ++c) out(r, c) = C(r, first + c);
  return out;
}

Matrix pick_columns(const Matrix& C, const Idx& cols) {
  Matrix out(C.rows, cols.size());
  for (std::size_t r = 0; r < C.rows; ++r)
    for (std::size_t c = 0; c < cols.size(); ++c) out(r, c) = C(r, cols[c]);
  return out;
}

Matrix sub_matrix(const Matrix& A, const Idx& rows, const Idx& cols) {
  Matrix out(rows.size(), cols.size());
  for (std::size_t r = 0; r < rows.size(); ++r)
    for (std::size_t c = 0; c < cols.size(); ++c) out(r, c) = A(rows[r], cols[c]);
  return out;
}

// A^p for a symmetric positive definite A (p = -1 or -1/2); throws when A is (nearly) singular.
Matrix spd_power(const Matrix& A, double p, const char* what) {
  Vec w;
  const Matrix U = la::eigh(A, w);
  if (w.empty() || w.front() < 1e-10)
    throw std::runtime_error(std::string("local_correlation: ") + what + " is (nearly) singular, smallest eigenvalue " +
                             std::to_string(w.empty() ? 0.0 : w.front()) + " (domain too small?)");
  const std::size_t n = A.rows;
  Matrix X(n, n);
  for (std::size_t r = 0; r < n; ++r)
    for (std::size_t c = 0; c < n; ++c) {
      double s = 0;
      for (std::size_t k = 0; k < n; ++k) s += U(r, k) * std::pow(w[k], p) * U(c, k);
      X(r, c) = s;
    }
  return X;
}

// Atom of each shell: the atom at its centre.
std::vector<int> shell_atoms(const bite::Basis& basis, const Molecule& mol) {
  std::vector<int> atom(basis.nshell(), -1);
  for (std::size_t s = 0; s < basis.nshell(); ++s) {
    const bite::ShellView sh = basis.shell(s);
    double dmin = std::numeric_limits<double>::max();
    for (std::size_t A = 0; A < mol.atoms.size(); ++A) {
      const auto& p = mol.atoms[A].position;
      const double d = std::hypot(sh.center[0] - p[0], sh.center[1] - p[1], sh.center[2] - p[2]);
      if (d < dmin) dmin = d, atom[s] = static_cast<int>(A);
    }
    if (atom[s] < 0 || dmin > 1e-6)
      throw std::invalid_argument("local_correlation: a basis shell is not centred on an atom (domains need atoms)");
  }
  return atom;
}

// The orbitals and Fock blocks of one cluster in the basis its integrals are computed in.
struct ClusterBasis {
  bite::Basis basis;
  Matrix Co, Cv;     // nb x no, nb x nv: orthonormal, not yet semicanonical
  Matrix foo, fvv;   // Fock blocks over Co and Cv
  int natoms = 0;
  std::vector<bool> atoms_in;  // domain atoms (empty: no domain, all atoms)
  Idx funcs;                   // the basis functions of `basis` in the full basis (empty: no domain, all of them)
};

// The shells of `basis` on the atoms marked in `in` (shell_atom: atom of each shell), in their original order.
bite::Basis subset_basis(const bite::Basis& basis, const std::vector<int>& shell_atom, const std::vector<bool>& in) {
  std::vector<bite::Shell> shells;
  const auto input = basis.input_shells();
  for (std::size_t s = 0; s < basis.nshell(); ++s)
    if (in[shell_atom[s]]) shells.push_back(input[s]);
  return bite::Basis(std::move(shells), basis.angular(), basis.normalization());
}

// Domain of the cluster orbitals Co (localised occupied of the cluster) and Cv (its LNOs), see the top of the file.
ClusterBasis project_to_domain(const SCF& scf, const Matrix& Fao, const std::vector<int>& shell_atom, const Matrix& Co,
                               const Matrix& Cv, double threshold) {
  const bite::Basis& full = scf.basis();
  const Matrix& S = scf.overlap();
  const std::size_t nbf = full.nbf(), natom = scf.molecule().atoms.size(), no = Co.cols, nv = Cv.cols;
  std::vector<int> fatom(nbf);
  for (std::size_t s = 0; s < full.nshell(); ++s) {
    const bite::ShellView sh = full.shell(s);
    for (int f = 0; f < sh.nfunc; ++f) fatom[sh.offset + f] = shell_atom[s];
  }
  // Mulliken gross populations q_A,p = sum_{mu on A} C_mu,p (S C)_mu,p, largest |q| over the occupied orbitals of the
  // cluster (the LNOs are not used: on butane every atom carried 1e-2 of some LNO, the domain was never smaller)
  std::vector<double> qmax(natom, 0.0);
  {
    const Matrix SC = la::gemm(S, false, Co, false);
    for (std::size_t p = 0; p < no; ++p) {
      std::vector<double> q(natom, 0.0);
      for (std::size_t mu = 0; mu < nbf; ++mu) q[fatom[mu]] += Co(mu, p) * SC(mu, p);
      for (std::size_t A = 0; A < natom; ++A) qmax[A] = std::max(qmax[A], std::abs(q[A]));
    }
  }
  std::vector<bool> in(natom);
  ClusterBasis cb{full, {}, {}, {}, {}, 0, {}, {}};
  for (std::size_t A = 0; A < natom; ++A)
    if ((in[A] = qmax[A] >= threshold)) ++cb.natoms;
  Idx d;
  for (std::size_t s = 0; s < full.nshell(); ++s)
    if (in[shell_atom[s]]) {
      const bite::ShellView sh = full.shell(s);
      for (int f = 0; f < sh.nfunc; ++f) d.push_back(sh.offset + f);
    }
  cb.basis = subset_basis(full, shell_atom, in);
  cb.atoms_in = in;
  cb.funcs = d;
  if (cb.basis.nbf() != d.size()) throw std::logic_error("local_correlation: domain basis size mismatch");
  Idx all(nbf);
  for (std::size_t m = 0; m < nbf; ++m) all[m] = m;
  const Matrix Sdd = sub_matrix(S, d, d), Sdinv = spd_power(Sdd, -1.0, "the domain overlap");
  const Matrix P = la::gemm(Sdinv, false, sub_matrix(S, d, all), false);  // nd x nbf
  // occupied: fit, Loewdin
  Matrix A = la::gemm(P, false, Co, false);
  cb.Co = la::gemm(A, false, spd_power(la::gemm(A, true, la::gemm(Sdd, false, A, false), false), -0.5, "the projected occupied overlap"), false);
  // virtual: fit, remove the occupied part, canonical orthogonalisation (any orthonormal basis of the span will do:
  // it is semicanonicalised afterwards); directions whose overlap eigenvalue falls below kVirtualDrop are dropped
  constexpr double kVirtualDrop = 1e-6;
  Matrix B = la::gemm(P, false, Cv, false);
  la::axpy(B, -1.0, la::gemm(cb.Co, false, la::gemm(cb.Co, true, la::gemm(Sdd, false, B, false), false), false));
  cb.Cv = la::gemm(B, false, la::orthogonalizer(la::gemm(B, true, la::gemm(Sdd, false, B, false), false), kVirtualDrop), false);
  const Matrix Fdd = sub_matrix(Fao, d, d);
  cb.foo = la::gemm(cb.Co, true, la::gemm(Fdd, false, cb.Co, false), false);
  cb.fvv = la::gemm(cb.Cv, true, la::gemm(Fdd, false, cb.Cv, false), false);
  (void)nv;
  return cb;
}

// E_i (see the top): K [k][a][j][b] and tau [k][j][a][b] semicanonical (no occupied, nv virtual), row I of V.
double central_energy(const Vec& K, const Vec& tau, const Matrix& V, std::size_t I, std::size_t no, std::size_t nv) {
  const std::size_t vv = nv * nv;
  Vec Kr(no * vv, 0.0), tr(no * vv, 0.0);  // [j][a][b]
  for (std::size_t k = 0; k < no; ++k) {
    const double f = V(I, k);
    for (std::size_t j = 0; j < no; ++j)
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) {
          Kr[(j * nv + a) * nv + b] += f * K[((k * nv + a) * no + j) * nv + b];
          tr[(j * nv + a) * nv + b] += f * tau[((k * no + j) * nv + a) * nv + b];
        }
  }
  double e = 0;
  for (std::size_t j = 0; j < no; ++j)
    for (std::size_t a = 0; a < nv; ++a)
      for (std::size_t b = 0; b < nv; ++b) e += Kr[(j * nv + a) * nv + b] * (2 * tr[(j * nv + a) * nv + b] - tr[(j * nv + b) * nv + a]);
  return e;
}

// Central-orbital share of the spin-summed unrelaxed MP2 correlation density of a semicanonical cluster (stage 5a),
// (no + nv) x (no + nv), symmetric. MP2 Lagrangian L = sum K_kjab (2 t_kjab - t_kjba) + sum Lam_kjab Omega_kjab with
// Omega = K + [f, t]; its multipliers are Lam = X = 2 t - t^T (for each kj, t^T: a and b swapped) and dL/df is
//   gamma_vv = sum_kj (Lam_kj t_kj^T + Lam_kj^T t_kj),   gamma_oo(p, q) = -sum_j (Lam_qj . t_pj + Lam_jq . t_jp)
// (. = sum over ab). The share of the central orbital c (row I of V) projects the first occupied index of Lam:
// Lam_kj -> V_Ik Lr_j, Lr_j = sum_k V_Ik X_kj, so with tr_j = sum_k V_Ik t_kj
//   gamma_vv = sum_j (Lr_j tr_j^T + Lr_j^T tr_j),   gamma_oo(p, q) = -V_Iq sum_j Lr_j . t_pj - Lr_q . tr_p.
// Summed over the rows of an orthogonal V this is the whole MP2 density (the Lam projections add up to Lam).
Matrix mp2_central_density(const Vec& t, const Matrix& V, std::size_t I, std::size_t no, std::size_t nv) {
  const std::size_t vv = nv * nv, n = no + nv;
  Vec Lr(no * vv, 0.0), tr(no * vv, 0.0);  // [j][a][b]
  for (std::size_t k = 0; k < no; ++k) {
    const double f = V(I, k);
    if (f == 0.0) continue;
    for (std::size_t j = 0; j < no; ++j)
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) {
          const double tab = t[((k * no + j) * nv + a) * nv + b], tba = t[((k * no + j) * nv + b) * nv + a];
          Lr[(j * nv + a) * nv + b] += f * (2 * tab - tba);
          tr[(j * nv + a) * nv + b] += f * tab;
        }
  }
  Matrix G(n, n);
  Matrix Lj(nv, nv), Tj(nv, nv);
  for (std::size_t j = 0; j < no; ++j) {
    std::copy(&Lr[j * vv], &Lr[j * vv] + vv, Lj.a.begin());
    std::copy(&tr[j * vv], &tr[j * vv] + vv, Tj.a.begin());
    const Matrix A = la::gemm(Lj, false, Tj, true), B = la::gemm(Lj, true, Tj, false);
    for (std::size_t a = 0; a < nv; ++a)
      for (std::size_t b = 0; b < nv; ++b) G(no + a, no + b) += A(a, b) + B(a, b);
  }
  for (std::size_t p = 0; p < no; ++p) {
    double s = 0;  // sum_j Lr_j . t_pj
    for (std::size_t j = 0; j < no; ++j)
      for (std::size_t ab = 0; ab < vv; ++ab) s += Lr[j * vv + ab] * t[(p * no + j) * vv + ab];
    for (std::size_t q = 0; q < no; ++q) {
      double x = 0;  // Lr_q . tr_p
      for (std::size_t ab = 0; ab < vv; ++ab) x += Lr[q * vv + ab] * tr[p * vv + ab];
      G(p, q) -= V(I, q) * s + x;
    }
  }
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < p; ++q) G(p, q) = G(q, p) = 0.5 * (G(p, q) + G(q, p));
  return G;
}

// D (nbf x nbf) += Cc gam Cc^T, Cc in the basis functions `funcs` of the full basis (empty: all of them).
void add_share(Matrix& D, const Matrix& Cc, const Matrix& gam, const Idx& funcs) {
  const Matrix X = la::gemm(Cc, false, la::gemm(gam, false, Cc, true), false);
  if (funcs.empty()) {
    la::axpy(D, 1.0, X);
    return;
  }
  for (std::size_t r = 0; r < funcs.size(); ++r)
    for (std::size_t c = 0; c < funcs.size(); ++c) D(funcs[r], funcs[c]) += X(r, c);
}

// MP2 amplitudes [k][j][a][b] in a semicanonical basis from K [k][a][j][b].
Vec mp2_amplitudes(const Vec& K, const Vec& eo, const Vec& ev) {
  const std::size_t no = eo.size(), nv = ev.size();
  Vec t(no * no * nv * nv);
  for (std::size_t k = 0; k < no; ++k)
    for (std::size_t j = 0; j < no; ++j)
      for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b)
          t[((k * no + j) * nv + a) * nv + b] = K[((k * nv + a) * no + j) * nv + b] / (eo[k] + eo[j] - ev[a] - ev[b]);
  return t;
}

// Model singles for the singles correction of the CCSD density (see the top of the file), [k][a] over active occupied
// k and virtual a of one semicanonical (or canonical) orbital set: the closed-shell CCSD T1 equation (Hirata et al. 2004
// in pyscf's rccsd form, see cc_rhf.cpp) with T2 fixed at the MP2 amplitudes t, kept to the terms linear in T1:
//   (e_k - e_a) t_ka = sum_lcd (2 (ld|ac) - (lc|ad)) t_kl^cd - sum_lmc (2 (mc|lk) - (lc|mk)) t_lm^ac
//                      + sum_lc (2 (lc|ka) - (lk|ac)) t_lc.
// ovvv [l][d][a][c] = (ld|ac), ovoo [m][c][l][k] = (mc|lk), ovov [l][c][k][a] = (lc|ka), oovv [l][k][a][c] = (lk|ac),
// t [k][l][c][d]. Solved by Jacobi iterations to 1e-12 (std::runtime_error after 200).
Matrix model_singles(const Vec& ovvv, const Vec& ovoo, const Vec& ovov, const Vec& oovv, const Vec& t, const Vec& eo, const Vec& ev) {
  const std::size_t o = eo.size(), v = ev.size(), ov = o * v;
  Matrix W(o * v * v, v);  // [l c d][a] = 2 (ld|ac) - (lc|ad)
  for (std::size_t l = 0; l < o; ++l)
    for (std::size_t c = 0; c < v; ++c)
      for (std::size_t d = 0; d < v; ++d)
        for (std::size_t a = 0; a < v; ++a)
          W((l * v + c) * v + d, a) = 2 * ovvv[((l * v + d) * v + a) * v + c] - ovvv[((l * v + c) * v + a) * v + d];
  Matrix Tm;
  Tm.rows = o, Tm.cols = o * v * v, Tm.a = t;
  Matrix R = la::gemm(Tm, false, W, false);  // o x v, the T2-driven right-hand side
  for (std::size_t k = 0; k < o; ++k)
    for (std::size_t a = 0; a < v; ++a) {
      double x = 0;
      for (std::size_t l = 0; l < o; ++l)
        for (std::size_t m = 0; m < o; ++m)
          for (std::size_t c = 0; c < v; ++c)
            x += (2 * ovoo[((m * v + c) * o + l) * o + k] - ovoo[((l * v + c) * o + m) * o + k]) * t[((l * o + m) * v + a) * v + c];
      R(k, a) -= x;
    }
  Matrix A(ov, ov);  // [k a][l c] = 2 (lc|ka) - (lk|ac)
  for (std::size_t k = 0; k < o; ++k)
    for (std::size_t a = 0; a < v; ++a)
      for (std::size_t l = 0; l < o; ++l)
        for (std::size_t c = 0; c < v; ++c)
          A(k * v + a, l * v + c) = 2 * ovov[((l * v + c) * o + k) * v + a] - oovv[((l * o + k) * v + a) * v + c];
  Matrix s(ov, 1);
  for (std::size_t k = 0; k < o; ++k)
    for (std::size_t a = 0; a < v; ++a) s.a[k * v + a] = R(k, a) / (eo[k] - ev[a]);
  for (int it = 0; it < 200; ++it) {
    const Matrix As = la::gemm(A, false, s, false);
    double dmax = 0;
    for (std::size_t k = 0; k < o; ++k)
      for (std::size_t a = 0; a < v; ++a) {
        const double x = (R(k, a) + As.a[k * v + a]) / (eo[k] - ev[a]);
        dmax = std::max(dmax, std::abs(x - s.a[k * v + a]));
        s.a[k * v + a] = x;
      }
    if (dmax < 1e-12) {
      Matrix out(o, v);
      out.a = std::move(s.a);
      return out;
    }
  }
  throw std::runtime_error("local_correlation: the model singles of the density correction did not converge");
}

// ---- open shell (stage 5b): UHF reference, spin orbitals ----
// Localised active occupied spin orbitals I, J, K: alpha (o[0]) then beta (o[1]), each spin localised on its own.
// Virtual spin orbitals A, B, C: canonical alpha (v[0]) then beta (v[1]). Full-molecule MP2 in the localised spin
// orbitals: G [I][A][J][B] = <IJ||AB>, T [I][J][A][B] the canonical amplitudes turned to the localised orbitals,
// e_IJ = 1/4 sum_AB G_IAJB T_IJAB. Virtual density of I from its strong pairs: D(I) = 1/2 sum_J sum_C T_IJAC T_IJBC
// (summed over I: the spin-orbital MP2 virtual density); it has an alpha and a beta block, each diagonalised on its
// own: alpha and beta LNOs of I. Cluster of I: the strong spin orbitals of both spins (semicanonical per spin) and
// the LNOs of both spins (semicanonical per spin); cluster spin orbitals occupied alpha, occupied beta, virtual alpha,
// virtual beta (the order of cc.cpp). Energies of I: first occupied index turned back to I (row c of the occupied
// rotation, zero on the other spin):
//   E_I = sum_JAB (sum_K c_K <KJ||AB>) (1/4 sum_K c_K t_KJAB + 1/2 (sum_K c_K t_KA) t_JB),
// and (T) with triples_central of cc.cpp. Without truncation the E_I add up to canonical UMP2 / UCCSD / (T).
// The (pq|rs) blocks over the alpha orbitals C0 and the beta orbitals C1 (nbf x n_s): from the full AO tensor `ao`,
// or fitted with `aux` (stage 5c; Jm12 its J^-1/2) when aux is not null.
SpinIntegrals spin_integrals(const bite::Basis& basis, const Vec& ao, const bite::Basis* aux, const Matrix& Jm12, const Matrix& C0,
                             const Matrix& C1) {
  const std::size_t nbf = basis.nbf();
  if (aux) {
    Vec B0, B1;
    if (C0.cols) B0 = df_b_tensor(basis, *aux, C0, C0, Jm12);
    if (C1.cols) B1 = df_b_tensor(basis, *aux, C1, C1, Jm12);
    return spin_integrals_from_b(B0, C0.cols, B1, C1.cols, aux->nbf());
  }
  SpinIntegrals si;
  si.n[0] = C0.cols, si.n[1] = C1.cols;
  if (C0.cols) si.g[0] = transform_eri(ao, nbf, C0, C0, C0, C0);
  if (C1.cols) si.g[1] = transform_eri(ao, nbf, C1, C1, C1, C1);
  if (C0.cols && C1.cols) si.g[2] = transform_eri(ao, nbf, C0, C0, C1, C1);
  return si;
}

LocalCorrelationResult local_correlation_open_shell(SCF& scf, const Result& hf, const LocalCorrelationOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (opt.domain_threshold > 0)
    throw std::invalid_argument("local_correlation: domains (domain_threshold > 0) are not implemented for open-shell references");
  if (opt.density) throw std::invalid_argument("local_correlation: density is not implemented for open-shell references");
  const int nfc = opt.frozen_core;
  if (nfc < 0 || nfc > std::min(w.nalpha, w.nbeta)) throw std::invalid_argument("local_correlation: bad number of frozen core orbitals");
  const std::size_t nmo = w.nmo, nbf = w.nbf, fc = static_cast<std::size_t>(nfc);
  const std::size_t nocc[2] = {static_cast<std::size_t>(w.nalpha), static_cast<std::size_t>(w.nbeta)};
  std::size_t o[2], v[2];
  for (int s = 0; s < 2; ++s) o[s] = nocc[s] - fc, v[s] = nmo - nocc[s];
  const std::size_t O = o[0] + o[1], NV = v[0] + v[1];
  if (O == 0 || NV == 0) throw std::invalid_argument("local_correlation: no correlated electrons or no virtual orbitals");

  LocalCorrelationResult res;
  res.e_hf = hf.energy;
  res.nvir = static_cast<int>(NV);
  Matrix U[2], CL[2], CV[2], Focc[2];
  Vec ev[2];
  std::vector<SpinOrbital> occ, vir;
  for (int s = 0; s < 2; ++s) {
    CV[s] = columns(w.C[s], nocc[s], v[s]);
    ev[s].assign(w.eps[s].begin() + nocc[s], w.eps[s].begin() + nmo);
    for (std::size_t k = 0; k < o[s]; ++k) occ.push_back({s, k});
    if (o[s] == 0) continue;
    LocalizedOrbitals L = localize_occupied(scf, hf, {.method = opt.localization, .frozen_core = nfc, .spin = s});
    U[s] = L.U;
    CL[s] = columns(L.C, fc, o[s]);
    Focc[s] = Matrix(o[s], o[s]);  // U^T diag(eps) U
    for (std::size_t i = 0; i < o[s]; ++i)
      for (std::size_t j = 0; j < o[s]; ++j)
        for (std::size_t k = 0; k < o[s]; ++k) Focc[s](i, j) += U[s](k, i) * w.eps[s][fc + k] * U[s](k, j);
    (s == 0 ? res.orbitals : res.orbitals_beta) = std::move(L);
  }
  for (int s = 0; s < 2; ++s)
    for (std::size_t a = 0; a < v[s]; ++a) vir.push_back({s, a});
  for (const SpinOrbital& p : occ) res.lmo_spin.push_back(p.spin);

  // full-molecule MP2 in the localised spin orbitals
  const bite::Basis* aux = opt.aux_basis;
  if (aux && aux->angular() != scf.basis().angular())
    throw std::invalid_argument("local_correlation: orbital and auxiliary basis differ in angular type");
  const Matrix Jm12 = aux ? df_metric_inv_sqrt(*aux) : Matrix();
  // shortcut: without aux_basis the full-molecule AO integrals (nbf^4) are held for the whole run and transformed per cluster; aux_basis avoids them
  const Vec ao = aux ? Vec() : ao_eri(scf.basis());
  Vec G(O * NV * O * NV), T(O * O * NV * NV);  // [I][A][J][B], [I][J][A][B]
  {
    Timer tm("local_mp2_full");
    Matrix CO[2];
    for (int s = 0; s < 2; ++s) CO[s] = columns(w.C[s], fc, o[s]);
    // (ia|jb) over the canonical occupied and virtual orbitals of each spin, through the cluster helper (orbitals
    // ordered occupied then virtual per spin)
    Matrix Cf[2];
    for (int s = 0; s < 2; ++s) {
      Cf[s] = Matrix(nbf, o[s] + v[s]);
      for (std::size_t r = 0; r < nbf; ++r) {
        for (std::size_t k = 0; k < o[s]; ++k) Cf[s](r, k) = CO[s](r, k);
        for (std::size_t a = 0; a < v[s]; ++a) Cf[s](r, o[s] + a) = CV[s](r, a);
      }
    }
    const SpinIntegrals si = spin_integrals(scf.basis(), ao, aux, Jm12, Cf[0], Cf[1]);
    auto e_occ = [&](const SpinOrbital& p) { return w.eps[p.spin][fc + p.idx]; };
    auto e_vir = [&](const SpinOrbital& p) { return w.eps[p.spin][nocc[p.spin] + p.idx]; };
    for (std::size_t I = 0; I < O; ++I)
      for (std::size_t A = 0; A < NV; ++A)
        for (std::size_t J = 0; J < O; ++J)
          for (std::size_t B = 0; B < NV; ++B) {
            const SpinOrbital &i = occ[I], &a = vir[A], &j = occ[J], &b = vir[B];
            double x = 0;
            if (i.spin == a.spin && j.spin == b.spin) x += si(i.spin, j.spin, i.idx, o[a.spin] + a.idx, j.idx, o[b.spin] + b.idx);
            if (i.spin == b.spin && j.spin == a.spin) x -= si(i.spin, j.spin, i.idx, o[b.spin] + b.idx, j.idx, o[a.spin] + a.idx);
            G[((I * NV + A) * O + J) * NV + B] = x;
            T[((I * O + J) * NV + A) * NV + B] = x / (e_occ(i) + e_occ(j) - e_vir(a) - e_vir(b));
          }
    Matrix Uf(O, O);  // block diagonal
    for (std::size_t I = 0; I < O; ++I)
      for (std::size_t J = 0; J < O; ++J)
        if (occ[I].spin == occ[J].spin) Uf(I, J) = U[occ[I].spin](occ[I].idx, occ[J].idx);
    rotate_first(T, Uf);
    rotate_middle(T, Uf, NV * NV);
    rotate_first(G, Uf);
    rotate_middle(G, Uf, NV);
  }
  res.pair_energies = Matrix(O, O);
  for (std::size_t I = 0; I < O; ++I)
    for (std::size_t J = 0; J < O; ++J) {
      double s = 0;
      for (std::size_t A = 0; A < NV; ++A)
        for (std::size_t B = 0; B < NV; ++B) s += G[((I * NV + A) * O + J) * NV + B] * T[((I * O + J) * NV + A) * NV + B];
      res.pair_energies(I, J) = 0.25 * s;
      res.e_mp2_full += 0.25 * s;
    }

  const std::size_t natom = scf.molecule().atoms.size();
  res.e_mp2_lmo.assign(O, 0.0), res.n_lno.assign(O, 0), res.n_occ.assign(O, 0), res.n_bf.assign(O, 0), res.n_atoms.assign(O, 0);
  res.n_aux.assign(O, 0);
  if (opt.ccsd) res.e_ccsd_lmo.assign(O, 0.0);
  if (opt.triples) res.e_triples_lmo.assign(O, 0.0);
  for (std::size_t I = 0; I < O; ++I) {
    Timer tm("local_cluster");
    const int sI = occ[I].spin;
    Idx S[2];  // strong partners per spin (indices within the spin block, ascending)
    for (std::size_t J = 0; J < O; ++J)
      if (J == I || opt.pair_threshold <= 0 || std::abs(res.pair_energies(I, J) + res.pair_energies(J, I)) >= opt.pair_threshold)
        S[occ[J].spin].push_back(occ[J].idx);
    const std::size_t nos[2] = {S[0].size(), S[1].size()}, no = nos[0] + nos[1];
    res.n_occ[I] = static_cast<int>(no);

    // virtual density of I and its LNOs per spin
    Matrix D(NV, NV);
    {
      Matrix TIJ(NV, NV);
      for (std::size_t J = 0; J < O; ++J) {
        const Idx& Sj = S[occ[J].spin];
        if (std::find(Sj.begin(), Sj.end(), occ[J].idx) == Sj.end()) continue;
        std::copy(&T[(I * O + J) * NV * NV], &T[(I * O + J + 1) * NV * NV], TIJ.a.begin());
        la::axpy(D, 0.5, la::gemm(TIJ, false, TIJ, true));
      }
    }
    Matrix Csv[2];
    Vec el[2];
    for (int s = 0; s < 2; ++s) {
      const std::size_t off = s == 0 ? 0 : v[0];
      if (v[s] == 0) {
        Csv[s] = Matrix(nbf, 0);
        continue;
      }
      Matrix Ds(v[s], v[s]);
      for (std::size_t a = 0; a < v[s]; ++a)
        for (std::size_t b = 0; b < v[s]; ++b) Ds(a, b) = D(off + a, off + b);
      Vec occn;
      const Matrix N = la::eigh(Ds, occn);
      Idx keep;
      for (std::size_t a = v[s]; a-- > 0;)
        if (opt.lno_threshold <= 0 || std::abs(occn[a]) >= opt.lno_threshold) keep.push_back(a);
      if (keep.empty()) {
        Csv[s] = Matrix(nbf, 0);
        continue;
      }
      Matrix Q = pick_columns(N, keep);
      const std::size_t m = keep.size();
      Matrix Fq(m, m);
      for (std::size_t a = 0; a < m; ++a)
        for (std::size_t b = 0; b < m; ++b)
          for (std::size_t c = 0; c < v[s]; ++c) Fq(a, b) += Q(c, a) * ev[s][c] * Q(c, b);
      Q = la::gemm(Q, false, la::eigh(Fq, el[s]), false);
      Csv[s] = la::gemm(CV[s], false, Q, false);
    }
    const std::size_t nvs[2] = {Csv[0].cols, Csv[1].cols}, nv = nvs[0] + nvs[1];
    res.n_lno[I] = static_cast<int>(nv);
    res.n_bf[I] = static_cast<int>(nbf), res.n_atoms[I] = static_cast<int>(natom);
    if (nv == 0) continue;

    // semicanonical occupied per spin; c = row of I's position
    Matrix Vs[2];
    Vec eo[2];
    Matrix Cc[2];
    for (int s = 0; s < 2; ++s) {
      Matrix Cso(nbf, 0);
      if (nos[s]) {
        Vs[s] = la::eigh(sub_matrix(Focc[s], S[s], S[s]), eo[s]);
        Cso = la::gemm(pick_columns(CL[s], S[s]), false, Vs[s], false);
      }
      Cc[s] = Matrix(nbf, nos[s] + nvs[s]);
      for (std::size_t r = 0; r < nbf; ++r) {
        for (std::size_t k = 0; k < nos[s]; ++k) Cc[s](r, k) = Cso(r, k);
        for (std::size_t a = 0; a < nvs[s]; ++a) Cc[s](r, nos[s] + a) = Csv[s](r, a);
      }
    }
    const std::size_t pos = static_cast<std::size_t>(std::find(S[sI].begin(), S[sI].end(), occ[I].idx) - S[sI].begin());
    const std::size_t n = no + nv;
    std::vector<SpinOrbital> cl(n);  // cluster spin orbital -> (spin, column of Cc[spin])
    Vec eps_c(n), central(no, 0.0);
    {
      std::size_t p = 0;
      for (int s = 0; s < 2; ++s)
        for (std::size_t k = 0; k < nos[s]; ++k, ++p) {
          cl[p] = {s, k}, eps_c[p] = eo[s][k];
          if (s == sI) central[p] = Vs[s](pos, k);
        }
      for (int s = 0; s < 2; ++s)
        for (std::size_t a = 0; a < nvs[s]; ++a, ++p) cl[p] = {s, nos[s] + a}, eps_c[p] = el[s][a];
    }
    const Vec Gc = antisymmetrized(spin_integrals(scf.basis(), ao, aux, Jm12, Cc[0], Cc[1]), cl);  // <pq||rs>
    if (aux) res.n_aux[I] = static_cast<int>(aux->nbf());
    // E_I from t1 [k][a], t2 [k][j][a][b] (see above)
    const std::size_t vv = nv * nv;
    Vec Gr(no * vv, 0.0);  // sum_K c_K <KJ||AB>
    for (std::size_t k = 0; k < no; ++k) {
      if (central[k] == 0.0) continue;
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t b = 0; b < nv; ++b) Gr[(j * nv + a) * nv + b] += central[k] * Gc[((k * n + j) * n + no + a) * n + no + b];
    }
    auto central_energy_so = [&](const Vec& t1, const Vec& t2) {
      Vec t1r(nv, 0.0);
      double e = 0;
      if (!t1.empty())
        for (std::size_t k = 0; k < no; ++k)
          for (std::size_t a = 0; a < nv; ++a) t1r[a] += central[k] * t1[k * nv + a];
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t a = 0; a < nv; ++a)
          for (std::size_t b = 0; b < nv; ++b) {
            double t2r = 0;
            for (std::size_t k = 0; k < no; ++k) t2r += central[k] * t2[((k * no + j) * nv + a) * nv + b];
            double x = 0.25 * t2r;
            if (!t1.empty()) x += 0.5 * t1r[a] * t1[j * nv + b];
            e += Gr[(j * nv + a) * nv + b] * x;
          }
      return e;
    };
    {
      Vec t2(no * no * vv);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t j = 0; j < no; ++j)
          for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t b = 0; b < nv; ++b)
              t2[((k * no + j) * nv + a) * nv + b] =
                  Gc[((k * n + j) * n + no + a) * n + no + b] / (eps_c[k] + eps_c[j] - eps_c[no + a] - eps_c[no + b]);
      res.e_mp2_lmo[I] = central_energy_so({}, t2);
      res.e_mp2 += res.e_mp2_lmo[I];
    }
    if (!opt.ccsd) continue;
    Matrix foo(no, no), fvv(nv, nv);
    for (std::size_t k = 0; k < no; ++k) foo(k, k) = eps_c[k];
    for (std::size_t a = 0; a < nv; ++a) fvv(a, a) = eps_c[no + a];
    CCOptions co;
    co.conv_energy = opt.conv_energy, co.conv_residual = opt.conv_residual, co.max_iter = opt.max_iter;
    co.triples = opt.triples, co.density = false;
    const ccdetail::SpinOrbitalAmplitudes cs = ccdetail::ccsd_spin_orbital_amplitudes(Gc, no, nv, foo, fvv, co, &central);
    res.e_ccsd_lmo[I] = central_energy_so(cs.t1, cs.t2);
    res.e_ccsd += res.e_ccsd_lmo[I];
    if (opt.triples) {
      res.e_triples_lmo[I] = cs.e_triples_central;
      res.e_triples += cs.e_triples_central;
    }
  }
  if (opt.ccsd) res.e_ccsd_corrected = res.e_ccsd + (res.e_mp2_full - res.e_mp2);
  return res;
}

}  // namespace

LocalCorrelationResult local_correlation(SCF& scf, const Result& hf, const LocalCorrelationOptions& opt) {
  const Wavefunction& w = hf.wfn;
  if (scf.options().method != "hf") throw std::invalid_argument("local_correlation: the reference must be Hartree-Fock");
  if (scf.options().jk == JKMethod::RI) throw std::invalid_argument("local_correlation: the reference must use exact integrals, not RI");
  if (opt.triples && !opt.ccsd) throw std::invalid_argument("local_correlation: triples needs ccsd");
  if (w.unrestricted && !w.restricted_open && opt.open_shell) {
    if (!hf.converged) throw std::invalid_argument("local_correlation: the SCF did not converge");
    return local_correlation_open_shell(scf, hf, opt);
  }
  if (w.unrestricted || w.restricted_open || w.nalpha != w.nbeta)
    throw std::invalid_argument(opt.open_shell ? "local_correlation: open_shell needs an unrestricted (UHF) reference; restricted open-shell is not supported"
                                               : "local_correlation: only restricted closed-shell references are supported (open shell: set open_shell for a UHF reference)");
  if (!hf.converged) throw std::invalid_argument("local_correlation: the SCF did not converge");
  const std::size_t nmo = w.nmo, nocc = static_cast<std::size_t>(w.nalpha), nbf = w.nbf;
  if (opt.frozen_core < 0 || static_cast<std::size_t>(opt.frozen_core) >= nocc)
    throw std::invalid_argument("local_correlation: bad number of frozen core orbitals");
  const std::size_t nfc = static_cast<std::size_t>(opt.frozen_core), o = nocc - nfc, v = nmo - nocc;
  if (v == 0) throw std::invalid_argument("local_correlation: no virtual orbitals");
  if (opt.triples && !opt.ccsd) throw std::invalid_argument("local_correlation: triples needs ccsd");
  if (opt.density && opt.aux_basis)
    throw std::invalid_argument("local_correlation: density with aux_basis is not implemented (no canonical density-fitted density to anchor it)");

  LocalCorrelationResult res;
  res.e_hf = hf.energy;
  res.nvir = static_cast<int>(v);
  res.orbitals = localize_occupied(scf, hf, {.method = opt.localization, .frozen_core = opt.frozen_core});
  const Matrix& U = res.orbitals.U;
  const Matrix CL = columns(res.orbitals.C, nfc, o), CV = columns(w.C[0], nocc, v);
  const Vec ev(w.eps[0].begin() + nocc, w.eps[0].begin() + nmo);
  Matrix Focc(o, o);  // U^T diag(eps) U
  for (std::size_t i = 0; i < o; ++i)
    for (std::size_t j = 0; j < o; ++j)
      for (std::size_t k = 0; k < o; ++k) Focc(i, j) += U(k, i) * w.eps[0][nfc + k] * U(k, j);

  // (ka|lb) over the canonical active occupied orbitals: fitted, or from the full-molecule AO integrals
  const Matrix CO = columns(w.C[0], nfc, o);
  const Vec eoc(w.eps[0].begin() + nfc, w.eps[0].begin() + nocc);
  const bite::Basis* aux = opt.aux_basis;
  const Matrix Jm12 = aux ? df_metric_inv_sqrt(*aux) : Matrix();
  Vec Kcan;
  // density_singles_correction: the model singles of the whole molecule for D_ccsd_corrected, turned to the
  // localised orbitals (o x v; see "singles correction" at the top of the file)
  const bool singles_corr = opt.density && opt.ccsd && opt.density_singles_correction;
  Matrix singles;
  if (aux) {
    const Vec B = df_b_tensor(scf.basis(), *aux, CO, CV, Jm12);  // [k][a][P]
    const std::size_t naux = aux->nbf();
    Matrix M;
    M.rows = o * v, M.cols = naux, M.a = B;
    Kcan = std::move(la::gemm(M, false, M, true).a);
  } else {
    // shortcut: the full-molecule AO integrals (nbf^4) are held once for (ia|jb) (with the density also for the
    // (ia|bc), (ia|jk), (ij|ab) of the singles correction); aux_basis avoids them
    Vec ao = ao_eri(scf.basis());
    if (singles_corr) {
      Timer ts("local_singles_full");
      const Vec ovvv = transform_eri(ao, nbf, CO, CV, CV, CV), ovoo = transform_eri(ao, nbf, CO, CV, CO, CO);
      const Vec oovv = transform_eri(ao, nbf, CO, CO, CV, CV);
      Kcan = transform_eri(std::move(ao), nbf, CO, CV, CO, CV);
      singles = la::gemm(U, true, model_singles(ovvv, ovoo, Kcan, oovv, mp2_amplitudes(Kcan, eoc, ev), eoc, ev), false);
    } else {
      Kcan = transform_eri(std::move(ao), nbf, CO, CV, CO, CV);
    }
  }
  const Lmp2 full = full_lmp2(std::move(Kcan), eoc, ev, U);
  const Vec& K = full.K;
  res.pair_energies = full.e;
  for (double e : full.e.a) res.e_mp2_full += e;

  const bool domains = opt.domain_threshold > 0;
  const bool cluster_integrals = opt.ccsd || domains;
  const std::vector<int> shell_atom = domains ? shell_atoms(scf.basis(), scf.molecule()) : std::vector<int>{};
  const std::vector<int> aux_atom = domains && aux ? shell_atoms(*aux, scf.molecule()) : std::vector<int>{};

  res.e_mp2_lmo.assign(o, 0.0), res.n_lno.assign(o, 0), res.n_occ.assign(o, 0), res.n_bf.assign(o, 0), res.n_atoms.assign(o, 0);
  res.n_aux.assign(o, 0);
  if (opt.ccsd) res.e_ccsd_lmo.assign(o, 0.0);
  if (opt.triples) res.e_triples_lmo.assign(o, 0.0);
  // stage 5a: the summed cluster shares of the spin-summed correlation densities (AO)
  Matrix Dmp2, Dccsd, Dsingles;  // Dsingles: the singles correction of D_ccsd_corrected
  if (opt.density) {
    Dmp2 = Matrix(nbf, nbf);
    if (opt.ccsd) Dccsd = Matrix(nbf, nbf);
    if (singles_corr) Dsingles = Matrix(nbf, nbf);
  }
  for (std::size_t i = 0; i < o; ++i) {
    Timer tm("local_cluster");
    Idx S;  // the cluster's localised occupied orbitals, ascending
    for (std::size_t j = 0; j < o; ++j)
      if (j == i || opt.pair_threshold <= 0 || std::abs(full.e(i, j) + full.e(j, i)) >= opt.pair_threshold) S.push_back(j);
    const std::size_t no = S.size(), I = static_cast<std::size_t>(std::find(S.begin(), S.end(), i) - S.begin());
    res.n_occ[i] = static_cast<int>(no);

    Vec occ;
    const Matrix N = la::eigh(virtual_density(full.T, o, v, i, S), occ);  // ascending
    Idx keep;
    for (std::size_t a = v; a-- > 0;)
      if (opt.lno_threshold <= 0 || std::abs(occ[a]) >= opt.lno_threshold) keep.push_back(a);
    std::size_t m = keep.size();
    res.n_lno[i] = static_cast<int>(m);
    if (m == 0) continue;  // E_i = 0: no virtual orbital left
    Matrix Q = pick_columns(N, keep);
    // semicanonical LNOs: diagonalise the virtual Fock block in their span
    Matrix Fq(m, m);
    for (std::size_t a = 0; a < m; ++a)
      for (std::size_t b = 0; b < m; ++b)
        for (std::size_t c = 0; c < v; ++c) Fq(a, b) += Q(c, a) * ev[c] * Q(c, b);

    // semicanonical cluster: V (no x no, localised -> semicanonical occupied), energies eo / el, integrals Kc
    Matrix V;
    Vec eo, el, Kc, g;
    std::size_t nc = 0;
    Matrix Cc;   // semicanonical cluster orbitals (occupied, then LNOs) in the cluster basis; for the density
    Idx cfuncs;  // the functions of the cluster basis in the full basis (empty: all)
    if (!cluster_integrals) {
      // MP2 only, no domain: (ka|jb) from the full-molecule integrals
      V = la::eigh(sub_matrix(Focc, S, S), eo);
      Q = la::gemm(Q, false, la::eigh(Fq, el), false);
      if (opt.density) {
        const Matrix Cso = la::gemm(pick_columns(CL, S), false, V, false), Csv = la::gemm(CV, false, Q, false);
        Cc = Matrix(nbf, no + m);
        for (std::size_t r = 0; r < nbf; ++r) {
          for (std::size_t k = 0; k < no; ++k) Cc(r, k) = Cso(r, k);
          for (std::size_t a = 0; a < m; ++a) Cc(r, no + a) = Csv(r, a);
        }
      }
      Vec K1(no * m * no * m);  // [k][a][j][b], occupied still localised
      Matrix B(v, v);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t j = 0; j < no; ++j) {
          for (std::size_t a = 0; a < v; ++a)
            for (std::size_t b = 0; b < v; ++b) B(a, b) = K[((S[k] * v + a) * o + S[j]) * v + b];
          const Matrix P = la::gemm(Q, true, la::gemm(B, false, Q, false), false);
          for (std::size_t a = 0; a < m; ++a)
            for (std::size_t b = 0; b < m; ++b) K1[((k * m + a) * no + j) * m + b] = P(a, b);
        }
      // both occupied indices to the semicanonical orbitals
      Matrix X(no, no * m * m);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t j = 0; j < no; ++j)
            for (std::size_t b = 0; b < m; ++b) X(k, (a * no + j) * m + b) = K1[((k * m + a) * no + j) * m + b];
      X = la::gemm(V, true, X, false);  // [k'][a j b]
      Kc.assign(no * m * no * m, 0.0);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t j = 0; j < no; ++j)
            for (std::size_t b = 0; b < m; ++b) {
              double s = 0;
              for (std::size_t l = 0; l < no; ++l) s += V(l, j) * X(k, (a * no + l) * m + b);
              Kc[((k * m + a) * no + j) * m + b] = s;
            }
    } else {
      const Matrix Co = pick_columns(CL, S), Cv = la::gemm(CV, false, Q, false);
      ClusterBasis cb = domains ? project_to_domain(scf, w.F[0], shell_atom, Co, Cv, opt.domain_threshold)
                                : ClusterBasis{scf.basis(), Co, Cv, sub_matrix(Focc, S, S), Fq, static_cast<int>(scf.molecule().atoms.size()), {}, {}};
      m = cb.Cv.cols;  // the domain projection may drop near-dependent virtual directions
      res.n_lno[i] = static_cast<int>(m);
      if (m == 0) continue;
      V = la::eigh(cb.foo, eo);
      const Matrix W = la::eigh(cb.fvv, el);
      const Matrix Cso = la::gemm(cb.Co, false, V, false), Csv = la::gemm(cb.Cv, false, W, false);
      const std::size_t nb = cb.basis.nbf();
      res.n_bf[i] = static_cast<int>(nb), res.n_atoms[i] = cb.natoms;
      nc = no + m;
      cfuncs = cb.funcs;
      Cc = Matrix(nb, nc);
      for (std::size_t r = 0; r < nb; ++r) {
        for (std::size_t k = 0; k < no; ++k) Cc(r, k) = Cso(r, k);
        for (std::size_t a = 0; a < m; ++a) Cc(r, no + a) = Csv(r, a);
      }
      if (aux) {
        // local fitting domain: the auxiliary functions on the atoms of the cluster's domain (all without a domain)
        const bite::Basis sub_aux = domains ? subset_basis(*aux, aux_atom, cb.atoms_in) : *aux;
        const Matrix Jd = domains ? df_metric_inv_sqrt(sub_aux) : Jm12;
        res.n_aux[i] = static_cast<int>(sub_aux.nbf());
        g = df_four_index(df_b_tensor(cb.basis, sub_aux, Cc, Cc, Jd), nc, sub_aux.nbf());
      } else {
        g = transform_eri(ao_eri(cb.basis), nb, Cc, Cc, Cc, Cc);
      }
      Kc.assign(no * m * no * m, 0.0);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t j = 0; j < no; ++j)
            for (std::size_t b = 0; b < m; ++b) Kc[((k * m + a) * no + j) * m + b] = g[((k * nc + no + a) * nc + j) * nc + no + b];
    }
    const Vec tmp2 = mp2_amplitudes(Kc, eo, el);
    res.e_mp2_lmo[i] = central_energy(Kc, tmp2, V, I, no, m);
    if (opt.density) add_share(Dmp2, Cc, mp2_central_density(tmp2, V, I, no, m), cfuncs);
    res.e_mp2 += res.e_mp2_lmo[i];

    if (!opt.ccsd) continue;
    Matrix foo(no, no), fvv(m, m);
    for (std::size_t k = 0; k < no; ++k) foo(k, k) = eo[k];
    for (std::size_t a = 0; a < m; ++a) fvv(a, a) = el[a];
    CCOptions co;
    co.conv_energy = opt.conv_energy, co.conv_residual = opt.conv_residual, co.max_iter = opt.max_iter;
    co.triples = opt.triples;
    Vec central(no);
    for (std::size_t k = 0; k < no; ++k) central[k] = V(I, k);
    const ccdetail::ClosedShellAmplitudes cs = ccdetail::ccsd_closed_shell_amplitudes(g, no, m, foo, fvv, co, &central, opt.density);
    if (opt.density) add_share(Dccsd, Cc, cs.gamma, cfuncs);
    if (singles_corr) {
      // model singles of the cluster (its MP2 amplitudes and integrals), first occupied index turned to the central
      // orbital; the correction adds 2 sym(|i> s_i) of the whole molecule and removes the cluster's (top of the file)
      Vec ovvv(no * m * m * m), ovoo(no * m * no * no), oovv(no * no * m * m);
      for (std::size_t l = 0; l < no; ++l) {
        for (std::size_t d = 0; d < m; ++d) {
          for (std::size_t a = 0; a < m; ++a)
            for (std::size_t c = 0; c < m; ++c) ovvv[((l * m + d) * m + a) * m + c] = g[((l * nc + no + d) * nc + no + a) * nc + no + c];
          for (std::size_t k = 0; k < no; ++k)
            for (std::size_t j = 0; j < no; ++j) ovoo[((l * m + d) * no + k) * no + j] = g[((l * nc + no + d) * nc + k) * nc + j];
        }
        for (std::size_t j = 0; j < no; ++j)
          for (std::size_t a = 0; a < m; ++a)
            for (std::size_t c = 0; c < m; ++c) oovv[((l * no + j) * m + a) * m + c] = g[((l * nc + j) * nc + no + a) * nc + no + c];
      }
      const Matrix Sc = model_singles(ovvv, ovoo, Kc, oovv, tmp2, eo, el);
      Vec t1r(m, 0.0);
      for (std::size_t k = 0; k < no; ++k)
        for (std::size_t a = 0; a < m; ++a) t1r[a] += V(I, k) * Sc(k, a);
      // AO vectors: whole molecule |i> = column i of CL and sum_a |a> s_ia; cluster sum_k V_Ik |k> and sum_a |a> t1r_a
      Vec occ_c(nbf, 0.0), vir_c(nbf, 0.0), vir_f(nbf, 0.0);
      for (std::size_t r = 0; r < nbf; ++r)
        for (std::size_t a = 0; a < v; ++a) vir_f[r] += CV(r, a) * singles(i, a);
      for (std::size_t r = 0; r < Cc.rows; ++r) {
        double x = 0, y = 0;
        for (std::size_t k = 0; k < no; ++k) x += Cc(r, k) * V(I, k);
        for (std::size_t a = 0; a < m; ++a) y += Cc(r, no + a) * t1r[a];
        occ_c[cfuncs.empty() ? r : cfuncs[r]] = x, vir_c[cfuncs.empty() ? r : cfuncs[r]] = y;
      }
      for (std::size_t r = 0; r < nbf; ++r)
        for (std::size_t s = 0; s < nbf; ++s)
          Dsingles(r, s) += 2 * (CL(r, i) * vir_f[s] + vir_f[r] * CL(s, i) - occ_c[r] * vir_c[s] - vir_c[r] * occ_c[s]);
    }
    if (opt.triples) {
      res.e_triples_lmo[i] = cs.e_triples_central;
      res.e_triples += cs.e_triples_central;
    }
    Vec tau = cs.t2;
    for (std::size_t k = 0; k < no; ++k)
      for (std::size_t j = 0; j < no; ++j)
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t b = 0; b < m; ++b) tau[((k * no + j) * m + a) * m + b] += cs.t1[k * m + a] * cs.t1[j * m + b];
    res.e_ccsd_lmo[i] = central_energy(Kc, tau, V, I, no, m);
    res.e_ccsd += res.e_ccsd_lmo[i];
  }
  if (opt.ccsd) res.e_ccsd_corrected = res.e_ccsd + (res.e_mp2_full - res.e_mp2);
  if (opt.density) {
    // HF alpha density (frozen core included) plus half of the spin-summed correlation shares, per spin
    auto spin_density = [&](const Matrix& Dcorr) {
      Matrix D = w.D[0];
      la::axpy(D, 0.5, Dcorr);
      for (std::size_t r = 0; r < nbf; ++r)
        for (std::size_t c = 0; c < r; ++c) D(r, c) = D(c, r) = 0.5 * (D(r, c) + D(c, r));
      return std::array<Matrix, 2>{D, D};
    };
    res.D_mp2 = spin_density(Dmp2);
    if (opt.ccsd) {
      res.D_ccsd = spin_density(Dccsd);
      if (singles_corr) {
        la::axpy(Dsingles, 1.0, Dccsd);
        res.D_ccsd_corrected = spin_density(Dsingles);
      }
    }
  }
  return res;
}

}  // namespace dusk
