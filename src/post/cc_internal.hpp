// Internal: what the coupled-cluster code paths share (cc.cpp: spin orbitals; cc_rhf.cpp: closed shell;
// cc_uhf.cpp: spin blocks of an unrestricted reference).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "dusk/cc.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk {

/// CCSD, (T) and the unrelaxed CCSD density of a restricted (closed-shell) reference with spin-adapted equations.
/// Called by cc() after it has checked its arguments.
CCResult cc_closed_shell(SCF& scf, const Result& hf, const CCOptions& opt);

/// The same for an unrestricted reference with the spin-orbital equations evaluated per spin block (cc_uhf.cpp).
/// Called by cc() after it has checked its arguments.
CCResult cc_spin_blocked(SCF& scf, const Result& hf, const CCOptions& opt);

namespace ccdetail {

/// Active spin orbitals (occupied alpha, occupied beta, virtual alpha, virtual beta; the lowest `nfc` of each spin
/// left out) and the blocks of <pq||rs> over them, named by their o/v pattern. Checks the reference (`who` names
/// the caller in the messages); the SCF convergence is the caller's check. In cc.cpp.
struct SpinOrbital {
  int spin, mo;
};
struct SOIntegrals {
  std::vector<SpinOrbital> so;
  std::size_t no = 0, nv = 0;
  tn::Tensor oovv, ooov, ovvv, vovv, vvvv, ovvo, oovo, ovov, vvvo, ovoo, oooo;
};
/// With `keep_mo`: the all-MO integrals the blocks were built from are moved there (the relaxed density needs them).
SOIntegrals so_integrals(SCF& scf, const Wavefunction& w, int nfc, const char* who, MOIntegrals* keep_mo = nullptr);

/// Derivatives of the (T) energy: with respect to the amplitudes (every element taken as independent, as the tape
/// does), to f_ia and to the diagonal Fock elements of the denominator.
struct TriplesGrad {
  tn::Tensor t1, t2, fov;
  std::vector<double> eo, ev;
  // relaxed density: with `ints` set by the caller also the derivatives with respect to the three integral blocks
  bool ints = false;
  tn::Tensor gvovv, govoo, goovv;
};
/// (T) energy of canonical spin orbitals (formulae in cc.cpp). With `t3`: the connected triples t_ijk^abc of every
/// i<j<k (in that loop order), each over all abc.
double triples_energy(const tn::Tensor& t1, const tn::Tensor& t2, const tn::Tensor& gvovv, const tn::Tensor& govoo,
                      const tn::Tensor& goovv, const tn::Tensor& fov, const std::vector<double>& eo,
                      const std::vector<double>& ev, TriplesGrad* grad = nullptr, std::vector<std::vector<double>>* t3 = nullptr);

// Pulay DIIS on flat vectors; the error vector is the Jacobi step.
struct Diis {
  using Vec = std::vector<double>;
  std::vector<Vec> x, e;
  Vec next(const Vec& xn, const Vec& en) {
    x.push_back(xn);
    e.push_back(en);
    if (x.size() > 8) x.erase(x.begin()), e.erase(e.begin());
    while (x.size() >= 2) {
      const std::size_t n = x.size();
      std::vector<Vec> B(n + 1, Vec(n + 2, 0.0));  // augmented system [B | rhs]
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
          double s = 0;
          for (std::size_t k = 0; k < e[i].size(); ++k) s += e[i][k] * e[j][k];
          B[i][j] = B[j][i] = s;
        }
      const double scale = std::max(B[n - 1][n - 1], 1e-300);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) B[i][j] /= scale;
      for (std::size_t i = 0; i < n; ++i) B[i][n] = B[n][i] = -1.0;
      B[n][n + 1] = -1.0;
      bool ok = true;  // Gaussian elimination with partial pivoting; a tiny pivot means dependent error vectors
      for (std::size_t col = 0; col <= n && ok; ++col) {
        std::size_t piv = col;
        for (std::size_t r = col + 1; r <= n; ++r)
          if (std::abs(B[r][col]) > std::abs(B[piv][col])) piv = r;
        if (std::abs(B[piv][col]) < 1e-10) ok = false;
        else {
          std::swap(B[col], B[piv]);
          for (std::size_t r = col + 1; r <= n; ++r) {
            const double f = B[r][col] / B[col][col];
            for (std::size_t k = col; k <= n + 1; ++k) B[r][k] -= f * B[col][k];
          }
        }
      }
      if (ok) {
        Vec c(n + 1);
        for (std::size_t r = n + 1; r-- > 0;) {
          double s = B[r][n + 1];
          for (std::size_t k = r + 1; k <= n; ++k) s -= B[r][k] * c[k];
          c[r] = s / B[r][r];
        }
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) sum += c[i];
        if (std::isfinite(sum) && std::abs(sum - 1.0) < 1e-8) {
          Vec out(xn.size(), 0.0);
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = 0; k < out.size(); ++k) out[k] += c[i] * x[i][k];
          return out;
        }
      }
      x.erase(x.begin()), e.erase(e.begin());  // drop the oldest vector and try again
    }
    return xn;
  }
};

}  // namespace ccdetail
}  // namespace dusk
