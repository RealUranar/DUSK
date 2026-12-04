#include "dusk/autoaux.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace dusk {
namespace {

constexpr double kBetaSmall = 1.8;
constexpr double kBetaBig[] = {1.8, 2.0, 2.2, 2.2, 2.2, 2.3, 3.0, 3.0, 3.0, 3.0};
constexpr double kFLaux[] = {20, 7.0, 4.0, 4.0, 3.5, 2.5, 2.0, 2.0, 2.0, 2.0};
constexpr double kPi = 3.14159265358979323846;

// int_0^inf r^n exp(-a r^2) dr
double gint(int n, double a) { return std::tgamma((n + 1) * 0.5) / (2.0 * std::pow(a, (n + 1) * 0.5)); }

// l_val of the paper: highest l of the subshells occupied in Madelung order (3d from Sc, 4f from La, as pyscf's table)
// that an ECP core of ncore electrons (complete subshells 1s 2s 2p 3s 3p 3d 4s 4p 4d 4f 5s 5p 5d 5f) leaves; at least 1
// from Li on (the paper's note 48: Li, Be)
int valence_l(int Z, int ncore) {
  static constexpr int madelung[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {4, 0}, {3, 2}, {4, 1}, {5, 0}, {4, 2},
                                        {5, 1}, {6, 0}, {4, 3}, {5, 2}, {6, 1}, {7, 0}, {5, 3}, {6, 2}, {7, 1}};
  static constexpr int core[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {3, 2}, {4, 0},
                                    {4, 1}, {4, 2}, {4, 3}, {5, 0}, {5, 1}, {5, 2}, {5, 3}};
  const auto in_core = [&](int n, int l) {
    int left = ncore;
    for (auto [cn, cl] : core) {
      if (left <= 0) return false;
      if (cn == n && cl == l) return true;
      left -= 2 * (2 * cl + 1);
    }
    return false;
  };
  int lval = Z > 2 ? 1 : 0, left = Z;
  for (auto [n, l] : madelung) {
    if (left <= 0) break;
    if (!in_core(n, l)) lval = std::max(lval, l);
    left -= 2 * (2 * l + 1);
  }
  return lval;
}

// exponents (bohr^-2) of the auxiliary shells of one atom, grouped as (l, exponent) in the order they are emitted
std::vector<std::pair<int, double>> element_exponents(int Z, int ncore, const std::vector<const bite::Shell*>& shells) {
  int lmax = 0;
  for (const auto* s : shells) lmax = std::max(lmax, s->l);
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> amin(lmax + 1, inf), amax(lmax + 1, 0.0), aeff(lmax + 1, 0.0);
  for (const auto* s : shells) {
    const int l = s->l;
    const std::size_t np = s->exponents.size();
    for (double a : s->exponents) amin[l] = std::min(amin[l], a), amax[l] = std::max(amax[l], a);
    const double k = std::pow(2.0, 2 * l + 1) * std::pow(std::tgamma(l + 2.0), 2) / std::tgamma(2 * l + 3.0);
    for (int c = 0; c < s->ncontr; ++c) {
      // radial function sum_i c_i r^l exp(-a_i r^2) with normalised primitives; <r> of the normalised contraction
      double norm = 0, r1 = 0;
      for (std::size_t i = 0; i < np; ++i)
        for (std::size_t j = 0; j < np; ++j) {
          const double ci = s->coefficients[c * np + i] / std::sqrt(gint(2 * l + 2, 2 * s->exponents[i]));
          const double cj = s->coefficients[c * np + j] / std::sqrt(gint(2 * l + 2, 2 * s->exponents[j]));
          const double ab = s->exponents[i] + s->exponents[j];
          norm += ci * cj * gint(2 * l + 2, ab);
          r1 += ci * cj * gint(2 * l + 3, ab);
        }
      r1 /= norm;
      aeff[l] = std::max(aeff[l], 2.0 * k * k / (kPi * r1 * r1));
    }
  }

  const int lval = valence_l(Z, ncore);
  const int linc = Z > 18 ? 2 : 1;
  // the paper's max(2 l_val, l_max + l_inc); 2 l_max is the highest l any product of orbital shells reaches
  const int laux = std::min(std::max(2 * lval, lmax + linc), 2 * lmax);
  std::vector<std::pair<int, double>> out;
  for (int l = 0; l <= laux; ++l) {
    // couplings li x lj that contain l
    double lo = inf, hi = 0, eff = 0;
    for (int li = 0; li <= lmax; ++li)
      for (int lj = 0; lj <= lmax; ++lj)
        if (std::abs(li - lj) <= l && l <= li + lj) {
          lo = std::min(lo, amin[li] + amin[lj]);
          hi = std::max(hi, amax[li] + amax[lj]);
          eff = std::max(eff, aeff[li] + aeff[lj]);
        }
    const double top = l <= 2 * lval ? std::min(kFLaux[l] * eff, hi) : eff;
    const double beta = l <= 2 * lval ? kBetaSmall : kBetaBig[std::min(l, 9)];
    // a series whose top equals its bottom (a single primitive: a_eff is its exponent) is one function; the last bits of
    // a_eff must not round it up to two
    const int n = static_cast<int>(std::ceil(std::log(top / lo) / std::log(beta) - 1e-9)) + 1;
    for (int i = n - 1; i >= 0; --i) out.push_back({l, lo * std::pow(beta, i)});
  }
  return out;
}

}  // namespace

bite::Basis auto_aux(const Molecule& mol, const bite::Basis& orbital) {
  std::vector<bite::Shell> aux;
  for (std::size_t ia = 0; ia < mol.atoms.size(); ++ia) {
    const auto& at = mol.atoms[ia];
    std::vector<const bite::Shell*> mine;
    for (const auto& s : orbital.input_shells()) {
      const double d2 = std::pow(s.center[0] - at.position[0], 2) + std::pow(s.center[1] - at.position[1], 2) +
                        std::pow(s.center[2] - at.position[2], 2);
      if (d2 < 1e-12) mine.push_back(&s);
    }
    if (mine.empty()) throw std::invalid_argument("auto_aux: no orbital shell on atom " + std::to_string(ia));
    for (const auto& [l, a] : element_exponents(at.Z, ia < mol.ncore.size() ? mol.ncore[ia] : 0, mine)) {
      bite::Shell s;
      s.l = l;
      s.center = at.position;
      s.exponents = {a};
      s.coefficients = {1.0};
      s.atom = static_cast<int>(ia);
      aux.push_back(std::move(s));
    }
  }
  return bite::Basis(std::move(aux), bite::Angular::Spherical);
}

}  // namespace dusk
