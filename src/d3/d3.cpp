// DFT-D3 dispersion, written from the equations of Grimme et al., J. Chem. Phys. 132, 154104 (2010) (zero damping, ATM)
// and J. Comput. Chem. 32, 1456 (2011) (BJ damping). The conventions below were checked against the Apache-2.0 sources
// named in d3_params.cpp (tad-dftd3, tad-mctc); nothing is copied. Analytic gradient: own derivation (chain rule through
// the coordination numbers), checked against simple-dftd3 and finite differences in tests/test_d3.cpp.
//
// Constants and their origin:
//  * CN_i = sum_j 1/(1 + exp(-k1 (rc/r - 1))), k1 = 16, rc = rcov_i + rcov_j with rcov = 4/3 Pyykko-Atsumi radii (the
//    table of the EEQ module = tad-mctc COV_D3), cut-off 40 bohr, no cap (tad-mctc ncoord, tad-dftd3 defaults.py)
//  * weights exp(-4 (CN - CN_ref)^2) over the references of the element, normalised; if the normalisation underflows,
//    the reference with the largest CN_ref gets weight 1 (tad-dftd3 model/weights.py)
//  * C6_ij = sum_ab w_ia w_jb C6ref(Zi a, Zj b); C8 = 3 C6 r4r2_i r4r2_j, r4r2 = sqrt(0.5 sqrt(Z) <r4>/<r2>)
//  * two-body cut-off 60 bohr, three-body 40 bohr on all three distances (tad-dftd3 defaults.py, = simple-dftd3)
//  * ATM: E3 = s9 sum_{i<j<k} sqrt(|C6ij C6ik C6jk|) (3/8 s/(rij rik rjk)^5 + 1/(rij rik rjk)^3) fdamp,
//    s = (a + c - b)(a - c + b)(-a + c + b) with a, b, c = rij^2, rik^2, rjk^2,
//    fdamp = 1/(1 + 6 (R0ij R0ik R0jk/(rij rik rjk))^((alp + 2)/3)), R0 = 4/3 R0AB (tad-dftd3 damping/atm.py)
#include "dusk/d3.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>

#include "d3/d3_params.hpp"
#include "d4/d4_params.hpp"
#include "eeq/eeq_params.hpp"

namespace dusk {

namespace {

using d3::kMaxRef;

constexpr double kBohrPerAngstrom = 1.8897261246257702;  // bite::bohr_per_angstrom
constexpr double kCnK1 = 16.0;
constexpr double kCnCutoff = 40.0;
constexpr double kWf = 4.0;
constexpr double kCutoff2 = 60.0, kCutoff3 = 40.0;
constexpr double kRs9 = 4.0 / 3.0;

void check_atoms(const Molecule& mol) {
  const std::size_t n = mol.atoms.size();
  for (std::size_t i = 0; i < n; ++i) {
    const int Z = mol.atoms[i].Z;
    if (Z < 1 || Z > d3::kMaxZ)
      throw std::invalid_argument("d3: atom " + std::to_string(i) + " has Z = " + std::to_string(Z) +
                                  ", parameters exist for 1..103");
  }
}

// r_i - r_j and |r_i - r_j|
double diff(const Molecule& mol, std::size_t i, std::size_t j, double d[3]) {
  double r2 = 0;
  for (int k = 0; k < 3; ++k) {
    d[k] = mol.atoms[i].position[k] - mol.atoms[j].position[k];
    r2 += d[k] * d[k];
  }
  return std::sqrt(r2);
}

double rcov(int Z) { return (4.0 / 3.0) * kBohrPerAngstrom * eeq::param(Z).rcov; }
double r4r2(int Z) { return std::sqrt(0.5 * d4::r4_over_r2(Z) * std::sqrt(static_cast<double>(Z))); }

// counting function and its derivative d/dr
double count(double r, double rc, double* dcount) {
  const double e = std::exp(-kCnK1 * (rc / r - 1.0));
  const double f = 1.0 / (1.0 + e);
  if (dcount) *dcount = -kCnK1 * rc / (r * r) * e * f * f;
  return f;
}

}  // namespace

D3Parameters d3_parameters(const std::string& functional, D3Damping damping) {
  std::string key = functional;
  std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  D3Parameters p;
  if (d3::find_functional(key, damping, p)) return p;
  throw std::invalid_argument(std::string("d3: no D3(") + (damping == D3Damping::bj ? "BJ" : "0") +
                              ") parameters for functional '" + functional + "'");
}

std::vector<std::string> d3_functionals() { return d3::functional_names(); }

std::vector<double> d3_coordination_numbers(const Molecule& mol) {
  check_atoms(mol);
  const std::size_t n = mol.atoms.size();
  std::vector<double> cn(n, 0.0);
  double d[3];
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const double r = diff(mol, i, j, d);
      if (r > kCnCutoff) continue;
      const double c = count(r, rcov(mol.atoms[i].Z) + rcov(mol.atoms[j].Z), nullptr);
      cn[i] += c;
      cn[j] += c;
    }
  return cn;
}

D3Result d3_dispersion(const Molecule& mol, const D3Parameters& p, bool want_gradient) {
  check_atoms(mol);
  const std::size_t n = mol.atoms.size();
  D3Result res;
  if (want_gradient) res.gradient = Matrix(n, 3);
  if (n == 0) return res;
  double d[3];
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (diff(mol, i, j, d) < 1e-8)
        throw std::invalid_argument("d3: atoms " + std::to_string(j) + " and " + std::to_string(i) + " coincide");

  res.cn = d3_coordination_numbers(mol);

  // reference weights and their CN derivatives
  std::vector<double> gw(n * kMaxRef, 0.0), dgw(n * kMaxRef, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const int Z = mol.atoms[i].Z, nr = d3::nref(Z);
    double g[kMaxRef], dg[kMaxRef], norm = 0, dnorm = 0, maxcn = -1;
    for (int a = 0; a < nr; ++a) {
      const double dcn = res.cn[i] - d3::refcn(Z, a);
      g[a] = std::exp(-kWf * dcn * dcn);
      dg[a] = -2.0 * kWf * dcn * g[a];
      norm += g[a];
      dnorm += dg[a];
      maxcn = std::max(maxcn, d3::refcn(Z, a));
    }
    for (int a = 0; a < nr; ++a) {
      double w = g[a] / norm, dw = dg[a] / norm - g[a] * dnorm / (norm * norm);
      if (!std::isfinite(w)) w = (d3::refcn(Z, a) == maxcn) ? 1.0 : 0.0, dw = 0.0;
      if (!std::isfinite(dw)) dw = 0.0;
      gw[i * kMaxRef + a] = w;
      dgw[i * kMaxRef + a] = dw;
    }
  }

  // C6_ij and dC6_ij/dCN_i (dc6[i n + j])
  res.c6.assign(n * n, 0.0);
  std::vector<double> dc6(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) {
      const int Zi = mol.atoms[i].Z, Zj = mol.atoms[j].Z;
      double c = 0, dci = 0, dcj = 0;
      for (int a = 0; a < d3::nref(Zi); ++a)
        for (int b = 0; b < d3::nref(Zj); ++b) {
          const double ref = d3::c6ref(Zi, a, Zj, b);
          c += gw[i * kMaxRef + a] * gw[j * kMaxRef + b] * ref;
          dci += dgw[i * kMaxRef + a] * gw[j * kMaxRef + b] * ref;
          dcj += gw[i * kMaxRef + a] * dgw[j * kMaxRef + b] * ref;
        }
      res.c6[i * n + j] = res.c6[j * n + i] = c;
      dc6[i * n + j] = dci;
      dc6[j * n + i] = dcj;
    }

  std::vector<double> rr(n);
  for (std::size_t i = 0; i < n; ++i) rr[i] = r4r2(mol.atoms[i].Z);
  std::vector<double> dEdcn(n, 0.0);
  auto add_pair = [&](std::size_t i, std::size_t j, const double* dij, double f) {  // f d|r_i - r_j|/dr
    for (int k = 0; k < 3; ++k) {
      res.gradient(i, k) += f * dij[k];
      res.gradient(j, k) -= f * dij[k];
    }
  };

  // two-body term
  double e2 = 0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const double r = diff(mol, i, j, d);
      if (r > kCutoff2) continue;
      const double qq = 3.0 * rr[i] * rr[j];
      const double r2 = r * r, r6 = r2 * r2 * r2, r8 = r6 * r2;
      double D, dD;  // damped 1/r^n sum and its r derivative
      if (p.damping == D3Damping::bj) {
        const double r0 = p.a1 * std::sqrt(qq) + p.a2;
        const double r06 = std::pow(r0, 6), r08 = std::pow(r0, 8);
        const double t6 = 1.0 / (r6 + r06), t8 = 1.0 / (r8 + r08);
        D = p.s6 * t6 + p.s8 * qq * t8;
        dD = -6.0 * p.s6 * r6 / r * t6 * t6 - 8.0 * p.s8 * qq * r8 / r * t8 * t8;
      } else {
        const double r0 = d3::rvdw(mol.atoms[i].Z, mol.atoms[j].Z);
        const double a6 = p.alp, a8 = p.alp + 2.0;
        const double t6 = 6.0 * std::pow(p.rs6 * r0 / r, a6), t8 = 6.0 * std::pow(p.rs8 * r0 / r, a8);
        const double f6 = 1.0 / (1.0 + t6), f8 = 1.0 / (1.0 + t8);
        D = p.s6 * f6 / r6 + p.s8 * qq * f8 / r8;
        dD = p.s6 * (a6 * t6 * f6 * f6 - 6.0 * f6) / (r6 * r) + p.s8 * qq * (a8 * t8 * f8 * f8 - 8.0 * f8) / (r8 * r);
      }
      const double c6 = res.c6[i * n + j];
      e2 -= c6 * D;
      if (want_gradient) {
        add_pair(i, j, d, -c6 * dD / r);
        dEdcn[i] -= dc6[i * n + j] * D;
        dEdcn[j] -= dc6[j * n + i] * D;
      }
    }
  res.e2 = e2;

  // three-body term
  if (p.s9 != 0.0 && n >= 3) {
    const double pexp = (p.alp + 2.0) / 3.0;
    double e3 = 0, dij[3], dik[3], djk[3];
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) {
        const double rij = diff(mol, i, j, dij);
        if (rij > kCutoff3) continue;
        const int Zi = mol.atoms[i].Z, Zj = mol.atoms[j].Z;
        for (std::size_t k = 0; k < j; ++k) {
          const double rik = diff(mol, i, k, dik), rjk = diff(mol, j, k, djk);
          if (rik > kCutoff3 || rjk > kCutoff3) continue;
          const int Zk = mol.atoms[k].Z;
          const double r0 = kRs9 * d3::rvdw(Zi, Zj) * kRs9 * d3::rvdw(Zi, Zk) * kRs9 * d3::rvdw(Zj, Zk);
          const double a = rij * rij, b = rik * rik, c = rjk * rjk;
          const double r2 = a * b * c, r1 = std::sqrt(r2), r3 = r1 * r2, r5 = r2 * r3;
          const double P = a + c - b, Q = a - c + b, R = -a + c + b, s = P * Q * R;
          const double ang = 0.375 * s / r5 + 1.0 / r3;
          const double t = 6.0 * std::pow(r0 / r1, pexp), fd = 1.0 / (1.0 + t);
          const double c6ij = res.c6[i * n + j], c6ik = res.c6[i * n + k], c6jk = res.c6[j * n + k];
          const double c9 = p.s9 * std::sqrt(std::abs(c6ij * c6ik * c6jk));
          const double A = ang * fd;
          e3 += c9 * A;
          if (!want_gradient) continue;
          // dA/dx for x = a, b, c (squared distances)
          auto dA = [&](double x, double ds) {
            const double dang = 0.375 * (ds / r5 - 2.5 * s / (r5 * x)) - 1.5 / (r3 * x);
            return dang * fd + ang * fd * fd * pexp * t / (2.0 * x);
          };
          add_pair(i, j, dij, 2.0 * c9 * dA(a, Q * R + P * R - P * Q));
          add_pair(i, k, dik, 2.0 * c9 * dA(b, -Q * R + P * R + P * Q));
          add_pair(j, k, djk, 2.0 * c9 * dA(c, Q * R - P * R + P * Q));
          // dE/dC6_xy = E/(2 C6_xy); C6 > 0 for every element pair
          const double e = c9 * A;
          dEdcn[i] += 0.5 * e * (dc6[i * n + j] / c6ij + dc6[i * n + k] / c6ik);
          dEdcn[j] += 0.5 * e * (dc6[j * n + i] / c6ij + dc6[j * n + k] / c6jk);
          dEdcn[k] += 0.5 * e * (dc6[k * n + i] / c6ik + dc6[k * n + j] / c6jk);
        }
      }
    res.e3 = e3;
  }
  res.energy = res.e2 + res.e3;

  // chain rule through the coordination numbers
  if (want_gradient)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) {
        const double r = diff(mol, i, j, d);
        if (r > kCnCutoff) continue;
        double dc;
        count(r, rcov(mol.atoms[i].Z) + rcov(mol.atoms[j].Z), &dc);
        add_pair(i, j, d, (dEdcn[i] + dEdcn[j]) * dc / r);
      }
  return res;
}

}  // namespace dusk
