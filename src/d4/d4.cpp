// D4 dispersion, written from the equations of Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019) and 147, 034112
// (2017) and the D3 two-body / Axilrod-Teller-Muto forms. Each convention below was checked against the Apache-2.0
// sources named in d4_params.cpp (tad-dftd4, tad-mctc); nothing is copied.
//
// Constants and their origin:
//  * covalent CN: erf counting 1/2 (1 + erf(-7.5 (r - rc)/rc)), rc = rcov_i + rcov_j with rcov = 4/3 * Pyykko-Atsumi radii
//    (the table of the EEQ module), times den = k4 exp(-(|dEN| + k5)^2 / k6) with Pauling EN, k4 = 4.10451, k5 = 19.08857,
//    k6 = 2 * 11.28174^2; cutoff 30 bohr, no cap (tad-mctc ncoord/d4.py + defaults.py, D4 paper 2019)
//  * weighting factor wf = 6.0, Gaussians exp(-wf * igw * (CN - CN_ref)^2), igw = 1..refc (refc = 1 or 3), normalised;
//    all weights vanish -> the reference with the largest CN gets weight 1 (tad-dftd4 model/d4.py)
//  * charge scaling zeta(gam, qref, q) = exp(ga (1 - exp(gc gam (1 - (zeff + qref)/(zeff + q))))) for zeff + q > 0, else
//    exp(ga); ga = 3, gc = 2 (D4 paper Eq. 4-5; tad-dftd4 model/base.py)
//  * reference alpha: ascale * max(0, alpha_ref - scount * secscale[sys] * secalpha[sys] * zeta(gam[sys], zeff[sys], refh))
//    (D4 paper: the hydrogen / secondary-system contribution is removed; tad-dftd4 model/base.py)
//  * Casimir-Polder: C6_AB = 3/pi sum_k w_k alpha_A(i w_k) alpha_B(i w_k) on the 23-point grid below (trapezoid weights)
//  * C8_AB = 3 r4r2_A r4r2_B C6_AB, r4r2 = sqrt(0.5 sqrt(Z) <r4>/<r2>)
//  * rational damping: R0_AB = a1 sqrt(3 r4r2_A r4r2_B) + a2; terms s6 C6/(r^6 + R0^6), s8 C8/(r^8 + R0^8); cutoff 60 bohr
//  * ATM: E3 = s9 sum_{i<j<k} C9 (3 cos cos cos + 1)/(rij rjk rik)^3 / (1 + 6 (R0ij R0jk R0ik/(rij rjk rik))^(alp/3)),
//    alp = 16, R0 as above, C9 = sqrt(|C6ij C6jk C6ik|) from the C6 at q = 0 (zeta at q = 0), all three distances <= 40 bohr
#include "dusk/d4.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>

#include "d4/d4_params.hpp"
#include "eeq/eeq_params.hpp"
#include "dusk/eeq.hpp"

namespace dusk {

namespace {

using d4::kMaxRef;
using d4::kNFreq;

constexpr double kBohrPerAngstrom = 1.8897261246257702;  // bite::bohr_per_angstrom
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kCnSteepness = 7.5;
constexpr double kCnCutoff = 30.0;
constexpr double kEnK4 = 4.10451, kEnK5 = 19.08857, kEnK6 = 2 * 11.28174 * 11.28174;
constexpr double kWf = 6.0, kGa = 3.0, kGc = 2.0;
constexpr double kCutoff2 = 60.0, kCutoff3 = 40.0;
constexpr double kAtmAlpha = 16.0;

// imaginary frequency grid (Eh) of the 23 reference polarizabilities; the integration weights are the trapezoid weights
// 1/2 (w_{k+1} - w_{k-1}) (the first and last interval halved), identical to the 23 numbers in tad-dftd4 utils.py
constexpr double kFreq[kNFreq] = {1e-6, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
                                  1.2,  1.4,  1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 7.5, 10.0};

void check_atoms(const Molecule& mol) {
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) {
    const int Z = mol.atoms[i].Z;
    if (Z < 1 || Z > d4::kMaxZ)
      throw std::invalid_argument("d4: atom " + std::to_string(i) + " has Z = " + std::to_string(Z) +
                                  ", parameters exist for 1..103");
  }
}

double dist(const Molecule& mol, std::size_t i, std::size_t j) {
  double r2 = 0;
  for (int k = 0; k < 3; ++k) {
    const double d = mol.atoms[i].position[k] - mol.atoms[j].position[k];
    r2 += d * d;
  }
  return std::sqrt(r2);
}

double zeta(double gam, double qref, double qmod) {
  if (!(qmod > 0.0)) return std::exp(kGa);
  return std::exp(kGa * (1.0 - std::exp(gam * kGc * (1.0 - qref / qmod))));
}

// d zeta / d qmod
double dzeta(double gam, double qref, double qmod) {
  if (!(qmod > 0.0)) return 0.0;
  return -kGa * gam * kGc * qref / (qmod * qmod) * std::exp(gam * kGc * (1.0 - qref / qmod)) * zeta(gam, qref, qmod);
}

// weighted polarizability alpha_i(i w) of every atom: sum over references of weight * charge-scaled alpha_ref.
// `q` empty -> all charges zero.
// dcn, dq: if given, d alpha_i / d CN_i and d alpha_i / d q_i, same layout
std::vector<double> weighted_alpha(const Molecule& mol, const std::vector<double>& cn, const std::vector<double>* q,
                                   std::vector<double>* dcn = nullptr, std::vector<double>* dq = nullptr) {
  const std::size_t n = mol.atoms.size();
  std::vector<double> aiw(n * kNFreq, 0.0);
  if (dcn) dcn->assign(n * kNFreq, 0.0);
  if (dq) dq->assign(n * kNFreq, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const int Z = mol.atoms[i].Z;
    const d4::RefData& rd = d4::ref(Z);
    double expw[kMaxRef] = {}, dexpw[kMaxRef] = {};
    double norm = 0, dnorm = 0, maxcn = 0;
    for (int a = 0; a < kMaxRef; ++a) {
      if (rd.refc[a] <= 0) continue;
      maxcn = std::max(maxcn, rd.refcn[a]);
      const double d = cn[i] - rd.refcn[a];
      const double t = std::exp(-d * d);
      for (int ig = 1; ig <= rd.refc[a]; ++ig) {
        const double e = std::pow(t, ig * kWf);
        expw[a] += e, dexpw[a] -= 2 * ig * kWf * d * e;
      }
      norm += expw[a], dnorm += dexpw[a];
    }
    double gw[kMaxRef] = {}, dgw[kMaxRef] = {};
    for (int a = 0; a < kMaxRef; ++a) {
      if (rd.refc[a] <= 0) continue;
      gw[a] = expw[a] / norm, dgw[a] = (dexpw[a] - gw[a] * dnorm) / norm;
      if (!std::isfinite(gw[a])) gw[a] = (rd.refcn[a] == maxcn) ? 1.0 : 0.0;
      if (!std::isfinite(dgw[a])) dgw[a] = 0.0;
    }
    const double zeff = d4::zeff(Z), gam = d4::gam(Z);
    const double qi = q ? (*q)[i] : 0.0;
    for (int a = 0; a < kMaxRef; ++a) {
      if (rd.refc[a] <= 0 || gw[a] == 0.0) continue;
      const double zi = zeta(gam, rd.refq[a] + zeff, qi + zeff);
      const double dzi = dq ? dzeta(gam, rd.refq[a] + zeff, qi + zeff) : 0.0;
      const int sys = rd.refsys[a];
      double zs = 0;
      if (sys > 0) zs = zeta(d4::gam(sys), d4::zeff(sys), rd.refh[a] + d4::zeff(sys));
      const double* sa = d4::sec_alpha(sys);
      const double ss = d4::sec_scale(sys);
      for (int w = 0; w < kNFreq; ++w) {
        double alpha = rd.refascale[a] * (rd.refalpha[a][w] - rd.refscount[a] * ss * sa[w] * zs);
        if (!(alpha > 0.0)) alpha = 0.0;
        aiw[i * kNFreq + w] += zi * gw[a] * alpha;
        if (dcn) (*dcn)[i * kNFreq + w] += zi * dgw[a] * alpha;
        if (dq) (*dq)[i * kNFreq + w] += dzi * gw[a] * alpha;
      }
    }
  }
  return aiw;
}

// trapezoid weights of the frequency grid
std::array<double, kNFreq> frequency_weights() {
  std::array<double, kNFreq> wts;
  for (int k = 0; k < kNFreq; ++k) {
    const double lo = (k == 0) ? kFreq[0] : kFreq[k - 1];
    const double hi = (k == kNFreq - 1) ? kFreq[k] : kFreq[k + 1];
    wts[k] = 0.5 * (hi - lo);
  }
  return wts;
}

// dE/dx_i of a quantity x_i (CN or charge) from dE/dC6_ij (symmetric, each pair once) and d alpha_i / d x_i
void add_c6_chain(const std::vector<double>& dEdc6, const std::vector<double>& aiw, const std::vector<double>& daiw,
                  std::vector<double>& dEdx) {
  const std::array<double, kNFreq> wts = frequency_weights();
  const std::size_t n = dEdx.size();
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      if (i == j) continue;
      double s = 0;
      for (int k = 0; k < kNFreq; ++k) s += wts[k] * daiw[i * kNFreq + k] * aiw[j * kNFreq + k];
      dEdx[i] += dEdc6[i * n + j] * 3.0 / kPi * s;
    }
}

// C6_ij = 3/pi sum_k wts_k alpha_i(i w_k) alpha_j(i w_k)
std::vector<double> c6_matrix(const std::vector<double>& aiw, std::size_t n) {
  const std::array<double, kNFreq> wts = frequency_weights();
  std::vector<double> c6(n * n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) {
      double s = 0;
      for (int k = 0; k < kNFreq; ++k) s += wts[k] * aiw[i * kNFreq + k] * aiw[j * kNFreq + k];
      c6[i * n + j] = c6[j * n + i] = 3.0 / kPi * s;
    }
  return c6;
}

// contribution of a pair to both D4 coordination numbers, and its derivative with respect to r
std::pair<double, double> cn_pair(int Zi, int Zj, double r) {
  const double rc = (4.0 / 3.0) * kBohrPerAngstrom * (eeq::param(Zi).rcov + eeq::param(Zj).rcov);
  const double den_en = std::abs(d4::pauling_en(Zi) - d4::pauling_en(Zj)) + kEnK5;
  const double den = kEnK4 * std::exp(-den_en * den_en / kEnK6), x = -kCnSteepness * (r - rc) / rc;
  return {den * 0.5 * (1.0 + std::erf(x)), -den * kCnSteepness / rc * std::exp(-x * x) / std::sqrt(kPi)};
}

double r4r2(int Z) { return std::sqrt(0.5 * d4::r4_over_r2(Z) * std::sqrt(static_cast<double>(Z))); }

}  // namespace

D4Parameters d4_parameters(const std::string& functional) {
  std::string key = functional;
  std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (key == "b3lyp5") key = "b3lyp";  // ORCA's B3LYP; the D3 table has the same alias
  if (const D4Parameters* p = d4::find_functional(key)) return *p;
  throw std::invalid_argument("d4: no D4 parameters for functional '" + functional + "'");
}

std::vector<double> d4_coordination_numbers(const Molecule& mol) {
  check_atoms(mol);
  const std::size_t n = mol.atoms.size();
  std::vector<double> cn(n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const double r = dist(mol, i, j);
      if (r > kCnCutoff) continue;
      const double c = cn_pair(mol.atoms[i].Z, mol.atoms[j].Z, r).first;
      cn[i] += c;
      cn[j] += c;
    }
  return cn;
}

D4Result d4_dispersion(const Molecule& mol, const D4Parameters& p, double total_charge, bool gradient) {
  check_atoms(mol);
  const std::size_t n = mol.atoms.size();
  D4Result res;
  if (n == 0) return res;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (dist(mol, i, j) < 1e-8)
        throw std::invalid_argument("d4: atoms " + std::to_string(j) + " and " + std::to_string(i) + " coincide");

  res.cn = d4_coordination_numbers(mol);
  res.charges = eeq_charges(mol, total_charge);
  std::vector<double> acn, aq, dEdc6(gradient ? n * n : 0, 0.0), dEdcn(n, 0.0), dEdq(n, 0.0);
  const std::vector<double> aiw = weighted_alpha(mol, res.cn, &res.charges, gradient ? &acn : nullptr, gradient ? &aq : nullptr);
  res.c6 = c6_matrix(aiw, n);
  if (gradient) res.gradient = Matrix(n, 3);
  // t = dE/d(r_ab^2) at fixed C6
  const auto pull = [&](std::size_t a, std::size_t b, double t) {
    for (int k = 0; k < 3; ++k) {
      const double d = 2 * t * (mol.atoms[a].position[k] - mol.atoms[b].position[k]);
      res.gradient(a, k) += d, res.gradient(b, k) -= d;
    }
  };

  std::vector<double> rr(n);
  for (std::size_t i = 0; i < n; ++i) rr[i] = r4r2(mol.atoms[i].Z);

  double e2 = 0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const double r = dist(mol, i, j);
      if (r > kCutoff2) continue;
      const double qq = 3.0 * rr[i] * rr[j];
      const double r0 = p.a1 * std::sqrt(qq) + p.a2;
      const double c6 = res.c6[i * n + j];
      const double r2 = r * r, r6 = r2 * r2 * r2, r8 = r6 * r2;
      const double d6 = 1.0 / (r6 + std::pow(r0, 6)), d8 = 1.0 / (r8 + std::pow(r0, 8));
      e2 -= p.s6 * c6 * d6 + p.s8 * c6 * qq * d8;
      if (!gradient) continue;
      dEdc6[i * n + j] = dEdc6[j * n + i] = -(p.s6 * d6 + p.s8 * qq * d8);
      pull(i, j, c6 * r2 * r2 * (3 * p.s6 * d6 * d6 + 4 * p.s8 * qq * d8 * d8 * r2));
    }
  if (gradient) add_c6_chain(dEdc6, aiw, acn, dEdcn), add_c6_chain(dEdc6, aiw, aq, dEdq);
  res.e2 = e2;

  if (p.s9 != 0.0 && n >= 3) {
    const std::vector<double> ain = weighted_alpha(mol, res.cn, nullptr, gradient ? &acn : nullptr), c6n = c6_matrix(ain, n);
    double e3 = 0;
    std::fill(dEdc6.begin(), dEdc6.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) {
        const double rij = dist(mol, i, j);
        if (rij > kCutoff3) continue;
        const double r0ij = p.a1 * std::sqrt(3.0 * rr[i] * rr[j]) + p.a2;
        for (std::size_t k = 0; k < j; ++k) {
          const double rik = dist(mol, i, k), rjk = dist(mol, j, k);
          if (rik > kCutoff3 || rjk > kCutoff3) continue;
          const double r0ik = p.a1 * std::sqrt(3.0 * rr[i] * rr[k]) + p.a2;
          const double r0jk = p.a1 * std::sqrt(3.0 * rr[j] * rr[k]) + p.a2;
          const double r2ij = rij * rij, r2ik = rik * rik, r2jk = rjk * rjk;
          const double r2 = r2ij * r2ik * r2jk, r1 = std::sqrt(r2), r3 = r1 * r2, r5 = r2 * r3;
          const double s = (r2ij + r2jk - r2ik) * (r2ij - r2jk + r2ik) * (-r2ij + r2jk + r2ik);
          const double ang = 0.375 * s / r5 + 1.0 / r3;
          const double damp = 6.0 * std::pow(r0ij * r0ik * r0jk / r1, kAtmAlpha / 3.0), fdamp = 1.0 / (1.0 + damp);
          const double c9 = std::sqrt(std::abs(c6n[i * n + j] * c6n[i * n + k] * c6n[j * n + k]));
          e3 += ang * fdamp * c9;
          if (!gradient) continue;
          // by the squared distances: r1^2 is their product, s = u v w
          const double u = r2ij + r2jk - r2ik, v = r2ij - r2jk + r2ik, w = -r2ij + r2jk + r2ik;
          const auto by = [&](double x2, double ds) {
            return p.s9 * c9 * fdamp * (0.375 * ds / r5 - (0.9375 * s / r5 + 1.5 / r3) / x2 + ang * kAtmAlpha / 6.0 * damp * fdamp / x2);
          };
          pull(i, j, by(r2ij, v * w + u * w - u * v));
          pull(i, k, by(r2ik, -v * w + u * w + u * v));
          pull(j, k, by(r2jk, v * w - u * w + u * v));
          const double h = 0.5 * p.s9 * ang * fdamp * c9;
          for (const auto& [a, b] : {std::pair{i, j}, std::pair{i, k}, std::pair{j, k}})
            if (c6n[a * n + b] != 0.0) dEdc6[a * n + b] += h / c6n[a * n + b], dEdc6[b * n + a] += h / c6n[a * n + b];
        }
      }
    res.e3 = p.s9 * e3;
    if (gradient) add_c6_chain(dEdc6, ain, acn, dEdcn);
  }
  if (gradient) {
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) {
        const double r = dist(mol, i, j);
        if (r <= kCnCutoff) pull(i, j, (dEdcn[i] + dEdcn[j]) * cn_pair(mol.atoms[i].Z, mol.atoms[j].Z, r).second / (2 * r));
      }
    eeq_add_gradient(mol, res.charges, dEdq, res.gradient);
  }
  res.energy = res.e2 + res.e3;
  return res;
}

D4Result d4_dispersion(const Molecule& mol, const D4Parameters& params) {
  return d4_dispersion(mol, params, mol.charge);
}

}  // namespace dusk
