// EEQ charges, written from the equations of Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019); constants (each
// checked against the Apache-2.0 sources of multicharge / mctc-lib named in eeq_params.cpp, nothing copied):
//  * covalent radius for the CN: 4/3 * Pyykko-Atsumi radius (Angstrom -> bohr), pair radius r_c = rcov_i + rcov_j
//  * CN_i = sum_{j != i} 1/2 (1 + erf(-kcn (r_ij - r_c) / r_c)),  kcn = 7.5 (dimensionless), no distance cutoff needed
//    below 25 bohr (pairs farther than that are skipped, as upstream)
//  * soft cap of the CN: CN' = ln(1 + e^8) - ln(1 + e^(8 - CN))   (upstream "cn_max = 8")
//  * right-hand side of the linear system: x_i = -chi_i + kcn_i * CN'_i / sqrt(CN'_i + 1e-14)
//  * matrix: A_ii = eta_i + sqrt(2/pi)/rad_i,  A_ij = erf(r_ij / sqrt(rad_i^2 + rad_j^2)) / r_ij
//  * charge constraint through a Lagrange multiplier: [A 1; 1^T 0] [q; lambda] = [x; Q]
#include "dusk/eeq.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"
#include "eeq/eeq_params.hpp"

namespace dusk {

namespace {

constexpr double kBohrPerAngstrom = 1.8897261246257702;  // bite::bohr_per_angstrom
constexpr double kCovScale = 4.0 / 3.0;                  // Pyykko-Atsumi radii scaled for CN counting (as in D3)
constexpr double kErfSteepness = 7.5;                    // "kcn" of the counting function
constexpr double kCnCap = 8.0;                           // soft cap of the CN
constexpr double kCutoff = 25.0;                         // bohr, pairs beyond are not counted
constexpr double kReg = 1.0e-14;                         // regularisation of sqrt(CN) at CN = 0

const eeq::EEQParam& checked(const Molecule& mol, std::size_t i) {
  const int Z = mol.atoms[i].Z;
  if (Z < 1 || Z > eeq::kMaxZ)
    throw std::invalid_argument("eeq: atom " + std::to_string(i) + " has Z = " + std::to_string(Z) +
                                ", parameters exist for 1..103");
  return eeq::param(Z);
}

double dist(const Molecule& mol, std::size_t i, std::size_t j) {
  double r2 = 0;
  for (int k = 0; k < 3; ++k) {
    const double d = mol.atoms[i].position[k] - mol.atoms[j].position[k];
    r2 += d * d;
  }
  return std::sqrt(r2);
}

// A of the linear system, with the row and column of the charge constraint
Matrix eeq_matrix(const Molecule& mol) {
  const std::size_t n = mol.atoms.size();
  constexpr double sqrt_2_over_pi = 0.7978845608028654;
  Matrix A(n + 1, n + 1, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const eeq::EEQParam& pi = checked(mol, i);
    A(i, i) = pi.eta + sqrt_2_over_pi / pi.rad;
    for (std::size_t j = 0; j < i; ++j) {
      const eeq::EEQParam& pj = eeq::param(mol.atoms[j].Z);
      const double r = dist(mol, i, j);
      if (r < 1e-8) throw std::invalid_argument("eeq: atoms " + std::to_string(j) + " and " + std::to_string(i) + " coincide");
      A(i, j) = A(j, i) = std::erf(r / std::sqrt(pi.rad * pi.rad + pj.rad * pj.rad)) / r;
    }
    A(i, n) = A(n, i) = 1.0;
  }
  return A;
}

}  // namespace

std::vector<double> eeq_coordination_numbers(const Molecule& mol) {
  const std::size_t n = mol.atoms.size();
  std::vector<double> cn(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) checked(mol, i);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const double r = dist(mol, i, j);
      if (r > kCutoff) continue;
      const double rc = kCovScale * kBohrPerAngstrom * (eeq::param(mol.atoms[i].Z).rcov + eeq::param(mol.atoms[j].Z).rcov);
      const double c = 0.5 * (1.0 + std::erf(-kErfSteepness * (r - rc) / rc));
      cn[i] += c;
      cn[j] += c;
    }
  for (double& c : cn) c = std::log(1.0 + std::exp(kCnCap)) - std::log(1.0 + std::exp(kCnCap - c));
  return cn;
}

std::vector<double> eeq_charges(const Molecule& mol, double total_charge) {
  const std::size_t n = mol.atoms.size();
  if (n == 0) return {};
  const std::vector<double> cn = eeq_coordination_numbers(mol);
  std::vector<double> b(n + 1);
  for (std::size_t i = 0; i < n; ++i) {
    const eeq::EEQParam& pi = eeq::param(mol.atoms[i].Z);
    b[i] = -pi.chi + pi.kcn * cn[i] / std::sqrt(cn[i] + kReg);
  }
  b[n] = total_charge;

  std::vector<double> x = la::lstsq(eeq_matrix(mol), std::move(b));
  x.resize(n);  // drop the Lagrange multiplier
  return x;
}

std::vector<double> eeq_charges(const Molecule& mol) { return eeq_charges(mol, mol.charge); }

// A q = b gives dE/dq . dq = y . (db - dA q) with A y = dE/dq (A is symmetric, the constraint row does not change)
void eeq_add_gradient(const Molecule& mol, const std::vector<double>& q, const std::vector<double>& dEdq, Matrix& gradient) {
  const std::size_t n = mol.atoms.size();
  if (q.size() != n || dEdq.size() != n || gradient.rows != n || gradient.cols != 3)
    throw std::invalid_argument("eeq_add_gradient: the sizes do not match the molecule");
  if (n == 0) return;
  std::vector<double> y = dEdq;
  y.push_back(0.0);
  y = la::lstsq(eeq_matrix(mol), std::move(y));
  // y . db/dCN with the capped CN = ln(1 + e^8) - ln(1 + e^(8 - cn)) of the plain sum cn
  const std::vector<double> cn = eeq_coordination_numbers(mol);
  std::vector<double> dcn(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double c = cn[i] + kReg, ex = std::exp(std::log(1.0 + std::exp(kCnCap)) - cn[i]);  // 1 + e^(8 - cn)
    dcn[i] = y[i] * eeq::param(mol.atoms[i].Z).kcn * (1.0 - 0.5 * cn[i] / c) / std::sqrt(c) * (1.0 - 1.0 / ex);
  }
  constexpr double two_over_sqrt_pi = 1.1283791670955126;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      const eeq::EEQParam &pi = eeq::param(mol.atoms[i].Z), &pj = eeq::param(mol.atoms[j].Z);
      const double r = dist(mol, i, j), g = 1.0 / std::sqrt(pi.rad * pi.rad + pj.rad * pj.rad);
      double d = -(y[i] * q[j] + y[j] * q[i]) * (two_over_sqrt_pi * g * std::exp(-g * g * r * r) - std::erf(g * r) / r) / r;
      if (r <= kCutoff) {
        const double rc = kCovScale * kBohrPerAngstrom * (pi.rcov + pj.rcov), x = kErfSteepness * (r - rc) / rc;
        d -= (dcn[i] + dcn[j]) * 0.5 * two_over_sqrt_pi * kErfSteepness / rc * std::exp(-x * x);
      }
      for (int k = 0; k < 3; ++k) {
        const double t = d * (mol.atoms[i].position[k] - mol.atoms[j].position[k]) / r;
        gradient(i, k) += t, gradient(j, k) -= t;
      }
    }
}

}  // namespace dusk
