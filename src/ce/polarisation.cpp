// CE-model polarisation energy (include/dusk/ce.hpp). Table: data/ce/README.md has the source of every number.
#include <cmath>
#include <span>
#include <stdexcept>
#include <string>

#include <bite/derivatives.hpp>

#include "dusk/ce.hpp"

namespace dusk {
namespace {

struct Entry {
  int Z, charge;
  double alpha;  // bohr^3
};

// Isolated neutral atoms, the values the CE model takes from Thakkar and Lupinetti (2006). Only elements whose value
// could be traced are listed (data/ce/README.md says to which source, and which ones still need a look at the
// chapter itself); the rest throws.
constexpr Entry kNeutral[] = {
    {1, 0, 4.5},     {3, 0, 164.0},   {4, 0, 37.74},  {5, 0, 20.43},  {6, 0, 11.67},  {7, 0, 7.26},
    {8, 0, 5.24},    {9, 0, 3.70},    {11, 0, 162.9}, {12, 0, 71.22}, {13, 0, 57.74}, {14, 0, 37.17},
    {15, 0, 24.93},  {16, 0, 19.37},  {17, 0, 14.57}, {18, 0, 11.085}, {19, 0, 291.1}, {20, 0, 157.9},
    {35, 0, 21.13},  {37, 0, 316.2},  {38, 0, 199.0}, {53, 0, 32.98}, {55, 0, 396.0}, {56, 0, 273.5},
};
// Monatomic ions: Mackenzie et al., IUCrJ 4, 575 (2017), Table 1.
constexpr Entry kIon[] = {
    {3, 1, 0.190},  {11, 1, 0.986}, {19, 1, 5.4},  {37, 1, 9.1},  {55, 1, 15.7},
    {4, 2, 0.052},  {12, 2, 0.482}, {20, 2, 3.2},  {38, 2, 5.8},  {56, 2, 10.6},
    {9, -1, 7.25},  {17, -1, 21.2}, {35, -1, 27.9}, {53, -1, 39.6},
};

}  // namespace

std::vector<std::array<double, 3>> molecular_field(const Molecule& mol, const bite::Basis& basis, const Matrix& D,
                                                   const std::vector<std::array<double, 3>>& points, int threads) {
  const std::size_t n = basis.nbf();
  if (D.rows != n || D.cols != n) throw std::invalid_argument("molecular_field: the density does not fit the basis");
  std::vector<std::array<double, 3>> F(points.size(), {0.0, 0.0, 0.0});
  if (points.empty()) return F;

  // electrons: bite returns sum_mn D_mn dV_mn/dC with V = -q/|r - C|, i.e. for q = 1 the gradient of the electrons'
  // potential phi_e(C) = -Int rho/|r - C|; the field is minus that (sign pinned by the test "ce: field ... finite difference")
  std::vector<bite::PointCharge> unit;
  unit.reserve(points.size());
  for (const auto& p : points) unit.push_back({1.0, p});
  bite::ExecOptions e;
  e.nthreads = threads;
  const std::vector<double> dphi = bite::nuclear_charge_deriv(basis, unit, std::span<const double>(D.a), e);
  for (std::size_t k = 0; k < points.size(); ++k)
    for (int x = 0; x < 3; ++x) F[k][x] = -dphi[3 * k + x];

  // nuclei: Z (C - R) / |C - R|^3
  for (std::size_t k = 0; k < points.size(); ++k)
    for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
      double d[3], r2 = 0;
      for (int x = 0; x < 3; ++x) {
        d[x] = points[k][x] - mol.atoms[a].position[x];
        r2 += d[x] * d[x];
      }
      if (r2 < 1e-20) throw std::invalid_argument("molecular_field: point " + std::to_string(k) + " lies on a nucleus");
      const double f = mol.z_eff(a) / (r2 * std::sqrt(r2));
      for (int x = 0; x < 3; ++x) F[k][x] += f * d[x];
    }
  return F;
}

double ce_polarisability(int Z, int ion_charge) {
  if (ion_charge == 0) {
    for (const Entry& t : kNeutral)
      if (t.Z == Z) return t.alpha;
    throw std::invalid_argument("ce_polarisability: no value for the neutral atom Z = " + std::to_string(Z) +
                                " (data/ce/README.md); pass the polarisabilities yourself");
  }
  for (const Entry& t : kIon)
    if (t.Z == Z && t.charge == ion_charge) return t.alpha;
  throw std::invalid_argument("ce_polarisability: no value for the monatomic ion Z = " + std::to_string(Z) +
                              ", charge " + std::to_string(ion_charge) +
                              " (data/ce/README.md); pass the polarisabilities yourself");
}

std::vector<double> ce_polarisabilities(const Molecule& mol) {
  std::vector<double> alpha;
  alpha.reserve(mol.atoms.size());
  const bool ion = mol.atoms.size() == 1 && mol.charge != 0;
  for (const auto& atom : mol.atoms) alpha.push_back(ce_polarisability(atom.Z, ion ? mol.charge : 0));
  return alpha;
}

double ce_polarisation_energy(const std::vector<double>& alpha, const std::vector<std::array<double, 3>>& field) {
  if (alpha.size() != field.size())
    throw std::invalid_argument("ce_polarisation_energy: one polarisability per field point is needed");
  double e = 0;
  for (std::size_t i = 0; i < alpha.size(); ++i)
    e -= 0.5 * alpha[i] * (field[i][0] * field[i][0] + field[i][1] * field[i][1] + field[i][2] * field[i][2]);
  return e;
}

CEPolarisation ce_polarisation(const Molecule& a, const bite::Basis& basis_a, const Matrix& D_a, const Molecule& b,
                               const bite::Basis& basis_b, const Matrix& D_b, std::vector<double> alpha_a,
                               std::vector<double> alpha_b, int threads) {
  CEPolarisation r;
  r.alpha_a = alpha_a.empty() ? ce_polarisabilities(a) : std::move(alpha_a);
  r.alpha_b = alpha_b.empty() ? ce_polarisabilities(b) : std::move(alpha_b);
  if (r.alpha_a.size() != a.atoms.size() || r.alpha_b.size() != b.atoms.size())
    throw std::invalid_argument("ce_polarisation: one polarisability per atom is needed");
  auto positions = [](const Molecule& m) {
    std::vector<std::array<double, 3>> p;
    p.reserve(m.atoms.size());
    for (const auto& atom : m.atoms) p.push_back(atom.position);
    return p;
  };
  r.field_a = molecular_field(b, basis_b, D_b, positions(a), threads);
  r.field_b = molecular_field(a, basis_a, D_a, positions(b), threads);
  r.energy_a = ce_polarisation_energy(r.alpha_a, r.field_a);
  r.energy_b = ce_polarisation_energy(r.alpha_b, r.field_b);
  r.energy = r.energy_a + r.energy_b;
  return r;
}

}  // namespace dusk
