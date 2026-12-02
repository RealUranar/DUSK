#include <cmath>
#include <stdexcept>

#include <bite/drivers.hpp>

#include "core/linalg.hpp"
#include "dusk/scf.hpp"

namespace dusk {
namespace {

class CallbackPerturbation final : public Perturbation {
 public:
  explicit CallbackPerturbation(std::function<double(const Matrix&, Matrix&)> f) : f_(std::move(f)) {}
  double evaluate(const Matrix& D, Matrix& F) override { return f_(D, F); }

 private:
  std::function<double(const Matrix&, Matrix&)> f_;
};

// E_p = Tr(D V) + e0; linear in D, so the default (zero) response is exact
std::shared_ptr<Perturbation> linear(Matrix V, double e0) {
  return std::make_shared<CallbackPerturbation>([V = std::move(V), e0](const Matrix& D, Matrix& F) {
    F = V;
    return la::dot(D, V) + e0;
  });
}

}  // namespace

std::shared_ptr<Perturbation> callback_perturbation(std::function<double(const Matrix&, Matrix&)> f) {
  return std::make_shared<CallbackPerturbation>(std::move(f));
}

std::shared_ptr<Perturbation> one_electron_perturbation(Matrix V) { return linear(std::move(V), 0.0); }

std::shared_ptr<Perturbation> electric_field(const SCF& scf, std::array<double, 3> field, std::array<double, 3> origin) {
  const std::size_t n = scf.basis().nbf();
  const std::vector<double> r = bite::multipole(scf.basis(), origin, 1);  // <mu|r-O|nu>: x, y, z
  Matrix V(n, n);
  for (int c = 0; c < 3; ++c)
    for (std::size_t k = 0; k < n * n; ++k) V.a[k] += field[c] * r[c * n * n + k];  // E_p = -F.mu_nuc + F.Tr(D r)
  // the nuclear term is taken from the molecule at every evaluation, so a later SCF::set_ecp (z_eff) is honoured
  const Molecule* mol = &scf.molecule();  // lives as long as the SCF, which only evaluates its perturbations in run()
  return std::make_shared<CallbackPerturbation>([V = std::move(V), mol, field, origin](const Matrix& D, Matrix& F) {
    double e0 = 0;
    for (std::size_t i = 0; i < mol->atoms.size(); ++i)
      for (int c = 0; c < 3; ++c) e0 -= field[c] * mol->z_eff(i) * (mol->atoms[i].position[c] - origin[c]);
    F = V;
    return la::dot(D, V) + e0;
  });
}

std::shared_ptr<Perturbation> point_charges(const SCF& scf, std::vector<bite::PointCharge> charges) {
  Matrix V(scf.basis().nbf(), scf.basis().nbf());
  V.a = bite::nuclear(scf.basis(), charges);  // already carries the minus sign of the electron attraction
  // the nuclear term is taken from the molecule at every evaluation, so a later SCF::set_ecp (z_eff) is honoured
  const Molecule* mol = &scf.molecule();  // lives as long as the SCF, which only evaluates its perturbations in run()
  return std::make_shared<CallbackPerturbation>([V = std::move(V), mol, charges = std::move(charges)](const Matrix& D, Matrix& F) {
    double e0 = 0;
    for (std::size_t i = 0; i < mol->atoms.size(); ++i)
      for (const auto& q : charges) {
        const auto& a = mol->atoms[i];
        double r2 = 0;
        for (int c = 0; c < 3; ++c) r2 += (a.position[c] - q.position[c]) * (a.position[c] - q.position[c]);
        e0 += mol->z_eff(i) * q.charge / std::sqrt(r2);
      }
    F = V;
    return la::dot(D, V) + e0;
  });
}

}  // namespace dusk
