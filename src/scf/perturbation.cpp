#include <cmath>
#include <span>
#include <stdexcept>

#include <bite/derivatives.hpp>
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

namespace {

// Molecule and basis are those of the SCF that made the term: they live as long as the SCF, which only evaluates its
// perturbations in run() and differentiates them in gradient(). The nuclear terms are taken from the molecule at every
// call, so a later SCF::set_ecp (z_eff) is honoured.
class FieldTerm final : public Perturbation {
 public:
  FieldTerm(const SCF& scf, std::array<double, 3> field, std::array<double, 3> origin)
      : mol_(&scf.molecule()), basis_(&scf.basis()), opt_(&scf.options()), field_(field), origin_(origin) {
    const std::size_t n = basis_->nbf();
    const std::vector<double> r = bite::multipole(*basis_, origin, 1, exec());  // <mu|r-O|nu>: x, y, z
    V_ = Matrix(n, n);
    for (int c = 0; c < 3; ++c)
      for (std::size_t k = 0; k < n * n; ++k) V_.a[k] += field[c] * r[c * n * n + k];  // E_p = -F.mu_nuc + F.Tr(D r)
  }
  double evaluate(const Matrix& D, Matrix& F) override {
    double e0 = 0;
    for (std::size_t i = 0; i < mol_->atoms.size(); ++i)
      for (int c = 0; c < 3; ++c) e0 -= field_[c] * mol_->z_eff(i) * (mol_->atoms[i].position[c] - origin_[c]);
    F = V_;
    return la::dot(D, V_) + e0;
  }
  // dE_p/dR_A = F . sum_mn D_mn d<mu|r-O|nu>/dR_A - Z_A F (the origin is held fixed)
  bool nuclear_gradient(const Matrix& D, Matrix& g) override {
    const bite::Basis& b = *basis_;
    bite::DerivEngine eng(b.angular());
    for (std::size_t i = 0; i < b.nshell(); ++i)
      for (std::size_t j = 0; j <= i; ++j) {
        const bite::ShellView sa = b.shell(i), sb = b.shell(j);
        const std::size_t fa = sa.nfunc, fb = sb.nfunc;
        const std::span<const double> d = eng.multipole(sa, sb, origin_, 1);  // [centre A, B][d/dx..][r_x, r_y, r_z][a][b]
        const double w = i == j ? 1.0 : 2.0;  // D symmetric: both triangles
        const int atom[2] = {sa.atom, sb.atom};
        for (int cen = 0; cen < 2; ++cen)
          for (int x = 0; x < 3; ++x) {
            double s = 0;
            for (int c = 0; c < 3; ++c) {
              const double* dx = d.data() + (std::size_t)((cen * 3 + x) * 3 + c) * fa * fb;
              double sc = 0;
              for (std::size_t p = 0; p < fa; ++p)
                for (std::size_t q = 0; q < fb; ++q) sc += dx[p * fb + q] * D(sa.offset + p, sb.offset + q);
              s += field_[c] * sc;
            }
            g(atom[cen], x) += w * s;
          }
      }
    for (std::size_t a = 0; a < mol_->atoms.size(); ++a)
      for (int c = 0; c < 3; ++c) g(a, c) -= field_[c] * mol_->z_eff(a);
    return true;
  }

 private:
  bite::ExecOptions exec() const {  // Options::threads of the SCF, read at each call
    bite::ExecOptions e;
    e.nthreads = opt_->threads;
    return e;
  }
  const Molecule* mol_;
  const bite::Basis* basis_;
  const Options* opt_;
  std::array<double, 3> field_, origin_;
  Matrix V_;
};

class ChargeTerm final : public Perturbation {
 public:
  ChargeTerm(const SCF& scf, std::vector<bite::PointCharge> charges)
      : mol_(&scf.molecule()), basis_(&scf.basis()), opt_(&scf.options()), q_(std::move(charges)) {
    V_ = Matrix(basis_->nbf(), basis_->nbf());
    V_.a = bite::nuclear(*basis_, q_, exec());  // already carries the minus sign of the electron attraction
  }
  double evaluate(const Matrix& D, Matrix& F) override {
    double e0 = 0;
    for (std::size_t i = 0; i < mol_->atoms.size(); ++i)
      for (const auto& q : q_) {
        const auto& a = mol_->atoms[i];
        double r2 = 0;
        for (int c = 0; c < 3; ++c) r2 += (a.position[c] - q.position[c]) * (a.position[c] - q.position[c]);
        e0 += mol_->z_eff(i) * q.charge / std::sqrt(r2);
      }
    F = V_;
    return la::dot(D, V_) + e0;
  }
  // the electrons (function centres of V; the charge positions go to atom -1, dropped) and the nuclei
  bool nuclear_gradient(const Matrix& D, Matrix& g) override {
    const int nat = (int)mol_->atoms.size();
    const std::vector<int> nowhere(q_.size(), -1);
    std::vector<double> t(3 * (std::size_t)nat);
    bite::nuclear_gradient(*basis_, q_, D.a.data(), nowhere, nat, t.data(), exec());
    for (std::size_t i = 0; i < t.size(); ++i) g.a[i] += t[i];
    nuclear_pairs([&](std::size_t a, std::size_t, int c, double f) { g(a, c) += f; });
    return true;
  }
  Matrix source_gradient(const Matrix& D) override {
    Matrix g(q_.size(), 3);
    bite::nuclear_charge_deriv(*basis_, q_, D.a.data(), g.a.data(), exec());
    nuclear_pairs([&](std::size_t, std::size_t k, int c, double f) { g(k, c) -= f; });
    return g;
  }

 private:
  // f = d/dR_a,c of Z_a q_k / |R_a - C_k| = -Z_a q_k (R_a - C_k)_c / r^3 for every atom a, charge k, component c;
  // the derivative w.r.t. C_k is -f
  template <class Add>
  void nuclear_pairs(Add add) const {
    for (std::size_t a = 0; a < mol_->atoms.size(); ++a)
      for (std::size_t k = 0; k < q_.size(); ++k) {
        const auto &p = mol_->atoms[a].position, &c = q_[k].position;
        const double r = std::hypot(p[0] - c[0], p[1] - c[1], p[2] - c[2]), s = -mol_->z_eff(a) * q_[k].charge / (r * r * r);
        for (int x = 0; x < 3; ++x) add(a, k, x, s * (p[x] - c[x]));
      }
  }
  bite::ExecOptions exec() const {  // Options::threads of the SCF, read at each call
    bite::ExecOptions e;
    e.nthreads = opt_->threads;
    return e;
  }
  const Molecule* mol_;
  const bite::Basis* basis_;
  const Options* opt_;
  std::vector<bite::PointCharge> q_;
  Matrix V_;
};

}  // namespace

std::shared_ptr<Perturbation> electric_field(const SCF& scf, std::array<double, 3> field, std::array<double, 3> origin) {
  return std::make_shared<FieldTerm>(scf, field, origin);
}

std::shared_ptr<Perturbation> point_charges(const SCF& scf, std::vector<bite::PointCharge> charges) {
  return std::make_shared<ChargeTerm>(scf, std::move(charges));
}

}  // namespace dusk
