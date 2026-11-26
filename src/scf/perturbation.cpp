#include <stdexcept>

#include "core/linalg.hpp"
#include "molscf/scf.hpp"

namespace molscf {
namespace {

class CallbackPerturbation final : public Perturbation {
 public:
  explicit CallbackPerturbation(std::function<double(const Matrix&, Matrix&)> f) : f_(std::move(f)) {}
  double evaluate(const Matrix& D, Matrix& F) override { return f_(D, F); }

 private:
  std::function<double(const Matrix&, Matrix&)> f_;
};

}  // namespace

std::shared_ptr<Perturbation> callback_perturbation(std::function<double(const Matrix&, Matrix&)> f) {
  return std::make_shared<CallbackPerturbation>(std::move(f));
}

std::shared_ptr<Perturbation> one_electron_perturbation(Matrix V) {
  return callback_perturbation([V = std::move(V)](const Matrix& D, Matrix& F) {
    F = V;
    return la::dot(D, V);
  });
}

std::shared_ptr<Perturbation> electric_field(const SCF&, std::array<double, 3>, std::array<double, 3>) {
  throw std::invalid_argument("not implemented yet");
}
std::shared_ptr<Perturbation> point_charges(const SCF&, std::vector<gtoint::PointCharge>) {
  throw std::invalid_argument("not implemented yet");
}

std::vector<ScanPoint> scan(SCF&, std::size_t, double, double, const std::function<bool(const ScanPoint&)>&, int) {
  throw std::invalid_argument("not implemented yet");
}

}  // namespace molscf
