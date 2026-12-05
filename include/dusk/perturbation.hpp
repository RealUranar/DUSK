// dusk - external terms added to the SCF energy: E_total = E_scf[D] + sum_p strength_p * E_p[D].
//
// A perturbation only sees the TOTAL AO density matrix D (alpha + beta, nbf x nbf, symmetric, bite
// function order) and returns its energy and dE_p/dD. The SCF adds strength * dE_p/dD to the Fock matrix of
// both spins. An X-ray constrained wavefunction fit is one such object (E_p = chi^2, strength = lambda).
// shortcut: spin-dependent perturbations are not expressible, add a per-spin overload when one is needed.
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"

namespace dusk {

class Perturbation {
 public:
  virtual ~Perturbation() = default;

  /// Returns E_p[D] and writes F = dE_p/dD (symmetric, nbf x nbf; F arrives sized and zeroed).
  /// Called once per SCF iteration, from one thread.
  virtual double evaluate(const Matrix& D, Matrix& F) = 0;

  /// Second-order solvers: write F1 = sum_kl d2E_p/dD_ij dD_kl * dD_kl for a trial density change dD and
  /// return true. The default (false) means "no response available": the term is then treated as linear in
  /// D inside the Hessian, which only slows second-order convergence, it does not change the solution.
  /// D is always the density of the most recent evaluate(): state cached there may be used.
  virtual bool response(const Matrix& D, const Matrix& dD, Matrix& F1) {
    (void)D, (void)dD, (void)F1;
    return false;
  }

  /// The strength the SCF holds this term at: called from SCF::add_perturbation, SCF::set_strength and for every
  /// term at the start of each SCF::run(). evaluate() and response() return the unscaled E_p and its derivatives.
  virtual void strength_changed(double strength) { (void)strength; }

  /// Called before every evaluate(). false: an iteration of DIIS or SOSCF, where a term may update E_p and F from its
  /// last evaluation (NoSpherA2's incremental structure factors); true: the SCF needs E_p exactly at D (second-order
  /// steps, rebuilds at trial orbitals, the confirmation iteration, the stability analysis, guesses).
  virtual void exact_evaluation(bool exact) { (void)exact; }

  /// Internal state that depends on the density history (scale factors, ...) is saved before a trial step
  /// and restored if the step is rejected.
  virtual void save() {}
  virtual void restore() {}

  /// Nuclear gradient (SCF::gradient): add dE_p/dR at fixed D (natom x 3, hartree/bohr, unscaled; D the total density of
  /// the converged run) to g and return true. The orbital response needs nothing more: the overlap (Pulay) term of the SCF
  /// gradient takes the Fock matrix, which carries strength * dE_p/dD. The default (false) means "no gradient": SCF::gradient
  /// then refuses a run in which the term has a non-zero strength.
  virtual bool nuclear_gradient(const Matrix& D, Matrix& g) {
    (void)D, (void)g;
    return false;
  }

  /// dE_p/dC at fixed D with respect to the term's own source coordinates (point_charges: ncharge x 3, the force on charge
  /// k is minus row k; unscaled); an empty Matrix (the default) for a term without sources.
  virtual Matrix source_gradient(const Matrix& D) {
    (void)D;
    return {};
  }
};

class SCF;

/// E_p = Tr(D V) with a fixed symmetric matrix V (nbf x nbf).
std::shared_ptr<Perturbation> one_electron_perturbation(Matrix V);
/// Homogeneous electric field F (atomic units): E_p = -F . mu, mu = nuclear + electronic dipole about `origin`
/// (bohr). Molecule and basis are taken from `scf` when the object is made. Has a nuclear gradient.
std::shared_ptr<Perturbation> electric_field(const SCF& scf, std::array<double, 3> field,
                                             std::array<double, 3> origin = {});
/// Electrostatic embedding in point charges: their interaction with the electrons and with the nuclei of `scf`.
/// Has a nuclear gradient and a source gradient (SCF::source_gradient: dE/dC of the charge positions, for QM/MM).
std::shared_ptr<Perturbation> point_charges(const SCF& scf, std::vector<bite::PointCharge> charges);
/// Any callable with the signature of Perturbation::evaluate.
std::shared_ptr<Perturbation> callback_perturbation(std::function<double(const Matrix& D, Matrix& F)> f);

}  // namespace dusk
