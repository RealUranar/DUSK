// molscf - molecular Hartree-Fock / Kohn-Sham SCF on gtoint integrals.
//
//   molscf::Molecule mol = molscf::read_xyz("water.xyz");
//   auto basis = molscf::load_basis(mol, "def2-svp");
//   molscf::SCF scf(mol, basis);                 // RHF by default; Options{.method = "r2scan"} for DFT
//   molscf::Result r = scf.run();
//
// Conventions: atomic units; basis functions in gtoint order (spherical, m = -l..l, Unit normalisation);
// matrices row-major. Spin: index 0 = alpha, 1 = beta; a restricted wavefunction stores index 0 only and
// D[0] is the ALPHA density (half the total). Use Wavefunction::total_density().
#pragma once

#include <array>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <gtoint/basis.hpp>
#include <gtoint/basis_io.hpp>

#include "molscf/matrix.hpp"
#include "molscf/options.hpp"
#include "molscf/perturbation.hpp"

namespace molscf {

struct Molecule {
  std::vector<gtoint::Atom> atoms;  ///< positions in bohr
  int charge = 0;
  int multiplicity = 1;             ///< 2S+1
  /// Core electrons replaced by an ECP, per atom (empty = none; set by SCF::set_ecp). Atom::Z stays the true
  /// atomic number; nelectrons(), nuclear_repulsion() and the nuclear attraction use z_eff().
  std::vector<int> ncore;

  double z_eff(std::size_t i) const { return atoms[i].Z - (i < ncore.size() ? ncore[i] : 0); }
  int nelectrons() const;           ///< sum of z_eff - charge
  double nuclear_repulsion() const; ///< between the z_eff point charges
};

/// XYZ file (angstrom). Throws std::runtime_error with the line number on malformed input.
Molecule read_xyz(const std::filesystem::path& file, int charge = 0, int multiplicity = 1);

/// Directory searched by load_basis for "<name>.gbs" (case-insensitive name). Default: the MOLSCF_BASIS_DIR
/// environment variable, else the data/basis directory the library was built from.
void set_basis_directory(std::filesystem::path dir);
/// Spherical basis from a bundled or user Gaussian94 file. `name_or_file` is a basis name or a path.
gtoint::Basis load_basis(const Molecule& mol, const std::string& name_or_file);

struct Wavefunction {
  std::size_t nbf = 0, nmo = 0;  ///< nmo < nbf if linear dependencies were projected out
  int nalpha = 0, nbeta = 0;
  bool unrestricted = false;
  std::array<Matrix, 2> C;                  ///< nbf x nmo, MOs in columns
  std::array<std::vector<double>, 2> eps;   ///< orbital energies, ascending
  std::array<Matrix, 2> D;                  ///< nbf x nbf spin densities
  std::array<Matrix, 2> F;                  ///< converged Fock matrices (AO basis)

  Matrix total_density() const;
};

struct Result {
  bool converged = false;
  int iterations = 0;
  double energy = 0.0;  ///< total energy including nuclear repulsion and all perturbation terms
  /// "nuclear", "one_electron", "coulomb", "exchange", "xc", "perturbation" (sum over strength * E_p): they add up to `energy`
  std::map<std::string, double> components;
  /// Lowest eigenvalue of the orbital Hessian at the solution (negative: a saddle point). NaN unless the run converged
  /// and the second-order solver was used (SecondOrder::On, or Auto after it took over).
  double lowest_hessian_eigenvalue = std::numeric_limits<double>::quiet_NaN();
  Wavefunction wfn;
};

class SCF {
 public:
  SCF(Molecule mol, gtoint::Basis basis, Options options = {});
  ~SCF();
  SCF(SCF&&) noexcept;
  SCF& operator=(SCF&&) noexcept;

  Options& options();
  /// Auxiliary basis for density fitting (JKMethod::RI or Auto).
  void set_aux_basis(gtoint::Basis aux);
  /// Effective core potentials (see molscf/ecp.hpp, load_ecp): adds the ECP matrix to the core Hamiltonian and reduces
  /// charges and electron count by the cores (Molecule::ncore). Call before run() and before creating perturbations that use the nuclear charges
  /// (electric_field, point_charges); an empty list changes nothing.
  void set_ecp(std::vector<gtoint::EcpCenter> centers);
  const std::vector<gtoint::EcpCenter>& ecp() const;
  /// Start the next run() from these orbitals (same basis) instead of Options::guess.
  void set_guess(const Wavefunction& wfn);

  /// Returns the index of the perturbation. May be called between runs.
  std::size_t add_perturbation(std::shared_ptr<Perturbation> p, double strength = 1.0);
  void set_strength(std::size_t index, double strength);
  double strength(std::size_t index) const;

  /// Runs to convergence or Options::max_iterations. A later run() restarts from the previous orbitals.
  Result run();

  const Molecule& molecule() const;
  const gtoint::Basis& basis() const;
  const Matrix& overlap() const;            ///< S
  const Matrix& core_hamiltonian() const;   ///< T + V_nuc (without perturbations)

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

struct ScanPoint {
  double strength;
  Result result;
};
/// Continuation in the strength of one perturbation: runs at start, start+step, ... while keep_going(point)
/// returns true. Each point starts from the previous orbitals (linearly extrapolated in the strength once two
/// points exist). If a point does not converge, the step is halved (at most max_halvings times) and retried
/// from the last converged point; the scan stops if that fails too. Only converged points are returned.
std::vector<ScanPoint> scan(SCF& scf, std::size_t perturbation, double start, double step,
                            const std::function<bool(const ScanPoint&)>& keep_going, int max_halvings = 4);

}  // namespace molscf
