// dusk - an SCF job described in plain data, for host programs that keep their own input files, basis libraries and
// geometry formats. The host parses whatever it reads, fills Input, and make_scf builds the SCF; nothing here knows about
// a particular host. Every setting is a field of dusk::Options; docs/conventions.md ("Input from a host program") shows
// a worked mapping of one host's settings file onto them.
//
//   dusk::Input in;
//   in.atomic_numbers = {8, 1, 1};
//   in.positions = {{0, 0, 0.2226}, {0, 1.4276, -0.8904}, {0, -1.4276, -0.8904}};   // bohr
//   in.basis.elements[8] = {{0, {5484.67, 825.23, ...}, {0.00183, 0.01395, ...}}, ...};  // the host's basis library
//   in.basis.elements[1] = {...};
//   in.options.reference = dusk::Reference::Restricted;
//   dusk::SCF scf = dusk::make_scf(in);
//   scf.add_perturbation(term, strength);                   // the host's model term, if any (dusk/perturbation.hpp)
//   dusk::Result r = scf.run();
//
// Results come back as dusk::Result / dusk::Wavefunction: row-major matrices in the basis-function order of the input
// (atom by atom, shells in the order given, m = -l..l of the real solid harmonics, p as y z x; docs/conventions.md).
//
// Model terms (Input::perturbations, an X-ray constrained wavefunction criterion for instance) cost per SCF iteration
// exactly what the host's term costs: one evaluate() per Fock build, told by exact_evaluation(false) when it may update
// from its last evaluation (DIIS and SOSCF iterations), response() only for terms of nonzero strength and only from
// second-order steps, the stability analysis and the line search of a DIIS step without history (the first iteration
// of a cold start; every iteration with diis_size = 1), save()/restore() around trial steps. D, F, dD and F1 are symmetric, so a column-major host maps
// their buffers (Matrix::data()) without a transpose or a copy.
#pragma once

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <vector>

#include "dusk/options.hpp"
#include "dusk/scf.hpp"

namespace dusk {

/// One contracted shell (spherical functions only).
struct BasisShell {
  int l = 0;                         ///< angular momentum, 0 .. 10
  std::vector<double> exponents;     ///< nprim, bohr^-2, > 0
  std::vector<double> coefficients;  ///< ncontr * nprim: coefficients[k * nprim + p] of contracted function k
  int ncontr = 1;                    ///< contracted functions sharing the primitives (general contraction)
};

/// How the contraction coefficients are read.
enum class BasisNormalization {
  /// They refer to normalised primitives and every contracted function is scaled to unit norm: the convention of
  /// Gaussian94 files, the Basis Set Exchange and most libraries. DUSK's own convention (Molden output needs it).
  Unit,
  /// They refer to normalised primitives, the contracted functions are not rescaled.
  Primitive,
  /// They multiply the bare r^l Y_lm exp(-a r^2) as given.
  Raw
};

/// A basis on the atoms of an Input: per element, or per atom where atoms of one element need different shells.
struct BasisInput {
  std::map<int, std::vector<BasisShell>> elements;  ///< atomic number -> shells
  /// Empty, or one entry per atom: a non-empty entry replaces the element's shells on that atom
  std::vector<std::vector<BasisShell>> atoms;
  BasisNormalization normalization = BasisNormalization::Unit;

  bool empty() const { return elements.empty() && atoms.empty(); }
};

/// One term c r^(n-2) exp(-a r^2) of an effective core potential.
struct EcpTerm {
  int power = 2;  ///< n: 0, 1 or 2
  double exponent = 1.0;
  double coefficient = 0.0;
};

/// The effective core potential of an element: the local part U_L and the semi-local channels U_l - U_L.
struct ElementEcp {
  int ncore = 0;                             ///< core electrons it replaces
  std::vector<EcpTerm> local;                ///< U_L, L = semilocal.size()
  std::vector<std::vector<EcpTerm>> semilocal;  ///< [l], l = 0 .. L - 1
};

/// A model term of the energy (dusk/perturbation.hpp) and the strength it starts at: E = E_scf + sum strength * E_p.
/// The X-ray constrained wavefunction fit is one: E_p = the fit criterion, strength = lambda.
struct InputTerm {
  std::shared_ptr<Perturbation> term;
  double strength = 1.0;
};

/// Everything an SCF needs, as plain data.
struct Input {
  std::vector<int> atomic_numbers;                ///< true atomic numbers (also for atoms with an ECP)
  std::vector<std::array<double, 3>> positions;   ///< bohr, one per atom
  int charge = 0;
  int multiplicity = 1;                           ///< 2S + 1
  BasisInput basis;                               ///< the orbital basis
  /// Density fitting of J and K (JKMethod::RI; JKMethod::Auto picks it when given); empty: none
  BasisInput aux_basis;
  /// NoSpherA2's hessian_df_basis: set_hessian_aux_basis, and Options::hessian_df on; empty: not set
  BasisInput hessian_aux_basis;
  /// The basis of Guess::SmallBasis; empty: Options::guess_basis is loaded by name when that guess is chosen
  BasisInput guess_basis;
  std::map<int, ElementEcp> ecp;                  ///< atomic number -> ECP; atoms of other elements are all-electron
  Options options;                                ///< every setting of the SCF
  std::optional<Wavefunction> start;              ///< orbitals the first run starts from (this basis), as SCF::set_guess
  /// Model terms, added in this order: term i has perturbation index i for SCF::set_strength (a scan sets lambda there)
  std::vector<InputTerm> perturbations;
};

/// The molecule of `in` (atoms, charge, multiplicity). Throws std::invalid_argument for mismatched array lengths, an
/// atomic number outside 1..118 or a non-finite position.
Molecule molecule(const Input& in);
/// The basis of `b` on the atoms of `in`: atom by atom, shells in the order given. Throws std::invalid_argument for an
/// element without shells, a per-atom list of the wrong length or an invalid shell (the message names it).
bite::Basis basis(const Input& in, const BasisInput& b);
/// The SCF of `in`, ready for perturbations and run(). Throws std::invalid_argument for invalid input (above) and
/// whatever the SCF constructor, set_ecp and set_guess throw for it.
SCF make_scf(const Input& in);

}  // namespace dusk
