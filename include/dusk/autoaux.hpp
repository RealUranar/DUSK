// dusk - automatic auxiliary basis (AutoAux, Stoychev, Auer, Neese, JCTC 2017, 13, 554).
#pragma once

#include <bite/basis.hpp>

#include "dusk/scf.hpp"

namespace dusk {

/// Uncontracted spherical auxiliary basis for density fitting, generated per element from the orbital basis.
/// Every auxiliary shell is one primitive (unit coefficient, normalised by bite) on the atom that carries it.
///
/// Per element and angular momentum l of the auxiliary set, the exponents form the geometric series
///     a_min(l) * beta(l)^i,  i = 0 .. ceil(ln(a_max(l) / a_min(l)) / ln beta(l)),
/// with
///   a_min(l)  smallest product exponent a_i + a_j of orbital primitives whose angular momenta couple to l,
///   a_max(l)  for l <= 2 l_val: min(f_l * a_eff(l), largest product exponent), f_l = 20, 7, 4, 4, 3.5, 2.5, 2
///             (pyscf's and ORCA's values; the paper's Table 1 prints 20, 4, 4, 3.5, 2.5, 2, 2);
///             for larger l: a_eff(l),
///   a_eff     effective exponent 2 k^2 / (pi <r>^2) of an orbital shell, <r> its radial expectation value,
///             k = 2^(2l+1) ((l+1)!)^2 / (2l+2)! (the paper's eq 9 lacks the square); the sum over the couplings
///             uses the largest a_eff per l,
///   beta      1.8 for l <= 2 l_val, else 2.0, 2.2, 2.2, 2.2, 2.3, 3.0 ... (by l),
///   l_val     highest l of the occupied subshells of the element (Madelung order) outside the ECP core, with
///             Molecule::ncore[atom] core electrons: 0 for H, He, at least 1 from Li on; all-electron that is 1 up to
///             Ca, 2 up to Ba, else 3; with the def2 ECPs 1 for Rb, Sr, Cs, Ba and 2 for Ag, I, Au,
///   l_max     highest l of the auxiliary set: min(max(2 l_val, l_orb + l_inc), 2 l_orb),
///             l_orb = highest l of the orbital basis, l_inc = 1 (Z <= 18) else 2.
/// The orbital shells of an atom are those centred on it. Throws std::invalid_argument if an atom has none.
/// With ECPs pass a molecule that carries ncore, e.g. scf.molecule() after SCF::set_ecp.
bite::Basis auto_aux(const Molecule& mol, const bite::Basis& orbital);

}  // namespace dusk
