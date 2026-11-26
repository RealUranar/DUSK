// molscf - automatic auxiliary basis (AutoAux, Stoychev, Auer, Neese, JCTC 2017, 13, 554).
#pragma once

#include <gtoint/basis.hpp>

#include "molscf/scf.hpp"

namespace molscf {

/// Uncontracted spherical auxiliary basis for density fitting, generated per element from the orbital basis.
/// Every auxiliary shell is one primitive (unit coefficient, normalised by gtoint) on the atom that carries it.
///
/// Per element and angular momentum l of the auxiliary set, the exponents form the geometric series
///     a_min(l) * beta(l)^i,  i = 0 .. ceil(ln(a_max(l) / a_min(l)) / ln beta(l)),
/// with
///   a_min(l)  smallest product exponent a_i + a_j of orbital primitives whose angular momenta couple to l,
///   a_max(l)  for l <= 2 l_occ: min(f_l * a_eff(l), largest product exponent), f_l = 20, 7, 4, 4, 3.5, 2.5, 2;
///             for larger l: a_eff(l) (the largest product exponent if a_eff > 1e7),
///   a_eff     effective exponent 2 k^2 / (pi <r>^2) of an orbital shell, <r> its radial expectation value,
///             k = 2^(2l+1) ((l+1)!)^2 / (2l+2)!; the shell sum over couplings uses the largest a_eff per l,
///   beta      1.8 for l <= 2 l_occ, else 2.0, 2.2, 2.2, 2.2, 2.3, 3.0 ... (by l),
///   l_occ     highest occupied angular momentum of the element: 0 (Z <= 2), 1 (<= 18), 2 (<= 54), else 3,
///   l_max     highest l of the auxiliary set: min(max(2 l_occ, l_occ + l_orb + l_inc), 2 l_orb),
///             l_orb = highest l of the orbital basis, l_inc = 1 (Z <= 18) else 2.
/// The orbital shells of an atom are those centred on it. Throws std::invalid_argument if an atom has none.
gtoint::Basis auto_aux(const Molecule& mol, const gtoint::Basis& orbital);

}  // namespace molscf
