// Internal: redundant internal coordinates of the geometry optimiser (dusk/opt.hpp, docs/geomopt.md).
#pragma once

#include <vector>

#include "dusk/matrix.hpp"

namespace dusk::opt {

enum class IcType { Bond, Angle, Dihedral, OutOfPlane };

/// One internal coordinate on atoms a, b (, c, d). Angle a-b-c: b is the vertex. Dihedral a-b-c-d: about the bond b-c.
/// OutOfPlane: the dihedral a-b-c-d of three neighbours a, b, c and their centre d (0 for a planar centre).
struct Ic {
  IcType type;
  int a = 0, b = 0, c = 0, d = 0;
};

/// Value of `ic` at the Cartesian coordinates x (3N, bohr): bohr or radian; dihedrals in (-pi, pi].
double ic_value(const Ic& ic, const std::vector<double>& x);
/// d value / d x, added into row (3N).
void ic_derivative(const Ic& ic, const std::vector<double>& x, double* row);
/// Difference of two values of `ic`: dihedrals wrapped into (-pi, pi].
double ic_difference(const Ic& ic, double q1, double q0);

/// Whether two atoms are bonded: closer than 1.3 x the sum of their covalent radii
bool bonded(const std::vector<int>& Z, const std::vector<double>& x, int i, int j);
/// The molecule of every atom: the same number for atoms that bonds connect
std::vector<int> molecules(const std::vector<int>& Z, const std::vector<double>& x);
/// Bonds (`bonded`; fragments joined by their shortest distance), angles below 175 degrees,
/// dihedrals about every bond (outer angles below 175 degrees), out-of-plane at every atom with three neighbours.
std::vector<Ic> build_internals(const std::vector<int>& Z, const std::vector<double>& x);
/// All values.
std::vector<double> values(const std::vector<Ic>& ics, const std::vector<double>& x);
/// Wilson B matrix, nq x 3N.
Matrix wilson_b(const std::vector<Ic>& ics, const std::vector<double>& x);
/// Lindh model force constants (diagonal of the model Hessian), one per coordinate.
std::vector<double> lindh_constants(const std::vector<Ic>& ics, const std::vector<int>& Z, const std::vector<double>& x);
/// Degrees of freedom of the molecule: 3N-6, 3N-5 if linear, 0 for one atom.
int internal_dof(const std::vector<double>& x);
/// Largest angle (radian) of the angles in `ics` and of the outer angles of its dihedrals; 0 if none.
double largest_angle(const std::vector<Ic>& ics, const std::vector<double>& x);


/// The coordinate of 2 (bond), 3 (angle) or 4 (dihedral) atoms. Throws std::invalid_argument for another number of atoms, an
/// atom that is not in the molecule or appears twice, and an angle, also one inside a dihedral, above 175 degrees at x.
Ic coordinate(const std::vector<int>& atoms, const std::vector<double>& x);
/// x with ic at `value`: the part of the molecule on the far side of its last bond moves as a whole; in a ring, where there is
/// no such part, all atoms of the coordinate move a little. `moves`: the atoms to move instead, 1 for every one.
std::vector<double> with_value(const Ic& ic, double value, const std::vector<int>& Z, std::vector<double> x, std::vector<char> moves = {});
/// Covalent radius in bohr that the bonds are made of
double covalent_radius(int Z);
/// Orthonormal overall translations and rotations of x (3N)
std::vector<std::vector<double>> rigid_motions(const std::vector<double>& x);
/// b moved and turned onto a (3N each) so that the RMS deviation is least
std::vector<double> superimpose(const std::vector<double>& a, const std::vector<double>& b);

}  // namespace dusk::opt
