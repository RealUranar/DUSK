// dusk - DFT-D3 dispersion energy and nuclear gradient (zero damping and Becke-Johnson damping, optional ATM term).
//
//   dusk::Molecule mol = dusk::read_xyz("water.xyz");
//   dusk::D3Parameters p = dusk::d3_parameters("pbe0", dusk::D3Damping::bj);  // D3(BJ), two-body (s9 = 0)
//   dusk::D3Result r = dusk::d3_dispersion(mol, p, true);                     // r.energy (Eh), r.gradient (natom x 3)
//
// Model: Grimme, Antony, Ehrlich, Krieg, J. Chem. Phys. 132, 154104 (2010) (zero damping) and Grimme, Ehrlich, Goerigk,
// J. Comput. Chem. 32, 1456 (2011) (BJ damping). Coordination numbers CN_i = sum_j 1/(1 + exp(-16 (Rcov_ij/r_ij - 1))),
// Gaussian-weighted reference C6 (weight exp(-4 (CN - CN_ref)^2), normalised), C8 = 3 C6 r4r2_i r4r2_j and
//   BJ:    E2 = -sum_{i<j} [ s6 C6/(r^6 + R0^6) + s8 C8/(r^8 + R0^8) ],  R0 = a1 sqrt(3 r4r2_i r4r2_j) + a2
//   zero:  E2 = -sum_{i<j} [ s6 C6 f6/r^6 + s8 C8 f8/r^8 ],  fn = 1/(1 + 6 (r/(rsn R0AB))^-alpha_n), alpha_6 = alp = 14,
//          alpha_8 = alp + 2, R0AB the pairwise cut-off radii
// plus the Axilrod-Teller-Muto term E3 = s9 sum_{i<j<k} sqrt(C6ij C6ik C6jk) (3 cos cos cos + 1)/(rij rik rjk)^3 with
// zero damping (4/3 R0AB, exponent (alp + 2)/3) when s9 != 0 (off by default, as in most programs). Cut-offs as in
// simple-dftd3: CN 40 bohr, two-body 60 bohr, three-body 40 bohr (all three distances). Reference data (embedded,
// src/d3/d3_params.cpp): data/d3/README.md. Non-periodic, Z = 1..103, independent of charge and spin.
// Units: positions in bohr, energies in Eh, gradient in Eh/bohr, C6 in Eh bohr^6.
#pragma once

#include <string>
#include <vector>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

enum class D3Damping { bj, zero };

/// Damping and scaling parameters of D3. BJ uses s6, s8, a1, a2; zero damping uses s6, s8, rs6, rs8, alp.
struct D3Parameters {
  D3Damping damping = D3Damping::bj;
  double s6 = 1.0;    ///< scaling of the C6 term
  double s8 = 1.0;    ///< scaling of the C8 term
  double a1 = 0.4;    ///< BJ: critical radius a1 sqrt(C8/C6) + a2
  double a2 = 5.0;    ///< BJ: bohr
  double rs6 = 1.0;   ///< zero damping: scaling of R0AB in f6
  double rs8 = 1.0;   ///< zero damping: scaling of R0AB in f8
  double alp = 14.0;  ///< zero-damping exponent (f8 and ATM use alp + 2)
  double s9 = 0.0;    ///< scaling of the three-body (ATM) term; 0 = off (default), 1 = the usual "-atm" choice
};

struct D3Result {
  double energy = 0;            ///< e2 + e3 (Eh)
  double e2 = 0;                ///< two-body energy (Eh)
  double e3 = 0;                ///< ATM three-body energy (Eh)
  Matrix gradient;              ///< dE/dR, natom x 3 (Eh/bohr); empty unless requested
  std::vector<double> c6;       ///< natom x natom (row-major) C6 (diagonal included)
  std::vector<double> cn;       ///< D3 coordination numbers
};

/// Published D3 parameters of a functional for `damping` (s9 = 0, i.e. two-body; set s9 = 1 for D3+ATM), case
/// insensitive, with the aliases of simple-dftd3 ("pbe", "pbe0", "b3lyp", "bp86", "tpss", "b2plyp", ...; the list is in
/// src/d3/d3_params.cpp). Throws std::invalid_argument if the functional is unknown or has no parameters for `damping`.
D3Parameters d3_parameters(const std::string& functional, D3Damping damping);

/// Names of all functionals that have D3(BJ) or D3(0) parameters (lower case, aliases not included).
std::vector<std::string> d3_functionals();

/// D3 dispersion energy, and with `gradient` its nuclear gradient. Throws std::invalid_argument for an atom with Z
/// outside 1..103 or two coinciding atoms.
D3Result d3_dispersion(const Molecule& mol, const D3Parameters& params, bool gradient = false);

/// D3 coordination numbers (exponential counting, k1 = 16, 4/3-scaled Pyykko-Atsumi radii, cut-off 40 bohr).
std::vector<double> d3_coordination_numbers(const Molecule& mol);

}  // namespace dusk
