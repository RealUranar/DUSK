#include "dft/grid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>

#include <omp.h>

#include "core/omp_exceptions.hpp"

namespace dusk::dft {
namespace {

// Lebedev-Laikov rules, generator table (orbit code, a, b, weight), taken from the C port in NoSpherA2
// (Src/core/base/sphere_lebedev_rule.cpp; that file carries no licence header of its own, the repository is
// BSD-2-Clause). Original attribution kept:
//   Author: Dmitri Laikov.
//   Reference: Vyacheslav Lebedev, Dmitri Laikov, A quadrature formula for the sphere of the 131st
//   algebraic order of accuracy, Russian Academy of Sciences Doklady Mathematics, Volume 59, Number 3,
//   1999, pages 477-481.
// Orbit codes: 1 (0,0,1) 6 pts; 2 (0,A,A) A=1/sqrt2 12; 3 (A,A,A) A=1/sqrt3 8; 4 (A,A,B) 24; 5 (A,B,0) 24;
// 6 (A,B,C) 48.
constexpr double L0014[][4] = {
    {1, 1.0, 0.0, 0.6666666666666667e-1},
    {3, 1.0, 0.0, 0.7500000000000000e-1}};
constexpr double L0026[][4] = {
    {1, 1.0, 0.0, 0.4761904761904762e-1},
    {2, 1.0, 0.0, 0.3809523809523810e-1},
    {3, 1.0, 0.0, 0.3214285714285714e-1}};
constexpr double L0050[][4] = {
    {1, 1.0, 0.0, 0.1269841269841270e-1},
    {2, 1.0, 0.0, 0.2257495590828924e-1},
    {3, 1.0, 0.0, 0.2109375000000000e-1},
    {4, 0.3015113445777636, 0.0, 0.2017333553791887e-1}};
constexpr double L0086[][4] = {
    {1, 1.0, 0.0, 0.1154401154401154e-1},
    {3, 1.0, 0.0, 0.1194390908585628e-1},
    {4, 0.3696028464541502, 0.0, 0.1111055571060340e-1},
    {4, 0.6943540066026664, 0.0, 0.1187650129453714e-1},
    {5, 0.3742430390903412, 0.0, 0.1181230374690448e-1}};
constexpr double L0110[][4] = {
    {1, 1.0, 0.0, 0.3828270494937162e-2},
    {3, 1.0, 0.0, 0.9793737512487512e-2},
    {4, 0.1851156353447362, 0.0, 0.8211737283191111e-2},
    {4, 0.6904210483822922, 0.0, 0.9942814891178103e-2},
    {4, 0.3956894730559419, 0.0, 0.9595471336070963e-2},
    {5, 0.4783690288121502, 0.0, 0.9694996361663028e-2}};
constexpr double L0146[][4] = {
    {1, 1.0, 0.0, 0.5996313688621381e-3},
    {2, 1.0, 0.0, 0.7372999718620756e-2},
    {3, 1.0, 0.0, 0.7210515360144488e-2},
    {4, 0.1574676672039082, 0.0, 0.7574394159054034e-2},
    {4, 0.4174961227965453, 0.0, 0.6753829486314477e-2},
    {4, 0.6764410400114264, 0.0, 0.7116355493117555e-2},
    {6, 0.1403553811713183, 0.4493328323269557, 0.6991087353303262e-2}};
constexpr double L0194[][4] = {
    {1, 1.0, 0.0, 0.1782340447244611e-2},
    {2, 1.0, 0.0, 0.5716905949977102e-2},
    {3, 1.0, 0.0, 0.5573383178848738e-2},
    {4, 0.6712973442695226, 0.0, 0.5608704082587997e-2},
    {4, 0.2892465627575439, 0.0, 0.5158237711805383e-2},
    {4, 0.4446933178717437, 0.0, 0.5518771467273614e-2},
    {4, 0.1299335447650067, 0.0, 0.4106777028169394e-2},
    {5, 0.3457702197611283, 0.0, 0.5051846064614808e-2},
    {6, 0.1590417105383530, 0.8360360154824589, 0.5530248916233094e-2}};
constexpr double L0302[][4] = {
    {1, 1.0, 0.0, 0.8545911725128148e-3},
    {3, 1.0, 0.0, 0.3599119285025571e-2},
    {4, 0.3515640345570105, 0.0, 0.3449788424305883e-2},
    {4, 0.6566329410219612, 0.0, 0.3604822601419882e-2},
    {4, 0.4729054132581005, 0.0, 0.3576729661743367e-2},
    {4, 0.9618308522614784e-1, 0.0, 0.2352101413689164e-2},
    {4, 0.2219645236294178, 0.0, 0.3108953122413675e-2},
    {4, 0.7011766416089545, 0.0, 0.3650045807677255e-2},
    {5, 0.2644152887060663, 0.0, 0.2982344963171804e-2},
    {5, 0.5718955891878961, 0.0, 0.3600820932216460e-2},
    {6, 0.2510034751770465, 0.8000727494073952, 0.3571540554273387e-2},
    {6, 0.1233548532583327, 0.4127724083168531, 0.3392312205006170e-2}};
constexpr double L0434[][4] = {
    {1, 1.0, 0.0, 0.5265897968224436e-3},
    {2, 1.0, 0.0, 0.2548219972002607e-2},
    {3, 1.0, 0.0, 0.2512317418927307e-2},
    {4, 0.6909346307509111, 0.0, 0.2530403801186355e-2},
    {4, 0.1774836054609158, 0.0, 0.2014279020918528e-2},
    {4, 0.4914342637784746, 0.0, 0.2501725168402936e-2},
    {4, 0.6456664707424256, 0.0, 0.2513267174597564e-2},
    {4, 0.2861289010307638, 0.0, 0.2302694782227416e-2},
    {4, 0.7568084367178018e-1, 0.0, 0.1462495621594614e-2},
    {4, 0.3927259763368002, 0.0, 0.2445373437312980e-2},
    {5, 0.8818132877794288, 0.0, 0.2417442375638981e-2},
    {5, 0.9776428111182649, 0.0, 0.1910951282179532e-2},
    {6, 0.2054823696403044, 0.8689460322872412, 0.2416930044324775e-2},
    {6, 0.5905157048925271, 0.7999278543857286, 0.2512236854563495e-2},
    {6, 0.5550152361076807, 0.7717462626915901, 0.2496644054553086e-2},
    {6, 0.9371809858553722, 0.3344363145343455, 0.2236607760437849e-2}};
constexpr double L1454[][4] = {
    {1, 1.0, 0.0, 0.7777160743261247e-4},
    {3, 1.0, 0.0, 0.7557646413004701e-3},
    {4, 0.3229290663413854e-1, 0.0, 0.2841633806090617e-3},
    {4, 0.8036733271462222e-1, 0.0, 0.4374419127053555e-3},
    {4, 0.1354289960531653, 0.0, 0.5417174740872172e-3},
    {4, 0.1938963861114426, 0.0, 0.6148000891358593e-3},
    {4, 0.2537343715011275, 0.0, 0.6664394485800705e-3},
    {4, 0.3135251434752570, 0.0, 0.7025039356923220e-3},
    {4, 0.3721558339375338, 0.0, 0.7268511789249627e-3},
    {4, 0.4286809575195696, 0.0, 0.7422637534208629e-3},
    {4, 0.4822510128282994, 0.0, 0.7509545035841214e-3},
    {4, 0.5320679333566263, 0.0, 0.7548535057718401e-3},
    {4, 0.6172998195394274, 0.0, 0.7554088969774001e-3},
    {4, 0.6510679849127481, 0.0, 0.7553147174442808e-3},
    {4, 0.6777315251687360, 0.0, 0.7564767653292297e-3},
    {4, 0.6963109410648741, 0.0, 0.7587991808518730e-3},
    {4, 0.7058935009831749, 0.0, 0.7608261832033027e-3},
    {5, 0.9955546194091857, 0.0, 0.4021680447874916e-3},
    {5, 0.9734115901794209, 0.0, 0.5804871793945964e-3},
    {5, 0.9275693732388626, 0.0, 0.6792151955945159e-3},
    {5, 0.8568022422795103, 0.0, 0.7336741211286294e-3},
    {5, 0.7623495553719372, 0.0, 0.7581866300989608e-3},
    {6, 0.5707522908892223, 0.4387028039889501, 0.7538257859800743e-3},
    {6, 0.5196463388403083, 0.3858908414762617, 0.7483517247053123e-3},
    {6, 0.4646337531215351, 0.3301937372343854, 0.7371763661112059e-3},
    {6, 0.4063901697557691, 0.2725423573563777, 0.7183448895756934e-3},
    {6, 0.3456329466643087, 0.2139510237495250, 0.6895815529822191e-3},
    {6, 0.2831395121050332, 0.1555922309786647, 0.6480105801792886e-3},
    {6, 0.2197682022925330, 0.9892878979686097e-1, 0.5897558896594636e-3},
    {6, 0.1564696098650355, 0.4598642910675510e-1, 0.5095708849247346e-3},
    {6, 0.6027356673721295, 0.3376625140173426, 0.7536906428909755e-3},
    {6, 0.5496032320255096, 0.2822301309727988, 0.7472505965575118e-3},
    {6, 0.4921707755234567, 0.2248632342592540, 0.7343017132279698e-3},
    {6, 0.4309422998598483, 0.1666224723456479, 0.7130871582177445e-3},
    {6, 0.3664108182313672, 0.1086964901822169, 0.6817022032112776e-3},
    {6, 0.2990189057758436, 0.5251989784120085e-1, 0.6380941145604121e-3},
    {6, 0.6268724013144998, 0.2297523657550023, 0.7550381377920310e-3},
    {6, 0.5707324144834607, 0.1723080607093800, 0.7478646640144802e-3},
    {6, 0.5096360901960365, 0.1140238465390513, 0.7335918720601220e-3},
    {6, 0.4438729938312456, 0.5611522095882537e-1, 0.7110120527658118e-3},
    {6, 0.6419978471082389, 0.1164174423140873, 0.7571363978689501e-3},
    {6, 0.5817218061802611, 0.5797589531445219e-1, 0.7489908329079234e-3}};


// Slater/Bragg radii in angstrom, Z = 1..118 (H = 0.35 as in PySCF and occ). Fr-Og are PySCF's values
// (pyscf.data.radii.BRAGG: Fr 1.80, Ra 2.15, Ac 1.95, Th, Pa 1.80, U onwards 1.75); occ stops at Rn
constexpr double kBragg[118] = {
    0.35, 1.40, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 1.50, 1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80,
    2.20, 1.80, 1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35, 1.30, 1.25, 1.15, 1.15, 1.15, 1.90,
    2.35, 2.00, 1.80, 1.55, 1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55, 1.45, 1.45, 1.40, 1.40, 2.10,
    2.60, 2.15, 1.95, 1.85, 1.85, 1.85, 1.85, 1.85, 1.85, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.55,
    1.45, 1.35, 1.35, 1.30, 1.35, 1.35, 1.35, 1.50, 1.90, 1.80, 1.60, 1.90, 1.45, 2.10, 1.80, 2.15, 1.95, 1.80,
    1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75};

template <std::size_t N>
std::vector<double> expand(const double (&gen)[N][4]) {
  static constexpr int count[] = {0, 6, 12, 8, 24, 24, 48};
  std::vector<double> out;
  for (const auto& g : gen) {
    const int code = int(g[0]);
    const double a = g[1], b = g[2], s2 = 1 / std::sqrt(2.0), s3 = 1 / std::sqrt(3.0);
    std::array<double, 3> p;
    switch (code) {
      case 1: p = {1, 0, 0}; break;
      case 2: p = {0, s2, s2}; break;
      case 3: p = {s3, s3, s3}; break;
      case 4: p = {a, a, std::sqrt(1 - 2 * a * a)}; break;
      case 5: p = {a, std::sqrt(1 - a * a), 0}; break;
      default: p = {a, b, std::sqrt(1 - a * a - b * b)};
    }
    std::set<std::array<double, 3>> orbit;  // all permutations and sign changes; set removes duplicates
    std::sort(p.begin(), p.end());
    do
      for (int s = 0; s < 8; ++s)
        orbit.insert({s & 1 ? -p[0] : p[0], s & 2 ? -p[1] : p[1], s & 4 ? -p[2] : p[2]});
    while (std::next_permutation(p.begin(), p.end()));
    if ((int)orbit.size() != count[code]) throw std::logic_error("lebedev: bad orbit");
    for (const auto& q : orbit) out.insert(out.end(), {q[0], q[1], q[2], g[3]});
  }
  return out;
}

// Becke cell function s(nu), three iterations of p(x) = 1.5 x - 0.5 x^3
inline double becke_s(double nu) {
  for (int k = 0; k < 3; ++k) nu = 1.5 * nu - 0.5 * nu * nu * nu;
  return 0.5 * (1 - nu);
}

// Bragg radii R (bohr) and the Becke partition with the Treutler-Ahlrichs size adjustment (chi = sqrt(R_i/R_j)), as occ
// does: aij[i][j], and rinv[i][j] = 1 / |R_i - R_j|
void partition(const Molecule& mol, std::vector<double>& R, std::vector<double>& aij, std::vector<double>& rinv) {
  const std::size_t na = mol.atoms.size();
  R.assign(na, 0.0);
  for (std::size_t a = 0; a < na; ++a) {
    const int Z = mol.atoms[a].Z;
    if (Z < 1 || Z > 118) throw std::invalid_argument("DFT grid: no Bragg radius for Z = " + std::to_string(Z));
    R[a] = kBragg[Z - 1] * bite::bohr_per_angstrom;
  }
  aij.assign(na * na, 0.0), rinv.assign(na * na, 0.0);
  for (std::size_t i = 0; i < na; ++i)
    for (std::size_t j = 0; j < na; ++j) {
      if (i == j) continue;
      const double chi = std::sqrt(R[i] / R[j]);
      aij[i * na + j] = std::clamp(0.25 * (1 / chi - chi), -0.5, 0.5);
      const auto &p = mol.atoms[i].position, &q = mol.atoms[j].position;
      rinv[i * na + j] = 1 / std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
    }
}

// becke_s(nu) and its derivative ds/dnu in one pass (the same iterates as becke_s: s is bit-identical to it)
inline double becke_s_ds(double nu, double& ds) {
  double d = 1;
  for (int k = 0; k < 3; ++k) d *= 1.5 * (1 - nu * nu), nu = 1.5 * nu - 0.5 * nu * nu * nu;
  ds = -0.5 * d;
  return 0.5 * (1 - nu);
}

// split the index range recursively at the median of the longest bounding-box axis
void bisect(std::vector<std::size_t>& idx, std::size_t lo, std::size_t hi, const std::vector<double>& xyz,
            std::vector<std::size_t>& ends) {
  constexpr std::size_t max_block = 256;  // 128 and 512 measured no different on sucrose PBE (docs/performance-xc.md)
  if (hi - lo <= max_block) {
    ends.push_back(hi);
    return;
  }
  double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
  for (std::size_t i = lo; i < hi; ++i)
    for (int c = 0; c < 3; ++c) mn[c] = std::min(mn[c], xyz[3 * idx[i] + c]), mx[c] = std::max(mx[c], xyz[3 * idx[i] + c]);
  int ax = 0;
  for (int c = 1; c < 3; ++c)
    if (mx[c] - mn[c] > mx[ax] - mn[ax]) ax = c;
  const std::size_t mid = lo + (hi - lo) / 2;
  std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi,
                   [&](std::size_t a, std::size_t b) { return xyz[3 * a + ax] < xyz[3 * b + ax]; });
  bisect(idx, lo, mid, xyz, ends);
  bisect(idx, mid, hi, xyz, ends);
}

}  // namespace

std::vector<double> lebedev(int n) {
  switch (n) {
    case 14: return expand(L0014);
    case 26: return expand(L0026);
    case 50: return expand(L0050);
    case 86: return expand(L0086);
    case 110: return expand(L0110);
    case 146: return expand(L0146);
    case 194: return expand(L0194);
    case 302: return expand(L0302);
    case 434: return expand(L0434);
    case 1454: return expand(L1454);
  }
  throw std::invalid_argument("lebedev: no rule with " + std::to_string(n) + " points");
}

Grid make_grid(const Molecule& mol, int level, int threads, int radial_points, GridPruning pruning,
               const std::vector<double>& multiplicity, bool all_radial) {
  const bool light = pruning == GridPruning::Light && level < 4;
  if (level < (light ? 0 : 1) || level > 5) throw std::invalid_argument("grid_level must be 1..5");
  if (radial_points < 0) throw std::invalid_argument("grid_radial_points must be >= 0");
  // radial points per level for H-He, Li-Ne, Na-Ar, K-Kr, Rb-Xe, Cs-Rn, Fr-Og. Rb-Xe and Cs-Rn have more than K-Kr:
  // with the K-Kr counts their atoms were off by up to 1.1e-3 Eh at level 1 (Hg) and 9.5e-6 at level 3 (Ba), with these
  // each level's radial error per atom is at most that of the lighter rows (docs/crosscheck.md, "Grid for heavy
  // elements"). Fr-Og by the same rule from Ra and No (docs/crosscheck.md, "Grid beyond Rn"; level 5 needs 250: with
  // 200 Ra is 1.3e-8 Eh off). H-Ar and K-Kr have the counts they had
  static constexpr int nrad[5][7] = {{30, 40, 50, 50, 70, 90, 110}, {45, 60, 70, 70, 90, 110, 130},
                                     {60, 75, 90, 90, 110, 130, 150}, {90, 110, 130, 130, 130, 150, 170},
                                     {150, 150, 200, 200, 200, 200, 250}};
  static constexpr int kLadder[] = {50, 110, 194, 302, 434, 1454};  // largest Lebedev rule of a level: kLadder[level]
  // pruning region bounds in units of the Bragg radius (NWChem / occ values) for H-He, Li-Ne and Na onwards
  static constexpr double bounds[3][4] = {{0.25, 0.5, 1.0, 4.5}, {0.1667, 0.5, 0.9, 3.5}, {0.1, 0.4, 0.8, 2.5}};
  const bool prune = pruning != GridPruning::Off && level < 5;
  const int k = level;
  // Lebedev rule of each region (index into kLadder). The two innermost regions have 50 / 110 points on every level,
  // which the analytic Hessian's fixed grid feels in open-shell meta-GGAs (CH2 triplet TPSS 10-14 cm^-1 from finite
  // differences with grid response; docs/user-guide.md): GridPruning::Core gives them the third region's rule (k - 1)
  int region_rule[5] = {0, std::max(0, std::min(1, k - 1)), k - 1, k, k - 1};
  if (pruning == GridPruning::Core) region_rule[0] = region_rule[1] = k - 1;
  // GridPruning::Light, by level from 0 (the coarse grid of COSX): radial points as above and the rules of the regions for
  // H-He, Li-Ar and K onwards, where the d shells need more near the nucleus. Chosen by mean and scatter of the errors of
  // E_xc and of COSX's E_x over orientations of the grid (docs/performance-xc.md, "Light grids")
  static constexpr int light_nrad[4][7] = {{15, 20, 30, 35, 50, 65, 80}, {22, 30, 40, 50, 70, 90, 110},
                                           {35, 45, 55, 70, 90, 110, 130}, {40, 50, 60, 80, 110, 130, 150}};
  static constexpr int light_rule[4][3][5] = {{{14, 26, 50, 86, 50}, {14, 26, 50, 146, 50}, {26, 50, 110, 194, 50}},
                                              {{14, 26, 50, 86, 50}, {14, 26, 50, 146, 50}, {26, 50, 110, 194, 50}},
                                              {{14, 50, 110, 146, 86}, {14, 50, 110, 194, 110}, {50, 110, 110, 194, 110}},
                                              {{14, 50, 110, 194, 110}, {14, 50, 194, 302, 194}, {50, 110, 194, 302, 194}}};
  const double outer = light && level < 2 ? 1.3 : 1.0;  // the last region begins further out

  const std::size_t na = mol.atoms.size();
  if (!multiplicity.empty() && multiplicity.size() != na)
    throw std::invalid_argument("make_grid: one multiplicity per atom expected");
  std::vector<double> R, aij, rinv;
  partition(mol, R, aij, rinv);

  std::map<int, std::vector<double>> rules;
  for (int n : kLadder) rules[n] = lebedev(n);
  if (light)
    for (const auto& row : light_rule[level])
      for (int n : row)
        if (!rules.count(n)) rules[n] = lebedev(n);
  // candidate points (centre atom, position, radial x angular weight) in a fixed order, Becke weights in parallel
  std::vector<double> cxyz, cw;
  std::vector<std::size_t> catom;
  for (std::size_t A = 0; A < na; ++A) {
    if (!multiplicity.empty() && multiplicity[A] == 0) continue;
    const int Z = mol.atoms[A].Z, row = Z <= 2 ? 0 : Z <= 10 ? 1 : Z <= 18 ? 2 : Z <= 36 ? 3 : Z <= 54 ? 4 : Z <= 86 ? 5 : 6;
    const bool s_block = Z == 3 || Z == 4 || Z == 11 || Z == 12 || Z == 19 || Z == 20 || Z == 37 || Z == 38 ||
                         Z == 55 || Z == 56 || Z == 87 || Z == 88;
    const double alpha = s_block ? 7.0 : 5.0;  // Mura-Knowles scale
    const int n = radial_points > 0 ? radial_points : light && !all_radial ? light_nrad[level][row] : nrad[level - 1][row];
    const auto& c = mol.atoms[A].position;
    for (int i = 0; i < n; ++i) {
      const double x = (i + 0.5) / n, x3 = x * x * x, r = -alpha * std::log(1 - x3);
      const double wr = 4 * std::numbers::pi * r * r * 3 * alpha * x * x / ((1 - x3) * n);
      int reg = 0;
      while (reg < 4 && r >= bounds[std::min(row, 2)][reg] * R[A] * (reg == 3 ? outer : 1.0)) ++reg;
      const auto& L = rules[light ? light_rule[level][row == 0 ? 0 : row < 3 ? 1 : 2][reg] : kLadder[prune ? region_rule[reg] : k]];
      for (std::size_t g = 0; g < L.size(); g += 4) {
        cxyz.insert(cxyz.end(), {c[0] + r * L[g], c[1] + r * L[g + 1], c[2] + r * L[g + 2]});
        cw.push_back(wr * L[g + 3]);
        catom.push_back(A);
      }
    }
  }
  const std::ptrdiff_t ncand = (std::ptrdiff_t)cw.size();
  std::vector<double> wt(ncand), aji(na * na);  // aji: aij by columns
  for (std::size_t i = 0; i < na; ++i)
    for (std::size_t j = 0; j < na; ++j) aji[j * na + i] = aij[i * na + j];
  OmpExceptions ex;  // bad_alloc of a thread's buffers ends the build with the exception, not the process
#pragma omp parallel num_threads(threads > 0 ? threads : omp_get_max_threads())
  {
    std::vector<double> d, P;  // empty if the allocation failed: then every body is skipped
    std::vector<std::size_t> near;
    std::vector<int> alive;
    ex.run([&] {
      omp_fault_point(3);
      d.resize(na), P.resize(na), near.resize(na), alive.resize(na);
    });
#pragma omp for schedule(static)
    for (std::ptrdiff_t k = 0; k < ncand; ++k) ex.run([&] {
      const double* p = &cxyz[3 * k];
      for (std::size_t j = 0; j < na; ++j) {
        const auto& q = mol.atoms[j].position;
        const double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2];
        d[j] = std::sqrt(x * x + y * y + z * z);
        near[j] = j;
      }
      // the cell product of atom i2 over the other atoms, first over the 16 nearest to the point: a far atom's product falls
      // below 1e-24 after a few factors (s(mu) ~ 1e-7 at mu = 0.9) and is left out. That moves sum by < 1e-24 per atom
      // against the products of the atoms near the point, and a weight cw P / sum that small is dropped below anyway.
      // Was the full O(natom^2) product per point; sucrose's grid is unchanged to 16 digits (test "dft: Becke weights")
      const std::size_t nn = std::min<std::size_t>(na, 16);
      std::partial_sort(near.begin(), near.begin() + nn, near.end(), [&](std::size_t a, std::size_t b) { return d[a] < d[b]; });
      // One near atom at a time over all atoms still above 1e-24 (the factors of each in the same order), and nothing more
      // for a point whose own atom fell below.
      std::fill(P.begin(), P.end(), 1.0);
      std::size_t na_alive = na;
      for (std::size_t i = 0; i < na; ++i) alive[i] = (int)i;
      for (std::size_t o = 0; o < nn && P[catom[k]] > 1e-24; ++o) {
        const std::size_t j = near[o];
        const double *rj = &rinv[j * na], *aj = &aji[j * na], dj = d[j], Pj = P[j];
#pragma omp simd
        for (std::size_t a = 0; a < na_alive; ++a) {
          const int i = alive[a];
          const double mu = (d[i] - dj) * rj[i];
          P[i] *= becke_s(mu + aj[i] * (1 - mu * mu));
        }
        P[j] = Pj;
        std::size_t m = 0;
        for (std::size_t a = 0; a < na_alive; ++a)
          if (P[alive[a]] > 1e-24) alive[m++] = alive[a];
        na_alive = m;
      }
      if (!(P[catom[k]] > 1e-24)) return;  // wt[k] = 0
      const auto product = [&](std::size_t i2) {
        const double *ri = &rinv[i2 * na], *ai = &aij[i2 * na], di = d[i2];
        const auto part = [&](std::size_t lo, std::size_t hi) {
          double q = 1;
#pragma omp simd reduction(* : q)
          for (std::size_t j = lo; j < hi; ++j) {
            const double mu = (di - d[j]) * ri[j];
            q *= becke_s(mu + ai[j] * (1 - mu * mu));
          }
          return q;
        };
        return part(0, i2) * part(i2 + 1, na);
      };
      // the products only shrink from here: an atom below 1e-20 of the own atom's final one cannot move the sum
      const double own = product(catom[k]);
      double sum = 0;
      for (std::size_t a = 0; a < na_alive; ++a) {
        const std::size_t i2 = alive[a];
        if (i2 == catom[k]) sum += own;
        else if (P[i2] > 1e-20 * own) sum += product(i2);
      }
      P[catom[k]] = own;
      wt[k] = cw[k] * P[catom[k]] / sum;
    });
  }
  ex.rethrow();
  std::vector<double> xyz, w;
  std::vector<int> owner;
  for (std::ptrdiff_t k = 0; k < ncand; ++k) {
    // also drops points whose Becke weight vanishes. Beyond Ne the cutoff is divided by Z^3 of the centre atom: the radial
    // weights of a heavy core are tiny, and a flat 1e-15 cut 3e-7 Eh of Kr (#16), 9e-6 Eh of Hg and 6e-8 Eh of [PdCl4]2-'s
    // Cl at level 5 (docs/crosscheck.md). H-Ne keep 1e-15, so their grids are what they were
    const double z = mol.atoms[catom[k]].Z;
    if (wt[k] < (z > 10 ? 1e-15 / (z * z * z) : 1e-15)) continue;
    xyz.insert(xyz.end(), &cxyz[3 * k], &cxyz[3 * k] + 3);
    w.push_back(multiplicity.empty() ? wt[k] : multiplicity[catom[k]] * wt[k]);
    owner.push_back((int)catom[k]);
  }
  return block_grid(xyz, w, owner);
}

Grid block_grid(const std::vector<double>& xyz, const std::vector<double>& w, const std::vector<int>& owner) {
  Grid G;
  std::vector<std::size_t> idx(w.size()), ends;
  for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
  bisect(idx, 0, idx.size(), xyz, ends);
  G.xyz.resize(xyz.size());
  G.w.resize(w.size());
  G.atom.resize(w.size());
  for (std::size_t i = 0; i < idx.size(); ++i) {
    std::copy_n(&xyz[3 * idx[i]], 3, &G.xyz[3 * i]);
    G.w[i] = w[idx[i]];
    G.atom[i] = owner[idx[i]];
  }
  G.block.push_back(0);
  for (std::size_t e : ends) {
    const std::size_t b = G.block.back();
    double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
    for (std::size_t i = b; i < e; ++i)
      for (int c = 0; c < 3; ++c) mn[c] = std::min(mn[c], G.xyz[3 * i + c]), mx[c] = std::max(mx[c], G.xyz[3 * i + c]);
    const double ctr[3] = {0.5 * (mn[0] + mx[0]), 0.5 * (mn[1] + mx[1]), 0.5 * (mn[2] + mx[2])};
    double rad = 0;
    for (std::size_t i = b; i < e; ++i)
      rad = std::max(rad, std::hypot(G.xyz[3 * i] - ctr[0], G.xyz[3 * i + 1] - ctr[1], G.xyz[3 * i + 2] - ctr[2]));
    G.block_centre.insert(G.block_centre.end(), ctr, ctr + 3);
    G.block_radius.push_back(rad);
    G.block.push_back(e);
  }
  return G;
}

void becke_weight_gradient(const Molecule& mol, const Grid& G, const std::vector<double>& f, int threads, double* out,
                           double screen) {
  const std::size_t na = mol.atoms.size();
  if (f.size() != G.size() || G.atom.size() != G.size())
    throw std::invalid_argument("becke_weight_gradient: sizes do not fit the grid");
  if (!(screen >= 0)) throw std::invalid_argument("becke_weight_gradient: screen must be >= 0");
  if (na < 2) return;  // one atom: the weights are the radial x angular ones
  std::vector<double> R, aij, rinv;
  partition(mol, R, aij, rinv);
  const std::ptrdiff_t npts = (std::ptrdiff_t)G.size();
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  std::vector<std::vector<double>> acc(nt, std::vector<double>(3 * na, 0.0));
#pragma omp parallel num_threads(nt)
  {
    std::vector<double>& g = acc[omp_get_thread_num()];
    // w = w0 P_A / sum_i P_i, P_i = prod_{j != i} s(nu_ij), nu = mu + a (1 - mu^2), mu_ij = (d_i - d_j) / R_ij.
    // gA[B], gS[B]: the derivatives of P_A and of sum_i P_i with respect to R_B at a fixed point
    std::vector<double> d(na), u(3 * na), gA(3 * na), gS(3 * na), tv(na), mu(na);
    std::vector<std::size_t> near(na);
#pragma omp for schedule(static)
    for (std::ptrdiff_t k = 0; k < npts; ++k) {
      if (f[k] == 0) continue;
      const double* p = &G.xyz[3 * k];
      const std::size_t A = (std::size_t)G.atom[k];
      for (std::size_t j = 0; j < na; ++j) {
        const auto& q = mol.atoms[j].position;
        const double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2];
        d[j] = std::sqrt(x * x + y * y + z * z);
        for (int c = 0; c < 3; ++c) u[3 * j + c] = d[j] > 0 ? (p[c] - q[c]) / d[j] : 0.0;
        near[j] = j;
      }
      // nearest atoms first, as make_grid: the cell of an atom i far from the point (i != A) falls below `screen` after
      // a few factors and is left out of gS (its partial product, an upper bound of P_i, still enters the sum). Its
      // dropped terms are P_i dln s_j/dmu dmu/dR: with s_j ~ 8.5 (1 - nu)^8 near nu = 1 and P_i <= s_j, |P_i dln s_j/dmu|
      // <= 2 * 8 * 8.5^(1/8) P_i^(7/8), about 1e-25 at P_i = 1e-30, times |dmu/dR| <= 2 / R_ij, against a sum of O(1).
      // The owner's cell A always gets the full product (its gradient is dln P_A/dR, not small with P_A). screen = 0:
      // every cell in full, as before the screening (stopped only at an exact zero of the product)
      std::sort(near.begin(), near.end(), [&](std::size_t a, std::size_t b) { return d[a] < d[b]; });
      std::fill(gA.begin(), gA.end(), 0.0), std::fill(gS.begin(), gS.end(), 0.0);
      double sum = 0, PA = 0;
      for (std::size_t i = 0; i < na; ++i) {
        const double thr = i == A ? 0.0 : screen;
        double Pi = 1;
        for (std::size_t o = 0; o < na && Pi > thr; ++o) {
          const std::size_t j = near[o];
          if (j == i) continue;
          const double m = (d[i] - d[j]) * rinv[i * na + j], a = aij[i * na + j], nu = m + a * (1 - m * m);
          double ds;
          const double sj = becke_s_ds(nu, ds);
          tv[j] = sj > 0 ? ds / sj * (1 - 2 * a * m) : 0.0;  // d ln s / d mu
          mu[j] = m;
          Pi *= sj;
        }
        sum += Pi;
        if (!(Pi > thr)) continue;  // screened (i != A), or an exact zero: s has a zero of high order at nu = 1
        // the derivative of this cell: into gA for the owner's cell (added to gS below), else into gS
        double* gc = i == A ? gA.data() : gS.data();
        if (i == A) PA = Pi;
        const auto& ri = mol.atoms[i].position;
        const double* ui = &u[3 * i];
        for (std::size_t j = 0; j < na; ++j) {
          if (j == i) continue;
          const double ir = rinv[i * na + j], t = Pi * tv[j], te = t * mu[j] * ir * ir;
          const auto& rj = mol.atoms[j].position;
          for (int c = 0; c < 3; ++c) {
            const double e = te * (ri[c] - rj[c]);
            gc[3 * i + c] -= t * ui[c] * ir + e, gc[3 * j + c] += t * u[3 * j + c] * ir + e;  // t dmu/dR_i, t dmu/dR_j
          }
        }
      }
      if (!(PA > 0)) continue;
      for (std::size_t B = 0; B < 3 * na; ++B) gS[B] += gA[B];
      // the point moves with atom A: by translational invariance its derivative is minus the sum over the other atoms
      const double fw = f[k] * G.w[k];
      for (std::size_t B = 0; B < na; ++B) {
        if (B == A) continue;
        for (int c = 0; c < 3; ++c) {
          const double v = fw * (gA[3 * B + c] / PA - gS[3 * B + c] / sum);
          g[3 * B + c] += v, g[3 * A + c] -= v;
        }
      }
    }
  }
  for (const auto& g : acc)
    for (std::size_t i = 0; i < 3 * na; ++i) out[i] += g[i];
}

}  // namespace dusk::dft
