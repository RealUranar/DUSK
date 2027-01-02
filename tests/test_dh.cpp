// Double hybrids (dusk::double_hybrid, src/dft/xc.cpp dh_table): parameters, refusals, and the energies against pyscf
// (matched converged grids) and ORCA 6.1.1 (tools/gen_dh_refs.py, tests/ref/dh_refs.inc).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include <bite/drivers.hpp>

#include "common.hpp"
#include "core/linalg.hpp"
#include "dft/xc.hpp"
#include "dusk/d4.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/ecp.hpp"
#include "dusk/mp2.hpp"
#include "dusk/perturbation.hpp"
#include "dusk/response.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances fixed before the references were computed (2026-12-04). pyscf: grids matched (both converged: DUSK level 5
// with 400 radial points, pyscf (400, 1454) unpruned), SCF part 1e-6 Eh, unscaled MP2 parts 1e-8 Eh. ORCA: its own
// grid (DefGrid3, AngularGrid 7, IntAcc 8), total 2e-5 Eh as in docs/crosscheck.md, scaled MP2 part 1e-6 Eh, D4 1e-7 Eh.
constexpr double kPyscfScf = 1e-6, kPyscfMp2 = 1e-8;
// light-core rows (B2PLYP and DSD-PBEP86): the reference uses DUSK's radial scheme (Mura-Knowles), see tools/gen_chemcore_refs.py
constexpr double kLightScf = 1e-8;
constexpr double kOrcaTotal = 2e-5, kOrcaPt2 = 1e-6, kOrcaDisp = 1e-7;

struct DHRef {
  const char *id, *xyz;
  int mult;
  const char* method;
  bool ri;
  double py_scf, py_os, py_ss, orca_scf, orca_pt2, orca_disp, orca_total;
};
const DHRef kRefs[] = {
#include "ref/dh_refs.inc"
};
struct VwnRef {  // pyscf with ORCA's P86 (gga_c_p86vwn) and the weights of dh_table, DSD rows only
  const char* id;
  double scf, os, ss;
};
const VwnRef kVwn[] = {
#include "ref/dh_p86vwn.inc"
};

struct ChemcoreRef {  // B2PLYP/def2-SVP, MP2 part with pyscf's chemcore(mol) frozen
  const char* xyz;
  bool ecp;
  int frozen;
  double scf, os, ss;
};
const ChemcoreRef kChemcore[] = {
#include "ref/dh_chemcore.inc"
};

struct LightRef {  // def2-SVP, MP2 part with pyscf's chemcore(mol) frozen (Li, Be: 0; Na, Mg: 1)
  const char *xyz, *method;
  bool fast;
  int frozen;
  double scf, os, ss;
};
const LightRef kLight[] = {
#include "ref/dh_lightcore.inc"
};

Molecule geom(const std::string& name, int mult) {
  return read_xyz(std::filesystem::path(DUSK_TEST_DIR) / "ref" / "geom" / (name + ".xyz"), 0, mult);
}

Options dh_options(const std::string& method, bool uhf, int grid) {
  Options o = tight(uhf);
  o.method = method;
  o.grid_level = grid;
  return o;
}

}  // namespace

TEST_CASE("dh: parameters of the double hybrids") {
  struct P {
    const char* name;
    double ax, c_os, c_ss;
    int ncomp;
  };
  const double qidh = std::cbrt(1.0 / 3.0);
  for (const P& p : {P{"b2plyp", 0.53, 0.27, 0.27, 2}, P{"B2GP-PLYP", 0.65, 0.36, 0.36, 2}, P{"mPW2PLYP", 0.55, 0.25, 0.25, 2},
                     P{"DSD-PBEP86", 0.72, 0.51, 0.36, 2}, P{"revDSD-PBEP86-D4", 0.69, 0.5935, 0.0566, 2},
                     P{"pwpb95", 0.50, 0.269, 0.0, 2}, P{"PBE0-DH", 0.5, 0.125, 0.125, 2}, P{"pbe_qidh", qidh, 1 / 3.0, 1 / 3.0, 2}}) {
    CAPTURE(p.name);
    const dft::Functional f = dft::parse_functional(p.name);
    CHECK(f.double_hybrid());
    CHECK(dft::is_double_hybrid_method(p.name));
    CHECK(f.alpha == doctest::Approx(p.ax).epsilon(1e-15));
    CHECK(f.pt2_os == p.c_os);
    CHECK(f.pt2_ss == p.c_ss);
    REQUIRE(f.ids.size() == (std::size_t)p.ncomp);
    // exchange sum rule: exact + semi-local exchange weights add to one (component 0 is the exchange)
    CHECK(f.alpha + f.weights[0] == doctest::Approx(1.0).epsilon(1e-15));
    CHECK(f.beta == 0);
  }
  CHECK(dft::parse_functional("revdsd-pbep86-d4").d4[0] == 0.5917);
  CHECK(dft::parse_functional("b2plyp").d4[0] == 0);
  CHECK(dft::parse_functional("pwpb95").family == 2);
  // the semi-local functionals keep weight 1 and libxc's own parameters
  const dft::Functional b3 = dft::parse_functional("b3lyp");
  CHECK(!b3.double_hybrid());
  CHECK(b3.weights == std::vector<double>{1.0});
  CHECK(b3.ext[0].empty());
  CHECK(!dft::is_double_hybrid_method("hf"));
  CHECK(!dft::is_double_hybrid_method("HF"));
  // other double hybrids, and revDSD without its D4, stay refused
  for (const char* n : {"xyg3", "revdsd-pbep86", "dsd-blyp", "b2kplyp", "ptpss"}) CHECK_THROWS_AS(dft::parse_functional(n), std::invalid_argument);
}

TEST_CASE("dh: total, scalings and refusals (water B2PLYP, coarse grid)") {
  const Molecule mol = water();
  SCF scf(mol, load_basis(mol, "def2-svp"), dh_options("b2plyp", false, 2));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const DoubleHybridResult x = double_hybrid(scf, r);
  CHECK(x.frozen_core == 1);
  CHECK(x.e_scf == r.energy);
  CHECK(x.e_pt2 == doctest::Approx(0.27 * (x.e_mp2_os + x.e_mp2_ss)).epsilon(1e-14));
  CHECK(x.e_total == x.e_scf + x.e_pt2);
  CHECK(x.e_dispersion == 0);
  // the MP2 part is mp2() on the KS reference (unrelaxed)
  const MP2Result m = mp2(scf, r, {.frozen_core = 1, .relaxed = false});
  CHECK(m.e_opposite_spin == x.e_mp2_os);
  CHECK(m.e_same_spin == x.e_mp2_ss);
  // double_hybrid asks for energies only (density = false): same numbers, no density
  const MP2Result e_only = mp2(scf, r, {.frozen_core = 1, .relaxed = false, .density = false});
  CHECK(e_only.e_opposite_spin == m.e_opposite_spin);
  CHECK(e_only.e_same_spin == m.e_same_spin);
  CHECK(e_only.D_unrelaxed[0].rows == 0);
  CHECK(m.D_unrelaxed[0].rows == r.wfn.nbf);
  CHECK_THROWS_AS(mp2(scf, r, {.frozen_core = 1, .relaxed = true, .density = false}), std::invalid_argument);
  CHECK(double_hybrid(scf, r, {.frozen_core = 0}).e_pt2 < x.e_pt2);  // correlating the core lowers it
  // fitted MP2 part close to the exact one (def2-SVP/C fitting error: well below 1 mEh)
  const bite::Basis ri = load_basis(mol, "def2-svp-rifit");
  CHECK(std::abs(double_hybrid(scf, r, {.aux_basis = &ri}).e_pt2 - x.e_pt2) < 1e-4);
  CHECK(x.D_relaxed[0].rows == 0);  // only with relaxed_density (its own test below)
  CHECK_THROWS_AS(df_correlation(scf, r, {.aux_basis = &ri, .frozen_core = 1, .ccsd = true}), std::invalid_argument);
  CHECK_THROWS_AS(scf.gradient(r), std::invalid_argument);
  const std::vector<Matrix> trial(1, r.wfn.D[0]);
  CHECK_THROWS_AS(response_products(scf, r, trial, ResponseSpin::Singlet), std::invalid_argument);
  CHECK_THROWS_AS(double_hybrid(scf, r, {.frozen_core = 6}), std::invalid_argument);
  CHECK(is_double_hybrid("B2PLYP"));
  CHECK(!is_double_hybrid("b3lyp"));

  SCF b3(mol, load_basis(mol, "def2-svp"), dh_options("b3lyp", false, 2));
  const Result rb = b3.run();
  CHECK_THROWS_AS(double_hybrid(b3, rb), std::invalid_argument);
  CHECK_THROWS_AS(mp2(b3, rb, {.relaxed = false}), std::invalid_argument);
}

TEST_CASE("dh: revDSD-PBEP86-D4 adds its own D4; RI-JK in the SCF part is accepted") {
  const Molecule mol = water();
  Options o = dh_options("revdsd-pbep86-d4", false, 2);
  o.jk = JKMethod::RI;
  SCF scf(mol, load_basis(mol, "def2-svp"), o);
  scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const Result r = scf.run();
  REQUIRE(r.converged);
  const DoubleHybridResult x = double_hybrid(scf, r);
  const double d4 = d4_dispersion(mol, {.s6 = 0.5917, .s8 = 0.0, .a1 = 0.371, .a2 = 4.201, .s9 = 1.0}).energy;
  CHECK(x.e_dispersion == d4);
  CHECK(d4 < 0);
  CHECK(x.e_total == x.e_scf + x.e_pt2 + x.e_dispersion);
  CHECK(x.e_pt2 == doctest::Approx(0.5935 * x.e_mp2_os + 0.0566 * x.e_mp2_ss).epsilon(1e-14));
}

TEST_CASE("dh: the DSD parameters of dh_table give ORCA's DSD energies with ORCA's P86 (pyscf, gga_c_p86vwn)") {
  // ORCA's DSD parameters were entered independently of dh_table; its P86 is on VWN5. pyscf with dh_table's weights and
  // gga_c_p86vwn must give ORCA's SCF part (ties ax and the P86 weight) and, scaled by dh_table's c_os and c_ss, ORCA's
  // MP2 part (ties the scalings). DUSK = dh_table with gga_c_p86 is pinned to pyscf in slow-dh.
  int n = 0;
  for (const VwnRef& v : kVwn)
    for (const DHRef& c : kRefs) {
      if (std::string(c.id) != v.id) continue;
      CAPTURE(c.id);
      const dft::Functional f = dft::parse_functional(c.method);
      const double d_scf = v.scf - c.orca_scf, d_pt2 = f.pt2_os * v.os + f.pt2_ss * v.ss - c.orca_pt2;
      std::printf("%-22s P86VWN vs ORCA: scf %10.2e pt2 %10.2e\n", c.id, d_scf, d_pt2);
      CHECK(std::abs(d_scf) < kOrcaTotal);
      CHECK(std::abs(d_pt2) < kOrcaPt2);
      ++n;
    }
  CHECK(n == 4);  // water DSD-PBEP86 (exact and RI), water revDSD-PBEP86-D4, CH3 DSD-PBEP86
}

TEST_CASE("slow-dh: double hybrids against pyscf (matched grids) and ORCA 6.1.1") {
  std::printf("%-22s %12s %12s %12s %12s %12s %12s\n", "case", "py scf", "py os", "py ss", "orca total", "orca pt2", "orca disp");
  for (const DHRef& c : kRefs) {
    CAPTURE(c.id);
    const bool uhf = c.mult > 1;
    const Molecule mol = geom(c.xyz, c.mult);
    Options o = dh_options(c.method, uhf, 5);
    o.grid_radial_points = 400;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    std::unique_ptr<bite::Basis> ri;
    if (c.ri) ri = std::make_unique<bite::Basis>(load_basis(mol, "def2-svp-rifit"));
    const DoubleHybridResult x = double_hybrid(scf, r, {.aux_basis = ri.get()});
    const double d[6] = {x.e_scf - c.py_scf, x.e_mp2_os - c.py_os, x.e_mp2_ss - c.py_ss, x.e_total - c.orca_total,
                         x.e_pt2 - c.orca_pt2, x.e_dispersion - c.orca_disp};
    std::printf("%-22s %12.2e %12.2e %12.2e %12.2e %12.2e %12.2e\n", c.id, d[0], d[1], d[2], d[3], d[4], d[5]);
    if (!std::isnan(c.py_scf)) {
      CHECK(std::abs(d[0]) < kPyscfScf);
      CHECK(std::abs(d[1]) < kPyscfMp2);
      CHECK(std::abs(d[2]) < kPyscfMp2);
    }
    // ORCA's P86 is P86 on VWN5 local correlation (libxc gga_c_p86vwn reproduces its DSD-PBEP86 SCF part to 1e-9 Eh,
    // docs/double-hybrids.md); DUSK, pyscf, psi4, Gaussian and the papers use P86 on PZ81 (gga_c_p86): another
    // functional, about 2e-3 Eh apart on water, so those two rows are reported, not asserted (except the D4)
    const bool same_functional = std::string(c.method).find("dsd") == std::string::npos;
    if (!std::isnan(c.orca_total)) {
      if (same_functional) {
        CHECK(std::abs(d[3]) < kOrcaTotal);
        CHECK(std::abs(d[4]) < kOrcaPt2);
      }
      CHECK(std::abs(d[5]) < kOrcaDisp);
    }
  }
}

TEST_CASE("dh: automatic frozen core beyond Ar and with ECPs against pyscf") {
  // tools/gen_chemcore_refs.py -> tests/ref/dh_chemcore.inc (pyscf 2.15.1, run of 2026-12-18 on AKL007): HBr all-electron
  // (Br 9 core orbitals, before this change a throw) and HI with the def2 ECP on I (18 - 14 = 4). Grids matched as in
  // slow-dh; tolerances those of slow-dh (SCF part 1e-6 Eh, unscaled MP2 parts 1e-8 Eh), fixed before the run.
  for (const ChemcoreRef& c : kChemcore) {
    CAPTURE(c.xyz);
    const Molecule mol = geom(c.xyz, 1);
    Options o = dh_options("b2plyp", false, 5);
    o.grid_radial_points = 400;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    if (c.ecp) scf.set_ecp(load_ecp(mol, "def2-svp"));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const DoubleHybridResult x = double_hybrid(scf, r);
    std::printf("dh PRINT %s B2PLYP def2-SVP%s: frozen core %d (pyscf %d), DUSK - pyscf: scf %.2e os %.2e ss %.2e\n", c.xyz,
                c.ecp ? " (ECP)" : "", x.frozen_core, c.frozen, x.e_scf - c.scf, x.e_mp2_os - c.os, x.e_mp2_ss - c.ss);
    CHECK(x.frozen_core == c.frozen);
    CHECK(x.frozen_core == chemical_core(scf.molecule()));
    CHECK(std::abs(x.e_scf - c.scf) < kPyscfScf);
    CHECK(std::abs(x.e_mp2_os - c.os) < kPyscfMp2);
    CHECK(std::abs(x.e_mp2_ss - c.ss) < kPyscfMp2);
  }
}

namespace {
// shared by the fast and the slow part: the rows with fast == (not slow)
void light_core(bool slow) {
  for (const LightRef& c : kLight) {
    if (c.fast == slow) continue;
    CAPTURE(c.xyz);
    CAPTURE(c.method);
    const Molecule mol = geom(c.xyz, 1);
    Options o = dh_options(c.method, false, 5);
    o.grid_radial_points = 400;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    const DoubleHybridResult x = double_hybrid(scf, r);
    std::printf("dh PRINT %s %s def2-SVP: frozen core %d (pyscf %d), DUSK - pyscf: scf %.2e os %.2e ss %.2e\n", c.xyz, c.method,
                x.frozen_core, c.frozen, x.e_scf - c.scf, x.e_mp2_os - c.os, x.e_mp2_ss - c.ss);
    CHECK(x.frozen_core == c.frozen);
    CHECK(x.frozen_core == chemical_core(scf.molecule()));
    CHECK(std::abs(x.e_scf - c.scf) < kLightScf);
    CHECK(std::abs(x.e_mp2_os - c.os) < kPyscfMp2);
    CHECK(std::abs(x.e_mp2_ss - c.ss) < kPyscfMp2);
  }
}
}  // namespace

TEST_CASE("dh: the automatic frozen core is that of each element where the lowest orbitals are not the core (ZnH2 and PH3)") {
  const auto pt2 = [](int atoms, const std::string& text) {
    const std::string file = (std::filesystem::temp_directory_path() / "dusk_dh_core.xyz").string();
    std::ofstream(file) << atoms << "\n\n" << text;
    const Molecule m = read_xyz(file);
    Options o = tight();
    o.method = "b2plyp";
    SCF scf(m, load_basis(m, "def2-svp"), o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    return double_hybrid(scf, r).e_pt2;
  };
  const std::string zn = "Zn 0 0 0\nH 0 0 1.53\nH 0 0 -1.53\n";
  const std::string near = "P 0 0 0\nH 1.19 0 0.77\nH -0.595 1.0306 0.77\nH -0.595 -1.0306 0.77\n";
  const std::string far = "P 0 0 60\nH 1.19 0 60.77\nH -0.595 1.0306 60.77\nH -0.595 -1.0306 60.77\n";
  CHECK(std::abs(pt2(7, zn + far) - pt2(3, zn) - pt2(4, near)) < 1e-6);  // by energy: 2e-3
}

TEST_CASE("dh: automatic frozen core of Li-Mg compounds against pyscf (LiH, NaH)") {
  // tools/gen_chemcore_refs.py -> tests/ref/dh_lightcore.inc (pyscf 2.15.1, 2026-12-19, AKL007): B2PLYP and DSD-PBEP86 (P86
  // on PZ81 as DUSK), def2-SVP; the automatic frozen core of N1 (830901f: Li/Be 0, Na/Mg 1) must equal chemcore(mol).
  // Grid (400, 1454) unpruned as the HBr/HI case, but pyscf with DUSK's Mura-Knowles radial points: with pyscf's own
  // Treutler-Ahlrichs points the P86 rows differed by 4e-8 (LiH) to 4e-7 Eh (MgH2, LiF), the grid noise of P86's density
  // tail, while B2PLYP agreed to 1e-10. Now SCF part <= 5e-10 (tolerance 1e-8), MP2 parts <= 4e-9 (1e-8). BeH2, MgH2 and LiF: "slow-dh" below.
  light_core(false);
}

TEST_CASE("slow-dh: automatic frozen core of Li-Mg compounds against pyscf (BeH2, MgH2, LiF)") { light_core(true); }

// ---- relaxed double-hybrid density (AH1): D_KS + the c_ss / c_os weighted relaxed MP2 correction with the KS Z-vector.
// Its dipole must be -dE_DH/dF; the energies of the finite difference run on the same fixed grid (the grid does not move
// with a field), so the difference is exact up to its step error (Richardson over h = 1e-3, 5e-4) and the SCF convergence.
namespace {

// tolerances fixed before any number was seen (2026-12-20)
constexpr double kDhDipoleTol = 1e-6;  // relaxed dipole vs the Richardson finite difference of e_total (au)
constexpr double kDhTraceTol = 1e-10;  // tr(D S) = N
constexpr double kDhSameTol = 1e-12;   // two routes to one density (scaled mp2 vs double_hybrid)

Options dh_conv(const std::string& method, bool uks) {
  Options o = dh_options(method, uks, 2);
  o.convergence = {1e-13, 1e-10, 1e-10, 1e-11, 1e-10};
  // UKS (OH): GCC + OpenBLAS stalls at commutator 1.2e-10 (second-order steps, grid 2); 1e-9 leaves an energy error
  // of order 1e-18 Eh, far below what the field difference resolves
  // the pi hole of OH turns about the axis almost freely: at 1e-11 / 1e-10 for the density second order stands still at 2e-11 in 3 to
  // 10 % of slightly changed geometries (61 each, old and new code)
  if (uks) o.convergence.commutator = o.convergence.gradient = 1e-9;
  if (uks) o.convergence.density_rms = 1e-10, o.convergence.density_max = 1e-9;
  return o;
}

double max_diff(const Matrix& A, const Matrix& B) {
  double m = 0;
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < A.cols; ++j) m = std::max(m, std::abs(A(i, j) - B(i, j)));
  return m;
}

double asymmetry(const Matrix& A) {
  double m = 0;
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < i; ++j) m = std::max(m, std::abs(A(i, j) - A(j, i)));
  return m;
}

double dipole_along_z(const Molecule& mol, const bite::Basis& b, const std::array<Matrix, 2>& D) {
  const std::size_t n = b.nbf();
  const auto m = bite::multipole(b, {0, 0, 0}, 1);
  Matrix Z(n, n);
  std::copy(m.begin() + 2 * n * n, m.begin() + 3 * n * n, Z.a.begin());
  double mu = 0;
  for (int s = 0; s < 2; ++s) mu -= la::dot(D[s], Z);
  for (const auto& a : mol.atoms) mu += a.Z * a.position[2];
  return mu;
}

struct DhDipole {
  double relaxed = 0, fd = 0, ks = 0, fd_scf = 0;
};

// field along z; aux: RI MP2 part for the density and every energy of the difference. Checked: the MP2 part (dipole of
// D_relaxed - D_KS against the difference of e_total - e_scf) and, with check_total, the total (the SCF part's own
// Hellmann-Feynman dipole is then within the tolerance too)
DhDipole dh_dipole_check(const Molecule& mol, const char* method, bool uks, int nfc, const char* aux_name = nullptr,
                         bool check_total = true) {
  const double h = 1e-3;  // Richardson over h and h / 2
  const bite::Basis basis = load_basis(mol, "def2-svp");
  std::optional<bite::Basis> aux_set;
  if (aux_name != nullptr) aux_set.emplace(load_basis(mol, aux_name));
  const bite::Basis* aux = aux_set ? &*aux_set : nullptr;
  SCF scf(mol, basis, dh_conv(method, uks));
  const std::size_t p = scf.add_perturbation(electric_field(scf, {0, 0, 1}), 0.0);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const DoubleHybridResult x = double_hybrid(scf, r, {.aux_basis = aux, .frozen_core = nfc, .relaxed_density = true});
  REQUIRE(x.D_relaxed[0].rows == r.wfn.nbf);
  // electron count and symmetry
  for (int s = 0; s < 2; ++s) {
    const int ne = s == 0 ? r.wfn.nalpha : r.wfn.nbeta;
    CHECK(std::abs(la::dot(x.D_relaxed[s], scf.overlap()) - ne) < kDhTraceTol);
    CHECK(asymmetry(x.D_relaxed[s]) < 1e-12);
  }
  // single-scale functional: mp2() on the KS reference gives the unscaled correction, scaled by c it is the same density
  if (x.c_os == x.c_ss) {
    const MP2Result m = mp2(scf, r, {.frozen_core = nfc, .relaxed = true, .aux_basis = aux});
    for (int s = 0; s < 2; ++s) {
      Matrix D = r.wfn.D[r.wfn.unrestricted ? s : 0];
      Matrix dm = m.D_relaxed[s];
      la::axpy(dm, -1.0, D);
      la::axpy(D, x.c_os, dm);
      CHECK(max_diff(D, x.D_relaxed[s]) < kDhSameTol);
    }
  }
  DhDipole d;
  d.relaxed = dipole_along_z(mol, basis, x.D_relaxed);
  d.ks = dipole_along_z(mol, basis, {r.wfn.D[0], r.wfn.D[r.wfn.unrestricted ? 1 : 0]});
  auto energy = [&](double f) {
    scf.set_strength(p, f);
    const Result rf = scf.run();
    REQUIRE(rf.converged);
    const DoubleHybridResult y = double_hybrid(scf, rf, {.aux_basis = aux, .frozen_core = nfc});
    return std::array<double, 2>{y.e_total, y.e_scf};
  };
  auto central = [&](double h) {
    const std::array<double, 2> ep = energy(h), em = energy(-h);
    return std::array<double, 2>{-(ep[0] - em[0]) / (2 * h), -(ep[1] - em[1]) / (2 * h)};
  };
  const std::array<double, 2> c1 = central(h), c2 = central(h / 2);
  const double d1 = c1[0], d2 = c2[0];
  d.fd = (4 * d2 - d1) / 3;
  d.fd_scf = (4 * c2[1] - c1[1]) / 3;
  std::printf("dh dipole check %s %s nfc=%d%s%s: relaxed %.10f KS %.10f FD(%g) %.10f FD(%g) %.10f Richardson %.10f "
              "relaxed - Richardson %.2e; SCF part: KS - Richardson %.2e; MP2 part: relaxed - KS - Richardson %.2e\n",
              method, uks ? "UKS" : "RKS", nfc, aux ? " RI " : "", aux ? aux_name : "", d.relaxed, d.ks, h, d1, h / 2, d2, d.fd,
              d.relaxed - d.fd, d.ks - d.fd_scf, (d.relaxed - d.ks) - (d.fd - d.fd_scf));
  CHECK(std::abs((d.relaxed - d.ks) - (d.fd - d.fd_scf)) < kDhDipoleTol);
  if (check_total) CHECK(std::abs(d.relaxed - d.fd) < kDhDipoleTol);
  // the MP2 part must move the dipole by much more than the tolerance, else the test would not test it
  CHECK(std::abs(d.ks - d.fd) > 100 * kDhDipoleTol);
  return d;
}

Molecule acetaldehyde() {  // CH3CHO in the xz plane (no symmetry along z)
  return make_mol({{6, {1.1890, 0.0, -0.3920}},
                   {6, {-0.2340, 0.0, 0.1460}},
                   {8, {-1.2140, 0.0, -0.5640}},
                   {1, {-0.3320, 0.0, 1.2520}},
                   {1, {1.7500, 0.8800, 0.0000}},
                   {1, {1.7500, -0.8800, 0.0000}},
                   {1, {1.1500, 0.0, -1.4800}}});
}

}  // namespace

TEST_CASE("dh: relaxed B2PLYP density dipole is dE/dF (water RKS, OH UKS, frozen core)") {
  dh_dipole_check(water(), "b2plyp", false, 0);
  dh_dipole_check(water(), "b2plyp", false, 1);
  dh_dipole_check(make_mol({{8, {0, 0, 0}}, {1, {0, 0, 0.9697}}}, 0, 2), "b2plyp", true, 1);
}

TEST_CASE("dh: relaxed density of a spin-component-scaled double hybrid and with an RI MP2 part (water)") {
  // c_os != c_ss: weighted P and L. MP2 part only: the SCF part of DSD-PBEP86 on grid 2 misses its own finite field by
  // 1.0e-6 au (D_KS against e_scf, no MP2 involved; measured 2026-12-20, P86), which is not this item's
  dh_dipole_check(water(), "dsd-pbep86", false, 1, nullptr, false);
  dh_dipole_check(water(), "b2plyp", false, 1, "def2-svp-rifit");      // RI-MP2 part (fitted energy and density)
  dh_dipole_check(water(), "dsd-pbep86", false, 1, "def2-svp-rifit", false);
}

TEST_CASE("dh: the coarse XC grid and single precision of the Z-vector leave the relaxed density (CH3CHO RKS, NH2 UKS, RI-JK)") {
  for (const bool uks : {false, true}) {
    // NH2, not OH: the direction of OH's pi hole is free, so two runs need not end in the same density
    const Molecule mol = uks ? make_mol({{7, {0, 0, 0}}, {1, {0, 0.803615, 0.634655}}, {1, {0, -0.803615, 0.634655}}}, 0, 2) : acetaldehyde();
    const bite::Basis basis = load_basis(mol, "def2-svp"), ri = load_basis(mol, "def2-svp-rifit");
    std::vector<Matrix> D, Dks;
    // plain; coarse kernel at the tight residual; both at the residual of the default convergence
    for (const int k : {0, 1, 2}) {
      Options o = dh_conv("b2plyp", uks);
      o.grid_level = 3;
      o.jk = JKMethod::RI;
      if (k > 0) o.xc_coarse_level = 1;
      SCF scf(mol, basis, o);
      scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
      const Result r = scf.run();
      REQUIRE(r.converged);
      Dks.push_back(r.wfn.D[0]);
      if (k == 2) scf.options().ri_mixed_precision = true, scf.options().convergence = {};
      D.push_back(double_hybrid(scf, r, {.aux_basis = &ri, .relaxed_density = true}).D_relaxed[0]);
    }
    MESSAGE("SCF densities ", max_diff(Dks[1], Dks[0]), ", relaxed ", max_diff(D[1], D[0]), " and ", max_diff(D[2], D[0]));
    CHECK(max_diff(D[1], D[0]) < 1e-8);
    CHECK(max_diff(D[2], D[0]) < 2e-6);
  }
}

TEST_CASE("slow-dh: relaxed B2PLYP density dipole is dE/dF (CH3CHO RKS, frozen core 0 and 1)") {
  dh_dipole_check(acetaldehyde(), "b2plyp", false, 0);
  dh_dipole_check(acetaldehyde(), "b2plyp", false, 1);
}

TEST_CASE("dh: relaxed density at the default integral threshold (CH3CHO def2-SVP B2PLYP)") {
  // the Z-vector right-hand side (MP2 Lagrangian) is small: unscaled, the solve at integral_threshold 1e-12 stopped with
  // 'A + B is not positive definite' (def2-TZVP: not converged in 200 iterations). Tolerance fixed before the run.
  const Molecule mol = acetaldehyde();
  const bite::Basis basis = load_basis(mol, "def2-svp");
  std::array<double, 2> mu{};
  for (int k = 0; k < 2; ++k) {
    Options o = dh_options("b2plyp", false, 2);
    o.integral_threshold = k == 0 ? Options{}.integral_threshold : 1e-14;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    DoubleHybridResult x;
    REQUIRE_NOTHROW(x = double_hybrid(scf, r, {.frozen_core = 1, .relaxed_density = true}));
    CHECK(std::abs(la::dot(x.D_relaxed[0], scf.overlap()) + la::dot(x.D_relaxed[1], scf.overlap()) - 24) < kDhTraceTol);
    mu[k] = dipole_along_z(mol, basis, x.D_relaxed);
  }
  CHECK(std::abs(mu[0] - mu[1]) < 1e-6);
}

TEST_CASE("dh: relaxed density at integral_threshold 1e-8 and 1e-10 (water B2PLYP, exact and RI MP2 part)") {
  // z_vector with unit search directions: before, 'not converged in 200 iterations' or 'not positive definite' at these
  // thresholds (seen first in the NoSpherA2 build). Dipole against integral_threshold 1e-14; tolerance (1e-5 au, the SCF
  // itself moves by screening) fixed before the run.
  const Molecule mol = water();
  const bite::Basis basis = load_basis(mol, "def2-svp"), ri = load_basis(mol, "def2-svp-rifit");
  for (const bite::Basis* aux : {static_cast<const bite::Basis*>(nullptr), &ri}) {
    std::array<double, 3> mu{};
    const std::array<double, 3> thr = {1e-14, 1e-10, 1e-8};
    for (int k = 0; k < 3; ++k) {
      Options o = dh_options("b2plyp", false, 2);
      o.integral_threshold = thr[k];
      SCF scf(mol, basis, o);
      const Result r = scf.run();
      REQUIRE(r.converged);
      DoubleHybridResult x;
      REQUIRE_NOTHROW(x = double_hybrid(scf, r, {.aux_basis = aux, .frozen_core = 1, .relaxed_density = true}));
      CHECK(std::abs(la::dot(x.D_relaxed[0], scf.overlap()) + la::dot(x.D_relaxed[1], scf.overlap()) - 10) < kDhTraceTol);
      mu[k] = dipole_along_z(mol, basis, x.D_relaxed);
    }
    CHECK(std::abs(mu[1] - mu[0]) < 1e-5);
    CHECK(std::abs(mu[2] - mu[0]) < 1e-5);
  }
}
