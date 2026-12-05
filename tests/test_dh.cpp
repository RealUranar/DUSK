// Double hybrids (dusk::double_hybrid, src/dft/xc.cpp dh_table): parameters, refusals, and the energies against pyscf
// (matched converged grids) and ORCA 6.1.1 (tools/gen_dh_refs.py, tests/ref/dh_refs.inc).
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "dft/xc.hpp"
#include "dusk/d4.hpp"
#include "dusk/df_corr.hpp"
#include "dusk/mp2.hpp"
#include "dusk/response.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

// tolerances fixed before the references were computed (2026-12-04). pyscf: grids matched (both converged: DUSK level 5
// with 400 radial points, pyscf (400, 1454) unpruned), SCF part 1e-6 Eh, unscaled MP2 parts 1e-8 Eh. ORCA: its own
// grid (DefGrid3, AngularGrid 7, IntAcc 8), total 2e-5 Eh as in docs/crosscheck.md, scaled MP2 part 1e-6 Eh, D4 1e-7 Eh.
constexpr double kPyscfScf = 1e-6, kPyscfMp2 = 1e-8;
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
  CHECK_THROWS_AS(mp2(scf, r, {.frozen_core = 1, .relaxed = true}), std::invalid_argument);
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
