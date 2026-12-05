// Diffuse bases with near-linear dependence against pyscf with the same canonical orthogonalisation (issue #18,
// HANDOVER "Open work" item 6): the eigenvectors of S below Options::linear_dependence dropped, RHF, exact integrals.
// References: tools/gen_lindep_refs.py refs -> tests/ref/lindep_pyscf.inc; basis files data/basis/aug-cc-pvtz.gbs and
// def2-qzvppd.gbs (tools/gen_lindep_refs.py gbs, read by both programs).
#include <cmath>
#include <numbers>
#include <string>

#include "doctest.h"

#include "common.hpp"

using namespace dusk;
using namespace testing_dusk;

namespace {

struct LindepRef {
  const char* molecule;
  const char* basis;
  double threshold;
  std::size_t nbf, nmo;
  double energy;
};
const LindepRef kRefs[] = {
#include "ref/lindep_pyscf.inc"
};

Molecule molecule(const std::string& name) {
  if (name == "ethylene")
    return make_mol({{6, {0, 0, 0.6695}}, {6, {0, 0, -0.6695}}, {1, {0, 0.9289, 1.2321}}, {1, {0, -0.9289, 1.2321}},
                     {1, {0, 0.9289, -1.2321}}, {1, {0, -0.9289, -1.2321}}});
  const double R = 1.397, RH = 2.481, pi = std::numbers::pi;
  std::vector<std::pair<int, std::array<double, 3>>> a;
  for (int k = 0; k < 6; ++k) a.push_back({6, {R * std::cos(pi * k / 3), R * std::sin(pi * k / 3), 0}});
  for (int k = 0; k < 6; ++k) a.push_back({1, {RH * std::cos(pi * k / 3), RH * std::sin(pi * k / 3), 0}});
  return make_mol(a);
}

void check(const char* molecule_name, const char* basis_name) {
  for (const LindepRef& ref : kRefs) {
    if (std::string(ref.molecule) != molecule_name || std::string(ref.basis) != basis_name) continue;
    const Molecule mol = molecule(ref.molecule);
    Options o = tight();
    o.linear_dependence = ref.threshold;
    // Auto stores the integrals: in memory for ethylene (4.4 GB), spilled to the working directory beyond memory_mb (30 GB
    // for benzene/aug-cc-pVTZ)
    if (ref.nbf > 300) o.jk = JKMethod::Direct;
    SCF scf(mol, load_basis(mol, ref.basis), o);
    const Result r = scf.run();
    MESSAGE("LINDEP | ", std::string(ref.molecule), " ", std::string(ref.basis), " | threshold ", ref.threshold, " | nmo ", r.wfn.nmo, " of ",
            r.wfn.nbf, " | smallest kept ", r.smallest_overlap_eigenvalue, " | iterations ", r.iterations, " | E - E(pyscf) ",
            r.energy - ref.energy);
    CAPTURE(ref.molecule);
    CAPTURE(ref.basis);
    CAPTURE(ref.threshold);
    REQUIRE(r.converged);
    CHECK(r.wfn.nbf == ref.nbf);
    CHECK(r.wfn.nmo == ref.nmo);
    if (ref.threshold < 1e-6) CHECK(r.near_linear_dependence);  // the density criteria in the orthonormal basis
    CHECK(std::abs(r.energy - ref.energy) < 1e-8);
  }
}

}  // namespace

TEST_CASE("lindep: ethylene/def2-QZVPPD (smallest overlap eigenvalue 2.3e-7) at thresholds 1e-7 and 1e-6 against pyscf") {
  check("ethylene", "def2-qzvppd");
}

TEST_CASE("slow-lindep: benzene/aug-cc-pVTZ (3.4e-7) at 1e-7 and 1e-6, benzene/def2-QZVPPD (1.9e-9) at 1e-7, against pyscf") {
  check("benzene", "aug-cc-pvtz");
  check("benzene", "def2-qzvppd");
}
