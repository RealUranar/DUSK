#include "dusk/input.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include <bite/basis_io.hpp>
#include <bite/ecp.hpp>

namespace dusk {
namespace {

[[noreturn]] void bad(const std::string& what) { throw std::invalid_argument("Input: " + what); }

bite::Normalization normalization(BasisNormalization n) {
  switch (n) {
    case BasisNormalization::Primitive: return bite::Normalization::Primitive;
    case BasisNormalization::Raw: return bite::Normalization::Raw;
    default: return bite::Normalization::Unit;
  }
}

std::vector<bite::EcpTerm> terms(const std::vector<EcpTerm>& in) {
  std::vector<bite::EcpTerm> out;
  for (const EcpTerm& t : in) out.push_back({t.power, t.exponent, t.coefficient});
  return out;
}

}  // namespace

Molecule molecule(const Input& in) {
  if (in.atomic_numbers.empty()) bad("no atoms");
  if (in.positions.size() != in.atomic_numbers.size())
    bad(std::to_string(in.atomic_numbers.size()) + " atomic numbers but " + std::to_string(in.positions.size()) + " positions");
  Molecule m;
  for (std::size_t i = 0; i < in.atomic_numbers.size(); ++i) {
    const int Z = in.atomic_numbers[i];
    if (Z < 1 || Z > 118) bad("atom " + std::to_string(i) + " has atomic number " + std::to_string(Z));
    for (double x : in.positions[i])
      if (!std::isfinite(x)) bad("atom " + std::to_string(i) + " has a non-finite coordinate");
    m.atoms.push_back({Z, in.positions[i]});
  }
  m.charge = in.charge;
  m.multiplicity = in.multiplicity;
  return m;
}

bite::Basis basis(const Input& in, const BasisInput& b) {
  const std::size_t na = in.atomic_numbers.size();
  if (!b.atoms.empty() && b.atoms.size() != na)
    bad("a per-atom basis has " + std::to_string(b.atoms.size()) + " entries for " + std::to_string(na) + " atoms");
  if (in.positions.size() != na) bad("atomic numbers and positions differ in length");
  std::vector<bite::Shell> shells;
  for (std::size_t a = 0; a < na; ++a) {
    const std::vector<BasisShell>* own = !b.atoms.empty() && !b.atoms[a].empty() ? &b.atoms[a] : nullptr;
    if (!own) {
      const auto it = b.elements.find(in.atomic_numbers[a]);
      if (it == b.elements.end() || it->second.empty())
        bad("no basis shells for atom " + std::to_string(a) + " (Z = " + std::to_string(in.atomic_numbers[a]) + ")");
      own = &it->second;
    }
    for (const BasisShell& s : *own) shells.push_back({s.l, in.positions[a], s.exponents, s.coefficients, s.ncontr, (int)a});
  }
  try {
    return bite::Basis(std::move(shells), bite::Angular::Spherical, normalization(b.normalization));
  } catch (const std::invalid_argument& e) {
    bad(std::string("invalid shell: ") + e.what());
  }
}

SCF make_scf(const Input& in) {
  Molecule mol = molecule(in);
  SCF scf(mol, basis(in, in.basis), in.options);
  if (!in.ecp.empty()) {
    std::vector<bite::EcpCenter> centers;
    for (std::size_t a = 0; a < in.atomic_numbers.size(); ++a) {
      const auto it = in.ecp.find(in.atomic_numbers[a]);
      if (it == in.ecp.end()) continue;
      const ElementEcp& e = it->second;
      bite::EcpCenter c;
      c.position = in.positions[a];
      c.atom = (int)a;
      c.potential.ncore = e.ncore;
      c.potential.lmax = (int)e.semilocal.size();
      c.potential.local = terms(e.local);
      for (const auto& l : e.semilocal) c.potential.semilocal.push_back(terms(l));
      centers.push_back(std::move(c));
    }
    scf.set_ecp(std::move(centers));
  }
  if (!in.aux_basis.empty()) scf.set_aux_basis(basis(in, in.aux_basis));
  if (!in.hessian_aux_basis.empty()) scf.set_hessian_aux_basis(basis(in, in.hessian_aux_basis)), scf.options().hessian_df = true;
  if (!in.guess_basis.empty()) scf.set_guess_basis(basis(in, in.guess_basis));
  if (in.start) scf.set_guess(*in.start);
  for (const InputTerm& t : in.perturbations) {
    if (!t.term) bad("a perturbation without a term");
    scf.add_perturbation(t.term, t.strength);
  }
  return scf;
}

}  // namespace dusk
