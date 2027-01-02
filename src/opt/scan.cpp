// Relaxed scans along one internal coordinate (dusk/scan.hpp): minimisations with OptOptions::hold, one after the other.
#include "dusk/scan.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <stdexcept>

#include "dusk/ecp.hpp"
#include "opt/internals.hpp"
#include "opt/warm_start.hpp"

namespace dusk {

RelaxedScan relaxed_scan(const Molecule& start, const EnergyGradientFunction& f, const RelaxedScanOptions& so) {
  if (so.points < 2 || !(so.from != so.to) || !std::isfinite(so.from) || !std::isfinite(so.to))
    throw std::invalid_argument("relaxed_scan: at least 2 points between two different values");
  std::vector<int> Z;
  std::vector<double> x;
  for (const auto& a : start.atoms) Z.push_back(a.Z), x.insert(x.end(), a.position.begin(), a.position.end());
  const opt::Ic ic = opt::coordinate(so.atoms, x);
  for (double v : {so.from, so.to})
    if ((ic.type == opt::IcType::Bond && !(v > 0)) || (ic.type == opt::IcType::Angle && !(v > 0.087 && v < 3.054)))
      throw std::invalid_argument("relaxed_scan: a bond length must be positive, an angle between 5 and 175 degrees");
  RelaxedScan res;
  if (!so.relax) {
    const std::vector<double> x0 = x;
    // the bonds that keep their lengths where with_value has no part to move as a whole
    std::vector<opt::Ic> kept{ic};
    for (const opt::Ic& b : opt::build_internals(Z, x0))
      if (b.type == opt::IcType::Bond && opt::bonded(Z, x0, b.a, b.b) && !(ic.type == opt::IcType::Bond && ((b.a == ic.a && b.b == ic.b) || (b.a == ic.b && b.b == ic.a)))) kept.push_back(b);
    // between two molecules the one of the last atom moves, or that of the first, if this leaves both as they are
    opt::Ic turn = ic;
    std::vector<char> moves;
    const std::vector<int> molecule = opt::molecules(Z, x0);
    std::vector<int> a = so.atoms;
    for (int side = 0; side < 2 && moves.empty(); ++side, std::reverse(a.begin(), a.end())) {
      const auto in = [&](std::size_t k) { return molecule[(std::size_t)a[k]] == molecule[(std::size_t)a.back()]; };
      if (in(0) || (a.size() == 3 && in(1)) || (a.size() == 4 && in(1) && in(2))) continue;
      turn = opt::coordinate(a, x0);
      for (int m : molecule) moves.push_back(m == molecule[(std::size_t)a.back()]);
    }
    const auto at = [&](double value) {
      std::vector<double> y = opt::with_value(turn, value, Z, x0, moves);
      std::vector<double> row(y.size());
      for (int it = 0; it < 5000; ++it) {  // one condition after the other, each by the shortest step
        double most = 0;
        for (const opt::Ic& c : kept) {
          const double d = opt::ic_difference(c, &c == &kept[0] ? value : opt::ic_value(c, x0), opt::ic_value(c, y));
          most = std::max(most, std::abs(d));
          std::fill(row.begin(), row.end(), 0.0);
          opt::ic_derivative(c, y, row.data());
          const double n2 = std::inner_product(row.begin(), row.end(), row.begin(), 0.0);
          for (std::size_t i = 0; i < y.size(); ++i) y[i] += d / n2 * row[i];
        }
        if (most < 1e-10) return y;
      }
      throw std::runtime_error("relaxed_scan: without relaxation the bond lengths cannot be kept at every value");
    };
    const auto placed = [&](const std::vector<double>& y) {
      Molecule m = start;
      for (std::size_t i = 0; i < y.size(); ++i) m.atoms[i / 3].position[i % 3] = y[i];
      return m;
    };
    for (int k = 0; k < so.points; ++k) {
      const double value = so.from + (so.to - so.from) * k / (so.points - 1), h = 1e-4;
      RelaxedPoint p{value, placed(at(value)), 0.0, 0.0, true, 1};
      const EnergyGradient e = f(p.molecule);
      p.energy = e.energy;
      if (so.optimization.on_step) {
        OptStep st;
        st.molecule = p.molecule, st.energy = e.energy, st.gradient = e.gradient;
        so.optimization.on_step(st);
      }
      const std::vector<double> up = at(value + h), down = at(value - h);
      for (std::size_t i = 0; i < up.size(); ++i) p.force += e.gradient.a[i] * (up[i] - down[i]) / (2 * h);
      res.points.push_back(std::move(p)), ++res.evaluations;
    }
    res.converged = true;
    return res;
  }
  const auto point = [&](int k) {
    const double value = so.from + (so.to - so.from) * k / (so.points - 1);
    x = opt::with_value(ic, value, Z, std::move(x));
    Molecule m = start;
    for (std::size_t i = 0; i < Z.size(); ++i)
      for (std::size_t c = 0; c < 3; ++c) m.atoms[i].position[c] = x[3 * i + c];
    OptOptions oo = so.optimization;
    oo.hold = so.atoms;
    if (k != 0) oo.hessian = Matrix();  // one given belongs to the start
    const OptResult o = optimize(m, f, oo);
    RelaxedPoint p{value, o.molecule, o.energy, 0.0, o.converged, o.evaluations};
    x.clear();
    for (const auto& a : o.molecule.atoms) x.insert(x.end(), a.position.begin(), a.position.end());
    // at the minimum of all else g = force * d value / d x
    std::vector<double> b(x.size(), 0.0);
    opt::ic_derivative(ic, x, b.data());
    double gb = 0, bb = 0;
    for (std::size_t i = 0; i < b.size(); ++i) gb += o.gradient.a[i] * b[i], bb += b[i] * b[i];
    p.force = gb / bb;
    res.evaluations += o.evaluations;
    return p;
  };
  for (int k = 0; k < so.points; ++k) res.points.push_back(point(k));
  for (int k = so.points - 2; so.back && k >= 0; --k) {
    RelaxedPoint p = point(k);
    if (p.converged && (p.energy < res.points[(std::size_t)k].energy || !res.points[(std::size_t)k].converged)) res.points[(std::size_t)k] = std::move(p);
  }
  res.converged = true;
  for (const RelaxedPoint& p : res.points) res.converged = res.converged && p.converged;
  return res;
}

RelaxedScan relaxed_scan_scf(const Molecule& start, const SCFFactory& make, const RelaxedScanOptions& so, const EnergyGradientFunction& add) {
  if (!make) throw std::invalid_argument("relaxed_scan_scf: no SCF factory");
  std::optional<Wavefunction> prev;
  return relaxed_scan(start, [&](const Molecule& m) { return opt::evaluate_scf(m, make, prev, so.optimization.grid_response, add); }, so);
}

RelaxedScan relaxed_scan(const Molecule& start, const std::string& basis, const Options& o, const RelaxedScanOptions& so) {
  Molecule m0 = start;
  m0.ncore.clear();  // set_ecp sets it again
  return relaxed_scan_scf(m0, [&](const Molecule& m) {
    SCF scf(m, load_basis(m, basis), o);
    std::vector<bite::EcpCenter> ecp = load_ecp(m, basis);
    if (!ecp.empty()) scf.set_ecp(std::move(ecp));
    return scf;
  }, so);
}

}  // namespace dusk
