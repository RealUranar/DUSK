#include "guess/sad.hpp"

#include <array>
#include <map>
#include <stdexcept>

#include "core/linalg.hpp"
#include "integrals/jk.hpp"

namespace molscf {
namespace {

// electrons per subshell, indexed [l][n - l - 1]
std::array<std::vector<int>, 3> aufbau(int Z) {
  if (Z < 1 || Z > 36) throw std::invalid_argument("SAD: occupations are tabulated for Z = 1..36 only");
  static constexpr int order[][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {4, 0}, {3, 2}, {4, 1}};
  std::array<std::vector<int>, 3> occ;
  int left = Z;
  for (auto [n, l] : order) {
    (void)n;
    const int e = std::min(left, 2 * (2 * l + 1));
    if (e == 0) break;
    occ[l].push_back(e);
    left -= e;
  }
  if (Z == 24 || Z == 29) --occ[0].back(), ++occ[2].back();  // 3d5 4s1, 3d10 4s1
  return occ;
}

// Spin-polarised (Hund: alpha first), spherically averaged atomic SCF with fixed subshell occupations.
Matrix atomic_density(const gtoint::Basis& ab, const gtoint::PointCharge& nucleus, const Options& opt) {
  const std::size_t n = ab.nbf();
  const auto occ = aufbau((int)nucleus.charge);
  const auto one = one_electron(ab, std::span(&nucleus, 1), opt);
  Matrix H = one.T;
  la::axpy(H, 1.0, one.V);
  Options atom_opt = opt;
  atom_opt.jk = JKMethod::Direct;  // one-atom problem: fitting or storing integrals buys nothing
  auto jk = make_jk(ab, nullptr, atom_opt);

  // radial functions of each l: first AO index of (shell, contraction); AO of magnetic component m is base + m
  std::array<std::vector<std::size_t>, 3> base;
  for (std::size_t i = 0; i < ab.nshell(); ++i) {
    const auto sh = ab.shell(i);
    if (sh.l > 2) continue;
    for (int k = 0; k < sh.ncontr; ++k) base[sh.l].push_back(sh.offset + k * sh.nfunc_per_contr);
  }
  std::array<Matrix, 3> Xl;
  std::array<Matrix, 3> Sl;
  for (int l = 0; l < 3; ++l) {
    if (occ[l].empty()) continue;
    const std::size_t nl = base[l].size();
    Sl[l] = Matrix(nl, nl);
    for (std::size_t a = 0; a < nl; ++a)
      for (std::size_t b = 0; b < nl; ++b) Sl[l](a, b) = one.S(base[l][a], base[l][b]);
    Xl[l] = la::orthogonalizer(Sl[l], opt.linear_dependence);
  }

  auto new_density = [&](const std::vector<Matrix>& F) {
    std::vector<Matrix> D(2, Matrix(n, n));
    for (int s = 0; s < 2; ++s)
      for (int l = 0; l < 3; ++l) {
        if (occ[l].empty()) continue;
        const int nm = 2 * l + 1;
        const std::size_t nl = base[l].size();
        Matrix Fl(nl, nl);  // m-average: the density is spherical, so this only removes noise
        for (std::size_t a = 0; a < nl; ++a)
          for (std::size_t b = 0; b < nl; ++b)
            for (int m = 0; m < nm; ++m) Fl(a, b) += F[s](base[l][a] + m, base[l][b] + m) / nm;
        std::vector<double> eps;
        Matrix C;
        la::solve_fock(Fl, Xl[l], eps, C);
        if (occ[l].size() > C.cols) throw std::runtime_error("SAD: basis too small for the atomic configuration");
        for (std::size_t o = 0; o < occ[l].size(); ++o) {
          const int na = std::min(occ[l][o], nm), ne = s == 0 ? na : occ[l][o] - na;
          for (std::size_t a = 0; a < nl; ++a)
            for (std::size_t b = 0; b < nl; ++b)
              for (int m = 0; m < nm; ++m) D[s](base[l][a] + m, base[l][b] + m) += double(ne) / nm * C(a, o) * C(b, o);
        }
      }
    return D;
  };

  std::vector<Matrix> D = new_density({H, H});
  for (int it = 0; it < 100; ++it) {
    std::vector<Matrix> J, K;
    jk->build(D, &J, &K);
    std::vector<Matrix> F(2, H);
    for (int s = 0; s < 2; ++s) la::axpy(F[s], 1.0, J[0]), la::axpy(F[s], 1.0, J[1]), la::axpy(F[s], -1.0, K[s]);
    std::vector<Matrix> Dn = new_density(F);
    double delta = 0;
    for (int s = 0; s < 2; ++s) {
      la::axpy(Dn[s], -1.0, D[s]);
      delta = std::max(delta, la::maxabs(Dn[s]));
      la::axpy(D[s], 0.5, Dn[s]);  // damping 0.5
    }
    if (delta < 1e-6) break;
  }
  Matrix Dt = D[0];
  la::axpy(Dt, 1.0, D[1]);
  return Dt;
}

}  // namespace

Matrix sad_density(const Molecule& mol, const gtoint::Basis& basis, const Options& opt) {
  if (basis.angular() != gtoint::Angular::Spherical) throw std::invalid_argument("SAD needs a spherical basis");
  Matrix D(basis.nbf(), basis.nbf());
  std::map<int, Matrix> cache;
  for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
    std::vector<gtoint::Shell> shells;
    std::size_t first = 0, count = 0;
    for (std::size_t i = 0; i < basis.nshell(); ++i)
      if (basis.input_shells()[i].atom == (int)a) {
        if (shells.empty()) first = basis.offset(i);
        shells.push_back(basis.input_shells()[i]);
        count += basis.shell(i).nfunc;
      }
    if (shells.empty()) throw std::runtime_error("SAD: basis shells carry no atom index");
    const int Z = mol.atoms[a].Z;
    auto it = cache.find(Z);
    if (it == cache.end()) {
      const gtoint::Basis ab(shells, basis.angular(), basis.normalization());
      it = cache.emplace(Z, atomic_density(ab, {double(Z), mol.atoms[a].position}, opt)).first;
    }
    for (std::size_t i = 0; i < count; ++i)
      for (std::size_t j = 0; j < count; ++j) D(first + i, first + j) = it->second(i, j);
  }
  return D;
}

}  // namespace molscf
