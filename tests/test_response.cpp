// Linear-response products (dusk/response.hpp, issue #40). References: tests/ref/response_pyscf.inc from
// tools/gen_response_refs.py (pyscf 2.15.1). Only quantities that do not depend on the AO order or the MO phases are
// compared: traces tr(Y^T M[X]) with X, Y made of one-electron integrals, and TDA / RPA excitation energies of the
// full A and B matrices built column by column from the products. Tolerances were fixed before the numbers were seen.
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "doctest.h"

#include "common.hpp"
#include "core/linalg.hpp"
#include "dft/xc.hpp"
#include "dusk/response.hpp"
#include "integrals/jk.hpp"
#include "scf/fock.hpp"

namespace {

#include "ref/response_pyscf.inc"

using namespace dusk;

Matrix mul(const Matrix& A, const Matrix& B) { return la::gemm(A, false, B, false); }
Matrix transpose(const Matrix& A) {
  Matrix t(A.cols, A.rows);
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < A.cols; ++j) t(j, i) = A(i, j);
  return t;
}
Matrix antisymmetric_part(const Matrix& A) {
  Matrix t = transpose(A);
  for (std::size_t i = 0; i < A.a.size(); ++i) t.a[i] = 0.5 * (A.a[i] - t.a[i]);
  return t;
}
double max_diff(const Matrix& A, const Matrix& B, double sign = 1) {
  double m = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) m = std::max(m, std::abs(A.a[i] - sign * B.a[i]));
  return m;
}

// X = S^-1 T S^-1 V S^-1 (non-symmetric, a density), Y = T S^-1 V (non-symmetric, a Fock-like matrix): the generator's
struct Probe {
  Matrix X, Y;
};
Probe probe(const Molecule& mol, const bite::Basis& basis) {
  std::vector<bite::PointCharge> nuclei;
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) nuclei.push_back({mol.z_eff(i), mol.atoms[i].position});
  const OneElectron oe = one_electron(basis, nuclei, testing_dusk::tight());
  std::vector<double> w;
  const Matrix U = la::eigh(oe.S, w);
  Matrix Uw = U;
  for (std::size_t i = 0; i < U.rows; ++i)
    for (std::size_t k = 0; k < U.cols; ++k) Uw(i, k) /= w[k];
  const Matrix Si = la::gemm(Uw, false, U, true);
  return {mul(mul(mul(mul(Si, oe.T), Si), oe.V), Si), mul(mul(oe.T, Si), oe.V)};
}

ResponseProducts products(SCF& scf, const Result& r, const std::vector<Matrix>& trial, ResponseSpin spin) {
  return response_products(scf, r, std::span<const Matrix>(trial), spin);
}

}  // namespace

TEST_CASE("response: J and K of a non-symmetric density against pyscf (direct, stored, RI, wB97X)") {
  const Molecule mol = testing_dusk::water();
  const auto basis = load_basis(mol, "def2-svp");
  const Probe p = probe(mol, basis);
  REQUIRE(la::maxabs(antisymmetric_part(p.X)) > 1e-3);
  // relative to the reference trace; the antisymmetric part relative to the whole K trace (its scale)
  auto rel = [](double v, double ref, double scale) { return std::abs(v - ref) / std::abs(scale); };
  for (JKMethod m : {JKMethod::Direct, JKMethod::Stored, JKMethod::RI}) {
    Options o = testing_dusk::tight();
    o.jk = m;
    SCF scf(mol, basis, o);
    if (m == JKMethod::RI) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const bool ri = m == JKMethod::RI;
    const double tol = ri ? 1e-9 : 1e-10;
    const auto P = products(scf, r, {p.X}, ResponseSpin::Singlet);
    const double j = 0.5 * la::dot(p.Y, P.J[0]), k = la::dot(p.Y, P.K[0]), ka = la::dot(p.Y, antisymmetric_part(P.K[0]));
    const double jr = ri ? kResponseJK.j_ri : kResponseJK.j, kr = ri ? kResponseJK.k_ri : kResponseJK.k,
                 kar = ri ? kResponseJK.k_ri_antisymmetric : kResponseJK.k_antisymmetric;
    CAPTURE((int)m);
    MESSAGE("jk " << (int)m << ": J " << rel(j, jr, jr) << ", K " << rel(k, kr, kr) << ", K antisymmetric " << rel(ka, kar, kr)
                  << " (relative); K antisymmetric / K trace " << kar / kr);
    CHECK(rel(j, jr, jr) < tol);
    CHECK(rel(k, kr, kr) < tol);
    CHECK(rel(ka, kar, kr) < tol);
    CHECK(la::maxabs(P.fxc[0]) == 0);
    // K[X^T] = K[X]^T, J of the symmetric part only
    const auto Pt = products(scf, r, {transpose(p.X)}, ResponseSpin::Singlet);
    CHECK(max_diff(Pt.K[0], transpose(P.K[0])) <= 1e-12 * la::maxabs(P.K[0]));
    CHECK(max_diff(Pt.J[0], P.J[0]) <= 1e-12 * la::maxabs(P.J[0]));
  }
  // range-separated hybrid: ax K + bx K(erfc) against pyscf's hyb K + (alpha - hyb) K_lr
  Options o = testing_dusk::tight();
  o.method = "wb97x";
  o.jk = JKMethod::Direct;
  SCF scf(mol, basis, o);
  const Result r = scf.run();
  REQUIRE(r.converged);
  const auto P = products(scf, r, {p.X}, ResponseSpin::Singlet);
  const double k = la::dot(p.Y, P.K[0]);
  MESSAGE("wB97X K: " << rel(k, kResponseJK.k_wb97x, kResponseJK.k_wb97x) << " relative");
  CHECK(rel(k, kResponseJK.k_wb97x, kResponseJK.k_wb97x) < 1e-10);
}

TEST_CASE("response: Singlet, Triplet and Unrestricted agree, LDA to meta-GGA") {
  const Molecule mol = testing_dusk::water();
  const auto basis = load_basis(mol, "def2-svp");
  const Probe p = probe(mol, basis);
  Matrix mX = p.X;
  for (double& v : mX.a) v = -v;
  for (const char* method : {"hf", "lda_x,lda_c_vwn", "pbe", "b3lyp", "wb97x", "tpss"}) {
    CAPTURE(std::string(method));
    Options o = testing_dusk::tight();
    o.method = method;
    o.grid_level = 3;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    const auto S = products(scf, r, {p.X}, ResponseSpin::Singlet), T = products(scf, r, {p.X}, ResponseSpin::Triplet);
    const auto U = products(scf, r, {p.X, p.X, p.X, mX}, ResponseSpin::Unrestricted);
    // analytic kernels and J/K: rounding only; meta-GGA: two central differences, restricted and spin-polarised libxc
    const double tol = std::string(method) == "tpss" ? 1e-7 : 1e-10;
    auto close = [&](const Matrix& a, const Matrix& b, double sign = 1) {
      const double scale = std::max(la::maxabs(a), la::maxabs(b));
      return max_diff(a, b, sign) <= tol * std::max(scale, 1e-300);
    };
    CHECK(close(S.J[0], U.J[0]));
    CHECK(close(S.J[0], U.J[1]));
    CHECK(la::maxabs(T.J[0]) == 0);
    CHECK(la::maxabs(U.J[2]) <= 1e-12 * la::maxabs(S.J[0]));
    CHECK(close(S.K[0], U.K[0]));
    CHECK(close(S.K[0], T.K[0]));
    CHECK(close(U.K[3], S.K[0], -1));
    CHECK(close(S.fxc[0], U.fxc[0]));
    CHECK(close(S.fxc[0], U.fxc[1]));
    CHECK(close(T.fxc[0], U.fxc[2]));
    CHECK(close(T.fxc[0], U.fxc[3], -1));
    if (std::string(method) != "hf") {
      CHECK(la::maxabs(S.fxc[0]) > 0);
      CHECK(max_diff(S.fxc[0], T.fxc[0]) > 1e-3 * la::maxabs(S.fxc[0]));  // the triplet kernel is another one
    }
  }
}

TEST_CASE("response: the products are the derivative of DUSK's own Fock matrix") {
  // central difference of FockModel::build (the SCF's Fock matrices) at D +- h dD for a symmetric dD, against
  // J - K + fxc; independent of pyscf and of the grid. Fixed beforehand: 1e-6 of max |dF| (h = 1e-4, O(h^2)).
  const double h = 1e-4;
  for (const bool open : {false, true}) {
    const Molecule mol = open ? testing_dusk::methyl() : testing_dusk::water();
    const auto basis = load_basis(mol, "def2-svp");
    const Probe p = probe(mol, basis);
    Matrix Xs = p.X, Xb = p.X;
    for (std::size_t i = 0; i < Xs.rows; ++i)
      for (std::size_t j = 0; j < Xs.cols; ++j) Xs(i, j) = 0.5 * (p.X(i, j) + p.X(j, i)), Xb(i, j) = 0.3 * Xs(i, j) * (i == j ? 2 : 1);
    const double sx = 1 / la::maxabs(Xs);
    for (double& v : Xs.a) v *= sx;
    for (double& v : Xb.a) v *= sx;
    for (const char* method : {"hf", "pbe", "b3lyp", "wb97x", "tpss"}) {
      CAPTURE(std::string(method));
      CAPTURE(open);
      Options o = testing_dusk::tight(open);
      o.method = method;
      o.grid_level = 3;
      SCF scf(mol, basis, o);
      const Result r = scf.run();
      REQUIRE(r.converged);
      const std::vector<Term> none;
      // fd(model reference, densities as the model holds them, change per spin) -> dF per spin
      auto fd = [&](bool uhf, const std::vector<Matrix>& D, const std::vector<Matrix>& dD) {
        Options mo = o;
        mo.reference = uhf ? Reference::Unrestricted : Reference::Restricted;
        FockModel fm(mol, basis, nullptr, mo, scf.core_hamiltonian(), none, uhf);
        std::vector<Matrix> Dp = D, Dm = D, Fp, Fm;
        for (std::size_t s = 0; s < D.size(); ++s) la::axpy(Dp[s], h, dD[s]), la::axpy(Dm[s], -h, dD[s]);
        fm.build(Dp, true, Fp, nullptr, false);
        fm.build(Dm, true, Fm, nullptr, false);
        for (std::size_t s = 0; s < D.size(); ++s) {
          la::axpy(Fp[s], -1.0, Fm[s]);
          for (double& v : Fp[s].a) v /= 2 * h;
        }
        return Fp;
      };
      auto dF = [](const ResponseProducts& P, std::size_t t) {
        Matrix f = P.J[t];
        la::axpy(f, -1.0, P.K[t]);
        la::axpy(f, 1.0, P.fxc[t]);
        return f;
      };
      auto check = [](const Matrix& a, const Matrix& b, const char* what) {
        const double e = max_diff(a, b) / la::maxabs(b);
        MESSAGE(std::string(what) << ": " << e);
        CHECK(e < 1e-6);
      };
      if (!open) {
        const Matrix& Da = r.wfn.D[0];
        check(dF(products(scf, r, {Xs}, ResponseSpin::Singlet), 0), fd(false, {Da}, {Xs})[0], "singlet");
        Matrix mXs = Xs;
        for (double& v : mXs.a) v = -v;
        // triplet: the alpha change of an unrestricted model at (Da + h X, Da - h X)
        check(dF(products(scf, r, {Xs}, ResponseSpin::Triplet), 0), fd(true, {Da, Da}, {Xs, mXs})[0], "triplet");
      } else {
        const auto P = products(scf, r, {Xs, Xb}, ResponseSpin::Unrestricted);
        const auto F = fd(true, {r.wfn.D[0], r.wfn.D[1]}, {Xs, Xb});
        check(dF(P, 0), F[0], "unrestricted alpha");
        check(dF(P, 1), F[1], "unrestricted beta");
      }
    }
  }
}

TEST_CASE("response: host J/K builder, refusals") {
  const Molecule mol = testing_dusk::water();
  const auto basis = load_basis(mol, "def2-svp");
  const Probe p = probe(mol, basis);
  Matrix Xs = p.X;
  for (std::size_t i = 0; i < Xs.rows; ++i)
    for (std::size_t j = 0; j < Xs.cols; ++j) Xs(i, j) = 0.5 * (p.X(i, j) + p.X(j, i));
  Options o = testing_dusk::tight();
  o.jk = JKMethod::Direct;
  SCF plain(mol, basis, o);
  const Result r0 = plain.run();
  SCF hooked(mol, basis, o);
  std::shared_ptr<JKBuilder> jk = make_jk(basis, nullptr, o);
  hooked.set_jk_builder([jk](const Matrix* D, int nd, Matrix* J, Matrix* K) {
    std::vector<Matrix> d(D, D + nd), j, k;
    jk->build(d, &j, K ? &k : nullptr);
    for (int s = 0; s < nd; ++s) {
      J[s] = j[s];
      if (K) K[s] = k[s];
    }
  });
  const Result r1 = hooked.run();
  REQUIRE(r0.converged);
  REQUIRE(r1.converged);
  // five symmetric trials: the host gets them two at a time
  const std::vector<Matrix> five(5, Xs);
  const auto A = products(plain, r0, five, ResponseSpin::Singlet), B = products(hooked, r1, five, ResponseSpin::Singlet);
  for (int t = 0; t < 5; ++t) {
    CHECK(max_diff(A.J[t], B.J[t]) <= 1e-9 * la::maxabs(A.J[t]));
    CHECK(max_diff(A.K[t], B.K[t]) <= 1e-9 * la::maxabs(A.K[t]));
  }
  CHECK_THROWS_AS(products(hooked, r1, {p.X}, ResponseSpin::Singlet), std::invalid_argument);  // antisymmetric K
  // symmetric up to rounding (2e-15 relative, below the 1e-12 of la::nearly_symmetric): taken as symmetric
  const Matrix Xa = antisymmetric_part(p.X);
  Matrix near = Xs;
  for (std::size_t i = 0; i < near.a.size(); ++i) near.a[i] += 1e-15 * la::maxabs(Xs) / la::maxabs(Xa) * Xa.a[i];
  REQUIRE(max_diff(near, transpose(near)) > 0);
  ResponseProducts Pn;
  CHECK_NOTHROW(Pn = products(hooked, r1, {near}, ResponseSpin::Singlet));
  CHECK(max_diff(Pn.K[0], B.K[0]) <= 1e-12 * la::maxabs(B.K[0]));
  CHECK_THROWS_AS(products(plain, r1, {Xs}, ResponseSpin::Singlet), std::invalid_argument);    // another object's Result
  CHECK_THROWS_AS(products(plain, r0, {Xs}, ResponseSpin::Unrestricted), std::invalid_argument);  // odd count
  CHECK_THROWS_AS(products(plain, r0, {Matrix(3, 3)}, ResponseSpin::Singlet), std::invalid_argument);
  Options u = testing_dusk::tight(true);
  SCF uscf(mol, basis, u);
  const Result ru = uscf.run();
  CHECK_THROWS_AS(products(uscf, ru, {Xs}, ResponseSpin::Triplet), std::invalid_argument);
  // pure functional with a host builder: J only, so non-symmetric trials are fine
  Options g = o;
  g.method = "pbe";
  g.grid_level = 2;
  hooked.options() = g;
  const Result rg = hooked.run();
  CHECK_NOTHROW(products(hooked, rg, {p.X}, ResponseSpin::Singlet));
  // non-symmetric RI-K needs the whole fitted tensor twice (16 nbf^2 naux bytes, 1 MB here): refused at memory_mb = 1,
  // while the symmetric part (B in core, 0.5 MB) still works
  Options ri = o;
  ri.jk = JKMethod::RI;
  ri.memory_mb = 1;
  ri.threads = 1;
  SCF rscf(mol, basis, ri);
  rscf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
  const Result rr = rscf.run();
  CHECK_NOTHROW(products(rscf, rr, {Xs}, ResponseSpin::Singlet));
  CHECK_NOTHROW(products(rscf, rr, {near}, ResponseSpin::Singlet));
  CHECK_THROWS_AS(products(rscf, rr, {p.X}, ResponseSpin::Singlet), std::invalid_argument);
}

TEST_CASE("response: RI with many trials equals one trial at a time (K split into the builder's density count)") {
  const Molecule mol = testing_dusk::water();
  const auto basis = load_basis(mol, "def2-svp");
  const Probe p = probe(mol, basis);
  // distinct trials: symmetric, non-symmetric and transposed mixtures
  std::vector<Matrix> trial;
  for (int t = 0; t < 6; ++t) {
    Matrix X = t % 3 == 2 ? transpose(p.X) : p.X;
    for (double& v : X.a) v *= 1.0 + 0.5 * t;
    if (t % 3 == 1) X = la::gemm(X, false, p.X, true);  // X p.X^T, non-symmetric too
    if (t == 3) X = la::gemm(p.X, false, p.X, true);    // symmetric
    trial.push_back(X);
  }
  for (bool unrestricted : {false, true}) {
    Options o = testing_dusk::tight(unrestricted);
    o.jk = JKMethod::RI;
    o.method = "b3lyp";
    o.grid_level = 2;
    SCF scf(mol, basis, o);
    scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const ResponseSpin spin = unrestricted ? ResponseSpin::Unrestricted : ResponseSpin::Singlet;
    const std::size_t per = unrestricted ? 2 : 1;
    const auto all = products(scf, r, trial, spin);
    for (std::size_t t = 0; t < trial.size(); t += per) {
      const std::vector<Matrix> one(trial.begin() + t, trial.begin() + t + per);
      const auto P = products(scf, r, one, spin);
      for (std::size_t s = 0; s < per; ++s) {
        CAPTURE(unrestricted);
        CAPTURE(t + s);
        CHECK(max_diff(all.J[t + s], P.J[s]) <= 1e-12 * la::maxabs(P.J[s]));
        CHECK(max_diff(all.K[t + s], P.K[s]) <= 1e-12 * la::maxabs(P.K[s]));
        CHECK(max_diff(all.fxc[t + s], P.fxc[s]) <= 1e-12 * la::maxabs(P.fxc[s]));
      }
    }
  }
}

namespace {

// Lowest TDA and RPA excitation energies from A + B and A - B built with one product per occupied-virtual pair:
// (A + B)_{ia,jb} = d_ij d_ab (e_a - e_i) + c_i^T dF[c_j c_b^T + c_b c_j^T] c_a, (A - B) with c_j c_b^T - c_b c_j^T.
// spin: Singlet / Triplet (restricted) or Unrestricted (alpha pairs, then beta pairs).
struct Spectra {
  std::vector<double> tda, rpa;
  double asymmetry = 0;  ///< max |M - M^T| / max |M| of A + B and A - B before symmetrisation
};
Spectra spectra(SCF& scf, const Result& r, ResponseSpin spin) {
  const Wavefunction& w = r.wfn;
  const bool unr = spin == ResponseSpin::Unrestricted;
  const std::size_t n = w.nbf, nmo = w.nmo;
  struct Pair {
    int s;
    std::size_t i, a;
  };
  std::vector<Pair> ov;
  for (int s = 0; s < (unr ? 2 : 1); ++s)
    for (std::size_t i = 0; i < (std::size_t)(s ? w.nbeta : w.nalpha); ++i)
      for (std::size_t a = (s ? w.nbeta : w.nalpha); a < nmo; ++a) ov.push_back({s, i, a});
  const std::size_t N = ov.size();
  const Matrix& C0 = w.C[0];
  auto C = [&](int s) -> const Matrix& { return w.unrestricted ? w.C[s] : C0; };
  auto eps = [&](int s, std::size_t k) { return w.unrestricted ? w.eps[s][k] : w.eps[0][k]; };
  std::vector<Matrix> plus, minus;
  for (const Pair& q : ov) {
    Matrix P(n, n), M(n, n);
    for (std::size_t m = 0; m < n; ++m)
      for (std::size_t v = 0; v < n; ++v) {
        const double x = C(q.s)(m, q.i) * C(q.s)(v, q.a), y = C(q.s)(m, q.a) * C(q.s)(v, q.i);
        P(m, v) = x + y, M(m, v) = x - y;
      }
    if (unr) {
      plus.push_back(q.s == 0 ? P : Matrix(n, n)), plus.push_back(q.s == 1 ? P : Matrix(n, n));
      minus.push_back(q.s == 0 ? M : Matrix(n, n)), minus.push_back(q.s == 1 ? M : Matrix(n, n));
    } else {
      plus.push_back(P), minus.push_back(M);
    }
  }
  const ResponseProducts Pp = products(scf, r, plus, spin), Pm = products(scf, r, minus, spin);
  auto fill = [&](const ResponseProducts& R, Matrix& out) {
    out = Matrix(N, N);
    for (std::size_t k = 0; k < N; ++k)
      for (int s = 0; s < (unr ? 2 : 1); ++s) {
        const std::size_t t = unr ? 2 * k + s : k;
        Matrix dF = R.J[t];
        la::axpy(dF, -1.0, R.K[t]);
        la::axpy(dF, 1.0, R.fxc[t]);
        const Matrix G = la::gemm(la::gemm(C(s), true, dF, false), false, C(s), false);
        for (std::size_t q = 0; q < N; ++q)
          if (ov[q].s == s) out(q, k) = G(ov[q].i, ov[q].a);
      }
    for (std::size_t q = 0; q < N; ++q) out(q, q) += eps(ov[q].s, ov[q].a) - eps(ov[q].s, ov[q].i);
  };
  Matrix ApB, AmB;
  fill(Pp, ApB);
  fill(Pm, AmB);
  Spectra sp;
  for (Matrix* M : {&ApB, &AmB}) {
    sp.asymmetry = std::max(sp.asymmetry, max_diff(*M, transpose(*M)) / la::maxabs(*M));
    const Matrix t = transpose(*M);
    for (std::size_t i = 0; i < M->a.size(); ++i) M->a[i] = 0.5 * (M->a[i] + t.a[i]);
  }
  Matrix A = ApB;
  for (std::size_t i = 0; i < A.a.size(); ++i) A.a[i] = 0.5 * (ApB.a[i] + AmB.a[i]);
  la::eigh(A, sp.tda);
  std::vector<double> wm;
  const Matrix U = la::eigh(AmB, wm);
  REQUIRE(wm.front() > 0);
  Matrix Uh = U;
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t k = 0; k < N; ++k) Uh(i, k) *= std::sqrt(wm[k]);
  const Matrix h = la::gemm(Uh, false, U, true);
  la::eigh(mul(mul(h, ApB), h), sp.rpa);
  for (double& v : sp.rpa) v = std::sqrt(v);
  return sp;
}

void compare_tddft(bool slow) {
  int ran = 0;
  for (const ResponseTDRef& c : kResponseTD) {
    const std::string method = c.method;
    const bool mgga = method.rfind("mgga", 0) == 0;
    // fast set: HF (closed and open shell) and one GGA; every other case takes 5 to 70 s on a level-5 grid
    if ((method != "hf" && std::string(c.id) != "water_gga_x_pbe,gga_c_pbe") != slow) continue;
    ++ran;
    CAPTURE(std::string(c.id));
    const Molecule mol = std::string(c.molecule) == "water" ? testing_dusk::water() : testing_dusk::methyl();
    Options o = testing_dusk::tight(c.uks);
    o.method = method;
    o.grid_level = 5;
    if (c.ri) o.jk = JKMethod::RI;
    SCF scf(mol, load_basis(mol, "def2-svp"), o);
    if (c.ri) scf.set_aux_basis(load_basis(mol, "def2-universal-jkfit"));
    const Result r = scf.run();
    REQUIRE(r.converged);
    const bool hf = method == "hf";
    // fixed before the numbers were seen: SCF energy 1e-7 Eh without a grid, 5e-6 Eh with one (docs/crosscheck.md);
    // excitation energies 1e-7 Eh (HF), 1e-5 Eh (LDA, GGA, hybrids, RI), 3e-5 Eh (meta-GGA: grid and finite difference)
    const double tol_e = hf ? 1e-7 : 5e-6, tol_w = hf ? 1e-7 : mgga ? 3e-5 : 1e-5;
    CHECK(std::abs(r.energy - c.energy) < tol_e);
    for (int kind = 0; kind < (c.uks ? 1 : 2); ++kind) {
      const ResponseSpin spin = c.uks ? ResponseSpin::Unrestricted : kind ? ResponseSpin::Triplet : ResponseSpin::Singlet;
      const Spectra sp = spectra(scf, r, spin);
      double dt = 0, dr = 0;
      for (int k = 0; k < c.nroot; ++k)
        dt = std::max(dt, std::abs(sp.tda[k] - c.tda[kind][k])), dr = std::max(dr, std::abs(sp.rpa[k] - c.rpa[kind][k]));
      MESSAGE(std::string(c.id) << std::string(c.uks ? "" : kind ? " triplet" : " singlet") << ": max |DUSK - pyscf| TDA " << dt << ", RPA " << dr
                   << " Eh over " << c.nroot << " roots (lowest " << sp.tda[0] << "); A+B, A-B asymmetry " << sp.asymmetry);
      CHECK(dt < tol_w);
      CHECK(dr < tol_w);
    }
  }
  CHECK(ran > 0);
}

}  // namespace

TEST_CASE("response: TDA and RPA excitation energies against pyscf, HF and PBE") { compare_tddft(false); }
TEST_CASE("slow-response: TDA and RPA excitation energies against pyscf, LDA, hybrids, RI, meta-GGA, open-shell DFT") {
  compare_tddft(true);
}

TEST_CASE("response: meta-GGA kernel, step error of the central difference") {
  // the step of XC::response (1e-4 / max|dD|) against twice that: for an O(h^2) difference the error at h is about
  // (V(2h) - V(h)) / 3; fixed beforehand: below 1e-6 of the product
  const Molecule mol = testing_dusk::water();
  const auto basis = load_basis(mol, "def2-svp");
  const Probe p = probe(mol, basis);
  Matrix Xs = p.X;
  for (std::size_t i = 0; i < Xs.rows; ++i)
    for (std::size_t j = 0; j < Xs.cols; ++j) Xs(i, j) = 0.5 * (p.X(i, j) + p.X(j, i));
  for (const char* method : {"tpss", "r2scan"}) {
    CAPTURE(std::string(method));
    Options o = testing_dusk::tight();
    o.method = method;
    o.grid_level = 3;
    SCF scf(mol, basis, o);
    const Result r = scf.run();
    REQUIRE(r.converged);
    dft::XC xc(mol, basis, method, 3, 0);
    std::vector<Matrix> V1, V2;
    xc.response({r.wfn.D[0]}, {Xs}, V1);
    xc.response({r.wfn.D[0]}, {Xs}, V2, 2e-4 / la::maxabs(Xs));
    const double err = max_diff(V2[0], V1[0]) / 3 / la::maxabs(V1[0]);
    MESSAGE(std::string(method) << ": estimated relative step error of the meta-GGA kernel product " << err);
    CHECK(err < 1e-6);
  }
}
