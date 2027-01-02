// The density-fitted first-derivative terms of the analytic Hessian in batches (ri_batched.hpp). Same formulas and names as
// add_ri_parts in analytic.cpp, which keeps the dense tensors when they fit.
#include "hessian/ri_batched.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include <omp.h>

#include <bite/derivatives.hpp>

#include "core/blas.hpp"

namespace dusk {
namespace {

// Doubles per auxiliary function of a block. First pass: d(mn|P) and its transform (3 n^2 each), Aa (3 n no), its half
// transform, b^pi,x and the slice of c^pi (n no each), T1 (3 no^2) and r^ij,x (no^2). Later passes need the occupied p only.
double first_pass(double n, double no) { return 6 * n * n + 6 * n * no + 4 * no * no; }

struct Run {
  std::size_t first, last;
};

// Per atom the runs of its functions
std::vector<std::vector<Run>> atom_functions(const bite::Basis& b, std::size_t nat) {
  std::vector<std::vector<Run>> out(nat);
  for (std::size_t s = 0; s < b.nshell(); ++s) {
    const bite::ShellView sv = b.shell(s);
    const std::size_t o = sv.offset, e = o + static_cast<std::size_t>(sv.nfunc);
    std::vector<Run>& r = out[static_cast<std::size_t>(sv.atom)];
    if (!r.empty() && r.back().last == o) r.back().last = e;
    else r.push_back({o, e});
  }
  return out;
}

}  // namespace

std::vector<RIAuxBlock> ri_aux_blocks(const bite::Basis& aux, std::size_t block) {
  std::vector<RIAuxBlock> out;
  const auto input = aux.input_shells();
  for (std::size_t s = 0; s < aux.nshell();) {
    std::vector<bite::Shell> shells;
    const std::size_t q0 = aux.offset(s);
    std::size_t nq = 0;
    for (; s < aux.nshell(); ++s) {
      const std::size_t f = static_cast<std::size_t>(aux.shell(s).nfunc);
      if (nq > 0 && nq + f > block) break;
      shells.push_back(input[s]), nq += f;
    }
    out.push_back({bite::Basis(std::move(shells), aux.angular(), aux.normalization()), q0, nq});
  }
  return out;
}

RIBatchPlan plan_ri_batches(std::size_t nbf, std::size_t naux, std::size_t max_shell, std::size_t n3, const std::vector<std::size_t>& nocc,
                            bool with_k, double budget_bytes, double reserve_bytes) {
  const double n = static_cast<double>(nbf), na = static_cast<double>(naux), x3 = static_cast<double>(n3);
  std::size_t big = 0, sum = 0;
  for (const std::size_t no : nocc) big = std::max(big, no), sum += no;
  const double no = static_cast<double>(big), smallest = static_cast<double>(std::min(max_shell, naux));
  const double making_c = n * static_cast<double>(sum + big) * na;  // c^pi while it is made, before the batches
  const double fixed = n * static_cast<double>(sum) * na + 3 * na * na + 2 * x3 * na + x3 * x3, per_q = first_pass(n, no);
  const std::size_t all = with_k ? big * (big + 1) / 2 : 0;
  const double per_pair = with_k ? (x3 + 1) * na : 0.0;  // r^ij,x of every coordinate, and one coordinate's product with M^-1/2
  RIBatchPlan p;
  p.smallest_bytes = 8 * std::max(making_c, fixed + smallest * per_q + (all > 0 ? per_pair : 0.0));
  // a quarter of what is left for the blocks (their number costs little), r^ij,x as much of the rest as it can use, since
  // every further pass computes the integrals again; what r does not need goes back to the blocks
  const double aim = std::max(budget_bytes - reserve_bytes, (budget_bytes + p.smallest_bytes) / 2);
  const double left = std::max(aim / 8 - fixed, 0.0);
  const double q_min = std::max(smallest, std::min(na, std::floor(left / 4 / per_q)));
  if (all > 0) {
    p.pairs = static_cast<std::size_t>(std::clamp(std::floor((left - q_min * per_q) / per_pair), 1.0, static_cast<double>(all)));
    p.passes = (all + p.pairs - 1) / p.pairs;
    p.pairs = (all + p.passes - 1) / p.passes;
  }
  const double r = static_cast<double>(p.pairs) * per_pair;
  p.block = static_cast<std::size_t>(std::clamp(std::floor((left - r) / per_q), smallest, na));
  p.bytes = 8 * std::max(making_c, fixed + static_cast<double>(p.block) * per_q + r);
  return p;
}

void add_ri_first_derivatives_batched(const bite::Basis& basis, const bite::DensityFitter& fit, const std::vector<RIBatchOrbitals>& orbs,
                                      const std::vector<std::vector<double>>& cpi, const std::vector<double>& c, const std::vector<double>& dM,
                                      double ax, bool with_j, bool with_k, int threads, const RIBatchPlan& plan, std::vector<double>& H,
                                      std::vector<std::vector<Matrix>>& Fmo, std::vector<double>& rJ) {
  const bite::Basis& aux = fit.aux();
  const bite::ExecOptions ef = fit.options().exec;
  const std::size_t ns = orbs.size(), n = basis.nbf(), na = fit.naux(), n3 = Fmo[0].size(), nat = n3 / 3;
  const double occ = ns == 1 ? 2.0 : 1.0;
  const int nt = threads > 0 ? threads : omp_get_max_threads();
  const int in = static_cast<int>(n), ina = static_cast<int>(na), in3 = static_cast<int>(n3);
  const std::span<const double> X = fit.inverse_root();  // X X^T = M^-1
  const std::vector<RIAuxBlock> blocks = ri_aux_blocks(aux, plan.block);
  const auto ao_runs = atom_functions(basis, nat), aux_runs = atom_functions(aux, nat);
  std::size_t nqmax = 0;
  for (const RIAuxBlock& b : blocks) nqmax = std::max(nqmax, b.nq);

  for (std::size_t s = 0; s < ns; ++s) {
    const Matrix &C = *orbs[s].C, &Co = *orbs[s].Co;
    const std::size_t no = Co.cols, noo = no * no, npairs = no * (no + 1) / 2;
    if (no == 0) continue;
    const int ino = static_cast<int>(no);
    const std::size_t batch = with_k ? std::min(plan.pairs, npairs) : 1, passes = with_k ? (npairs + batch - 1) / batch : 1;
    // the pairs i >= j in order; r^ij = r^ji, so i > j counts twice: rows scaled by sqrt(2)
    std::vector<std::pair<std::size_t, std::size_t>> pair;
    for (std::size_t i = 0; with_k && i < no; ++i)
      for (std::size_t j = 0; j <= i; ++j) pair.push_back({i, j});
    std::vector<double> R(with_k ? n3 * batch * na : 0), RX(with_k ? batch * na : 0), gram(with_k ? n3 * n3 : 0);
    for (std::size_t pass = 0; pass < passes; ++pass) {
      // the first pass does everything with one factor (all p), the later ones only r^ij,x of their pairs (p occupied)
      const std::size_t np = pass == 0 ? n : no, ij0 = pass * batch, ij1 = with_k ? std::min(npairs, ij0 + batch) : 0;
      const int inp = static_cast<int>(np);
      std::vector<double> O(3 * n * np * nqmax), Aa(3 * np * no * nqmax), T1(3 * noo * nqmax), bx(np * no * nqmax), rx(noo * nqmax),
          half(n * no * nqmax), cq(pass == 0 && with_k ? n * no * nqmax : 0), J(n * no), K(n * no);
      for (const RIAuxBlock& blk : blocks) {
        const std::size_t nq = blk.nq, q0 = blk.q0;
        const int inq = static_cast<int>(nq), inoq = static_cast<int>(no * nq);
        // Aa[x][p][i][P] = sum C(m, p) Co(l, i) d(m l|P)/dA_P,  O[x][m][q][P] = sum_l d(m l|P)/dA_m C(l, q)
        {
          const std::vector<double> d3 = bite::coulomb_3c_deriv_aux(basis, blk.aux, ef);  // [3][m][l][P]
          for (std::size_t x = 0; x < 3; ++x) {
            for (std::size_t m = 0; m < n; ++m)
              cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, ino, inq, in, 1.0, Co.a.data(), ino, d3.data() + (x * n + m) * n * nq, inq,
                          0.0, half.data() + m * no * nq, inq);
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inp, inoq, in, 1.0, C.a.data(), in, half.data(), inoq, 0.0,
                        Aa.data() + x * np * no * nq, inoq);
          }
        }
        {
          const std::vector<double> d3 = bite::coulomb_3c_deriv_orb(basis, blk.aux, ef);
          for (std::size_t xm = 0; xm < 3 * n; ++xm)
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, inp, inq, in, 1.0, C.a.data(), in, d3.data() + xm * n * nq, inq, 0.0,
                        O.data() + xm * np * nq, inq);
        }
        // T1[x][ij][P] = sum_Q c^ij_Q dM[x][P][Q], P in the block
        const double* coo = cpi[s].data();
        for (std::size_t x = 0; x < 3; ++x)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, static_cast<int>(noo), inq, ina, 1.0, coo, ina, dM.data() + (x * na + q0) * na,
                      ina, 0.0, T1.data() + x * noo * nq, inq);
        if (pass == 0 && with_k)  // c^pi of the block, contiguous
          for (std::size_t pi = 0; pi < n * no; ++pi) std::copy_n(cpi[s].data() + pi * na + q0, nq, cq.data() + pi * nq);
        for (std::size_t k = 0; k < n3; ++k) {
          const std::size_t a = k / 3, x = k % 3;
          // b^pi,x = (pi|P)^x: the orbital centres of the atom through p and through i, and its auxiliary functions
          {
            const blas::ThreadScope serial(1);
#pragma omp parallel for schedule(static) num_threads(nt)
            for (std::ptrdiff_t pp = 0; pp < static_cast<std::ptrdiff_t>(np); ++pp) {
              const std::size_t p = static_cast<std::size_t>(pp);
              double* row = bx.data() + p * no * nq;
              std::fill(row, row + no * nq, 0.0);
              for (const Run& f : ao_runs[a])
                for (std::size_t m = f.first; m < f.last; ++m) {
                  const double* om = O.data() + (x * n + m) * np * nq;
                  cblas_daxpy(inoq, C(m, p), om, 1, row, 1);
                  for (std::size_t i = 0; i < no; ++i) cblas_daxpy(inq, Co(m, i), om + p * nq, 1, row + i * nq, 1);
                }
              const double* ap = Aa.data() + (x * np + p) * no * nq;
              for (const Run& f : aux_runs[a])
                for (std::size_t i = 0; i < no; ++i)
                  for (std::size_t q = std::max(f.first, q0); q < std::min(f.last, q0 + nq); ++q) row[i * nq + q - q0] += ap[i * nq + q - q0];
            }
          }
          // r^ij,x = b^ij,x - M^x c^ij
          std::copy_n(bx.begin(), noo * nq, rx.begin());
          for (const Run& f : aux_runs[a]) {
            for (std::size_t ij = 0; ij < noo; ++ij)
              for (std::size_t q = std::max(f.first, q0); q < std::min(f.last, q0 + nq); ++q)
                rx[ij * nq + q - q0] -= T1[(x * noo + ij) * nq + q - q0];
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, static_cast<int>(noo), inq, static_cast<int>(f.last - f.first), -1.0,
                        coo + f.first, ina, dM.data() + (x * na + f.first) * na + q0, ina, 1.0, rx.data(), inq);
          }
          if (with_j && pass == 0) {
            for (std::size_t i = 0; i < no; ++i)
              for (std::size_t q = 0; q < nq; ++q) rJ[k * na + q0 + q] += occ * rx[(i * no + i) * nq + q];
            cblas_dgemv(CblasRowMajor, CblasNoTrans, static_cast<int>(n * no), inq, 1.0, bx.data(), inq, c.data() + q0, 1, 0.0, J.data(), 1);
            for (std::size_t i = 0; i < n * no; ++i) Fmo[s][k].a[i] += J[i];
          }
          if (with_k && pass == 0) {  // K^x_pj = 2 sum_i (b^pi,x c^ij + c^pi r^ij,x)
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, in, ino, inoq, 2.0, bx.data(), inoq, cq.data(), inoq, 0.0, K.data(), ino);
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, in, ino, inoq, 2.0, cq.data(), inoq, rx.data(), inoq, 1.0, K.data(), ino);
            for (std::size_t i = 0; i < n * no; ++i) Fmo[s][k].a[i] -= 0.5 * ax * K[i];
          }
          for (std::size_t ij = ij0; ij < ij1; ++ij) {
            const auto [i, j] = pair[ij];
            const double w = i == j ? 1.0 : std::sqrt(2.0);
            const double* r = rx.data() + (i * no + j) * nq;
            double* out = R.data() + (k * batch + ij - ij0) * na + q0;
            for (std::size_t q = 0; q < nq; ++q) out[q] = w * r[q];
          }
        }
      }
      if (!with_k) continue;
      // -2 ax occ/2 sum_ij r^ij,y M^-1 r^ij,x over the pairs of this pass
      const std::size_t m = ij1 - ij0;
      for (std::size_t k = 0; k < n3; ++k) {
        double* r = R.data() + k * batch * na;
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, static_cast<int>(m), ina, ina, 1.0, r, ina, X.data(), ina, 0.0, RX.data(), ina);
        std::copy_n(RX.data(), m * na, r);
      }
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, in3, in3, static_cast<int>(m * na), 1.0, R.data(), static_cast<int>(batch * na),
                  R.data(), static_cast<int>(batch * na), 0.0, gram.data(), in3);
      for (std::size_t i = 0; i < n3 * n3; ++i) H[i] += -ax * occ * gram[i];
    }
  }
}

}  // namespace dusk
