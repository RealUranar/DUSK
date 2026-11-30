// Internal: dense tensors with labelled indices, einsum through gemm, and a reverse-mode tape.
// The CCSD residuals are typed once as a chain of einsum calls; the Lambda equations and the density are their
// derivatives (adjoint pass), so no second set of equations has to be typed in.
#pragma once

#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core/linalg.hpp"

namespace dusk::tn {

struct Tensor {
  std::vector<std::size_t> dim;
  std::vector<double> d;
};

inline Tensor make(std::vector<std::size_t> dim, double v = 0.0) {
  std::size_t n = 1;
  for (auto x : dim) n *= x;
  return Tensor{std::move(dim), std::vector<double>(n, v)};
}

/// Result C with axes in the order `to`; `from` labels the axes of A. C(to) = A(from).
// shortcut: copy-based permutation of the whole tensor, upgrade with blocked transposes when it shows in a profile
inline Tensor permute(const Tensor& A, const std::string& from, const std::string& to) {
  if (from == to) return A;
  const std::size_t r = from.size();
  if (to.size() != r) throw std::logic_error("tn::permute: rank mismatch");
  std::vector<std::size_t> stride(r, 1), cs(r), dim(r);
  for (std::size_t k = r; k-- > 1;) stride[k - 1] = stride[k] * A.dim[k];
  for (std::size_t k = 0; k < r; ++k) {
    const auto p = from.find(to[k]);
    if (p == std::string::npos) throw std::logic_error("tn::permute: label mismatch");
    cs[k] = stride[p];
    dim[k] = A.dim[p];
  }
  Tensor C;
  C.dim = dim;
  C.d.resize(A.d.size());
  const std::size_t n = C.d.size();
  if (n == 0) return C;
  const std::size_t last = dim[r - 1], ls = cs[r - 1];
  std::vector<std::size_t> idx(r, 0);
  std::size_t off = 0;
  for (std::size_t o = 0; o < n; o += last) {
    for (std::size_t j = 0; j < last; ++j) C.d[o + j] = A.d[off + j * ls];
    for (std::size_t k = r - 1; k-- > 0;) {
      off += cs[k];
      if (++idx[k] < dim[k]) break;
      off -= cs[k] * dim[k];
      idx[k] = 0;
    }
  }
  return C;
}

/// alpha * einsum("<a>,<b>-><c>", A, B); with B == nullptr a plain permutation "<a>-><c>". Every label is a free
/// label of one operand (in the output) or contracted between both; no label is shared by both operands and the output.
inline Tensor einsum(const std::string& spec, const Tensor& A, const Tensor* B, double alpha) {
  const auto arrow = spec.find("->");
  const std::string sc = spec.substr(arrow + 2);
  Tensor C;
  if (!B) {
    C = permute(A, spec.substr(0, arrow), sc);
  } else {
    const auto comma = spec.find(',');
    const std::string sa = spec.substr(0, comma), sb = spec.substr(comma + 1, arrow - comma - 1);
    std::string fa, fb, k;
    for (char ch : sa) {
      const bool inb = sb.find(ch) != std::string::npos, inc = sc.find(ch) != std::string::npos;
      if (inb && inc) throw std::logic_error("tn::einsum: batch label in " + spec);
      if (inc) fa += ch;
      else if (inb) k += ch;
      else throw std::logic_error("tn::einsum: summed label in " + spec);
    }
    for (char ch : sb)
      if (sc.find(ch) != std::string::npos) fb += ch;
      else if (sa.find(ch) == std::string::npos) throw std::logic_error("tn::einsum: summed label in " + spec);
    if (fa.size() + fb.size() != sc.size()) throw std::logic_error("tn::einsum: output labels in " + spec);
    auto dimof = [&](char ch) { const auto p = sa.find(ch); return p != std::string::npos ? A.dim[p] : B->dim[sb.find(ch)]; };
    std::size_t m = 1, kk = 1, n = 1;
    for (char ch : fa) m *= dimof(ch);
    for (char ch : k) kk *= dimof(ch);
    for (char ch : fb) n *= dimof(ch);
    Matrix Am, Bm;
    Am.rows = m, Am.cols = kk, Am.a = permute(A, sa, fa + k).d;
    Bm.rows = kk, Bm.cols = n, Bm.a = permute(*B, sb, k + fb).d;
    Matrix Cm = la::gemm(Am, false, Bm, false);
    for (char ch : fa) C.dim.push_back(dimof(ch));
    for (char ch : fb) C.dim.push_back(dimof(ch));
    C.d = std::move(Cm.a);
    C = permute(C, fa + fb, sc);
  }
  if (alpha != 1.0)
    for (double& x : C.d) x *= alpha;
  return C;
}

/// Values of every intermediate and the recorded operations; backward() fills g with d(out)/d(var).
struct Tape {
  struct Op {
    std::string spec;
    int a, b, out;
    double alpha;
    std::vector<std::pair<int, double>> terms;  // non-empty: out = sum coef * v[var]
  };
  std::vector<Tensor> v, g;
  std::vector<char> nograd;  // leaves whose derivative is not wanted (the integrals)
  std::vector<Op> ops;

  int leaf(Tensor t, bool grad = true) {
    v.push_back(std::move(t));
    nograd.resize(v.size(), 0);
    nograd.back() = !grad;
    return static_cast<int>(v.size()) - 1;
  }
  /// forget everything recorded after the first `base` variables (the constants)
  void reset(std::size_t base) {
    v.resize(base);
    nograd.resize(base);
    ops.clear();
    g.clear();
  }
  int ein(const std::string& spec, int a, int b, double alpha = 1.0) {
    Tensor c = tn::einsum(spec, v[a], b >= 0 ? &v[b] : nullptr, alpha);
    const int o = leaf(std::move(c), true);
    ops.push_back({spec, a, b, o, alpha, {}});
    return o;
  }
  int perm(const std::string& spec, int a, double alpha = 1.0) { return ein(spec, a, -1, alpha); }
  int add(std::initializer_list<std::pair<int, double>> terms) {
    Tensor c = make(v[terms.begin()->first].dim);
    for (const auto& [var, coef] : terms) {
      if (v[var].d.size() != c.d.size()) throw std::logic_error("tn::Tape::add: shape mismatch");
      for (std::size_t i = 0; i < c.d.size(); ++i) c.d[i] += coef * v[var].d[i];
    }
    const int o = leaf(std::move(c), true);
    ops.push_back({"", -1, -1, o, 1.0, std::vector<std::pair<int, double>>(terms)});
    return o;
  }

  /// `out` must be a scalar.
  void backward(int out) {
    g.assign(v.size(), Tensor{});
    g[out] = make({}, 1.0);
    auto acc = [&](int var, Tensor&& t) {
      if (nograd[var]) return;
      if (g[var].d.empty()) g[var] = std::move(t);
      else for (std::size_t i = 0; i < t.d.size(); ++i) g[var].d[i] += t.d[i];
    };
    for (std::size_t n = ops.size(); n-- > 0;) {
      const Op& op = ops[n];
      if (g[op.out].d.empty()) continue;
      const Tensor& go = g[op.out];
      if (!op.terms.empty()) {
        for (const auto& [var, coef] : op.terms) {
          Tensor t = go;
          for (double& x : t.d) x *= coef;
          acc(var, std::move(t));
        }
        continue;
      }
      const auto arrow = op.spec.find("->");
      const std::string sc = op.spec.substr(arrow + 2);
      if (op.b < 0) {
        acc(op.a, tn::einsum(sc + "->" + op.spec.substr(0, arrow), go, nullptr, op.alpha));
        continue;
      }
      const auto comma = op.spec.find(',');
      const std::string sa = op.spec.substr(0, comma), sb = op.spec.substr(comma + 1, arrow - comma - 1);
      if (!nograd[op.a]) acc(op.a, tn::einsum(sc + "," + sb + "->" + sa, go, &v[op.b], op.alpha));
      if (!nograd[op.b]) acc(op.b, tn::einsum(sa + "," + sc + "->" + sb, v[op.a], &go, op.alpha));
    }
  }
};

}  // namespace dusk::tn
