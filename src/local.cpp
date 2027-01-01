// Fast core for affine integrated variables (used by R/affine_fast.R).
//
// The linear predictor of each row is eta = g0 + sum_d G_d t_d. The nodes are turned into Q x D x units (the nodes of one
// person are adjacent) and the weights into Q x units; nodes with a single unit are a grid shared by all persons.
//   normal rows  the sum over the nodes depends only on the moments of t of order zero, one and two; no need to go node
//                by node
//   logit rows   one pass over the nodes, which also keeps the value, the first to third derivatives in eta and the
//                moments of the PG mean (the base point). Nearby values (differences, small Newton steps) use the third
//                order expansion and do not go over the nodes again
// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <cmath>
#include <vector>
#include "libjaba/libjaba.hpp"
#include "fastmath.h"

using arma::uword;

static inline uword unit_at(const int* unit, uword r) { return unit[r] == NA_INTEGER ? (uword) -1 : (uword) unit[r] - 1; }
static const uword none = (uword) -1;

static void check_units(const Rcpp::IntegerVector& unit, uword n_units) {
  for (R_xlen_t r = 0; r < unit.size(); ++r) {
    if (unit[r] != NA_INTEGER && (unit[r] < 1 || (uword) unit[r] > n_units)) Rcpp::stop("unit index out of range");
  }
}

// Which dimensions really enter the predictor (counted from 1)
// [[Rcpp::export(.used_dims)]]
Rcpp::IntegerVector used_dims(const arma::mat& G) {
  std::vector<int> out;
  for (uword d = 0; d < G.n_cols; ++d) {
    const double* g = G.colptr(d);
    for (uword r = 0; r < G.n_rows; ++r) if (!(g[r] == 0.0)) { out.push_back((int) d + 1); break; }
  }
  return Rcpp::wrap(out);
}

// Merges the nodes whose values are exactly equal when only the dimensions dims are looked at. T is
// units x nodes x dimensions.
// Returns nodes (merged nodes x dimensions x units) and map (the number of each original node, counted from 1)
// [[Rcpp::export(.fold_nodes)]]
Rcpp::List fold_nodes(const arma::cube& T, const Rcpp::IntegerVector& dims) {
  const uword U = T.n_rows, Q = T.n_cols, D = dims.size();
  std::vector<uword> first;
  Rcpp::IntegerVector map(Q);
  for (uword q = 0; q < Q; ++q) {
    uword hit = none;
    if (D < T.n_slices) for (uword j = 0; j < first.size() && hit == none; ++j) {
      bool same = true;
      for (uword d = 0; d < D && same; ++d) {
        const double *a = T.slice(dims[d] - 1).colptr(q), *b = T.slice(dims[d] - 1).colptr(first[j]);
        for (uword u = 0; u < U; ++u) if (a[u] != b[u]) { same = false; break; }
      }
      if (same) hit = j;
    }
    if (hit == none) { hit = first.size(); first.push_back(q); }
    map[q] = (int) hit + 1;
  }
  arma::cube out(first.size(), D, U);
  for (uword d = 0; d < D; ++d) for (uword j = 0; j < first.size(); ++j) {
    const double* a = T.slice(dims[d] - 1).colptr(first[j]);
    for (uword u = 0; u < U; ++u) out(j, d, u) = a[u];
  }
  return Rcpp::List::create(Rcpp::Named("nodes") = out, Rcpp::Named("map") = map);
}

// Weights summed by merged node, turned into nodes x units
// [[Rcpp::export(.fold_weights)]]
arma::mat fold_weights(const arma::mat& W, const Rcpp::IntegerVector& map, int n_node) {
  if ((uword) map.size() != W.n_cols) Rcpp::stop("fold_weights: incompatible dimensions");
  arma::mat out(n_node, W.n_rows, arma::fill::zeros);
  for (uword q = 0; q < W.n_cols; ++q) {
    const double* w = W.colptr(q);
    for (uword u = 0; u < W.n_rows; ++u) out(map[q] - 1, u) += w[u];
  }
  return out;
}

// Node moments of each unit, one unit per column: sum of the weights s, centre c (weighted mean), first moments about the
// centre (only rounding error is left), second moments (lower triangle, row by row)
// [[Rcpp::export(.node_moments)]]
arma::mat node_moments(const arma::cube& X, const arma::mat& W) {
  const uword Q = X.n_rows, D = X.n_cols, U = W.n_cols;
  if (W.n_rows != Q || (X.n_slices != 1 && X.n_slices != U)) Rcpp::stop("node_moments: incompatible dimensions");
  arma::mat out(1 + 2 * D + D * (D + 1) / 2, U, arma::fill::zeros);
  for (uword u = 0; u < U; ++u) {
    const arma::mat& x = X.slice(X.n_slices == 1 ? 0 : u);
    const double* w = W.colptr(u);
    double* o = out.colptr(u);
    for (uword q = 0; q < Q; ++q) o[0] += w[q];
    for (uword d = 0; d < D; ++d) {
      double s = 0.0;
      for (uword q = 0; q < Q; ++q) s += w[q] * x(q, d);
      o[1 + d] = o[0] > 0 ? s / o[0] : x(0, d);
    }
    for (uword d = 0; d < D; ++d) for (uword q = 0; q < Q; ++q) o[1 + D + d] += w[q] * (x(q, d) - o[1 + d]);
    double* v = o + 1 + 2 * D;
    for (uword i = 0; i < D; ++i) for (uword j = 0; j <= i; ++j, ++v) {
      for (uword q = 0; q < Q; ++q) *v += w[q] * (x(q, i) - o[1 + i]) * (x(q, j) - o[1 + j]);
    }
  }
  return out;
}

// a'Vb, V is the lower triangle of a symmetric matrix
static inline double quad(const double* V, const double* a, const double* b, uword D) {
  double s = 0.0;
  for (uword i = 0; i < D; ++i) for (uword j = 0; j <= i; ++j, ++V) s += *V * (i == j ? a[i] * b[i] : a[i] * b[j] + a[j] * b[i]);
  return s;
}

// Expected log density of normal rows under the node weights (one per row). ss = TRUE returns the expected squared
// difference E (y - eta)^2
// [[Rcpp::export(.gauss_rows)]]
Rcpp::NumericVector gauss_rows(const arma::vec& y, const arma::vec& g0, const arma::mat& G, const Rcpp::IntegerVector& unit,
                               const arma::mat& M, const arma::vec& sd, const arma::vec& add, bool ss) {
  const uword n = y.n_elem, D = G.n_cols;
  if (g0.n_elem != n || G.n_rows != n || (uword) unit.size() != n || M.n_rows != 1 + 2 * D + D * (D + 1) / 2) Rcpp::stop("gauss_rows: incompatible dimensions");
  check_units(unit, M.n_cols);
  Rcpp::NumericVector out(n);
  std::vector<double> g(D);
  double last = NA_REAL, lsd = 0.0;
  for (uword r = 0; r < n; ++r) {
    const uword u = unit_at(unit.begin(), r);
    if (u == none) continue;
    const double* m = M.colptr(u);
    double e = y[r] - g0[r], cross = 0.0;
    for (uword d = 0; d < D; ++d) { g[d] = G(r, d); e -= g[d] * m[1 + d]; cross += g[d] * m[1 + D + d]; }
    const double s2 = m[0] * e * e - 2.0 * e * cross + quad(m + 1 + 2 * D, g.data(), g.data(), D);
    if (ss) { out[r] = s2; continue; }
    const double s = sd[sd.n_elem == 1 ? 0 : r];
    if (s != last) { last = s; lsd = std::log(s); }
    out[r] = m[0] * ((add.n_elem ? add[add.n_elem == 1 ? 0 : r] : 0.0) - libjaba::log_sqrt_2pi - lsd) - 0.5 * s2 / (s * s);
  }
  return out;
}

// Expected contribution of normal rows to a normal block: eta = A + C t + (B + D t) x. Returns prec, num
// [[Rcpp::export(.gauss_block)]]
Rcpp::List gauss_block(const arma::vec& y, const arma::vec& A, const arma::vec& B, const arma::mat& C, const arma::mat& Dm,
                       const Rcpp::IntegerVector& unit, const arma::mat& M, const arma::vec& sd) {
  const uword n = y.n_elem, D = C.n_cols;
  if (A.n_elem != n || B.n_elem != n || C.n_rows != n || Dm.n_rows != n || Dm.n_cols != D || (uword) unit.size() != n ||
      M.n_rows != 1 + 2 * D + D * (D + 1) / 2) Rcpp::stop("gauss_block: incompatible dimensions");
  check_units(unit, M.n_cols);
  Rcpp::NumericVector prec(n), num(n);
  std::vector<double> c(D), b(D);
  for (uword r = 0; r < n; ++r) {
    const uword u = unit_at(unit.begin(), r);
    if (u == none) continue;
    const double* m = M.colptr(u);
    double e = y[r] - A[r], c1 = B[r], bd = 0.0, cd = 0.0;
    for (uword d = 0; d < D; ++d) {
      c[d] = C(r, d); b[d] = Dm(r, d);
      e -= c[d] * m[1 + d]; c1 += b[d] * m[1 + d];
      bd += b[d] * m[1 + D + d]; cd += c[d] * m[1 + D + d];
    }
    const double *V = m + 1 + 2 * D, s = sd[sd.n_elem == 1 ? 0 : r], s2 = s * s;
    prec[r] = (m[0] * c1 * c1 + 2.0 * c1 * bd + quad(V, b.data(), b.data(), D)) / s2;
    num[r] = (m[0] * c1 * e + e * bd - c1 * cd - quad(V, b.data(), c.data(), D)) / s2;
  }
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// Units x nodes log-likelihood of normal rows: first sum the rows of each unit into a quadratic form in t, then put in
// the nodes
// [[Rcpp::export(.gauss_units)]]
arma::mat gauss_units(const arma::vec& y, const arma::vec& g0, const arma::mat& G, const Rcpp::IntegerVector& unit,
                      const arma::cube& X, const arma::vec& sd, const arma::vec& add, int n_units, const arma::vec& freq) {
  const uword n = y.n_elem, D = G.n_cols, Q = X.n_rows, U = n_units;
  if (g0.n_elem != n || G.n_rows != n || (uword) unit.size() != n || X.n_cols != D || (X.n_slices != 1 && X.n_slices != U)) {
    Rcpp::stop("gauss_units: incompatible dimensions");
  }
  check_units(unit, U);
  // Centre: mean of the nodes of each unit
  arma::mat centre(D, X.n_slices);
  for (uword u = 0; u < X.n_slices; ++u) for (uword d = 0; d < D; ++d) centre(d, u) = arma::mean(X.slice(u).col(d));
  arma::mat S(2 + D + D * (D + 1) / 2, U, arma::fill::zeros);
  double last = NA_REAL, lsd = 0.0;
  std::vector<double> g(D);
  for (uword r = 0; r < n; ++r) {
    const uword u = unit_at(unit.begin(), r);
    if (u == none) continue;
    const double* c = centre.colptr(X.n_slices == 1 ? 0 : u);
    double* o = S.colptr(u);
    const double s = sd[sd.n_elem == 1 ? 0 : r], f = freq.n_elem ? freq[r] : 1.0, p = f / (s * s);
    if (s != last) { last = s; lsd = std::log(s); }
    double e = y[r] - g0[r];
    for (uword d = 0; d < D; ++d) { g[d] = G(r, d); e -= g[d] * c[d]; }
    o[0] += f * ((add.n_elem ? add[add.n_elem == 1 ? 0 : r] : 0.0) - libjaba::log_sqrt_2pi - lsd);
    o[1] += p * e * e;
    for (uword d = 0; d < D; ++d) o[2 + d] += p * e * g[d];
    double* v = o + 2 + D;
    for (uword i = 0; i < D; ++i) for (uword j = 0; j <= i; ++j, ++v) *v += p * g[i] * g[j];
  }
  arma::mat out(U, Q);
  std::vector<double> t(D);
  for (uword q = 0; q < Q; ++q) for (uword u = 0; u < U; ++u) {
    const uword k = X.n_slices == 1 ? 0 : u;
    const double* o = S.colptr(u);
    double v = o[1];
    for (uword d = 0; d < D; ++d) { t[d] = X(q, d, k) - centre(d, k); v -= 2.0 * t[d] * o[2 + d]; }
    out(u, q) = o[0] - 0.5 * (v + quad(o + 2 + D, t.data(), t.data(), D));
  }
  return out;
}

// Units x nodes log-likelihood of logit rows (without the binomial coefficient). When every row is 0 or 1 and there are
// no frequencies, the sum of log(1 + e^-|x|) is a running product: each factor is between 1 and 2, so the log is taken
// only once every five hundred rows
namespace {
struct LogitUnits : public RcppParallel::Worker {
  const arma::vec &y, &size, &g0, &freq;
  const arma::mat& G;
  const int* unit;
  const arma::cube& X;
  const bool binary;
  arma::mat& out;  // nodes x units
  LogitUnits(const arma::vec& y_, const arma::vec& size_, const arma::vec& g0_, const arma::vec& freq_, const arma::mat& G_,
             const int* unit_, const arma::cube& X_, bool binary_, arma::mat& out_)
      : y(y_), size(size_), g0(g0_), freq(freq_), G(G_), unit(unit_), X(X_), binary(binary_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const uword U = out.n_cols, D = G.n_cols;
    const int m = end - begin;
    std::vector<double> P(binary ? m * U : 0, 1.0), eta(m), v(m), lg(m);
    std::vector<int> count(U, 0);
    for (uword r = 0; r < y.n_elem; ++r) {
      const uword u = unit_at(unit, r);
      if (u == none) continue;
      const double s = binary && y[r] == 0.0 ? -1.0 : 1.0;
      for (int j = 0; j < m; ++j) eta[j] = s * g0[r];
      for (uword d = 0; d < D; ++d) {
        const double g = s * G(r, d), *x = X.slice(X.n_slices == 1 ? 0 : u).colptr(d) + begin;
        for (int j = 0; j < m; ++j) eta[j] += g * x[j];
      }
      double* o = out.colptr(u) + begin;
      exp_neg_abs(eta.data(), v.data(), m);
      // log(1 + e^-x) = max(-x, 0) + log(1 + e^-|x|)
      if (binary) {
        double* p = P.data() + u * m;
        for (int j = 0; j < m; ++j) {
          o[j] += eta[j] < 0 ? eta[j] : 0.0;
          p[j] *= 1.0 + v[j];
        }
        if (++count[u] == 500) {
          count[u] = 0;
          for (int j = 0; j < m; ++j) { o[j] -= std::log(p[j]); p[j] = 1.0; }
        }
      } else {
        const double f = freq.n_elem ? freq[r] : 1.0, sz = size[r];
        log_one_plus(v.data(), lg.data(), m);
        for (int j = 0; j < m; ++j) o[j] += f * (y[r] * eta[j] - sz * ((eta[j] > 0 ? eta[j] : 0.0) + lg[j]));
      }
    }
    for (uword u = 0; u < U; ++u) {
      if (count[u] == 0) continue;
      double *p = P.data() + u * m, *o = out.colptr(u) + begin;
      for (int j = 0; j < m; ++j) o[j] -= std::log(p[j]);
    }
  }
};
}  // namespace

// [[Rcpp::export(.logit_units)]]
arma::mat logit_units(const arma::vec& y, const arma::vec& size, const arma::vec& g0, const arma::mat& G, const Rcpp::IntegerVector& unit,
                      const arma::cube& X, int n_units, const Rcpp::IntegerVector& map, const arma::vec& freq) {
  const uword n = y.n_elem, U = n_units;
  if (g0.n_elem != n || size.n_elem != n || G.n_rows != n || (uword) unit.size() != n || X.n_cols != G.n_cols ||
      (X.n_slices != 1 && X.n_slices != U) || (freq.n_elem != 0 && freq.n_elem != n)) Rcpp::stop("logit_units: incompatible dimensions");
  check_units(unit, U);
  bool binary = freq.n_elem == 0;
  for (uword r = 0; r < n && binary; ++r) binary = size[r] == 1.0 && (y[r] == 0.0 || y[r] == 1.0);
  arma::mat part(X.n_rows, U, arma::fill::zeros);
  LogitUnits w(y, size, g0, freq, G, unit.begin(), X, binary, part);
  RcppParallel::parallelFor(0, X.n_rows, w, 8);
  arma::mat out(U, map.size());
  for (uword q = 0; q < (uword) map.size(); ++q) for (uword u = 0; u < U; ++u) out(u, q) = part(map[q] - 1, u);
  return out;
}

// Splits each cumulative logit row into two binary rows:
// log P(y = k) = log F(eta - cut_{k-1}) + log(1 - F(eta - cut_k)) + log(1 - exp(cut_{k-1} - cut_k)).
// Returns row (the original row), y (0 or 1), col (which cutpoint is used), gap (difference of the cutpoints, Inf for the
// first and the last category).
// Returns NULL when a category is not valid or the cutpoints are not increasing
// [[Rcpp::export(.cum_split)]]
SEXP cum_split(const arma::vec& y, const arma::mat& cut) {
  const uword n = y.n_elem, L = cut.n_cols;
  if (cut.n_rows != n) Rcpp::stop("cum_split: incompatible dimensions");
  std::vector<int> row, col;
  std::vector<double> z;
  row.reserve(2 * n); col.reserve(2 * n); z.reserve(2 * n);
  Rcpp::NumericVector gap(n, R_PosInf);
  for (uword r = 0; r < n; ++r) {
    const double yr = y[r];
    if (!(yr >= 1 && yr <= (double) (L + 1)) || yr != std::floor(yr)) return R_NilValue;
    const uword k = (uword) yr;
    if (k > 1) { row.push_back(r + 1); col.push_back(k - 1); z.push_back(1.0); }
    if (k <= L) { row.push_back(r + 1); col.push_back(k); z.push_back(0.0); }
    if (k > 1 && k <= L) {
      gap[r] = cut(r, k - 1) - cut(r, k - 2);
      if (!(gap[r] > 0)) return R_NilValue;
    }
  }
  return Rcpp::List::create(Rcpp::Named("row") = row, Rcpp::Named("y") = z, Rcpp::Named("col") = col, Rcpp::Named("gap") = gap);
}

// Expected value, gradient and negative Hessian (lower triangle, row by row) at the logit base point, summed by group.
// dir[j] is the derivative of the (1, t) coefficients of each row in direction j
// [[Rcpp::export(.logit_score)]]
arma::mat logit_score(const arma::mat& base, const Rcpp::List& dir, const Rcpp::IntegerVector& group, int n_group,
                      const arma::vec& freq, bool hess) {
  const uword n = base.n_cols, J = dir.size(), P = 1 + J + (hess ? J * (J + 1) / 2 : 0);
  arma::mat out(P, n_group, arma::fill::zeros);
  std::vector<arma::mat> E;
  for (uword j = 0; j < J; ++j) E.push_back(Rcpp::as<arma::mat>(dir[j]));
  const uword m = J ? E[0].n_cols : 0, n2 = m * (m + 1) / 2;
  if ((uword) group.size() != n || base.n_rows < 1 + m + n2) Rcpp::stop("logit_score: incompatible dimensions");
  for (uword j = 0; j < J; ++j) if (E[j].n_rows != n || E[j].n_cols != m) Rcpp::stop("logit_score: incompatible dimensions");
  check_units(group, n_group);
  std::vector<double> e(m * J), He(m);
  for (uword r = 0; r < n; ++r) {
    if (group[r] == NA_INTEGER) continue;
    const double f = freq.n_elem ? freq[r] : 1.0, *b = base.colptr(r), *g = b + 1, *h = g + m;
    double* o = out.colptr(group[r] - 1);
    o[0] += f * b[0];
    for (uword j = 0; j < J; ++j) {
      double s = 0.0;
      for (uword i = 0; i < m; ++i) { e[i + m * j] = E[j](r, i); s += g[i] * e[i + m * j]; }
      o[1 + j] += f * s;
    }
    if (!hess) continue;
    double* H = o + 1 + J;
    for (uword i = 0; i < J; ++i) for (uword j = 0; j <= i; ++j, ++H) *H += f * quad(h, &e[m * i], &e[m * j], m);
  }
  return out.t();
}

// Variability of the score in the formula of Louis: sum_u [ sum_q w s s' - (sum_q w s)(sum_q w s)' / size_u ]. x holds
// the scores, parameters x nodes x units.
// The units are always split into 32 pieces that are then summed in order, so the result does not depend on the number of
// threads
namespace {
struct LouisCross : public RcppParallel::Worker {
  const arma::cube& x;
  const arma::mat& W;
  const arma::vec& size;
  std::vector<arma::mat>& part;
  LouisCross(const arma::cube& x_, const arma::mat& W_, const arma::vec& size_, std::vector<arma::mat>& part_)
      : x(x_), W(W_), size(size_), part(part_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const uword U = W.n_rows, Q = W.n_cols, p = x.n_rows;
    std::vector<double> total(p);
    for (std::size_t b = begin; b < end; ++b) {
      arma::mat& H = part[b];
      H.zeros(p, p);
      auto add = [&](const double* v, double w) {
        for (uword i = 0; i < p; ++i) {
          const double a = w * v[i];
          if (a == 0.0) continue;
          double* h = H.colptr(i);
          for (uword j = 0; j <= i; ++j) h[j] += a * v[j];
        }
      };
      for (uword u = U * b / part.size(); u < U * (b + 1) / part.size(); ++u) {
        std::fill(total.begin(), total.end(), 0.0);
        for (uword q = 0; q < Q; ++q) {
          const double w = W(u, q), *v = x.slice_memptr(u) + p * q;
          if (w == 0.0) continue;
          for (uword i = 0; i < p; ++i) total[i] += w * v[i];
          add(v, w);
        }
        add(total.data(), -1.0 / size[u]);
      }
    }
  }
};
}  // namespace

static arma::mat louis_sum(const arma::cube& x, const arma::mat& W, const arma::vec& size) {
  std::vector<arma::mat> part(32);
  LouisCross w(x, W, size, part);
  RcppParallel::parallelFor(0, part.size(), w, 1);
  arma::mat H(x.n_rows, x.n_rows, arma::fill::zeros);
  for (const arma::mat& y : part) H += y;
  return arma::symmatu(H);
}

// The rows of S are units x nodes (units run first)
// [[Rcpp::export(.louis_cross)]]
arma::mat louis_cross(const arma::mat& S, const arma::mat& W, const arma::vec& size) {
  const uword U = W.n_rows, Q = W.n_cols, p = S.n_cols;
  if (S.n_rows != W.n_elem || size.n_elem != U) Rcpp::stop("louis_cross: incompatible dimensions");
  arma::cube x(p, Q, U);
  for (uword j = 0; j < p; ++j) for (uword q = 0; q < Q; ++q) {
    const double* s = S.colptr(j) + q * U;
    for (uword u = 0; u < U; ++u) x(j, q, u) = s[u];
  }
  return louis_sum(x, W, size);
}

// Complete-data scores: each unit, each node, each parameter. One job is one declaration with one set of parameters; the
// parameters in a set each govern different rows (col).
// The derivative of the predictor g0 + G t of a row in its own parameter is dg0 + dG t. Normal rows also have the
// derivative of the standard deviation, dls = d log(sd)
namespace {
struct NodeScore : public RcppParallel::Worker {
  const int kind;
  const arma::vec &y, &a1, &g0, &dg0, &dls, &freq;
  const arma::mat &G, &dG;
  const int *unit, *col;
  const arma::cube& X;  // nodes x dimensions x units
  arma::cube& out;
  NodeScore(int kind_, const arma::vec& y_, const arma::vec& a1_, const arma::vec& g0_, const arma::mat& G_, const arma::vec& dg0_,
           const arma::mat& dG_, const arma::vec& dls_, const int* unit_, const int* col_, const arma::vec& freq_, const arma::cube& X_,
           arma::cube& out_)
      : kind(kind_), y(y_), a1(a1_), g0(g0_), dg0(dg0_), dls(dls_), freq(freq_), G(G_), dG(dG_), unit(unit_), col(col_), X(X_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const uword D = G.n_cols, p = out.n_rows;
    const int m = end - begin;
    std::vector<double> eta(m), de(m), v(m);
    for (uword r = 0; r < y.n_elem; ++r) {
      const uword u = unit_at(unit, r);
      if (u == none || col[r] == NA_INTEGER) continue;
      const arma::mat& x = X.slice(X.n_slices == 1 ? 0 : u);
      for (int j = 0; j < m; ++j) { eta[j] = g0[r]; de[j] = dg0[r]; }
      for (uword d = 0; d < D; ++d) {
        const double g = G(r, d), h = dG(r, d), *t = x.colptr(d) + begin;
        for (int j = 0; j < m; ++j) { eta[j] += g * t[j]; de[j] += h * t[j]; }
      }
      const double f = freq.n_elem ? freq[r] : 1.0;
      if (kind == 2) {
        const double prec = 1.0 / (a1[r] * a1[r]), ds = dls.n_elem ? dls[r] : 0.0;
        for (int j = 0; j < m; ++j) { const double e = y[r] - eta[j]; de[j] = e * prec * de[j] + (e * e * prec - 1.0) * ds; }
      } else {
        exp_neg_abs(eta.data(), v.data(), m);
        for (int j = 0; j < m; ++j) {
          const double k = 1.0 / (1.0 + v[j]);
          de[j] *= y[r] - a1[r] * (eta[j] > 0 ? k : v[j] * k);
        }
      }
      double* o = out.slice_memptr(u) + (col[r] - 1) + p * begin;
      for (int j = 0; j < m; ++j) if (std::isfinite(de[j])) o[p * j] += f * de[j];
    }
  }
};
}  // namespace

// [[Rcpp::export(.louis_scores)]]
arma::mat louis_scores(const Rcpp::List& tasks, const arma::cube& X, const arma::mat& W, const arma::vec& size, int p) {
  const uword U = W.n_rows, Q = W.n_cols, D = X.n_cols;
  if (X.n_rows != Q || (X.n_slices != 1 && X.n_slices != U) || size.n_elem != U) Rcpp::stop("louis_scores: incompatible dimensions");
  arma::cube x(p, Q, U, arma::fill::zeros);
  for (R_xlen_t k = 0; k < tasks.size(); ++k) {
    const Rcpp::List t = tasks[k];
    auto vec = [&t](const char* name) { return Rcpp::as<arma::vec>(t[name]); };
    const arma::vec y = vec("y"), a1 = vec("a1"), g0 = vec("g0"), dg0 = vec("dg0"), dls = vec("dls"), freq = vec("freq");
    const arma::mat G = Rcpp::as<arma::mat>(t["G"]), dG = Rcpp::as<arma::mat>(t["dG"]);
    const Rcpp::IntegerVector unit = Rcpp::as<Rcpp::IntegerVector>(t["unit"]), col = Rcpp::as<Rcpp::IntegerVector>(t["col"]);
    const uword n = y.n_elem;
    if (a1.n_elem != n || g0.n_elem != n || dg0.n_elem != n || G.n_rows != n || dG.n_rows != n || G.n_cols != D || dG.n_cols != D ||
        (uword) unit.size() != n || (uword) col.size() != n || (dls.n_elem != 0 && dls.n_elem != n) || (freq.n_elem != 0 && freq.n_elem != n)) {
      Rcpp::stop("louis_scores: incompatible dimensions");
    }
    check_units(unit, U);
    check_units(col, p);
    NodeScore w(Rcpp::as<int>(t["kind"]), y, a1, g0, G, dg0, dG, dls, unit.begin(), col.begin(), freq, X, x);
    RcppParallel::parallelFor(0, Q, w, 8);
  }
  return louis_sum(x, W, size);
}

// Expands units x merged nodes back to units x nodes
// [[Rcpp::export(.unfold)]]
arma::mat unfold(const arma::mat& L, const Rcpp::IntegerVector& map) {
  arma::mat out(L.n_rows, map.size());
  for (uword q = 0; q < (uword) map.size(); ++q) out.col(q) = L.col(map[q] - 1);
  return out;
}

// Base point of the logit rows. z = (1, t_1, ..., t_D), m = D + 1, one row of data per column:
//   1 value, m E[(y - s p) z], m(m+1)/2 E[s p q z z'], m(m+1)(m+2)/6 E[s p q (1 - 2 p) z z z],
//   m(m+1)/2 E[omega z z'] (omega is the PG mean); all expectations are over the node weights
// pg_only: compute only the moments of omega (the others are 0), for normal blocks
namespace {
struct LogitBase : public RcppParallel::Worker {
  const arma::vec &y, &size, &g0;
  const arma::mat &G, &W;
  const int* unit;
  const arma::cube& X;
  const bool pg_only;
  arma::mat& out;
  LogitBase(const arma::vec& y_, const arma::vec& size_, const arma::vec& g0_, const arma::mat& G_, const int* unit_,
            const arma::cube& X_, const arma::mat& W_, bool pg, arma::mat& out_)
      : y(y_), size(size_), g0(g0_), G(G_), W(W_), unit(unit_), X(X_), pg_only(pg), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const int Q = X.n_rows, D = G.n_cols, m = D + 1, n2 = m * (m + 1) / 2, n3 = m * (m + 1) * (m + 2) / 6;
    std::vector<double> eta(Q), v(Q), lg(Q), w1(Q), w2(Q), w3(Q), wo(Q), t1(Q), t2(Q), one(Q, 1.0);
    std::vector<const double*> z(m);
    z[0] = one.data();
    // The sum is split into four lanes, otherwise the compiler cannot vectorize it
    auto dot = [Q](const double* a, const double* b) {
      double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
      int q = 0;
      for (; q + 4 <= Q; q += 4) { s0 += a[q] * b[q]; s1 += a[q + 1] * b[q + 1]; s2 += a[q + 2] * b[q + 2]; s3 += a[q + 3] * b[q + 3]; }
      for (; q < Q; ++q) s0 += a[q] * b[q];
      return (s0 + s1) + (s2 + s3);
    };
    for (std::size_t r = begin; r < end; ++r) {
      const uword u = unit_at(unit, r);
      if (u == none) continue;
      const double s = size[size.n_elem == 1 ? 0 : r], yr = y[r], *w = W.colptr(u);
      const arma::mat& x = X.slice(X.n_slices == 1 ? 0 : u);
      double *o = out.colptr(r), *g = o + 1, *h = g + m, *c = h + n2, *om = c + n3;
      for (int d = 0; d < D; ++d) z[d + 1] = x.colptr(d);
      for (int q = 0; q < Q; ++q) eta[q] = g0[r];
      for (int d = 0; d < D; ++d) { const double gd = G(r, d); for (int q = 0; q < Q; ++q) eta[q] += gd * z[d + 1][q]; }
      exp_neg_abs(eta.data(), v.data(), Q);
      for (int q = 0; q < Q; ++q) {
        const double a = eta[q] < 0 ? -eta[q] : eta[q], e2 = a * a, k = 1.0 / (1.0 + v[q]);
        const double near0 = 0.25 - e2 / 48.0 * (1.0 - e2 / 10.0 * (1.0 - 17.0 * e2 / 168.0));
        const double far0 = (1.0 - v[q]) * k / (2.0 * (a < 0.05 ? 0.05 : a));
        wo[q] = w[q] * s * (a < 0.05 ? near0 : far0);
      }
      if (!pg_only) {
        log_one_plus(v.data(), lg.data(), Q);
        for (int q = 0; q < Q; ++q) {
          const double e = eta[q], k = 1.0 / (1.0 + v[q]), vk = v[q] * k;
          lg[q] = yr * e - s * ((e > 0 ? e : 0.0) + lg[q]);
          w1[q] = w[q] * (e > 0 ? (yr - s) + s * vk : yr - s * vk);
          w2[q] = w[q] * s * vk * k;
          w3[q] = w2[q] * (e > 0 ? (v[q] - 1.0) * k : (1.0 - v[q]) * k);
        }
        o[0] = dot(w, lg.data());
      }
      int i2 = 0, i3 = 0;
      for (int i = 0; i < m; ++i) {
        if (!pg_only) g[i] = dot(w1.data(), z[i]);
        for (int j = 0; j <= i; ++j, ++i2) {
          for (int q = 0; q < Q; ++q) t1[q] = z[i][q] * z[j][q];
          om[i2] = dot(wo.data(), t1.data());
          if (pg_only) continue;
          h[i2] = dot(w2.data(), t1.data());
          for (int q = 0; q < Q; ++q) t2[q] = w3[q] * t1[q];
          for (int l = 0; l <= j; ++l, ++i3) c[i3] = dot(t2.data(), z[l]);
        }
      }
    }
  }
};
}  // namespace

// [[Rcpp::export(.logit_base)]]
arma::mat logit_base(const arma::vec& y, const arma::vec& size, const arma::vec& g0, const arma::mat& G,
                     const Rcpp::IntegerVector& unit, const arma::cube& X, const arma::mat& W, bool pg_only) {
  const uword n = y.n_elem, m = G.n_cols + 1;
  if (g0.n_elem != n || G.n_rows != n || (uword) unit.size() != n || X.n_cols != G.n_cols || X.n_rows != W.n_rows ||
      (X.n_slices != 1 && X.n_slices != W.n_cols) || (size.n_elem != 1 && size.n_elem != n)) Rcpp::stop("logit_base: incompatible dimensions");
  check_units(unit, W.n_cols);
  arma::mat out(1 + m + m * (m + 1) + m * (m + 1) * (m + 2) / 6, n, arma::fill::zeros);
  LogitBase w(y, size, g0, G, unit.begin(), X, W, pg_only, out);
  RcppParallel::parallelFor(0, n, w, 512);
  return out;
}

// All values of every vector are finite
// [[Rcpp::export(.all_finite)]]
bool all_finite(const Rcpp::List& x) {
  for (R_xlen_t k = 0; k < x.size(); ++k) {
    if (TYPEOF(x[k]) != REALSXP) Rcpp::stop("all_finite: expected doubles");
    const double* v = REAL(x[k]);
    const R_xlen_t n = XLENGTH(x[k]);
    double s = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) s += v[i] * 0.0;
    if (s != 0.0) return false;
  }
  return true;
}

// Values near the base point: difference of the coefficients d = (g0, G) - base. When eta of any row may differ by more
// than limit, it returns length 0 and the caller changes the base point.
// top is the largest absolute value of the nodes in each dimension
// [[Rcpp::export(.logit_near)]]
Rcpp::NumericVector logit_near(const arma::mat& B, const arma::vec& b0, const arma::mat& bG, const arma::vec& g0, const arma::mat& G,
                               const arma::vec& top, double limit) {
  const uword n = B.n_cols, D = G.n_cols, m = D + 1, n2 = m * (m + 1) / 2;
  if (b0.n_elem != n || g0.n_elem != n || bG.n_rows != n || G.n_rows != n || bG.n_cols != D || top.n_elem != D) Rcpp::stop("logit_near: incompatible dimensions");
  Rcpp::NumericVector out(n);
  std::vector<double> d(m);
  for (uword r = 0; r < n; ++r) {
    d[0] = g0[r] - b0[r];
    double size = std::fabs(d[0]);
    for (uword j = 0; j < D; ++j) { d[j + 1] = G(r, j) - bG(r, j); size += std::fabs(d[j + 1]) * top[j]; }
    if (!(size <= limit)) return Rcpp::NumericVector(0);
    const double *o = B.colptr(r), *g = o + 1, *h = g + m, *c = h + n2;
    if (size == 0.0) { out[r] = o[0]; continue; }
    double f1 = 0.0, f2 = 0.0, f3 = 0.0;
    uword i2 = 0, i3 = 0;
    for (uword i = 0; i < m; ++i) {
      f1 += g[i] * d[i];
      for (uword j = 0; j <= i; ++j, ++i2) {
        const double dd = d[i] * d[j];
        f2 += (i == j ? 1.0 : 2.0) * h[i2] * dd;
        for (uword l = 0; l <= j; ++l, ++i3) f3 += (i == j && j == l ? 1.0 : (i == j || j == l) ? 3.0 : 6.0) * c[i3] * dd * d[l];
      }
    }
    out[r] = o[0] + (f1 - f2 / 2.0 - f3 / 6.0);
  }
  return out;
}

// Expected contribution of logit rows to a normal block, from the PG moments at the base point.
// eta = A + C t + (B + D t) x; the base point must be at the current x
// [[Rcpp::export(.logit_block)]]
Rcpp::List logit_block(const arma::mat& base, const arma::vec& y, const arma::vec& size, const arma::vec& A, const arma::vec& B,
                       const arma::mat& C, const arma::mat& Dm, const Rcpp::IntegerVector& unit, const arma::mat& M) {
  const uword n = y.n_elem, D = C.n_cols, m = D + 1, at = 1 + m + m * (m + 1) / 2 + m * (m + 1) * (m + 2) / 6;
  if (base.n_cols != n || base.n_rows != at + m * (m + 1) / 2 || A.n_elem != n || B.n_elem != n || C.n_rows != n || Dm.n_rows != n ||
      Dm.n_cols != D || (uword) unit.size() != n || M.n_rows < 1 + D) Rcpp::stop("logit_block: incompatible dimensions");
  check_units(unit, M.n_cols);
  Rcpp::NumericVector prec(n), num(n);
  std::vector<double> a(m), b(m);
  for (uword r = 0; r < n; ++r) {
    const uword u = unit_at(unit.begin(), r);
    if (u == none) continue;
    a[0] = A[r];
    b[0] = B[r];
    double bz = b[0];
    for (uword d = 0; d < D; ++d) { a[d + 1] = C(r, d); b[d + 1] = Dm(r, d); bz += b[d + 1] * M(1 + d, u); }
    const double* om = base.colptr(r) + at;
    prec[r] = quad(om, b.data(), b.data(), m);
    num[r] = (y[r] - size[size.n_elem == 1 ? 0 : r] / 2.0) * bz * M(0, u) - quad(om, a.data(), b.data(), m);
  }
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// Which rows have coefficients that changed since the last time (counted from 1). Returns NULL for more than most rows
// [[Rcpp::export(.changed_rows)]]
SEXP changed_rows(const Rcpp::List& old, const Rcpp::List& now, int n, int most) {
  std::vector<char> hit(n, 0);
  int count = 0;
  for (R_xlen_t k = 0; k < now.size(); ++k) {
    const Rcpp::NumericVector a = old[k], b = now[k];
    if (a.size() != b.size()) return R_NilValue;
    if (a.begin() == b.begin()) continue;
    const bool by_row = b.size() > 0 && b.size() % n == 0;
    for (R_xlen_t i = 0; i < b.size(); ++i) {
      if (a[i] == b[i]) continue;
      if (!by_row) return R_NilValue;
      char& h = hit[i % n];
      if (!h) { h = 1; if (++count > most) return R_NilValue; }
    }
  }
  Rcpp::IntegerVector out(count);
  for (int i = 0, j = 0; i < n; ++i) if (hit[i]) out[j++] = i + 1;
  return out;
}

// Log marginal of each unit and posterior weights of the nodes (rows are units). When the largest value is not finite,
// the log marginal is -Inf and the weights are 0
// [[Rcpp::export(.node_posterior)]]
Rcpp::List node_posterior(const arma::mat& J, bool want_weights) {
  const uword U = J.n_rows, Q = J.n_cols;
  arma::vec top(U), sum(U, arma::fill::zeros), lm(U);
  top.fill(-arma::datum::inf);
  std::vector<char> bad(U, 0);
  for (uword q = 0; q < Q; ++q) {
    const double* j = J.colptr(q);
    for (uword u = 0; u < U; ++u) { if (std::isnan(j[u])) bad[u] = 1; else if (j[u] > top[u]) top[u] = j[u]; }
  }
  for (uword u = 0; u < U; ++u) if (!std::isfinite(top[u])) bad[u] = 1;
  for (uword q = 0; q < Q; ++q) {
    const double* j = J.colptr(q);
    for (uword u = 0; u < U; ++u) if (!bad[u]) sum[u] += std::exp(j[u] - top[u]);
  }
  for (uword u = 0; u < U; ++u) lm[u] = bad[u] ? -arma::datum::inf : top[u] + std::log(sum[u]);
  arma::mat W(want_weights ? U : 0, want_weights ? Q : 0, arma::fill::zeros);
  if (want_weights) for (uword q = 0; q < Q; ++q) {
    const double* j = J.colptr(q);
    for (uword u = 0; u < U; ++u) if (!bad[u]) W(u, q) = std::exp(j[u] - lm[u]);
  }
  return Rcpp::List::create(Rcpp::Named("log_marginal") = Rcpp::NumericVector(lm.begin(), lm.end()), Rcpp::Named("weights") = W);
}

// Mode and curvature of each unit, with the nodes put in place (the analytic version of adapt_setup_numeric()). Only for
// logit and normal rows: the log joint density is concave, so Newton's method with step halving always reaches the only
// mode.
// Each element of parts is one declaration: kind, y, a1 (size or sd), g0, G, unit, freq (length 0 means all 1)
// order is the order of the dimensions: a later dimension gets its nodes on its conditional distribution given the
// earlier ones
// Returns NULL when the mode is not reached (curvature not positive definite, a value not finite)
// [[Rcpp::export(.place_concave)]]
SEXP place_concave(const Rcpp::List& parts, const arma::mat& start, const arma::mat& Z, const Rcpp::IntegerVector& order, int max_iter) {
  const uword U = start.n_rows, D = start.n_cols, Q = Z.n_rows;
  struct Part { int kind; arma::vec y, a1, g0; arma::mat G; Rcpp::IntegerVector unit; arma::vec freq; };
  std::vector<Part> P;
  std::vector<uword> begin(U + 1, 0);
  for (R_xlen_t k = 0; k < parts.size(); ++k) {
    const Rcpp::List p = parts[k];
    P.push_back({Rcpp::as<int>(p["kind"]), Rcpp::as<arma::vec>(p["y"]), Rcpp::as<arma::vec>(p["a1"]), Rcpp::as<arma::vec>(p["g0"]),
      Rcpp::as<arma::mat>(p["G"]), Rcpp::as<Rcpp::IntegerVector>(p["unit"]), Rcpp::as<arma::vec>(p["freq"])});
    const Part& q = P.back();
    if (q.g0.n_elem != q.y.n_elem || q.G.n_rows != q.y.n_elem || q.G.n_cols != D || (uword) q.unit.size() != q.y.n_elem ||
        q.a1.n_elem != q.y.n_elem) Rcpp::stop("place_concave: incompatible dimensions");
    check_units(q.unit, U);
    for (uword r = 0; r < q.y.n_elem; ++r) { const uword u = unit_at(q.unit.begin(), r); if (u != none) ++begin[u + 1]; }
  }
  // The rows of each unit are put together: kind, y, size or precision, g0, frequency, G
  for (uword u = 0; u < U; ++u) begin[u + 1] += begin[u];
  const uword wide = 5 + D;
  std::vector<double> row(begin[U] * wide);
  std::vector<uword> at(begin.begin(), begin.end() - 1);
  for (const Part& q : P) for (uword r = 0; r < q.y.n_elem; ++r) {
    const uword u = unit_at(q.unit.begin(), r);
    if (u == none) continue;
    double* o = row.data() + wide * at[u]++;
    o[0] = q.kind; o[1] = q.y[r]; o[2] = q.kind == 2 ? 1.0 / (q.a1[r] * q.a1[r]) : q.a1[r]; o[3] = q.g0[r];
    o[4] = q.freq.n_elem ? q.freq[r] : 1.0;
    for (uword d = 0; d < D; ++d) o[5 + d] = q.G(r, d);
  }
  arma::cube nodes(U, Q, D);
  arma::vec log_det(U);
  arma::vec x(D), xn(D), g(D), step(D);
  arma::mat H(D, D), L(D, D);
  auto value = [&](uword u, const arma::vec& t, bool deriv) {
    double f = 0.0;
    if (deriv) { g.zeros(); H.zeros(); }
    for (uword r = begin[u]; r < begin[u + 1]; ++r) {
      const double* o = row.data() + wide * r;
      double e = o[3], d1, d2;
      for (uword d = 0; d < D; ++d) e += o[5 + d] * t[d];
      if (o[0] == 2.0) {
        const double z = o[1] - e;
        f -= 0.5 * o[4] * o[2] * z * z;
        d1 = o[4] * o[2] * z; d2 = o[4] * o[2];
      } else {
        const double v = std::exp(-std::fabs(e)), k = 1.0 / (1.0 + v);
        f += o[4] * (o[1] * e - o[2] * ((e > 0 ? e : 0.0) + std::log1p(v)));
        d1 = o[4] * (e > 0 ? (o[1] - o[2]) + o[2] * v * k : o[1] - o[2] * v * k);
        d2 = o[4] * o[2] * v * k * k;
      }
      if (!deriv) continue;
      for (uword i = 0; i < D; ++i) {
        g[i] += d1 * o[5 + i];
        for (uword j = 0; j <= i; ++j) H(i, j) += d2 * o[5 + i] * o[5 + j];
      }
    }
    return f;
  };
  // H = L L'. A matrix that is almost singular after scaling to a unit diagonal is not accepted
  auto factor = [&](const arma::mat& A) {
    for (uword i = 0; i < D; ++i) {
      if (!(A(i, i) > 0) || !std::isfinite(A(i, i))) return false;
      for (uword j = 0; j <= i; ++j) {
        double s = A(i, j);
        for (uword k = 0; k < j; ++k) s -= L(i, k) * L(j, k);
        if (i == j) { if (!(s > 1e-6 * A(i, i))) return false; L(i, i) = std::sqrt(s); }
        else L(i, j) = s / L(j, j);
      }
    }
    return true;
  };
  const arma::vec half = 0.5 * arma::sum(arma::square(Z), 1);
  arma::mat V(D, D), Vo(D, D);
  for (uword u = 0; u < U; ++u) {
    for (uword d = 0; d < D; ++d) x[d] = start(u, d);
    double f = value(u, x, true);
    bool done = false;
    for (int it = 0; it < max_iter; ++it) {
      if (!std::isfinite(f) || !factor(H)) return R_NilValue;
      for (uword i = 0; i < D; ++i) { step[i] = g[i]; for (uword k = 0; k < i; ++k) step[i] -= L(i, k) * step[k]; step[i] /= L(i, i); }
      double size = 0.0;
      for (uword i = 0; i < D; ++i) size += step[i] * step[i];
      if (done) break;
      for (uword i = D; i-- > 0;) { for (uword k = i + 1; k < D; ++k) step[i] -= L(k, i) * step[k]; step[i] /= L(i, i); }
      // size is the squared length of the Newton step in units of the posterior standard deviation. After the last step the
      // curvature is updated once more, then it stops
      const bool last = size < 1e-10;
      double t = 1.0, fn = 0.0;
      bool up = false;
      for (int half_step = 0; half_step < 40; ++half_step, t /= 2.0) {
        for (uword d = 0; d < D; ++d) xn[d] = x[d] + t * step[d];
        fn = value(u, xn, false);
        if (std::isfinite(fn) && (last || fn >= f - 1e-12)) { up = true; break; }
      }
      if (!up) return R_NilValue;
      x = xn;
      f = value(u, x, true);
      done = last;
    }
    if (!done || !factor(H)) return R_NilValue;
    // V = inverse of H
    for (uword c = 0; c < D; ++c) {
      for (uword i = 0; i < D; ++i) { step[i] = i == c; for (uword k = 0; k < i; ++k) step[i] -= L(i, k) * step[k]; step[i] /= L(i, i); }
      for (uword i = D; i-- > 0;) { for (uword k = i + 1; k < D; ++k) step[i] -= L(k, i) * step[k]; step[i] /= L(i, i); }
      for (uword i = 0; i < D; ++i) V(i, c) = step[i];
    }
    for (uword i = 0; i < D; ++i) for (uword j = 0; j < D; ++j) Vo(i, j) = V(order[i] - 1, order[j] - 1);
    if (!factor(Vo)) return R_NilValue;
    log_det[u] = 0.0;
    for (uword i = 0; i < D; ++i) {
      log_det[u] += std::log(L(i, i));
      const uword d = order[i] - 1;
      for (uword q = 0; q < Q; ++q) {
        double s = x[d];
        for (uword j = 0; j <= i; ++j) s += L(i, j) * Z(q, order[j] - 1);
        nodes(u, q, d) = s;
      }
    }
  }
  arma::mat log_base(U, Q);
  for (uword q = 0; q < Q; ++q) for (uword u = 0; u < U; ++u) log_base(u, q) = -log_det[u] - D * libjaba::log_sqrt_2pi - half[q];
  return Rcpp::List::create(Rcpp::Named("nodes") = nodes, Rcpp::Named("log_base") = log_base);
}
