// Marginal likelihood of the quantile models (R/quantile_marginal.R): the speed w ~ N(0, v) is integrated out, and each
// row is ALD(b_r + w; q_r, scale 1 / g_r).
// The log-likelihood is piecewise linear in w with kinks at -b_r, so the integral is the sum over the pieces of
// exp(alpha w + beta) N(w; 0, v), each a difference of normal areas.
// The formula is the one in src/marginal.cpp of birtRcpp, but here each row may have its own q and scale
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>

// log(Phi(b) - Phi(a)), a < b, accurate in both tails
static double log_area(double a, double b) {
  if (a > 0) {
    const double la = R::pnorm(a, 0.0, 1.0, 0, 1), lb = R::pnorm(b, 0.0, 1.0, 0, 1);
    return la + std::log1p(-std::exp(lb - la));
  }
  const double la = R::pnorm(a, 0.0, 1.0, 1, 1), lb = R::pnorm(b, 0.0, 1.0, 1, 1);
  return lb + std::log1p(-std::exp(la - lb));
}

// B: rows x nodes. g: 1 / scale of each row, q: quantile of each row. row: row numbers sorted by person, start: position
// of the first row of each person (length number of persons + 1).
// v: variance of each person. Returns persons x nodes
// [[Rcpp::export(.ald_speed_loglik)]]
Rcpp::NumericMatrix ald_speed_loglik(const Rcpp::NumericMatrix& B, const Rcpp::NumericVector& g, const Rcpp::NumericVector& q,
                                     const Rcpp::IntegerVector& row, const Rcpp::IntegerVector& start, const Rcpp::NumericVector& v) {
  const int N = start.size() - 1, Q = B.ncol();
  Rcpp::NumericMatrix out(N, Q);
  std::vector<int> ord;
  std::vector<double> L;
  for (int k = 0; k < Q; ++k) {
    for (int i = 0; i < N; ++i) {
      const int from = start[i], n = start[i + 1] - from;
      if (n == 0) continue;
      const double sd = std::sqrt(v[i]);
      ord.resize(n);
      L.assign(n + 1, R_NegInf);
      double alpha = 0.0, beta = 0.0;
      for (int j = 0; j < n; ++j) {
        const int r = row[from + j];
        ord[j] = r;
        // w is to the left of all kinks: every residual is negative
        alpha += (1.0 - q[r]) * g[r];
        beta += (1.0 - q[r]) * g[r] * B(r, k);
      }
      std::sort(ord.begin(), ord.end(), [&](int x, int y) { return B(x, k) > B(y, k); });
      double top = R_NegInf;
      for (int j = 0; j <= n; ++j) {
        if (j > 0) {
          const int r = ord[j - 1];
          alpha -= g[r];
          beta -= g[r] * B(r, k);
        }
        const double m = alpha * v[i];
        const double a = j == 0 ? R_NegInf : (-B(ord[j - 1], k) - m) / sd;
        const double b = j == n ? R_PosInf : (-B(ord[j], k) - m) / sd;
        if (b > a) L[j] = beta + alpha * alpha * v[i] / 2.0 + log_area(a, b);
        if (L[j] > top) top = L[j];
      }
      double sum = 0.0;
      for (int j = 0; j <= n; ++j) sum += std::exp(L[j] - top);
      out(i, k) = top + std::log(sum);
    }
  }
  return out;
}
