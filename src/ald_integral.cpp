// 分位數模型的邊際概似（R/quantile_marginal.R）：速度 w ~ N(0, v) 積分掉，每一列是 ALD(b_r + w; q_r, 尺度 1 / g_r)。
// 對數概似對 w 是分段直線，折點在 -b_r，所以積分是每段 exp(alpha w + beta) N(w; 0, v) 的常態面積差之和。
// 公式與 birtRcpp 的 src/marginal.cpp 相同，另外允許每列有自己的 q 與尺度
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>

// log(Phi(b) - Phi(a))，a < b，兩邊的尾巴都準
static double log_area(double a, double b) {
  if (a > 0) {
    const double la = R::pnorm(a, 0.0, 1.0, 0, 1), lb = R::pnorm(b, 0.0, 1.0, 0, 1);
    return la + std::log1p(-std::exp(lb - la));
  }
  const double la = R::pnorm(a, 0.0, 1.0, 1, 1), lb = R::pnorm(b, 0.0, 1.0, 1, 1);
  return lb + std::log1p(-std::exp(la - lb));
}

// B：列 × 節點。g：每列的 1 / 尺度，q：每列的分位數。row：照人排好的列編號，start：每人第一列的位置（長度人數 + 1）。
// v：每人的變異數。回傳 人 × 節點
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
        // w 在所有折點的左邊：每個殘差都是負的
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
