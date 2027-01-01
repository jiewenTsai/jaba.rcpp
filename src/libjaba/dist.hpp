// 常用分配的對數密度（逐元素，不配置記憶體）。給融合迴圈用：在 C++ 裡邊算線性預測式邊算概似，
// 不必先在 R 展開「列 × 節點」的陣列。需要常態分配函數的版本以後端 B 為樣板參數，
// R 後端下數值和 stats::d*() 相同（同一個 Rmath 函數）。
#ifndef LIBJABA_DIST_HPP
#define LIBJABA_DIST_HPP

#include <cmath>
#include "math.hpp"

namespace libjaba {

constexpr double log_sqrt_2pi = 0.918938533204672741780329736406;

inline double lpdf_normal(double x, double mu, double sd) {
  if (!(sd > 0)) return sd == 0 && x == mu ? std::numeric_limits<double>::infinity() : neg_inf;
  const double z = (x - mu) / sd;
  return -(log_sqrt_2pi + 0.5 * z * z + std::log(sd));
}

// 二項，以 logit 參數化：lchoose(size, x) + x eta - size log(1 + exp(eta))。lc 可先算好傳入
inline double lpmf_binomial_logit(double x, double size, double eta, double lc = 0.0) {
  return lc + x * eta - size * softplus(eta);
}

// probit 二元：log Phi(eta)（x = 1）或 log Phi(-eta)（x = 0）
template <class B>
inline double lpmf_bernoulli_probit(double x, double eta) {
  return B::pnorm(x > 0.5 ? eta : -eta, true, true);
}

// probit 上尾 Mills 比減去 m：r(m) - m = phi(m) / Phi(-m) - m > 0（m >= 8 用 Laplace 連分數，無相消與溢位）
inline double probit_tail_delta(double m) {
  if (!std::isfinite(m)) return 0.0;
  double acc = 0.0;
  for (int k = 16; k >= 1; --k) acc = (double) k / (m + acc);
  return acc;
}

// probit 擴充變數的條件平均 E[z | y, eta]（截斷常態平均，極端反向尾端保持嚴格正負號且不產生 NaN）
template <class B>
inline double probit_latent_mean(double y, double eta) {
  if (y > 0.5) {
    if (eta < -8.0) return probit_tail_delta(-eta);
    return eta + std::exp(B::dnorm(eta, true) - B::pnorm(eta, true, true));
  }
  if (eta > 8.0) return -probit_tail_delta(eta);
  return eta - std::exp(B::dnorm(eta, true) - B::pnorm(-eta, true, true));
}

// ---- 尾端穩定的版本（數值作法和 lumos 的 td_* 相同，torch 層與 C++ 層結果一致）----

// log(1 - exp(a))，a <= 0（Mächler 2012，在 -log 2 分段）
inline double log1mexp(double a) {
  return a > -0.6931471805599453 ? std::log(-std::expm1(a)) : std::log1p(-std::exp(a));
}

// log(Phi(b) - Phi(a))，a < b，可為 ±Inf。a + b > 0 時用對稱性翻到左半，避免 log Phi 下溢
template <class B>
inline double log_ndtr_diff(double a, double b) {
  if (!(b > a)) return neg_inf;
  if (std::isinf(a) && std::isinf(b)) return 0.0;
  if (std::isinf(a)) return B::pnorm(b, true, true);
  if (std::isinf(b)) return B::pnorm(-a, true, true);
  double hi = b, lo = a;
  if (a + b > 0) {
    hi = -a;
    lo = -b;
  }
  const double lh = B::pnorm(hi, true, true), ll = B::pnorm(lo, true, true);
  if (!std::isfinite(lh)) return neg_inf;
  const double diff = ll - lh;
  return diff >= 0.0 ? neg_inf : lh + log1mexp(diff);
}

}  // namespace libjaba
#endif
