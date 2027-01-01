// Log densities of common distributions (elementwise, without allocating memory). For fused loops: the linear
// predictor and the likelihood are computed together in C++, without first expanding a "rows x nodes" array in R.
// Versions that need the normal distribution function take the backend B as a template parameter; with the R backend
// the values equal those of stats::d*() (the same Rmath functions).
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

// Binomial with the logit parameter: lchoose(size, x) + x eta - size log(1 + exp(eta)). lc may be computed in advance and
// passed in
inline double lpmf_binomial_logit(double x, double size, double eta, double lc = 0.0) {
  return lc + x * eta - size * softplus(eta);
}

// Binary probit: log Phi(eta) (x = 1) or log Phi(-eta) (x = 0)
template <class B>
inline double lpmf_bernoulli_probit(double x, double eta) {
  return B::pnorm(x > 0.5 ? eta : -eta, true, true);
}

// Upper tail Mills ratio of the probit minus m: r(m) - m = phi(m) / Phi(-m) - m > 0 (m >= 8 uses the Laplace continued
// fraction, without cancellation or overflow)
inline double probit_tail_delta(double m) {
  if (!std::isfinite(m)) return 0.0;
  double acc = 0.0;
  for (int k = 16; k >= 1; --k) acc = (double) k / (m + acc);
  return acc;
}

// Conditional mean E[z | y, eta] of the probit augmentation variable (mean of a truncated normal; in the extreme opposite
// tail it keeps its strict sign and gives no NaN)
template <class B>
inline double probit_latent_mean(double y, double eta) {
  if (y > 0.5) {
    if (eta < -8.0) return probit_tail_delta(-eta);
    return eta + std::exp(B::dnorm(eta, true) - B::pnorm(eta, true, true));
  }
  if (eta > 8.0) return -probit_tail_delta(eta);
  return eta - std::exp(B::dnorm(eta, true) - B::pnorm(-eta, true, true));
}

// ---- Versions stable in the tails (same numerical methods as the td_* of lumos, so the torch and C++ layers agree) ----

// log(1 - exp(a)), a <= 0 (Mächler 2012, split at -log 2)
inline double log1mexp(double a) {
  return a > -0.6931471805599453 ? std::log(-std::expm1(a)) : std::log1p(-std::exp(a));
}

// log(Phi(b) - Phi(a)), a < b, may be ±Inf. When a + b > 0, symmetry moves it to the left half, so that log Phi does not
// underflow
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
