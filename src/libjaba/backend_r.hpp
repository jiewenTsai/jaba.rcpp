// R backend of libjaba: random numbers and normal distribution functions are left to R (Rmath), so set.seed() makes them
// reproducible and the values are exactly those of pnorm() and qnorm() in R. The core headers contain nothing of R or
// Rcpp; another language (Python, plain C++) only has to write a backend with the same static functions.
#ifndef LIBJABA_BACKEND_R_HPP
#define LIBJABA_BACKEND_R_HPP

#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <R.h>
#include <Rmath.h>

namespace libjaba {

struct RBackend {
  static double unif() { return ::unif_rand(); }
  static double norm() { return ::norm_rand(); }
  static double exp() { return ::exp_rand(); }
  // Gamma(shape, scale)
  static double gamma(double shape, double scale) { return ::Rf_rgamma(shape, scale); }
  static double pnorm(double x, bool lower, bool log_p) { return ::Rf_pnorm5(x, 0.0, 1.0, lower, log_p); }
  static double qnorm(double p, bool lower, bool log_p) { return ::Rf_qnorm5(p, 0.0, 1.0, lower, log_p); }
  static double plogis(double x, bool lower, bool log_p) { return ::Rf_plogis(x, 0.0, 1.0, lower, log_p); }
  static double lchoose(double n, double k) { return ::Rf_lchoose(n, k); }
  static double lgamma(double x) { return ::Rf_lgammafn(x); }
  static double dnorm(double x, bool log_p) { return ::Rf_dnorm4(x, 0.0, 1.0, log_p); }
};

}  // namespace libjaba
#endif
