#ifndef JABA_FASTMATH_H
#define JABA_FASTMATH_H
// Array versions of exp and log(1 + v), written so that the compiler can vectorize them. The relative (exp) and absolute
// (log) errors are within 1e-15
#include <cmath>
#include <cstdint>
#include <cstring>

// out = exp(-|x|). |x| above 700 is taken as 700; NaN passes through and does not become a finite value
static inline void exp_neg_abs(const double* x, double* out, int n) {
  const double shift = 6755399441055744.0;  // 1.5 * 2^52
  for (int i = 0; i < n; ++i) {
    double a = x[i] < 0 ? x[i] : -x[i];
    a = a < -700.0 ? -700.0 : a;
    const double t = a * 1.4426950408889634 + shift;
    std::int64_t k;
    std::memcpy(&k, &t, 8);
    const double m = t - shift;
    const double r = (a - m * 6.93145751953125e-1) - m * 1.42860682030941723212e-6;
    const double r2 = r * r;
    const double p = r * (((1.26177193074810590878e-4 * r2) + 3.02994407707441961300e-2) * r2 + 9.99999999999999999910e-1);
    const double q = (((3.00198505138664455042e-6 * r2) + 2.52448340349684104192e-3) * r2 + 2.27265548208155028766e-1) * r2 + 2.0;
    const double e = 1.0 + 2.0 * p / (q - p);
    const std::int64_t b = (std::int64_t) ((std::uint64_t) (k + 1023) << 52);
    double s;
    std::memcpy(&s, &b, 8);
    out[i] = std::isnan(x[i]) ? x[i] : (e * s);
  }
}

// out = log(1 + v), v between 0 and 1
static inline void log_one_plus(const double* v, double* out, int n) {
  for (int i = 0; i < n; ++i) {
    const double z = 1.0 + v[i];
    const double s = (z - 1.4142135623730951) / (z + 1.4142135623730951), t = s * s;
    out[i] = 0.34657359027997264 + 2.0 * s * (1.0 + t * (1.0 / 3 + t * (1.0 / 5 + t * (1.0 / 7 + t * (1.0 / 9 + t * (1.0 / 11 +
      t * (1.0 / 13 + t * (1.0 / 15 + t * (1.0 / 17 + t * (1.0 / 19 + t * (1.0 / 21 + t * (1.0 / 23))))))))))));
  }
}
#endif
