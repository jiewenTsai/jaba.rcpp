// Elementary symmetric functions, and the conditional likelihood, gradient and information matrix of the Rasch family
#ifndef LIBJABA_ESF_HPP
#define LIBJABA_ESF_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include "math.hpp"

namespace libjaba {

// lg holds the logs of the current polynomial coefficients (length R); multiply by the polynomial of one item,
// sum_{k=0}^{L} exp(le[k]) z^k
inline void log_esf_mul(std::vector<double>& lg, const double* le, int L) {
  std::vector<double> nw(lg.size() + L, neg_inf);
  for (size_t r = 0; r < lg.size(); r++) {
    if (lg[r] == neg_inf) continue;
    for (int k = 0; k <= L; k++) nw[r + k] = log_add(nw[r + k], lg[r] + le[k]);
  }
  lg.swap(nw);
}

// log gamma_r of a set of items, r = 0..(number of items times L). le is a row-major J x (L + 1) array,
// le[i * (L + 1) + k] = -tau_ik (tau_i0 = 0)
inline std::vector<double> log_esf(const double* le, int L, const int* items, int n_items) {
  std::vector<double> lg(1, 0.0);
  for (int t = 0; t < n_items; t++) log_esf_mul(lg, le + items[t] * (L + 1), L);
  return lg;
}

// Turns the step parameters delta (J x L, column-major) into le, and returns -sum(delta * m)
inline double cml_prepare(const double* delta, const double* m, int J, int L, std::vector<double>& le) {
  le.assign(J * (L + 1), 0.0);
  double lin = 0;
  for (int i = 0; i < J; i++) {
    double acc = 0;
    for (int l = 0; l < L; l++) {
      acc += delta[i + l * J];
      le[i * (L + 1) + l + 1] = -acc;
      lin -= delta[i + l * J] * m[i + l * J];
    }
  }
  return lin;
}

// Conditional likelihood, score and conditional information matrix of a single response pattern (a set of items and the
// number of persons n at each total score), by forward and backward polynomials (plain C++17, no dependence on Rcpp).
// All terms of the polynomials are positive, so the same code runs on plain numbers and on logs. With many items, or
// difficulties far apart, a coefficient is outside the range of a double (gam_r <= 1e-200 or not finite): then on logs.
// o.ok = false only when a difficulty is not a finite number.
struct EsfPattern {
  std::vector<int> items;
  std::vector<double> n;
};

struct EsfPatternOut {
  double value = 0.0;
  bool ok = true;
  std::vector<double> grad;  // length n * L (item first: t * L + l)
  std::vector<double> info;  // length (n * L)^2 (row-major)
};

// A positive number (or 0) that is stored as its log
struct LogNumber {
  double log = neg_inf;
  LogNumber() = default;
  explicit LogNumber(double x) : log(std::log(x)) {}
  LogNumber& operator+=(const LogNumber& b) {
    log = log_add(log, b.log);
    return *this;
  }
  friend LogNumber operator*(LogNumber a, const LogNumber& b) {
    a.log += b.log;
    return a;
  }
  friend LogNumber operator/(LogNumber a, const LogNumber& b) {
    a.log -= b.log;
    return a;
  }
};

inline void set_exp(double& x, double log_x) { x = std::exp(log_x); }
inline void set_exp(LogNumber& x, double log_x) { x.log = log_x; }
inline double log_of(double x) { return std::log(x); }
inline double log_of(const LogNumber& x) { return x.log; }
inline double value_of(double x) { return x; }
inline double value_of(const LogNumber& x) { return std::exp(x.log); }
inline bool in_range(double x) { return x > 1e-200 && std::isfinite(x); }
inline bool in_range(const LogNumber& x) { return std::isfinite(x.log); }

template <class Num>
void esf_poly_mul(Num* g, int len, int L, const Num* ek, std::vector<Num>& tmp) {
  std::fill(tmp.begin(), tmp.begin() + len + L, Num(0.0));
  for (int k = 0; k <= L; ++k) {
    for (int s = 0; s < len; ++s) tmp[s + k] += g[s] * ek[k];
  }
  std::copy(tmp.begin(), tmp.begin() + len + L, g);
}

template <class Num>
void esf_pattern_score_as(const EsfPattern& p, const double* tau, int L, bool hess, EsfPatternOut& o) {
  const int n = static_cast<int>(p.items.size());
  const int K = L + 1;
  const int R = n * L;
  o = EsfPatternOut();
  o.grad.assign(static_cast<std::size_t>(n * L), 0.0);
  if (hess) o.info.assign(static_cast<std::size_t>(n * L) * static_cast<std::size_t>(n * L), 0.0);
  if (n == 0 || R == 0) return;

  double full = 0.0;
  for (int t = 0; t < n; ++t) full -= tau[p.items[t] * K + L];
  const double shift = -full / R;
  if (!std::isfinite(shift)) {
    o.ok = false;
    return;
  }

  std::vector<Num> e(static_cast<std::size_t>(n * K));
  double scale = 0.0;
  for (int t = 0; t < n; ++t) {
    const double* ta = &tau[p.items[t] * K];
    double top = 0.0;
    for (int k = 1; k < K; ++k) top = std::max(top, k * shift - ta[k]);
    for (int k = 0; k < K; ++k) set_exp(e[t * K + k], k * shift - ta[k] - top);
    scale += top;
  }

  std::vector<Num> gam(static_cast<std::size_t>(R + 1), Num(0.0)), tmp(static_cast<std::size_t>(R + 1));
  gam[0] = Num(1.0);
  for (int t = 0, len = 1; t < n; ++t, len += L) esf_poly_mul(gam.data(), len, L, &e[t * K], tmp);

  std::vector<Num> v(static_cast<std::size_t>(R + 1), Num(0.0));
  bool any = false;
  for (int r = 0; r <= R; ++r) {
    if (!(p.n[r] > 0.0)) continue;
    if (r == 0) continue;
    if (r == R) {
      o.value -= p.n[r] * full;
      continue;
    }
    if (!in_range(gam[r])) {
      o.ok = false;
      return;
    }
    o.value -= p.n[r] * (log_of(gam[r]) + scale - r * shift);
    v[r] = Num(p.n[r]) / gam[r];
    any = true;
  }
  for (int c = 0; c < n * L; ++c) o.grad[c] += p.n[R];
  if (!any) {
    if (!std::isfinite(o.value)) o.ok = false;
    return;
  }

  const int others = n - 1;
  const int W = R + 1 + 2 * L;
  std::vector<Num> pre(static_cast<std::size_t>(n) * static_cast<std::size_t>(R + 1));
  std::vector<Num> back(static_cast<std::size_t>(n) * static_cast<std::size_t>(W), Num(0.0));
  std::vector<double> cum(static_cast<std::size_t>(n * L) * static_cast<std::size_t>(R + 1), 0.0);
  std::vector<int> idx(static_cast<std::size_t>(others));

  for (int i = 0; i < n; ++i) {
    for (int t = 0, q = 0; t < n; ++t) {
      if (t != i) idx[q++] = t;
    }
    const Num* ei = &e[i * K];
    std::fill(pre.begin(), pre.end(), Num(0.0));
    pre[0] = Num(1.0);
    for (int t = 1, len = 1; t <= others; ++t, len += L) {
      const Num* a = &pre[static_cast<std::size_t>(t - 1) * static_cast<std::size_t>(R + 1)];
      const Num* ej = &e[idx[t - 1] * K];
      Num* b = &pre[static_cast<std::size_t>(t) * static_cast<std::size_t>(R + 1)];
      for (int k = 0; k < K; ++k) {
        for (int s = 0; s < len; ++s) b[s + k] += a[s] * ej[k];
      }
    }

    const Num* g = &pre[static_cast<std::size_t>(others) * static_cast<std::size_t>(R + 1)];
    double* ci = &cum[static_cast<std::size_t>(i * L) * static_cast<std::size_t>(R + 1)];
    for (int r = 1; r < R; ++r) {
      if (!(p.n[r] > 0.0)) continue;
      Num tail(0.0);
      for (int k = L; k >= 1; --k) {
        if (r - k >= 0 && r - k <= others * L) tail += ei[k] * g[r - k];
        const double pr = value_of(tail / gam[r]);
        ci[static_cast<std::size_t>(k - 1) * static_cast<std::size_t>(R + 1) + r] = pr;
        o.grad[i * L + k - 1] += p.n[r] * pr;
      }
    }
    if (!hess || i == n - 1) continue;

    Num* last = &back[static_cast<std::size_t>(others) * static_cast<std::size_t>(W)];
    std::copy(v.begin(), v.end(), last);
    std::fill(last + R + 1, last + W, Num(0.0));
    for (int t = others; t > i; --t) {
      const Num* a = &back[static_cast<std::size_t>(t) * static_cast<std::size_t>(W)];
      const Num* ej = &e[idx[t - 1] * K];
      Num* b = &back[static_cast<std::size_t>(t - 1) * static_cast<std::size_t>(W)];
      std::fill(b, b + W, Num(0.0));
      for (int k = 0; k < K; ++k) {
        for (int s = 0; s + k < W; ++s) b[s] += ej[k] * a[s + k];
      }
    }

    std::vector<Num> T(static_cast<std::size_t>(2 * L + 1));
    for (int t = i + 1; t <= others; ++t) {
      const int j = idx[t - 1];
      const int len = (t - 1) * L + 1;
      const Num* a = &pre[static_cast<std::size_t>(t - 1) * static_cast<std::size_t>(R + 1)];
      const Num* b = &back[static_cast<std::size_t>(t) * static_cast<std::size_t>(W)];
      const Num* ej = &e[j * K];
      for (int d = 0; d <= 2 * L; ++d) {
        Num acc(0.0);
        for (int s = 0; s < len; ++s) acc += a[s] * b[s + d];
        T[d] = acc;
      }
      for (int l = L; l >= 1; --l) {
        for (int m = L; m >= 1; --m) {
          Num acc(0.0);
          for (int k = l; k <= L; ++k) {
            for (int h = m; h <= L; ++h) acc += ei[k] * ej[h] * T[k + h];
          }
          o.info[static_cast<std::size_t>(i * L + l - 1) * static_cast<std::size_t>(n * L) + j * L + m - 1] = value_of(acc);
        }
      }
    }
  }

  if (!std::isfinite(o.value)) {
    o.ok = false;
    return;
  }
  for (double gval : o.grad) {
    if (!std::isfinite(gval)) {
      o.ok = false;
      return;
    }
  }
  if (!hess) return;

  const std::size_t P = static_cast<std::size_t>(n * L);
  std::vector<double> wc(static_cast<std::size_t>(R + 1));
  for (std::size_t a = 0; a < P; ++a) {
    const double* ca = &cum[a * static_cast<std::size_t>(R + 1)];
    for (int r = 0; r <= R; ++r) wc[r] = (r > 0 && r < R) ? p.n[r] * ca[r] : 0.0;
    for (std::size_t b = a; b < P; ++b) {
      const double* cb = &cum[b * static_cast<std::size_t>(R + 1)];
      double acc = 0.0;
      double joint = o.info[a * P + b];
      if (!std::isfinite(joint)) {
        o.ok = false;
        return;
      }
      for (int r = 1; r < R; ++r) acc += wc[r] * cb[r];
      if (a / static_cast<std::size_t>(L) == b / static_cast<std::size_t>(L)) {
        joint = 0.0;
        for (int r = 1; r < R; ++r) joint += p.n[r] * cb[r];
      }
      const double val = joint - acc;
      if (!std::isfinite(val)) {
        o.ok = false;
        return;
      }
      o.info[a * P + b] = o.info[b * P + a] = val;
    }
  }
}

inline void esf_pattern_score(const EsfPattern& p, const double* tau, int L, bool hess, EsfPatternOut& o) {
  esf_pattern_score_as<double>(p, tau, L, hess, o);
  if (!o.ok) esf_pattern_score_as<LogNumber>(p, tau, L, hess, o);
}

}  // namespace libjaba
#endif
