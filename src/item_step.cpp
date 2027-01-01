// Sums for the joint item step (R/item_step.R): log-likelihood, score and Fisher information of each item.
// Linear predictor eta = e0 + a t + d s, with a and d taken by elem. link 0 is logit (y is the number of successes, size
// the number of trials), 1 is probit. The result is J x 6: f, dF/da, dF/dd, G_aa, G_ad, G_dd. Rows that read no item
// (elem is NA) are skipped
#include <Rcpp.h>
#include <cmath>

// [[Rcpp::export(.item_terms)]]
Rcpp::NumericMatrix item_terms(int link, const Rcpp::NumericVector& y, const Rcpp::NumericVector& size, const Rcpp::NumericVector& e0,
                               const Rcpp::NumericVector& t, const Rcpp::NumericVector& s, const Rcpp::NumericVector& a,
                               const Rcpp::NumericVector& d, const Rcpp::IntegerVector& elem) {
  const R_xlen_t n = elem.size();
  const int J = a.size();
  if (y.size() != n || e0.size() != n || t.size() != n || s.size() != n || d.size() != J || (size.size() != n && size.size() != 1)) {
    Rcpp::stop("item_terms: lengths differ");
  }
  Rcpp::NumericMatrix out(J, 6);
  double* o = out.begin();
  const double* sz = size.begin();
  const bool one = size.size() == 1;
  for (R_xlen_t i = 0; i < n; ++i) {
    const int e = elem[i];
    if (e == NA_INTEGER) continue;
    if (e < 1 || e > J) Rcpp::stop("item_terms: element out of range");
    const int j = e - 1;
    const double eta = e0[i] + a[j] * t[i] + d[j] * s[i];
    double ll, r, w;
    if (link == 0) {
      const double m = one ? sz[0] : sz[i];
      const double q = std::exp(-std::fabs(eta)), p = eta >= 0 ? 1.0 / (1.0 + q) : q / (1.0 + q);
      ll = y[i] * eta - m * ((eta > 0 ? eta : 0.0) + std::log1p(q));
      r = y[i] - m * p;
      w = m * p * (1.0 - p);
    } else {
      const double l1 = R::pnorm(eta, 0.0, 1.0, 1, 1), l0 = R::pnorm(eta, 0.0, 1.0, 0, 1), ld = R::dnorm(eta, 0.0, 1.0, 1);
      ll = y[i] > 0.5 ? l1 : l0;
      r = y[i] > 0.5 ? std::exp(ld - l1) : -std::exp(ld - l0);
      w = std::exp(2.0 * ld - l1 - l0);
    }
    o[j] += ll;
    o[j + J] += r * t[i];
    o[j + 2 * J] += r * s[i];
    o[j + 3 * J] += w * t[i] * t[i];
    o[j + 4 * J] += w * t[i] * s[i];
    o[j + 5 * J] += w * s[i] * s[i];
  }
  return out;
}
