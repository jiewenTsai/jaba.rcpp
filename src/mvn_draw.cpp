// Draws of a multivariate normal block: each unit draws once from N(Q_i^-1 b_i, Q_i^-1), all units in one call.
// The sampler is rmvn_prec of libjaba (Cholesky Q = U'U, two triangular solves for the mean, then plus U^-1 z).
// Random numbers come from norm_rand() of R (RBackend), so set.seed() makes them reproducible.
// The algorithm is that of the R version (mvn_draw_units_r()), and so is the order of the random numbers.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "libjaba/backend_r.hpp"
#include "libjaba/mvn.hpp"

// Q: precision, D x D x units; num: linear term, units x D. Returns units x D
// [[Rcpp::export(.mvn_draw_prec)]]
arma::mat mvn_draw_prec(const arma::cube& Q, const arma::mat& num) {
  const arma::uword D = Q.n_rows;
  const arma::uword n = Q.n_slices;
  if (Q.n_cols != D || num.n_rows != n || num.n_cols != D) {
    Rcpp::stop("Q must be D x D x n and num n x D");
  }
  arma::mat x(n, D);
  for (arma::uword i = 0; i < n; ++i) {
    // Reads only the upper triangle, as chol() in R
    x.row(i) = libjaba::rmvn_prec<libjaba::RBackend>(Q.slice(i), num.row(i).t()).t();
  }
  return x;
}
