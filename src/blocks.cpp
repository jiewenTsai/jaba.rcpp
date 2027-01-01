// Block draws: each function draws a whole block from one full conditional, independently for each element.
// All random numbers are those of R, so set.seed() makes the draws reproducible.
// The samplers themselves are in libjaba (header-only, LinkingTo); here are only the elementwise loops.
// [[Rcpp::depends(RcppArmadillo)]]
#include <climits>
#include <RcppArmadillo.h>
#include "libjaba/libjaba.hpp"
#include "libjaba/backend_r.hpp"

using B = libjaba::RBackend;

// N(num / prec, 1 / prec), elementwise
// [[Rcpp::export(.draw_gauss)]]
arma::vec draw_gauss(const arma::vec& prec, const arma::vec& num) {
  if (prec.n_elem != num.n_elem) Rcpp::stop("prec and num must have the same length");
  arma::vec x(prec.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) {
    x(j) = num(j) / prec(j) + R::norm_rand() / std::sqrt(prec(j));
  }
  return x;
}

// N(num / prec, 1 / prec) truncated to (lower, upper), elementwise
// [[Rcpp::export(.draw_tgauss)]]
arma::vec draw_tgauss(const arma::vec& prec, const arma::vec& num,
                      const arma::vec& lower, const arma::vec& upper) {
  if (prec.n_elem != num.n_elem || lower.n_elem != prec.n_elem || upper.n_elem != prec.n_elem) {
    Rcpp::stop("draw_tgauss: prec, num, lower and upper must have the same length");
  }
  arma::vec x(prec.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) {
    x(j) = libjaba::rtnorm<B>(num(j) / prec(j), 1.0 / std::sqrt(prec(j)), lower(j), upper(j));
  }
  return x;
}

// PG(n, z): for a non-negative integer n it is the sum of n PG(1, z)
// [[Rcpp::export(.draw_pg)]]
arma::vec draw_pg(const arma::vec& n, const arma::vec& z) {
  if (n.n_elem != 1 && n.n_elem != z.n_elem) Rcpp::stop("draw_pg: n and z must have compatible lengths");
  arma::vec w(z.n_elem, arma::fill::zeros);
  for (arma::uword r = 0; r < z.n_elem; ++r) {
    const double nr = n(n.n_elem == 1 ? 0 : r);
    if (!std::isfinite(nr) || nr < 0.0 || nr != std::floor(nr)) Rcpp::stop("draw_pg: size must be a non-negative integer");
    if (nr > INT_MAX) Rcpp::stop("gibbs(): counts above 2147483647 are not supported");
    w(r) = libjaba::rpg<B>(static_cast<int>(nr), z(r));
  }
  return w;
}

// Latent normal response of Albert and Chib (1993): z ~ N(eta, 1), truncated to (0, Inf) when y = 1 and to (-Inf, 0)
// when y = 0
// [[Rcpp::export(.draw_probit_z)]]
arma::vec draw_probit_z(const arma::vec& y, const arma::vec& eta) {
  if (y.n_elem != eta.n_elem) Rcpp::stop("draw_probit_z: y and eta must have the same length");
  arma::vec z(y.n_elem);
  for (arma::uword r = 0; r < y.n_elem; ++r) {
    if (!std::isfinite(y(r))) Rcpp::stop("draw_probit_z: response y contains missing or non-finite values");
    if (y(r) > 0.5) {
      z(r) = libjaba::rtnorm<B>(eta(r), 1.0, 0.0, R_PosInf);
    } else {
      z(r) = libjaba::rtnorm<B>(eta(r), 1.0, R_NegInf, 0.0);
    }
  }
  return z;
}

// ---- Parallel draws (one random stream per chunk) -------------------------------------
// The rows are split into chunks of fixed size (4096 rows). Chunk c uses the xoshiro256++ stream of (seed, c), and one
// thread draws it from start to end. The result depends only on the seed, not on the number of threads; the values
// differ from those of .draw_pg(), which uses the random numbers of R.
#include <RcppParallel.h>
#include "libjaba/backend_stream.hpp"
using SB = libjaba::StreamBackend<libjaba::PureMath>;  // the workers do not touch R

static const std::size_t stream_chunk = 4096;

struct StreamAug : public RcppParallel::Worker {
  int what;  // 0: PG(size, eta); 1: probit truncated normal
  const arma::vec &a, &eta;
  std::uint64_t seed;
  arma::vec& out;
  StreamAug(int what_, const arma::vec& a_, const arma::vec& eta_, std::uint64_t seed_, arma::vec& out_)
      : what(what_), a(a_), eta(eta_), seed(seed_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t c = begin; c < end; ++c) {
      SB::seed(seed, c);
      const std::size_t r0 = c * stream_chunk, r1 = std::min<std::size_t>(r0 + stream_chunk, eta.n_elem);
      for (std::size_t r = r0; r < r1; ++r) {
        if (what == 0) {
          out(r) = libjaba::rpg<SB>(static_cast<int>(a(a.n_elem == 1 ? 0 : r)), eta(r));
        } else {
          out(r) = a(r) > 0.5 ? libjaba::rtnorm<SB>(eta(r), 1.0, 0.0, R_PosInf)
                              : libjaba::rtnorm<SB>(eta(r), 1.0, R_NegInf, 0.0);
        }
      }
    }
  }
};

// [[Rcpp::export(.draw_aug_stream)]]
arma::vec draw_aug_stream(int what, const arma::vec& a, const arma::vec& eta, double s1, double s2) {
  if ((what == 0 && a.n_elem != 1 && a.n_elem != eta.n_elem) || (what != 0 && a.n_elem != eta.n_elem)) {
    Rcpp::stop("draw_aug_stream: incompatible vector lengths");
  }
  for (arma::uword r = 0; r < a.n_elem; ++r) {
    if (!std::isfinite(a(r)) || (what == 0 && (a(r) < 0.0 || a(r) != std::floor(a(r))))) {
      Rcpp::stop(what == 0 ? "draw_aug_stream: binomial size must be a non-negative integer"
                           : "draw_aug_stream: probit response contains missing or non-finite values");
    }
    if (what == 0 && a(r) > INT_MAX) Rcpp::stop("gibbs(): counts above 2147483647 are not supported");
  }
  for (arma::uword r = 0; r < eta.n_elem; ++r) {
    if (!std::isfinite(eta(r))) {
      Rcpp::stop(what == 0 ? "non-finite linear predictor in the Polya-Gamma step: a parameter diverged (e.g. a "
                             "discrimination, a variance going to 0 or a person value running off); check the data "
                             "(items without variation, extreme times) or simplify the model"
                           : "non-finite linear predictor in the probit step: a parameter diverged");
    }
  }
  const std::uint64_t seed = ((std::uint64_t) s1 << 31) ^ (std::uint64_t) s2;
  arma::vec out(eta.n_elem);
  StreamAug w(what, a, eta, seed, out);
  const std::size_t n_chunks = (eta.n_elem + stream_chunk - 1) / stream_chunk;
  RcppParallel::parallelFor(0, n_chunks, w, 1);
  return out;
}

// Inverse Gaussian(mean, shape), elementwise (1 / tau2 of the Bayesian lasso)
// [[Rcpp::export(.draw_invgauss)]]
arma::vec draw_invgauss(const arma::vec& mean, const arma::vec& shape) {
  if (mean.n_elem != shape.n_elem) Rcpp::stop("draw_invgauss: mean and shape must have the same length");
  arma::vec x(mean.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) x(j) = libjaba::rinvgauss<B>(mean(j), shape(j));
  return x;
}
