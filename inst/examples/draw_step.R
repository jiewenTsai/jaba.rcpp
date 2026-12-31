# Your own draw in gibbs(): a random walk on the log scale for the slopes of a 2PL, in R and in C++
#
#   logit P(y = 1) = a[item] * (theta[person] - b[item]),   a ~ lognormal(0, 0.5)
#
# target(a) gives one log density per item, so all items are proposed together and accepted one by one. The step is uniform in
# log(a), and the Jacobian log(new / x) turns the density of a into the density of log(a).
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
N <- 300
J <- 6
d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
theta <- rnorm(N)
d$y <- rbinom(N * J, 1, plogis(rep(seq(0.6, 1.6, length.out = J), each = N) * (theta[d$person] - rep(-1:1, each = 2 * N))))

m <- jaba_model({
  a     ~ lognormal(0, 0.5, dim = J)
  b     ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y     ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
})

slopes <- function(x, target, values) {
  new <- x * exp(rnorm(length(x), 0, 0.4))
  accept <- log(runif(length(x))) < target(new) - target(x) + log(new / x)
  ifelse(accept, new, x)
}

Rcpp::sourceCpp(code = "
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector slopes_cpp(NumericVector x, Function target, List values) {
  int J = x.size();
  NumericVector now = target(x);
  NumericVector proposal = x * exp(rnorm(J, 0, 0.4));
  NumericVector then = target(proposal);
  NumericVector u = runif(J);
  for (int j = 0; j < J; j++) {
    if (std::log(u[j]) < then[j] - now[j] + std::log(proposal[j] / x[j])) x[j] = proposal[j];
  }
  return x;
}")

g <- jaba_graph(m, d)
run <- function(...) {
  set.seed(2)
  fit(g, gibbs(draws = 2000, warmup = 500, chains = 2, ...))
}
in_r <- run(draw_step = list(a = slopes))
in_cpp <- run(draw_step = list(a = slopes_cpp))
built_in <- run()
print(identical(in_r$draws, in_cpp$draws))
print(summary(in_cpp, pars = "a"))
print(summary(built_in, pars = "a"))
print(in_cpp$accept["a"])
