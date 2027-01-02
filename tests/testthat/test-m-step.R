# ecm(m_step = ): the user's own M step

g <- local({
  set.seed(1)
  N <- 200
  J <- 5
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$x <- rep(seq(0.5, 1.5, length.out = J), each = N) * rnorm(N)[d$person] + rnorm(N * J, 0, 0.7)
  jaba.graph::jaba_graph(jaba.graph::jaba_model({
    l ~ normal(0, 1, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    x ~ normal(l[item] * theta[person], s) |> manifest()
  }), d) |> jaba.graph::integrate_out(theta)
})
closed <- function(x, target, values, posterior) {
  t1 <- rowSums(posterior$weights * posterior$nodes[, , 1])
  t2 <- rowSums(posterior$weights * posterior$nodes[, , 1]^2)
  (tapply(g$data$x * t1[g$data$person], g$data$item, sum) / values$s^2) / (tapply(t2[g$data$person], g$data$item, sum) / values$s^2 + 1)
}

test_that("a closed form of the user gives the fit of the engine, with standard errors", {
  calls <- 0
  f <- jaba.graph::fit(g, ecm(m_step = list(l = \(...) {
    calls <<- calls + 1
    closed(...)
  })))
  ref <- jaba.graph::fit(g, ecm())
  expect_gt(calls, 3)
  expect_true(f$converged)
  expect_equal(abs(coef(f)), abs(coef(ref)), tolerance = 1e-5)
  expect_equal(sqrt(diag(vcov(f))), sqrt(diag(vcov(ref))), tolerance = 1e-3)
})

test_that("target() is the expected log density of each element: a numerical step from it works too", {
  newton <- function(x, target, values, posterior) {
    h <- 1e-3
    up <- target(x + h)
    down <- target(x - h)
    x - (up - down) / (2 * h) / ((up - 2 * target(x) + down) / h^2)
  }
  f <- jaba.graph::fit(g, ecm("ml", m_step = list(l = newton)))
  expect_equal(abs(coef(f)), abs(coef(jaba.graph::fit(g, ecm("ml")))), tolerance = 1e-5)
})

test_that("a wrong step is noticed", {
  expect_error(jaba.graph::fit(g, ecm(m_step = list(l = \(x, target, ...) x + 5))), "M step for `l` lowered the expected log density")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(l = \(...) 1))), "must return 5 numbers")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(theta = \(x, ...) x))), "no M step of your own for `theta`")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(lam = \(x, ...) x))), "no M step of your own for `lam`")
  expect_error(jaba.graph::fit(g, ecm(m_step = \(x) x)), "list of functions")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(l = \(x, target) x))),
    "function for `l` in `m_step` is called with 4 arguments and takes 2. Write function(x, target, values, posterior), or end it with `...`", fixed = TRUE)
  # A step that does not move at all: the engine's check sees that the top is not reached yet, and the engine goes on by
  # itself
  f <- jaba.graph::fit(g, ecm(m_step = list(l = \(x, ...) x)))
  expect_equal(abs(coef(f)), abs(coef(jaba.graph::fit(g, ecm()))), tolerance = 1e-4)
})

test_that("a step compiled with Rcpp gives the fit of the engine, also when it calls target() and changes `x` in place", {
  skip_on_cran()
  env <- new.env()
  Rcpp::sourceCpp(env = env, code = "
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector newton(NumericVector x, Function target, List values, List posterior) {
  const double h = 1e-3;
  NumericVector mid = target(x), up = target(x + h), down = target(x - h);
  for (int j = 0; j < x.size(); j++) x[j] -= h * (up[j] - down[j]) / 2 / (up[j] - 2 * mid[j] + down[j]);
  return x;
}

// [[Rcpp::export]]
NumericVector closed(NumericVector x, Function target, List values, List posterior) {
  NumericVector nodes = posterior[\"nodes\"], y = values[\"x\"];
  NumericMatrix weights = posterior[\"weights\"];
  IntegerVector person = values[\"person\"], item = values[\"item\"], dims = nodes.attr(\"dim\");
  if (dims.size() != 3 || dims[0] != weights.nrow() || dims[1] != weights.ncol() || dims[2] != 1) stop(\"shape\");
  double v = pow(as<double>(values[\"s\"]), 2);
  int N = weights.nrow();
  NumericVector t1(N), t2(N), num(x.size()), den(x.size(), 1.0);
  for (int q = 0; q < weights.ncol(); q++) for (int i = 0; i < N; i++) {
    t1[i] += weights(i, q) * nodes[i + N * q];
    t2[i] += weights(i, q) * pow(nodes[i + N * q], 2);
  }
  for (int r = 0; r < y.size(); r++) {
    num[item[r] - 1] += y[r] * t1[person[r] - 1] / v;
    den[item[r] - 1] += t2[person[r] - 1] / v;
  }
  return num / den;
}")
  ref <- jaba.graph::fit(g, ecm())
  for (step in c("newton", "closed")) {
    f <- jaba.graph::fit(g, ecm(m_step = list(l = env[[step]])))
    expect_true(f$converged)
    expect_equal(abs(coef(f)), abs(coef(ref)), tolerance = 1e-5)
  }
})

test_that("x is a vector or a matrix of doubles, and target() has one value per element or per set", {
  seen <- NULL
  look <- \(x, target, values, posterior) {
    seen <<- list(x = x, target = target(x), values = values, posterior = posterior)
    x
  }
  suppressWarnings(jaba.graph::fit(g, ecm(m_step = list(l = look), max_iter = 2)))
  expect_null(attributes(seen$x))
  expect_length(seen$target, 5)
  expect_type(seen$values$item, "double")
  expect_equal(rowSums(seen$posterior$weights), rep(1, 200))
  # Matrix of cutpoints: one value per item. posterior is NULL when nothing is integrated out
  set.seed(2)
  d <- list(J = 3, K = 2, item = rep(1:3, 50), y = sample(3, 150, TRUE))
  cuts <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    cc ~ normal(0, 2, dim = c(J, K)) |> ordered()
    y ~ ordered_logistic(0, cc[item, ]) |> manifest()
  }), d) |> jaba.graph::profile_out(cc)
  suppressMessages(suppressWarnings(jaba.graph::fit(cuts, ecm(m_step = list(cc = look), max_iter = 2))))
  expect_identical(dim(seen$x), c(3L, 2L))
  expect_length(seen$target, 3)
  expect_null(seen$posterior)
})

test_that("the expected target of a group is the priors of its blocks plus the shared rows, once per unit", {
  set.seed(2)
  N <- 60
  J <- 4
  d <- list(N = N, J = J, K = 2, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- 1 + (rnorm(N)[d$person] + rnorm(N * J) > -0.5) + (rnorm(N)[d$person] + rnorm(N * J) > 0.8)
  cm <- jaba.rcpp:::cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = c(J, K)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(a[item] * theta[person], b[item, 1:2]) |> manifest()
  }), d)
  plan <- jaba.rcpp:::cond_plan(cm)
  setup <- jaba.rcpp:::ecm_setup(cm, plan, "map", NULL)
  v <- cm$values
  v$a[] <- c(0.7, 1, 1.3, 1.6)
  v$b[] <- cbind(c(-1, -0.5, 0, 0.3), c(0.2, 0.6, 0.7, 1.4))
  w <- jaba.rcpp:::ecm_objective(cm, setup, v)$weights
  target <- jaba.rcpp:::expected_target
  # a has one unit per element, b one unit per item with two positions: both give one value per item
  expect_null(plan$a$unit)
  expect_equal(plan$b$n_unit, J)
  prior_a <- dlnorm(v$a, 0, 0.5, log = TRUE)
  prior_b <- rowSums(matrix(dnorm(v$b, 0, 2, log = TRUE), J))
  rows <- target(cm, setup, plan$a, v, w) - prior_a
  expect_equal(target(cm, setup, plan$b, v, w) - prior_b, rows)
  g <- jaba.rcpp:::mh_groups(cm, plan[c("a", "b")])
  expect_length(g, 1)
  u <- jaba.rcpp:::group_free(g[[1]], v)
  expect_equal(jaba.rcpp:::expected_group_target(cm, setup, g[[1]], v, u, w), rows + prior_a + prior_b)
  # The rows by themselves: node by node, without the kernels
  slow <- 0
  for (q in seq_len(nrow(setup$nodes))) {
    vq <- jaba.rcpp:::set_node(setup, v, q)
    slow <- slow + w[d$person, q] * jaba.rcpp:::decl_loglik(cm, which(vapply(cm$ir$decls, `[[`, "", "target") == "y"), vq)
  }
  expect_equal(rows, as.vector(tapply(slow, d$item, sum)))
})
