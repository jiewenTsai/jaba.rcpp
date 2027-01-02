# gibbs(draw_step = ): the user's own draw steps (R and Rcpp)

fit <- jaba.graph::fit
graph <- function(model, data) jaba.graph::jaba_graph(model, data)

# Random walk. log = TRUE moves on the log scale (positive variables) and adds the Jacobian
walk <- function(size, log = FALSE) {
  force(size)
  if (log) return(\(x, target, values) {
    new <- x * exp(rnorm(length(x), 0, size))
    ifelse(log(runif(length(x))) < target(new) - target(x) + log(new / x), new, x)
  })
  \(x, target, values) {
    new <- x + rnorm(length(x), 0, size)
    ifelse(log(runif(length(x))) < target(new) - target(x), new, x)
  }
}

# Runs until the slowest parameter has an effective sample size of 400
enough <- function(g, vars, ..., draws = 2000, max_rounds = 12) {
  f <- fit(g, gibbs(draws = draws, warmup = 500, chains = 2, ...))
  for (i in seq_len(max_rounds)) {
    s <- as.data.frame(summary(f, pars = vars))
    if (min(s$ess_bulk, na.rm = TRUE) >= 400) return(s)
    f <- fit(g, gibbs(draws = draws, init = f))
  }
  stop("fewer than 400 effective draws")
}

# By how many Monte Carlo standard errors the means differ, and by how many the standard deviations (the standard error of
# a standard deviation is about sd / sqrt(2 ess))
expect_same_posterior <- function(a, b) {
  se <- \(k) sqrt(a$sd^2 / a$ess_bulk / k + b$sd^2 / b$ess_bulk / k)
  expect_lt(max(abs(a$estimate - b$estimate) / se(1)), 4)
  expect_lt(max(abs(a$sd - b$sd) / se(2)), 4)
}

two_pl <- local({
  set.seed(1)
  N <- 120
  J <- 5
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  theta <- rnorm(N)
  d$y <- rbinom(N * J, 1, plogis(rep(seq(0.7, 1.5, length.out = J), each = N) * (theta[d$person] - rep(seq(-1, 1, length.out = J), each = N))))
  graph(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }), d)
})

groups <- local({
  set.seed(2)
  G <- 12
  d <- list(G = G, g = rep(1:G, 8))
  d$y <- rnorm(G, 1, 0.8)[d$g] + rnorm(8 * G)
  graph(jaba.graph::jaba_model({
    mu ~ normal(0, 5)
    tau ~ half_normal(1)
    s ~ half_normal(2)
    m ~ normal(mu, tau, dim = G)
    y ~ normal(m[g], s) |> manifest()
  }), d)
})

graded <- function(...) local({
  set.seed(3)
  N <- 120
  J <- 4
  d <- list(N = N, J = J, K = 3, person = rep(1:N, J), item = rep(1:J, each = N), ...)
  p <- plogis(outer(rnorm(N)[d$person], c(-1, 0, 1), `-`))
  d$y <- 1 + rowSums(runif(N * J) < p)
  d
})
graded_model <- jaba.graph::jaba_model({
  cc ~ normal(0, 2, dim = c(J, K)) |> ordered()
  theta ~ normal(0, 1, dim = N)
  y ~ ordered_logistic(theta[person], cc[item, ]) |> manifest()
})
# The cutpoints of an item are proposed together and accepted together: target() gives one value per item
row_walk <- function(x, target, values) {
  new <- x + rnorm(length(x), 0, 0.22)
  take <- log(runif(nrow(x))) < target(new) - target(x)
  x[take, ] <- new[take, ]
  x
}

compiled <- function() {
  skip_on_cran()
  env <- new.env()
  Rcpp::sourceCpp(env = env, code = "
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector slopes(NumericVector x, Function target, List values) {
  int J = x.size();
  NumericVector now = target(x);
  NumericVector proposal = x * exp(rnorm(J, 0, 0.4));
  NumericVector then = target(proposal);
  NumericVector u = runif(J);
  for (int j = 0; j < J; j++) if (std::log(u[j]) < then[j] - now[j] + std::log(proposal[j] / x[j])) x[j] = proposal[j];
  return x;
}

// [[Rcpp::export]]
NumericMatrix thresholds(NumericMatrix x, Function target, List values) {
  int J = x.nrow(), K = x.ncol();
  NumericVector e = rnorm(J * K, 0, 0.22);
  NumericMatrix proposal(J, K);
  for (int i = 0; i < J * K; i++) proposal[i] = x[i] + e[i];
  // drawing the uniform number before the call of target() works too; this is the order of the R version
  NumericVector u = runif(J), then = target(proposal), now = target(x);
  for (int j = 0; j < J; j++) if (std::log(u[j]) < then[j] - now[j]) x(j, _) = proposal(j, _);
  return x;
}

// [[Rcpp::export]]
NumericVector spoil(NumericVector x, Function target, List values) {
  NumericVector out = clone(x), other = values[\"b\"];
  std::fill(x.begin(), x.end(), 1e6);
  std::fill(other.begin(), other.end(), 1e6);
  return out;
}")
  env
}

test_that("a correct step of the user gives the posterior of the built-in sampler", {
  set.seed(1)
  own <- enough(two_pl, c("a", "b"), draw_step = list(a = walk(0.4, log = TRUE)))
  expect_same_posterior(own, enough(two_pl, c("a", "b")))
  # A scalar, a scalar with a range and a vector, all replaced
  vars <- c("mu", "tau", "s", "m")
  own <- enough(groups, vars, draws = 1500, draw_step = list(mu = walk(0.6), tau = walk(0.5, log = TRUE), s = walk(0.2, log = TRUE), m = walk(0.8)))
  expect_same_posterior(own, enough(groups, vars, draws = 1000))
  g <- graph(graded_model, graded())
  expect_same_posterior(enough(g, "cc", draw_step = list(cc = row_walk)), enough(g, "cc", draws = 1000))
})

test_that("compiled and R versions of a step give the same draws, with several chains", {
  cpp <- compiled()
  run <- function(g, ...) {
    set.seed(4)
    fit(g, gibbs(draws = 60, warmup = 250, chains = 2, draw_step = list(...)))
  }
  in_r <- run(two_pl, a = walk(0.4, log = TRUE))
  expect_identical(run(two_pl, a = cpp$slopes)$draws, in_r$draws)
  expect_identical(run(two_pl, a = walk(0.4, log = TRUE))$draws, in_r$draws)
  expect_gt(max(abs(in_r$draws[in_r$chain == 1, ] - in_r$draws[in_r$chain == 2, ])), 0.1)
  g <- graph(graded_model, graded())
  expect_identical(run(g, cc = cpp$thresholds)$draws, run(g, cc = row_walk)$draws)
})

test_that("what a compiled step changes in place stays its own", {
  cpp <- compiled()
  set.seed(4)
  f <- fit(two_pl, gibbs(draws = 20, warmup = 20, chains = 1, draw_step = list(a = cpp$spoil), control = list(moves = FALSE)))
  expect_equal(max(abs(f$draws[, "a[1]"] - f$draws[1, "a[1]"])), 0)
  expect_lt(max(abs(f$draws)), 100)
})

test_that("target(), x and values are what the help page says", {
  cm <- cond_model(graded_model, graded())
  plan <- cond_plan(cm)
  seen <- NULL
  look <- \(x, target, values) {
    seen <<- list(x = x, target = target, values = values)
    x
  }
  set.seed(5)
  suppressMessages(cond_gibbs(cm, plan, 2, 5, draw_step = list(cc = look), moves = FALSE))
  expect_identical(dim(seen$x), c(4L, 3L))
  expect_type(seen$values$item, "double")
  expect_null(dim(seen$values$theta))
  # One value per item: when item 2 is changed, only the value of item 2 changes, and the difference is that of the log
  # density of the whole model
  new <- seen$x
  new[2, ] <- new[2, ] + c(-0.1, 0.05, 0.2)
  d <- seen$target(new) - seen$target(seen$x)
  expect_length(d, 4)
  expect_equal(d[-2], rep(0, 3))
  at <- \(x) full_logjoint(cm, replace(seen$values, "cc", list(x)))
  expect_equal(d[2], at(new) - at(seen$x), tolerance = 1e-10)
  expect_identical(seen$target(new[, 3:1]), rep(-Inf, 4))
  expect_error(seen$target(1), "needs 12 values, not 1")
})

test_that("elements held by fix() stay, also when the step proposes all of a set together", {
  set.seed(6)
  d <- list(n = 60, P = 3, X = cbind(1, matrix(rnorm(120), 60)), held = c(NA, 0.3, NA))
  d$y <- as.vector(d$X %*% c(0.5, 0.3, -0.4)) + rnorm(60)
  g <- graph(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = P) |> fix(held)
    y ~ normal(X %*% b, 1) |> manifest()
  }), d)
  together <- function(x, target, values) {
    new <- x + rnorm(3, 0, 0.15)
    if (log(runif(1)) < target(new) - target(x)) new else x
  }
  own <- enough(g, "b", draw_step = list(b = together), draws = 5000)
  ref <- enough(g, "b")
  expect_equal(c(own$estimate[2], own$sd[2]), c(0.3, 0))
  expect_same_posterior(own[-2, ], ref[-2, ])
})

test_that("the built-in draw is replaced, and the chains go on with the step", {
  cm <- cond_model(two_pl$model, two_pl$data)
  plan <- plan_draw_step(cm, cond_plan(cm), list(b = walk(0.3)))
  s <- sweep_steps(cm, plan)
  # b is only in the user's step: no normal draw of its own, and no item step together with a
  expect_identical(s$update[grepl("\\bb\\b", s$variables)], "own")
  expect_lt(which(s$update == "own"), which(s$update == "augment"))
  expect_output(print(plan), "own")
  calls <- 0
  count <- \(x, target, values) {
    calls <<- calls + 1
    walk(0.3)(x, target, values)
  }
  set.seed(7)
  f <- fit(two_pl, gibbs(draws = 30, warmup = 20, chains = 2, draw_step = list(b = count)))
  expect_identical(calls, 100)
  expect_true(f$accept[["b"]] > 0 && f$accept[["b"]] < 1)
  more <- fit(two_pl, gibbs(draws = 10, init = f))
  expect_identical(calls, 120)
  expect_identical(nrow(more$draws), 80L)
  expect_error(fit(two_pl, gibbs(draws = 10, init = f, draw_step = list(b = count))), "leave `draw_step` out")
})

test_that("bad values are refused", {
  run <- function(g, ..., draws = 5) fit(g, gibbs(draws = draws, warmup = 5, chains = 1, draw_step = list(...)))
  expect_error(run(two_pl, a = \(...) 1), "draw step for `a` must return 5 finite numbers")
  expect_error(run(two_pl, a = \(x, target) x), "called with 3 arguments and takes 2. Write function(x, target, values), or", fixed = TRUE)
  expect_error(run(two_pl, a = \(x, ...) replace(x, 2, NA)), "must return 5 finite numbers")
  expect_error(run(two_pl, a = \(x, ...) replace(x, 2, Inf)), "must return 5 finite numbers")
  expect_error(run(two_pl, a = \(x, ...) as.character(x)), "must return 5 finite numbers")
  expect_error(run(two_pl, a = \(x, ...) replace(x, 2, -0.3)), "returned a[2] = -0.3, where the density is 0", fixed = TRUE)
  expect_error(run(graph(graded_model, graded()), cc = \(x, ...) x[, 3:1]), "where the density is 0")
  expect_error(run(groups, tau = \(x, ...) x, draws = 300), "draw step for `tau` left it where it was in all 305 sweeps")
  expect_error(run(two_pl, a = \(x, ...) stop("my own message")), "my own message")
})

test_that("variables and graphs without a step of your own are refused", {
  f <- \(x, ...) x
  run <- function(g, step) fit(g, gibbs(draws = 5, warmup = 5, chains = 1, draw_step = step))
  expect_error(run(two_pl, f), "list of functions")
  expect_error(run(two_pl, list(f)), "list of functions")
  expect_error(run(two_pl, list(a = f, a = f)), "two functions for `a`")
  expect_error(run(two_pl, list(bb = f)), "not an unknown of the model")
  expect_error(run(two_pl, list(y = f)), "not an unknown of the model")
  set.seed(8)
  d <- list(N = 60, person = rep(1:60, 4), item = rep(1:4, each = 60), y = rbinom(240, 1, 0.5), C = 2, J = 4, alpha = c(1, 1), D = 2, zero = c(0, 0), S = diag(2))
  classes <- graph(jaba.graph::jaba_model({
    p ~ dirichlet(alpha)
    z ~ categorical(p, dim = N)
    q ~ beta(1, 1, dim = c(J, C))
    y ~ bernoulli(q[item, z[person]]) |> manifest()
  }), d)
  expect_error(run(classes, list(z = f)), "cannot draw `z`: it is discrete")
  expect_error(run(classes, list(p = f)), "cannot draw `p`: it is a vector of probabilities")
  d <- c(d[c("N", "J", "person", "item", "y")], list(b0 = c(0, NA, NA, NA), t = rnorm(240)))
  rasch <- graph(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J) |> fix(b0)
    r ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
    t ~ normal(r * theta[person], 1) |> manifest()
  }), d)
  expect_error(run(jaba.graph::cut_from(rasch, theta, t), list(b = f)), "not available after cut_from")
  only <- graph(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J) |> fix(b0)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), d[names(d) != "t"])
  expect_error(run(jaba.graph::condition_out(only, theta), list(b = f)), "not available after condition_out")
})
