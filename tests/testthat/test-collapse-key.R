# The key for merging comes from the data: several scalar coefficients with equal starting values, in rows with different
# covariates, must not be merged.
# The reference values are a Gauss-Hermite integration written by hand

test_that("an LLTM with equal starting values keeps items with different covariates apart", {
  set.seed(77)
  N <- 200
  J <- 10
  x1 <- rep(0:1, 5)
  x2 <- rep(c(0, 0, 1, 1, 1), 2)
  Y <- matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), 0.2 + 0.8 * x1 - 0.5 * x2, "-"))), N)
  d <- list(N = N, J = J, person = rep(1:N, J), y = c(Y), x1 = rep(x1, each = N), x2 = rep(x2, each = N))
  m <- jaba.graph::jaba_model({
    d0 ~ normal(0, 3)
    d1 ~ normal(0, 3)
    d2 ~ normal(0, 3)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - d0 - d1 * x1 - d2 * x2, observed = TRUE)
  })
  gh <- ref_gh(41)
  direct <- function(p) {
    b <- p[1] + p[2] * x1 + p[3] * x2
    ref_log_marginal(sapply(gh$x, \(t) drop(plogis(sweep(2 * Y - 1, 2, t - b, "*"), log.p = TRUE) %*% rep(1, J))), gh$w)
  }
  best <- optim(c(0, 0, 0), direct, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14))
  f <- cond_ecm(cond_model(m, d), prior = "ml", n_nodes = 41, tol = 1e-9)
  p <- unlist(f$values[c("d0", "d1", "d2")])
  expect_equal(utils::tail(f$objective, 1), direct(p), tolerance = 1e-9)
  expect_equal(unname(p), best$par, tolerance = 1e-4)
  # There is still merging: items with the same covariates share the total score
  expect_lt(f$n_patterns, N)
  f <- cond_ecm(cond_model(m, d), prior = "map", n_nodes = 41, tol = 1e-9)
  p <- unlist(f$values[c("d0", "d1", "d2")])
  post <- function(p) direct(p) + sum(dnorm(p, 0, 3, log = TRUE))
  expect_equal(utils::tail(f$objective, 1), post(p), tolerance = 1e-9)
  expect_lt(max(abs(ref_gradient(post, p))), 1e-3)
})

test_that("a latent regression on two 0/1 covariates keeps the four groups apart", {
  set.seed(5)
  N <- 250
  J <- 6
  z1 <- rbinom(N, 1, 0.5)
  z2 <- rbinom(N, 1, 0.5)
  Y <- matrix(rbinom(N * J, 1, plogis(outer(rnorm(N, 0.8 * z1 - 0.3 * z2), seq(-1, 1, len = J), "-"))), N)
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), y = c(Y), z1 = z1, z2 = z2)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    g1 ~ normal(0, 3)
    g2 ~ normal(0, 3)
    theta ~ normal(g1 * z1 + g2 * z2, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  gh <- ref_gh(41)
  direct <- function(p) {
    b <- p[1:J]
    mu <- p[J + 1] * z1 + p[J + 2] * z2
    ref_log_marginal(sapply(gh$x, \(t) rowSums(plogis((2 * Y - 1) * outer(mu + t, b, "-"), log.p = TRUE))), gh$w)
  }
  # No warning from R either when the number of classes does not divide the number of persons
  expect_no_warning(f <- cond_ecm(cond_model(m, d), prior = "ml", tol = 1e-9))
  p <- unlist(f$values[c("b", "g1", "g2")])
  expect_equal(utils::tail(f$objective, 1), direct(p), tolerance = 1e-7)
  expect_lt(max(abs(ref_gradient(direct, p))), 2e-3)
  expect_equal(f$n_patterns, nrow(unique(cbind(rowSums(Y), z1, z2))))
})

test_that("a slope made of two scalars is not a common slope", {
  set.seed(9)
  N <- 200
  J <- 6
  x <- rep(0:1, 3)
  Y <- matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), 0.6 + 0.9 * x))), N)
  d <- list(N = N, J = J, person = rep(1:N, J), y = c(Y), x = rep(x, each = N))
  m <- jaba.graph::jaba_model({
    a0 ~ normal(0.5, 1)
    a1 ~ normal(0.5, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = (a0 + a1 * x) * theta[person], observed = TRUE)
  })
  gh <- ref_gh(41)
  direct <- function(p) {
    a <- p[1] + p[2] * x
    ref_log_marginal(sapply(gh$x, \(t) drop(plogis(sweep(2 * Y - 1, 2, t * a, "*"), log.p = TRUE) %*% rep(1, J))), gh$w)
  }
  f <- cond_ecm(cond_model(m, d), prior = "ml", n_nodes = 41, tol = 1e-9)
  p <- unlist(f$values[c("a0", "a1")])
  expect_equal(utils::tail(f$objective, 1), direct(p), tolerance = 1e-9)
  expect_lt(max(abs(ref_gradient(direct, p))), 1e-3)
  expect_false(f$collapse$setup$by_score)
})
