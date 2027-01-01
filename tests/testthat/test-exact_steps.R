# Exact draws given auxiliary variables (R/exact_steps.R)

test_that("coefficient vectors, half-t scales and asymmetric Laplace parts are drawn exactly", {
  set.seed(1)
  d <- list(X = matrix(stats::rnorm(120), 40), z = stats::rnorm(40), P = 3, N = 40, y = stats::rnorm(40), k = stats::rbinom(40, 1, 0.5))
  m1 <- jaba.graph::jaba_model({
    beta ~ normal(0, 1, dim = P)
    s ~ half_t(3, 1)
    y ~ normal(X %*% beta + z, s, observed = TRUE)
  })
  m2 <- jaba.graph::jaba_model({
    beta ~ normal(0, 1, dim = P, lower = -0.2)
    v ~ inv_gamma(3, 2)
    x ~ asymmetric_laplace(X %*% beta, v, 0.3, dim = N)
    y ~ asymmetric_laplace(x, 0.5 * v, 0.7, observed = TRUE)
    k ~ bernoulli(logit = x, observed = TRUE)
  })
  m3 <- jaba.graph::jaba_model({
    beta ~ normal(0, 1, dim = P)
    k ~ bernoulli(probit = X %*% beta, observed = TRUE)
  })
  kinds <- list(c(beta = "coef", s = "scale"), c(beta = "coef", v = "scale", x = "normal"), c(beta = "coef"))
  for (i in 1:3) {
    cm <- cond_model(list(m1, m2, m3)[[i]], d)
    p <- cond_plan(cm)
    expect_equal(vapply(p, `[[`, "", "exact")[names(kinds[[i]])], kinds[[i]])
    # ECM still sees mh
    expect_true(all(vapply(p, `[[`, "", "update") == "mh"))
    expect_lt(max(cond_check_conditionals(cm, p)), tol_constant_spread)
  }
})

test_that("a linear regression has the closed-form posterior", {
  set.seed(2)
  X <- matrix(stats::rnorm(90), 30)
  y <- drop(X %*% c(1, -1, 0.5)) + stats::rnorm(30, 0, 0.7)
  m <- jaba.graph::jaba_model({
    beta ~ normal(0, 2, dim = P)
    y ~ normal(X %*% beta, 0.7, observed = TRUE)
  })
  set.seed(3)
  f <- cond_gibbs(cond_model(m, list(X = X, y = y, P = 3)), n_iter = 20000, n_burn = 10)
  Q <- crossprod(X) / 0.49 + diag(1 / 4, 3)
  mu <- solve(Q, crossprod(X, y) / 0.49)
  se <- sqrt(diag(solve(Q)) / 20000)
  expect_lt(max(abs(colMeans(f$draws) - mu) / se), 4)
  expect_equal(unname(stats::cov(f$draws)), solve(Q), tolerance = 0.05)
})

test_that("the scale of an asymmetric Laplace sample has the posterior of a grid", {
  set.seed(5)
  y <- c(stats::rexp(15), -stats::rexp(10, 3))
  m <- jaba.graph::jaba_model({
    s ~ half_t(3, 1)
    y ~ asymmetric_laplace(0, s, 0.4, observed = TRUE)
  })
  g <- seq(0.001, 5, length.out = 20000)
  loss <- sum(y * (0.4 - (y < 0)))
  lp <- -25 * log(g) - loss / g + stats::dt(g, 3, log = TRUE)
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  set.seed(6)
  x <- cond_gibbs(cond_model(m, list(y = y)), n_iter = 20000, n_burn = 10)$draws[, 1]
  mu <- sum(w * g)
  s <- sqrt(sum(w * (g - mu)^2))
  expect_lt(abs(mean(x) - mu) / (s / sqrt(20000)), 5)
  expect_equal(stats::sd(x), s, tolerance = 0.05)
})

test_that("Geweke: regression of a latent quantile, with the rescaling step", {
  skip_on_cran()
  # y has a lot of noise and v a narrow prior: the chain moves fast, and only then does the test have power
  m <- jaba.graph::jaba_model({
    g ~ normal(0, 0.5)
    v ~ inv_gamma(10, 4)
    z ~ asymmetric_laplace(g * x, v, 0.3, dim = N)
    y ~ normal(z[id], 3, observed = TRUE)
  })
  set.seed(1)
  cm <- cond_model(m, list(x = c(-1, 0, 1, 2), N = 4, id = 1:4, y = stats::rnorm(4)))
  expect_true("rescale" %in% sweep_steps(cm)$update)
  set.seed(2)
  for (p in list(cond_plan(cm), plan_joint(cm, marginalize = list(g = "z")))) {
    r <- cond_geweke(cm, p, n_iter = 8000, n_forward = 20000)
    expect_true(attr(r, "passed"))
    expect_gt(min(r$ess), 400)
  }
})

test_that("random draws at the edges of the parameter space", {
  set.seed(1)
  # The mean is a million times the shape: shape / x is close to a chi-squared with 1 degree of freedom
  x <- 1 / jaba.rcpp:::.draw_invgauss(rep(1e6, 2e5), rep(1, 2e5))
  expect_equal(unname(stats::quantile(x, c(0.1, 0.5, 0.9))), stats::qchisq(c(0.1, 0.5, 0.9), 1), tolerance = 0.03)
  # Truncated normal more than 8 standard deviations from the mean
  z <- jaba.rcpp:::.draw_tgauss(rep(1, 1e5), rep(0, 1e5), rep(8, 1e5), rep(Inf, 1e5))
  expect_gte(min(z), 8)
  expect_equal(mean(z), 8.12137, tolerance = 1e-4)
})
