# Bounds of each element, used together with the units of the parameters, standard errors and the exact draws of Gibbs

test_that("open and bounded elements of one variable agree with optim in any unit", {
  set.seed(1)
  n <- 200
  x2 <- stats::rnorm(n)
  x3 <- stats::rnorm(n)
  y0 <- 3 + x2 - 0.5 * x3 + stats::rnorm(n)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, tau, lower = lo, upper = hi, dim = 3)
    s ~ half_flat()
    y ~ normal(b[1] + b[2] * x2 + b[3] * x3, s, observed = TRUE)
  })
  # b[2] stops at 0.5, b[3] stops at 0; b[1] has no range
  f <- \(p) sum(stats::dnorm(y0, p[1] + 0.5 * x2, exp(p[2]), log = TRUE)) + stats::dnorm(p[1], 0, 100, log = TRUE)
  o <- stats::optim(c(2, 0), f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14))
  for (u in c(1, 1e6, 1e-6)) {
    cm <- cond_model(m, list(y = y0 * u, x2 = x2, x3 = x3, lo = c(-Inf, -Inf, 0), hi = c(Inf, 0.5 * u, Inf), tau = 100 * u))
    fit <- suppressWarnings(cond_ecm(cm))
    expect_true(fit$converged)
    expect_equal(as.vector(fit$values$b) / u, c(o$par[1], 0.5, 0), tolerance = 1e-5)
    expect_equal(fit$values$s / u, exp(o$par[2]), tolerance = 1e-5)
    # An element without a range does not stop at the edge of a range
    expect_false(any(c("b[1]", "s") %in% c(fit$at_limits, fit$running_away)))
  }
})

test_that("cond_se() gives NA with the reason when the likelihood bends in the integrated variable", {
  set.seed(3)
  N <- 60
  d <- list(person = rep(seq_len(N), 4), item = rep(1:4, each = N), N = N, J = 4)
  d$y <- stats::rbinom(4 * N, 1, 0.5)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = min(theta[person] - b[item], 0.3), observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d))
  expect_warning(s <- cond_se(fit), "min\\(\\) of an integrated variable.*gibbs\\(\\)")
  expect_true(all(is.na(s$se$b)))
})

test_that("exact Gibbs draws are not planned behind max() or min()", {
  set.seed(6)
  n <- 40
  d <- list(X = cbind(1, stats::rnorm(n)), y = stats::rnorm(n))
  how <- \(m) vapply(cond_plan(cond_model(m, d)), \(b) b$exact %||% b$update, "")
  expect_equal(unname(how(jaba.graph::jaba_model({
    beta ~ normal(0, 5, dim = 2)
    s ~ half_t(3, 1)
    y ~ normal(X %*% beta, s, observed = TRUE)
  }))), c("coef", "scale"))
  # The turns at 30 and 0.01 cannot be seen near the starting values
  expect_equal(unname(how(jaba.graph::jaba_model({
    beta ~ normal(0, 5, dim = 2)
    s ~ half_t(3, 1)
    y ~ normal(min(X %*% beta, 30), max(s, 0.01), observed = TRUE)
  }))), c("mh", "mh"))
})

test_that("chains start inside the bounds of each element", {
  lo <- c(-3, 0, 2, 10)
  hi <- c(-1, 1, 6, 11)
  set.seed(5)
  m <- jaba.graph::jaba_model({
    b ~ uniform(lo, hi, dim = 4)
    y ~ normal(b[g], 1, observed = TRUE)
  })
  cm <- cond_model(m, list(y = stats::rnorm(40, rep((lo + hi) / 2, 10)), g = rep(1:4, 10), lo = lo, hi = hi))
  for (i in 1:20) {
    b <- random_start(cm)$b
    expect_true(all(b > lo & b < hi))
    expect_false(identical(as.vector(b), as.vector(cm$values$b)))
  }
})
