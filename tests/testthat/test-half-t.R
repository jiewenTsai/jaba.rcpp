# half_t() and half_t_var(): available as soon as jaba is loaded
t_logd <- \(x, df, scale) jaba.graph::registered_distributions()$d_half_t$logd(x, list(df = df, scale = scale))
t_var_logd <- \(x, df, scale) jaba.graph::registered_distributions()$d_half_t_var$logd(x, list(df = df, scale = scale))

test_that("the densities are those of |t| and of its square", {
  x <- c(0.1, 0.7, 2.5)
  # t(3): p(t) = 6 sqrt(3) / (pi (3 + t^2)^2)
  t3 <- \(t) 6 * sqrt(3) / (pi * (3 + t^2)^2)
  expect_equal(exp(t_logd(x, 3, 1)), 2 * t3(x))
  expect_equal(exp(t_logd(x, 3, 2)), 2 * t3(x / 2) / 2)
  expect_equal(exp(t_var_logd(x^2, 3, 2)), 2 * t3(x / 2) / 2 / (2 * x))
  expect_equal(t_logd(-1, 3, 1), -Inf)
  expect_equal(t_var_logd(-1, 3, 1), -Inf)
  # The integral is 1: with the substitution sqrt(v)
  expect_equal(stats::integrate(\(s) exp(t_var_logd(s^2, 3, 1.5)) * 2 * s, 0, Inf)$value, 1, tolerance = 1e-6)
  expect_equal(stats::integrate(\(s) exp(t_logd(s, 4, 1.5)), 0, Inf)$value, 1, tolerance = 1e-6)
})

test_that("a model can use them, on the SD or on the variance, with the same posterior", {
  set.seed(4)
  y <- rnorm(40, 0, 1.3)
  m_sd <- jaba.graph::jaba_model({
    s ~ half_t(3, 1)
    y ~ normal(0, s, observed = TRUE)
  })
  m_var <- jaba.graph::jaba_model({
    v ~ half_t_var(3, 1)
    y ~ normal(0, sqrt(v), observed = TRUE)
  })
  # Mode: objective written by hand
  mode_sd <- stats::optimize(\(s) sum(dnorm(y, 0, s, log = TRUE)) + t_logd(s, 3, 1), c(0.5, 3), maximum = TRUE, tol = 1e-9)$maximum
  mode_var <- stats::optimize(\(v) sum(dnorm(y, 0, sqrt(v), log = TRUE)) + t_var_logd(v, 3, 1), c(0.2, 9), maximum = TRUE, tol = 1e-9)$maximum
  expect_equal(unname(coef(cond_ecm(cond_model(m_sd, list(y = y))))), mode_sd, tolerance = 1e-5)
  expect_equal(unname(coef(cond_ecm(cond_model(m_var, list(y = y))))), mode_var, tolerance = 1e-5)
  g <- seq(0.6, 3, length.out = 4001)
  w <- vapply(g, \(s) sum(dnorm(y, 0, s, log = TRUE)), 1) + t_logd(g, 3, 1)
  w <- exp(w - max(w))
  ref <- sum(w * g) / sum(w)
  set.seed(5)
  a <- summary(cond_gibbs(cond_model(m_sd, list(y = y)), n_iter = 6000, n_burn = 500))
  expect_lt(abs(a$mean - ref) / (a$sd / sqrt(a$ess)), 4)
  b <- cond_gibbs(cond_model(m_var, list(y = y)), n_iter = 6000, n_burn = 500)
  sb <- sqrt(b$draws[, 1])
  expect_lt(abs(mean(sb) - ref) / (stats::sd(sb) / sqrt(posterior::ess_basic(sb, split = FALSE))), 4)
})

test_that("simulation draws a half-t", {
  m <- jaba.graph::jaba_model({
    v ~ half_t_var(5, 2)
    y ~ normal(0, sqrt(v), observed = TRUE)
  })
  cm <- cond_model(m, list(y = 0))
  set.seed(6)
  s <- sqrt(replicate(4000, simulate_values(cm, cm$values)$v))
  # The median is 2 * qt(.75, 5)
  expect_equal(stats::median(s), 2 * stats::qt(0.75, 5), tolerance = 0.06)
})
