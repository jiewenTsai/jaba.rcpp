# The density of ordered() is not divided by the probability of being increasing

test_that("ordered() with element-specific priors: a warning, and no simulation from the prior", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    k ~ normal(mu * x, 1, dim = 3) |> ordered()
    y ~ normal(k[g], 1, observed = TRUE)
  })
  d <- list(y = c(-0.2, 0.4, 0.1, 0.9, 0.3, 1), g = rep(1:3, 2), x = c(1, 0, -1))
  expect_warning(cm <- cond_model(m, d), "`k`.*order")
  # The density is the one in the documentation: the product of the priors, not divided by the probability of being
  # increasing
  v <- cm$values
  v$mu[] <- 0.7
  v$k[] <- c(-1, 0.2, 0.5)
  hand <- dnorm(0.7, log = TRUE) + sum(dnorm(v$k, 0.7 * d$x, 1, log = TRUE)) + sum(dnorm(d$y, v$k[d$g], 1, log = TRUE))
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
  expect_error(simulate_values(cm, cm$values), "ordered")
  expect_error(cond_geweke(cm, n_iter = 10, n_forward = 10, n_warmup = 10), "ordered")
})

test_that("ordered() with one shared prior gives no warning and passes the Geweke test", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    k ~ normal(mu, 1, dim = 3) |> ordered()
    y ~ normal(k[g], 1, observed = TRUE)
  })
  set.seed(1)
  expect_no_warning(cm <- cond_model(m, list(y = rnorm(6), g = rep(1:3, 2))))
  r <- cond_geweke(cm, n_iter = 6000, n_forward = 6000)
  expect_lt(max(abs(r$z)), 4)
})

test_that("known but different priors: the simulation is conditional on the order, not sorted", {
  m <- jaba.graph::jaba_model({
    k ~ normal(x, 1, dim = 3) |> ordered()
    y ~ normal(k[g], 1, observed = TRUE)
  })
  set.seed(2)
  cm <- cond_model(m, list(y = rnorm(6), g = rep(1:3, 2), x = c(1, 0, -1)))
  sim <- t(replicate(4000, simulate_values(cm, cm$values)$k))
  z <- sweep(matrix(rnorm(6e5), ncol = 3), 2, c(1, 0, -1), "+")
  ref <- z[z[, 1] < z[, 2] & z[, 2] < z[, 3], ]
  expect_lt(max(abs(colMeans(sim) - colMeans(ref)) / sqrt(apply(sim, 2, var) / 4000 + apply(ref, 2, var) / nrow(ref))), 4)
  expect_lt(max(abs(cond_geweke(cm, n_iter = 6000, n_forward = 6000)$z)), 4)
})
