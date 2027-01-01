# The interface of the Geweke test

model_mean <- jaba.graph::jaba_model({
  mu ~ normal(0, 1)
  s2 ~ inv_gamma(3, 2)
  y ~ normal(mu, sqrt(s2), observed = TRUE)
})

test_that("cond_geweke() reports p-values, and fails for a sampler with another prior", {
  set.seed(3)
  d <- list(y = stats::rnorm(6))
  cm <- cond_model(model_mean, d)
  r <- cond_geweke(cm, n_iter = 5000, n_forward = 5000, n_warmup = 200)
  expect_named(r, c("check", "forward", "chain", "ess", "z", "p.value", "p.holm", "passed"))
  expect_true(attr(r, "passed"))
  expect_equal(r$p.value, 2 * stats::pnorm(-abs(r$z)))
  # The shape of the inverse Gamma is written wrong
  wrong <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    s2 ~ inv_gamma(3.5, 2)
    y ~ normal(mu, sqrt(s2), observed = TRUE)
  })
  r <- cond_geweke(cm, n_iter = 5000, n_forward = 5000, n_warmup = 200, simulate_from = cond_model(wrong, d))
  expect_false(attr(r, "passed"))
  expect_error(cond_geweke(cm, simulate_from = cond_model(model_mean, list(y = 1:3 + 0.5))), "look at `y`")
})
