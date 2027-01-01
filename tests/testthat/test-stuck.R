# A chain that does not move, and NaN, must stop the run; a constant must not be taken for draws

test_that("a density that is NaN at the starting values stops the sampler", {
  jaba.graph::register_distribution("jm_nan", "mu", \(x, mu) x * 0 / 0, init = \(mu) 0)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    y ~ jm_nan(a, observed = TRUE)
  })
  cm <- cond_model(m, list(y = c(1, 2)))
  expect_error(cond_gibbs(cm, n_iter = 20, n_burn = 20), "log density of `y` is NaN at row 1")
})

test_that("a chain whose proposals are all rejected stops", {
  # The density is finite at only one point
  jaba.graph::register_distribution("jm_point", "mu", log_prob = \(x, mu) ifelse(mu == 0, 0, -Inf))
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    y ~ jm_point(a, observed = TRUE)
  })
  cm <- cond_model(m, list(y = c(1, 2)))
  set.seed(1)
  expect_error(cond_gibbs(cm, n_iter = 300, n_burn = 100), "`a` never moved: all 400 proposals")
})

test_that("draws that are not finite stop the sampler", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1)
    y ~ normal(a + b, 1, observed = TRUE)
  })
  cm <- cond_model(m, list(y = c(1, 2)))
  cm2 <- cm
  cm2$values$a[] <- NaN
  expect_error(gibbs_run(cm2, cond_plan(cm), gibbs_settings(cm, list(monitor = "a", rng = "r", mh = "rw", moves = FALSE), 60, 0), cm2$values), "NaN|not finite")
})
