# 模擬校準與 Geweke 檢定的介面（R/sbc.R、R/checks.R）

model_mean <- jaba.graph::jaba_model({
  mu ~ normal(0, 1)
  s2 ~ inv_gamma(3, 2)
  y ~ normal(mu, sqrt(s2), observed = TRUE)
})

test_that("cond_sbc() passes the right posterior and fails a wrong one", {
  set.seed(1)
  cm <- cond_model(model_mean, list(y = stats::rnorm(6)))
  short <- \(cm) cond_gibbs(cm, n_iter = 400, n_burn = 20)
  r <- cond_sbc(cm, n_rep = 100, n_draws = 39, fit = short)
  expect_s3_class(r, "jaba_cond_check")
  expect_equal(r$check, c("mu", "s2"))
  expect_true(attr(r, "passed"))
  expect_equal(dim(attr(r, "ranks")), c(100, 2))
  narrow <- function(cm) {
    f <- short(cm)
    f$draws[, "mu"] <- mean(f$draws[, "mu"]) + 0.4 * (f$draws[, "mu"] - mean(f$draws[, "mu"]))
    f
  }
  r <- cond_sbc(cm, n_rep = 100, n_draws = 39, fit = narrow)
  expect_equal(r$passed, c(FALSE, TRUE))
  expect_error(cond_sbc(cm, n_rep = 20, fit = \(cm) cond_gibbs(cm, n_iter = 10, n_burn = 5)), "returned 10 draws, fewer than n_draws = 99")
  expect_error(cond_sbc(cm, n_rep = 5), "20 or more")
})

test_that("cond_sbc() covers collapse = TRUE", {
  skip_on_cran()
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), sim_2pl(N = 30, J = 3))
  set.seed(2)
  r <- cond_sbc(cm, n_rep = 40, n_draws = 19, fit = \(cm) cond_gibbs(cm, n_iter = 500, n_burn = 300, collapse = TRUE, n_weights = 0))
  expect_true(attr(r, "passed"))
})

test_that("cond_geweke() reports p-values, and fails for a sampler with another prior", {
  set.seed(3)
  d <- list(y = stats::rnorm(6))
  cm <- cond_model(model_mean, d)
  r <- cond_geweke(cm, n_iter = 5000, n_forward = 5000, n_warmup = 200)
  expect_named(r, c("check", "forward", "chain", "ess", "z", "p.value", "p.holm", "passed"))
  expect_true(attr(r, "passed"))
  expect_equal(r$p.value, 2 * stats::pnorm(-abs(r$z)))
  # 逆 Gamma 的形狀寫錯
  wrong <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    s2 ~ inv_gamma(3.5, 2)
    y ~ normal(mu, sqrt(s2), observed = TRUE)
  })
  r <- cond_geweke(cm, n_iter = 5000, n_forward = 5000, n_warmup = 200, simulate_from = cond_model(wrong, d))
  expect_false(attr(r, "passed"))
  expect_error(cond_geweke(cm, simulate_from = cond_model(model_mean, list(y = 1:3 + 0.5))), "look at `y`")
})
