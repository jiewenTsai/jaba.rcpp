# 參數的函數：delta 法和手算的比，抽樣值逐次算

m_reg <- jaba.graph::jaba_model({
  b ~ normal(0, 10)
  v ~ half_t_var(3, 1)
  y ~ normal(b * x, sqrt(v), observed = TRUE)
})
reg_data <- function(n = 90) {
  set.seed(5)
  x <- rnorm(n)
  list(x = x, y = 0.5 * x + rnorm(n))
}

test_that("delta method by hand, with and without limits", {
  fit <- cond_ecm(cond_model(m_reg, reg_data()), prior = "ml", tol = 1e-12)
  V <- vcov(fit)
  b <- fit$values$b
  v <- fit$values$v
  r <- cond_derived(fit, cor = b / sqrt(b^2 + v), twice = 2 * b, limits = list(cor = c(-1, 1)))
  expect_named(r, c("par", "estimate", "se", "lower", "upper"))
  expect_equal(r$par, c("cor", "twice"))
  est <- b / sqrt(b^2 + v)
  g <- c(v / (b^2 + v)^1.5, -b / 2 / (b^2 + v)^1.5)
  se <- sqrt(drop(g %*% V %*% g))
  expect_equal(r$estimate, c(est, 2 * b), tolerance = 1e-10)
  expect_equal(r$se, c(se, 2 * sqrt(V["b", "b"])), tolerance = 1e-6)
  # 有界的在 Fisher z 上算
  z <- stats::qnorm(0.975) * se / (1 - est^2)
  expect_equal(c(r$lower[1], r$upper[1]), tanh(atanh(est) + c(-z, z)), tolerance = 1e-6)
  expect_equal(r$upper[2], 2 * b + stats::qnorm(0.975) * r$se[2], tolerance = 1e-8)
  expect_equal(cond_derived(fit, twice = 2 * b, level = 0.5)$upper, 2 * b + stats::qnorm(0.75) * r$se[2], tolerance = 1e-8)
})

test_that("vectors keep the labels, fixed elements count as known, and wrong names stop", {
  d <- sim_2pl(N = 100, J = 3)
  d$item <- factor(c("x", "y", "z")[d$item])
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0) |> fix(fa)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, c(d, list(fa = c(1, NA, NA)))))
  r <- cond_derived(fit, d = -a * b, first = a[1], gap = b[J] - b[1])
  expect_equal(r$par, c("d[x]", "d[y]", "d[z]", "first", "gap"))
  expect_equal(r$estimate[1:3], -fit$values$a * fit$values$b, ignore_attr = TRUE)
  se <- cond_se(fit)
  expect_equal(r$se[1], se$se$b[1], tolerance = 1e-6)
  expect_true(is.na(r$se[4]))
  V <- se$vcov
  expect_equal(r$se[5], sqrt(V["b[x]", "b[x]"] + V["b[z]", "b[z]"] - 2 * V["b[x]", "b[z]"]), tolerance = 1e-6)
  k <- 2
  expect_equal(cond_derived(fit, s = k * b[2])$se, 2 * se$se$b[2], tolerance = 1e-6)
  expect_error(cond_derived(fit, d = a * bb), "reads `bb`, which is not in the model")
  expect_error(cond_derived(fit, d = mean(theta)), "integrates out.*cond_scores")
  expect_error(cond_derived(fit, a * b), "its own name")
  expect_error(cond_derived(fit), "name = expression")
  expect_error(cond_derived(fit, d = b[2], limits = list(e = c(0, 1))), "`limits` must be")
  expect_error(cond_derived(fit, d = 5 + b[2], limits = list(d = c(0, 1))), "outside its `limits`")
})

test_that("a model can carry its derived quantities", {
  m <- m_reg
  attr(m, "derived") <- list(r2 = quote(b^2 / (b^2 + v)))
  attr(m, "derived_limits") <- list(r2 = c(0, 1))
  fit <- cond_ecm(cond_model(m, reg_data()))
  expect_equal(cond_derived(fit), cond_derived(fit, r2 = b^2 / (b^2 + v), limits = list(r2 = c(0, 1))))
})

test_that("draws: the expression is computed for every draw", {
  set.seed(2)
  g <- cond_gibbs(cond_model(m_reg, reg_data()), n_iter = 60, n_burn = 20, chains = 2)
  r <- cond_derived(g, cor = b / sqrt(b^2 + v), level = 0.9)
  D <- g$draws
  x <- D[, "b"] / sqrt(D[, "b"]^2 + D[, "v"])
  expect_equal(r$mean, mean(x))
  expect_equal(r$sd, sd(x))
  expect_equal(c(r$q5, r$q95), unname(quantile(x, c(0.05, 0.95))))
  expect_equal(unname(attr(r, "draws")[, "cor"]), unname(x))
  only <- cond_gibbs(cond_model(m_reg, reg_data()), n_iter = 10, n_burn = 5, monitor = "b")
  expect_error(cond_derived(only, cor = b / sqrt(b^2 + v)), "`v` was not monitored.*monitor = c\\(\"b\", \"v\"\\)")
  expect_equal(cond_derived(only, twice = 2 * b)$mean, 2 * mean(only$draws[, "b"]))
})

test_that("the correlation of rt_model() stays inside -1 and 1, also with the fixed variance", {
  set.seed(1)
  d <- cond_simulate(rt_model("null", speed_var = "fixed"), rt_design(60, 5), at = list(a = 1.2, cc = 0.93, lambda = 3, sigma2 = 0.4, b = c(-1, -0.5, 0, 0.5, 1)))
  fit <- cond_ecm(cond_model(rt_model("null", speed_var = "fixed"), d))
  r <- cond_derived(fit)
  k <- r$par == "cor_ability_speed"
  expect_gt(r$estimate[k], 0.7)
  expect_gt(r$estimate[k] + 1.96 * r$se[k], 1)
  expect_lt(max(r[k, grepl("lower|upper|^q|%", names(r))]), 1)
})
