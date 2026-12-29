# Metropolis 步長、起始值與資料的單位（R/step_size.R）

set.seed(5)
n <- 120
x0 <- rnorm(n)
y0 <- 3 + 0.8 * x0 + rnorm(n)

m_flat <- jaba.graph::jaba_model({
  mu ~ flat()
  b ~ flat()
  se ~ half_flat()
  y ~ normal(mu + b * x, se, observed = TRUE)
})

m_t <- jaba.graph::jaba_model({
  mu ~ normal(0, 10 * sy)
  b ~ normal(0, 5 * r)
  se ~ half_normal(3 * sy)
  y ~ student_t(4, mu + b * x, se, observed = TRUE)
})

ls_fit <- lm(y0 ~ x0)

near <- function(draws, mean, sd, tol = 0.35) {
  expect_lt(max(abs(colMeans(draws) - mean) / sd), tol)
  expect_lt(max(abs(log(apply(draws, 2, sd) / sd))), 0.25)
}

test_that("curve_size() finds the standard deviation from any first step", {
  sd <- c(1e-12, 1, 1e9)
  x <- c(0, 3, 1e9)
  second <- \(t) list(d = t^2 / sd^2, noise = rep(1e-13, 3))
  for (t0 in c(1e-8, 1, 1e8)) expect_equal(curve_size(second, rep(t0, 3)), sd, tolerance = 1e-6)
  # 沒有曲率：NA
  expect_true(is.na(curve_size(\(t) list(d = 0 * t, noise = 1e-13), 1)))
})

test_that("tuned_step() finds the step for 0.44 from a rate that is far off", {
  s <- 2.4 * 50
  rate <- 2 / pi * atan(2 / s)
  expect_equal(tuned_step(s, 1e5 * rate, 1e5) / rw_best, 1, tolerance = 0.05)
})

test_that("the draws do not depend on the units of y and x", {
  ref <- summary(ls_fit)
  mean <- c(coef(ls_fit), ref$sigma)
  sd <- c(ref$coefficients[, 2], ref$sigma / sqrt(2 * n))
  for (u in list(c(1, 1), c(1e8, 1e-8), c(1e-8, 1e8), c(1e4, 1e-12))) {
    sc <- c(u[1], u[1] / u[2], u[1])
    cm <- cond_model(m_flat, list(y = y0 * u[1], x = x0 * u[2]))
    set.seed(1)
    expect_no_warning(fit <- cond_gibbs(cm, n_iter = 1500, n_burn = 500))
    near(sweep(fit$draws, 2, sc, "/"), mean, sd)
  }
})

test_that("a Student t regression has the same draws in other units", {
  one <- lapply(list(c(1, 1), c(2^30, 2^-30)), \(u) {
    cm <- cond_model(m_t, list(y = y0 * u[1], x = x0 * u[2], sy = u[1], r = u[1] / u[2]))
    set.seed(1)
    sweep(cond_gibbs(cm, n_iter = 1000, n_burn = 500)$draws, 2, c(u[1], u[1] / u[2], u[1]), "/")
  })
  near(one[[2]], colMeans(one[[1]]), apply(one[[1]], 2, sd))
})

test_that("starting values with flat() priors come from the data, and init keeps its values", {
  cm <- cond_model(m_flat, list(y = y0 * 1e8, x = x0))
  plan <- cond_plan(cm)
  v <- flat_start(cm, plan)
  expect_lt(abs(v$mu / 1e8 - mean(y0)), 0.5)
  expect_true(v$se > 1e7 && v$se < 1e10)
  expect_equal(flat_start(cm, plan, "mu")$mu, cm$values$mu)
  # 沒有 flat() 先驗的模型不變
  ct <- cond_model(m_t, list(y = y0, x = x0, sy = 1, r = 1))
  expect_identical(flat_start(ct, cond_plan(ct)), ct$values)
})

test_that("an intercept and the slope of a covariate far from 0 are drawn together", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1e6)
    b ~ normal(0, 5)
    y ~ normal(mu + b * x, 1, observed = TRUE)
  })
  plan <- cond_plan(cond_model(m, list(y = y0, x = x0 + 1000)))
  expect_equal(lapply(attr(plan, "groups"), \(g) sort(g$vars)), list(c("b", "mu")))
  expect_null(attr(cond_plan(cond_model(m, list(y = y0, x = x0))), "groups"))
  set.seed(1)
  fit <- cond_gibbs(cond_model(m, list(y = y0, x = x0 + 1000)), n_iter = 1000, n_burn = 200)
  near(fit$draws[, "b", drop = FALSE], coef(ls_fit)[2], 1 / sqrt(sum((x0 - mean(x0))^2)))
  # Metropolis 步驟：換座標
  set.seed(1)
  fit <- cond_gibbs(cond_model(m_flat, list(y = y0, x = x0 + 1000)), n_iter = 2000, n_burn = 1500)
  near(fit$draws[, "b", drop = FALSE], coef(ls_fit)[2], summary(ls_fit)$coefficients[2, 2])
})

test_that("group_whiten() and group_resize() keep the values", {
  cm <- cond_model(m_flat, list(y = y0, x = x0 + 500), init = list(mu = 2, b = 0.3, se = 1.2))
  g <- mh_groups(cm, cond_plan(cm))[[1]]
  step <- list(mu = 0.3, b = 6e-4, se = 0.5)
  g <- group_resize(g, step)
  u <- group_free(g, cm$values)
  g$P <- list(group_curvature(cm, g, cm$values, u))
  g <- group_whiten(g)
  expect_false(is.null(g$A))
  g <- group_resize(g, list(mu = 3, b = 6e-5, se = 0.5))
  back <- group_set(g, cm$values, group_free(g, cm$values))
  expect_equal(back[c("mu", "b", "se")], cm$values[c("mu", "b", "se")], tolerance = 1e-8)
  P <- group_curvature(cm, g, cm$values, group_free(g, cm$values))[1, 1:2, 1:2]
  expect_lt(abs(cov2cor(P)[1, 2]), 0.05)
})

test_that("steps that are not tuned and chains that still move give one warning with the names", {
  cm <- cond_model(m_flat, list(y = y0 * 1e8, x = x0))
  seen <- character()
  set.seed(1)
  withCallingHandlers(cond_gibbs(cm, n_iter = 1000, n_burn = 0, chains = 2, init = list(list(mu = 0, b = 0, se = 1), list(mu = 0, b = 0, se = 1))),
    warning = \(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(grep("are not tuned", seen), 1)
  expect_match(seen[grep("are not tuned", seen)], "`mu`")
  draws <- cbind(mu = seq(0, 100, length.out = 1000) + rnorm(1000), b = cumsum(rnorm(1000)) * 1e-3 + rep(c(0, 9, 1, 9), each = 250), se = rexp(1000))
  state <- list(step = list(mu = 1, b = 1, se = 1))
  out <- drifting_draws(cm, state, draws)
  expect_equal(out, list(moving = "mu", stuck = "b", few = character()))
})

test_that("a chain with an effective sample size between 10 and 40 gives a warning", {
  cm <- cond_model(m_flat, list(y = y0, x = x0))
  ess <- 0
  seed <- 0
  while (ess < 15 || ess > 35) {
    set.seed(seed <- seed + 1)
    mu <- as.numeric(stats::arima.sim(list(ar = 0.95), 1000))
    ess <- mcmc_ess(mu)
  }
  out <- drifting_draws(cm, list(step = list(mu = 1, b = 1, se = 1)), cbind(mu = mu, b = rnorm(1000), se = rexp(1000)))
  expect_equal(out$few, "mu")
  expect_warning(warn_slow(list(out)), "`mu`.* below 40")
  expect_no_warning(warn_slow(list(drifting_draws(cm, list(step = list(mu = 1)), cbind(mu = rnorm(1000))))))
})

test_that("cond_gradient() and cond_step_mala() follow the units", {
  fits <- lapply(c(1, 2^30), \(u) {
    cs <- cond_setup(cond_model(m_t, list(y = y0 * u, x = x0, sy = u, r = u)), "gibbs")
    cs <- set_step(cs, "all", cond_step_mala(c("mu", "b", "se"), joint = TRUE), replaces = c("mu", "b", "se"))
    set.seed(1)
    cond_fit(cs, n_iter = 1500, n_burn = 1000)$draws / u
  })
  near(fits[[2]], colMeans(fits[[1]]), apply(fits[[1]], 2, sd))
})

test_that("moves = FALSE stays FALSE during the burn-in", {
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 10)
    s ~ half_normal(1)
    y ~ normal(b * x, s, observed = TRUE)
  }), list(x = 1:20 / 10, y = 1:20 / 5 + sin(1:20)))
  plan <- jaba.rcpp:::gibbs_plan(cond_plan(cm), "rw")
  state <- jaba.rcpp:::gibbs_state(cm, plan, cm$values)
  expect_null(jaba.rcpp:::steps_learn(cm, plan, state, 20, 100)$moves)
})
