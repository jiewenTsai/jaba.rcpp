# Smooth curves in cond_gibbs(): (curve_sd, w) are drawn together

test_that("the weights of a curve and their SD are drawn together", {
  cm <- smooth_cm(smooth_m1, smooth_data1())
  plan <- cond_plan(cm)
  expect_equal(plan$w$update, "curve")
  expect_true(plan$w$curve$constant)
  s <- sweep_steps(cm)
  expect_equal(s$variables[s$step == "w"], "curve_sd, w")
  expect_false("curve_sd" %in% s$step)
})

test_that("which SDs are drawn with the weights", {
  joint <- function(code, dat) {
    b <- cond_plan(smooth_cm(code, dat))$w
    if (b$update == "curve") vapply(b$curve$joint, \(j) j$elem, numeric(1)) else paste(c(b$update, b$exact), collapse = " ")
  }
  expect_equal(joint(smooth_mA, smooth_dataA()), c(1, 2))
  expect_equal(joint(smooth_mB, smooth_dataB()), 1)
  dat <- smooth_data1()
  with_prior <- function(prior, also = NULL, data = dat) {
    code <- bquote({
      s ~ gamma(2, 2)
      w ~ .(prior)
      y ~ normal(wiggle %*% w, .(also %||% quote(0.5))) |> manifest()
    })
    joint(do.call(jaba.graph::jaba_model, list(code)), data)
  }
  `%||%` <- \(a, b) if (is.null(a)) b else a
  expect_equal(with_prior(quote(normal(0, s, dim = K))), 1)
  # Other rows read s too, or s has a coefficient: w is still drawn as a whole (the same step as X %*% beta), and s uses its
  # own step
  expect_equal(with_prior(quote(normal(0, s, dim = K)), quote(s)), "mh coef")
  expect_equal(with_prior(quote(normal(0, 2 * s, dim = K))), "mh coef")
  # The same for a truncated prior and for fixed elements
  expect_equal(with_prior(quote(normal(0, s, dim = K, lower = -1))), "mh coef")
  expect_equal(with_prior(quote(normal(0, s, dim = K) |> fix(c(0, rep(NA, 17))))), "mh coef")
})

test_that("the planned density of a curve block is the model's", {
  set.seed(3)
  for (cm in list(smooth_cm(smooth_m1, smooth_data1(n = 60)), smooth_cm(smooth_m2, smooth_data2(N = 40, J = 4)),
    smooth_cm(smooth_mA, smooth_dataA(60)), smooth_cm(smooth_mB, smooth_dataB(60)), smooth_cm(smooth_mC, smooth_dataC(20, 6)))) {
    expect_lt(max(cond_check_conditionals(cm)), 1e-6)
  }
  # probit, a mean that is not 0, Z times another unknown, a standard deviation with a coefficient
  d <- smooth_dataB(80)
  cm <- smooth_cm(jaba.graph::jaba_model({
    m ~ normal(0, 1)
    s ~ lognormal(0, 1)
    b ~ normal(1, 1)
    w ~ normal(m, 2 * s, dim = K)
    y ~ bernoulli(probit = b * (wiggle %*% w)) |> manifest()
  }), d)
  plan <- cond_plan(cm)
  expect_equal(plan$w$exact, "coef")
  expect_lt(max(cond_check_conditionals(cm, plan)), 1e-6)
})

test_that("the joint draw leaves the posterior unchanged", {
  # Parameters from the prior, data from the model, five sweeps: the distribution of the parameters must still be the prior
  d <- smooth_data2(N = 60, J = 5)
  cm <- smooth_cm(smooth_m2, d)
  plan <- cond_plan(cm)
  own <- jaba.rcpp:::curve_own(plan)
  steps <- jaba.rcpp:::gibbs_steps(cm, plan)
  set.seed(12)
  out <- t(replicate(1000, {
    v <- simulate_values(cm, cm$values, cm$held_data)
    st <- jaba.rcpp:::gibbs_state(cm, own, v)
    st$steps <- steps
    for (i in 1:5) {
      st$it <- i
      st <- gibbs_sweep(cm, plan, st)
    }
    x <- st$values
    c(x$curve_sd, x$slope, x$w[2] / x$curve_sd, x$a[1], x$d[1], mean(x$theta - x$slope * d$line - d$wiggle %*% x$w) * sqrt(60))
  }))
  p <- suppressWarnings(c(ks.test(out[, 1], "pgamma", 2, 2)$p.value, ks.test(out[, 2], "pnorm")$p.value,
    ks.test(out[, 3], "pnorm")$p.value, ks.test(out[, 4], "plnorm", 0, 0.5)$p.value,
    ks.test(out[, 5], "pnorm", 0, 2)$p.value, ks.test(out[, 6], "pnorm")$p.value))
  expect_gt(min(p), 0.001)
})

test_that("the SDs of two curves mix well, and smooth_curve() reads the draws", {
  d <- smooth_dataA()
  cm <- smooth_cm(smooth_mA, d)
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 2000, n_burn = 1000)
  s <- summary(g)
  sds <- s[startsWith(s$par, "curve_sd"), ]
  expect_equal(sds$estimate, c(0.60, 0.21), tolerance = 0.05 / 0.4)
  expect_gt(min(sds$ess_bulk), 1000)
  cv <- jaba.graph::smooth_curve(g, d$basis, at = c(7, 10, 13))
  expect_equal(cv$by, rep(1:2, each = 3))
  expect_equal(cv$curve, jaba.graph::smooth_curve(as.matrix(g), d$basis, at = c(7, 10, 13))$curve)
  expect_true(all(cv$lower < cv$curve & cv$curve < cv$upper))
})
