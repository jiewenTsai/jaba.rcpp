# cond_simulate()：由模型與設計產生資料，真值留在 attr(, "truth")

test_that("moments: item means and time variances agree with integration", {
  skip_on_cran()
  set.seed(1)
  m <- rt_example("cross")
  at <- list(a = c(0.8, 1.2, 1.6), b = c(-1, 0, 0.7), lambda = c(3, 3.5, 4), sigma2 = c(0.2, 0.3, 0.4), rho = c(-0.3, 0, 0.3), v = 0.25)
  d <- cond_simulate(m, rt_index(20000, 3), at = at)
  p <- vapply(1:3, \(j) integrate(\(t) plogis(at$a[j] * (t - at$b[j])) * dnorm(t), -8, 8)$value, 0)
  expect_lt(max(abs(tapply(d$y, d$item, mean) - p)), 0.01)
  expect_lt(max(abs(tapply(d$lt, d$item_t, mean) - at$lambda)), 0.02)
  expect_lt(max(abs(tapply(d$lt, d$item_t, var) - (at$sigma2 + at$v + at$rho^2))), 0.03)
  # 反應與時間的共變異數：-rho 乘上 cov(y, theta)
  covs <- vapply(1:3, \(j) integrate(\(t) t * plogis(at$a[j] * (t - at$b[j])) * dnorm(t), -8, 8)$value, 0)
  expect_lt(max(abs(vapply(1:3, \(j) cov(d$y[as.integer(d$item) == j], d$lt[as.integer(d$item_t) == j]), 0) + at$rho * covs)), 0.015)
})

test_that("truth, new persons, scalars in `at`, names", {
  m <- rt_example("null")
  set.seed(2)
  design <- rt_index(50, 4)
  at <- list(a = 1, b = c(-1, 0, 0, 1), lambda = 3, sigma2 = 0.3, cc = 0.2, v = 0.3)
  d <- cond_simulate(m, design, at = at)
  truth <- attr(d, "truth")
  expect_equal(as.numeric(truth$a), rep(1, 4))
  expect_length(truth$theta, 50)
  d2 <- cond_simulate(m, design, at = at)
  expect_false(identical(attr(d2, "truth")$theta, truth$theta))
  # 同一組 theta：兩份資料的時間平均只差殘差
  d3 <- cond_simulate(m, d, at = c(at, list(theta = truth$theta, zeta = truth$zeta)))
  expect_equal(attr(d3, "truth")$zeta, truth$zeta)
  expect_false(identical(d3$lt, d$lt))
  # 直接給 cond_model()
  expect_s3_class(cond_model(m, d), "jaba_cond")
})

test_that("own models: rows from the index, other distributions, compiled model with `at`", {
  set.seed(3)
  M <- jaba.graph::jaba_model
  m <- M({
    beta ~ normal(0, 1, dim = 2)
    s ~ half_normal(1)
    y ~ normal(X %*% beta, s, observed = TRUE)
  })
  X <- cbind(1, rnorm(500))
  d <- cond_simulate(m, list(X = X), at = list(beta = c(1, 2), s = 0.1))
  expect_length(d$y, 500)
  expect_equal(unname(coef(lm(d$y ~ X[, 2]))), c(1, 2), tolerance = 0.02)
  m <- M({
    g ~ normal(0, 1, dim = 3)
    y ~ poisson(log = g[group], observed = TRUE)
  })
  d <- cond_simulate(m, list(group = rep(1:3, 400)), at = list(g = log(c(1, 2, 4))))
  expect_type(d$y, "integer")
  expect_equal(as.numeric(tapply(d$y, d$group, mean)), c(1, 2, 4), tolerance = 0.1)
  m <- M({
    cut ~ normal(0, 2, dim = 2) |> ordered()
    y ~ ordered_logistic(x, cut, observed = TRUE)
  })
  d <- cond_simulate(m, list(x = rep(0, 3000)), at = list(cut = c(-1, 1)))
  expect_equal(as.numeric(table(d$y)) / 3000, diff(c(0, plogis(c(-1, 1)), 1)), tolerance = 0.05)
  cm <- cond_model(m, d)
  d2 <- cond_simulate(cm, at = list(cut = c(-3, 3)))
  expect_gt(mean(d2$y == 2), 0.85)
  # 沒有 at 與 data 時照舊回傳值
  expect_named(cond_simulate(cm), names(cm$values))
  expect_equal(cond_simulate(cm, what = "data")$cut, cm$values$cut)
})

test_that("messages", {
  design <- rt_index(20, 3)[c("N", "J", "person", "item")]
  irt <- rt_example("irt")
  expect_error(cond_simulate(irt), "needs `data`")
  expect_error(cond_simulate(irt, design, at = list(bb = 1)), "no unknown variable `bb`. Did you mean `b`")
  expect_error(cond_simulate(irt, design, at = list(b = c(1, 2))), "`at$b` must have 1 or 3 numbers", fixed = TRUE)
  expect_error(cond_simulate(with_line(irt, quote(b ~ flat(dim = J))), design), "`b` has a flat prior")
  expect_error(cond_simulate(irt, design, at = list(1)), "named list")
  expect_error(cond_simulate(3), "needs a model")
  m <- jaba.graph::jaba_model({
    m ~ normal(0, 1)
    y ~ normal(m, 1, observed = TRUE)
  })
  expect_error(cond_simulate(m, list(K = 2)), "cannot tell how many rows `y`")
  expect_length(cond_simulate(cond_model(m, list(y = rnorm(7))), at = list(m = 2))$y, 7)
})

test_that("data from a fit have persons that differ, and the item means of the estimates", {
  cm <- cond_model(model_2pl, sim_2pl(N = 2000, J = 4))
  fit <- cond_ecm(cm)
  set.seed(1)
  expect_message(s <- cond_simulate(fit$cm, fit$values, "data"), "only starting values of `theta`")
  m <- \(y) rowSums(matrix(y, 2000))
  expect_equal(var(m(s$y)), var(m(cm$source$data$y)), tolerance = 0.15)
  d <- cond_simulate(fit)
  expect_named(d, names(cm$source$data), ignore.order = TRUE)
  expect_equal(var(m(d$y)), var(m(cm$source$data$y)), tolerance = 0.15)
  expect_equal(mean(cond_simulate(fit, at = list(b = rep(9, 4)))$y), 0, tolerance = 0.01)
  g <- suppressWarnings(cond_gibbs(cm, n_iter = 5, n_burn = 5))
  expect_error(cond_simulate(g), "takes a cond_ecm\\(\\) fit")
})

test_that("priors that cannot be simulated from, and a design that is not whole", {
  d <- rt_index(20, 3)
  j <- rt_example("cross") |> with_line(quote(lambda ~ normal(lt_mean, lt_sd, dim = J, lower = 0))) |>
    with_line(quote(sigma2 ~ inv_gamma(0.001, 0.001, dim = J))) |> with_line(quote(v ~ inv_gamma(0.001, 0.001)))
  expect_error(cond_simulate(j, d), "reads `lt_mean`.*design\\$lt_mean <- ")
  d$lt_mean <- 3
  d$lt_sd <- 0.5
  set.seed(1)
  expect_error(cond_simulate(j, d), "not finite.*at = list\\(")
  x <- cond_simulate(j, d, at = list(sigma2 = 0.3, v = 0.2))
  expect_true(all(is.finite(x$lt)))
})
