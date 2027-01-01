# cond_check_ecm() must show every kind of wrong result: a good solution passes everything, and breaking one thing makes
# only that check large

test_that("a good fit passes every check", {
  d <- sim_2pl(N = 100, J = 5, seed = 5)
  d$log_t <- NULL
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml")
  chk <- cond_check_ecm(fit, seed = 1)
  expect_s3_class(chk, c("jaba_cond_check", "jaba_cond_table", "data.frame"), exact = TRUE)
  expect_named(chk, c("check", "worst", "limit", "passed", "detail"))
  expect_true(attr(chk, "passed"))
  expect_lt(chk$gradient, 0.05)
  expect_equal(chk$bound_gradient, 0)
  expect_lt(chk$node_spacing, 1.5)
  expect_lt(abs(chk$grid_change), 0.01)
  expect_equal(chk$rows_wrong, 0)
  expect_lt(abs(chk$collapse_diff), 1e-8)
  expect_equal(chk$unbounded, 0)
  expect_lt(abs(chk$starts), 1e-3)
  expect_match(chk$detail[chk$check == "starts"], "3 of 3 starts")
  # x$gradient is the worst of that row; the column names stay as they were
  expect_equal(chk$gradient, chk$worst[2])
  expect_null(chk$nothing)
  expect_output(print(chk), "All checks passed")
  # seed does not touch the user's random numbers
  set.seed(9)
  before <- .Random.seed
  expect_equal(cond_check_ecm(fit, seed = 1), chk)
  expect_identical(.Random.seed, before)
  expect_true(is.na(cond_check_ecm(fit, n_start = 0)$starts))
  expect_error(cond_check_ecm(fit, n_start = -1), "whole number")
})

test_that("a local maximum shows in `starts`, with values to go on from", {
  # Classes of a mixture: two classes split one cluster and the third covers two clusters, a local solution
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 20, dim = 3)
    w ~ dirichlet(c(2, 2, 2))
    k ~ categorical(w, dim = N) |> enumerate()
    y ~ normal(mu[k], 0.5, observed = TRUE)
  })
  set.seed(1)
  y <- c(rnorm(40, -2, 0.5), rnorm(40, 2, 0.5), rnorm(40, 20, 0.5))
  cm <- cond_model(m, list(y = y, N = 120), inits = list(mu = c(-1, 1, 15)))
  poor <- cond_ecm(cm, init = list(mu = c(0, 19.5, 20.5)))
  chk <- cond_check_ecm(poor, seed = 1)
  expect_false(attr(chk, "passed"))
  expect_equal(chk$check[chk$passed %in% FALSE], "starts")
  expect_output(print(chk), "Failed: starts")
  better <- cond_ecm(cm, init = attr(chk, "better"))
  expect_equal(utils::tail(better$objective, 1) - utils::tail(poor$objective, 1), chk$starts, tolerance = 1e-4)
})

test_that("a corner that is not the maximum shows in bound_gradient", {
  m <- jaba.graph::jaba_model({
    be ~ normal(0, 100, dim = 2, lower = 0)
    y ~ normal(X %*% be, 1, observed = TRUE)
  })
  set.seed(1)
  X <- matrix(rnorm(100), 50)
  y <- drop(X %*% c(1, -0.5)) + rnorm(50)
  f <- cond_ecm(cond_model(m, list(X = X, y = y)), prior = "ml", init = list(be = c(0.5, 0.5)))
  # The second is at its bound: the derivative is X2'(y - X1 b1), which is negative
  f$values$be[2] <- 0
  ok <- cond_check_ecm(f)$bound_gradient
  expect_equal(ok, sum(X[, 2] * (y - X %*% f$values$be)), tolerance = 1e-3)
  expect_lt(ok, 0)
  f$values$be[] <- 0
  expect_equal(cond_check_ecm(f)$bound_gradient, max(crossprod(X, y)), tolerance = 1e-3)
})

test_that("wrongly merged persons and lost rows show", {
  # Few response patterns, so some persons are merged
  d <- sim_2pl(N = 100, J = 4, seed = 5)
  d$log_t <- NULL
  f <- cond_ecm(cond_model(model_2pl, d), prior = "ml")
  expect_false(is.null(f$collapse))
  f$collapse$setup$freq[1] <- f$collapse$setup$freq[1] + 1
  expect_gt(abs(cond_check_ecm(f)$collapse_diff), 0.1)
  f$rows_used$used[1] <- f$rows_used$used[1] - 4
  expect_equal(cond_check_ecm(f)$rows_wrong, 4)
})

test_that("cond_geweke() and cond_check_ecm() refuse settings and objects they cannot use", {
  cm <- cond_model(model_2pl, sim_2pl(N = 10))
  expect_error(cond_geweke(cm, n_iter = 100, n_forward = 10), "`n_iter` must be at least 10 times `n_starts`")
  expect_error(cond_check_ecm(3), "needs a cond_ecm\\(\\) fit")
})
