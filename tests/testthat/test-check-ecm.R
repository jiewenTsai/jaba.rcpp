# cond_check_ecm() 要看得出每一種算錯的情況：好的解全部通過，弄壞一項就只有那一項變大

test_that("a good fit passes every check", {
  d <- sim_2pl(N = 100, J = 5, seed = 5)
  d$log_t <- NULL
  chk <- cond_check_ecm(cond_ecm(cond_model(model_2pl, d), prior = "ml"))
  expect_lt(chk$gradient, 0.05)
  expect_equal(chk$bound_gradient, 0)
  expect_lt(chk$node_spacing, 1.5)
  expect_lt(abs(chk$grid_change), 0.01)
  expect_equal(chk$rows_wrong, 0)
  expect_lt(abs(chk$collapse_diff), 1e-8)
  expect_equal(chk$unbounded, 0)
  expect_type(unlist(chk), "double")
})

test_that("a corner that is not the maximum shows in bound_gradient", {
  m <- jaba.ir::jaba_model({
    be ~ normal(0, 100, dim = 2, lower = 0)
    y ~ normal(X %*% be, 1, observed = TRUE)
  })
  set.seed(1)
  X <- matrix(rnorm(100), 50)
  y <- drop(X %*% c(1, -0.5)) + rnorm(50)
  f <- cond_ecm(cond_model(m, list(X = X, y = y)), prior = "ml", init = list(be = c(0.5, 0.5)))
  # 第二個在界上：導數是 X2'(y - X1 b1)，是負的
  f$values$be[2] <- 0
  ok <- cond_check_ecm(f)$bound_gradient
  expect_equal(ok, sum(X[, 2] * (y - X %*% f$values$be)), tolerance = 1e-3)
  expect_lt(ok, 0)
  f$values$be[] <- 0
  expect_equal(cond_check_ecm(f)$bound_gradient, max(crossprod(X, y)), tolerance = 1e-3)
})

test_that("wrongly merged persons and lost rows show", {
  # 作答型態少，有人會合併
  d <- sim_2pl(N = 100, J = 4, seed = 5)
  d$log_t <- NULL
  f <- cond_ecm(cond_model(model_2pl, d), prior = "ml")
  expect_false(is.null(f$collapse))
  f$collapse$setup$freq[1] <- f$collapse$setup$freq[1] + 1
  expect_gt(abs(cond_check_ecm(f)$collapse_diff), 0.1)
  f$rows_used$used[1] <- f$rows_used$used[1] - 4
  expect_equal(cond_check_ecm(f)$rows_wrong, 4)
})
