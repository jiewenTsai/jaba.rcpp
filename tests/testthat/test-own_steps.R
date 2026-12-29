# 寫步驟的工具（R/own_steps.R）

test_that("add_move() finds the invariant directions and refuses the others", {
  cm <- cond_model(model_2pl, sim_2pl(N = 30, J = 4))
  s <- cond_setup(cm, "gibbs", moves = FALSE)
  s1 <- add_move(s, theta = 1, b = 1)
  expect_equal(utils::tail(cond_steps(s1)$step, 1), "(move theta + b)")
  s2 <- add_move(s1, theta = 1, b = 1, a = -1, .type = "scale")
  expect_equal(sum(cond_steps(s2)$update == "move"), 2)
  expect_error(add_move(s, theta = 1, b = -1), "changes the likelihood of `y`", fixed = TRUE)
  expect_error(add_move(s, theta = 1, .type = "scale"), "changes the likelihood")
  expect_error(add_move(s, theta = 1, a = 1), "its range has a limit")
  expect_error(add_move(s, thta = 1), "`thta` is not a block of the model. Did you mean `theta`?", fixed = TRUE)
  expect_error(add_move(s, 1), "one named multiplier")
  expect_error(add_move(cond_setup(cm, "ecm"), theta = 1, b = 1), "add_move() is for Gibbs", fixed = TRUE)
})

test_that("a multiplier can be another variable", {
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  cm <- cond_model(m, sim_2pl(N = 30, J = 4))
  s <- add_move(cond_setup(cm, "gibbs", moves = FALSE), theta = 1, d = "-a")
  mv <- s$custom[[1]]$move
  v <- cm$values
  v$theta[] <- stats::rnorm(30)
  new <- jaba.rcpp:::apply_move(mv, v, 0.7)
  k <- length(cm$ir$decls)
  expect_equal(jaba.rcpp:::decl_loglik(cm, k, new), jaba.rcpp:::decl_loglik(cm, k, v))
  expect_equal(as.vector(new$d), as.vector(v$d - 0.7 * v$a))
})

test_that("own moves and MALA leave the posterior unchanged; MALA without the correction does not", {
  skip_on_cran()
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cm <- cond_model(m, sim_2pl(N = 4, J = 3))
  set.seed(2)
  s <- add_move(cond_setup(cm, "gibbs", moves = FALSE), theta = 1, b = 1)
  s <- set_step(s, "items", cond_step_mala(c("a", "b")), replaces = c("a", "b"))
  expect_true(attr(cond_geweke(s, n_iter = 10000, n_forward = 10000), "passed"))
  s <- set_step(cond_setup(cm, "gibbs"), "all", cond_step_mala(c("a", "b", "theta"), step = 0.2, joint = TRUE), replaces = c("a", "b", "theta"))
  expect_true(attr(cond_geweke(s, n_iter = 10000, n_forward = 10000), "passed"))
  # 沒有接受步驟的 Langevin：分配不對
  raw <- function(ctx) {
    ctx$values$b <- ctx$values$b + 0.8 * cond_gradient(ctx, "b") + sqrt(1.6) * stats::rnorm(3)
  }
  res <- cond_geweke(set_step(cond_setup(cm, "gibbs"), "b", raw), n_iter = 5000, n_forward = 5000)
  expect_false(attr(res, "passed"))
  expect_output(print(res), "Failed: E")
})

test_that("cond_gradient() is the derivative", {
  cm <- cond_model(model_2pl, sim_2pl(N = 30, J = 4))
  got <- NULL
  look <- function(ctx) {
    v <- ctx$values
    p <- stats::plogis(v$a[ctx$data$item] * (v$theta[ctx$data$person] - v$b[ctx$data$item]))
    r <- ctx$data$y - p
    want <- rowsum(-v$a[ctx$data$item] * r, ctx$data$item)[, 1] - v$b / 1.5^2
    want_a <- rowsum((v$theta[ctx$data$person] - v$b[ctx$data$item]) * r, ctx$data$item)[, 1] - (v$a - 1) / 0.25
    got <<- rbind(got, max(abs(cond_gradient(ctx, "b") - want)), max(abs(cond_gradient(ctx, "a") - want_a)))
  }
  cond_fit(add_step(cond_setup(cm, "gibbs"), "look", look), n_iter = 3, n_burn = 2)
  expect_lt(max(got), 1e-5)
})

test_that("cond_step_mala() tunes to an acceptance rate of 0.574 and names wrong blocks", {
  cm <- cond_model(model_2pl, sim_2pl(N = 60, J = 5))
  set.seed(1)
  s <- set_step(cond_setup(cm, "gibbs"), "items", cond_step_mala(c("a", "b")), replaces = c("a", "b"))
  f <- cond_fit(s, n_iter = 800, n_burn = 800)
  expect_equal(f$accept[["items"]], 0.574, tolerance = 0.12)
  expect_error(cond_step_mala("b", step = -1), "one positive number")
  bad <- set_step(cond_setup(cm, "gibbs"), "b", cond_step_mala("bb"))
  expect_error(cond_fit(bad, n_iter = 5, n_burn = 5), "`bb` is not a block")
})

test_that("the draws of common conditionals have the right moments", {
  set.seed(1)
  n <- 1e5
  x <- cond_draw_normal(rep(4, n), 8)
  expect_equal(c(mean(x), stats::sd(x)), c(2, 0.5), tolerance = 0.01)
  Q <- matrix(c(2, 0.6, 0.6, 1), 2)
  z <- t(replicate(20000, cond_draw_mvn(Q, c(1, 1))))
  expect_equal(colMeans(z), solve(Q, c(1, 1)), tolerance = 0.05)
  expect_equal(stats::cov(z), solve(Q), tolerance = 0.05)
  # 截斷：和拒絕抽樣相同
  box <- t(replicate(20000, cond_draw_mvn(Q, c(1, 1), lower = 0, upper = c(1, Inf))))
  keep <- z[z[, 1] > 0 & z[, 1] < 1 & z[, 2] > 0, ]
  expect_equal(colMeans(box), colMeans(keep), tolerance = 0.03)
  expect_error(cond_draw_mvn(diag(2), c(0, 0), lower = 9), "Give the current value in `x`")
  far <- cond_draw_mvn(diag(2), c(0, 0), lower = 9, x = c(10, 10))
  expect_true(all(far >= 9))
  g <- cond_draw_invgamma(rep(5, n), 8)
  expect_equal(mean(g), 2, tolerance = 0.01)
  W <- rowMeans(replicate(5000, cond_draw_invwishart(10, diag(2) * 7)), dims = 2)
  expect_equal(W, diag(2), tolerance = 0.06)
  p <- cond_draw_probit(rep(1, n), 0.5)
  expect_gt(min(p), 0)
  expect_equal(mean(p), 0.5 + stats::dnorm(0.5) / stats::pnorm(0.5), tolerance = 0.01)
  # v 積分後的常態混合要回到 ALD：r 給定 v 的重抽保持 ALD(0, 2, 0.3)
  k <- 0.3 * 0.7
  r <- 2 * (stats::rexp(n) / 0.3 - stats::rexp(n) / 0.7)
  v <- cond_draw_ald(r, 2, 0.3)
  expect_equal(mean(v), 2, tolerance = 0.02)
  new <- 0.4 / k * v + sqrt(2 * 2 * v / k) * stats::rnorm(n)
  expect_equal(stats::quantile(new, 1:9 / 10), stats::quantile(r, 1:9 / 10), tolerance = 0.03)
  expect_error(cond_draw_invgamma(c(1, 2, 3), c(1, 2)), "`scale` has 2 values and another argument has 3", fixed = TRUE)
  expect_error(cond_draw_ald(1, 1, 1.2), "between 0 and 1")
})
