# ecm(m_step = )：使用者自己的 M 步

g <- local({
  set.seed(1)
  N <- 200
  J <- 5
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$x <- rep(seq(0.5, 1.5, length.out = J), each = N) * rnorm(N)[d$person] + rnorm(N * J, 0, 0.7)
  jaba.graph::jaba_graph(jaba.graph::jaba_model({
    l ~ normal(0, 1, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    x ~ normal(l[item] * theta[person], s) |> manifest()
  }), d) |> jaba.graph::integrate_out(theta)
})
closed <- function(x, target, values, posterior) {
  t1 <- rowSums(posterior$weights * posterior$nodes[, , 1])
  t2 <- rowSums(posterior$weights * posterior$nodes[, , 1]^2)
  (tapply(g$data$x * t1[g$data$person], g$data$item, sum) / values$s^2) / (tapply(t2[g$data$person], g$data$item, sum) / values$s^2 + 1)
}

test_that("a closed form of the user gives the fit of the engine, with standard errors", {
  calls <- 0
  f <- jaba.graph::fit(g, ecm(m_step = list(l = \(...) {
    calls <<- calls + 1
    closed(...)
  })))
  ref <- jaba.graph::fit(g, ecm())
  expect_gt(calls, 3)
  expect_true(f$converged)
  expect_equal(abs(coef(f)), abs(coef(ref)), tolerance = 1e-5)
  expect_equal(sqrt(diag(vcov(f))), sqrt(diag(vcov(ref))), tolerance = 1e-3)
})

test_that("target() is the expected log density of each element: a numerical step from it works too", {
  newton <- function(x, target, values, posterior) {
    h <- 1e-3
    up <- target(x + h)
    down <- target(x - h)
    x - (up - down) / (2 * h) / ((up - 2 * target(x) + down) / h^2)
  }
  f <- jaba.graph::fit(g, ecm("ml", m_step = list(l = newton)))
  expect_equal(abs(coef(f)), abs(coef(jaba.graph::fit(g, ecm("ml")))), tolerance = 1e-5)
})

test_that("a wrong step is noticed", {
  expect_error(jaba.graph::fit(g, ecm(m_step = list(l = \(x, target, ...) x + 5))), "M step for `l` lowered the expected log density")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(l = \(...) 1))), "must return 5 numbers")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(theta = \(x, ...) x))), "no M step of your own for `theta`")
  expect_error(jaba.graph::fit(g, ecm(m_step = list(lam = \(x, ...) x))), "no M step of your own for `lam`")
  expect_error(jaba.graph::fit(g, ecm(m_step = \(x) x)), "list of functions")
  # 一步都不走：引擎的檢查看得出還沒到頂，自己走完
  f <- jaba.graph::fit(g, ecm(m_step = list(l = \(x, ...) x)))
  expect_equal(abs(coef(f)), abs(coef(jaba.graph::fit(g, ecm()))), tolerance = 1e-4)
})
