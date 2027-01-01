# The parts of the result functions of the graph that use this engine: confidence limits of quantities derived with <-,
# different person scores

g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
  b ~ normal(0, 10)
  v ~ half_t_var(3, 1)
  cor <- b / sqrt(b^2 + v)
  both <- c2 * b
  y ~ normal(b * x, sqrt(v)) |> manifest()
}), local({
  set.seed(5)
  x <- rnorm(90)
  list(x = x, c2 = c(1, 2), y = 0.5 * x + rnorm(90))
}))

test_that("confint() of a <- line: the delta method by hand after ecm()", {
  f <- jaba.graph::fit(g, ecm("ml", control = list(tol = 1e-12)))
  V <- vcov(f)
  b <- coef(f)[["b"]]
  v <- coef(f)[["v"]]
  d <- c(v / (b^2 + v)^1.5, -b / 2 / (b^2 + v)^1.5)
  se <- sqrt(drop(d %*% V[c("b", "v"), c("b", "v")] %*% d))
  expect_equal(as.numeric(confint(f, "cor", level = 0.9)), b / sqrt(b^2 + v) + qnorm(c(0.05, 0.95)) * se, tolerance = 1e-6)
  r <- confint(f, "both")
  expect_equal(unname(r), unname(rbind(confint(f, "b"), 2 * confint(f, "b"))), tolerance = 1e-6)
  expect_error(confint(f, c("both", "b")), "separate calls")
})

test_that("confint() of a <- line after gibbs(): the quantiles of the draws", {
  set.seed(2)
  s <- jaba.graph::fit(g, gibbs(draws = 200, warmup = 100, chains = 2))
  x <- s$draws[, "b"] / sqrt(s$draws[, "b"]^2 + s$draws[, "v"])
  expect_equal(as.numeric(confint(s, "cor")), unname(quantile(x, c(0.025, 0.975))))
})

test_that("predict(method = ) gives the other scores, and only where they exist", {
  d <- sim_2pl(N = 200, J = 8)
  m <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }), d) |> jaba.graph::integrate_out(theta)
  f <- jaba.graph::fit(m, ecm())
  w <- predict(f, type = "theta", method = "wle")
  expect_named(w, c("estimate", "se"))
  expect_equal(w$estimate, person_scores(f, "wle")$estimate)
  expect_gt(cor(w$estimate, predict(f, type = "theta")$mean), 0.98)
  expect_gt(sd(w$estimate), sd(predict(f, type = "theta", method = "map")$estimate))
  expect_error(predict(f, type = "b", method = "wle"), "one value for each person")
})
