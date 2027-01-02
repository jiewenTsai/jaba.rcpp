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
  # Parameters and computed variables in one call, and the estimate and its standard error in summary()
  expect_equal(unname(confint(f, c("both", "b"))), unname(rbind(confint(f, "b"), r)))
  s <- summary(f, pars = c("b", "cor", "both[2]"))
  expect_identical(s$par, c("b", "cor", "both[2]"))
  expect_equal(s$estimate, c(b, b / sqrt(b^2 + v), 2 * b), tolerance = 1e-8)
  expect_equal(s$sd, c(sqrt(V["b", "b"]), se, 2 * sqrt(V["b", "b"])), tolerance = 1e-6)
  expect_output(print(summary(f)), "also computed: cor, both. summary(f, pars = \"cor\")", fixed = TRUE)
  expect_error(posterior::as_draws(f, pars = "cor"), "this fit has one value of each parameter; summary(f, pars = \"cor\")", fixed = TRUE)
})

test_that("confint() of a <- line after gibbs(): the quantiles of the draws", {
  set.seed(2)
  s <- jaba.graph::fit(g, gibbs(draws = 200, warmup = 100, chains = 2))
  x <- s$draws[, "b"] / sqrt(s$draws[, "b"]^2 + s$draws[, "v"])
  expect_equal(as.numeric(confint(s, "cor")), unname(quantile(x, c(0.025, 0.975))))
  # More draws than predict() uses: the table takes all of them, so both[1] is b
  s$draws <- rbind(s$draws, s$draws, s$draws + 0.1, s$draws)
  s$chain <- rep(1:8, each = 200)
  tab <- summary(s, pars = c("b", "both[1]"))
  expect_equal(tab$estimate[2], tab$estimate[1], tolerance = 1e-12)
  expect_equal(tab$sd[2], tab$sd[1], tolerance = 1e-12)
  d <- posterior::as_draws(s, pars = c("v", "cor"))
  expect_identical(dim(d), c(200L, 8L, 2L))
  expect_equal(as.numeric(d[, , "cor"]), unname(s$draws[, "b"] / sqrt(s$draws[, "b"]^2 + s$draws[, "v"])))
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

test_that("a <- line after ecm(\"ml\") agrees with := of lavaan", {
  skip_if_not_installed("lavaan")
  set.seed(8)
  n <- 150
  X <- rnorm(n)
  M <- 0.5 * X + rnorm(n)
  Y <- 0.4 * M + 0.2 * X + rnorm(n)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    cp ~ normal(0, 10)
    i1 ~ normal(0, 10)
    i2 ~ normal(0, 10)
    v1 ~ inv_gamma(1, 1)
    v2 ~ inv_gamma(1, 1)
    ab <- a * b
    M ~ normal(i1 + a * X, sqrt(v1)) |> manifest()
    Y ~ normal(i2 + b * M + cp * X, sqrt(v2)) |> manifest()
  })
  f <- jaba.graph::fit(jaba.graph::jaba_graph(m, list(X = X, M = M, Y = Y)), ecm("ml", control = list(tol = 1e-12)))
  l <- lavaan::sem("M ~ a*X\nY ~ b*M + X\nab := a*b", data.frame(X, M, Y), meanstructure = TRUE, information = "observed")
  p <- lavaan::parameterEstimates(l)
  p <- p[p$label == "ab", ]
  s <- summary(f, pars = "ab")
  expect_equal(c(s$estimate, s$sd, s$lower, s$upper), c(p$est, p$se, p$ci.lower, p$ci.upper), tolerance = 1e-5)
})

test_that("labels: shuffled long data, wide data and a factor give the same estimate beside the same item", {
  set.seed(3)
  theta <- rnorm(300)
  Y <- sapply(c(-1, 0.5, 0, 1.2), \(b) rbinom(300, 1, plogis(theta - b)))
  colnames(Y) <- paste0("Item.", 1:4)
  long <- data.frame(y = c(Y), id = paste0("p", rep(1:300, 4)), it = rep(colnames(Y), each = 300))[sample(1200), ]
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    gap <- b[1] - b[2]
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  wide <- jaba.graph::jaba_data(Y)
  other <- jaba.graph::jaba_data(long$y, person = long$id, item = long$it)
  words <- wide
  words$item <- factor(wide$item, labels = colnames(Y))
  tol <- ecm(control = list(tol = 1e-10))
  f <- lapply(list(wide = wide, long = other, words = words), \(d) jaba.graph::fit(jaba.graph::jaba_graph(m, d), tol))
  s <- lapply(f, summary)
  expect_identical(s$wide$label, colnames(Y))
  expect_identical(s$long$label, unique(long$it))
  expect_null(s$words$label)
  expect_identical(s$words$par, sprintf("b[%s]", colnames(Y)))
  expect_equal(s$long$estimate[match(s$wide$label, s$long$label)], s$wide$estimate, tolerance = 1e-6)
  expect_equal(s$words$estimate, s$wide$estimate, tolerance = 1e-6)
  expect_identical(names(coef(f$wide)), sprintf("b[%d]", 1:4))
  # The persons too
  p <- lapply(f[1:2], predict, type = "theta")
  expect_equal(p$long$mean[match(paste0("p", 1:300), p$long$label)], p$wide$mean, tolerance = 1e-5)
  expect_null(p$wide$label)
  # A computed variable after a factor: its name and limits
  expect_equal(unname(confint(f$words, "gap")), unname(confint(f$wide, "gap")), tolerance = 1e-5)
})

test_that("the curve of an item after ecm(): the value at the estimates, limits by the delta method on the logit scale", {
  d <- sim_2pl(N = 300, J = 5)
  m <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item]) |> manifest()
  }), d)
  f <- jaba.graph::fit(m, ecm())
  x <- c(-3, 0, 6)
  p <- predict(f, newdata = list(person = 1, item = 3), at = list(theta = x), level = 0.9)
  e <- coef(f)[c("a[3]", "b[3]")]
  V <- vcov(f)[names(e), names(e)]
  eta <- e[[1]] * x - e[[2]]
  se <- vapply(x, \(t) sqrt(drop(c(t, -1) %*% V %*% c(t, -1))), 1)
  expect_named(p, c("theta", "mean", "lower", "upper"))
  expect_equal(p$mean, plogis(eta))
  expect_equal(p$lower, plogis(eta + qnorm(0.05) * se), tolerance = 1e-4)
  expect_equal(p$upper, plogis(eta + qnorm(0.95) * se), tolerance = 1e-4)
})
