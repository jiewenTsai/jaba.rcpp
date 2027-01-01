# The point where the CM step stops must be a maximum: start from many points and compare with the maximum computed
# separately

nn_reg <- jaba.graph::jaba_model({
  be ~ normal(0, 100, dim = 2, lower = 0)
  y ~ normal(X %*% be, 1, observed = TRUE)
})
nn_data <- function() {
  set.seed(1)
  n <- 200
  x1 <- rnorm(n)
  x2 <- 0.95 * x1 + sqrt(1 - 0.95^2) * rnorm(n)
  list(y = x1 - 0.4 * x2 + rnorm(n), X = cbind(x1, x2), x1 = x1, x2 = x2)
}
# The second coefficient is at 0, the first is least squares with only x1
nn_best <- function(d) {
  b1 <- sum(d$x1 * d$y) / sum(d$x1^2)
  list(be = c(b1, 0), value = sum(dnorm(d$y, d$x1 * b1, 1, log = TRUE)))
}

test_that("non-negative regression: 40 random starts reach the maximum", {
  d <- nn_data()
  best <- nn_best(d)
  cm <- cond_model(nn_reg, d)
  set.seed(2)
  starts <- replicate(40, runif(2, 0.05, 3), simplify = FALSE)
  fits <- lapply(starts, \(b) cond_ecm(cm, prior = "ml", init = list(be = b)))
  top <- vapply(fits, \(f) utils::tail(f$objective, 1), numeric(1))
  expect_true(all(vapply(fits, `[[`, logical(1), "converged")))
  expect_gt(min(top), best$value - 1e-3)
  expect_lt(max(top), best$value + 1e-8)
  expect_gt(min(unlist(lapply(fits, \(f) diff(f$objective)))), -1e-8)
})

test_that("bounds: ECM does not stay at a corner that is not the constrained maximum", {
  d <- nn_data()
  best <- nn_best(d)
  m <- jaba.graph::jaba_model({
    be ~ normal(0, 100, dim = 2)
    y ~ normal(be[1] * x1 + be[2] * x2, 1, observed = TRUE)
  })
  cm <- cond_model(m, d)
  for (accelerate in c(TRUE, FALSE)) {
    f <- cond_ecm(cm, prior = "ml", bounds = list(be = c(0, 2)), init = list(be = c(1.5, 1.5)), accelerate = accelerate)
    expect_true(f$converged)
    expect_equal(utils::tail(f$objective, 1), best$value, tolerance = 1e-5)
    expect_equal(as.numeric(f$values$be), best$be, tolerance = 1e-3)
  }
  # Starting near the corner: there the derivative on the unbounded scale is almost 0
  f <- cond_ecm(cm, prior = "ml", bounds = list(be = c(0, 2)), init = list(be = c(1e-14, 1e-14)))
  expect_equal(utils::tail(f$objective, 1), best$value, tolerance = 1e-5)
})

test_that("3PL MAP: random starts stop only where the hand-written objective is flat", {
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 2, dim = J)
    c0 ~ beta(5, 17, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(p = c0[item] + (1 - c0[item]) * plogis(a[item] * (theta[person] - b[item])), observed = TRUE)
  })
  set.seed(1)
  N <- 300
  J <- 6
  th <- rnorm(N)
  dd <- rnorm(J)
  aa <- runif(J, 0.6, 1.8)
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  y <- rbinom(N * J, 1, 0.2 + 0.8 * plogis(aa[item] * (th[person] - dd[item])))
  cm <- cond_model(m, list(y = y, person = person, item = item, N = N, J = J))
  Y <- matrix(y, N)
  gh <- ref_gh(21)
  post <- function(p) {
    a <- p[1:J]
    b <- p[J + 1:J]
    g <- p[2 * J + 1:J]
    L <- sapply(gh$x, \(t) {
      pr <- g + (1 - g) * plogis(a * (t - b))
      drop(Y %*% log(pr) + (1 - Y) %*% log1p(-pr))
    })
    ref_log_marginal(L, gh$w) + sum(dlnorm(a, 0, 1, log = TRUE), dnorm(b, 0, 2, log = TRUE), dbeta(g, 5, 17, log = TRUE))
  }
  n_starts <- if (identical(Sys.getenv("NOT_CRAN"), "true")) 30 else 5
  top <- numeric(n_starts)
  for (s in seq_len(n_starts)) {
    set.seed(s)
    init <- list(a = exp(rnorm(J)), b = rnorm(J, 0, 2), c0 = runif(J, 0.05, 0.5))
    f <- cond_ecm(cm, prior = "map", n_nodes = 21, init = init, saddle = FALSE)
    expect_true(f$converged)
    p <- unlist(f$values[c("a", "b", "c0")])
    top[s] <- post(p)
    expect_equal(utils::tail(f$objective, 1), top[s], tolerance = 1e-9)
    g <- ref_gradient(post, p) * c(p[1:J], rep(1, J), p[2 * J + 1:J])
    expect_lt(max(abs(g)), 0.1)
  }
  expect_lt(diff(range(top)), 0.01)
})

test_that("ordered() means read through a class index are estimated", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 10, dim = 2) |> ordered()
    k ~ categorical(c(0.4, 0.6), dim = N) |> enumerate()
    y ~ normal(mu[k[id]], 1, observed = TRUE)
  })
  set.seed(3)
  y <- c(rnorm(40, -2), rnorm(60, 2))
  ll <- function(mu) sum(log(0.4 * dnorm(y, mu[1]) + 0.6 * dnorm(y, mu[2])))
  ref <- optim(c(-1, 1), ll, control = list(fnscale = -1, reltol = 1e-14))
  f <- cond_ecm(cond_model(m, list(y = y, N = 100, id = 1:100)), prior = "ml")
  expect_equal(as.numeric(f$values$mu), ref$par, tolerance = 1e-3)
})
