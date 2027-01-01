# It stops where there is no maximum, or there is no finite maximum: converged, the warnings and the standard errors must
# all say so

last <- function(f) utils::tail(f$objective, 1)

test_that("a * (theta - b): random starts leave a = 0 (brute-force reference)", {
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  d <- sim_2pl(N = 400, J = 6, seed = 3)
  cm <- cond_model(m, d[c("y", "person", "item", "N", "J")])
  Y <- matrix(d$y, d$N)
  gh <- ref_gh(61)
  # The form with slopes and intercepts has no problem at a = 0, so the maximum is searched there
  ll <- function(p) {
    L <- vapply(gh$x, \(t) drop(Y %*% stats::plogis(p[1:6] * t + p[7:12], log.p = TRUE) +
      (1 - Y) %*% stats::plogis(-p[1:6] * t - p[7:12], log.p = TRUE)), numeric(d$N))
    ref_log_marginal(L, gh$w)
  }
  best <- stats::optim(rep(c(1, 0), each = 6), ll, method = "BFGS", control = list(fnscale = -1, reltol = 1e-13, maxit = 500))$value
  for (s in 1:4) {
    set.seed(s)
    init <- list(a = exp(rnorm(6, 0, 1.5)), b = rnorm(6, 0, 5))
    f <- cond_ecm(cm, prior = "ml", init = init)
    expect_true(f$converged)
    expect_equal(last(f), best, tolerance = 1e-6)
  }
  # Only the difficulties are on the wrong side
  f <- cond_ecm(cm, prior = "ml", init = list(a = rep(1, 6), b = 2 * sign(colMeans(Y) - 0.5)))
  expect_equal(last(f), best, tolerance = 1e-6)
})

test_that("max_iter reached: converged = FALSE and a warning", {
  d <- sim_2pl(N = 200, J = 6, seed = 1)
  cm <- cond_model(model_2pl, d[c("y", "person", "item", "N", "J")])
  expect_warning(f <- cond_ecm(cm, prior = "ml", max_iter = 3), "has not converged after")
  expect_false(f$converged)
  expect_no_warning(cond_ecm(cm, prior = "ml"))
  # An item with negative discrimination: with a >= 0 there is no finite maximum, and the warning must say which item it is
  set.seed(1)
  Y <- matrix(d$y, d$N)
  Y[, 6] <- rbinom(d$N, 1, stats::plogis(1 - 0.8 * (rowSums(Y[, 1:5]) - 2.5)))
  d$y <- as.vector(Y)
  cm <- cond_model(model_2pl, d[c("y", "person", "item", "N", "J")])
  expect_warning(f <- cond_ecm(cm, prior = "ml", max_iter = 200), "Still moving: .*\\[6\\]")
  expect_false(f$converged)
})

test_that("mixture classes whose scale goes to 0 are found for every location-scale family", {
  set.seed(4)
  y <- c(rnorm(70), rnorm(30, 4, 0.5))
  fit <- function(m, y) {
    cm <- cond_model(m, list(y = y, N = 100))
    init <- cm$values
    init$mu[] <- c(1, 1)
    init$mu[2] <- if (min(y) > 0) log(y[5]) else y[5]
    init$s[] <- c(2, 0.001)
    w <- testthat::capture_warnings(f <- cond_ecm(cm, prior = "ml", init = init, max_iter = 60))
    expect_match(w, "goes to 0", all = FALSE)
    expect_false(f$converged)
    expect_equal(f$unbounded, "y")
  }
  fit(jaba.graph::jaba_model({
    w ~ dirichlet(rep(2, 2))
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5, dim = 2)
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ student_t(5, mu[z], s[z], observed = TRUE)
  }), y)
  fit(jaba.graph::jaba_model({
    w ~ dirichlet(rep(2, 2))
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5, dim = 2)
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ logistic(mu[z], s[z], observed = TRUE)
  }), y)
  fit(jaba.graph::jaba_model({
    w ~ dirichlet(rep(2, 2))
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5, dim = 2)
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ lognormal(mu[z], s[z], observed = TRUE)
  }), exp(y))
})

test_that("an estimate at infinity gets no standard error", {
  x <- c(-3:-1, 1:3)
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 2)
    b1 ~ normal(0, 2)
    y ~ bernoulli(logit = b0 + b1 * x, observed = TRUE)
  })
  f <- cond_ecm(cond_model(m, list(y = as.numeric(x > 0), x = x)), prior = "ml")
  expect_warning(s <- cond_se(f), "goes to infinity")
  expect_true(all(is.na(s$se_vector)))
  # With overlap it equals glm()
  y <- c(0, 1, 0, 1, 0, 1)
  g <- summary(stats::glm(y ~ x, stats::binomial(), control = list(epsilon = 1e-14)))$coefficients
  expect_no_warning(s <- cond_se(cond_ecm(cond_model(m, list(y = y, x = x)), prior = "ml", tol = 1e-12)))
  expect_equal(unname(s$se_vector), unname(g[, 2]), tolerance = 1e-4)
})

test_that("an item that jumps from 0 to 1 between two nodes gives a grid warning", {
  set.seed(2)
  N <- 300
  Y <- matrix(rbinom(N * 6, 1, plogis(outer(rnorm(N), rep(1, 6)))), N, 6)
  Y[, 6] <- as.numeric(rowSums(Y[, 1:5]) >= 3)
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  cm <- cond_model(m, list(y = as.vector(Y), person = rep(1:N, 6), item = rep(1:6, each = N), N = N, J = 6))
  # There is no maximum: rounding error decides where it stops, and the grid difference can be on either side of 1, so both
  # messages are right
  expect_warning(f <- cond_ecm(cm, prior = "ml"), "on a finer grid .*(so the grid is too coarse|estimates are wrong)")
  expect_gt(f$values$a[6], 50)
  w <- testthat::capture_warnings(s <- cond_se(f))
  expect_match(w, "no standard error for .*a\\[6\\]", all = FALSE)
  expect_true(is.na(s$se$a[6]))
})

test_that("conditional ML: an item that everyone passes", {
  set.seed(1)
  N <- 200
  J <- 5
  Y <- matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), seq(-1, 1, length.out = J), "-"))), N)
  Y[, 3] <- 1
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J) |> fix(fx)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d <- list(y = as.vector(Y), person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J, fx = c(0, rep(NA, J - 1)))
  w <- testthat::capture_warnings(f <- cond_ecm(cond_model(m, d, cml = "theta"), prior = "ml"))
  expect_match(w, "no standard error for b\\[3\\]", all = FALSE)
  expect_true(is.na(f$se$b[3]))
  expect_true(all(is.finite(f$se$b[-3])))
})

test_that("messages use the names of the model language", {
  set.seed(1)
  N <- 40
  d <- list(y = pmin(rnorm(N * 3), 0.8), person = rep(1:N, 3), item = rep(1:3, each = N), N = N)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 5, dim = 3)
    s ~ half_normal(3)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(b[item] + theta[person], s, observed = TRUE) |> censor(upper = 0.8)
  })
  f <- cond_ecm(cond_model(m, d), prior = "map")
  e <- expect_error(person_scores(f, "wle"), "`y` has censored rows")
  expect_no_match(conditionMessage(e), "d_cens|dnorm")
  expect_equal(dist_label("d_cens_dnorm"), "normal()")
  expect_equal(dist_label("dtppcm"), "partial_credit()")
})
