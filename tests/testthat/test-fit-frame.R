# Free coordinates of an ECM result (R/fit_frame.R): values, gradients and the likelihood of each person against
# computations by hand

num_grad <- function(f, v, h = 1e-5) {
  vapply(seq_along(v), \(i) {
    e <- replace(numeric(length(v)), i, h)
    (f(v + e) - f(v - e)) / (2 * h)
  }, numeric(1))
}

test_that("2PL: the frame gives the hand-written marginal log-likelihood", {
  d <- sim_2pl(N = 80, J = 4, seed = 2)
  fit <- cond_ecm(cond_model(model_2pl, d), n_nodes = 41)
  fr <- fit_frame(fit)
  expect_equal(fr$p, 8)
  expect_equal(fr$names, c(sprintf("a[%d]", 1:4), sprintf("b[%d]", 1:4)))
  # a has the lower bound 0, and its coordinate is log a
  expect_equal(fr$v0, c(log(fit$values$a), fit$values$b), ignore_attr = TRUE)
  expect_equal(fr$index, list(a = 1:4, b = 5:8), ignore_attr = TRUE)
  v <- fr$v0 + seq(-0.2, 0.2, length.out = 8)
  a <- exp(v[1:4])
  b <- v[5:8]
  expect_equal(fr$x(v), c(a, b))
  expect_equal(fr$back(fr$at(v)), v)
  # Marginal likelihood of each person: 41 Gauss-Hermite nodes
  gh <- ref_gh(41)
  Y <- matrix(d$y, d$N, d$J)
  ll <- vapply(seq_len(d$N), \(i) {
    L <- vapply(gh$x, \(t) prod(stats::dbinom(Y[i, ], 1, stats::plogis(a * (t - b)))), numeric(1))
    log(sum(gh$w * L))
  }, numeric(1))
  expect_equal(fr$unit_loglik(v), ll, tolerance = 1e-10)
  # The objective of map adds the priors: a ~ N(1, 0.5) truncated to above 0, b ~ N(0, 1.5)
  prior <- fr$rest(v)
  expect_equal(fr$objective(v), sum(ll) + prior, tolerance = 1e-10)
  hand <- sum(stats::dnorm(b, 0, 1.5, log = TRUE)) +
    sum(stats::dnorm(a, 1, 0.5, log = TRUE) - stats::pnorm(0, 1, 0.5, lower.tail = FALSE, log.p = TRUE))
  expect_equal(prior, hand, tolerance = 1e-8)
  # Chain rule: da / d log a = a, db / db = 1
  expect_equal(unname(fr$jacobian(v)), diag(c(a, rep(1, 4))), tolerance = 1e-7)
  expect_equal(unname(fr$gradient(v)), num_grad(fr$objective, v), tolerance = 1e-6)
  expect_lt(max(abs(fr$gradient())), 1e-2)
  H <- vapply(1:8, \(i) {
    e <- replace(numeric(8), i, 1e-4)
    unname(fr$gradient(fr$v0 + e) - fr$gradient(fr$v0 - e)) / 2e-4
  }, numeric(8))
  expect_equal(unname(fr$hessian()), H, tolerance = 1e-3)
  # The same without merging persons
  full <- fit_frame(fit, collapse = FALSE)
  expect_equal(full$objective(v), fr$objective(v), tolerance = 1e-10)
  expect_equal(full$gradient(v), fr$gradient(v), tolerance = 1e-6)
})

test_that("a regression without latent variables: units are the rows", {
  set.seed(3)
  x <- rnorm(50)
  y <- 0.5 + 0.8 * x + rnorm(50, 0, 1.2)
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ normal(b0 + b1 * x, s, observed = TRUE)
  })
  fr <- fit_frame(cond_ecm(cond_model(m, list(y = y, x = x)), prior = "ml", tol = 1e-12))
  expect_equal(fr$names, c("b0", "b1", "s"))
  v <- c(0.3, 0.6, log(1.1))
  r <- y - 0.3 - 0.6 * x
  expect_equal(fr$unit_loglik(v), stats::dnorm(r, 0, 1.1, log = TRUE), tolerance = 1e-10)
  expect_equal(fr$rest(v), 0, tolerance = 1e-9)
  score <- c(sum(r), sum(r * x), sum(r^2) - 50 * 1.1^2) / 1.1^2
  expect_equal(unname(fr$gradient(v)), score, tolerance = 1e-5)
})

test_that("fixed elements are not coordinates", {
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0) |> fix(fa)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  d <- c(sim_2pl(N = 60, J = 3), list(fa = c(1, NA, NA)))
  fit <- cond_ecm(cond_model(m, d))
  fr <- fit_frame(fit)
  expect_equal(fr$free, c(FALSE, rep(TRUE, 5)))
  expect_equal(fr$names, c("a[2]", "a[3]", "b[1]", "b[2]", "b[3]"))
  expect_equal(fr$elements, names(coef(fit)))
  expect_equal(fr$index$a, c(NA, 1, 2))
  expect_equal(fr$at(fr$v0 + 1)$a[1], 1)
  expect_equal(unname(fr$jacobian()[1, ]), rep(0, 5))
  expect_equal(unname(fr$gradient(fr$v0 + 0.1)), num_grad(fr$objective, fr$v0 + 0.1), tolerance = 1e-5)
})

test_that("covariance matrices, class probabilities, adaptive nodes and the bifactor grid", {
  check <- function(fit, tol = 1e-4) {
    fr <- fit_frame(fit)
    v <- fr$v0 + 0.02
    expect_equal(length(fr$names), fr$p)
    expect_false(anyDuplicated(fr$names) > 0)
    expect_equal(unname(fr$gradient(v)), num_grad(fr$objective, v), tolerance = tol)
    expect_equal(fr$unit_loglik(v), unit_log_marginal(fit$cm, fit$setup, fr$at(v)))
    expect_equal(length(fr$unit_loglik(v)), nobs(fit))
    expect_equal(length(fr$back(fit$values)), fr$p)
    fr
  }
  cfa_data <- c(sim_cfa(N = 100), list(mk = rep(c(1, 0, 0), 2)))
  cfa <- check(cond_ecm(cond_model(model_cfa_q, cfa_data), n_nodes = 7, max_iter = 20) |> suppressWarnings())
  expect_true(any(grepl("^chol\\(", cfa$names)))
  lca <- check(cond_ecm(cond_model(model_lca, sim_lca(N = 100, J = 4))) |> suppressWarnings())
  expect_true(any(grepl("^alr\\(.*\\)\\[1\\]$", lca$names)))
  growth <- cond_ecm(cond_model(model_growth_q, sim_growth(N = 60)), n_nodes = 7) |> suppressWarnings()
  expect_true(growth$adaptive)
  check(growth)
  two <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    h ~ normal(1, 1, dim = J, lower = 0)
    g ~ normal(0, 1, dim = N) |> quadrature()
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature()
    y ~ bernoulli(logit = a[item] * g[person] + h[item] * s[person, grp[item]] - b[item], observed = TRUE)
  })
  set.seed(5)
  d <- list(person = rep(1:50, 4), item = rep(1:4, each = 50), grp = c(1, 1, 2, 2), N = 50, J = 4, S = 2)
  d$y <- rbinom(200, 1, 0.5)
  fit <- cond_ecm(cond_model(two, d), n_nodes = 7) |> suppressWarnings()
  expect_false(is.null(fit$setup$bifactor))
  check(fit)
})

test_that("a posterior draw goes back into the values of the model", {
  d <- sim_2pl(N = 30, J = 3)
  cm <- cond_model(model_2pl, d)
  draws <- rbind(c(1, 2, 3, -1, 0, 1), c(4, 5, 6, 7, 8, 9))
  colnames(draws) <- c("a[1]", "a[2]", "a[3]", "b[3]", "b[2]", "b[1]")
  v <- values_from_draw(cm, draws, 2)
  expect_equal(as.numeric(v$a), c(4, 5, 6))
  expect_equal(as.numeric(v$b), c(9, 8, 7))
  expect_identical(attributes(v$a), attributes(cm$values$a))
  expect_identical(v$theta, cm$values$theta)
  expect_identical(names(v), names(cm$values))
  index <- draw_index(cm, colnames(draws))
  expect_equal(values_from_draw(cm, draws, 1, index), values_from_draw(cm, draws, 1))
  # Only some of the variables
  expect_equal(values_from_draw(cm, draws[, "a[2]", drop = FALSE], 2)$b, cm$values$b)
  expect_error(values_from_draw(cm, cbind(q = 1), 1), "no column of the draws")
  g <- cond_gibbs(cm, n_iter = 4, n_burn = 2)
  expect_equal(as.numeric(values_from_draw(g$cm, g, 4)$b), unname(g$draws[4, c("b[1]", "b[2]", "b[3]")]))
  # The last draw is the end point of the chain
  expect_equal(values_from_draw(g$cm, g, 4)[cm$est_vars], g$values[cm$est_vars])
})

test_that("draws with numbered names fit a model with labels, and fixed elements stay", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J) |> fix(fb)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d <- sim_2pl(N = 20, J = 2)
  d$item <- factor(c("x", "y")[d$item])
  cm <- cond_model(m, c(d, list(fb = c(0.5, NA))))
  expect_equal(as.numeric(values_from_draw(cm, cbind("b[1]" = 9, "b[2]" = 7))$b), c(0.5, 7))
  expect_equal(as.numeric(values_from_draw(cm, cbind("b[x]" = 9, "b[y]" = 6))$b), c(0.5, 6))
})
