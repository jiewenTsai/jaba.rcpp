# Type 3: 2PL in two groups (mean and standard deviation of the second group free) and latent regression with two
# covariates.
# Estimates, log-likelihood and standard errors against integration written by hand, several starts, two Gibbs samplers
# against a posterior written by hand, Geweke
source(test_path("test-eight-tools.R"), local = TRUE)

group_model <- jaba.graph::jaba_model({
  mu ~ normal(0, 1)
  s ~ lognormal(0, 0.5)
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 1.5, dim = J)
  theta ~ normal(mu * g, (1 + (s - 1) * g), dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})
regression_model <- jaba.graph::jaba_model({
  b1 ~ normal(0, 1)
  b2 ~ normal(0, 1)
  s ~ lognormal(0, 0.5)
  d ~ normal(0, 1.5, dim = J)
  theta ~ normal(b1 * x1 + b2 * x2, s, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - d[item], observed = TRUE)
})

ability_case <- function(type, N, J, seed) {
  set.seed(seed)
  g <- rep(0:1, length.out = N)
  x1 <- rnorm(N)
  x2 <- 0.6 * x1 + rnorm(N)
  a <- if (type == "groups") seq(0.8, 1.6, length.out = J) else rep(1, J)
  th <- if (type == "groups") rnorm(N, 0.7 * g, 1 + 0.4 * g) else rnorm(N, 0.6 * x1 - 0.8 * x2, 0.8)
  Y <- matrix(rbinom(N * J, 1, plogis(outer(th, a) + rep(seq(-1, 1, length.out = J), each = N))), N)
  rule <- eight_rule(0.2, 7)
  ll <- function(a, d, m, s) {
    if (any(c(a, s) < 0)) return(-Inf)
    TH <- outer(s, rule$x) + m
    L <- matrix(rule$lw, N, length(rule$x), byrow = TRUE)
    for (j in seq_len(J)) L <- L + plogis((2 * Y[, j] - 1) * (a[j] * TH + d[j]), log.p = TRUE)
    sum(eight_row_lse(L))
  }
  i <- seq_len(J)
  c(if (type == "groups") list(
    cm = cond_model(group_model, c(eight_long(Y), list(g = g))),
    f = \(x) ll(x[2 + i], x[2 + J + i], x[1] * g, 1 + (x[2] - 1) * g),
    nat = \(u) c(u[1], exp(u[2:(J + 2)]), u[2 + J + i]),
    pick = \(v) c(v$mu, v$s, v$a, v$d),
    prior = \(u) dnorm(u[1], 0, 1, log = TRUE) + sum(dnorm(u[2:(J + 2)], 0, 0.5, log = TRUE)) + sum(dnorm(u[2 + J + i], 0, 1.5, log = TRUE)),
    names = c("mu", "s", sprintf("a[%d]", i), sprintf("d[%d]", i)),
    draw = \(v) list(mu = rnorm(1, 0, 2), s = exp(rnorm(1)), a = exp(rnorm(J)), d = rnorm(J, 0, 2))
  ) else list(
    cm = cond_model(regression_model, c(eight_long(Y), list(x1 = x1, x2 = x2))),
    f = \(x) ll(rep(1, J), -x[3 + i], x[1] * x1 + x[2] * x2, rep(x[3], N)),
    nat = \(u) c(u[1:2], exp(u[3]), u[3 + i]),
    pick = \(v) c(v$b1, v$b2, v$s, v$d),
    prior = \(u) sum(dnorm(u[1:2], 0, 1, log = TRUE)) + dnorm(u[3], 0, 0.5, log = TRUE) + sum(dnorm(u[3 + i], 0, 1.5, log = TRUE)),
    names = c("b1", "b2", "s", sprintf("d[%d]", i)),
    draw = \(v) list(b1 = rnorm(1, 0, 2), b2 = rnorm(1, 0, 2), s = exp(rnorm(1)), d = rnorm(J, 0, 2))
  ), list(Y = Y, g = g, x1 = x1, x2 = x2, p = if (type == "groups") 2 + 2 * J else 3 + J))
}

test_that("two groups and latent regression: maximum, standard errors, and six starts (hand-written integral)", {
  for (type in c("groups", "regression")) {
    k <- ability_case(type, N = 300, J = 5, seed = 13)
    expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-10))
    top <- expect_eight_top(fit, k$f, k$pick, type)
    best <- eight_climb(\(u) k$f(k$nat(u)), numeric(k$p))$value
    expect_equal(top, best, tolerance = 1e-8, label = type)
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, type)
  }
})

test_that("two groups and latent regression: both Gibbs samplers have the hand-written posterior", {
  skip_on_cran()
  for (type in c("groups", "regression")) {
    k <- ability_case(type, N = 100, J = 4, seed = 14)
    # The priors of the slopes and the standard deviation are lognormal: normal on the log scale, so no Jacobian is needed
    ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), numeric(k$p), \(u) stats::setNames(k$nat(u), k$names), n = 6000)
    set.seed(1)
    plain <- cond_gibbs(k$cm, n_iter = 8000, n_burn = 1000, monitor = setdiff(k$cm$est_vars, "theta"))
    expect_eight_posterior(plain$draws, ref, paste(type, "plain"))
    # The merged sampler is slow, runs only with JABA_COND_LONG=true
    if (identical(Sys.getenv("JABA_COND_LONG"), "true")) {
      merged <- cond_gibbs(k$cm, n_iter = 2500, n_burn = 500, collapse = TRUE, n_weights = 0)
      expect_eight_posterior(merged$draws, ref, paste(type, "collapse = TRUE"))
    }
  }
})

test_that("Geweke: two groups and latent regression reproduce the prior", {
  skip_on_cran()
  # The prior of a variance must have a fourth moment, see test-mvn.R
  groups <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    s2 ~ inv_gamma(5, 4, dim = 2)
    a ~ normal(1, 0.5, dim = J, lower = 0)
    d ~ normal(0, 1, dim = J)
    theta ~ normal(mu * g, sqrt(s2[h]), dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  regression <- jaba.graph::jaba_model({
    b1 ~ normal(0, 1)
    b2 ~ normal(0, 1)
    s2 ~ inv_gamma(5, 4)
    d ~ normal(0, 1, dim = J)
    theta ~ normal(b1 * x1 + b2 * x2, sqrt(s2), dim = N)
    y ~ bernoulli(logit = theta[person] - d[item], observed = TRUE)
  })
  d <- list(N = 6, J = 2, person = rep(1:6, 2), item = rep(1:2, each = 6), y = rep(0:1, 6), g = rep(0:1, 3), h = rep(1:2, 3),
    x1 = c(-1, -0.5, 0, 0.3, 0.8, 1), x2 = c(0.5, -1, 1, 0, -0.5, 0.4))
  set.seed(15)
  expect_lt(max(abs(cond_geweke(cond_model(groups, d[c("N", "J", "person", "item", "y", "g", "h")]), n_iter = 6000, n_forward = 10000)$z)), z_max)
  expect_lt(max(abs(cond_geweke(cond_model(regression, d[c("N", "J", "person", "item", "y", "x1", "x2")]), n_iter = 6000, n_forward = 10000)$z)), z_max)
})

test_that("two groups without an anchor and collinear covariates have no standard errors, with a warning", {
  k <- ability_case("groups", N = 200, J = 5, seed = 16)
  # The means of both groups are free, and so are the intercepts: means and intercepts can move together
  free <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 2)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(mu[h], 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + d[item], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(free, c(eight_long(k$Y), list(h = k$g + 1))), prior = "ml")
  expect_warning(s <- cond_se(fit), "do not identify")
  expect_true(all(is.na(c(s$se$mu, s$se$d))))
  k <- ability_case("regression", N = 200, J = 5, seed = 16)
  fit <- cond_ecm(cond_model(regression_model, c(eight_long(k$Y), list(x1 = k$x1, x2 = 2 * k$x1))), prior = "ml")
  expect_warning(s <- cond_se(fit), "do not identify")
  expect_true(all(is.na(c(s$se$b1, s$se$b2))) && all(is.finite(c(s$se$s, s$se$d))))
})

test_that("collapse = TRUE is calibrated for the latent regression", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  k <- ability_case("regression", N = 40, J = 3, seed = 17)
  set.seed(18)
  p <- calibration_p(k$cm, \(cm) suppressWarnings(cond_gibbs(cm, n_iter = 800, n_burn = 300, collapse = TRUE, n_weights = 0))$draws,
    n_rep = 100, n_draws = 39)
  expect_gt(min(p), 0.01)
})
