# Starting values inside the range, coefficients written as exp(lu), outliers, and standard errors for covariates far from
# 0 and for small standard deviations

# Exact log-likelihood of the random intercept model (one common random effect per group)
ri_loglik <- function(y, g, mean, sd_u, sd_e) {
  sum(vapply(split(y - mean, g), \(r) {
    n <- length(r)
    v <- sd_e^2 + n * sd_u^2
    -0.5 * (n * log(2 * pi) + (n - 1) * log(sd_e^2) + log(v) + (sum(r^2) - sd_u^2 / v * sum(r)^2) / sd_e^2)
  }, numeric(1)))
}

ri_best <- function(y, g, x) {
  f <- \(p) -ri_loglik(y, g, p[1] + p[2] * x, exp(p[3]), exp(p[4]))
  s <- log(stats::sd(y))
  -min(vapply(c(-2, -0.5), \(k) stats::nlminb(c(mean(y), 0, s + k, s), f, control = list(rel.tol = 1e-14, iter.max = 500, eval.max = 1000))$objective, 0))
}

quietly <- function(x) suppressMessages(suppressWarnings(x))

test_that("a correlation with a uniform prior starts inside its range", {
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    d ~ normal(0, 2, dim = J)
    r ~ uniform(-1, 1)
    t1 ~ normal(0, 1, dim = N) |> quadrature()
    t2 ~ normal(r * t1, sqrt(1 - r^2), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (q1 * t1[person] + q2 * t2[person]) + d[item], observed = TRUE)
  })
  set.seed(1)
  N <- 200
  t1 <- rnorm(N)
  t2 <- 0.6 * t1 + 0.8 * rnorm(N)
  q <- rep(1:0, each = 4)
  Y <- matrix(rbinom(N * 8, 1, plogis(1.5 * (outer(t1, q) + outer(t2, 1 - q)))), N)
  cm <- cond_model(m, list(y = c(Y), item = rep(1:8, each = N), person = rep(1:N, 8), N = N, J = 8, q1 = rep(q, each = N), q2 = 1 - rep(q, each = N)))
  expect_true(abs(suppressWarnings(cond_start(cm))$r) < 1)
  fit <- cond_ecm(cm, prior = "ml", n_nodes = 7)
  expect_true(fit$converged)
  expect_true(fit$values$r > 0.3 && fit$values$r < 0.9)
})

test_that("bounds work with starting values that come from the data", {
  set.seed(2)
  N <- 200
  d <- c(-2.5, 0, 0.4, 2.5)
  Y <- matrix(rbinom(N * 4, 1, plogis(outer(rnorm(N), rep(1, 4)) + rep(d, each = N))), N)
  m <- jaba.graph::jaba_model({
    d ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + d[item], observed = TRUE)
  })
  cm <- cond_model(m, list(y = c(Y), item = rep(1:4, each = N), person = rep(1:N, 4), N = N, J = 4))
  fit <- cond_ecm(cm, prior = "ml", bounds = list(d = c(-1, 1)))
  expect_true(fit$converged)
  expect_equal(as.numeric(fit$values$d[c(1, 4)]), c(-1, 1), tolerance = 1e-6)
  expect_true(all(abs(fit$values$d[2:3]) < 1))
  # It still stops when the user's own starting values are outside
  bad <- cm$values
  bad$d[] <- 2
  expect_error(cond_ecm(cm, bounds = list(d = c(-1, 1)), init = bad), "strictly inside")
})

test_that("a random effect written as exp(lu) * z does not vanish in small or large units", {
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b ~ flat()
    lu ~ flat()
    se ~ half_flat()
    z ~ normal(0, 1, dim = G) |> quadrature()
    y ~ normal(mu + b * x + exp(lu) * z[g], se, observed = TRUE)
  })
  for (S in c(0.05, 0.01, 1e6)) for (seed in 1:2) {
    set.seed(seed)
    g <- rep(1:20, 6)
    x <- rnorm(120)
    y <- S * (0.6 * x + 0.8 * rnorm(20)[g] + rnorm(120))
    cm <- cond_model(m, list(y = y, x = x, g = g, G = 20))
    fit <- cond_ecm(cm, prior = "ml")
    best <- ri_best(y / S, g, x) - 120 * log(S)
    expect_true(fit$converged)
    expect_equal(utils::tail(fit$objective, 1), best, tolerance = 1e-3 / abs(best))
    # It also comes back when it starts from a standard deviation of almost 0
    at0 <- cm$values
    at0$lu[] <- log(S) - 30
    at0$se[] <- S
    fit <- quietly(cond_ecm(cm, prior = "ml", init = at0))
    if (fit$converged) expect_equal(utils::tail(fit$objective, 1), best, tolerance = 1e-3 / abs(best))
  }
})

test_that("student_t() regression reaches the maximum with extreme outliers", {
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b ~ flat()
    s ~ half_flat()
    y ~ student_t(4, mu + b * x, s, observed = TRUE)
  })
  for (size in c(1e4, 1e6, 1e8)) for (seed in 1:3) {
    set.seed(seed)
    x <- rnorm(100)
    y <- 1 + 0.5 * x + 0.5 * rt(100, 4)
    y[1] <- size
    fit <- cond_ecm(cond_model(m, list(y = y, x = x)), prior = "ml")
    f <- \(p) -sum(stats::dt((y - p[1] - p[2] * x) / exp(p[3]), 4, log = TRUE)) + 100 * p[3]
    best <- -stats::nlminb(c(1, 0.5, log(0.5)), f, control = list(rel.tol = 1e-14))$objective
    expect_true(fit$converged)
    expect_equal(utils::tail(fit$objective, 1), best, tolerance = 1e-3 / abs(best))
  }
})

test_that("standard errors are right when the prior mean of a random intercept is estimated and x is far from 0", {
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b ~ flat()
    su ~ half_flat()
    se ~ half_flat()
    u ~ normal(mu, su, dim = G) |> quadrature()
    y ~ normal(u[g] + b * x, se, observed = TRUE)
  })
  set.seed(1)
  g <- rep(1:20, 6)
  x <- rnorm(120)
  y <- 0.6 * x + 0.8 * rnorm(20)[g] + rnorm(120)
  se_b <- function(shift) {
    fit <- cond_ecm(cond_model(m, list(y = y, x = x + shift, g = g, G = 20)), prior = "ml")
    cond_se(fit)$se$b
  }
  near <- se_b(0)
  expect_equal(se_b(300), near, tolerance = 0.01)
  expect_equal(se_b(2000), near, tolerance = 0.01)
})

test_that("a small slope variance gets the same standard error with more nodes", {
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    s0 ~ half_flat()
    s1 ~ half_flat()
    se ~ half_flat()
    u ~ normal(0, s0, dim = G) |> quadrature()
    v ~ normal(0, s1, dim = G) |> quadrature()
    y ~ normal(mu + u[g] + v[g] * x, se, observed = TRUE)
  })
  set.seed(3)
  g <- rep(1:20, 5)
  x <- rnorm(100)
  y <- 1 + 0.6 * rnorm(20)[g] + 0.3 * rnorm(20)[g] * x + rnorm(100)
  cm <- cond_model(m, list(y = y, x = x, g = g, G = 20))
  few <- cond_ecm(cm, prior = "ml")
  many <- cond_ecm(cm, prior = "ml", n_nodes = 11)
  expect_equal(few$values$s1, many$values$s1, tolerance = 5e-3)
  expect_equal(cond_se(few)$se_vector, cond_se(many)$se_vector, tolerance = 0.02)
})

test_that("collinear covariates get no standard errors, the other elements keep theirs", {
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b1 ~ flat()
    b2 ~ flat()
    s ~ half_flat()
    y ~ normal(mu + b1 * x1 + b2 * x2, s, observed = TRUE)
  })
  set.seed(1)
  x <- rnorm(200)
  y <- 1 + x + rnorm(200)
  fit <- quietly(cond_ecm(cond_model(m, list(y = y, x1 = x, x2 = 2 * x)), prior = "ml"))
  expect_warning(se <- cond_se(fit), "collinear")
  expect_true(all(is.na(se$se_vector[c("b1", "b2")])))
  expect_equal(unname(se$se_vector["s"]), fit$values$s / sqrt(400), tolerance = 0.02)
})

test_that("an element that runs to infinity gets no standard error, and neither does one that is tied to it", {
  set.seed(1)
  N <- 200
  th <- rnorm(N)
  a <- c(1, 1.3, 0.9, 1.1, -1)
  Y <- matrix(rbinom(N * 5, 1, plogis(outer(th, a) + 0.3)), N)
  d <- list(y = c(Y), item = rep(1:5, each = N), person = rep(1:N, 5), N = N, J = 5)
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  fit <- quietly(cond_ecm(cond_model(m, d), prior = "ml"))
  expect_lt(fit$values$a[5], 0.05)
  se <- quietly(cond_se(fit))$se
  expect_true(all(is.na(c(se$a[5], se$b[5]))))
  expect_true(all(se$a[1:4] > 0.1))
  # An item that everybody got wrong
  Y[, 5] <- 0
  d$y <- c(Y)
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    d ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  fit <- quietly(cond_ecm(cond_model(m, d), prior = "ml"))
  expect_warning(se <- cond_se(fit)$se, "goes to infinity")
  expect_true(is.na(se$d[5]))
  expect_true(all(is.finite(se$d[1:4])))
})

test_that("a standard deviation near 0 has the objective of the model without the effect", {
  set.seed(5)
  g <- rep(1:20, each = 6)
  x <- rnorm(120)
  y <- 1 + 0.5 * x + rnorm(20)[g] + rnorm(120)
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b ~ flat()
    l0 ~ flat()
    l1 ~ flat()
    se ~ half_flat()
    u ~ normal(0, exp(l0), dim = G) |> quadrature()
    v ~ normal(0, exp(l1), dim = G) |> quadrature()
    y ~ normal(mu + b * x + u[g] + v[g] * x, se, observed = TRUE)
  })
  cm <- cond_model(m, list(y = y, x = x, g = g, G = 20))
  fit <- quietly(cond_ecm(cm, prior = "ml", max_iter = 1))
  run <- fit$collapse %||% fit
  run$setup$adaptive <- TRUE
  value <- \(l1) {
    v <- utils::modifyList(fit$values, list(mu = 1, b = 0.5, l0 = 0, l1 = l1, se = 1))
    jaba.rcpp:::ecm_objective(run$cm, jaba.rcpp:::place_nodes(run$cm, run$setup, v), v)$value
  }
  exact <- ri_loglik(y, g, 1 + 0.5 * x, 1, 1)
  for (l1 in c(-20, -300, -400, -600)) expect_equal(value(l1), exact, tolerance = 1e-6)
  # When the precision is not enough, it must not give a higher value
  expect_identical(value(-740), -Inf)
})

test_that("a slope variance with its maximum at 0 converges", {
  set.seed(9)
  g <- rep(1:30, each = 8)
  x <- rnorm(240)
  # The slopes of the groups are closer to each other than with independent errors: the maximum of the variance is at 0
  e <- rnorm(240)
  for (k in 1:30) e[g == k] <- stats::residuals(stats::lm(e[g == k] ~ x[g == k]))
  y <- 2 + 0.6 * x + rnorm(30)[g] + e
  m <- jaba.graph::jaba_model({
    mu ~ flat()
    b ~ flat()
    s0 ~ half_flat()
    s1 ~ half_flat()
    se ~ half_flat()
    u ~ normal(0, s0, dim = G) |> quadrature()
    v ~ normal(0, s1, dim = G) |> quadrature()
    y ~ normal(mu + b * x + u[g] + v[g] * x, se, observed = TRUE)
  })
  cm <- cond_model(m, list(y = y, x = x, g = g, G = 30))
  for (s1 in c(1, 0.1)) {
    init <- utils::modifyList(cm$values, list(mu = 2, b = 0.6, s0 = 1, s1 = s1, se = 1))
    fit <- quietly(cond_ecm(cm, prior = "ml", init = init))
    expect_true(fit$converged)
    expect_lt(fit$values$s1, 0.05)
    expect_equal(utils::tail(fit$objective, 1), ri_best(y, g, x), tolerance = 1e-5)
  }
})
