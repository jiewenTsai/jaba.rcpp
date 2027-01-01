# Unit of the data: when y is multiplied by S, the estimates and standard errors are multiplied by S too, and the
# log-likelihood differs by n log(S)

last <- function(f) utils::tail(f$objective, 1)

test_that("Gauss-Hermite rules stay exact for many nodes", {
  for (n in c(21, 241, 727, 1001)) {
    h <- gauss_hermite(n)
    expect_true(all(is.finite(h$weights)))
    m <- vapply(1:8, \(k) sum(h$weights * h$nodes^k), 0)
    expect_equal(m, c(0, 1, 0, 3, 0, 15, 0, 105), tolerance = 1e-10)
    expect_equal(sum(h$weights * exp(2 * h$nodes)), exp(2), tolerance = 1e-10)
  }
  ref <- ref_gh(61)
  o <- order(ref$x)
  h <- gauss_hermite(61)
  expect_equal(h$nodes, ref$x[o], tolerance = 1e-10)
  expect_equal(h$weights, ref$w[o], tolerance = 1e-10)
})

ri_data <- function(S = 1, noise = rnorm) {
  set.seed(9)
  G <- 60
  g <- rep(1:G, 8)
  x <- rnorm(G * 8)
  list(y = S * (2 + 0.7 * x + 0.5 * rnorm(G)[g] + 0.8 * noise(G * 8)), x = x, g = g, G = G, S = S)
}

test_that("a random intercept gives the same fit in every unit (lme4)", {
  skip_if_not_installed("lme4")
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 10 * S)
    b ~ normal(0, 10 * S)
    se ~ half_normal(5 * S)
    su ~ half_normal(5 * S)
    u ~ normal(0, su, dim = G) |> quadrature()
    y ~ normal(mu + b * x + u[g], se, observed = TRUE)
  })
  d <- ri_data()
  r <- lme4::lmer(y ~ x + (1 | g), d, REML = FALSE)
  for (S in c(1, 1e5, 1e-5)) {
    f <- cond_ecm(cond_model(m, ri_data(S)), prior = "ml")
    expect_true(f$converged)
    expect_equal(f$values$su / S, attr(lme4::VarCorr(r)$g, "stddev")[[1]], tolerance = 1e-3)
    expect_equal(f$values$se / S, stats::sigma(r), tolerance = 1e-4)
    expect_equal(last(f) + length(d$y) * log(S), as.numeric(stats::logLik(r)), tolerance = 1e-7)
    # The standard errors of the fixed effects in lme4 take the variance components as known; here the information of the two
    # parts is orthogonal
    s <- cond_se(f)
    expect_equal(c(s$se$mu, s$se$b) / S, unname(sqrt(diag(as.matrix(stats::vcov(r))))), tolerance = 5e-3)
    expect_true(all(is.finite(s$se_vector)))
  }
})

test_that("Newton steps and the adaptive grid do not depend on the unit (Student t, brute force)", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 10 * S)
    b ~ normal(0, 10 * S)
    se ~ half_normal(5 * S)
    su ~ half_normal(5 * S)
    u ~ normal(0, su, dim = G) |> quadrature()
    y ~ student_t(5, mu + b * x + u[g], se, observed = TRUE)
  })
  d <- ri_data(noise = \(n) rt(n, 5))
  at <- seq(-8, 8, length.out = 401)
  ll <- function(p) {
    L <- vapply(at, \(z) rowsum(stats::dt((d$y - p[1] - p[2] * d$x - exp(p[4]) * z) / exp(p[3]), 5, log = TRUE) - p[3], d$g)[, 1], numeric(d$G))
    ref_log_marginal(L, stats::dnorm(at) * (at[2] - at[1]))
  }
  ref <- stats::optim(c(2, 0.7, log(0.8), log(0.5)), ll, method = "BFGS", control = list(fnscale = -1, reltol = 1e-13))
  for (S in c(1, 1e5, 1e-5)) {
    f <- cond_ecm(cond_model(m, ri_data(S, \(n) rt(n, 5))), prior = "ml")
    expect_true(f$converged)
    expect_equal(unlist(f$values[c("mu", "b", "se", "su")], use.names = FALSE) / S, c(ref$par[1:2], exp(ref$par[3:4])), tolerance = 1e-3)
    expect_equal(last(f) + length(d$y) * log(S), ref$value, tolerance = 1e-7)
  }
})

test_that("Gibbs and ECM: a response in units of 1e8 and a covariate in units of 1e-8", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 5 * sy / sx)
    se ~ half_normal(3 * sy)
    mu ~ normal(0, 10 * sy)
    y ~ normal(mu + b * x, se, observed = TRUE)
  })
  draw <- function(sy, sx) {
    d <- ri_data()
    cm <- cond_model(m, list(y = d$y * sy, x = d$x * sx, sy = sy, sx = sx))
    set.seed(1)
    r <- as.matrix(cond_gibbs(cm, n_iter = 2000, n_burn = 500, init = list(mu = 2 * sy, b = 0, se = sy)))
    c(mean(r[, "b"]), sd(r[, "b"])) * sx / sy
  }
  fit <- summary(stats::lm(y ~ x, ri_data()))$coefficients["x", 1:2]
  for (s in list(c(1, 1), c(1e8, 1e-8))) {
    b <- draw(s[1], s[2])
    expect_lt(abs(b[1] - fit[[1]]), 4 * fit[[2]] / sqrt(1000))
    expect_equal(b[2], fit[[2]], tolerance = 0.1)
    d <- ri_data()
    f <- cond_ecm(cond_model(m, list(y = d$y * s[1], x = d$x * s[2], sy = s[1], sx = s[2])), prior = "ml")
    expect_equal(f$values$b * s[2] / s[1], fit[[1]], tolerance = 1e-5)
  }
})
