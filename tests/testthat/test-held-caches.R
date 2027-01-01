# Fixed elements (R/held.R), "which variable changed and must be computed again" (R/symbolic.R), the identification check
# of the standard errors, and bounds, used together

quietly <- \(x) suppressMessages(suppressWarnings(x))
top <- function(f) utils::tail(f$objective, 1)

test_that("a slope that is flat at the start is updated when some elements are fixed, for both rules", {
  set.seed(1)
  N <- 300
  J <- 6
  d <- list(y = rbinom(N * J, 1, plogis(0.8 * rnorm(N)[rep(1:N, J)] + rep(rnorm(J), each = N))), person = rep(1:N, J), item = rep(1:J, each = N),
    N = N, J = J, fa = c(3, NA, 0.7, NA, NA, NA), fb = c(NA, 0.5, NA, -1, NA, NA))
  z <- seq(-8, 8, length.out = 401)
  w <- log(stats::dnorm(z) / sum(stats::dnorm(z)))
  marginal <- function(slope, b) {
    m <- vapply(z, \(t) rowsum(stats::dbinom(d$y, 1, plogis(slope[d$item] * t + b[d$item]), log = TRUE), d$person)[, 1], numeric(N)) + rep(w, each = N)
    most <- apply(m, 1, max)
    sum(most + log(rowSums(exp(m - most))))
  }
  for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      m ~ normal(0, 1)
      s ~ lognormal(0, 0.5)
      a ~ normal(0.4, 1, dim = J) |> fix(fa, as_data = .(as_data))
      b ~ normal(tanh(m), pmax(s, 0.6), dim = J) |> fix(fb, as_data = .(as_data))
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = tanh(a[item]) * theta[person] + b[item], observed = TRUE)
    })))
    cm <- cond_model(m, d)
    fits <- lapply(list(c(25, 20), c(0.5, 0)), \(x) quietly(cond_ecm(cm, init = list(a = ifelse(is.na(d$fa), x[1], d$fa), m = x[2]))))
    v <- fits[[1]]$values
    used <- \(x) as_data | is.na(x)
    by_hand <- marginal(tanh(v$a), v$b) + sum(stats::dnorm(v$a, 0.4, 1, log = TRUE)[used(d$fa)]) +
      sum(stats::dnorm(v$b, tanh(v$m), max(v$s, 0.6), log = TRUE)[used(d$fb)]) + stats::dnorm(v$m, log = TRUE) + stats::dlnorm(v$s, 0, 0.5, log = TRUE)
    expect_equal(top(fits[[1]]), as.numeric(by_hand), tolerance = 1e-6)
    expect_equal(top(fits[[1]]), top(fits[[2]]), tolerance = 1e-6)
    expect_equal(fits[[1]]$values$a, fits[[2]]$values$a, tolerance = 1e-2)
    expect_identical(as.numeric(v$a)[c(1, 3)], c(3, 0.7))
    expect_identical(as.numeric(v$b)[c(2, 4)], c(0.5, -1))
  }
})

test_that("cond_gibbs(): a prior that is flat in s, read by the free elements and by the fixed values", {
  set.seed(3)
  d <- list(g = rep(1:4, each = 5), G = 4, fb = c(NA, NA, 1.8, -1.5))
  d$y <- c(0.4, -0.3, 1.8, -1.5)[d$g] + rnorm(20, 0, 0.5)
  bar <- tapply(d$y, d$g, mean)[1:2]
  for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      m ~ normal(0, 1)
      s ~ half_normal(1)
      b ~ normal(pmin(m, 0.5), pmax(s, 0.6), dim = G) |> fix(fb, as_data = .(as_data))
      y ~ normal(b[g], 0.5, observed = TRUE)
    })))
    # Marginal posterior of (m, s): the free b are integrated out
    at <- expand.grid(m = seq(-4, 4, by = 0.05), s = seq(0.01, 4.5, by = 0.03))
    mu <- pmin(at$m, 0.5)
    sd <- pmax(at$s, 0.6)
    lp <- stats::dnorm(at$m, log = TRUE) + stats::dnorm(at$s, log = TRUE)
    for (x in bar) lp <- lp + stats::dnorm(x, mu, sqrt(sd^2 + 0.05), log = TRUE)
    if (as_data) for (x in c(1.8, -1.5)) lp <- lp + stats::dnorm(x, mu, sd, log = TRUE)
    w <- exp(lp - max(lp))
    w <- w / sum(w)
    set.seed(1)
    g <- quietly(cond_gibbs(cond_model(m, d), n_iter = 12000, n_burn = 500, init = list(m = 2, s = 0.1), progress = FALSE))
    expect_equal(mean(g$draws[, "s"] < 0.6), sum(w[at$s < 0.6]), tolerance = 0.08)
    expect_equal(mean(g$draws[, "s"]), sum(w * at$s), tolerance = 0.05)
    expect_lt(abs(mean(g$draws[, "m"]) - sum(w * at$m)), 0.06)
  }
})

test_that("cond_se() names what is not identified, also with fixed values that count as data", {
  set.seed(11)
  N <- 300
  J <- 6
  L <- cbind(c(1, 0.8, 0.9, 0, 0, 0), c(0, 0, 0, 1, 0.8, 0.7))
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J, fm = c(0.1, NA, NA, NA, NA, -0.1))
  d$y <- as.vector(cbind(rnorm(N), rnorm(N)) %*% t(L) + matrix(rnorm(N * J, 0, 0.6), N))
  for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      c0 ~ normal(0, 1)
      mu ~ normal(c0, 0.5, dim = J) |> fix(fm, as_data = .(as_data))
      l1 ~ normal(0, 1, dim = J)
      l2 ~ normal(0, 1, dim = J)
      s ~ half_normal(2, dim = J)
      t1 ~ normal(0, 1, dim = N) |> quadrature()
      t2 ~ normal(0, 1, dim = N) |> quadrature()
      y ~ normal(mu[item] + l1[item] * t1[person] + l2[item] * t2[person], s[item], observed = TRUE)
    })))
    f <- quietly(cond_ecm(cond_model(m, d), prior = "ml"))
    for (method in c("auto", "xpd")) {
      expect_warning(s <- cond_se(f, method = method), "do not identify", class = "jaba_not_identified")
      expect_true(all(is.na(c(s$se$l1, s$se$l2))))
      expect_true(all(is.finite(s$se$s)) && all(is.finite(s$se$mu[2:5])))
      # c0 is only in the prior of mu: the likelihood reads it only when fixed values count as data
      expect_identical(is.finite(as.numeric(s$se$c0)), as_data)
    }
  }
})

test_that("bounds hold for the free elements only", {
  set.seed(1)
  N <- 200
  J <- 5
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N)[rep(1:N, J)] - rep(c(-2, 0, 0.5, 1.5, 0), each = N))), person = rep(1:N, J), item = rep(1:J, each = N),
    N = N, J = J, fb = c(-2, NA, NA, NA, 0))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J) |> fix(fb)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, d)
  f <- quietly(cond_ecm(cm, bounds = list(b = c(-1, 1))))
  expect_identical(as.numeric(f$values$b)[c(1, 5)], c(-2, 0))
  expect_equal(as.numeric(f$values$b)[4], 1)
  expect_identical(f$at_bounds, "b[4]")
  # b[4] stops at 1, and the others equal those of the model with b[4] fixed at 1
  d$fb[4] <- 1
  same <- quietly(cond_ecm(cond_model(m, d)))
  expect_equal(f$values$b[2:3], same$values$b[2:3], tolerance = 1e-4)
})
