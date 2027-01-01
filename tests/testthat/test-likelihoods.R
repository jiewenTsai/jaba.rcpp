# Negative binomial, zero-inflated Poisson, Weibull and censoring: the joint density against one written by hand, the
# posterior against integration on a grid, the mode against optim()

# Posterior means of two parameters: direct integration of exp(logpost) on a grid of (a, b)
grid_mean <- function(f, a, b) {
  lp <- outer(a, b, Vectorize(f))
  w <- exp(lp - max(lp))
  c(sum(w * a), sum(t(w) * b)) / sum(w)
}

grid_sd <- function(f, a, b) {
  lp <- outer(a, b, Vectorize(f))
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  m <- c(sum(w * a), sum(t(w) * b))
  sqrt(c(sum(w * a^2), sum(t(w) * b^2)) - m^2)
}

check_two_par <- function(m, d, f, lower = c(-Inf, 1e-4), start = c(0.1, 1), a, b, seed = 1) {
  cm <- cond_model(m, d)
  p <- cm$est_vars
  v <- cm$values
  for (r in 1:3) {
    x <- c(c(-0.4, 0.3, 0.8)[r], c(0.5, 0.9, 0.7)[r])
    v[[p[1]]][] <- x[1]
    v[[p[2]]][] <- x[2]
    expect_equal(full_logjoint(cm, v), f(x[1], x[2]), tolerance = 1e-10)
  }
  o <- stats::optim(start, \(x) -f(x[1], x[2]), method = "L-BFGS-B", lower = lower, control = list(factr = 10))
  expect_equal(unlist(cond_ecm(cm)$values[p], use.names = FALSE), o$par, tolerance = 1e-3)
  set.seed(seed)
  g <- cond_gibbs(cm, n_iter = 4000, n_burn = 500)
  s <- summary(g)
  z <- (s$mean - grid_mean(f, a, b)) / (grid_sd(f, a, b) / sqrt(s$ess))
  expect_lt(max(abs(z)), 4)
}

test_that("negative_binomial() as the distribution of data", {
  set.seed(1)
  x <- rnorm(40)
  d <- list(y = rnbinom(40, size = 1.5, mu = exp(0.5 + 0.4 * x)), x = x)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    phi ~ exponential(1)
    y ~ negative_binomial(log = 0.5 + b * x, phi = phi, observed = TRUE)
  })
  f <- \(b, phi) dnorm(b, log = TRUE) + dexp(phi, log = TRUE) + sum(dnbinom(d$y, size = phi, mu = exp(0.5 + b * x), log = TRUE))
  expect_no_warning(cond_ecm(cond_model(m, d)))
  check_two_par(m, d, f, a = seq(-0.8, 1.6, 0.03), b = seq(0.05, 8, 0.05))
})

test_that("zero_inflated_poisson() as the distribution of data", {
  set.seed(2)
  d <- list(y = ifelse(runif(50) < 0.3, 0, rpois(50, 2)))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    zi ~ beta(1, 1)
    y ~ zero_inflated_poisson(log = b, zi = zi, observed = TRUE)
  })
  one <- \(y, l, zi) if (y == 0) log(zi + (1 - zi) * exp(-l)) else log(1 - zi) - l + y * log(l) - lfactorial(y)
  f <- \(b, zi) dnorm(b, log = TRUE) + sum(vapply(d$y, one, numeric(1), l = exp(b), zi = zi))
  check_two_par(m, d, f, start = c(0.5, 0.3), a = seq(-0.5, 1.8, 0.03), b = seq(0.005, 0.995, 0.01))
})

test_that("weibull() as the distribution of data, with and without censoring", {
  set.seed(3)
  x <- rnorm(40)
  t <- rweibull(40, 1.4, exp(0.3 + 0.5 * x))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    k ~ exponential(1)
    y ~ weibull(k, exp(b * x), observed = TRUE)
  })
  f <- \(b, k) dnorm(b, log = TRUE) + dexp(k, log = TRUE) + sum(dweibull(t, k, exp(b * x), log = TRUE))
  check_two_par(m, list(y = t, x = x), f, a = seq(-0.5, 1.5, 0.02), b = seq(0.4, 2.6, 0.02))
  y <- pmin(t, 1.5)
  m2 <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    k ~ exponential(1)
    y ~ weibull(k, exp(b * x), observed = TRUE) |> censor(upper = 1.5)
  })
  cens <- t >= 1.5
  f2 <- \(b, k) dnorm(b, log = TRUE) + dexp(k, log = TRUE) + sum(dweibull(y, k, exp(b * x), log = TRUE)[!cens]) +
    sum(-(1.5 / exp(b * x[cens]))^k)
  check_two_par(m2, list(y = y, x = x), f2, a = seq(-0.5, 1.8, 0.02), b = seq(0.4, 2.8, 0.02))
})

test_that("censored exponential and normal data", {
  set.seed(4)
  x <- rnorm(40)
  t <- rexp(40, exp(-0.2 + 0.4 * x))
  C <- rep(c(0.8, 2), 20)
  d <- list(y = pmin(t, C), x = x, C = C)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1)
    y ~ exponential(exp(a + b * x), observed = TRUE) |> censor(upper = C)
  })
  f <- \(a, b) {
    r <- exp(a + b * x)
    dnorm(a, log = TRUE) + dnorm(b, log = TRUE) + sum(ifelse(t < C, log(r), 0) - r * d$y)
  }
  check_two_par(m, d, f, lower = c(-Inf, -Inf), a = seq(-1.6, 1.2, 0.03), b = seq(-0.8, 1.6, 0.03))
  # Censored on both sides
  y <- pmin(pmax(rnorm(50, 0.4, 0.8), -0.5), 1)
  m2 <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    s ~ exponential(1)
    y ~ normal(a, s, observed = TRUE) |> censor(lower = -0.5, upper = 1)
  })
  f2 <- \(a, s) dnorm(a, log = TRUE) + dexp(s, log = TRUE) + sum(y <= -0.5) * pnorm(-0.5, a, s, log.p = TRUE) +
    sum(y >= 1) * pnorm(1, a, s, lower.tail = FALSE, log.p = TRUE) + sum(dnorm(y[y > -0.5 & y < 1], a, s, log = TRUE))
  check_two_par(m2, list(y = y), f2, a = seq(-0.6, 1.4, 0.02), b = seq(0.3, 2.4, 0.02))
})

test_that("censoring with a quadrature() variable gives the marginal likelihood", {
  set.seed(5)
  N <- 12
  d <- list(id = rep(1:N, 3), N = N)
  d$y <- pmin(rweibull(36, 1.5, exp(0.6 * rnorm(N))[d$id]), 1.2)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    s ~ half_normal(1)
    u ~ normal(0, 1, dim = N) |> quadrature()
    y ~ weibull(1.5, exp(a + s * u[id]), observed = TRUE) |> censor(upper = 1.2)
  })
  e <- cond_ecm(cond_model(m, d), prior = "ml", n_nodes = 61, max_iter = 200)
  ll <- sum(vapply(1:N, \(i) {
    y <- d$y[d$id == i]
    log(stats::integrate(\(u) vapply(u, \(ui) {
      sc <- exp(e$values$a + e$values$s * ui)
      dnorm(ui) * prod(ifelse(y >= 1.2, pweibull(1.2, 1.5, sc, lower.tail = FALSE), dweibull(y, 1.5, sc)))
    }, numeric(1)), -8, 8, rel.tol = 1e-10)$value)
  }, numeric(1)))
  expect_equal(utils::tail(e$objective, 1), ll, tolerance = 1e-6)
})

test_that("the sweep with censored data leaves the prior invariant (Geweke)", {
  set.seed(6)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    s ~ lognormal(0, 0.5)
    y ~ normal(a, s, observed = TRUE) |> censor(upper = 0.7)
  })
  r <- cond_geweke(cond_model(m, list(y = c(0.7, 0.1, -0.4, 0.7))), n_iter = 8000, n_forward = 8000)
  expect_lt(max(abs(r$z)), 4)
})

test_that("shash(), pc_sd() and pc_prec() have their published densities", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    s ~ pc_sd(1, 0.05)
    p ~ pc_prec(2, 0.1)
    y ~ shash(a, s, 0.3, 0.8, observed = TRUE)
    z ~ normal(a, 1 / sqrt(p), observed = TRUE)
  })
  y <- c(-1, 0.2, 3)
  z <- c(0.5, 1.5)
  cm <- cond_model(m, list(y = y, z = z))
  v <- cm$values
  v$a[] <- 0.2
  v$s[] <- 1.3
  v$p[] <- 0.6
  # Jones & Pewsey (2009): y = a + s sinh((asinh(e) + skew) / tail)
  w <- (y - 0.2) / 1.3
  u <- 0.8 * asinh(w) - 0.3
  ll <- sum(dnorm(sinh(u), log = TRUE) + log(cosh(u) * 0.8 / sqrt(1 + w^2) / 1.3))
  l1 <- -log(0.05)
  l2 <- -log(0.1) / 2
  prior <- dnorm(0.2, log = TRUE) + log(l1) - l1 * 1.3 + log(l2 / 2) - 1.5 * log(0.6) - l2 / sqrt(0.6)
  expect_equal(full_logjoint(cm, v), ll + prior + sum(dnorm(z, 0.2, 1 / sqrt(0.6), log = TRUE)), tolerance = 1e-10)
})
