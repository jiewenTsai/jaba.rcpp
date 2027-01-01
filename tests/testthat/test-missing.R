# Missing values: rows with an NA response give the same as deleting them first; an NA index or covariate must stop the
# run; a covariate with a distribution is drawn by Gibbs

na_2pl <- function() {
  d <- sim_2pl(N = 40, J = 5)
  full <- d
  gone <- c(3, 50, 51, 120, 200)
  d$y[gone] <- NA
  d2 <- d
  for (v in c("y", "log_t", "person", "item")) d2[[v]] <- d2[[v]][-gone]
  list(with = d, without = d2)
}

test_that("rows with a missing response are left out, for every fit", {
  d <- na_2pl()
  expect_message(a <- cond_model(model_2pl, d$with), "`y`.*5 of 200")
  b <- cond_model(model_2pl, d$without)
  ea <- cond_ecm(a, prior = "map")
  eb <- cond_ecm(b, prior = "map")
  expect_equal(coef(ea), coef(eb))
  expect_equal(logLik(ea), logLik(eb))
  expect_equal(BIC(ea), BIC(eb))
  expect_equal(cbind(ea$eap, ea$psd), cbind(eb$eap, eb$psd))
  expect_equal(cond_se(ea)$se_vector, cond_se(eb)$se_vector)
  for (args in list(list(), list(rng = "r", mh = "rw"), list(collapse = TRUE, n_nodes = 31))) {
    run <- \(cm) {
      set.seed(1)
      do.call(cond_gibbs, c(list(cm, n_iter = 60, n_burn = 220), args))$draws
    }
    expect_identical(run(a), run(b))
  }
  expect_equal(max(cond_check_conditionals(a)), max(cond_check_conditionals(b)), tolerance = 1e-3)
})

test_that("conditional ML and models without an integrated variable ignore the missing rows too", {
  d <- na_2pl()
  rasch <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J) |> fix(c(0, NA, NA, NA, NA))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit <- \(d) suppressMessages(cond_ecm(cond_model(rasch, d, cml = "theta"), prior = "ml"))$values$b
  expect_equal(fit(d$with), fit(d$without))
  reg <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ normal(a + b * x, s, observed = TRUE)
  })
  set.seed(1)
  x <- rnorm(20)
  y <- 1 + 0.5 * x + rnorm(20)
  y[c(2, 9)] <- NA
  e <- cond_ecm(suppressMessages(cond_model(reg, list(x = x, y = y))), prior = "ml")
  ref <- lm(y ~ x)
  expect_equal(c(e$values$a, e$values$b), unname(coef(ref)), tolerance = 1e-5)
  expect_equal(nobs(e), 18)
  expect_equal(as.numeric(logLik(e)), as.numeric(logLik(ref)), tolerance = 1e-6)
  expect_equal(BIC(e), BIC(ref), tolerance = 1e-6)
})

test_that("missing rows of multi_normal() data: whole rows are left out, partly missing rows stop", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 2)
    Y ~ multi_normal(mu, cov = S, observed = TRUE)
  })
  S <- matrix(c(1, 0.4, 0.4, 2), 2)
  Y <- matrix(c(0.1, 1, NA, 0.3, -1, 0.7, NA, 2), 4)
  expect_message(cm <- cond_model(m, list(Y = Y, S = S)), "1 of 4")
  v <- cm$values
  v$mu[] <- c(0.3, -0.2)
  Z <- sweep(Y[-3, ], 2, v$mu)
  hand <- sum(dnorm(v$mu, log = TRUE)) - 0.5 * sum((Z %*% solve(S)) * Z) - 3 * (log(2 * pi) + 0.5 * log(det(S)))
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
  Y[1, 2] <- NA
  expect_error(cond_model(m, list(Y = Y, S = S)), "row 1 of `Y`")
})

test_that("missing indices and covariates stop with their name; rows that are left out are not read", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = 2)
    y ~ normal(b[g] * x, 1, observed = TRUE)
  })
  d <- list(y = c(1, 2, 3), g = c(1, 2, 1), x = c(1, 1, 2))
  bad <- d
  bad$g[2] <- NA
  expect_error(cond_model(m, bad), "`g`")
  bad$y[2] <- NA
  expect_message(cond_model(m, bad), "1 of 3")
  bad <- d
  bad$x[3] <- NA
  expect_error(cond_model(m, bad), "`x`.*missing")
  bad <- d
  bad$y[] <- NA
  expect_error(cond_model(m, bad), "all values of `y`")
})

test_that("cond_gibbs() draws missing values of a covariate that has a distribution", {
  set.seed(3)
  n <- 30
  x <- rnorm(n, 0.5)
  y <- 0.8 * x + rnorm(n)
  x[1:8] <- NA
  m <- jaba.graph::jaba_model({
    m ~ normal(0, 2)
    b ~ normal(0, 1)
    x ~ normal(m, 1, observed = TRUE)
    y ~ normal(b * x, 1, observed = TRUE)
  })
  cm <- cond_model(m, list(x = x, y = y))
  # The missing x are integrated out: y ~ N(b m, 1 + b^2)
  o <- !is.na(x)
  f <- \(m, b) dnorm(m, 0, 2, log = TRUE) + dnorm(b, log = TRUE) + sum(dnorm(x[o], m, 1, log = TRUE)) +
    sum(dnorm(y[o], b * x[o], 1, log = TRUE)) + sum(dnorm(y[!o], b * m, sqrt(1 + b^2), log = TRUE))
  a <- seq(-1, 2, 0.02)
  b <- seq(-0.6, 2, 0.02)
  lp <- outer(a, b, Vectorize(f))
  w <- exp(lp - max(lp)) / sum(exp(lp - max(lp)))
  ref <- c(sum(w * a), sum(t(w) * b))
  # E(x[1] | data)
  g_x <- outer(a, b, \(m, b) (m + b * y[1]) / (1 + b^2))
  set.seed(4)
  g <- cond_gibbs(cm, n_iter = 6000, n_burn = 500, monitor = c("m", "b", "x"))
  s <- summary(g)
  z <- (s$mean[1:3] - c(ref, sum(w * g_x))) / (s$sd[1:3] / sqrt(s$ess[1:3]))
  expect_lt(max(abs(z)), 4)
  expect_true(all(g$draws[, "x[9]"] == x[9]))
  expect_error(cond_ecm(cm), "`x`.*missing.*gibbs")
  expect_error(cond_gibbs(cm, n_iter = 10, n_burn = 10, collapse = TRUE), "`x`")
})

test_that("a missing covariate that cannot be drawn exactly stops", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    x ~ poisson(2, observed = TRUE)
    y ~ normal(b * x, 1, observed = TRUE)
  })
  expect_error(cond_model(m, list(x = c(1, NA, 3), y = c(1, 2, 3))), "`x`")
})

test_that("a missing censoring limit stops; a row without a limit has Inf", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    y ~ normal(a, 1, observed = TRUE) |> censor(upper = C)
  })
  expect_error(cond_model(m, list(y = c(1, 2), C = c(NA, 2))), "`C` has missing values")
  cm <- cond_model(m, list(y = c(1, 2), C = c(Inf, 2)))
  v <- cm$values
  v$a[] <- 0.4
  expect_equal(full_logjoint(cm, v), dnorm(0.4, log = TRUE) + dnorm(1, 0.4, log = TRUE) + pnorm(2, 0.4, lower.tail = FALSE, log.p = TRUE),
    tolerance = 1e-10)
})

test_that("a missing response with censor() is left out, with its limit", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    y ~ weibull(1.3, exp(a), observed = TRUE) |> censor(lower = L, upper = 3)
  })
  d <- list(y = c(0.4, NA, 3, 0.2, 1.1), L = c(0.1, NA, 0.1, 0.2, 0.1))
  expect_message(cm <- cond_model(m, d), "`y` has missing values: 1 of 5")
  v <- cm$values
  v$a[] <- 0.3
  s <- exp(0.3)
  hand <- dnorm(0.3, log = TRUE) + sum(dweibull(c(0.4, 1.1), 1.3, s, log = TRUE)) +
    pweibull(3, 1.3, s, lower.tail = FALSE, log.p = TRUE) + pweibull(0.2, 1.3, s, log.p = TRUE)
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
  # A row that has a response but no limit still stops
  d$L[4] <- NA
  expect_error(cond_model(m, d), "`L` has missing values")
})

test_that("a limit or an index that another statement reads is not filled in", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    y ~ normal(a, 1, observed = TRUE) |> censor(upper = C)
    z ~ normal(a, 2, observed = TRUE) |> censor(upper = C)
  })
  expect_error(cond_model(m, list(y = c(1, NA, 0.5), z = c(1, 2, 0.4), C = c(2, NA, 1))), "`C` has missing values")
  m2 <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = 2)
    y ~ normal(b[g], 1, observed = TRUE)
    z ~ normal(b[g], 2, observed = TRUE)
  })
  expect_error(suppressMessages(cond_model(m2, list(y = c(1, NA, 0.5), z = c(1, 2, 0.4), g = c(2, NA, 1)))), "`g`.*missing")
})

test_that("a missing covariate with any continuous univariate distribution is drawn (pc_sd, by a grid)", {
  cm <- cond_model(jaba.graph::jaba_model({
    u ~ normal(0, 1)
    x ~ pc_sd(1, 0.05, observed = TRUE)
    y ~ normal(u * x, 1, observed = TRUE)
  }), list(x = c(NA, 1, 2, 0.5), y = c(1, 2, 3, 1)))
  u <- seq(-5, 6, 0.02)
  z <- seq(0.0025, 12, 0.005)
  w <- outer(u, z, \(u, z) dnorm(u) * dexp(z, -log(0.05)) * dnorm(1, u * z)) * vapply(u, \(a) prod(dnorm(c(2, 3, 1), a * c(1, 2, 0.5))), 0)
  ref <- c(sum(w * u), sum(t(w) * z)) / sum(w)
  set.seed(1)
  s <- summary(cond_gibbs(cm, n_iter = 8000, n_burn = 500))
  expect_lt(max(abs(s$mean[1:2] - ref) / (s$sd[1:2] / sqrt(s$ess[1:2]))), 4)
})
