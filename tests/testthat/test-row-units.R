# Integration is done one unit after another: a declaration where one row reads several units must stop before the
# computation

pairs_data <- function(N = 8) {
  p <- t(utils::combn(N, 2))
  set.seed(1)
  list(y = rbinom(nrow(p), 1, 0.7), p1 = p[, 1], p2 = p[, 2], N = N)
}

test_that("a row that reads two persons stops before the fit and names the way out", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = mu + theta[p1] - theta[p2], observed = TRUE)
  })
  cm <- cond_model(m, pairs_data())
  expect_error(cond_ecm(cm), "28 of 28 rows of `y` read more than one element of `theta`")
  expect_error(cond_ecm(cm), "gibbs\\(\\) or the package jaba.torch")
})

test_that("theta[1:N] and mu[k[1:N]] stop; theta and theta[person] give the closed form", {
  set.seed(3)
  N <- 40
  d <- list(y = rnorm(N, 1, 2), N = N, person = 1:N)
  fit <- function(rhs) {
    cond_ecm(cond_model(eval(substitute(jaba.graph::jaba_model({
      mu ~ normal(0, 10)
      s ~ half_normal(5)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ normal(R, s, observed = TRUE)
    }), list(R = rhs))), d), prior = "ml")
  }
  best <- sum(dnorm(d$y, mean(d$y), sqrt(mean((d$y - mean(d$y))^2)), log = TRUE))
  expect_equal(utils::tail(fit(quote(mu + theta))$objective, 1), best, tolerance = 1e-6)
  expect_equal(utils::tail(fit(quote(mu + theta[person]))$objective, 1), best, tolerance = 1e-6)
  expect_error(fit(quote(mu + theta[1:N])), "write `theta` without the index|write the name alone|range 1:N gives several values")
  expect_equal(utils::tail(fit(quote(mu + theta[seq_len(N)]))$objective, 1), best, tolerance = 1e-6)
  fit <- function() cond_ecm(cond_model(jaba.graph::jaba_model({
    w ~ dirichlet(rep(1, 2))
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5, dim = 2)
    k ~ categorical(w, dim = N) |> enumerate()
    y ~ normal(mu[k[1:N]], s[k[1:N]], observed = TRUE)
  }), d))
  expect_error(fit(), "rows of `y` read more than one element of `k`|range 1:N gives several values")
})

test_that("two latents integrated together: a row with two persons of one of them stops", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(b * theta, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[p1] - theta[p2], observed = TRUE)
    z ~ normal(zeta, 1, observed = TRUE)
  })
  d <- pairs_data()
  expect_error(cond_ecm(cond_model(m, c(d, list(z = rnorm(d$N))))), "read more than one element of `theta`")
})

test_that("every observed row is used once, with and without merged persons", {
  d <- sim_2pl(N = 80, J = 4, seed = 5)
  d$log_t <- NULL
  cm <- cond_model(model_2pl, d)
  for (cl in c(TRUE, FALSE)) {
    f <- cond_ecm(cm, max_iter = 5, collapse = cl)
    expect_equal(f$rows_used$used[f$rows_used$target == "y"], length(d$y))
  }
  # Stops when a row is left out
  local({
    testthat::local_mocked_bindings(check_unit_rows = function(...) invisible(), .package = "jaba.rcpp")
    m <- jaba.graph::jaba_model({
      mu ~ normal(0, 2)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = mu + theta[p1] - theta[p2], observed = TRUE)
    })
    expect_error(cond_ecm(cond_model(m, pairs_data())), "0 of the 28 rows of `y` are in the objective")
  })
})
