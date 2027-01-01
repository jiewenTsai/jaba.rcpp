# Type 7: responses with response times (the hierarchical model of van der Linden). Given ability, speed is integrated out
# in closed form, which leaves a one-dimensional integral over ability.
# Standard errors, several starts, two Gibbs samplers against a posterior written by hand, Geweke, and a report for
# bad data
source(test_path("test-eight-tools.R"), local = TRUE)

rt_eight <- jaba.graph::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 1.5, dim = J)
  lam ~ normal(1, 1, dim = J)
  s ~ lognormal(-0.5, 0.5, dim = J)
  cc ~ normal(0, 1)
  sz ~ lognormal(-0.5, 0.5)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  zeta ~ normal(cc * theta, sz, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  lt ~ normal(lam[item] - zeta[person], s[item], observed = TRUE)
})

# Order of the parameters: a, d, lam, s, cc, sz
rt_case <- function(N, J, seed) {
  set.seed(seed)
  i <- seq_len(J)
  th <- rnorm(N)
  ze <- 0.4 * th + rnorm(N, 0, 0.5)
  Y <- matrix(rbinom(N * J, 1, plogis(outer(th, seq(0.8, 1.6, length.out = J)) + rep(seq(-1, 1, length.out = J), each = N))), N)
  LT <- matrix(rnorm(N * J, rep(seq(0.5, 1.5, length.out = J), each = N) - ze, rep(seq(0.4, 0.7, length.out = J), each = N)), N)
  g <- eight_rule(0.2, 7)
  f <- function(x) {
    a <- x[i]; d <- x[J + i]; s <- x[3 * J + i]; cc <- x[4 * J + 1]; sz <- x[4 * J + 2]
    if (any(c(a, s, sz) <= 0) || max(abs(x)) > 1e3) return(-Inf)
    E <- outer(a, g$x) + d
    L <- Y %*% plogis(E, log.p = TRUE) + (1 - Y) %*% plogis(-E, log.p = TRUE)
    # The times minus their means are e + zeta, with covariance diag(s^2) + sz^2
    e <- sweep(LT, 2, x[2 * J + i])
    w <- 1 / s^2
    A <- drop(e^2 %*% w)
    B <- drop(e %*% w)
    shift <- cc * g$x
    k <- 1 + sz^2 * sum(w)
    quad <- outer(A, shift^2 * sum(w), `+`) + 2 * outer(B, shift) - sz^2 / k * outer(B, shift * sum(w), `+`)^2
    L <- L - 0.5 * (quad + J * log(2 * pi) + 2 * sum(log(s)) + log(k))
    sum(eight_row_lse(sweep(L, 2, g$lw, `+`)))
  }
  pos <- c(i, 3 * J + i, 4 * J + 2)
  list(cm = cond_model(rt_eight, c(eight_long(Y), list(lt = c(LT)))), Y = Y, LT = LT, f = f, start = c(numeric(2 * J), colMeans(LT), rep(log(0.5), J), 0, log(0.5)),
    nat = \(u) replace(u, pos, exp(u[pos])),
    pick = \(v) c(v$a, v$d, v$lam, v$s, v$cc, v$sz),
    prior = \(u) sum(dnorm(u[i], 0, 0.5, log = TRUE)) + sum(dnorm(u[J + i], 0, 1.5, log = TRUE)) + sum(dnorm(u[2 * J + i], 1, 1, log = TRUE)) +
      sum(dnorm(u[c(3 * J + i, 4 * J + 2)], -0.5, 0.5, log = TRUE)) + dnorm(u[4 * J + 1], 0, 1, log = TRUE),
    names = c(sprintf("a[%d]", i), sprintf("d[%d]", i), sprintf("lam[%d]", i), sprintf("s[%d]", i), "cc", "sz"),
    draw = \(v) list(a = exp(rnorm(J)), d = rnorm(J, 0, 2), lam = rnorm(J, 0, 2), s = exp(rnorm(J)), cc = rnorm(1, 0, 1.5), sz = exp(rnorm(1))))
}

test_that("responses with response times: maximum, standard errors, and six starts (hand-written integral)", {
  k <- rt_case(N = 250, J = 5, seed = 41)
  expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-10))
  top <- expect_eight_top(fit, k$f, k$pick, "response times")
  best <- eight_climb(\(u) k$f(k$nat(u)), k$start)$value
  expect_equal(top, best, tolerance = 1e-8)
  expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, "response times")
})

test_that("responses with response times: both Gibbs samplers have the hand-written posterior", {
  skip_on_cran()
  k <- rt_case(N = 120, J = 3, seed = 42)
  ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), k$start, \(u) stats::setNames(k$nat(u), k$names))
  set.seed(1)
  plain <- cond_gibbs(k$cm, n_iter = 8000, n_burn = 1000, monitor = setdiff(k$cm$est_vars, c("theta", "zeta")))
  expect_eight_posterior(plain$draws, ref, "plain")
  # The merged sampler is slow, runs only with JABA_COND_LONG=true
  if (identical(Sys.getenv("JABA_COND_LONG"), "true")) {
    merged <- cond_gibbs(k$cm, n_iter = 1000, n_burn = 300, collapse = TRUE, n_weights = 0)
    expect_eight_posterior(merged$draws, ref, "collapse = TRUE")
  }
})

test_that("Geweke: responses with response times reproduce the prior", {
  skip_on_cran()
  set.seed(43)
  cm <- cond_model(rt_eight, list(N = 5, J = 2, person = rep(1:5, 2), item = rep(1:2, each = 5), y = rep(0:1, 5), lt = rnorm(10)))
  expect_lt(max(abs(cond_geweke(cm, n_iter = 6000, n_forward = 10000)$z)), z_max)
})

test_that("an item with the same time for everyone has no maximum, and this is reported", {
  # The residual standard deviation can go to 0, and the likelihood has no upper limit
  k <- rt_case(N = 80, J = 4, seed = 44)
  LT <- k$LT
  LT[, 2] <- 1
  d <- c(eight_long(k$Y), list(lt = c(LT)))
  r <- eight_run(cond_ecm(cond_model(rt_eight, d), prior = "ml", max_iter = 200))
  expect_true(!r$value$converged || length(r$warnings) > 0)
  expect_match(r$warnings, "goes to 0|no maximum|limit|highest", all = FALSE)
})
