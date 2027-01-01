# Type 4: two correlated abilities (one item per dimension with slope 1, covariance free) and bifactor. The reference is a
# two-dimensional product grid written by hand.
# Standard errors, several starts, two Gibbs samplers against a posterior written by hand, Geweke, and a report when the
# grid is too coarse
source(test_path("test-eight-tools.R"), local = TRUE)

two_dim <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J)
  d ~ normal(0, 2, dim = J)
  Phi ~ inv_wishart(nu = 5, Sigma = I2)
  theta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ bernoulli(logit = (mk[item] + (1 - mk[item]) * a[item]) * theta[person, fac[item]] + d[item], observed = TRUE)
})
bifactor <- jaba.graph::jaba_model({
  ag ~ lognormal(0, 0.5, dim = J)
  as ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 2, dim = J)
  g ~ normal(0, 1, dim = N) |> quadrature()
  s ~ normal(0, 1, dim = c(N, 2)) |> quadrature()
  y ~ bernoulli(logit = ag[item] * g[person] + as[item] * s[person, fac[item]] + d[item], observed = TRUE)
})
# Phi is given by the log diagonal and the lower triangle of its Cholesky factor
phi_of <- \(u) tcrossprod(matrix(c(exp(u[1]), u[2], 0, exp(u[3])), 2))

plane_case <- function(type, N, per, seed) {
  set.seed(seed)
  J <- 2 * per
  i <- seq_len(J)
  fac <- rep(1:2, each = per)
  mk <- as.numeric(i %in% c(1, per + 1))
  free <- which(mk == 0)
  dt <- rep(seq(-1, 1, length.out = per), 2)
  # Node spacing 0.5: for slopes up to 3 the error is below 1e-5
  g <- eight_rule(0.5, 7)
  Q <- length(g$x)
  g1 <- rep(g$x, Q)
  g2 <- rep(g$x, each = Q)
  item_ll <- \(Y, E) Y %*% t(plogis(E, log.p = TRUE)) + (1 - Y) %*% t(plogis(-E, log.p = TRUE))
  if (type == "two_dim") {
    th <- matrix(rnorm(2 * N), N) %*% chol(matrix(c(1.2, 0.6, 0.6, 1.5), 2))
    Y <- matrix(rbinom(N * J, 1, plogis(sweep(th[, fac], 2, ifelse(mk == 1, 1, 0.9), `*`) + rep(dt, each = N))), N)
    pt <- eight_patterns(Y)
    lw <- rep(g$lw, Q) + rep(g$lw, each = Q)
    nf <- length(free)
    # x: free slopes, intercepts, the three elements of Phi
    f <- function(x) {
      R <- tryCatch(t(chol(matrix(x[nf + J + c(1, 2, 2, 3)], 2))), error = \(e) NULL)
      if (is.null(R)) return(-Inf)
      TH <- cbind(R[1, 1] * g1, R[2, 1] * g1 + R[2, 2] * g2)
      E <- sweep(sweep(TH[, fac], 2, replace(mk, free, x[seq_len(nf)]), `*`), 2, x[nf + i], `+`)
      sum(pt$n * eight_row_lse(sweep(item_ll(pt$Y, E), 2, lw, `+`)))
    }
    last <- nf + J + 1:3
    list(cm = cond_model(two_dim, c(eight_long(Y), list(fac = fac, mk = mk, I2 = diag(2), zero = c(0, 0)))), f = f, p = nf + J + 3,
      start = c(rep(1, nf), numeric(J + 3)),
      nat = \(u) c(u[seq_len(nf + J)], phi_of(u[last])[c(1, 2, 4)]),
      pick = \(v) c(v$a[free], v$d, matrix(v$Phi, 2)[c(1, 2, 4)]),
      prior = \(u) {
        P <- phi_of(u[last])
        if (!all(is.finite(P)) || rcond(P) < 1e-12) return(-Inf)
        sum(dnorm(u[seq_len(nf)], 1, 0.5, log = TRUE)) + sum(dnorm(u[nf + i], 0, 2, log = TRUE)) - 4 * log(det(P)) - sum(diag(solve(P))) / 2 + 3 * u[last[1]] + 2 * u[last[3]]
      },
      names = c(sprintf("a[%d]", free), sprintf("d[%d]", i), "Phi[1,1]", "Phi[2,1]", "Phi[2,2]"),
      draw = \(v) list(a = rnorm(J, 0, 1.5), d = rnorm(J, 0, 2), Phi = array(tcrossprod(matrix(rnorm(4), 2)) + diag(0.1, 2), dim(v$Phi))))
  } else {
    s <- matrix(rnorm(2 * N), N)
    Y <- matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), rep(1.3, J)) + s[, fac] + rep(dt, each = N))), N)
    pt <- eight_patterns(Y)
    M <- nrow(pt$Y)
    # x: slopes of the general factor, slopes of the specific factors, intercepts. The specific factors are integrated out
    # first, then the general factor
    f <- function(x) {
      if (any(x[seq_len(2 * J)] < 0)) return(-Inf)
      L <- 0
      for (k in 1:2) {
        j <- which(fac == k)
        E <- sweep(outer(g1, x[j]) + outer(g2, x[J + j]), 2, x[2 * J + j], `+`)
        L <- L + log(matrix(exp(item_ll(pt$Y[, j], E)), M * Q, Q) %*% exp(g$lw))
      }
      sum(pt$n * eight_row_lse(sweep(matrix(L, M, Q), 2, g$lw, `+`)))
    }
    list(cm = cond_model(bifactor, c(eight_long(Y), list(fac = fac))), f = f, p = 3 * J, start = numeric(3 * J),
      nat = \(u) c(exp(u[seq_len(2 * J)]), u[2 * J + i]),
      pick = \(v) c(v$ag, v$as, v$d),
      prior = \(u) sum(dnorm(u[seq_len(2 * J)], 0, 0.5, log = TRUE)) + sum(dnorm(u[2 * J + i], 0, 2, log = TRUE)),
      names = c(sprintf("ag[%d]", i), sprintf("as[%d]", i), sprintf("d[%d]", i)),
      draw = \(v) list(ag = exp(rnorm(J)), as = exp(rnorm(J)), d = rnorm(J, 0, 2)))
  }
}

test_that("two correlated abilities: maximum and standard errors (hand-written two-dimensional grid)", {
  k <- plane_case("two_dim", N = 300, per = 4, seed = 61)
  expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-9))
  # The last part of the difference in the standard errors is grid error, within 0.5%
  top <- expect_eight_top(fit, k$f, k$pick, "two_dim", tol_se = 5e-3)
  expect_equal(top, eight_climb(\(u) k$f(k$nat(u)), k$start)$value, tolerance = 1e-8)
})

test_that("bifactor: the hand-written maximum is where the fit stays, with the hand-written standard errors", {
  # Starts from the maximum found by hand. From the default start it takes three minutes, see the next test
  k <- plane_case("bifactor", N = 600, per = 4, seed = 61)
  best <- k$nat(eight_climb(\(u) k$f(k$nat(u)), k$start)$u)
  init <- utils::modifyList(k$cm$values, list(ag = best[1:8], as = best[9:16], d = best[17:24]))
  expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", init = init))
  expect_eight_top(fit, k$f, k$pick, "bifactor", tol_se = 5e-3)
})

test_that("two correlated abilities and bifactor: starts reach the hand-written maximum", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  for (type in c("two_dim", "bifactor")) {
    k <- plane_case(type, N = if (type == "two_dim") 300 else 600, per = 4, seed = 61)
    best <- eight_climb(\(u) k$f(k$nat(u)), k$start)$value
    default <- cond_ecm(k$cm, prior = "ml")
    expect_lt(abs(best - k$f(k$pick(default$values))), 1e-4)
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, type, n = 5, n_ok = 3)
  }
})

test_that("two correlated abilities: a grid that is too coarse is reported", {
  k <- plane_case("two_dim", N = 300, per = 4, seed = 62)
  for (how in list(list(n_nodes = 3), list(n_nodes = 7, adaptive = FALSE))) {
    r <- eight_run(do.call(cond_ecm, c(list(k$cm, prior = "ml"), how)))
    gap <- abs(tail(r$value$objective, 1) - k$f(k$pick(r$value$values)))
    expect_true(gap < 0.05 || length(r$warnings) > 0, label = sprintf("%s: log-likelihood wrong by %.2f, reported", paste(names(how), how, collapse = " "), gap))
  }
})

# The bifactor model has 18 parameters, and 8000 importance samples are not accurate enough. Saved here is the result of
# eight_posterior(n = 25000, seed = 2) for the data plane_case("bifactor", N = 150, per = 3, seed = 63). The effective
# sample size is 5865
bifactor_reference <- function(names) {
  mean <- c(1.034, 0.844, 1.346, 0.898, 1.567, 1.191, 1.536, 0.770, 0.995, 0.926, 1.089, 1.097, -0.927, -0.317, 0.854, -1.045, -0.282, 0.886)
  sd <- c(0.390, 0.296, 0.514, 0.327, 0.597, 0.416, 0.706, 0.349, 0.438, 0.431, 0.488, 0.504, 0.322, 0.216, 0.282, 0.263, 0.276, 0.278)
  list(mean = stats::setNames(mean, names), sd = stats::setNames(sd, names), mcse = sd / sqrt(5865), mcse2 = 3 * sd^2 / sqrt(5865), ess = 5865)
}

test_that("two correlated abilities and bifactor: the Gibbs samplers have the hand-written posterior", {
  skip_on_cran()
  for (type in c("two_dim", "bifactor")) {
    k <- plane_case(type, N = 150, per = 3, seed = 63)
    ref <- if (type == "two_dim") eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), k$start, \(u) stats::setNames(k$nat(u), k$names), n = 8000) else bifactor_reference(k$names)
    set.seed(1)
    plain <- cond_gibbs(k$cm, n_iter = 10000, n_burn = 1000, monitor = setdiff(k$cm$est_vars, c("theta", "g", "s")))
    expect_eight_posterior(plain$draws, ref, paste(type, "plain"))
  }
})

test_that("two correlated abilities and bifactor: collapse = TRUE has the hand-written posterior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  for (type in c("two_dim", "bifactor")) {
    k <- plane_case(type, N = 150, per = 3, seed = 63)
    ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), k$start, \(u) stats::setNames(k$nat(u), k$names), n = 15000)
    set.seed(2)
    merged <- cond_gibbs(k$cm, n_iter = 2500, n_burn = 500, collapse = TRUE, n_weights = 0)
    expect_eight_posterior(merged$draws, ref, paste(type, "collapse = TRUE"))
  }
})

test_that("Geweke: two correlated abilities and bifactor reproduce the prior", {
  skip_on_cran()
  # The z test of the second moment needs a fourth moment, see test-mvn.R
  plane <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J)
    d ~ normal(0, 1, dim = J)
    Phi ~ inv_wishart(nu = 12, Sigma = S)
    theta ~ multi_normal(zero, cov = Phi, dim = N)
    y ~ bernoulli(logit = (mk[item] + (1 - mk[item]) * a[item]) * theta[person, fac[item]] + d[item], observed = TRUE)
  })
  d <- list(N = 4, J = 4, person = rep(1:4, 4), item = rep(1:4, each = 4), y = rep(0:1, 8), fac = c(1, 1, 2, 2))
  set.seed(64)
  expect_lt(max(abs(cond_geweke(cond_model(plane, c(d, list(mk = c(1, 0, 1, 0), S = diag(9, 2), zero = c(0, 0)))), n_iter = 10000, n_forward = 10000)$z)), z_max)
  expect_lt(max(abs(cond_geweke(cond_model(bifactor, d), n_iter = 10000, n_forward = 10000)$z)), z_max)
})
