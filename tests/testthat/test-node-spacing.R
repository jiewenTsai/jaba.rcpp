# Are the nodes dense enough: compared with a normal model that has a closed form (the responses of each person are
# multivariate normal)

one_factor <- jaba.graph::jaba_model({
  mu ~ normal(0, 10, dim = J)
  s ~ half_normal(2)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ normal(mu[item] + theta[person], s, observed = TRUE)
})
one_factor_data <- function(s0, N = 60, J = 5) {
  set.seed(2)
  person <- rep(1:N, J)
  th <- rnorm(N)
  list(y = rnorm(N * J, th[person], s0), person = person, item = rep(1:J, each = N), N = N, J = J)
}
exact_loglik <- function(d, mu, s) {
  Y <- matrix(d$y, d$N)
  R <- chol(diag(s^2, d$J) + 1)
  z <- backsolve(R, t(Y) - mu, transpose = TRUE)
  -sum(z^2) / 2 - d$N * (sum(log(diag(R))) + d$J * log(2 * pi) / 2)
}
exact_ml <- function(d) {
  f <- function(p) -exact_loglik(d, p[1:d$J], exp(min(max(p[d$J + 1], -5), 3)))
  o <- optim(c(colMeans(matrix(d$y, d$N)), log(sd(d$y) / 2)), f, method = "BFGS", control = list(reltol = 1e-14, maxit = 500))
  list(value = -o$value, s = exp(o$par[d$J + 1]), se_mu = sqrt(solve(optimHess(o$par, f))[1, 1]))
}
last <- function(f) utils::tail(f$objective, 1)

test_that("a fixed grid has 61 nodes by default; the number grows when the posteriors are narrow", {
  d <- one_factor_data(1)
  f <- cond_ecm(cond_model(one_factor, d), prior = "ml", adaptive = FALSE)
  ex <- exact_ml(d)
  expect_equal(f$n_nodes, c(theta = 61L))
  expect_equal(last(f), ex$value, tolerance = 1e-8)
  d <- one_factor_data(0.5)
  cm <- cond_model(one_factor, d)
  expect_no_warning(f <- cond_ecm(cm, prior = "ml", adaptive = FALSE))
  ex <- exact_ml(d)
  expect_gt(f$n_nodes[["theta"]], 61)
  # The posterior standard deviation is s / sqrt(J + s^2)
  s <- f$values$s
  expect_equal(f$grid_check$spacing[["theta"]], pi / sqrt(f$n_nodes[["theta"]] + 0.5) / (s / sqrt(d$J + s^2)), tolerance = 0.02)
  expect_equal(last(f), ex$value, tolerance = 1e-6)
  expect_equal(s, ex$s, tolerance = 1e-4)
  expect_equal(cond_se(f)$se$mu[1], ex$se_mu, tolerance = 1e-3)
})

test_that("the default grid moves with the persons: 15 nodes are exact for normal rows", {
  for (s0 in c(1, 0.3, 0.05)) {
    d <- one_factor_data(s0)
    expect_no_warning(f <- cond_ecm(cond_model(one_factor, d), prior = "ml", tol = 1e-10))
    ex <- exact_ml(d)
    expect_true(f$setup$adaptive)
    expect_equal(f$n_nodes, c(theta = 15L))
    expect_equal(last(f), exact_loglik(d, f$values$mu, f$values$s), tolerance = 1e-10)
    expect_equal(last(f), ex$value, tolerance = 1e-7)
    expect_equal(cond_se(f)$se$mu[1], ex$se_mu, tolerance = 1e-3)
  }
})

test_that("a grid that is too coarse gives a warning and no standard errors", {
  d <- one_factor_data(0.3)
  cm <- cond_model(one_factor, d)
  w <- testthat::capture_warnings(f <- cond_ecm(cm, prior = "ml", n_nodes = 21, adaptive = FALSE))
  expect_equal(f$n_nodes, c(theta = 21L))
  expect_match(w, "nodes of `theta` are too far apart", all = FALSE)
  expect_match(w, "Standard errors are not computed", all = FALSE)
  expect_match(w, "objective moves by", all = FALSE)
  expect_gt(abs(last(f) - exact_loglik(d, f$values$mu, f$values$s)), 0.1)
  expect_warning(se <- cond_se(f), "too far apart for standard errors")
  expect_true(all(is.na(unlist(se$se))))
  chk <- cond_check_ecm(f)
  expect_gt(chk$node_spacing, 2)
  expect_gt(abs(chk$grid_change), 0.1)
  # Nodes added up to the limit are still not enough
  w <- testthat::capture_warnings(f <- cond_ecm(cond_model(one_factor, one_factor_data(0.05)), prior = "ml", adaptive = FALSE))
  expect_match(w, "too far apart", all = FALSE)
  expect_equal(f$n_nodes, c(theta = 241L))
})

test_that("a random intercept whose sd goes to 0: no gain from a node at the mean", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 10)
    tau ~ half_normal(5)
    s ~ half_normal(5)
    u ~ normal(0, tau, dim = N) |> quadrature()
    y ~ normal(mu + u[person], s, observed = TRUE)
  })
  set.seed(2)
  N <- 50
  person <- rep(1:N, 4)
  y <- rnorm(N * 4)
  y <- y - ave(y, person) * 0.9
  cm <- cond_model(m, list(y = y, person = person, N = N))
  # Likelihood without a random intercept: the true maximum is not much higher
  flat <- sum(dnorm(y, mean(y), sqrt(mean((y - mean(y))^2)), log = TRUE))
  f <- cond_ecm(cm, prior = "ml")
  expect_true(f$converged)
  expect_equal(last(f), flat, tolerance = 0.01)
  # A fixed grid moves with the standard deviation as it gets smaller; the result is the same
  f <- cond_ecm(cm, prior = "ml", adaptive = FALSE)
  expect_true(f$converged)
  expect_equal(last(f), flat, tolerance = 1e-5)
  expect_lt(f$values$tau, 0.05)
})

test_that("a mixture class that shrinks to one person is reported", {
  m <- jaba.graph::jaba_model({
    w ~ dirichlet(rep(1, 2))
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5, dim = 2)
    k ~ categorical(w, dim = N) |> enumerate()
    y ~ normal(mu[k], s[k], observed = TRUE)
  })
  set.seed(3)
  y <- rnorm(40)
  cm <- cond_model(m, list(y = y, N = 40))
  start <- cm$values
  start$mu[] <- c(min(y), 0)
  start$s[] <- c(0.01, 1)
  start$w[] <- c(0.1, 0.9)
  expect_warning(f <- cond_ecm(cm, prior = "ml", init = start), "no upper limit")
  expect_false(f$converged)
  expect_gt(min(diff(f$objective)), -1e-6)
  expect_equal(f$unbounded, "y")
  expect_equal(suppressWarnings(cond_check_ecm(f))$unbounded, 1)
})

test_that("asymmetric Laplace responses: a dense fixed grid, checked against a trapezoid sum", {
  m <- jaba.graph::jaba_model({
    lam ~ normal(0, 10, dim = J)
    sc ~ inv_gamma(2, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ asymmetric_laplace(lam[item] + theta[person], sc, 0.5, observed = TRUE)
  })
  d <- one_factor_data(0.6, N = 40, J = 4)
  cm <- cond_model(m, d)
  f <- suppressWarnings(cond_ecm(cm, prior = "ml"))
  Y <- matrix(d$y, d$N)
  at <- seq(-8, 8, length.out = 8001)
  # q = 0.5: the density is exp(-|y - m| / (2 sc)) / (4 sc)
  L <- sapply(at, \(t) rowSums(-abs(t(t(Y) - f$values$lam) - t) / (2 * f$values$sc)) - d$J * log(4 * f$values$sc))
  truth <- ref_log_marginal(L, dnorm(at) * (at[2] - at[1]))
  # The kink makes Gaussian quadrature converge slowly: the error is about as large as the change after refining the grid,
  # and above 0.1 there is a warning
  expect_equal(f$n_nodes[["theta"]], 241)
  expect_lt(abs(last(f) - truth), 0.25)
  expect_lt(abs(last(f) + f$grid_check$change - truth), 0.1)
  m2 <- jaba.graph::jaba_model({
    lam ~ normal(0, 10, dim = J)
    sc ~ inv_gamma(2, 1)
    v ~ inv_gamma(2, 1)
    theta ~ normal(0, sqrt(v), dim = N) |> quadrature()
    y ~ asymmetric_laplace(lam[item] + theta[person], sc, 0.5, observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m2, d), adaptive = TRUE), "needs a smooth likelihood")
})
