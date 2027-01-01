# Marginal log-likelihood of each draw: the same draws as in birtRcpp, direct integration, the special case of a single
# value

test_that("the draws of birtRcpp give its log-likelihood of every person", {
  ref <- birt_ref("gibbs")$marginal
  for (w in c("irt", "null", "latreg", "latent", "cross")) {
    r <- ref[[w]]
    use <- if (w == "irt") seq_len(nrow(r$draws)) else 1:8
    ll <- cond_marginal_loglik(as_draws(cond_model(birt_model(w), birt_data(w)), r$draws[use, ]), Inf)
    expect_equal(dim(ll), c(length(use), 200L))
    expect_equal(attr(ll, "draw"), use)
    expect_lt(max(abs(ll - r$loglik_1e5[use, ] / 1e5)), 1e-4, label = w)
    expect_lt(max(abs(-2 * rowSums(ll) - r$deviance[use])), 1e-2, label = w)
  }
})

test_that("it equals direct integration on a small data set", {
  ref <- birt_ref("ecm")
  for (w in c("irt", "null", "latreg", "latent", "cross")) {
    d <- birt_small(w)
    p <- ref[[paste0(w, "_2pl_free")]]$values
    p[c("a", "b", "lam", "s2", "rho")] <- lapply(p[c("a", "b", "lam", "s2", "rho")], \(x) x[1:3])
    p <- Filter(\(x) length(x) > 0, p)
    far <- lapply(p, \(x) x * 1.3)
    ll <- cond_marginal_loglik(draws_of_values(cond_model(birt_model(w), d), p, far))
    expect_lt(max(abs(ll[1, ] - brute_marginal(w, d, p))), 1e-6, label = w)
    expect_lt(max(abs(ll[2, ] - brute_marginal(w, d, far))), 1e-6, label = w)
  }
})

test_that("the grid follows the draws, not the starting values", {
  set.seed(2)
  N <- 20
  d <- list(person = rep(1:N, 4), item = rep(1:4, each = N), N = N, J = 4)
  d$y <- rbinom(4 * N, 1, plogis(3 * rnorm(N)[d$person] - c(-1, 0, 0, 1)[d$item]))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    sg ~ half_normal(5)
    theta ~ normal(0, sg, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, d, inits = list(sg = 0.1))
  b <- c(-1, 0, 0.5, 1)
  ll <- cond_marginal_loglik(draws_of_values(cm, list(b = b, sg = 0.2), list(b = b, sg = 4)))
  direct <- function(sg) vapply(1:N, \(j) log(stats::integrate(\(t) stats::dnorm(t) *
    vapply(t, \(u) prod(stats::dbinom(d$y[d$person == j], 1, plogis(sg * u - b))), 1), -9, 9, rel.tol = 1e-11)$value), 1)
  expect_lt(max(abs(ll[1, ] - direct(0.2))), 1e-5)
  expect_lt(max(abs(ll[2, ] - direct(4))), 1e-5)
})

test_that("classes are summed out, and data outside the persons get their own columns", {
  set.seed(3)
  N <- 30
  d <- list(person = rep(1:N, 3), item = rep(1:3, each = N), N = N, J = 3, w = rnorm(5, 2))
  d$y <- rbinom(3 * N, 1, 0.5)
  m <- jaba.graph::jaba_model({
    p ~ dirichlet(c(1, 1))
    q ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(p, dim = N) |> enumerate()
    y ~ bernoulli(p = q[item, z[person]], observed = TRUE)
    m ~ normal(0, 5)
    w ~ normal(m, 1, observed = TRUE)
  })
  cm <- cond_model(m, d)
  v <- list(p = c(0.3, 0.7), q = matrix(c(0.2, 0.3, 0.4, 0.8, 0.7, 0.9), 3), m = 1.5)
  ll <- cond_marginal_loglik(draws_of_values(cm, v))
  Y <- matrix(d$y, N)
  L <- vapply(1:2, \(k) v$p[k] * apply(Y, 1, \(y) prod(dbinom(y, 1, v$q[, k]))), numeric(N))
  expect_equal(as.vector(ll), c(log(rowSums(L)), dnorm(d$w, 1.5, 1, log = TRUE)), tolerance = 1e-10)
  expect_equal(colnames(ll)[c(1, N + 1)], c("1", "w[1]"))
})

test_that("at the estimates it adds up to logLik() of cond_ecm(); labels name the columns", {
  d <- sim_2pl(N = 60, J = 4)
  d$person <- factor(sprintf("p%02d", d$person))
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm)
  ll <- cond_marginal_loglik(draws_of_values(cm, fit$values[c("a", "b")]))
  expect_lt(abs(sum(ll) - as.numeric(logLik(fit))), 1e-4)
  expect_equal(colnames(ll)[1:2], c("p01", "p02"))
})

test_that("a coarse grid warns, and draws are evenly spaced", {
  d <- sim_2pl(N = 40, J = 5)
  cm <- cond_model(model_2pl, d)
  v <- list(a = rep(3, 5), b = 1:5 / 5)
  fit <- draws_of_values(cm, v, v, v, v, v)
  expect_warning(cond_marginal_loglik(fit, n_nodes = 4), "not accurate")
  expect_equal(attr(cond_marginal_loglik(fit, 3), "draw"), c(1, 3, 5))
  expect_error(cond_marginal_loglik(fit, 0), "n_draws")
})

test_that("models without a mark: a message, and rows as units", {
  d <- sim_2pl(N = 20, J = 3)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  v <- list(b = c(-1, 0, 1), theta = seq(-1, 1, length.out = 20))
  expect_message(ll <- cond_marginal_loglik(draws_of_values(cond_model(m, d), v)), "marks no variable.*integrate_out")
  expect_equal(as.vector(ll), dbinom(d$y, 1, plogis(v$theta[d$person] - v$b[d$item]), log = TRUE))
})

test_that("what cannot be right stops, and says what to write", {
  d <- birt_small("cross")
  cm <- cond_model(birt_model("cross"), d)
  p <- list(a = 1:3, b = 1:3, lam = 1:3, s2 = 1:3, rho = 1:3 / 3)
  expect_error(cond_marginal_loglik(draws_of_values(cm, p)), "`v`.*monitor = c\\(.*\"v\"")
  expect_error(cond_marginal_loglik(cond_ecm(cond_model(model_2pl, sim_2pl()))), "this is an ecm")
  q <- cond_model(birt_model("cross", quantile = 0.25), d)
  expect_error(cond_marginal_loglik(draws_of_values(q, p)), "asymmetric Laplace density")
})
