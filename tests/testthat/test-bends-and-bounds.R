# Kinks, jumps, different bounds for each element, branches that are not reached. The reference values are densities
# written by hand with trapezoidal integration, or optim

bb_data <- function(N = 30, J = 6, seed = 3) {
  set.seed(seed)
  theta <- stats::rnorm(N)
  b <- seq(-1.2, 1.2, length.out = J)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(y = stats::rbinom(N * J, 1, stats::plogis(theta[person] - b[item])), person = person, item = item, N = N, J = J)
}

bb_z <- seq(-9, 9, length.out = 1801)

# Log-likelihood with one column per theta value and one row per person, with the standard normal integrated out
bb_integrate <- function(d, row_loglik, z = bb_z) {
  L <- vapply(z, \(t) drop(rowsum(row_loglik(t), d$person)) + stats::dnorm(t, log = TRUE), numeric(d$N))
  top <- apply(L, 1, max)
  sum(top + log(rowSums(exp(L - top)))) + d$N * log(z[2] - z[1])
}

bb_bern <- function(d, eta) stats::plogis(ifelse(d$y == 1, 1, -1) * eta, log.p = TRUE)

bb_rasch <- function(d, b, a = rep(1, d$J)) bb_integrate(d, \(t) bb_bern(d, a[d$item] * (t - b[d$item])), seq(-8, 8, length.out = 321))

test_that("affine_in and bends read the expression, not a few numbers", {
  expect_true(affine_in(quote(a[i] * (theta - b)), "theta"))
  expect_true(affine_in(quote(theta / a + exp(b)), "theta"))
  for (e in list(quote(min(theta, 100)), quote(pmax(theta, -50) - b), quote(theta^2), quote(a / theta), quote(theta * theta),
    quote(ifelse(theta > 30, 30, theta)), quote(abs(theta)), quote(my_fun(theta)))) {
    expect_false(affine_in(e, "theta"))
  }
  expect_true(affine_in(quote(ifelse(g == 1, theta, 2 * theta)), "theta"))
  expect_true(bends(quote(min(theta, 100)), "theta"))
  expect_true(bends(quote(theta > 1), "theta"))
  expect_false(bends(quote(exp(theta) * min(b, 1)), "theta"))
})

test_that("a predictor that bends outside the probed range is not collapsed as a straight line", {
  d <- bb_data()
  fns <- list(
    list(jaba.graph::jaba_model({
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = min(theta[person] - b[item], 1.5), observed = TRUE)
    }), \(t, b) pmin(t - b, 1.5)),
    list(jaba.graph::jaba_model({
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = ifelse(theta[person] > 1.2, 1.2, theta[person]) - b[item], observed = TRUE)
    }), \(t, b) pmin(t, 1.2) - b)
  )
  for (f in fns) {
    fit <- cond_ecm(cond_model(f[[1]], d))
    b <- fit$values$b
    expect_true(fit$converged)
    expect_equal(as.numeric(logLik(fit)), bb_integrate(d, \(t) bb_bern(d, f[[2]](t, b[d$item]))), tolerance = 1e-4)
    # The adaptive grid is not used at kinks
    expect_false(isTRUE(fit$setup$adaptive))
    expect_equal(unname(fit$n_nodes), 121)
  }
})

test_that("partial_credit() with min(theta, c) agrees with the hand integral", {
  d <- bb_data()
  set.seed(4)
  d$y <- sample(1:4, d$N * d$J, TRUE, c(1, 2, 2, 1))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    k ~ normal(0, 2, dim = 3)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(min(theta[person], 0.8) - b[item], k, observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d))
  v <- fit$values
  pcm <- function(eta) {
    S <- cbind(0, eta - v$k[1], 2 * eta - v$k[1] - v$k[2], 3 * eta - sum(v$k))
    S[cbind(seq_along(d$y), d$y)] - log(rowSums(exp(S)))
  }
  expect_equal(as.numeric(logLik(fit)), bb_integrate(d, \(t) pcm(pmin(t, 0.8) - v$b[d$item])), tolerance = 1e-4)
})

test_that("bounds with one value per element hold in every CM step", {
  d <- c(bb_data(), list(lo = c(-0.2, -1, -2, 0.2, -1, 0.6), hi = c(1, -0.14, -0.08, 1, 2, 3)))
  best <- function(f) {
    stats::optim(d$lo + 0.4 * (d$hi - d$lo), f, method = "L-BFGS-B", lower = d$lo, upper = d$hi,
      control = list(fnscale = -1, factr = 10))$par
  }
  m_normal <- jaba.graph::jaba_model({
    b ~ normal(0, 2, lower = lo, upper = hi, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  m_t <- jaba.graph::jaba_model({
    b ~ student_t(4, 0, 1, lower = lo, upper = hi, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  m_unif <- jaba.graph::jaba_model({
    b ~ uniform(lo, hi, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  inside <- \(b) all(b >= d$lo - 1e-8 & b <= d$hi + 1e-8)
  ref <- best(\(b) bb_rasch(d, b) + sum(stats::dnorm(b, 0, 2, log = TRUE)))
  # This test has meaning only if some elements stop at their own bound
  expect_gt(sum(abs(ref - d$lo) < 1e-6 | abs(ref - d$hi) < 1e-6), 0)
  for (x in list(list(m_normal, "map", ref), list(m_normal, "ml", best(\(b) bb_rasch(d, b))),
    list(m_t, "map", best(\(b) bb_rasch(d, b) + sum(stats::dt(b, 4, log = TRUE)))),
    list(m_unif, "map", best(\(b) bb_rasch(d, b))))) {
    fit <- suppressWarnings(cond_ecm(cond_model(x[[1]], d), prior = x[[2]]))
    expect_true(fit$converged)
    expect_true(inside(fit$values$b))
    expect_equal(as.vector(fit$values$b), x[[3]], tolerance = 2e-3)
  }
})

test_that("slopes and locations with a bound for each element agree with optim", {
  d <- c(bb_data(), list(a1 = c(1.4, 0.2, 0.2, 0.3, 0.2, 0.2), hi = c(1, -0.14, -0.08, 1, 2, 3)))
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, lower = a1, dim = J)
    b ~ normal(0, 2, upper = hi, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  fit <- suppressWarnings(cond_ecm(cond_model(m, d)))
  f <- \(a, b) bb_rasch(d, b, a) + sum(stats::dlnorm(a, 0, 0.5, log = TRUE)) + sum(stats::dnorm(b, 0, 2, log = TRUE))
  o <- stats::optim(c(d$a1 + 0.5, d$hi - 0.5), \(u) f(u[1:6], u[7:12]), method = "L-BFGS-B",
    lower = c(d$a1, rep(-Inf, 6)), upper = c(rep(Inf, 6), d$hi), control = list(fnscale = -1, factr = 10))
  expect_true(all(fit$values$a >= d$a1 - 1e-8) && all(fit$values$b <= d$hi + 1e-8))
  expect_equal(f(fit$values$a, fit$values$b), o$value, tolerance = 1e-5)
})

test_that("starting values lie inside the bounds for every distribution", {
  d <- bb_data()
  mk <- function(prior) {
    eval(call("jaba_model", bquote({
      b ~ .(prior)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    })), list(jaba_model = jaba.graph::jaba_model))
  }
  cases <- list(
    list(quote(lognormal(0, 0.7, upper = 0.4, dim = J)), 0, 0.4),
    list(quote(lognormal(0, 0.7, lower = -3, upper = 0.4, dim = J)), 0, 0.4),
    list(quote(gamma(2, 2, upper = 0.4, dim = J)), 0, 0.4),
    list(quote(exponential(1, upper = 0.4, dim = J)), 0, 0.4),
    list(quote(beta(2, 3, upper = 0.4, dim = J)), 0, 0.4),
    list(quote(beta(2, 3, lower = 0.8, dim = J)), 0.8, 1),
    list(quote(normal(0, 1, lower = 5, dim = J)), 5, Inf)
  )
  for (x in cases) {
    cm <- cond_model(mk(x[[1]]), d)
    expect_true(all(cm$values$b > x[[2]] & cm$values$b < x[[3]]), label = deparse1(x[[1]]))
    fit <- suppressWarnings(cond_ecm(cm))
    expect_true(all(fit$values$b >= x[[2]] - 1e-8 & fit$values$b <= x[[3]] + 1e-8), label = deparse1(x[[1]]))
  }
  g <- cond_gibbs(cond_model(mk(cases[[1]][[1]]), d), n_iter = 150, n_burn = 50)
  b <- g$draws[, grep("^b", colnames(g$draws))]
  expect_true(all(b > 0 & b < 0.4))

  expect_error(cond_model(mk(quote(lognormal(0, 0.7, upper = -1, dim = J))), d), "`b`")
  expect_error(cond_model(mk(quote(normal(0, 1, lower = 2, upper = 1, dim = J))), d), "`b`")
  expect_error(cond_model(mk(quote(normal(0, 1, lower = 0, dim = J))), d, inits = list(b = rep(-1, 6))), "`b\\[1\\]` is -1, outside its range")
  expect_error(cond_ecm(cond_model(mk(quote(normal(0, 1, lower = 0, dim = J))), d), init = list(b = rep(-1, 6))), "`b\\[1\\]`")
})

test_that("uniform() with an unknown end is refused by cond_ecm()", {
  m <- jaba.graph::jaba_model({
    s ~ half_normal(1)
    b ~ uniform(-s, s, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m, bb_data())), "uniform\\(\\).*gibbs\\(\\)")
})

test_that("the branch of ifelse() that is not taken does not enter the value or the slope", {
  d <- bb_data()
  set.seed(5)
  d$y <- sample(1:4, d$N * d$J, TRUE, c(1, 2, 2, 1))
  d$n0 <- rep(0:2, length.out = d$N * d$J)
  m <- jaba.graph::jaba_model({
    t1 ~ normal(0, 2, dim = 3)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(theta[person], ifelse(n0 > 0, t1 / n0, 0), observed = TRUE)
  })
  pcm <- function(t, t1) {
    k <- outer(1 / d$n0, t1)
    k[d$n0 == 0, ] <- 0
    S <- cbind(0, t - k[, 1], 2 * t - k[, 1] - k[, 2], 3 * t - rowSums(k))
    S[cbind(seq_along(d$y), d$y)] - log(rowSums(exp(S)))
  }
  hand <- \(t1) bb_integrate(d, \(t) pcm(t, t1), seq(-8, 8, length.out = 161))
  fit <- cond_ecm(cond_model(m, d))
  t1 <- as.vector(fit$values$t1)
  expect_true(fit$converged)
  expect_equal(as.numeric(logLik(fit)), hand(t1), tolerance = 1e-6)
  expect_lt(max(abs(ref_gradient(\(u) hand(u) + sum(stats::dnorm(u, 0, 2, log = TRUE)), t1))), 1e-2)
})

test_that("two latent variables in min() use the dense fixed grid, and points are respected or named", {
  d <- bb_data(N = 20, J = 4)
  mk <- function(p) {
    eval(call("jaba_model", bquote({
      b1 ~ normal(0, 1, dim = J)
      b2 ~ normal(0, 1, dim = J)
      t1 ~ normal(0, 1, dim = N) |> quadrature(n_points = .(p))
      t2 ~ normal(0, 1, dim = N) |> quadrature(n_points = .(p))
      y ~ bernoulli(logit = min(t1[person] - b1[item], t2[person] - b2[item]), observed = TRUE)
    })), list(jaba_model = jaba.graph::jaba_model))
  }
  z <- seq(-6, 6, length.out = 121)
  hand <- function(v) {
    L <- vapply(z, \(t2) bb_integrate_rows(d, \(t1) bb_bern(d, pmin(t1 - v$b1[d$item], t2 - v$b2[d$item])), z) +
      stats::dnorm(t2, log = TRUE), numeric(d$N))
    top <- apply(L, 1, max)
    sum(top + log(rowSums(exp(L - top))) + log(z[2] - z[1]))
  }
  bb_integrate_rows <- function(d, f, z) {
    L <- vapply(z, \(t) drop(rowsum(f(t), d$person)) + stats::dnorm(t, log = TRUE), numeric(d$N))
    top <- apply(L, 1, max)
    top + log(rowSums(exp(L - top))) + log(z[2] - z[1])
  }
  fit <- cond_ecm(cond_model(mk(NULL), d))
  expect_false(isTRUE(fit$setup$adaptive))
  expect_gte(min(fit$n_nodes), 21)
  # At a kink the error shrinks slowly with the number of nodes: with 21 nodes it is within 0.1
  expect_lt(abs(as.numeric(logLik(fit)) - hand(fit$values)), 0.1)
  at15 <- cond_ecm(cond_model(mk(15), d))
  expect_equal(unname(at15$n_nodes), c(15, 15))
  expect_message(cond_ecm(cond_model(mk(5), d)), "points = 5\\) is too few for `t1`")
  expect_error(cond_ecm(cond_model(mk(9), d), adaptive = TRUE), "min\\(\\) has kinks")
})

test_that("quadrature(n_points = ) sets the number of nodes of a smooth model", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(n_points = 33)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, bb_data())
  expect_equal(unname(cond_ecm(cm)$n_nodes), 33)
  expect_equal(unname(cond_ecm(cm, n_nodes = 25)$n_nodes), 25)
})

test_that("a jump in an integrated variable stops, a continuous ifelse() does not", {
  d <- bb_data()
  mk <- function(eta) {
    eval(call("jaba_model", bquote({
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = .(eta), observed = TRUE)
    })), list(jaba_model = jaba.graph::jaba_model))
  }
  for (e in list(quote(step(theta[person] - b[item]) - 0.4), quote((theta[person] > b[item]) - 0.4),
    quote(ifelse(theta[person] > 0, 0.5, theta[person]) - b[item]))) {
    expect_error(cond_ecm(cond_model(mk(e), d)), "jumps at some value of `theta`.*gibbs\\(\\)")
  }
  # Pieces that join are only a kink, also when written in another form
  joins <- \(e) !jaba.rcpp:::jumps(cond_model(mk(quote(theta[person] - b[item])), d), e, "theta")
  for (e in expression(ifelse(theta[person] > 1.2, 1.2, theta[person]), ifelse(b[item] <= theta[person], theta[person] - b[item], 0),
    ifelse(2 * theta[person] < 3, 5 * theta[person] - 1, 6.5), pmax(theta[person], 0), ifelse(b[item] > 0, theta[person], 0))) {
    expect_true(joins(e), label = deparse1(e))
  }
  for (e in expression(ifelse(theta[person] > 1.2, 1.3, theta[person]), ifelse(theta[person] > 0, b[item], 0), step(theta[person]),
    ifelse(theta[person] == 1, 1, theta[person]), exp(ifelse(theta[person] > 1, theta[person]^2, theta[person] + 1)))) {
    expect_false(joins(e), label = deparse1(e))
  }
  # When both dimensions move together the difference does not change, so they must be moved one at a time
  m2 <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ multi_normal(m0, cov = S0, dim = N) |> quadrature()
    y ~ bernoulli(logit = 0.8 * (theta[person, 1] > theta[person, 2]) - b[item], observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m2, c(d, list(m0 = c(0, 0), S0 = diag(2))))), "jumps at some value of `theta`")
  fit <- cond_ecm(cond_model(mk(quote(ifelse(theta[person] > b[item], theta[person] - b[item], 0) - 0.4)), d))
  b <- fit$values$b
  expect_equal(as.numeric(logLik(fit)), bb_integrate(d, \(t) bb_bern(d, pmax(t - b[d$item], 0) - 0.4)), tolerance = 1e-4)
})

test_that("a truncated latent variable stops with a reason, and the suggested form is right", {
  d <- bb_data()
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, lower = -1, upper = 1.5, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m, d)), "`theta`.*lower and upper.*gibbs\\(\\).*qnorm")
  m2 <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    z ~ normal(0, 1, dim = N) |> quadrature()
    theta <- 0 + 1 * qnorm(pnorm(-1) + (pnorm(1.5) - pnorm(-1)) * pnorm(z))
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m2, d))
  b <- fit$values$b
  z <- seq(-1, 1.5, length.out = 2001)
  L <- vapply(z, \(t) drop(rowsum(bb_bern(d, t - b[d$item]), d$person)) + stats::dnorm(t, log = TRUE), numeric(d$N))
  w <- c(0.5, rep(1, 1999), 0.5) * (z[2] - z[1])
  hand <- sum(log(exp(L) %*% w)) - d$N * log(stats::pnorm(1.5) - stats::pnorm(-1))
  expect_equal(as.numeric(logLik(fit)), hand, tolerance = 1e-5)
})

test_that("cutpoints written as k[item, ] - theta give the same fit as ordered_logistic(theta, k)", {
  d <- bb_data()
  d$y <- 1L + d$y + (seq_along(d$y) %% 5 == 0)
  m1 <- jaba.graph::jaba_model({
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(0, k[item, ] - theta[person], observed = TRUE)
  })
  m2 <- jaba.graph::jaba_model({
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(theta[person], k[item, ], observed = TRUE)
  })
  f1 <- cond_ecm(cond_model(m1, d))
  k <- f1$values$k
  hand <- bb_integrate(d, \(t) {
    p <- cbind(0, stats::plogis(k[d$item, ] - t), 1)
    log(p[cbind(seq_along(d$y), d$y + 1L)] - p[cbind(seq_along(d$y), d$y)])
  })
  expect_equal(as.numeric(logLik(f1)), hand, tolerance = 1e-5)
  expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(cond_ecm(cond_model(m2, d)))), tolerance = 1e-5)
})

test_that("ordered() variables start increasing inside the bounds of each element", {
  d <- bb_data()
  d$y <- 1L + d$y + (seq_along(d$y) %% 5 == 0)
  d$hi <- c(-0.5, 3)
  mk <- function(lo) {
    eval(call("jaba_model", bquote({
      k ~ normal(0, 2, lower = lo, upper = hi, dim = 2) |> ordered()
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ ordered_logistic(theta[person], k, observed = TRUE)
    })), list(jaba_model = jaba.graph::jaba_model))
  }
  cm <- cond_model(mk(), c(d, list(lo = c(-4, 1))))
  expect_true(all(cm$values$k > c(-4, 1) & cm$values$k < d$hi))
  expect_error(cond_model(mk(), utils::modifyList(d, list(lo = c(2, -4), hi = c(3, 1)))), "no increasing values of `k`")
})

test_that("the default start of a correlation lies inside its range", {
  set.seed(2)
  N <- 200
  z <- matrix(rnorm(2 * N), N) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
  p <- expand.grid(person = 1:N, item = 1:4)
  dm <- c(1, 1, 2, 2)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    r ~ uniform(-1, 1)
    t1 ~ normal(0, 1, dim = N) |> quadrature()
    t2 ~ normal(r * t1, sqrt(1 - r^2), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * ((dm[item] == 1) * t1[person] + (dm[item] == 2) * t2[person]), observed = TRUE)
  }), list(N = N, J = 4, person = p$person, item = p$item, dm = dm,
    y = rbinom(nrow(p), 1, plogis(c(4, 1, 1, 4)[p$item] * z[cbind(p$person, dm[p$item])]))))
  expect_lt(abs(cond_start(cm)$r), 1)
  fit <- cond_ecm(cm)
  expect_true(fit$converged)
  # Starting from 0 leads to the same place
  same <- cond_ecm(cm, init = cm$values)
  expect_equal(fit$values$r, same$values$r, tolerance = 1e-3)
  expect_equal(utils::tail(fit$objective, 1), utils::tail(same$objective, 1), tolerance = 1e-6)
})
