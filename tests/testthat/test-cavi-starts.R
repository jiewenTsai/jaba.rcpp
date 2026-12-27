# Starting values, nodes and predictors that once gave a wrong solution without a message

jm <- jaba.ir::jaba_model
quiet <- function(e) suppressWarnings(suppressMessages(e))
mixture <- jm({
  w ~ dirichlet(al)
  mu ~ normal(m0, s0, dim = C)
  s2 ~ inv_gamma(2, b0, dim = C)
  z ~ categorical(w, dim = N) |> enumerate()
  y ~ normal(mu[z], sqrt(s2[z]), observed = TRUE)
})

test_that("mixtures of normals: the default start finds the classes, wherever the data are", {
  for (k in 1:3) {
    set.seed(k)
    z <- sample(3, 300, TRUE, c(.5, .3, .2))
    cm <- cond_model(mixture, list(N = 300, C = 3, al = rep(1, 3), m0 = 0, s0 = 10, b0 = 1, y = rnorm(300, c(0, 5, 10)[z], 1)))
    fit <- expect_silent(cond_cavi(cm))
    expect_true(fit$converged)
    expect_equal(sort(fit$means$mu), c(0, 5, 10), tolerance = 0.05)
    expect_gt(fit$value, cond_cavi(cm, init = list(z = z))$value - 1e-5)
  }
  for (off in c(20, 500)) {
    set.seed(1)
    z <- 1 + rbinom(300, 1, .4)
    cm <- cond_model(mixture, list(N = 300, C = 2, al = c(1, 1), m0 = 0, s0 = 2 * off, b0 = 1, y = off + rnorm(300, c(0, 5)[z], 1)))
    expect_equal(cond_cavi(cm)$value, cond_cavi(cm, init = list(z = z))$value, tolerance = 1e-8)
  }
})

test_that("the result does not depend on the unit of the data", {
  set.seed(5)
  z <- 1 + rbinom(100, 1, .4)
  y <- rnorm(100, c(5, 8)[z], c(1, .6)[z])
  bound <- function(unit, init) {
    cm <- cond_model(mixture, list(N = 100, C = 2, al = c(2, 2), m0 = 6 * unit, s0 = 5 * unit, b0 = unit^2, y = unit * y))
    fit <- expect_silent(cond_cavi(cm, init = init))
    c(fit$value + 100 * log(unit), fit$means$mu / unit)
  }
  ref <- bound(1, NULL)
  expect_equal(ref[1], -190.2712, tolerance = 1e-6)
  for (unit in c(0.001, 0.01, 0.03, 1000)) {
    expect_equal(bound(unit, NULL), ref, tolerance = 1e-5)
    expect_equal(bound(unit, list(mu = c(5, 8) * unit, s2 = c(1, .36) * unit^2, w = c(.6, .4))), ref, tolerance = 1e-5)
  }
})

test_that("weak classes: the default start reaches the best of many random starts", {
  set.seed(1001)
  z <- sample(2, 150, TRUE, 2:1)
  d <- list(N = 150, J = 6, K = 2, person = rep(1:150, 6), item = rep(1:6, each = 150))
  P <- matrix(plogis(rnorm(12, 0, .8)), 6)
  d$y <- rbinom(900, 1, P[cbind(d$item, z[d$person])])
  cm <- cond_model(jm({
    pi ~ dirichlet(rep(1, K))
    p ~ beta(1, 1, dim = c(J, K))
    z ~ categorical(pi, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  }), d)
  fit <- quiet(cond_cavi(cm))
  set.seed(1)
  best <- max(vapply(1:20, \(i) {
    q <- runif(1)
    quiet(cond_cavi(cm, init = list(pi = c(q, 1 - q), p = matrix(runif(12, .1, .9), 6))))$value
  }, 0))
  expect_gt(fit$value, best - 1e-4)
  # the check now uses starts that differ
  bad <- quiet(cond_cavi(cm, init = list(pi = c(.5, .5), p = matrix(.5 + .01 * cos(1:12), 6)), max_iter = 1000))
  if (bad$value < fit$value - 0.1) expect_false(attr(cond_check_cavi(bad, n_start = 20, seed = 1), "passed"))
  expect_true(attr(cond_check_cavi(fit, n_start = 5, seed = 1), "passed"))
})

test_that("factor and 2PL models with a separate q for the persons do not stop at zero loadings", {
  set.seed(1)
  N <- 150
  J <- 6
  d <- list(N = N, J = J, p = rep(1:N, J), i = rep(1:J, each = N))
  th <- rnorm(N)
  la <- c(.9, -.6, .8, -.7, .5, 1.1)
  marked <- jm({
    nu ~ normal(0, 5, dim = J)
    la ~ normal(0, 1, dim = J)
    s2 ~ inv_gamma(1, .1, dim = J)
    th ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(nu[i] + la[i] * th[p], sqrt(s2[i]), observed = TRUE)
  })
  plain <- jm({
    nu ~ normal(0, 5, dim = J)
    la ~ normal(0, 1, dim = J)
    s2 ~ inv_gamma(1, .1, dim = J)
    th ~ normal(0, 1, dim = N)
    y ~ normal(nu[i] + la[i] * th[p], sqrt(s2[i]), observed = TRUE)
  })
  for (sign in list(abs, identity)) {
    d$y <- sign(la)[d$i] * th[d$p] + rnorm(N * J, 0, .6)
    cm <- cond_model(plain, d)
    good <- cond_cavi(cm, init = list(la = sign(la), th = th))
    expect_gt(min(abs(good$means$la)), 0.3)
    for (fit in list(cond_cavi(cm), cond_cavi(cond_model(marked, d), collapse = FALSE), cond_cavi(cm, init = list(la = sign(la))), cond_cavi(cm, init = cm$values))) {
      expect_equal(fit$value, good$value, tolerance = 1e-7)
    }
  }
  d$y <- rbinom(N * J, 1, plogis(1.5 * abs(la)[d$i] * th[d$p]))
  cm <- cond_model(jm({
    a ~ normal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    th ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[i] * th[p] - b[i], observed = TRUE)
  }), d)
  fit <- cond_cavi(cm)
  expect_equal(fit$value, cond_cavi(cm, init = list(a = abs(la), th = th))$value, tolerance = 1e-7)
  expect_gt(min(abs(fit$means$a)), 0.3)
})

test_that("a slope that depends on a covariate starts from the values of the model, in cond_ecm() too", {
  set.seed(12)
  d <- list(N = 80, J = 6, person = rep(1:80, each = 6), item = rep(1:6, 80))
  th <- rnorm(80)
  d$x <- rnorm(80)
  d$y <- rbinom(480, 1, plogis(1.2 * th[d$person] - seq(-1, 1, length.out = 6)[d$item]))
  cm <- cond_model(jm({
    a ~ normal(1, 1)
    dd ~ normal(0, 1)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = (a + dd * x[person]) * theta[person] - b[item], observed = TRUE)
  }), d)
  fit <- expect_silent(cond_cavi(cm))
  expect_equal(fit$value, -321.8684, tolerance = 1e-6)
  expect_equal(unname(coef(fit)[1:2]), c(1.1033, 0.0552), tolerance = 1e-3)
  ecm <- expect_silent(cond_ecm(cm))
  expect_equal(as.numeric(logLik(ecm)), as.numeric(logLik(cond_ecm(cm, init = list(a = 1, dd = 0.05)))), tolerance = 1e-5)
})

test_that("spike and slab: the best class of every element, whatever the seed of cond_model()", {
  model <- jm({
    gam ~ bernoulli(0.5, dim = J)
    lam ~ normal(0, sqrt(gam * 1 + (1 - gam) * v0), dim = J)
    y ~ normal(lam[g], 1, observed = TRUE)
  })
  # one element: the bound for each class it can settle in, by hand
  element <- function(y, v0, slab) {
    p <- if (slab) c(0.01, 0.99) else c(0.99, 0.01)
    for (i in 1:500) {
      V <- 1 / (length(y) + p[1] / v0 + p[2])
      M <- V * sum(y)
      l <- c(-0.5 * log(v0) - (M^2 + V) / 2 / v0, -(M^2 + V) / 2)
      p <- exp(l - max(l))
      p <- p / sum(p)
    }
    sum(dnorm(y, M, 1, log = TRUE)) - length(y) * V / 2 + sum(p * (l - 0.5 * log(2 * pi) + log(0.5))) -
      sum(ifelse(p > 0, p * log(p), 0)) + 0.5 * log(2 * pi * exp(1) * V)
  }
  for (k in 1:4) {
    set.seed(k)
    v0 <- c(1e-3, 1e-5)[1 + k %% 2]
    g <- rep(1:8, each = 15)
    y <- rnorm(120, ifelse(runif(8) < .5, 0, rnorm(8))[g])
    cm <- cond_model(model, list(J = 8, g = g, y = y, v0 = v0))
    fit <- cond_cavi(cm)
    best <- sum(vapply(1:8, \(j) max(element(y[g == j], v0, TRUE), element(y[g == j], v0, FALSE)), 0))
    expect_equal(fit$value, best, tolerance = 1e-6)
    expect_equal(cond_cavi(cm, init = fit$start)$value, best, tolerance = 1e-6)
  }
})

test_that("the starting values in the fit lead to the same solution", {
  set.seed(4)
  z <- sample(3, 200, TRUE)
  cm <- cond_model(mixture, list(N = 200, C = 3, al = rep(1, 3), m0 = 0, s0 = 10, b0 = 1, y = rnorm(200, c(-4, 0, 6)[z], 1)))
  fit <- cond_cavi(cm)
  again <- cond_cavi(cm, init = fit$start)
  expect_equal(again$means, fit$means, tolerance = 1e-4)
  expect_named(fit$start_sd, "mu")
  expect_length(fit$start_sd$mu, 3)
})

test_that("ifelse() without a parameter in the condition, and linear functions", {
  set.seed(3)
  N <- 60
  J <- 6
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), g = rep(1:2, length.out = N * J), x = rnorm(N * J))
  th <- rnorm(N)
  z <- rep(1:2, length.out = N)
  d$y <- 0.5 + (d$g == 2) + rnorm(N * J)
  d$u <- rbinom(N * J, 1, plogis(th[d$person] - c(-1, -.5, 0, 0, .5, 1)[d$item]))
  d$uz <- rbinom(N * J, 1, plogis(c(-1.5, 1.5)[z[d$person]] * rep(c(1, -1), 3)[d$item]))
  same <- function(one, two, ...) {
    f <- lapply(list(one, two), \(m) cond_cavi(cond_model(m, d), ...))
    expect_equal(f[[1]]$value, f[[2]]$value, tolerance = 1e-8)
    expect_equal(unname(coef(f[[1]])), unname(coef(f[[2]])), tolerance = 1e-5)
  }
  same(
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); s ~ half_t(3, 1); y ~ normal(b0 + ifelse(g == 2, b1, 0), s, observed = TRUE) }),
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); s ~ half_t(3, 1); y ~ normal(b0 + (g == 2) * b1, s, observed = TRUE) }))
  same(
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); u ~ bernoulli(logit = ifelse(g == 2, b1, b0), observed = TRUE) }),
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); u ~ bernoulli(logit = (g == 2) * b1 + (g == 1) * b0, observed = TRUE) }))
  same(
    jm({ b ~ normal(0, 3, dim = 2); s ~ half_t(3, 1); y ~ normal(ifelse(g == 2, b[1], b[2]) + x^1, s, observed = TRUE) }),
    jm({ b ~ normal(0, 3, dim = 2); s ~ half_t(3, 1); y ~ normal(b[3 - g] + x, s, observed = TRUE) }))
  same(
    jm({ p ~ beta(1, 1, dim = 2); u ~ bernoulli(p = 1 * p[g], observed = TRUE) }),
    jm({ p ~ beta(1, 1, dim = 2); u ~ bernoulli(p = p[g], observed = TRUE) }))
  same(
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); y ~ normal(b0^1 + b1 * x, 1, observed = TRUE) }),
    jm({ b0 ~ normal(0, 3); b1 ~ normal(0, 3); y ~ normal(b0 + b1 * x, 1, observed = TRUE) }))
  for (co in c(TRUE, FALSE)) {
    same(collapse = co,
      jm({ a ~ normal(1, 1, dim = J); b ~ normal(0, 2, dim = J); theta ~ normal(0, 1, dim = N) |> quadrature()
        u ~ bernoulli(logit = ifelse(item <= 3, 1, a[item]) * theta[person] - b[item], observed = TRUE) }),
      jm({ a ~ normal(1, 1, dim = J); b ~ normal(0, 2, dim = J); theta ~ normal(0, 1, dim = N) |> quadrature()
        u ~ bernoulli(logit = ((item <= 3) + (item > 3) * a[item]) * theta[person] - b[item], observed = TRUE) }))
    same(collapse = co,
      jm({ b1 ~ normal(0, 2, dim = J); b2 ~ normal(0, 2, dim = J); w ~ dirichlet(c(1, 1)); z ~ categorical(w, dim = N) |> enumerate()
        uz ~ bernoulli(logit = ifelse(z[person] == 1, b1[item], b2[item]), observed = TRUE) }),
      jm({ b1 ~ normal(0, 2, dim = J); b2 ~ normal(0, 2, dim = J); w ~ dirichlet(c(1, 1)); z ~ categorical(w, dim = N) |> enumerate()
        uz ~ bernoulli(logit = (z[person] == 1) * b1[item] + (z[person] == 2) * b2[item], observed = TRUE) }))
    same(collapse = co,
      jm({ b ~ normal(0, 2, dim = J); f ~ normal(0, 1, dim = N) |> quadrature(); q ~ normal(0, 1, dim = N) |> quadrature()
        u ~ bernoulli(logit = ifelse(item <= 3, f[person], q[person]) - b[item], observed = TRUE) }),
      jm({ b ~ normal(0, 2, dim = J); f ~ normal(0, 1, dim = N) |> quadrature(); q ~ normal(0, 1, dim = N) |> quadrature()
        u ~ bernoulli(logit = (item <= 3) * f[person] + (item > 3) * q[person] - b[item], observed = TRUE) }))
  }
  expect_error(cond_cavi(cond_model(jm({ b0 ~ normal(0, 3); y ~ normal(ifelse(b0 < 50, b0, 1), 1, observed = TRUE) }), d)), "sums of products")
  expect_error(cond_cavi(cond_model(jm({ b ~ normal(0, 3, dim = 2); y ~ normal(b[1] + b[2] * x, 1, observed = TRUE) }), d)), "b0 \\+ b1 \\* x")
})

test_that("persons whose distribution has two humps, and a single person or row", {
  marginal <- function(f) sum(log(vapply(f, \(g) integrate(g, -9, 0, rel.tol = 1e-10)$value + integrate(g, 0, 9, rel.tol = 1e-10)$value, 0)))
  y <- matrix(c(4.2, 3.6, 0.1, -0.4, 9, 8.1, 1.2, 1), 2)
  d <- list(N = 4, person = as.vector(col(y)), y = as.vector(y))
  square <- jm({
    cc ~ normal(1, 1) |> fix(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(cc * theta[person]^2, 0.5, observed = TRUE)
  })
  fit <- quiet(cond_cavi(cond_model(square, d)))
  each <- lapply(1:4, \(i) \(t) vapply(t, \(t) prod(dnorm(y[, i], t^2, 0.5)) * dnorm(t), 0))
  expect_equal(fit$value, marginal(each), tolerance = 1e-7)
  expect_lt(max(abs(fit$eap)), 1e-8)
  expect_gt(fit$psd[3], 2.5)
  # few nodes: as many as are needed
  expect_equal(quiet(cond_cavi(cond_model(square, d), n_nodes = 5))$value, fit$value, tolerance = 1e-7)
  one <- list(N = 1, person = as.array(1L), y = as.array(4.2))
  expect_equal(quiet(cond_cavi(cond_model(square, one)))$value, log(2 * integrate(\(t) dnorm(4.2, t^2, 0.5) * dnorm(t), 0, 9, rel.tol = 1e-10)$value), tolerance = 1e-7)
  # two variables, one of them squared
  two <- jm({
    cc ~ normal(1, 1) |> fix(1)
    a ~ normal(0, 1, dim = N) |> quadrature()
    b ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(cc * a[person]^2 + b[person], 0.5, observed = TRUE)
  })
  each <- lapply(1:4, \(i) \(t) vapply(t, \(t) {
    r <- y[, i] - t^2
    exp(-0.5 * (sum(r^2) / 0.25 - sum(r)^2 / 0.25^2 / (1 + 2 / 0.25))) / (2 * pi * 0.25) / sqrt(1 + 2 / 0.25) * dnorm(t)
  }, 0))
  expect_equal(quiet(cond_cavi(cond_model(two, d)))$value, marginal(each), tolerance = 1e-6)
  # one person and one row
  probit <- cond_model(jm({
    b ~ normal(0, 1) |> fix(0.5)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = theta[person] - b, observed = TRUE)
  }), list(N = 1, person = as.array(1L), y = as.array(1)))
  expect_equal(quiet(cond_cavi(probit))$value, pnorm(-0.5 / sqrt(2), log.p = TRUE), tolerance = 1e-7)
})

test_that("a truncated normal far in the tail keeps its digits", {
  b <- list(lower = c(0, 0, -Inf), upper = c(Inf, Inf, 2), free = rep(TRUE, 3))
  q <- cavi_q_normal(c(-40, -1100, 2 + 1100), c(1, 1, 1), b)
  # 1 / a - 2 / a^3, and 1 / a^2 - 6 / a^4, with the next terms below 1e-5
  expect_equal(q$mean, c(1 / 40 - 2 / 40^3 + 10 / 40^5, 1 / 1100, 2 - 1 / 1100), tolerance = 1e-6)
  expect_equal(q$sd, c(sqrt(1 / 40^2 - 6 / 40^4 + 50 / 40^6), 1 / 1100, 1 / 1100), tolerance = 1e-5)
  # the two formulas agree where they meet
  near <- \(m) unlist(cavi_q_normal(-m, 1, list(lower = 0, upper = Inf, free = TRUE))[c("mean", "sd", "entropy")])
  expect_equal(near(30 - 1e-9), near(30 + 1e-9), tolerance = 1e-7)
})

test_that("arguments, values that cannot happen, and methods that do not exist are explained", {
  set.seed(5)
  d <- list(N = 50, J = 4, person = rep(1:50, 4), item = rep(1:4, each = 50))
  d$y <- rbinom(200, 1, .5)
  rasch <- jm({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(rasch, d)
  for (x in list(NA, c(1, 2), NULL, "a", -1)) expect_error(cond_cavi(cm, lr_se = TRUE, lr_max_dim = x), "`lr_max_dim` must be one number")
  for (x in list(NA, 1, "a")) expect_error(cond_cavi(cm, lr_se = x), "`lr_se` must be TRUE or FALSE")
  expect_error(cond_cavi(cm, max_iter = 2.5), "whole number")
  expect_message(cond_cavi(cm, collapse = FALSE, n_nodes = 9), "`n_nodes` has no effect")
  fit <- cond_cavi(cm)
  expect_error(logLik(fit), "lower bound")
  expect_error(AIC(fit), "lower bound")
  expect_error(plot(fit), "fit\\$elbo", fixed = FALSE)
  expect_message(cond_scores(fit, "wle"), "posterior means")

  held <- quiet(cond_cavi(cond_model(jm({
    b ~ normal(0, 1) |> fix(0.5)
    th ~ normal(0, 1, dim = 3) |> quadrature()
    y ~ normal(b + th, 1, observed = TRUE)
  }), list(y = c(1, 2, 3)))))
  expect_true(all(is.na(vcov(held, method = "lr"))))
  expect_true(all(is.na(confint(held, method = "lr"))) && all(is.na(confint(held))))

  p <- jm({
    p ~ beta(1, 1, dim = 2) |> fix(f)
    y ~ bernoulli(p = p[g], observed = TRUE)
  })
  expect_error(quiet(cond_cavi(cond_model(p, list(f = c(0, NA), g = rep(1:2, 10), y = rep(1, 20))))), "cannot happen")
  ok <- quiet(cond_cavi(cond_model(p, list(f = c(0, NA), g = rep(1:2, 10), y = rep(0:1, 10)))))
  expect_equal(ok$value, lbeta(11, 1) - lbeta(1, 1), tolerance = 1e-8)
})
