# Against integration written here
set.seed(1)
N <- 40
J <- 4
pd <- c(list(N = N, J = J, al = c(1, 1), x = rnorm(N), cp = c(-.5, .5)), as.list(expand.grid(person = 1:N, item = 1:J)))
local({
  th <- rnorm(N)
  pd$y <<- rbinom(N * J, 1, plogis(th[pd$person] - c(-1, 0, .5, 1)[pd$item]))
  pd$g <<- 1 + rbinom(N * J, 2, plogis(th[pd$person]))
  pd$t <<- rnorm(N * J, 1 - th[pd$person], .5)
})
quiet <- \(e) suppressWarnings(suppressMessages(e))

test_that("predict() after ecm() is the average over the posterior of the person", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    lt ~ normal(0, 3, dim = J)
    be ~ normal(0, 1)
    s ~ gamma(2, 2)
    se ~ half_normal(1)
    rho ~ normal(0, 1)
    u ~ normal(0, 1, dim = N)
    v ~ normal(0, s, dim = N)
    theta <- be * x + u
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    t ~ normal(lt[item] - rho * u[person] - v[person], se, observed = TRUE)
    g ~ ordered_logistic(theta[person], cp, observed = TRUE)
  })
  how <- list(u = jaba.graph::quadrature(21), v = jaba.graph::quadrature(21))
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, pd) |> jaba.graph::integrate_out(u, v), ecm(integral = how)))
  V <- f$values
  z <- expand.grid(u = seq(-6, 6, .08), v = seq(-6, 6, .08) * V$s)
  i <- 12
  eta <- V$be * pd$x[i] + z$u
  category <- \(c) plogis(c(-Inf, pd$cp, Inf)[c + 1] - eta) - plogis(c(-Inf, pd$cp, Inf)[c] - eta)
  lp <- dnorm(z$u, log = TRUE) + dnorm(z$v, 0, V$s, log = TRUE)
  for (k in which(pd$person == i)) {
    j <- pd$item[k]
    lp <- lp + dbinom(pd$y[k], 1, plogis(eta - V$b[j]), log = TRUE) + dnorm(pd$t[k], V$lt[j] - V$rho * z$u - z$v, V$se, log = TRUE) + log(category(pd$g[k]))
  }
  w <- exp(lp - max(lp)) / sum(exp(lp - max(lp)))
  k <- which(pd$person == i & pd$item == 3)
  p <- predict(f)
  expect_equal(p$y[k], sum(w * plogis(eta - V$b[3])), tolerance = 1e-6)
  expect_equal(p$t[k], sum(w * (V$lt[3] - V$rho * z$u - z$v)), tolerance = 1e-6)
  expect_equal(p$g[k], sum(w * (category(1) + 2 * category(2) + 3 * category(3))), tolerance = 1e-6)
  score <- predict(f, type = "theta")
  expect_equal(score$mean[i], sum(w * eta), tolerance = 1e-6)
  expect_equal(score$sd[i], sqrt(sum(w * eta^2) - sum(w * eta)^2), tolerance = 1e-5)
  expect_true(all(is.na(predict(f, type = "b")$sd)))
})

test_that("predict() takes new rows of known persons, and stops for new persons", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, pd) |> jaba.graph::integrate_out(theta), ecm()))
  p <- predict(f)
  expect_equal(predict(f, list(person = c(3, 7), item = c(4, 2))), p[c(3 + 3 * N, 7 + N)])
  expect_error(predict(f, list(person = 999, item = 1)), "which is not in the fit", fixed = TRUE)
  expect_error(predict(f, list(person = 999, item = 1, y = 1)), "would ignore them", fixed = TRUE)
  expect_error(predict(f, list(person = 1)), "has no column `item`", fixed = TRUE)
  # Reliability: the proportion of the variance that is taken up by the variance of the posterior means
  s <- predict(f, type = "theta")
  expect_equal(unname(suppressMessages(jaba.graph::reliability(f))), var(s$mean) / (var(s$mean) + mean(s$sd^2)), tolerance = 1e-10)
  draws <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, pd), gibbs(draws = 1500, warmup = 300, chains = 2)))
  expect_equal(predict(draws, type = "theta")$mean, predict(f, type = "theta")$mean, tolerance = .1)
  expect_equal(suppressMessages(jaba.graph::reliability(draws, by = "person")), suppressMessages(jaba.graph::reliability(f)), tolerance = .1)
  expect_error(jaba.graph::reliability(draws), "cannot tell which index is the person: nothing was integrated out", fixed = TRUE)
  new <- suppressMessages(simulate(draws, nsim = 2, seed = 1))
  expect_length(new[[2]]$y, N * J)
})

test_that("a class gets probabilities", {
  m <- jaba.graph::jaba_model({
    p ~ dirichlet(al)
    pi ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(p, dim = N)
    y ~ bernoulli(pi[item, z[person]], observed = TRUE)
  })
  start <- list(pi = cbind(rep(.3, J), rep(.7, J)))
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, pd) |> jaba.graph::integrate_out(z), ecm(init = start)))
  q <- as.matrix(predict(f, type = "z"))
  expect_equal(unname(q), unname(f$posterior), tolerance = 1e-12)
  by_hand <- rowSums(q[pd$person, ] * f$values$pi[pd$item, ])
  expect_equal(predict(f), unname(by_hand), tolerance = 1e-12)
})

test_that("a variable with several values per person has a reliability for each", {
  d <- pd
  d$dim <- ifelse(d$item <= 2, 1L, 2L)
  d$O <- diag(2)
  d$m0 <- c(0, 0)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = c(N, 2))
    t ~ normal(theta[person, dim] - b[item], .5, observed = TRUE)
  })
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d) |> jaba.graph::integrate_out(theta), ecm()))
  expect_error(jaba.graph::reliability(f), "`theta` was integrated out over several indexes", fixed = TRUE)
  r <- suppressMessages(jaba.graph::reliability(f, by = "person"))
  s <- predict(f, type = "theta")
  one <- \(i) var(s$mean[i]) / (var(s$mean[i]) + mean(s$sd[i]^2))
  expect_equal(unname(r), c(one(1:N), one(N + 1:N)))
  expect_identical(names(r), c("theta[1]", "theta[2]"))
  # Posterior of each person: two normal items, prior N(0, 1)
  y <- rowSums(matrix(d$t + f$values$b[d$item], N)[, 1:2])
  expect_equal(s$mean[1:N], y / .25 / (1 + 2 / .25), tolerance = 1e-6)
  expect_equal(s$sd[1:N], rep(sqrt(1 / 9), N), tolerance = 1e-6)
  expect_equal(predict(f), s$mean[d$person + N * (d$dim - 1)] - f$values$b[d$item], tolerance = 1e-10)
})
