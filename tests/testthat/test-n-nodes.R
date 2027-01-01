# Ways to write n_nodes, and only 3 nodes for the variable that is normal given the other latent variables

speed_model <- jaba.graph::jaba_model({
  b ~ normal(0, 1, dim = J)
  lam ~ normal(3, 2, dim = J)
  s2 ~ inv_gamma(2, 0.5, dim = J)
  cc ~ normal(0, 1)
  v ~ inv_gamma(2, 0.5)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  zeta ~ normal(cc * theta, sqrt(v), dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  lt ~ normal(lam[item] - zeta[person], sqrt(s2[item]), observed = TRUE)
})
speed_data <- function(N = 80, J = 4) {
  set.seed(6)
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  th <- rnorm(N)
  z <- 0.5 * th + rnorm(N, 0, 0.6)
  list(y = rbinom(N * J, 1, plogis(th[person] - c(-1, 0, 0.5, 1)[item])), lt = rnorm(N * J, 3 - z[person], 0.5),
    person = person, item = item, N = N, J = J)
}
# Speed is first integrated out in closed form (given ability it is multivariate normal), ability uses 61 points
speed_loglik <- function(d, p) {
  gh <- ref_gh(61)
  Y <- matrix(d$y, d$N)
  Z <- matrix(d$lt, d$N)
  R <- chol(diag(p$s2) + p$v)
  L <- sapply(gh$x, \(t) {
    q <- plogis(t - p$b)
    e <- backsolve(R, t(Z) - (p$lam - p$cc * t), transpose = TRUE)
    drop(Y %*% log(q) + (1 - Y) %*% log1p(-q)) - colSums(e^2) / 2 - sum(log(diag(R))) - d$J * log(2 * pi) / 2
  })
  ref_log_marginal(L, gh$w)
}

test_that("speed given ability is normal: 3 nodes give the exact integral", {
  d <- speed_data()
  cm <- cond_model(speed_model, d)
  f <- cond_ecm(cm, prior = "ml")
  expect_equal(f$n_nodes[["zeta"]], 3)
  expect_equal(utils::tail(f$objective, 1), speed_loglik(d, f$values), tolerance = 1e-5)
  g <- cond_ecm(cm, prior = "ml", n_nodes = 21)
  expect_equal(g$n_nodes, c(theta = 21L, zeta = 21L))
  expect_equal(utils::tail(g$objective, 1), utils::tail(f$objective, 1), tolerance = 1e-5)
  expect_equal(g$values$cc, f$values$cc, tolerance = 1e-3)
})

test_that("n_nodes takes one number per variable, by name", {
  cm <- cond_model(speed_model, speed_data(N = 30))
  f <- cond_ecm(cm, n_nodes = c(zeta = 3, theta = 15), max_iter = 3)
  expect_equal(f$n_nodes[c("theta", "zeta")], c(theta = 15L, zeta = 3L))
  expect_error(cond_ecm(cm, n_nodes = c(speed = 3)), "`n_nodes` names `speed`. The quadrature\\(\\) variables are `theta`, `zeta`")
  expect_error(cond_ecm(cm, n_nodes = c(21, 3)), "2 numbers without names")
  expect_error(cond_ecm(cm, n_nodes = 2.5), "whole number")
  one <- cond_model(jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    y ~ normal(mu, 1, observed = TRUE)
  }), list(y = c(0.2, 0.4)))
  expect_error(cond_ecm(one, n_nodes = c(theta = 21)), "no quadrature\\(\\) variable")
})
