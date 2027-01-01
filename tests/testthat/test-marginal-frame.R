# The marginal posterior of the parameters with its gradient and curvature (R/marginal_frame.R)

frame_of <- function(fit) {
  setup <- fit$collapse$setup %||% fit$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
}

test_that("the curvature from Louis's identity equals the differenced gradient", {
  for (case in list(list(model_2pl, sim_2pl(N = 300, J = 4, seed = 5)), list(model_pcm, sim_poly(N = 300, J = 4, K = 3, type = "pcm")))) {
    fit <- cond_ecm(cond_model(case[[1]], case[[2]]), prior = "map")
    setup <- fit$collapse$setup %||% fit$setup
    # The formula of Louis is for nodes that do not move: they stay where they were at the end of the fit
    setup$adaptive <- FALSE
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$values
    m <- marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
    fast <- marginal_hessian_louis(m, m$u0)
    expect_false(is.null(fast))
    dense <- marginal_hessian_dense(m, m$u0)
    expect_lt(max(abs(fast - dense)) / max(abs(dense)), 1e-3)
  }
})

test_that("the gradient from the EM identity is the gradient of the marginal posterior", {
  d <- sim_2pl(N = 300, J = 4, seed = 5)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map")
  setup <- fit$collapse$setup %||% fit$setup
  ccm <- fit$collapse$cm %||% fit$cm
  plan <- fit$collapse$plan %||% fit$plan
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(ccm, setup, plan[setup$params], fit$values)
  set.seed(1)
  u <- m$u0 + stats::rnorm(m$p, 0, 0.1)
  numeric_grad <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, 1e-5)
    (m$lp(u + e)$value - m$lp(u - e)$value) / 2e-5
  }, numeric(1))
  expect_equal(m$grad(u), numeric_grad, tolerance = 1e-5)
  # At the maximum of ECM the gradient is 0 and the curvature is negative definite
  H <- marginal_hessian_dense(m, m$u0)
  expect_true(all(eigen(H, symmetric = TRUE)$values < 0))
  expect_lt(max(abs(m$grad(m$u0)) / sqrt(-diag(H))), 1e-2)
})

# Rasch with an estimated standard deviation of ability
model_ri <- jaba.graph::jaba_model({
  sg ~ normal(0, 1, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, sg, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("a grid that depends on the parameters is placed again for every set of values", {
  # The reference is direct integration on standardized nodes (the nodes are sg * z and move with sg)
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N)[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J)
  m <- frame_of(cond_ecm(cond_model(model_ri, d)))
  expect_true(m$adaptive)
  Y <- matrix(d$y, N, J)
  z <- seq(-7, 7, length.out = 141)
  w <- dnorm(z) / sum(dnorm(z))
  direct <- function(log_sg, b) {
    eta <- outer(exp(log_sg) * z, b, "-")
    ll <- Y %*% t(plogis(eta, log.p = TRUE)) + (1 - Y) %*% t(plogis(-eta, log.p = TRUE))
    top <- apply(ll, 1, max)
    sum(top + log(exp(ll - top) %*% w)) - exp(2 * log_sg) / 2 + sum(dnorm(b, 0, 1.5, log = TRUE))
  }
  at <- m$index
  gap <- vapply(c(0, -0.5, -1, -2, -3, -4), \(log_sg) {
    u <- m$u0
    u[at$sg] <- log_sg
    m$lp(u)$value - direct(log_sg, u[at$b])
  }, numeric(1))
  # They differ only by a constant (the constant of the half-normal prior)
  expect_lt(diff(range(gap)), 0.01)
  # The grid depends only on the parameters: after going through other points and computing gradients, the value and the
  # nodes at the same point are exactly the same
  u <- m$u0
  u[at$sg] <- -1
  first <- m$lp(u)
  for (k in 1:5) m$lp(u + 0.3 * k)
  m$grad(m$u0)
  again <- m$lp(u)
  expect_identical(again$value, first$value)
  expect_identical(again$setup$node_array, first$setup$node_array)
})
