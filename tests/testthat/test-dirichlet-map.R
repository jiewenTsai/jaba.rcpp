# Mode under a Dirichlet prior with alpha < 1: a mode in the interior is fine; one that runs to the edge must stop and
# say so

lca <- jaba.graph::jaba_model({
  w ~ dirichlet(rep(al, K))
  p ~ beta(2, 2, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})
lca_data <- function(al, K, N = 60, J = 5) {
  set.seed(3)
  cls <- sample(2, N, TRUE)
  pt <- cbind(rep(0.2, J), rep(0.8, J))
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  list(y = rbinom(N * J, 1, pt[cbind(item, cls[person])]), person = person, item = item, N = N, J = J, K = K, al = al)
}
lca_start <- function(cm, J, K) {
  i <- cm$values
  set.seed(5)
  i$p[] <- runif(J * K, 0.1, 0.9)
  i
}

test_that("a class that empties under alpha < 1 stops with the reason", {
  d <- lca_data(0.05, 4)
  cm <- cond_model(lca, d)
  expect_error(cond_ecm(cm, init = lca_start(cm, 5, 4)), "posterior of `w` has no mode. Its dirichlet prior has alpha = 0.05")
})

test_that("an interior mode with alpha < 1 is found", {
  d <- lca_data(0.5, 2)
  cm <- cond_model(lca, d)
  f <- cond_ecm(cm, init = lca_start(cm, 5, 2))
  expect_true(f$converged)
  Y <- matrix(d$y, d$N)
  post <- function(u) {
    w <- plogis(u[1])
    p <- matrix(u[-1], 5)
    L <- sapply(1:2, \(k) drop(Y %*% log(p[, k]) + (1 - Y) %*% log1p(-p[, k])))
    ref_log_marginal(L, c(w, 1 - w)) + sum(dbeta(p, 2, 2, log = TRUE)) - 0.5 * (log(w) + log1p(-w))
  }
  expect_lt(max(abs(ref_gradient(post, c(qlogis(f$values$w[1]), f$values$p)))), 0.01)
})
