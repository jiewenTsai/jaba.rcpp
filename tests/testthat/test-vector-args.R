# Linear combinations in vector arguments (X %*% g has K elements): compared with densities written by hand; the whole
# vector must not be summed or recycled

lse_test <- function(x) max(x) + log(sum(exp(x - max(x))))

test_that("categorical(logit = X %*% g) has the hand-written density", {
  set.seed(1)
  X <- cbind(c(0, 1, 1), c(0, -1, 2))
  d <- list(X = X, z = sample(3, 12, TRUE))
  m <- jaba.graph::jaba_model({
    g ~ normal(0, 1, dim = 2)
    lw <- X %*% g
    z ~ categorical(logit = lw, observed = TRUE)
  })
  cm <- cond_model(m, d)
  for (r in 1:3) {
    v <- cm$values
    v$g[] <- rnorm(2)
    lw <- drop(X %*% v$g)
    expect_equal(full_logjoint(cm, v), sum(dnorm(v$g, log = TRUE)) + sum((lw - lse_test(lw))[d$z]), tolerance = 1e-10)
  }
})

test_that("the posterior mode with categorical(logit = X %*% g) is the one found by optim()", {
  set.seed(2)
  X <- cbind(c(0, 1, 1), c(0, -1, 2))
  z <- sample(3, 400, TRUE, exp(drop(X %*% c(0.8, -0.6))))
  m <- jaba.graph::jaba_model({
    g ~ normal(0, 1, dim = 2)
    lw <- X %*% g
    z ~ categorical(logit = lw, observed = TRUE)
  })
  f <- \(g) { lw <- drop(X %*% g); -(sum((lw - lse_test(lw))[z]) + sum(dnorm(g, log = TRUE))) }
  ref <- stats::optim(c(0, 0), f, method = "BFGS", control = list(reltol = 1e-14))$par
  cm <- cond_model(m, list(X = X, z = z))
  expect_equal(as.vector(cond_ecm(cm)$values$g), ref, tolerance = 1e-4)
  set.seed(3)
  g <- cond_gibbs(cm, n_iter = 1500, n_burn = 300)
  V <- solve(stats::optimHess(ref, f))
  expect_lt(max(abs(colMeans(g$draws) - ref) / sqrt(diag(V))), 0.35)
})

test_that("a rating scale model with contrast steps has the hand-written density", {
  set.seed(4)
  N <- 8; J <- 3
  C <- rbind(c(1, 0), c(0, 1), c(-1, -1))
  d <- list(C = C, person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
  d$y <- sample(4, N * J, TRUE)
  m <- jaba.graph::jaba_model({
    tau ~ normal(0, 1, dim = 2)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    st <- C %*% tau
    y ~ partial_credit(eta = theta[person] - b[item], steps = st, observed = TRUE)
  })
  cm <- cond_model(m, d)
  v <- cm$values
  v$tau[] <- c(0.4, -0.9)
  v$b[] <- c(-1, 0.2, 0.7)
  v$theta[] <- rnorm(N)
  step <- drop(C %*% v$tau)
  ll <- sum(vapply(seq_along(d$y), \(i) {
    e <- c(0, cumsum(v$theta[d$person[i]] - v$b[d$item[i]] - step))
    (e - lse_test(e))[d$y[i]]
  }, numeric(1)))
  prior <- sum(dnorm(v$tau, log = TRUE)) + sum(dnorm(v$b, 0, 2, log = TRUE)) + sum(dnorm(v$theta, log = TRUE))
  expect_equal(full_logjoint(cm, v), ll + prior, tolerance = 1e-10)
  # Marginal likelihood after integration: compared with quadrature written by hand
  e <- cond_ecm(cm, prior = "ml", n_nodes = 41)
  marg <- function(tau, b) {
    step <- drop(C %*% tau)
    sum(vapply(1:N, \(p) log(stats::integrate(\(t) vapply(t, \(ti) {
      s <- which(d$person == p)
      exp(sum(vapply(s, \(i) { e <- c(0, cumsum(ti - b[d$item[i]] - step)); (e - lse_test(e))[d$y[i]] }, numeric(1)))) * dnorm(ti)
    }, numeric(1)), -8, 8, rel.tol = 1e-9)$value), numeric(1)))
  }
  expect_equal(as.numeric(logLik(e)), marg(e$values$tau, e$values$b), tolerance = 1e-4)
})

test_that("latent class weights by regression have the hand-written density", {
  set.seed(5)
  N <- 10; J <- 4
  d <- list(X = cbind(c(0, 1, 0), c(0, 0, 1), c(0, 1, 2)), N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- rbinom(N * J, 1, 0.5)
  m <- jaba.graph::jaba_model({
    g ~ normal(0, 1, dim = 3)
    lw <- X %*% g
    p ~ beta(1, 1, dim = c(J, 3))
    cls ~ categorical(logit = lw, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
  })
  cm <- cond_model(m, d)
  v <- cm$values
  v$g[] <- c(0.3, -0.8, 0.5)
  v$p[] <- runif(12, 0.1, 0.9)
  v$cls[] <- rep_len(c(1, 3, 2), N)
  lw <- drop(d$X %*% v$g)
  hand <- sum(dnorm(v$g, log = TRUE)) + sum((lw - lse_test(lw))[v$cls]) +
    sum(dbinom(d$y, 1, v$p[cbind(d$item, v$cls[d$person])], log = TRUE))
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
  expect_lt(max(cond_check_conditionals(cm)), 1e-8)
})

test_that("the same reading holds for dirichlet() and for steps that also depend on the row", {
  set.seed(6)
  X <- cbind(1, c(-1, 0, 1))
  d <- list(X = X, z = sample(3, 9, TRUE), x = rnorm(9), k = c(0, 1, 2))
  m <- jaba.graph::jaba_model({
    g ~ normal(0, 1, dim = 2)
    al <- exp(X %*% g)
    w ~ dirichlet(al)
    z ~ categorical(w, observed = TRUE)
  })
  cm <- cond_model(m, d)
  v <- cm$values
  v$g[] <- c(0.2, 0.7)
  v$w[] <- c(0.2, 0.5, 0.3)
  a <- drop(exp(X %*% v$g))
  hand <- sum(dnorm(v$g, log = TRUE)) + lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) * log(v$w)) + sum(log(v$w[d$z]))
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
  m2 <- jaba.graph::jaba_model({
    g ~ normal(0, 1, dim = 2)
    b ~ normal(0, 1)
    lw <- X %*% g
    z ~ categorical(logit = lw + b * x * k, observed = TRUE)
  })
  cm <- cond_model(m2, d)
  v <- cm$values
  v$g[] <- c(0.2, 0.7)
  v$b[] <- -0.6
  hand <- sum(dnorm(c(v$g, v$b), log = TRUE)) + sum(vapply(1:9, \(i) {
    e <- drop(X %*% v$g) + v$b * d$x[i] * d$k
    (e - lse_test(e))[d$z[i]]
  }, numeric(1)))
  expect_equal(full_logjoint(cm, v), hand, tolerance = 1e-10)
})

test_that("a range of a deterministic variable is read element by element", {
  data <- list(X = matrix(1:6, 3), s = c(2, 5))
  g <- c(10, -1)
  code <- quote({
    for (i in 1L:3L) lw[i] <- inprod(X[i, 1L:2L], g[1L:2L])
    for (i in 1L:2L) for (j in 1L:2L) S[i, j] <- s[i] + 10 * s[j]
    for (i in 1L:3L) u[i] <- 2 * X[i, 1L]
    for (r in 1L:4L) y[r] ~ dfoo(lw[1L:3L], S[1L:2L, 1L:2L], u[2L:3L])
  })
  out <- inline_determ(code, data)
  rhs <- out[[2]][[4]][[3]]
  env <- list2env(c(data, list(g = g, inprod = \(a, b) sum(a * b))))
  expect_equal(eval(rhs[[2]], env), drop(data$X %*% g))
  expect_equal(eval(rhs[[3]], env), as.vector(outer(data$s, data$s, \(a, b) a + 10 * b)))
  expect_equal(eval(rhs[[4]], env), 2 * data$X[2:3, 1])
  ragged <- quote({
    for (i in 1L:3L) lw[i] <- inprod(X[i, 1L:2L], g[1L:2L])
    for (r in 1L:4L) y[r] ~ dfoo(lw[1L:n[r]])
  })
  expect_error(inline_determ(ragged, data), "lw")
})
