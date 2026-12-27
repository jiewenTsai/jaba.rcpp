test_that("cond_cavi matches exact Normal-Normal posterior and LRVB recovers exact covariance", {
  set.seed(101)
  n <- 80L
  x <- rnorm(n)
  y <- 1.2 + 0.8 * x + rnorm(n, 0, 1)
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 5)
    b1 ~ normal(0, 5)
    y ~ normal(b0 + b1 * x, 1, observed = TRUE)
  })
  cm <- cond_model(m, list(x = x, y = y))
  fit <- cond_cavi(cm, lr_se = TRUE, tol = 1e-10)

  # Exact conjugate Bayesian linear regression posterior
  X <- cbind(1, x)
  Lambda <- diag(1 / 25, 2) + crossprod(X)
  Sigma_exact <- solve(Lambda)
  mu_exact <- as.numeric(Sigma_exact %*% crossprod(X, y))

  expect_true(fit$converged)
  expect_true(all(diff(fit$elbo) >= -1e-9))
  expect_equal(unname(coef(fit)[c("b0", "b1")]), mu_exact, tolerance = 1e-6)
  expect_equal(unname(vcov(fit, method = "lr")[c("b0", "b1"), c("b0", "b1")]), unname(Sigma_exact), tolerance = 1e-5)
})

test_that("cond_cavi handles hierarchical Normal-InvGamma and matches Gibbs posterior means", {
  set.seed(202)
  G <- 8L; n_per <- 15L
  g <- rep(seq_len(G), each = n_per)
  u_true <- rnorm(G, 0, 1.0)
  y <- 2.0 + u_true[g] + rnorm(G * n_per, 0, 0.7)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 5)
    s2_u ~ inv_gamma(2, 2)
    s2_y ~ inv_gamma(2, 2)
    u ~ normal(mu, sqrt(s2_u), dim = G)
    y ~ normal(u[g], sqrt(s2_y), observed = TRUE)
  })
  cm <- cond_model(m, list(G = G, g = g, y = y))
  fit_cavi <- cond_cavi(cm, tol = 1e-8)
  expect_true(fit_cavi$converged)
  expect_true(all(diff(fit_cavi$elbo) >= -1e-8))

  fit_gibbs <- cond_gibbs(cm, n_iter = 1000, n_burn = 500)
  g_mean <- coef(fit_gibbs)
  c_mean <- coef(fit_cavi)
  expect_equal(unname(c_mean["mu"]), unname(g_mean["mu"]), tolerance = 0.12)
  expect_equal(unname(c_mean["s2_y"]), unname(g_mean["s2_y"]), tolerance = 0.08)
})

test_that("CVB (collapse = TRUE) has strictly tighter ELBO than plain CAVI on Rasch & 2PL logit/probit IRT", {
  set.seed(303)
  N <- 60L; J <- 6L
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  th_true <- rnorm(N)
  b_true <- seq(-1.2, 1.2, length.out = J)
  y_logit <- rbinom(N * J, 1L, plogis(th_true[person] - b_true[item]))
  y_probit <- rbinom(N * J, 1L, pnorm(th_true[person] - b_true[item]))

  # 1. Rasch Logit: CAVI vs CVB
  m_rasch <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm_r <- cond_model(m_rasch, list(N = N, J = J, person = person, item = item, y = y_logit))
  fit_mf <- cond_cavi(cm_r, collapse = FALSE, tol = 1e-7)
  fit_cvb <- cond_cavi(cm_r, collapse = TRUE, n_nodes = 11, tol = 1e-7, lr_se = TRUE)

  expect_true(fit_mf$converged && fit_cvb$converged)
  expect_true(all(diff(fit_mf$elbo) >= -1e-7))
  expect_true(all(diff(fit_cvb$elbo) >= -1e-7))
  expect_gt(fit_cvb$value, fit_mf$value)
  expect_equal(length(fit_cvb$eap), N)
  expect_gt(cor(fit_cvb$means$b, b_true), 0.90)
  # LRVB SD should be >= mean-field SD for correlated item difficulties
  sd_mf <- summary(fit_cvb, method = "mf")$sd
  sd_lr <- summary(fit_cvb, method = "lr")$sd
  expect_true(all(sd_lr >= sd_mf - 1e-6))
  expect_equal(fit_cvb$method, "cvb")
  expect_equal(fit_mf$method, "cavi")

  # 2. 2PL Probit (bilinear a * theta - b): CAVI & CVB
  m_2pl <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ bernoulli(probit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  cm_p <- cond_model(m_2pl, list(N = N, J = J, person = person, item = item, y = y_probit))
  fit_p_mf <- cond_cavi(cm_p, collapse = FALSE, tol = 1e-7)
  fit_p_cvb <- cond_cavi(cm_p, collapse = TRUE, n_nodes = 15, tol = 1e-7)
  expect_true(fit_p_mf$converged && fit_p_cvb$converged)
  expect_true(all(diff(fit_p_mf$elbo) >= -1e-7))
  expect_true(all(diff(fit_p_cvb$elbo) >= -1e-7))
  expect_gt(fit_p_cvb$value, fit_p_mf$value)
})

test_that("CVB handles discrete LCA (Dirichlet + Beta + enumerate()) with monotone ELBO", {
  set.seed(404)
  N <- 80L; J <- 5L; K <- 2L
  z_true <- sample(1:2, N, replace = TRUE, prob = c(0.4, 0.6))
  p_true <- cbind(c(0.85, 0.85, 0.80, 0.20, 0.15), c(0.15, 0.20, 0.20, 0.85, 0.85))
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  y <- rbinom(N * J, 1L, p_true[cbind(item, z_true[person])])

  m_lca <- jaba.ir::jaba_model({
    pi ~ dirichlet(c(2, 2))
    p ~ beta(2, 2, dim = c(J, K))
    z ~ categorical(pi, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  cm_lca <- cond_model(m_lca, list(N = N, J = J, K = K, person = person, item = item, y = y))
  fit_lca <- cond_cavi(cm_lca, collapse = TRUE, tol = 1e-7)
  expect_true(fit_lca$converged)
  expect_true(all(diff(fit_lca$elbo) >= -1e-7))
  expect_equal(sum(fit_lca$means$pi), 1, tolerance = 1e-10)
  expect_true(all(fit_lca$means$p > 0 & fit_lca$means$p < 1))
})

# ---- 下界：和對數證據比 --------------------------------------------------------------------

test_that("the bound of a regression with an unknown variance is just below the log evidence", {
  set.seed(1)
  n <- 200
  x <- rnorm(n)
  y <- 1 + 0.5 * x + rnorm(n, 0, 0.8)
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 5)
    b1 ~ normal(0, 5)
    s2 ~ inv_gamma(2, 1)
    y ~ normal(b0 + b1 * x, sqrt(s2), observed = TRUE)
  })
  fit <- cond_cavi(cond_model(m, list(x = x, y = y)))
  # 係數積掉之後，變異數用一維積分
  X <- cbind(1, x)
  given <- function(s2) vapply(s2, \(s) {
    R <- chol(s * diag(n) + 25 * tcrossprod(X))
    -sum(log(diag(R))) - n / 2 * log(2 * pi) - 0.5 * sum(backsolve(R, y, transpose = TRUE)^2) - 3 * log(s) - 1 / s
  }, 0)
  top <- given(0.65)
  part <- \(f) integrate(\(s) f(s) * exp(given(s) - top), 0.3, 1.5, rel.tol = 1e-10)$value
  evidence <- top + log(part(\(s) 1))
  expect_lt(fit$value, evidence)
  expect_gt(fit$value, evidence - 0.01)
  expect_true(all(diff(fit$elbo) >= -1e-9))
  mean <- part(\(s) s) / part(\(s) 1)
  expect_equal(fit$means$s2, mean, tolerance = 1e-4)
  sd <- sqrt(part(\(s) s^2) / part(\(s) 1) - mean^2)
  lr <- summary(fit, method = "lr")
  expect_equal(lr$sd[3], sd, tolerance = 2e-3)
  expect_lt(abs(lr$sd[3] - sd), abs(summary(fit)$sd[3] - sd))
})

test_that("beta-binomial and Dirichlet-multinomial: q is the posterior and the bound is the log evidence", {
  set.seed(5)
  g <- rep(1:4, 10)
  y <- rbinom(40, 10, c(0.2, 0.4, 0.6, 0.8)[g])
  fit <- cond_cavi(cond_model(jaba.ir::jaba_model({
    p ~ beta(1, 2, dim = 4)
    y ~ binomial(10, p = p[g], observed = TRUE)
  }), list(y = y, g = g)))
  a <- 1 + tapply(y, g, sum)
  b <- 2 + tapply(10 - y, g, sum)
  expect_equal(fit$value, sum(lchoose(10, y)) + sum(lbeta(a, b) - lbeta(1, 2)), tolerance = 1e-10)
  expect_equal(confint(fit)[, 1], stats::setNames(qbeta(0.025, as.numeric(a), as.numeric(b)), names(coef(fit))), tolerance = 1e-8)
  k <- sample(1:3, 60, TRUE, c(0.2, 0.3, 0.5))
  w <- rep(1:2, 30)
  fit <- cond_cavi(cond_model(jaba.ir::jaba_model({
    p ~ dirichlet(c(1, 2, 3), dim = 2)
    k ~ categorical(p[w, ], observed = TRUE)
  }), list(k = k, w = w)))
  n <- table(w, k)
  exact <- sapply(1:2, \(r) lgamma(6) - lgamma(6 + sum(n[r, ])) + sum(lgamma(1:3 + n[r, ]) - lgamma(1:3)))
  expect_equal(fit$value, sum(exact), tolerance = 1e-10)
  expect_equal(unname(rowSums(matrix(fit$means$p, 2))), c(1, 1), tolerance = 1e-12)
  # 沒有別的未知數時線性回應就是 q 的共變異數
  expect_equal(vcov(fit, "lr"), vcov(fit), tolerance = 1e-10)
  A <- 1:3 + n[1, ]
  expect_equal(vcov(fit)[1, 3], -unname(A[1] * A[2]) / (sum(A)^2 * (sum(A) + 1)), tolerance = 1e-10)
})

test_that("moving nodes: the bound does not depend on their number", {
  d <- sim_2pl(N = 80, J = 6, seed = 3)
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, d)
  few <- cond_cavi(cm, n_nodes = 15)
  many <- cond_cavi(cm, n_nodes = 41)
  expect_lt(abs(few$value - many$value), 1e-3)
})

# ---- 類別 ---------------------------------------------------------------------------------

lca_model <- jaba.ir::jaba_model({
  pi ~ dirichlet(c(2, 2))
  p ~ beta(2, 2, dim = c(J, K))
  z ~ categorical(pi, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
})

lca_data <- function(seed, N = 400, J = 8) {
  set.seed(seed)
  z <- 1 + rbinom(N, 1, 0.4)
  true <- cbind(rep(c(0.8, 0.3), J / 2), rep(c(0.25, 0.75), J / 2))
  d <- list(N = N, J = J, K = 2, person = rep(1:N, each = J), item = rep(1:J, N))
  d$y <- rbinom(N * J, 1, true[cbind(d$item, z[d$person])])
  c(d, list(true = true, z = z))
}

test_that("latent classes: the default start finds the solution, not the symmetric point", {
  for (seed in 1:5) {
    d <- lca_data(seed)
    cm <- cond_model(lca_model, d[setdiff(names(d), c("true", "z"))])
    fit <- cond_cavi(cm)
    good <- cond_cavi(cm, init = list(p = ifelse(d$true > 0.5, 0.7, 0.3)))
    expect_true(fit$converged)
    expect_equal(fit$value, good$value, tolerance = 1e-7)
    expect_lt(max(abs(fit$means$p - d$true)), 0.15)
    # 沒有 init 時人多的類別在前
    expect_gt(fit$means$pi[1], fit$means$pi[2])
  }
  # 從 start 出發走到同一個解、同樣的順序
  again <- cond_cavi(cm, init = fit$start)
  expect_equal(again$means$p, fit$means$p, tolerance = 1e-5)
  # init 決定類別的順序
  turned <- cond_cavi(cm, init = list(p = ifelse(d$true > 0.5, 0.3, 0.7)))
  expect_equal(turned$means$p[, 2:1], good$means$p, tolerance = 1e-5, ignore_attr = TRUE)
  # init 的兩類相同：一樣換起點
  same <- cond_cavi(cm, init = list(p = matrix(0.4, 8, 2)))
  expect_equal(same$value, good$value, tolerance = 1e-7)
  # 分類本身也可以當起點
  byz <- cond_cavi(cm, init = list(z = d$z))
  expect_equal(byz$means$p, good$means$p, tolerance = 1e-4)
  expect_equal(dim(fit$weights), c(400, 2))
  expect_equal(unname(fit$posterior$z), unname(fit$weights))
  expect_gt(max(mean(fit$values$z == d$z), mean(fit$values$z != d$z)), 0.9)
  expect_error(cond_scores(fit), "no quadrature")
})

test_that("the random generator is left alone, and the result does not depend on it", {
  d <- lca_data(2, N = 100)
  cm <- cond_model(lca_model, d[setdiff(names(d), c("true", "z"))])
  set.seed(9)
  state <- .Random.seed
  a <- cond_cavi(cm)
  expect_identical(.Random.seed, state)
  set.seed(10)
  expect_identical(cond_cavi(cm)$elbo, a$elbo)
})

test_that("one group in the data: the fit says that the classes coincide", {
  set.seed(4)
  d <- list(N = 60, J = 4, K = 2, person = rep(1:60, each = 4), item = rep(1:4, 60), y = rbinom(240, 1, 0.5))
  cm <- cond_model(jaba.ir::jaba_model({
    pi ~ dirichlet(c(20, 20))
    p ~ beta(200, 200, dim = c(J, K))
    z ~ categorical(pi, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  }), d)
  expect_warning(fit <- cond_cavi(cm), "classes 1 and 2 have the same parameters")
  expect_output(print(fit), "may support fewer classes")
})

test_that("the bound of latent classes is the maximum of a bound written by hand", {
  d <- lca_data(6, N = 60, J = 4)
  cm <- cond_model(lca_model, d[setdiff(names(d), c("true", "z"))])
  fit <- cond_cavi(cm)
  Y <- matrix(d$y, 60, byrow = TRUE)
  log_beta_kl <- \(a, b) -lbeta(a, b) + lbeta(2, 2) + (a - 2) * (digamma(a) - digamma(a + b)) + (b - 2) * (digamma(b) - digamma(a + b))
  bound <- function(u) {
    e <- exp(u)
    a <- matrix(e[1:8], 4)
    b <- matrix(e[9:16], 4)
    w <- e[17:18]
    L <- Y %*% (digamma(a) - digamma(a + b)) + (1 - Y) %*% (digamma(b) - digamma(a + b))
    L <- sweep(L, 2, digamma(w) - digamma(sum(w)), "+")
    sum(log(rowSums(exp(L)))) - sum(log_beta_kl(a, b)) - log_beta_kl(w[1], w[2])
  }
  at <- log(c(fit$q$p$shape1, fit$q$p$shape2, fit$q$pi$alpha))
  expect_equal(bound(at), fit$value, tolerance = 1e-10)
  start <- log(c(ifelse(fit$means$p > 0.5, 20, 10), ifelse(fit$means$p > 0.5, 10, 20), 30, 30))
  best <- optim(start, \(u) -bound(u), method = "BFGS", control = list(maxit = 1000, reltol = 1e-13))
  expect_equal(-best$value, fit$value, tolerance = 1e-8)
  expect_equal(best$par, at, tolerance = 1e-3)
})

test_that("a mixture of normals: means and variances picked by the class, against cond_gibbs()", {
  set.seed(8)
  d <- list(N = 300, y = c(rnorm(180, 0, 1), rnorm(120, 5, 0.6)))
  m <- jaba.ir::jaba_model({
    pi ~ dirichlet(c(2, 2))
    mu ~ normal(0, 5, dim = 2)
    s2 ~ inv_gamma(2, 1, dim = 2)
    z ~ categorical(pi, dim = N) |> enumerate()
    y ~ normal(mu[z], sqrt(s2[z]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  fit <- cond_cavi(cm)
  expect_true(attr(cond_check_cavi(fit, n_start = 1, seed = 1), "passed"))
  set.seed(1)
  g <- summary(cond_gibbs(cm, n_iter = 4000, n_burn = 500, init = fit))
  at <- match(names(coef(fit)), g$par)
  expect_false(anyNA(at))
  expect_lt(max(abs(coef(fit) - g$mean[at]) / g$sd[at]), 0.2)
  expect_lt(max(abs(log(summary(fit, method = "lr")$sd / g$sd[at]))), 0.1)
  # 沒有標記的類別、collapse = FALSE：每個人的類別本來就獨立，下界相同
  expect_equal(cond_cavi(cm, collapse = FALSE)$value, fit$value, tolerance = 1e-8)
})

test_that("classes and an ability together, collapsed or not", {
  set.seed(1)
  N <- 100
  J <- 6
  d <- list(N = N, J = J, K = 2, person = rep(1:N, each = J), item = rep(1:J, N))
  z <- 1 + rbinom(N, 1, 0.4)
  b <- cbind(seq(-1.5, 1.5, length.out = J), seq(1.5, -1.5, length.out = J))
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - b[cbind(d$item, z[d$person])]))
  m <- jaba.ir::jaba_model({
    pi ~ dirichlet(c(2, 2))
    b ~ normal(0, 2, dim = c(J, K))
    z ~ categorical(pi, dim = N) |> enumerate()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item, z[person]], observed = TRUE)
  })
  cm <- cond_model(m, d)
  fit <- cond_cavi(cm)
  plain <- cond_cavi(cm, collapse = FALSE)
  expect_true(fit$converged && plain$converged)
  expect_gt(fit$value, plain$value)
  expect_true(attr(cond_check_cavi(fit, n_start = 0), "passed"))
  expect_length(fit$eap, N)
  expect_equal(dim(fit$posterior$z), c(N, 2))
  expect_equal(nrow(cond_scores(fit)), N)
  expect_true(all(is.finite(vcov(fit, "lr"))))
  # 給定 q，下界的手算：每個人在兩類、密的格點上積分
  g <- seq(-7, 7, by = 0.05)
  e_pi <- fit$q$pi$e_log
  mu <- matrix(fit$q$b$mean, J)
  v <- matrix(fit$q$b$sd^2, J)
  one <- vapply(1:N, \(i) {
    y <- d$y[d$person == i]
    sum(vapply(1:2, \(k) {
      eta <- outer(g, mu[, k], "-")
      c <- sqrt(sweep(eta^2, 2, v[, k], "+"))
      sum(exp(e_pi[k] + dnorm(g, log = TRUE) + as.vector(eta %*% (y - 0.5)) - rowSums(c / 2 + log1p(exp(-c))))) * 0.05
    }, 0))
  }, 0)
  kl_b <- sum(0.5 * (v + mu^2) / 4 - 0.5 - 0.5 * log(v / 4))
  A <- fit$q$pi$alpha
  kl_pi <- lgamma(sum(A)) - sum(lgamma(A)) - lgamma(4) + sum((A - 2) * e_pi)
  expect_equal(fit$value, sum(log(one)) - kl_b - kl_pi, tolerance = 1e-7)
})

test_that("attribute profiles and class-dependent probabilities of a second class variable", {
  d <- sim_dina(N = 150)
  cm <- cond_model(model_dina, d)
  fit <- cond_cavi(cm)
  ecm <- cond_ecm(cm, init = fit)
  expect_true(fit$converged)
  expect_gte(fit$monotone, -1e-9)
  expect_true(attr(cond_check_cavi(fit, n_start = 0), "passed"))
  set.seed(3)
  N <- 200
  z1 <- sample(1:2, N, TRUE)
  z2 <- ifelse(runif(N) < 0.8, z1, 3 - z1)
  p <- c(0.8, 0.2)
  d <- list(N = N, person = rep(1:N, 4), item = rep(1:4, each = N), y1 = rbinom(4 * N, 1, p[z1]), y2 = rbinom(4 * N, 1, p[z2]))
  m <- jaba.ir::jaba_model({
    pi ~ dirichlet(c(2, 2))
    tau ~ dirichlet(c(1, 1), dim = 2)
    p ~ beta(1, 1, dim = c(4, 2))
    z1 ~ categorical(pi, dim = N) |> enumerate()
    z2 ~ categorical(tau[z1, ], dim = N) |> enumerate()
    y1 ~ bernoulli(p = p[item, z1[person]], observed = TRUE)
    y2 ~ bernoulli(p = p[item, z2[person]], observed = TRUE)
  })
  cm <- cond_model(m, d)
  fit <- cond_cavi(cm)
  plain <- cond_cavi(cm, collapse = FALSE)
  expect_gt(fit$value, plain$value)
  expect_true(all(diff(plain$elbo) > -1e-8 * abs(plain$value)))
  tau <- matrix(fit$means$tau, 2)
  expect_equal(rowSums(tau), c(1, 1), tolerance = 1e-12)
  expect_gt(min(diag(tau)), 0.6)
})
