# 逐元素判斷概似讀不讀得到、奇異的共變數矩陣、在 0 的標準差、分數檢定的警告、cond_cavi() 的邊界情形

quietly <- \(x) suppressMessages(suppressWarnings(x))
caught <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = \(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  }, message = \(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
ml <- \(m, d) caught(cond_ecm(cond_model(m, d), prior = "ml"))
jm <- jaba.ir::jaba_model

test_that("a Q-matrix with the loadings in one matrix: only the loadings that the data read count", {
  set.seed(5)
  N <- 250
  J <- 6
  p <- rep(1:N, J)
  it <- rep(1:J, each = N)
  Q <- cbind(c(1, 1, 1, 1, 0, 0), c(0, 0, 0, 1, 1, 1))
  th <- matrix(rnorm(2 * N), N)
  y <- rbinom(N * J, 1, plogis(rowSums(Q[it, ] * th[p, ]) - seq(-1, 1, length = J)[it]))
  d <- list(N = N, J = J, p = p, it = it, y = y, Q = Q, m0 = c(0, 0), I2 = diag(2))
  models <- list(
    jm({
      A ~ normal(1, 1, dim = c(J, 2), lower = 0)
      b ~ normal(0, 2, dim = J)
      t1 ~ normal(0, 1, dim = N) |> quadrature()
      t2 ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = Q[it, 1] * A[it, 1] * t1[p] + Q[it, 2] * A[it, 2] * t2[p] - b[it], observed = TRUE)
    }),
    jm({
      A ~ normal(1, 1, dim = c(J, 2), lower = 0)
      b ~ normal(0, 2, dim = J)
      th ~ multi_normal(m0, cov = I2, dim = N) |> quadrature()
      y ~ bernoulli(logit = sum(A[it, 1:2] * Q[it, 1:2] * th[p, 1:2]) - b[it], observed = TRUE)
    }))
  for (m in models) {
    f <- ml(m, d)
    expect_identical(f$w, character())
    # 7 個負荷與 6 個難度。加總全部 12 個負荷會是 18
    expect_equal(attr(logLik(f$v), "df"), 13)
    expect_equal(AIC(f$v), 26 - 2 * as.numeric(logLik(f$v)))
    expect_equal(BIC(f$v), 13 * log(N) - 2 * as.numeric(logLik(f$v)))
  }
})

test_that("an element of a vector whose covariate is always 0 does not count", {
  set.seed(1)
  x <- rnorm(200)
  d <- list(x = x, z = rep(0, 200), y = 1 + 0.5 * x + rnorm(200), X = cbind(1, x, 0), K = 3)
  f <- ml(jm({
    be ~ normal(0, 5, dim = 2)
    k ~ normal(0, 5)
    s ~ half_normal(2)
    y ~ normal(k + be[1] * x + be[2] * z, s, observed = TRUE)
  }), d)
  expect_identical(f$w, character())
  expect_equal(attr(logLik(f$v), "df"), 3)
  expect_equal(as.numeric(logLik(f$v)), as.numeric(logLik(lm(d$y ~ x))), tolerance = 1e-6)
  f <- ml(jm({
    be ~ normal(0, 5, dim = K)
    s ~ half_normal(2)
    y ~ normal(X %*% be, s, observed = TRUE)
  }), d)
  expect_equal(attr(logLik(f$v), "df"), 3)
})

test_that("a power of data in a predictor", {
  set.seed(2)
  g <- rep(0:1, 100)
  y <- 0.2 + 0.8 * g + rnorm(200)
  f <- ml(jm({
    w ~ normal(1, 1, lower = 0)
    k ~ normal(0, 3)
    s ~ half_normal(2)
    y ~ normal(k + w^g, s, observed = TRUE)
  }), list(y = y, g = g))
  # g = 0 時 w^0 = 1
  expect_equal(c(f$v$values$k + 1, f$v$values$k + f$v$values$w), as.numeric(tapply(y, g, mean)), tolerance = 1e-4)
})

test_that("random intercepts and slopes with a singular covariance matrix", {
  set.seed(10)
  N <- 100
  g <- rep(1:N, each = 5)
  x <- rnorm(N * 5)
  y <- 1 + 0.5 * x + 0.7 * rnorm(N)[g] + 0.1 * rnorm(N)[g] * x + rnorm(N * 5)
  z <- rnorm(N)
  f <- ml(jm({
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5)
    Phi ~ inv_wishart(nu = 4, Sigma = I2)
    u ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
    y ~ normal(u[g, 1] + u[g, 2] * x, s, observed = TRUE)
  }), list(y = y, x = x, g = g, N = N, I2 = diag(2)))
  expect_match(f$w, "the covariance matrix Phi is singular at the estimate", all = TRUE)
  expect_true(f$v$converged)
  # 邊際的多元常態密度，數值 Hessian：0.0841、0.0464
  s <- caught(cond_se(f$v))
  expect_identical(s$w, character())
  expect_equal(unname(s$v$se_vector[c("mu[1]", "mu[2]")]), c(0.0841, 0.0464), tolerance = 2e-3)
  exact <- function(v) {
    P <- matrix(v[c(4, 5, 5, 6)], 2)
    sum(vapply(1:N, \(i) {
      Z <- cbind(1, x[g == i])
      R <- chol(Z %*% P %*% t(Z) + diag(v[3]^2, 5))
      -sum(log(diag(R))) - 0.5 * sum(backsolve(R, y[g == i] - Z %*% v[1:2], transpose = TRUE)^2) - 2.5 * log(2 * pi)
    }, 0))
  }
  v <- f$v$values
  expect_equal(as.numeric(logLik(f$v)), exact(c(v$mu, v$s, v$Phi[c(1, 2, 4)])), tolerance = 1e-6)
  skip_if_not_installed("strucchange")
  skip_if_not_installed("sandwich")
  expect_identical(colnames(sandwich::estfun(f$v)), c("mu[1]", "mu[2]", "s", "chol(Phi)[1]", "chol(Phi)[2]"))
  expect_identical(caught(cond_score_test(f$v, z))$w, character())
})

test_that("an SD of random effects at 0 gets the same messages in both ways to write it", {
  set.seed(7)
  N <- 40
  g <- rep(1:N, each = 5)
  x <- rnorm(N * 5)
  d <- list(y = 1 + 0.5 * x + 0.7 * rnorm(N)[g] + rnorm(N * 5), x = x, g = g, N = N)
  prior <- jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    s0 ~ half_normal(5)
    s1 ~ half_normal(5)
    u0 ~ normal(0, s0, dim = N) |> quadrature()
    u1 ~ normal(0, s1, dim = N) |> quadrature()
    y ~ normal(b0 + b1 * x + u0[g] + u1[g] * x, s, observed = TRUE)
  })
  product <- jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    s0 ~ half_normal(5)
    s1 ~ half_normal(5)
    u0 ~ normal(0, 1, dim = N) |> quadrature()
    u1 ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(b0 + b1 * x + s0 * u0[g] + s1 * u1[g] * x, s, observed = TRUE)
  })
  for (m in list(prior, product)) {
    f <- ml(m, d)
    expect_length(f$w, 1)
    expect_match(f$w, "the objective is highest when s1 is 0, the limit of its range")
    s <- caught(cond_se(f$v))
    expect_length(s$w, 1)
    expect_match(s$w, "no standard error for s1: the objective is almost flat from the estimate down to 0")
    expect_identical(names(which(is.na(s$v$se_vector))), "s1")
  }
})

test_that("cond_score_test() names the item whose slope has no finite estimate", {
  skip_if_not_installed("strucchange")
  set.seed(14)
  N <- 30
  J <- 5
  p <- rep(1:N, J)
  it <- rep(1:J, each = N)
  th <- rnorm(N)
  noise <- rnorm(N)
  g <- rbinom(N, 1, 0.5)
  y <- rbinom(N * J, 1, plogis(th[p] - seq(-1, 1, length = J)[it]))
  f <- ml(jm({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[it] * theta[p] - b[it], observed = TRUE)
  }), list(N = N, J = J, p = p, it = it, y = y))$v
  expect_gt(f$values$a[4], 10)
  s <- caught(cond_score_test(f, noise))
  expect_length(s$w, 1)
  expect_match(s$w, "almost no information that separates a[4], b[4]", fixed = TRUE)
  rest <- setdiff(names(coef(f)), c("a[4]", "b[4]"))
  expect_identical(caught(cond_score_test(f, noise, pars = rest))$w, character())
})

test_that("cond_cavi() with classes and one unit", {
  d <- list(y = c(1, 0, 1, 1, 0), p = rep(1L, 5), it = 1:5, J = 5L, N = 1L, K = 2L)
  m <- jm({
    pi0 ~ dirichlet(rep(1, K))
    q ~ beta(1, 1, dim = c(J, K))
    z ~ categorical(pi0, dim = N) |> enumerate()
    y ~ bernoulli(p = q[it, z[p]], observed = TRUE)
  })
  for (collapse in c(TRUE, FALSE)) {
    f <- quietly(cond_cavi(cond_model(m, d), collapse = collapse))
    expect_true(f$converged)
    expect_equal(dim(f$posterior$z), c(1L, 2L))
    # 證據是 2^-5，下界不能更高
    expect_lte(f$value, -5 * log(2) + 1e-8)
  }
  mixed <- jm({
    pi0 ~ dirichlet(rep(1, K))
    b ~ normal(0, 3, dim = c(J, K))
    th ~ normal(0, 1, dim = N) |> quadrature()
    z ~ categorical(pi0, dim = N) |> enumerate()
    y ~ bernoulli(logit = th[p] - b[it, z[p]], observed = TRUE)
  })
  expect_true(quietly(cond_cavi(cond_model(mixed, d)))$converged)
})

test_that("cond_cavi() stops when the values held by fix() rule out the data", {
  m <- jm({
    q ~ beta(1, 1, dim = 2) |> fix(fx)
    m ~ normal(0, 1)
    w ~ normal(m, 1, observed = TRUE)
    y ~ bernoulli(p = q[g], observed = TRUE)
  })
  fit <- \(fx, y = c(1, 0, 1, 1)) quietly(cond_cavi(cond_model(m, list(y = y, g = c(1, 1, 2, 2), fx = fx, w = c(0.1, 0.4)))))
  expect_error(fit(c(0, NA)), "cannot happen")
  expect_error(fit(c(0, 0.5)), "cannot happen")
  expect_error(fit(c(1, 0.5)), "cannot happen")
  expect_true(fit(c(0.5, 1))$converged)
  classes <- jm({
    q ~ beta(1, 1, dim = 2) |> fix(fx)
    z ~ bernoulli(p = 0.4, dim = 4) |> enumerate()
    m ~ normal(0, 1)
    w ~ normal(m, 1, observed = TRUE)
    y ~ bernoulli(p = q[z[p] + 1], observed = TRUE)
  })
  # 沒有答對過的人可以在 q = 0 的類別；答對與答錯都有時，兩個類別都不可能
  d <- list(y = c(1, 0, 1, 1, 1, 0, 0, 1), p = rep(1:4, 2), w = c(0.1, 0.4))
  expect_error(quietly(cond_cavi(cond_model(classes, c(d, list(fx = c(0, 1)))))), "cannot happen")
  expect_true(quietly(cond_cavi(cond_model(classes, c(d, list(fx = c(0, 0.5))))))$converged)
})

test_that("cond_cavi(): clear messages for predict() and for a power it cannot take", {
  d <- list(x = 1:5 + 0, y = 1:5 + 0.1)
  f <- cond_cavi(cond_model(jm({ a ~ normal(1, 1); y ~ normal(a * x, 1, observed = TRUE) }), d))
  expect_error(predict(f), "^jaba: .*predict")
  m <- jm({ a ~ normal(1, 1, lower = 0); y ~ normal(a^-2 * x, 1, observed = TRUE) })
  expect_error(cond_cavi(cond_model(m, d)), "sums of products of parameters")
})
