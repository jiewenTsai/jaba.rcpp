# cond_ecm() 停在太低的地方：係數從錯的正負號出發、標準差是 0 時先驗平均裡的參數停在半路、theta 的標準差一直往 0 縮

# 2PL 加上每題的作答時間。theta 的方向由正的斜率決定，lam 是時間對 theta 的係數
times_data <- function(lam, seed = 1, N = 40, J = 4) {
  set.seed(seed)
  th <- rnorm(N)
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- rbinom(N * J, 1, plogis(c(1.2, 0.8, 1, 1.5)[d$item] * th[d$person] - c(-0.5, 0, 0.4, 0.8)[d$item]))
  d$r <- exp(rnorm(N * J, 0.4 + rep_len(lam, J)[d$item] * th[d$person], 0.6))
  d
}
m_times <- jaba.ir::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 2, dim = J)
  xi ~ normal(0, 2)
  lam ~ normal(0, 1)
  sig ~ half_normal(1)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  r ~ lognormal(xi + lam * theta[person], sig, observed = TRUE)
})
# 對數後驗，theta 在很密的格點上加總掉
times_objective <- function(d, v) {
  t <- seq(-8, 8, length.out = 401)
  eta <- outer(v$a[d$item], t) - v$b[d$item]
  l <- plogis((2 * d$y - 1) * eta, log.p = TRUE) + dnorm(log(d$r) - v$xi - outer(rep(v$lam, length(d$r)), t), 0, v$sig, log = TRUE) - log(d$r)
  joint <- rowsum(l, d$person) + rep(dnorm(t, log = TRUE) + log(t[2] - t[1]), each = d$N)
  top <- apply(joint, 1, max)
  sum(top + log(rowSums(exp(joint - top)))) + sum(dlnorm(v$a, 0, 0.5, log = TRUE)) + sum(dnorm(c(v$b, v$xi), 0, 2, log = TRUE)) +
    dnorm(v$lam, log = TRUE) + dnorm(v$sig, log = TRUE) + log(2)
}
last <- function(fit) utils::tail(fit$objective, 1)

test_that("a coefficient that is negative in the data: the default start reaches the higher maximum", {
  d <- times_data(-0.7)
  cm <- cond_model(m_times, d)
  fit <- cond_ecm(cm)
  other <- cond_ecm(cm, init = list(lam = -0.5))
  expect_true(fit$converged)
  expect_lt(fit$values$lam, -0.4)
  expect_equal(last(fit), last(other), tolerance = 1e-7)
  expect_equal(last(fit), times_objective(d, lapply(fit$values, as.numeric)), tolerance = 1e-6)
  # 正的係數、ML、cond_newton() 與 cond_fit()
  up <- cond_model(m_times, times_data(0.7))
  expect_gt(cond_ecm(up)$values$lam, 0.4)
  expect_lt(cond_ecm(cond_model(m_times, times_data(-0.7, N = 200)), prior = "ml")$values$lam, -0.4)
  expect_lt(cond_newton(cm)$values$lam, -0.4)
  expect_equal(last(cond_fit(cond_setup(cm, "ecm"))), last(fit), tolerance = 1e-7)
})

test_that("the same with laplace() and an SD of theta that would go to 0", {
  d <- times_data(-0.7)
  d$G <- 5
  d$X <- outer(rep_len(1:5, d$N), 1:5, `==`) * 1
  cm <- cond_model(jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    xi ~ normal(0, 2)
    lam ~ normal(0, 1)
    sig ~ half_normal(1)
    s ~ gamma(2, 2)
    ts ~ half_normal(1)
    u ~ normal(0, s, dim = G) |> laplace()
    theta ~ normal(X %*% u, ts, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ lognormal(xi + lam * theta[person], sig, observed = TRUE)
  }), d)
  fit <- cond_ecm(cm)
  other <- cond_ecm(cm, init = list(lam = -0.5))
  expect_true(fit$converged)
  expect_lt(fit$values$lam, -0.3)
  expect_equal(last(fit), last(other), tolerance = 1e-6)
})

test_that("only a sign that the model fixes is changed", {
  start <- function(cm, ...) {
    plan <- cond_plan(cm)
    init <- cond_start(cm, plan)
    list(from = init, to = start_signs(cm, plan, replace(ecm_setup(cm, plan, "map", NULL, TRUE), "adaptive", TRUE), init, ...))
  }
  # 一題一個係數，正負都有：每個元素自己決定
  lam <- c(0.8, -0.8, 0.7, -0.6)
  m <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    xi ~ normal(0, 2, dim = J)
    lam ~ normal(0, 1, dim = J)
    sig ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ lognormal(xi[item] + lam[item] * theta[person], sig, observed = TRUE)
  })
  s <- start(cond_model(m, times_data(lam, N = 150)))
  expect_equal(sign(as.numeric(s$to$lam)), sign(lam))
  expect_equal(abs(s$to$lam), abs(s$from$lam))
  # 模型裡的元素不動：skip 是使用者自己給起始值或 bounds 的
  s <- start(cond_model(m_times, times_data(-0.7)), skip = "lam")
  expect_identical(s$to, s$from)
  # 所有負荷都可以變號時，兩邊是鏡像：起始值不變
  m <- jaba.ir::jaba_model({
    lo ~ normal(0, 1, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = lo[item] * theta[person] - b[item], observed = TRUE)
  })
  s <- start(cond_model(m, times_data(-0.7)[c("N", "J", "person", "item", "y")]))
  expect_identical(s$to, s$from)
})

test_that("an SD of exactly 0: the parameters of the prior mean still reach the maximum", {
  set.seed(46)
  N <- 60
  J <- 5
  G <- 4
  g <- sample(G, N, TRUE)
  z <- c(-1.2, 1.4, 1.1, 1.6)
  d <- list(N = N, J = J, G = G, person = rep(1:N, J), item = rep(1:J, each = N), X = outer(g, 1:G, `==`) * 1, z = z)
  d$y <- rbinom(N * J, 1, pnorm((0.6 * z[g] + rnorm(N))[d$person] - c(0.3, -1.8, 0.9, 0.5, 1.2)[d$item]))
  cm <- cond_model(jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    m ~ normal(0, 1)
    s ~ half_normal(1)
    u ~ normal(m * z, s, dim = G) |> laplace()
    theta ~ normal(X %*% u, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), d)
  fit <- suppressMessages(cond_ecm(cm))
  expect_true(fit$converged)
  expect_equal(as.numeric(fit$values$s), 0)
  # s = 0：u 就是 m * z，不用 laplace() 的模型是同一個目標函數（差 half_normal(1) 在 0 的對數密度）
  same <- cond_ecm(cond_model(jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    m ~ normal(0, 1)
    theta ~ normal(m * zg, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), c(d[c("N", "J", "person", "item", "y")], list(zg = z[g]))))
  expect_equal(last(fit), last(same) + dnorm(0, log = TRUE) + log(2), tolerance = 1e-7)
  expect_equal(as.numeric(fit$values$m), as.numeric(same$values$m), tolerance = 2e-3)
  se <- cond_se(fit)$se_vector
  expect_equal(unname(se["m"]), unname(cond_se(same)$se_vector["m"]), tolerance = 0.02)
})

# 組別有差別、同一組的人一樣：theta 的標準差最好是 0
test_that("laplace(): the SD of theta is best at 0", {
  N <- 30
  J <- 3
  G <- 6
  best <- function(seed) {
    set.seed(seed)
    g <- rep_len(1:G, N)
    d <- list(N = N, J = J, G = G, person = rep(1:N, J), item = rep(1:J, each = N), X = outer(g, 1:G, `==`) * 1, group = g)
    d$y <- rbinom(N * J, 1, plogis(rnorm(G)[g][d$person] - c(0.2, 0.2, 0.5)[d$item]))
    fit <- cond_ecm(cond_model(jaba.ir::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 2, dim = J)
      s ~ gamma(2, 2)
      ts ~ half_normal(1)
      u ~ normal(0, s, dim = G) |> laplace()
      theta ~ normal(X %*% u, ts, dim = N) |> quadrature()
      y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    }), d))
    # 標準差是 0：theta 就是 u，自己算 Laplace 近似
    f <- function(x) {
      a <- exp(x[1:J])
      b <- x[J + 1:J]
      s <- exp(x[2 * J + 1])
      g <- d$group[d$person]
      u <- numeric(G)
      for (i in 1:50) {
        p <- plogis(a[d$item] * u[g] - b[d$item])
        h <- drop(rowsum(a[d$item]^2 * p * (1 - p), g)) + 1 / s^2
        u <- u + (drop(rowsum(a[d$item] * (d$y - p), g)) - u / s^2) / h
      }
      p <- plogis(a[d$item] * u[g] - b[d$item])
      sum(dbinom(d$y, 1, p, log = TRUE)) - sum(u^2 / s^2) / 2 - G * log(s) - sum(log(drop(rowsum(a[d$item]^2 * p * (1 - p), g)) + 1 / s^2)) / 2 +
        sum(dlnorm(a, 0, 0.5, log = TRUE)) + sum(dnorm(b, 0, 2, log = TRUE)) + dgamma(s, 2, 2, log = TRUE) + log(2) + dnorm(0, log = TRUE)
    }
    top <- -optim(unlist(c(log(fit$values$a), fit$values$b, log(fit$values$s))), \(x) -f(x), method = "BFGS", control = list(reltol = 1e-14))$value
    list(fit = fit, top = top)
  }
  x <- best(2)
  expect_true(x$fit$converged)
  expect_lt(x$fit$values$ts, 0.05)
  expect_lt(x$top - last(x$fit), 5e-4)
})
