# 線性回應的共變異數（R/cavi_lr.R）：對數後驗加上 t * 參數，重新擬合，平均的差分

test_that("normal parameters: the matrix is the change of the means when the log posterior is tilted", {
  # N(m0, s0) 的先驗把 m0 移動 t * s0^2，就是對數後驗加上 t * x
  set.seed(7)
  N <- 60
  J <- 4
  d <- list(N = N, J = J, person = rep(1:N, each = J), item = rep(1:J, N), a0 = rep(1, J), b0 = rep(0, J))
  d$y <- rbinom(N * J, 1, plogis(1.2 * rnorm(N)[d$person] - seq(-1, 1, length.out = J)[d$item]))
  d$x <- rnorm(N)[d$person] + rnorm(N * J, 0, 0.7)
  irt <- jaba.ir::jaba_model({
    a ~ normal(a0, 0.5, dim = J, lower = 0)
    b ~ normal(b0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  probit <- jaba.ir::jaba_model({
    a ~ normal(a0, 0.5, dim = J)
    b ~ normal(b0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  random <- jaba.ir::jaba_model({
    b ~ normal(b0, 2, dim = J)
    a ~ normal(a0, 0.5, dim = J)
    s ~ half_t(3, 1)
    v ~ inv_gamma(2, 1, dim = J)
    theta ~ normal(0, s, dim = N) |> quadrature()
    x ~ normal(b[item] + a[item] * theta[person], sqrt(v[item]), observed = TRUE)
  })
  check <- function(m, collapse = NULL, tol = 1e-4) {
    at <- function(d) coef(cond_cavi(cond_model(m, d), collapse = collapse, tol = 1e-15, max_iter = 5000, n_nodes = if (is.null(collapse)) 25))
    fit <- cond_cavi(cond_model(m, d), collapse = collapse, tol = 1e-15, max_iter = 5000, n_nodes = if (is.null(collapse)) 25)
    V <- vcov(fit, "lr")
    sd <- sqrt(diag(V))
    for (el in list(c("a", 2, 0.5), c("b", 3, 2))) {
      name <- sprintf("%s[%s]", el[1], el[2])
      h <- 0.02 / sd[[name]]
      move <- function(s) {
        d[[paste0(el[1], "0")]][as.integer(el[2])] <- d[[paste0(el[1], "0")]][as.integer(el[2])] + s * h * as.numeric(el[3])^2
        at(d)
      }
      brute <- (move(1) - move(-1)) / (2 * h)
      # 相關係數的尺度
      expect_lt(max(abs(brute - V[, name]) / (sd * sd[[name]])), tol)
    }
  }
  # 收斂到 1e-15 的下界時，平均大約準到 1e-7
  suppressWarnings({
    check(irt, tol = 2e-3)
    check(probit, tol = 2e-3)
    check(random, tol = 2e-3)
    check(random, collapse = FALSE, tol = 2e-3)
  })
})

# 用密的格點寫的平均場：每個一維參數的 q 不限形式，可以對任何參數加上 t * x
grid_q <- function(x, log_q) {
  w <- exp(log_q - max(log_q))
  w <- w / sum(w)
  \(f) sum(w * f(x))
}

test_that("probabilities, variances and precisions: against a mean-field fit on dense grids with the tilt added", {
  set.seed(12)
  n <- 80
  z <- 1 + rbinom(n, 1, 0.45)
  y <- rnorm(n, c(0, 2.5)[z], 1)
  u <- rbinom(n, 1, c(0.25, 0.7)[z])
  model <- function(form) {
    if (form == "variance") jaba.ir::jaba_model({
      w ~ dirichlet(c(2, 3))
      mu ~ normal(0, 5, dim = 2)
      p ~ beta(2, 1, dim = 2)
      v ~ inv_gamma(3, 2)
      z ~ categorical(w, dim = N) |> enumerate()
      y ~ normal(mu[z], sqrt(v), observed = TRUE)
      u ~ bernoulli(p = p[z], observed = TRUE)
    }) else jaba.ir::jaba_model({
      w ~ dirichlet(c(2, 3))
      mu ~ normal(0, 5, dim = 2)
      p ~ beta(2, 1, dim = 2)
      v ~ gamma(3, 2)
      z ~ categorical(w, dim = N) |> enumerate()
      y ~ normal(mu[z], 1 / sqrt(v), observed = TRUE)
      u ~ bernoulli(p = p[z], observed = TRUE)
    })
  }
  unit <- (seq_len(4000) - 0.5) / 4000
  pos <- exp(seq(log(0.15), log(8), length.out = 4000))
  by_grid <- function(form, tilt, R) {
    m <- c(sum(R[, 1] * y) / sum(R[, 1]), sum(R[, 2] * y) / sum(R[, 2]))
    mv <- c(0.1, 0.1)
    tau <- 1
    for (it in 1:400) {
      n_k <- colSums(R)
      s_k <- colSums(R * u)
      qw <- grid_q(unit, (2 + n_k[1] - 1) * log(unit) + (3 + n_k[2] - 1) * log1p(-unit) + tilt[["w[1]"]] * unit)
      qp <- lapply(1:2, \(k) grid_q(unit, (2 + s_k[k] - 1) * log(unit) + (n_k[k] - s_k[k]) * log1p(-unit) + tilt[[sprintf("p[%d]", k)]] * unit))
      prec <- 1 / 25 + tau * n_k
      m <- (tau * colSums(R * y) + c(tilt[["mu[1]"]], tilt[["mu[2]"]])) / prec
      mv <- 1 / prec
      ss <- sum(R * (outer(y, m, "-")^2 + rep(mv, each = n))) / 2
      # 對 log v 等距的格點，所以多一個 v
      qv <- if (form == "variance") grid_q(pos, -(3 + n / 2) * log(pos) - (2 + ss) / pos + tilt[["v"]] * pos) else
        grid_q(pos, (3 + n / 2) * log(pos) - (2 + ss) * pos + tilt[["v"]] * pos)
      tau <- qv(if (form == "variance") \(v) 1 / v else identity)
      L <- outer(y, m, \(a, b) -tau / 2 * (a - b)^2) - rep(tau / 2 * mv, each = n) +
        outer(u, vapply(qp, \(q) q(log), 0)) + outer(1 - u, vapply(qp, \(q) q(\(x) log1p(-x)), 0)) + rep(c(qw(log), qw(\(x) log1p(-x))), each = n)
      R <- exp(L - apply(L, 1, max))
      R <- R / rowSums(R)
    }
    c("w[1]" = qw(identity), "w[2]" = 1 - qw(identity), "mu[1]" = m[1], "mu[2]" = m[2], "p[1]" = qp[[1]](identity), "p[2]" = qp[[2]](identity),
      v = qv(identity))
  }
  for (form in c("variance", "precision")) {
    cm <- cond_model(model(form), list(N = n, y = y, u = u))
    fit <- cond_cavi(cm, init = list(mu = c(0, 2.5)), tol = 1e-15, max_iter = 5000)
    V <- vcov(fit, "lr")
    zero <- stats::setNames(as.list(numeric(7)), rownames(V))
    base <- by_grid(form, zero, fit$weights)
    expect_equal(base[names(coef(fit))], coef(fit), tolerance = 1e-5)
    sd <- sqrt(diag(V))
    for (el in c("w[1]", "mu[2]", "p[1]", "v")) {
      h <- 0.02 / sd[[el]]
      brute <- (by_grid(form, replace(zero, el, h), fit$weights) - by_grid(form, replace(zero, el, -h), fit$weights)) / (2 * h)
      expect_lt(max(abs(brute[rownames(V)] - V[, el]) / (sd * sd[[el]])), 1e-3)
    }
  }
})

test_that("own class probabilities of an unmarked variable next to an ability are part of the derivative", {
  set.seed(2)
  N <- 80
  J <- 5
  d <- list(N = N, J = J, person = rep(1:N, each = J), item = rep(1:J, N), b0 = rep(0, J))
  z <- 1 + rbinom(N, 1, 0.5)
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] + c(-2, 2)[z[d$person]] - seq(-1, 1, length.out = J)[d$item]))
  m <- jaba.ir::jaba_model({
    w ~ beta(2, 2)
    shift ~ normal(2, 1)
    b ~ normal(b0, 2, dim = J)
    z ~ bernoulli(w, dim = N)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + shift * z[person] - b[item], observed = TRUE)
  })
  run <- \(d) cond_cavi(cond_model(m, d), tol = 1e-15, max_iter = 5000, n_nodes = 25)
  suppressWarnings({
    fit <- run(d)
    V <- vcov(fit, "lr")
    sd <- sqrt(diag(V))
    h <- 0.02 / sd[["b[2]"]]
    move <- function(s) coef(run(replace(d, "b0", list(replace(d$b0, 2, s * h * 4)))))
    brute <- (move(1) - move(-1)) / (2 * h)
  })
  expect_lt(max(abs(brute - V[, "b[2]"]) / (sd * sd[["b[2]"]])), 2e-3)
})

test_that("fixed elements are NA, and lr_se, lr_max_dim and unusable matrices are reported", {
  d <- sim_2pl(N = 50, J = 4)
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0) |> fix(a0)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, c(d, list(a0 = c(1, NA, NA, NA))))
  fit <- suppressMessages(cond_cavi(cm, lr_se = TRUE))
  expect_true(all(is.na(fit$vcov_lr["a[1]", ])))
  expect_true(all(is.finite(fit$vcov_lr[-1, -1])))
  expect_equal(summary(fit, method = "lr")$sd[1], 0)
  expect_equal(unname(confint(fit, "a[1]", method = "lr")[1, ]), c(1, 1))
  expect_message(few <- cond_cavi(cm, lr_se = TRUE, lr_max_dim = 5), "more than lr_max_dim = 5")
  expect_null(few$vcov_lr)
  expect_equal(suppressMessages(vcov(few, "lr")), fit$vcov_lr)
  short <- suppressWarnings(suppressMessages(cond_cavi(cm, max_iter = 2)))
  expect_warning(V <- vcov(short, "lr"), "did not converge. The result is NA")
  expect_true(all(is.na(V)))
  # 兩個參數只有和被決定：先驗很寬時幾乎沒有識別，但是仍然正定；先驗拿不掉，所以用很寬的
  set.seed(1)
  flat <- jaba.ir::jaba_model({ a ~ normal(0, 1e6); b ~ normal(0, 1e6); y ~ normal(a + b, 1, observed = TRUE) })
  f <- suppressWarnings(cond_cavi(cond_model(flat, list(y = rnorm(1000)))))
  expect_warning(V <- vcov(f, "lr"), "flat in one direction")
  expect_true(all(is.na(V)))
  expect_true(all(is.na(suppressWarnings(summary(f, method = "lr"))$sd)))
})

test_that("intervals respect the range of the parameter, with both methods", {
  set.seed(6)
  d <- list(y = rnorm(6, 0.3, 1), k = c(0, 0, 1, 0), x = rnorm(6))
  m <- jaba.ir::jaba_model({
    a ~ normal(0, 1, lower = 0)
    r ~ normal(0, 1, lower = -1, upper = 1)
    v ~ inv_gamma(2, 1)
    s ~ half_t(3, 1)
    p ~ beta(1, 1)
    mu ~ normal(0, s)
    y ~ normal(mu + a + r * x, sqrt(v), observed = TRUE)
    k ~ bernoulli(p = p, observed = TRUE)
  })
  fit <- cond_cavi(cond_model(m, d))
  for (method in c("mf", "lr")) {
    ci <- suppressWarnings(confint(fit, level = 0.99, method = method))
    ok <- !is.na(ci[, 1])
    expect_true(all(ci[c("a", "v", "s", "p"), 1][ok[c("a", "v", "s", "p")]] > 0))
    expect_true(ci["r", 1] > -1 && ci["r", 2] < 1 && ci["p", 2] < 1)
    expect_true(all(ci[ok, 1] < coef(fit)[ok] & coef(fit)[ok] < ci[ok, 2]))
  }
  # 換成同一個標準差時，區間就是 q 的分位數
  for (v in setdiff(names(fit$q), "r")) {
    q <- fit$q[[v]]
    if (!is.finite(q$sd)) next
    expect_equal(cavi_quantile(cavi_widen(q, q$sd), 0.9), cavi_quantile(q, 0.9), tolerance = 1e-6)
  }
  expect_output(print(summary(fit, method = "mf")), "mean-field standard deviation, which is too small.*method = \"lr\"")
  expect_equal(colnames(confint(fit)), c("2.5 %", "97.5 %"))
  expect_equal(rownames(confint(fit, "mu")), "mu")
})
