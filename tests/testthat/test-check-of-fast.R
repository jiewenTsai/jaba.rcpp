# 獨立檢查找到的錯誤：每一條先在修之前的版本失敗

quietly <- \(x) suppressMessages(suppressWarnings(x))
persons <- function(N = 400, J = 8, seed = 1) {
  set.seed(seed)
  list(y = rbinom(N * J, 1, plogis(0.8 * rnorm(N)[rep(1:N, J)])), person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
}
one_slope <- function(e, prior = quote(normal(0.4, 1))) {
  eval(bquote(jaba.ir::jaba_model({
    a ~ .(prior)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = .(e), observed = TRUE)
  })))
}
top <- function(f) utils::tail(f$objective, 1)
# 等距的格點上直接算的對數後驗，不用套件的積分
direct <- function(d, slope, b, a) {
  z <- seq(-8, 8, length.out = 401)
  L <- vapply(z, \(t) rowsum(stats::dbinom(d$y, 1, plogis(slope * t + b[d$item]), log = TRUE), d$person)[, 1], numeric(d$N))
  w <- log(stats::dnorm(z) / sum(stats::dnorm(z)))
  m <- L + rep(w, each = d$N)
  top <- apply(m, 1, max)
  sum(top + log(rowSums(exp(m - top)))) + stats::dnorm(a, 0.4, 1, log = TRUE) + sum(stats::dnorm(b, 0, 2, log = TRUE))
}

test_that("a slope that does not move near the starting values is still updated", {
  d <- persons()
  for (e in expression(pmin(a, 1) * theta[person] + b[item], pmin(a, 1) * (theta[person] - b[item]), ifelse(a < 1, a, 1) * theta[person] + b[item])) {
    cm <- cond_model(one_slope(e), d)
    far <- quietly(cond_ecm(cm, init = list(a = 3)))
    near <- quietly(cond_ecm(cm, init = list(a = 0.5)))
    expect_equal(far$values$a, near$values$a, tolerance = 1e-4)
    expect_equal(top(far), top(near), tolerance = 1e-7)
    expect_true(far$converged)
  }
  f <- quietly(cond_ecm(cond_model(one_slope(quote(pmin(a, 1) * theta[person] + b[item])), d), init = list(a = 3)))
  expect_equal(top(f), direct(d, min(f$values$a, 1), f$values$b, f$values$a), tolerance = 1e-6)
  expect_lt(cond_se(f)$se$a, 0.1)
  # 平滑的函數走到底也是平的：起始值在 25，模式在 1 附近
  f <- quietly(cond_ecm(cond_model(one_slope(quote(tanh(a) * theta[person] + b[item])), d), init = list(a = 25)))
  expect_equal(top(f), direct(d, tanh(f$values$a), f$values$b, f$values$a), tolerance = 1e-6)
  expect_gt(top(f), -2175)
})

test_that("normal rows update a slope that starts on its flat part", {
  d <- persons()
  set.seed(2)
  d$lt <- 1 - 0.6 * rnorm(d$N)[d$person] + rnorm(length(d$person), 0, 0.5)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 5)
    a ~ normal(0.4, 1)
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    lt ~ normal(mu - pmin(a, 1) * theta[person], s, observed = TRUE)
  })
  cm <- cond_model(m, d)
  far <- quietly(cond_ecm(cm, init = list(a = 3)))
  near <- quietly(cond_ecm(cm, init = list(a = 0.5)))
  expect_equal(unlist(far$values[c("mu", "a", "s")]), unlist(near$values[c("mu", "a", "s")]), tolerance = 1e-4)
  expect_equal(top(far), top(near), tolerance = 1e-8)
})

test_that("the variables read by a slope and by an intercept come from the expression", {
  s <- \(e, v = "theta") sort(jaba:::slope_reads(e, v))
  o <- \(e, v = "theta") sort(jaba:::offset_reads(e, v))
  expect_identical(s(quote(pmin(a, 1) * theta + b[i])), "a")
  expect_identical(o(quote(pmin(a, 1) * theta[p] + b[i])), sort(c("b", "i")))
  expect_identical(s(quote(a[i] * (theta - b[i]) / k)), sort(c("a", "i", "k")))
  expect_identical(s(quote(ifelse(z > 0, theta, 2 * theta) + m)), "z")
  expect_identical(s(quote(b[i] - 3)), character())
  # 不是仿射：全部都算
  expect_identical(s(quote(exp(k) * theta^2 + b)), sort(c("k", "b")))
  expect_true(jaba:::zero_with(quote(a * theta[p] / s), "theta"))
  expect_false(jaba:::zero_with(quote(a * theta[p] + b), "theta"))
  expect_false(jaba:::only_reads(quote(pmax(s, 0.1)), "s"))
  expect_true(jaba:::only_reads(quote(s[g[i]]), "s"))
})

test_that("a prior SD max(s, 0.1) of a curve weight is not taken as s", {
  set.seed(3)
  X <- cbind(1, rnorm(80), rnorm(80))
  d <- list(X = X, K = 3, y = drop(X %*% c(0.2, 0.3, -0.2)) + rnorm(80, 0, 0.5))
  m <- jaba.ir::jaba_model({
    s ~ half_normal(1)
    b ~ normal(0, pmax(s, 0.6), dim = K)
    k ~ half_normal(1)
    y ~ normal(X %*% b, k, observed = TRUE)
  })
  set.seed(1)
  g <- quietly(cond_gibbs(cond_model(m, d), n_iter = 6000, n_burn = 500, progress = FALSE))
  # s 的邊際後驗直接在格點上算：b 積分掉，k 逐點加總
  k <- seq(0.35, 0.75, length.out = 60)
  given_s <- function(s) {
    l <- vapply(k, \(k) {
      R <- chol(s^2 * tcrossprod(X) + diag(k^2, 80))
      -sum(log(diag(R))) - sum(backsolve(R, d$y, transpose = TRUE)^2) / 2 + dnorm(k, log = TRUE)
    }, numeric(1))
    max(l) + log(sum(exp(l - max(l))))
  }
  s <- seq(0.01, 5, by = 0.02)
  lp <- vapply(pmax(s, 0.6), given_s, numeric(1)) + dnorm(s, log = TRUE)
  w <- exp(lp - max(lp))
  expect_equal(mean(g$draws[, "s"] < 0.6), sum(w[s < 0.6]) / sum(w), tolerance = 0.06)
})

test_that("a joint move is refused when a term that is 0 now can break it later", {
  set.seed(3)
  d <- list(N = 100, J = 5, person = rep(1:100, 5), item = rep(1:5, each = 100))
  d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person]))
  moves <- function(e) {
    m <- eval(bquote(jaba.ir::jaba_model({
      k ~ normal(0, 1)
      b ~ normal(0, 2, dim = J)
      mu ~ normal(0, 2)
      theta ~ normal(mu, 1, dim = N)
      y ~ bernoulli(logit = .(e), observed = TRUE)
    })))
    cm <- cond_model(m, d)
    length(jaba:::group_moves(cm, cond_plan(cm)))
  }
  expect_gt(moves(quote(theta[person] - b[item] + k)), 0)
  expect_identical(moves(quote(theta[person] - b[item] + pmax(k - 5, 0) * theta[person])), 0L)
})

test_that("a power, a repeated factor and a product of three slopes have a sensible size", {
  d <- persons()
  size <- \(m, d2 = d) unlist(jaba:::param_sizes(cond_model(m, d2))$size[c("a", "k1", "k2", "k3")])
  for (e in expression(a^3 * theta[person] + b[item], a * a * a * theta[person] + b[item], theta[person] / a + b[item], a^-2 * theta[person] + b[item])) {
    s <- size(one_slope(e))
    expect_true(all(s > 0.1 & s < 10))
  }
  m <- jaba.ir::jaba_model({
    k1 ~ normal(0.5, 1)
    k2 ~ normal(0.5, 1)
    k3 ~ normal(0.5, 1)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = k1 * k2 * k3 * theta[person] + b[item], observed = TRUE)
  })
  s <- size(m)
  expect_true(all(s > 0.1 & s < 10))
  # 三個相乘的大小等於 theta 那一項的大小，和資料的單位一起變
  m2 <- jaba.ir::jaba_model({
    k1 ~ normal(1, 1)
    k2 ~ normal(1, 1)
    k3 ~ normal(1, 1)
    s ~ half_normal(1)
    w ~ normal(k1 * k2 * k3 * x, s, observed = TRUE)
  })
  set.seed(1)
  x <- runif(200, 1, 2)
  one <- prod(size(m2, list(w = x + rnorm(200), x = x)))
  big <- prod(size(m2, list(w = 1e6 * (x + rnorm(200)), x = x)))
  expect_equal(big / one, 1e6, tolerance = 0.5)
})

test_that("a^3 reaches its maximum and gives no false warning", {
  d <- persons()
  for (init in list(list(a = 0.5), NULL)) {
    f <- expect_no_warning(cond_ecm(cond_model(one_slope(quote(a^3 * theta[person] + b[item])), d), init = init))
    expect_equal(f$values$a, 0.9153, tolerance = 1e-3)
    expect_equal(top(f), direct(d, f$values$a^3, f$values$b, f$values$a), tolerance = 1e-6)
    expect_true(is.finite(expect_no_warning(cond_se(f))$se$a))
  }
})

test_that("cond_se() gives NA in a flat direction, the same on every call and for every method", {
  set.seed(11)
  N <- 300
  J <- 6
  th <- rnorm(N)
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
  d$y <- rbinom(N * J, 1, plogis(th[d$person]))
  all_se <- function(m, method, na, ok) {
    f <- expect_no_warning(cond_ecm(cond_model(m, d), prior = "ml"))
    expect_true(f$converged)
    out <- lapply(method, \(w) {
      expect_warning(s <- cond_se(f, method = w), "do not identify", class = "jaba_not_identified")
      expect_true(all(is.na(unlist(s$se[na]))))
      expect_true(all(is.finite(unlist(s$se[ok]))))
      unlist(s$se[ok])
    })
    expect_identical(out[[1]], out[[2]])
    for (x in out[-1]) expect_equal(x, out[[1]], tolerance = 0.15)
  }
  every <- c("auto", "auto", "louis", "hessian", "xpd", "sandwich")
  all_se(jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    mu ~ normal(0, 1)
    s ~ half_normal(2)
    theta ~ normal(mu, s, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), every, c("b", "mu"), "s")
  all_se(jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ half_normal(2)
    theta ~ normal(0, s, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  }), every, c("a", "s"), "b")
  t2 <- rnorm(N)
  L <- cbind(c(1, 0.8, 0.9, 0, 0, 0), c(0, 0, 0, 1, 0.8, 0.7))
  d$yy <- as.vector(cbind(th, t2) %*% t(L) + matrix(rnorm(N * J, 0, 0.6), N))
  # 沒有轉軸的二因素模型：格點讓平的方向看起來有曲率
  all_se(jaba.ir::jaba_model({
    mu ~ normal(0, 5, dim = J)
    l1 ~ normal(0, 1, dim = J)
    l2 ~ normal(0, 1, dim = J)
    s ~ half_normal(2, dim = J)
    t1 ~ normal(0, 1, dim = N) |> quadrature()
    t2 ~ normal(0, 1, dim = N) |> quadrature()
    yy ~ normal(mu[item] + l1[item] * t1[person] + l2[item] * t2[person], s[item], observed = TRUE)
  }), c("auto", "auto", "xpd"), c("l1", "l2"), c("mu", "s"))
})

test_that("the Hamiltonian move is used only when a gradient is cheap enough", {
  set.seed(5)
  N <- 9
  b <- cbind(rnorm(N, 1), rnorm(N, 0.5))
  d <- list(person = rep(1:N, 4), occ = rep(1:4, each = N), time = 0:3, N = N, I2 = diag(2))
  d$y <- b[cbind(d$person, 1)] + b[cbind(d$person, 2)] * d$time[d$occ] + rnorm(4 * N, 0, 0.5)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 2, dim = 2)
    Phi ~ inv_wishart(nu = 4, Sigma = I2)
    psi ~ inv_gamma(2, 1)
    b ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
    y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
  })
  set.seed(1)
  g <- quietly(cond_gibbs(cond_model(m, d), collapse = TRUE, n_iter = 40, n_burn = 20, n_weights = 0, progress = FALSE))
  expect_identical(g$moves[["hamiltonian"]], 0)
})

test_that("collapse = TRUE refuses a quantile model at once", {
  set.seed(6)
  d <- cond_simulate(rt_model("cross"), rt_design(20, 3), at = list(a = 1.2, b = c(-1, 0, 0.3), lambda = 3.5, sigma2 = 0.04, rho = 0.2, v = 0.5))
  cm <- cond_model(rt_model("cross", quantile = 0.25), d)
  expect_error(cond_gibbs(cm, collapse = TRUE, n_iter = 5, n_burn = 5, progress = FALSE), "too coarse for them. Use collapse = FALSE", fixed = TRUE)
})

test_that("elements on the bounds of the user give no warning, and the default start moves inside them", {
  set.seed(7)
  N <- 150
  J <- 6
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] * c(1, 1.5, 0.7, 2, 1, 0.3)[d$item] + c(-1, 0, 1, 0.5, 0, -0.5)[d$item]))
  m <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] + b[item], observed = TRUE)
  })
  cm <- cond_model(m, d)
  box <- list(a = c(0.8, 1.2), b = c(-0.5, 0.5))
  given <- expect_no_warning(cond_ecm(cm, prior = "ml", bounds = box, init = list(a = rep(1, J), b = rep(0, J))))
  expect_gt(length(given$at_bounds), 3)
  # 模型的預設起始值 a = 1 在 (1.5, 3) 外面，沒有人給過它
  own <- quietly(cond_ecm(cm, prior = "ml", bounds = box))
  expect_equal(top(own), top(given), tolerance = 1e-7)
  part <- quietly(cond_ecm(cm, prior = "ml", bounds = list(a = c(1.5, 3)), init = list(b = rep(0, J))))
  expect_true(all(part$values$a >= 1.5 & part$values$a <= 3))
  expect_error(cond_ecm(cm, bounds = box, init = list(a = rep(2, J))), "strictly inside")
})

test_that("a response stored as a factor is named as the problem", {
  d <- persons(20, 3)
  m <- one_slope(quote(a * theta[person] + b[item]))
  d$y <- factor(d$y)
  expect_error(cond_model(m, d), "`y` is a factor (levels 0, 1)", fixed = TRUE)
  expect_error(cond_model(m, d), "y = as.numeric(as.character(y))", fixed = TRUE)
  d$y <- factor(ifelse(d$y == "1", "right", "wrong"))
  expect_error(cond_model(m, d), "y == \"wrong\"", fixed = TRUE)
})

test_that("cond_cavi() of a random intercept model prints no R warning about lengths", {
  set.seed(1)
  d <- list(g = rep(1:20, each = 5), G = 20)
  d$y <- rnorm(20)[d$g] + rnorm(100)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 5)
    tau ~ half_t(3, 1)
    s2 ~ inv_gamma(2, 1)
    u ~ normal(0, tau, dim = G)
    y ~ normal(mu + u[g], sqrt(s2), observed = TRUE)
  })
  expect_no_warning(cond_cavi(cond_model(m, d)))
})

test_that("a step that writes the weights stops with a message", {
  d <- persons(40, 4)
  cm <- cond_model(one_slope(quote(a * theta[person] + b[item])), d)
  s <- cond_setup(cm, method = "ecm")
  s <- add_step(s, "flat weights", \(ctx) ctx$weights[] <- 1 / ncol(ctx$weights))
  expect_error(quietly(cond_fit(s)), "weights are read-only")
})

test_that("the limits of a ready-made model give no note about draws", {
  set.seed(6)
  d <- cond_simulate(rt_model("null"), rt_design(20, 3), at = list(a = 1, b = 0, lambda = 3.5, sigma2 = 0.04, cc = 0.1, v = 0.05))
  g <- quietly(cond_gibbs(cond_model(rt_model("null"), d), n_iter = 30, n_burn = 10, progress = FALSE))
  expect_no_message(cond_derived(g))
  expect_message(cond_derived(g, r = cc / sqrt(cc^2 + v), limits = list(r = c(-1, 1))), "not used for draws")
})

test_that("a jump that is closed at the starting value is still found", {
  set.seed(1)
  d <- list(N = 60, J = 4, person = rep(1:60, 4), item = rep(1:4, each = 60), y = rbinom(240, 1, 0.5))
  fit <- function(e, start) {
    m <- eval(bquote(jaba.ir::jaba_model({
      a ~ normal(1, 1)
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = .(e) - b[item], observed = TRUE)
    })))
    cm <- cond_model(m, d)
    cm$values$a <- start
    quietly(cond_ecm(cm))
  }
  for (start in c(1, 1.5)) expect_error(fit(quote(ifelse(theta[person] > 0.5, a, 1)), start), "jumps at some value")
  # 接得起來的折點還是可以算
  expect_true(is.finite(fit(quote(ifelse(theta[person] > a, a, theta[person])), 1)$values$a))
})

test_that("a nearly collinear polynomial still climbs to the maximum", {
  set.seed(4)
  z <- rnorm(200)
  x <- 2005 + 9 * z
  y <- rpois(200, exp(1 + 0.4 * z - 0.2 * z^2))
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 1000)
    b1 ~ normal(0, 1000)
    b2 ~ normal(0, 1000)
    y ~ poisson(log = b0 + b1 * x + b2 * x^2, observed = TRUE)
  })
  # 起始值的曲線在 z 的尺度上是 0.5 - 0.5 z^2
  init <- list(b0 = 0.5 - 0.5 * (2005 / 9)^2, b1 = 2005 / 81, b2 = -0.5 / 81)
  f <- quietly(cond_ecm(cond_model(m, list(x = x, y = y)), prior = "ml", init = init))
  g <- glm(y ~ z + I(z^2), family = poisson)
  expect_true(f$converged)
  expect_equal(tail(f$objective, 1), as.numeric(logLik(g)), tolerance = 1e-6)
})
