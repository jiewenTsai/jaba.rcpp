# fix()：固定的元素預設不是先驗的資料，as_data = TRUE 才算。對照手推的條件分配與數值積分的邊際概似

held_model <- function(as_data) {
  eval(bquote(jaba.ir::jaba_model({
    mu ~ normal(0, 2)
    s2 ~ inv_gamma(3, 2)
    b ~ normal(mu, sqrt(s2), dim = J) |> fix(fb, as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })))
}

held_data <- local({
  set.seed(12)
  N <- 60
  J <- 5
  b <- c(-1, -0.4, 0.1, 0.6, 1.4)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = person, item = item, y = stats::rbinom(N * J, 1, stats::plogis(stats::rnorm(N)[person] - b[item])),
    fb = c(-1, NA, NA, 0.6, NA))
})

# 每個人的邊際概似：數值積分，不用 jaba 的節點
held_marginal <- function(b, d = held_data) {
  Y <- matrix(d$y, d$N)
  sum(vapply(seq_len(d$N), \(i) log(stats::integrate(\(t) vapply(t, \(x) prod(stats::dbinom(Y[i, ], 1, stats::plogis(x - b))) * stats::dnorm(x), 0),
    -9, 9, rel.tol = 1e-10)$value), 0))
}

log_ig <- function(x, shape, rate) shape * log(rate) - lgamma(shape) - (shape + 1) * log(x) - rate / x

quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("the full conditionals read the free elements only, and all elements with as_data = TRUE", {
  free <- is.na(held_data$fb)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    plan <- cond_plan(cm)
    v <- cm$values
    v$mu[] <- 0.4
    v$s2[] <- 0.8
    v$b[free] <- c(-0.3, 0.2, 1.1)
    in_use <- if (as_data) rep(TRUE, 5) else free
    # mu | b, s2：n 個常態觀測值與先驗 N(0, 2)
    part <- normal_conditional(cm, plan$mu, v, list())
    P <- 1 / 4 + sum(in_use) / 0.8
    expect_equal(as.numeric(part$prec), P, tolerance = 1e-12)
    expect_equal(as.numeric(part$num), sum(v$b[in_use]) / 0.8, tolerance = 1e-12)
    # s2 | b, mu：IG(3 + n / 2, 2 + SS / 2)
    part <- gamma_conditional(cm, plan$s2, v)
    expect_equal(as.numeric(part$shape), 3 + sum(in_use) / 2, tolerance = 1e-12)
    expect_equal(as.numeric(part$rate), 2 + sum((v$b[in_use] - 0.4)^2) / 2, tolerance = 1e-12)
    expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
  }
})

test_that("cond_ecm(): the objective, logLik(), AIC(), BIC() and nobs() agree with numerical integration", {
  free <- is.na(held_data$fb)
  prior_b <- \(b, mu, s2) stats::dnorm(b, mu, sqrt(s2), log = TRUE)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    fit <- quiet(cond_ecm(cm, n_nodes = 41, tol = 1e-10))
    v <- fit$values
    expect_equal(as.numeric(v$b[!free]), held_data$fb[!free])
    held <- if (as_data) sum(prior_b(v$b[!free], v$mu, v$s2)) else 0
    ll <- held_marginal(v$b) + held
    hyper <- stats::dnorm(v$mu, 0, 2, log = TRUE) + log_ig(v$s2, 3, 2)
    expect_equal(utils::tail(fit$objective, 1), as.numeric(ll + sum(prior_b(v$b[free], v$mu, v$s2)) + hyper), tolerance = 1e-8)
    expect_equal(as.numeric(logLik(fit)), as.numeric(ll), tolerance = 1e-8)
    expect_equal(attr(logLik(fit), "df"), 5)
    expect_equal(nobs(fit), 60)
    expect_equal(AIC(fit), 2 * 5 - 2 * as.numeric(ll), tolerance = 1e-8)
    expect_equal(BIC(fit), log(60) * 5 - 2 * as.numeric(ll), tolerance = 1e-8)
    # 眾數滿足兩個一階條件：mu 與 s2 的封閉形式
    x <- if (as_data) v$b else v$b[free]
    expect_equal(as.numeric(v$mu), sum(x) / v$s2 / (1 / 4 + length(x) / v$s2), tolerance = 1e-5)
    expect_equal(as.numeric(v$s2), (2 + sum((x - v$mu)^2) / 2) / (3 + length(x) / 2 + 1), tolerance = 1e-5)
  }
})

test_that("prior = \"ml\" reads the fixed values only with as_data = TRUE", {
  free <- is.na(held_data$fb)
  no <- quiet(cond_ecm(cond_model(held_model(FALSE), held_data), prior = "ml", n_nodes = 41, tol = 1e-10))
  yes <- quiet(cond_ecm(cond_model(held_model(TRUE), held_data), prior = "ml", n_nodes = 41, tol = 1e-10))
  expect_equal(no$values$b, yes$values$b, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(no)), held_marginal(no$values$b), tolerance = 1e-8)
  # mu 與 s2 只在先驗裡，概似不讀它們
  expect_equal(attr(logLik(no), "df"), 3)
  x <- held_data$fb[!free]
  expect_equal(as.numeric(yes$values$mu), mean(x), tolerance = 1e-6)
  expect_equal(as.numeric(yes$values$s2), mean((x - mean(x))^2), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(yes)), held_marginal(yes$values$b) + sum(stats::dnorm(x, mean(x), sqrt(yes$values$s2), log = TRUE)), tolerance = 1e-8)
  expect_equal(attr(logLik(yes), "df"), 5)
  expect_equal(nobs(yes), 60)
  # 標準誤：mu 的是 sqrt(s2 / n)，題目難度的兩個模型相同，固定的元素沒有
  a <- cond_se(no)$se
  b <- cond_se(yes)$se
  expect_equal(as.numeric(b$mu), sqrt(as.numeric(yes$values$s2) / 2), tolerance = 1e-4)
  expect_equal(as.numeric(b$s2), sqrt(2 / 2) * as.numeric(yes$values$s2), tolerance = 1e-4)
  expect_equal(a$b, b$b, tolerance = 1e-4)
  expect_true(all(is.na(a$b[!free])) && all(is.finite(a$b[free])) && is.na(a$mu))
  num <- -stats::optimHess(no$values$b[free], \(x) held_marginal(replace(as.numeric(no$values$b), which(free), x)), control = list(ndeps = rep(1e-3, 3)))
  expect_equal(as.numeric(a$b[free]), sqrt(diag(solve(num))), tolerance = 1e-3)
})

test_that("tests of a fit: score tests stop with as_data = TRUE, the Lagrange multiplier test does not change", {
  no <- quiet(cond_ecm(cond_model(held_model(FALSE), held_data), prior = "ml", tol = 1e-9))
  yes <- quiet(cond_ecm(cond_model(held_model(TRUE), held_data), prior = "ml", tol = 1e-9))
  z <- rep(0:1, 30)
  expect_equal(ncol(sandwich::estfun(no)), 3)
  expect_lt(max(abs(colSums(sandwich::estfun(no)))), 1e-3)
  expect_equal(nrow(as.data.frame(quiet(cond_score_test(no, z, pars = "b[2]")))) > 0, TRUE)
  expect_error(quiet(cond_score_test(yes, z)), "as_data = TRUE", fixed = TRUE)
  lm_of <- \(f) as.data.frame(cond_lm_test(f, add = y ~ delta[item] * z[person], data = list(z = z), information = "observed"))
  expect_equal(lm_of(no)$statistic, lm_of(yes)$statistic, tolerance = 1e-3)
})

test_that("cond_gibbs(): both samplers agree with a grid over the hyperparameters", {
  # 沒有作答資料時只剩先驗：固定的元素不算資料，(mu, s2) 就是先驗；算資料時是兩個觀測值的事後分配
  d <- held_data
  m <- function(as_data) eval(bquote(jaba.ir::jaba_model({
    mu ~ normal(0, 2)
    b ~ normal(mu, 0.5, dim = J) |> fix(fb, as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })))
  free <- is.na(d$fb)
  # 三個自由難度的後驗：每個 mu 下對 b 積分沒有封閉形式，用拉普拉斯近似的重要性抽樣當對照
  Y <- matrix(d$y, d$N)
  grid <- seq(-6, 6, length.out = 61)
  w <- stats::dnorm(grid) / sum(stats::dnorm(grid))
  marg <- function(b) {
    p <- stats::plogis(outer(grid, b, "-"))
    sum(log(as.vector(exp(Y %*% t(log(p)) + (1 - Y) %*% t(log(1 - p))) %*% w)))
  }
  for (as_data in c(FALSE, TRUE)) {
    x <- d$fb[!free]
    lp <- function(u) {
      b <- replace(d$fb, which(free), u[2:4])
      marg(b) + stats::dnorm(u[1], 0, 2, log = TRUE) + sum(stats::dnorm(if (as_data) b else b[free], u[1], 0.5, log = TRUE))
    }
    top <- stats::optim(c(0, 0, 0, 0), \(u) -lp(u), method = "BFGS", hessian = TRUE)
    set.seed(3)
    R <- chol(solve(top$hessian))
    Z <- matrix(stats::rt(4 * 8000, 8), ncol = 4)
    U <- sweep(Z %*% R, 2, top$par, "+")
    lw <- apply(U, 1, lp) - rowSums(stats::dt(Z, 8, log = TRUE))
    iw <- exp(lw - max(lw))
    ref <- colSums(iw * U) / sum(iw)
    ref_sd <- sqrt(colSums(iw * sweep(U, 2, ref)^2) / sum(iw))
    cm <- cond_model(m(as_data), d)
    for (collapse in c(FALSE, TRUE)) {
      set.seed(4)
      g <- quiet(cond_gibbs(cm, n_iter = 6000, n_burn = 500, collapse = collapse))
      D <- g$draws[, c("mu", "b[2]", "b[3]", "b[5]")]
      expect_lt(max(abs(colMeans(D) - ref) / ref_sd), 0.12)
      expect_lt(max(abs(apply(D, 2, stats::sd) / ref_sd - 1)), 0.08)
      expect_true(all(g$draws[, "b[1]"] == -1) && all(g$draws[, "b[4]"] == 0.6))
    }
  }
})

test_that("cond_cavi() reads the same data", {
  m <- function(as_data) eval(bquote(jaba.ir::jaba_model({
    mu ~ normal(0, 3)
    b ~ normal(mu, 2, dim = 4) |> fix(fb, as_data = .(as_data))
    y ~ normal(b[g], 1, observed = TRUE)
  })))
  set.seed(5)
  d <- list(g = rep(1:4, 6), fb = c(3, NA, 4, NA))
  d$y <- stats::rnorm(24, c(3, 0, 4, 1)[d$g])
  for (as_data in c(FALSE, TRUE)) {
    fit <- quiet(cond_cavi(cond_model(m(as_data), d)))
    q <- fit$q
    b <- q$b$mean[c(2, 4)]
    prec <- 1 / 9 + (if (as_data) 4 else 2) / 4
    expect_equal(q$mu$mean, (sum(b) + (if (as_data) 7 else 0)) / 4 / prec, tolerance = 1e-6)
    expect_equal(q$mu$sd, 1 / sqrt(prec), tolerance = 1e-8)
    expect_equal(q$b$mean[c(1, 3)], c(3, 4))
    expect_equal(q$b$sd[c(1, 3)], c(0, 0))
    expect_equal(coef(fit)[["b[1]"]], 3)
  }
  # 變異數只固定一部分
  v <- quiet(cond_cavi(cond_model(jaba.ir::jaba_model({
    s2 ~ inv_gamma(3, 2, dim = 4) |> fix(fv)
    y ~ normal(1, sqrt(s2[g]), observed = TRUE)
  }), c(d["g"], list(y = d$y, fv = c(1, NA, NA, 2))))))
  ss <- as.vector(rowsum((d$y - 1)^2, d$g))
  expect_equal(unname(coef(v)), c(1, (2 + ss[2:3] / 2) / (3 + 3 - 1), 2), tolerance = 1e-6)
})

test_that("a variable with all elements fixed keeps its name in tables, draws and derived quantities", {
  m <- function(as_data) eval(bquote(jaba.ir::jaba_model({
    la ~ normal(0, 1)
    a ~ lognormal(la, 0.5, dim = J) |> fix(a0, as_data = .(as_data))
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })))
  a0 <- c(1, 0.8, 1.2, 1, 1.5)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(m(as_data), c(held_data, list(a0 = a0)))
    expect_false("a" %in% names(cond_plan(cm)))
    expect_output(print(cm), "a: 5 (all fixed)", fixed = TRUE)
    fit <- quiet(cond_ecm(cm))
    n <- if (as_data) 5 else 0
    # log a0 是 la 的 n 個常態觀測值
    expect_equal(coef(fit)[["la"]], sum(log(a0)) * (n > 0) / 0.25 / (1 + n / 0.25), tolerance = 1e-6)
    expect_equal(as.numeric(cond_se(fit)$se$la), 1 / sqrt(1 + n / 0.25), tolerance = 1e-4)
    expect_equal(unname(coef(fit)[sprintf("a[%d]", 1:5)]), a0)
    expect_equal(attr(logLik(fit), "df"), 6)
    s <- as.data.frame(summary(fit))
    expect_true(all(is.na(s$se[startsWith(s$par, "a[")])))
    expect_equal(cond_derived(fit, r = a[5] / a[2])$estimate, 1.5 / 0.8)
    set.seed(6)
    g <- quiet(cond_gibbs(cm, n_iter = 3000, n_burn = 100, monitor = c("la", "a", "b")))
    expect_equal(unname(g$draws[7, sprintf("a[%d]", 1:5)]), a0)
    expect_lt(abs(mean(g$draws[, "la"]) - coef(fit)[["la"]]), 0.08)
    expect_lt(abs(stats::sd(g$draws[, "la"]) * sqrt(1 + n / 0.25) - 1), 0.08)
    expect_error(set_step(cond_setup(cm, "gibbs"), "a", function(ctx) NULL), "holds all elements")
  }
})

test_that("every fit prints which rule was used, once", {
  no <- cond_model(held_model(FALSE), held_data)
  yes <- cond_model(held_model(TRUE), held_data)
  notes <- function(expr) {
    out <- character()
    withCallingHandlers(suppressWarnings(expr), message = \(m) {
      if (grepl("fix(", conditionMessage(m), fixed = TRUE)) out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    out
  }
  runs <- list(\(cm) cond_ecm(cm), \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5), \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE),
    \(cm) cond_cavi(cm), \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5, chains = 2), \(cm) cond_newton(cm))
  for (run in runs) {
    a <- notes(run(no))
    expect_length(a, 1)
    expect_match(a, "do not count as data for `mu`, `s2`", fixed = TRUE)
    b <- notes(run(yes))
    expect_length(b, 1)
    expect_match(b, "the fixed values count as data for `mu`, `s2`", fixed = TRUE)
  }
  expect_output(print(quiet(cond_ecm(no))), "do not count as data")
  expect_output(print(yes), "count as data")
})

test_that("simulated data keep the fixed values, and the samplers pass the joint tests", {
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    s <- cond_simulate(cm)
    expect_equal(as.numeric(s$b[c(1, 4)]), c(-1, 0.6))
    new <- cond_simulate(held_model(as_data), held_data, at = list(mu = 1, s2 = 1))
    expect_equal(as.numeric(attr(new, "truth")$b[c(1, 4)]), c(-1, 0.6))
    expect_false(any(grepl("_fixed", names(new))))
    small <- held_data
    keep <- small$person <= 8
    small[c("person", "item", "y")] <- lapply(small[c("person", "item", "y")], `[`, keep)
    small$N <- 8
    set.seed(7)
    g <- quiet(cond_geweke(cond_model(held_model(as_data), small), n_iter = 6000, n_forward = 6000))
    expect_true(all(g$passed))
    expect_false(any(grepl("b[1]", g$check, fixed = TRUE)))
    study <- quiet(cond_simstudy(held_model(as_data), held_data, at = list(mu = 0, s2 = 1), n_rep = 1))
    expect_true(all(is.na(study$error)))
  }
  set.seed(8)
  small$N <- 8
  r <- quiet(cond_sbc(cond_model(held_model(TRUE), small), n_rep = 20, n_draws = 9, fit = \(cm) cond_gibbs(cm, n_iter = 60, n_burn = 40)))
  expect_true(all(r$p.holm > 1e-4))
})

test_that("callbacks and own steps see the fixed values and cannot move them", {
  cm <- cond_model(held_model(FALSE), held_data)
  seen <- NULL
  cb <- cond_callback(on_iter_end = function(ctx) {
    seen <<- rbind(seen, ctx$values$b)
    ctx$values$b[] <- ctx$values$b + 0.01
  })
  fit <- quiet(cond_fit(cond_setup(cm, "gibbs"), n_iter = 10, n_burn = 5, callbacks = list(cb)))
  expect_true(all(seen[, 1] == -1) && all(seen[, 4] == 0.6))
  expect_true(all(fit$draws[, "b[1]"] == -1))
  own <- set_step(cond_setup(cm, "gibbs"), "b", function(ctx) ctx$values$b <- ctx$values$b + stats::rnorm(5, 0, 0.1))
  expect_equal(own$plan$b$free, is.na(held_data$fb))
  fit <- quiet(cond_fit(own, n_iter = 10, n_burn = 5))
  expect_true(all(fit$draws[, "b[4]"] == 0.6) && stats::sd(fit$draws[, "b[2]"]) > 0)
  start <- quiet(cond_start(cm))
  expect_equal(as.numeric(start$b[c(1, 4)]), c(-1, 0.6))
  expect_equal(nrow(quiet(cond_scores(cond_ecm(cm)))), 60)
})

test_that("multi_normal(): some elements of a row are fixed", {
  R0 <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3)
  set.seed(9)
  n <- 12
  fx <- matrix(NA_real_, n, 3)
  fx[1:4, 1] <- stats::rnorm(4)
  fx[5:6, ] <- stats::rnorm(6)
  y <- stats::rnorm(n * 3)
  d <- list(N = n, i = rep(1:n, 3), k = rep(1:3, each = n), R0 = R0, fx = fx, y = y)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 1, dim = 3)
    x ~ multi_normal(mu, R0, dim = N) |> fix(fx)
    y ~ normal(x[i, k], 0.8, observed = TRUE)
  })
  cm <- cond_model(m, d)
  expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
  # 全部是常態：(mu, 自由的 x) 的聯合精確度手寫，自由的元素用它自己的邊際分配
  free <- is.na(fx)
  id <- matrix(0, n, 3)
  id[free] <- 3 + seq_len(sum(free))
  Q <- diag(c(1, 1, 1, rep(1 / 0.64, sum(free))))
  h <- c(0, 0, 0, matrix(y, n)[free] / 0.64)
  for (r in seq_len(n)) {
    o <- which(free[r, ])
    if (length(o) == 0) next
    P <- solve(R0[o, o])
    A <- matrix(0, length(o), ncol(Q))
    A[cbind(seq_along(o), id[r, o])] <- 1
    A[cbind(seq_along(o), o)] <- -1
    Q <- Q + t(A) %*% P %*% A
  }
  V <- solve(Q)
  mean <- drop(V %*% h)
  set.seed(10)
  g <- quiet(cond_gibbs(cm, n_iter = 8000, n_burn = 200))
  D <- g$draws[, c(sprintf("mu[%d]", 1:3), sprintf("x[%d]", which(free)))]
  expect_lt(max(abs(colMeans(D) - mean) / sqrt(diag(V))), 0.1)
  expect_lt(max(abs(apply(D, 2, stats::sd) / sqrt(diag(V)) - 1)), 0.06)
  expect_equal(unname(g$draws[3, sprintf("x[%d]", which(!free))]), fx[!free])
  # 眾數與對數密度
  fit <- quiet(cond_ecm(cm, tol = 1e-12))
  expect_equal(c(fit$values$mu, fit$values$x[free]), mean, tolerance = 1e-4)
  row_lp <- sum(vapply(which(rowSums(free) > 0), \(r) {
    o <- which(free[r, ])
    e <- fit$values$x[r, o] - fit$values$mu[o]
    -0.5 * (length(o) * log(2 * pi) + as.numeric(determinant(R0[o, o, drop = FALSE])$modulus) + sum(e * solve(R0[o, o], e)))
  }, 0))
  ll <- sum(stats::dnorm(y, fit$values$x[cbind(d$i, d$k)], 0.8, log = TRUE))
  expect_equal(utils::tail(fit$objective, 1), ll + row_lp + sum(stats::dnorm(fit$values$mu, log = TRUE)), tolerance = 1e-8)
})

test_that("classes and probability vectors: fixed elements", {
  set.seed(11)
  z <- rep(1:2, each = 15)
  d <- list(N = 30, a = c(1, 1), cc = c(2, 1, 1), y = NULL, zf = replace(rep(NA, 30), c(1:6, 16:18), c(rep(1, 6), rep(2, 3))),
    pf = rbind(c(0.6, 0.3, 0.1), NA))
  d$y <- vapply(z, \(k) sample(3, 1, prob = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.2, 0.7))[k, ]), 1L)
  for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.ir::jaba_model({
      w ~ dirichlet(a)
      p ~ dirichlet(cc, dim = 2) |> fix(pf, as_data = .(as_data))
      z ~ categorical(w, dim = N) |> fix(zf, as_data = .(as_data))
      y ~ categorical(p[z, ], observed = TRUE)
    })))
    cm <- cond_model(m, d)
    plan <- cond_plan(cm)
    v <- cm$values
    v$z[] <- z
    counts <- tabulate(if (as_data) z else z[is.na(d$zf)], 2)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$w, v)), 1 + counts)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$p, v))[c(2, 4, 6)], d$cc + tabulate(d$y[z == 2], 3))
    expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
    g <- quiet(cond_gibbs(cm, n_iter = 20, n_burn = 5))
    expect_equal(unname(g$draws[4, c("p[1]", "p[3]", "p[5]")]), c(0.6, 0.3, 0.1))
  }
})

test_that("one free element: the SD of the prior goes to 0 and the fit says so", {
  set.seed(13)
  d <- list(x = stats::rnorm(40), fb = c(NA, 0.5))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(40)
  m <- function(as_data) eval(bquote(jaba.ir::jaba_model({
    m ~ normal(0, 1)
    tb ~ half_t(3, 1)
    b ~ normal(m, tb, dim = 2) |> fix(fb, as_data = .(as_data))
    y ~ normal(b[1] + b[2] * x, 1, observed = TRUE)
  })))
  expect_warning(suppressMessages(fit <- cond_ecm(cond_model(m(FALSE), d))), "count the fixed values with fix(as_data = TRUE)", fixed = TRUE)
  expect_false(fit$converged)
})

test_that("the drawing of a model shows the fixed elements", {
  d <- list(N = 4, J = 3, person = rep(1:4, 3), item = rep(1:3, each = 4), y = rep(0:1, 6), fa = c(1, 1, 1.5), fb = c(0, NA, NA))
  m <- function(as_data) eval(bquote(jaba.ir::jaba_model({
    m ~ normal(0, 1)
    a ~ lognormal(m, 0.5, dim = J) |> fix(fa, as_data = .(as_data))
    b ~ normal(0, 1.5, dim = J) |> fix(fb)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })))
  for (view in c("plan", "dag", "moral")) for (as_data in c(FALSE, TRUE)) {
    x <- model_graph_data(cond_model(m(as_data), d), view)
    expect_match(x$nodes$label[x$nodes$id == "b"], "1 of 3 fixed")
    expect_identical(x$nodes$label[x$nodes$id == "a"], "a [3]\nfixed")
    expect_identical(x$edges$to[x$edges$from == "a"], "y")
    expect_identical("a_fixed" %in% x$nodes$id, as_data)
    expect_identical(any(x$edges$from == "m"), as_data)
  }
  expect_match(cond_mermaid(cond_model(m(FALSE), d)), "a [3]<br/>fixed", fixed = TRUE)
})
