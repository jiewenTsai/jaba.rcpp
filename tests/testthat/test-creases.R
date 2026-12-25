# 估計值在參數的折點上、ML 沒讀到的參數、fix(as_data = TRUE) 的比較與命名

quietly <- \(x) suppressMessages(suppressWarnings(x))
caught <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = \(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}

test_that("marginal log-likelihood, DIC, loo and waic work with fix(as_data = TRUE) and no integrated variable", {
  set.seed(1)
  d <- list(J = 6, g = rep(1:6, each = 5), fu = c(1, NA, NA, 0.5, NA, NA))
  d$y <- rnorm(30, rnorm(6)[d$g], 0.5)
  cm <- cond_model(jaba.ir::jaba_model({
    mu ~ normal(0, 1)
    v ~ inv_gamma(3, 2)
    s ~ half_normal(1)
    u ~ normal(mu, sqrt(v), dim = J) |> fix(fu, as_data = TRUE)
    y ~ normal(u[g], s, observed = TRUE)
  }), d)
  set.seed(2)
  G <- quietly(cond_gibbs(cm, n_iter = 300, n_burn = 50))
  ll <- quietly(cond_marginal_loglik(G))
  by_hand <- vapply(1:30, \(i) stats::dnorm(d$y[i], G$draws[, sprintf("u[%d]", d$g[i])], G$draws[, "s"], log = TRUE), numeric(300))
  expect_equal(matrix(ll, nrow(ll)), by_hand[attr(ll, "draw"), ], tolerance = 1e-10)
  expect_identical(colnames(ll), sprintf("y[%d]", 1:30))
  m <- colMeans(G$draws)
  dic <- -4 * mean(rowSums(by_hand)) + 2 * sum(stats::dnorm(d$y, m[sprintf("u[%d]", d$g)], m[["s"]], log = TRUE))
  index <- quietly(cond_fit_indices(G, n_draws = 300))
  expect_true(any(abs(unlist(Filter(is.numeric, as.list(index))) - dic) < 1e-6))
  skip_if_not_installed("loo")
  expect_s3_class(quietly(loo::loo(G)), "loo")
  expect_s3_class(quietly(loo::waic(G)), "waic")
})

test_that("anova() stops when the fixed values are data in one fit only, or differ", {
  set.seed(71)
  N <- 60
  d <- list(N = N, J = 5, person = rep(1:N, 5), item = rep(1:5, each = N), fb = c(0, 0.05, 0.1, NA, NA), fc = c(0, 0.05, 0.2, NA, NA))
  d$y <- rbinom(N * 5, 1, plogis(rnorm(N)[d$person] - c(0, 0.1, 0.4, 1, -0.3)[d$item]))
  fit <- function(values, as_data) quietly(cond_ecm(cond_model(eval(bquote(jaba.ir::jaba_model({
    mb ~ normal(0, 1)
    b ~ normal(mb, 0.1, dim = J) |> fix(.(as.name(values)), as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }))), d), prior = "ml"))
  plain <- fit("fb", FALSE)
  counted <- fit("fb", TRUE)
  other <- fit("fc", TRUE)
  expect_error(anova(plain, counted), "only `counted` counts the fixed values of `b` as data")
  expect_error(anova(counted, plain), "only `counted` counts the fixed values of `b` as data")
  expect_error(anova(counted, other), "the fixed values of `b` count as data .* differ")
  expect_s3_class(anova(counted, counted), "anova")
})

test_that("prior = \"ml\": hyperparameters that the likelihood does not read give no warning about a maximum", {
  set.seed(1)
  N <- 100
  d <- list(N = N, J = 5, person = rep(1:N, 5), item = rep(1:5, each = N))
  d$y <- rbinom(N * 5, 1, plogis(rnorm(N)[d$person] - seq(-1, 1, length = 5)[d$item]))
  cm <- cond_model(jaba.ir::jaba_model({
    mb ~ normal(0, 1)
    vb ~ inv_gamma(3, 2)
    b ~ normal(mb, sqrt(vb), dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), d)
  r <- caught(cond_ecm(cm, prior = "ml"))
  expect_identical(r$w, character())
  expect_identical(r$v$values$vb, cm$values$vb)
  expect_output(print(r$v), "Not read by the likelihood, left at the starting value: mb, vb")
  expect_equal(attr(logLik(r$v), "df"), 5)
  # 真的跑到無限遠的還是要說
  d$y[d$item == 2] <- 1
  expect_match(paste(caught(cond_ecm(cond_model(cm$source$model, d), prior = "ml"))$w, collapse = " "), "b[2]", fixed = TRUE)
})

test_that("cond_se(): an estimate on a bend of a parameter has no standard error, and the others take it as known", {
  set.seed(3)
  N <- 300
  J <- 4
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- rbinom(N * J, 1, plogis(1.1 * rnorm(N)[d$person] + c(-1, 0, 0.5, 1)[d$item]))
  known <- quietly(cond_ecm(cond_model(jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + b[item], observed = TRUE)
  }), d)))
  right <- cond_se(known)$se$b
  for (slope in expression(pmin(a, 1), ifelse(a < 1, a, 1), 1 - abs(a - 0.7))) {
    fit <- quietly(cond_ecm(cond_model(eval(bquote(jaba.ir::jaba_model({
      a ~ normal(0.4, 1)
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = .(slope) * theta[person] + b[item], observed = TRUE)
    }))), d)))
    for (method in c("auto", "hessian", "louis")) for (h in c(1e-3, 1e-4)) {
      s <- caught(cond_se(fit, method = method, h = h))
      expect_match(s$w, "no standard error for a: the estimate lies on or next to a bend", all = TRUE)
      expect_identical(is.na(s$v$se_vector[["a"]]), TRUE)
      expect_equal(as.numeric(s$v$se$b), as.numeric(right), tolerance = 1e-3)
    }
    tab <- quietly(summary(fit))
    expect_true(all(is.na(tab[tab$par == "a", c("se", "z", "p", "lower", "upper")])))
    expect_true(all(is.na(quietly(confint(fit, "a")))))
  }
})

test_that("cond_se(): away from the bend nothing changes", {
  set.seed(3)
  N <- 300
  d <- list(N = N, J = 4, person = rep(1:N, 4), item = rep(1:4, each = N))
  d$y <- rbinom(N * 4, 1, plogis(0.8 * rnorm(N)[d$person] + c(-1, 0, 0.5, 1)[d$item]))
  se <- lapply(expression(a, pmin(a, 3), abs(a)), \(slope) {
    s <- caught(cond_se(quietly(cond_ecm(cond_model(eval(bquote(jaba.ir::jaba_model({
      a ~ normal(0.4, 1)
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = .(slope) * theta[person] + b[item], observed = TRUE)
    }))), d)))))
    expect_identical(s$w, character())
    s$v$se_vector
  })
  expect_equal(se[[2]], se[[1]], tolerance = 1e-4)
  expect_equal(se[[3]], se[[1]], tolerance = 1e-4)
})

test_that("on_crease() finds a bend at, and very near, the estimate and no bend in smooth functions", {
  expect_true(on_crease(\(t) -80 * pmax(-t, 0) - 0.6 * pmax(t, 0) - 2 * t^2))
  expect_true(on_crease(\(t) -5000 * pmax(-t - 4e-5, 0) - 0.6 * pmax(t + 4e-5, 0) - t^2))
  expect_true(on_crease(\(t) -1e-6 * abs(t)))
  expect_true(on_crease(\(t) -1e6 * abs(t)))
  for (scale in c(1e-6, 1, 1e6)) {
    expect_false(on_crease(\(t) -(t / scale)^2 / 2))
    expect_false(on_crease(\(t) -500 + sum(stats::dt((t / scale + c(-1, 0.2, 0.8)), 3, log = TRUE))))
  }
  expect_false(on_crease(\(t) -exp(t) + t, linear = FALSE))
  expect_false(on_crease(\(t) 0 * t))
})

test_that("cond_se(): a bend inside the step of the differences is seen, one further away does not matter", {
  set.seed(1)
  y <- rnorm(50)
  se <- function(off) {
    fit <- cond_ecm(cond_model(eval(bquote(jaba.ir::jaba_model({
      a ~ normal(0.4, 0.6)
      k ~ normal(0, 1)
      y ~ normal(k + pmax(a, .(0.4 + 0.6 * off)), 1, observed = TRUE)
    }))), list(y = y)))
    caught(cond_se(fit))
  }
  for (off in c(0.001, 0.005, 0.01)) {
    s <- se(off)
    expect_match(s$w, "a bend of the model", all = TRUE)
    expect_true(is.na(s$v$se$a))
  }
  for (off in c(0.1, 0.3)) {
    s <- se(off)
    expect_identical(s$w, character())
    expect_equal(as.numeric(s$v$se$a), 0.6, tolerance = 1e-4)
  }
})

test_that("a parameter at its maximum on a bend is not said to run away", {
  set.seed(5)
  n <- 400
  x <- rnorm(n) * 1e-6
  d <- list(n = n, x = x, cut = 0.3e6)
  d$y <- rbinom(n, 1, plogis(0.4e6 * x))
  r <- caught(cond_ecm(cond_model(jaba.ir::jaba_model({
    a ~ normal(0, 2)
    e ~ normal(0, 3e6)
    y ~ bernoulli(logit = a + ifelse(e < cut, e, cut) * x, observed = TRUE)
  }), d)))
  expect_false(any(grepl("no maximum inside the range", r$w)))
})

test_that("a scale on the flat side of pmax() starts from the size of the data", {
  set.seed(6)
  y <- 500 + 60 * rnorm(200)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 5000)
    s ~ half_normal(500)
    y ~ normal(mu, pmax(s, 20), observed = TRUE)
  })
  r <- caught(cond_ecm(cond_model(m, list(y = y)), prior = "ml"))
  expect_identical(r$w, character())
  expect_equal(r$v$values$mu, mean(y), tolerance = 1e-6)
  expect_equal(r$v$values$s, sqrt(mean((y - mean(y))^2)), tolerance = 1e-4)
  # 資料的標準差比 20 小：s 沒有作用，訊息要這樣說
  r <- caught(cond_ecm(cond_model(m, list(y = y / 60)), prior = "ml"))
  expect_match(r$w, "s has no effect on the likelihood at the last value", all = TRUE)
})

test_that("confint() of cond_cavi() stays inside the range", {
  set.seed(4)
  d <- list(J = 5, g = rep(1:5, each = 4))
  d$y <- rnorm(20, rnorm(5, 0, 0.3)[d$g], 1)
  fit <- quietly(cond_cavi(cond_model(jaba.ir::jaba_model({
    v ~ inv_gamma(1.5, 0.3)
    u ~ normal(0, sqrt(v), dim = J)
    y ~ normal(u[g], 1, observed = TRUE)
  }), d)))
  ci <- confint(fit)
  tab <- summary(fit)
  expect_equal(unname(ci), unname(as.matrix(tab[c("lower", "upper")])), tolerance = 1e-12)
  expect_gt(ci["v", 1], 0)
  expect_identical(rownames(confint(fit, "v")), "v")
})

test_that("the messages for ordered() and quadrature() with fix() say what to write, and that works", {
  set.seed(1)
  N <- 200
  J <- 4
  d <- list(N = N, J = J, K = 2, person = rep(1:N, J), item = rep(1:J, each = N), fk = rbind(c(-1, 1), NA, NA, NA), ft = c(0.5, rep(NA, N - 1)))
  d$y <- 1L + rbinom(N * J, 2, plogis(rnorm(N)[d$person]))
  expect_error(cond_model(jaba.ir::jaba_model({
    k ~ normal(0, 2, dim = c(J, K)) |> ordered() |> fix(fk)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(eta = theta[person], cutpoints = k[item, ], observed = TRUE)
  }), d), "`k` cannot have both ordered() and fix(). Leave ordered() out", fixed = TRUE)
  expect_error(cond_model(jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> fix(ft) |> quadrature()
    y ~ normal(theta[person] - b[item], 1, observed = TRUE)
  }), d), "leave the integration out and use cond_gibbs()", fixed = TRUE)
  cm <- cond_model(jaba.ir::jaba_model({
    k ~ normal(0, 2, dim = c(J, K)) |> fix(fk)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(eta = theta[person], cutpoints = k[item, ], observed = TRUE)
  }), d, inits = list(k = matrix(rep(c(-1, 1), each = J), J)), strict = FALSE)
  fit <- caught(quietly(cond_ecm(cm)))$v
  expect_true(fit$converged)
  expect_true(all(fit$values$k[, 1] < fit$values$k[, 2]))
  expect_equal(as.numeric(fit$values$k[1, ]), c(-1, 1))
})
