# Checks at kinks, very small random slopes, kinks in the user's functions, parameters multiplied by 0, flat pieces

quietly <- \(x) suppressMessages(suppressWarnings(x))
caught <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = \(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}

rasch_slope <- function(slope, extra = list()) {
  set.seed(3)
  N <- 300
  J <- 6
  d <- list(N = N, J = J, p = rep(1:N, J), it = rep(1:J, each = N))
  th <- rnorm(N)
  d$z <- rnorm(N)
  w <- 0.7 * d$z + 0.7 * rnorm(N)
  noise <- rnorm(N)
  d$y <- rbinom(N * J, 1, plogis(th[d$p] + 1.3 * d$z[d$p] - seq(-1, 1, length = J)[d$it]))
  m <- eval(bquote(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    a ~ normal(0.5, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[p] + .(slope) * z[p] - b[it], observed = TRUE)
  })))
  known <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[p] + z[p] - b[it], observed = TRUE)
  })
  list(fit = quietly(cond_ecm(cond_model(m, d), prior = "ml")), known = quietly(cond_ecm(cond_model(known, d), prior = "ml")), w = w, noise = noise)
}

test_that("estfun() and bread() leave out a parameter on a bend, and the scores add up to 0", {
  skip_if_not_installed("sandwich")
  r <- rasch_slope(quote(pmin(a, 1)))
  S <- caught(sandwich::estfun(r$fit))
  expect_match(S$w, "no scores for a", all = TRUE)
  expect_identical(colnames(S$v), sprintf("b[%d]", 1:6))
  expect_lt(max(abs(colSums(S$v))), 1e-2)
  expect_equal(quietly(sandwich::sandwich(r$fit)), sandwich::sandwich(r$known), tolerance = 1e-3, ignore_attr = TRUE)
})

random_slope <- function(seed, n, sd) {
  set.seed(seed)
  N <- 100
  g <- rep(1:N, each = n)
  x <- rnorm(N * n)
  y <- 1 + 0.5 * x + 0.7 * rnorm(N)[g] + 0.06 * rnorm(N)[g] * x + rnorm(N * n, 0, sd)
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    s0 ~ half_normal(5)
    s1 ~ half_normal(5)
    u0 ~ normal(0, s0, dim = N) |> quadrature()
    u1 ~ normal(0, s1, dim = N) |> quadrature()
    y ~ normal(b0 + u0[g] + (b1 + u1[g]) * x, s, observed = TRUE)
  })
  caught(cond_ecm(cond_model(m, list(y = y, x = x, g = g, N = N)), prior = "ml"))$v
}

test_that("cond_se() is right for a small SD of a random slope", {
  # Computed from the marginal multivariate normal density: s 0.03675, s1 0.2741 (seed 21); s1 0.0761 (seed 24)
  fit <- random_slope(21, 5, 1)
  # The objective is very flat near s1: the differences of "hessian" are accurate only to about 1%, and "louis" stops when
  # it does not agree with the differences. A change of 1e-6 in the estimate can already switch sides, differently on each
  # computer
  for (method in c("auto", "hessian", "louis")) {
    s <- tryCatch(caught(cond_se(fit, method)), error = identity)
    if (method == "louis" && inherits(s, "error")) {
      expect_match(conditionMessage(s), "does not agree with a direct difference")
      next
    }
    expect_identical(s$w, character())
    expect_equal(s$v$se_vector[["s1"]], 0.2741, tolerance = if (method == "hessian") 1e-2 else 5e-3)
    expect_equal(s$v$se_vector[["s"]], 0.03675, tolerance = 2e-3)
  }
  expect_equal(cond_se(random_slope(24, 5, 0.5))$se_vector[["s1"]], 0.07611, tolerance = 2e-3)
  # Flat down to 0: the message must not say that it runs off to infinity
  s <- caught(cond_se(random_slope(7, 10, 1)))
  expect_true(is.na(s$v$se_vector[["s1"]]))
  expect_match(s$w, "no standard error for s1: the objective is almost flat from the estimate down to 0", all = TRUE)
})

bent_slope <- function(slope, funs = list()) {
  old <- options(jaba.graph.custom_funs = funs)
  on.exit(options(old))
  set.seed(11)
  x <- runif(150, -2, 2)
  y <- 0.5 + 1.4 * x + rnorm(150)
  m <- eval(bquote(jaba.graph::jaba_model({
    a ~ normal(0.4, 0.8)
    k ~ normal(0, 3)
    s ~ half_normal(2)
    y ~ normal(k + .(slope) * x, s, observed = TRUE)
  })))
  fit <- cond_ecm(cond_model(m, list(x = x, y = y)))
  caught(cond_se(fit))
}

test_that("cond_se(): a bend inside a function that your function calls, or without a known name", {
  clip1 <- function(x) pmin(x, 1)
  cases <- list(
    list(quote(slope_of(a)), list(slope_of = function(x) clip1(x))),
    list(quote(slope_of(a)), list(slope_of = function(x) stats::approx(c(-10, 1, 10), c(-10, 1, 1), x)$y)),
    list(quote(slope_of(a)), list(slope_of = function(x) vapply(x, \(u) sort(c(u, 1))[1], 0))),
    list(quote(slope_of(a)), list(slope_of = function(x) 1 - sqrt((x - 1)^2))),
    list(quote(1 - sqrt((a - 1)^2)), list()),
    list(quote(1 - ((a - 1)^2)^0.5), list()))
  for (case in cases) {
    s <- bent_slope(case[[1]], case[[2]])
    expect_match(s$w, "no standard error for a: the estimate lies on or next to a bend", all = TRUE)
    expect_true(is.na(s$v$se$a))
    expect_false(anyNA(s$v$se_vector[c("k", "s")]))
  }
  # Smooth functions are not affected
  smooth <- bent_slope(quote(slope_of(a)), list(slope_of = function(x) x + 0.1 * x^2))
  expect_identical(smooth$w, character())
  expect_equal(smooth$v$se_vector, bent_slope(quote(a + 0.1 * a^2))$v$se_vector, tolerance = 1e-6)
})

test_that("may_bend() follows the functions of the user and lets smooth ones pass", {
  helper <- function(x) abs(x)
  old <- options(jaba.graph.custom_funs = list(f_abs = function(x) helper(x) + 1, f_smooth = function(x) {
    y <- exp(x)
    y / (1 + y)
  }, f_other = function(x) stats::spline(1:3, 1:3, xout = x)$y, f_self = function(x) if (length(x) > 1) f_self(x[1]) else x))
  on.exit(options(old))
  expect_true(user_fun_bends("f_abs"))
  expect_true(may_bend(quote(f_abs(a)), "a"))
  expect_true(may_bend(quote(f_other(a)), "a"))
  expect_false(may_bend(quote(f_smooth(a) * x), "a"))
  expect_false(may_bend(quote(f_other(x) * a), "a"))
  for (e in expression(sqrt(v[i]), sqrt(v1 + v[i]), a^2, exp(a), a * theta[i] - b[i], (a - 1)^(2))) expect_false(may_bend(e, c("a", "v", "v1", "b")))
  for (e in expression(sqrt((a - 1)^2), ((a - 1)^2)^0.5, pmin(a, 1), ifelse(a < 1, a, 1))) expect_true(may_bend(e, "a"))
})

test_that("prior = \"ml\": elements behind a factor of 0 are not read", {
  set.seed(8)
  N <- 400
  J <- 8
  d <- list(N = N, J = J, p = rep(1:N, J), it = rep(1:J, each = N), q1 = c(1, 1, 1, 1, 1, 0, 0, 0), q2 = c(0, 0, 0, 1, 1, 1, 1, 1))
  d$y <- rbinom(N * J, 1, plogis(1.2 * d$q1[d$it] * rnorm(N)[d$p] + d$q2[d$it] * rnorm(N)[d$p] - seq(-1, 1, length = J)[d$it]))
  masked <- caught(cond_ecm(cond_model(jaba.graph::jaba_model({
    a1 ~ normal(1, 1, dim = J)
    a2 ~ normal(1, 1, dim = J)
    b ~ normal(0, 2, dim = J)
    th1 ~ normal(0, 1, dim = N) |> quadrature()
    th2 ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = q1[it] * a1[it] * th1[p] + q2[it] * a2[it] * th2[p] - b[it], observed = TRUE)
  }), d), prior = "ml", n_nodes = c(th1 = 11, th2 = 11)))
  expect_identical(masked$w, character())
  expect_equal(attr(logLik(masked$v), "df"), 18)
  expect_output(print(masked$v), "Not read by the likelihood, left at the starting value: a1[6], a1[7], a1[8], a2[1], a2[2], a2[3]", fixed = TRUE)
  expect_equal(unname(masked$v$values$a1[6:8]), rep(1, 3))
})

test_that("counted_rows(): products, quotients, ifelse() and fixed elements", {
  set.seed(1)
  d <- list(x = rnorm(40), zero = rep(0, 40), g = rep(0:1, 20), it = rep(1:4, 10), fa = c(0, NA, NA, NA))
  d$y <- rnorm(40)
  df <- function(eta) {
    fit <- caught(cond_ecm(cond_model(eval(bquote(jaba.graph::jaba_model({
      k ~ normal(0, 5)
      w ~ normal(0.5, 1)
      s ~ half_normal(2)
      y ~ normal(.(eta), s, observed = TRUE)
    }))), d), prior = "ml"))
    list(df = attr(logLik(fit$v), "df"), w = fit$w)
  }
  for (eta in expression(k + w * zero, k + 0 * w * x, k + zero / w, k + zero * exp(w * x), k + ifelse(zero > 1, w, x))) {
    r <- df(eta)
    expect_equal(r$df, 2)
    expect_identical(r$w, character())
  }
  for (eta in expression(k + w * g * x, k + (zero + 1) * w * x, k + ifelse(g == 1, w, x), k + ifelse(g == 1, 0, w) * x)) expect_equal(df(eta)$df, 3)
  # An element behind a loading fixed at 0
  fit <- caught(cond_ecm(cond_model(jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = 4) |> fix(fa)
    c0 ~ normal(1, 1, dim = 4)
    s ~ half_normal(2)
    y ~ normal(a[it] * c0[it] * x, s, observed = TRUE)
  }), d), prior = "ml"))
  expect_identical(not_read(fit$v), "c0[1]")
})

test_that("a parameter on a flat piece: the message says so, and a higher point beyond the bend is found", {
  set.seed(1)
  x <- rnorm(150)
  y <- 0.3 + rnorm(150)
  fit <- function(e, prior, y) {
    caught(cond_ecm(cond_model(eval(bquote(jaba.graph::jaba_model({
      k ~ normal(0, 2)
      a ~ normal(-0.09, 0.4)
      y ~ normal(k + .(e) * x, 1, observed = TRUE)
    }))), list(x = x, y = y)), prior = prior))
  }
  # The data want a positive slope, but this expression reaches at most 0: a stays on the flat piece, far from the kink
  r <- fit(quote((pmin(a, -1.59) + 1.59)), "ml", y + 0.5 * x)
  expect_match(r$w, "a has no effect on the likelihood at the last value", all = TRUE)
  s <- caught(cond_se(r$v))
  expect_match(s$w, "no standard error for a: the objective does not change when the value moves", all = TRUE)
  # MAP says so too. The standard error is the standard deviation of the prior
  r <- fit(quote((pmin(a, -1.59) + 1.59)), "map", y + 0.5 * x)
  expect_match(r$w, "a has no effect on the likelihood at the last value", all = TRUE)
  expect_equal(as.numeric(cond_se(r$v)$se$a), 0.4, tolerance = 1e-4)
  # The starting value is on the flat side, the maximum on the other
  for (prior in c("ml", "map")) {
    r <- fit(quote(pmax(a, 0.2)), prior, y + 1.2 * x)
    expect_identical(r$w, character())
    expect_gt(r$v$values$a, 0.9)
  }
})

test_that("a scale on the log scale that starts on the flat side of pmax() reaches the maximum", {
  set.seed(1)
  e <- 500 + 60 * rnorm(200)
  for (unit in c(1e-3, 0.1)) for (prior in c("ml", "map")) {
    y <- unit * e
    r <- caught(cond_ecm(cond_model(eval(bquote(jaba.graph::jaba_model({
      mu ~ normal(0, .(5000 * unit))
      ls ~ normal(0, 50)
      y ~ normal(mu, exp(pmax(ls, .(log(20 * unit)))), observed = TRUE)
    }))), list(y = y)), prior = prior))
    expect_identical(r$w, character())
    expect_equal(exp(r$v$values$ls), sqrt(mean((y - mean(y))^2)), tolerance = 1e-3)
  }
})

test_that("cond_se(): a weak bend at the estimate", {
  # The slopes of the two sides differ by only 0.07, the curvature is 180: it used to give 0.056, which changed with `h`
  f <- \(t) -90 * t^2 - 0.035 * abs(t)
  expect_true(on_crease(f))
  # The top is exactly at the kink: the slopes of both sides are 0, and only one side has curvature
  expect_true(on_crease(\(t) -90 * pmin(t, 0)^2))
  expect_false(on_crease(\(t) -90 * t^2 + 60 * t^3))
  # The kink is more than 0.03 standard errors away: the curvature here is fine
  expect_false(on_crease(\(t) -90 * t^2 - 2 * pmax(t - 0.004, 0)))
})

test_that("the table of functions has each function once, and the functions of the user are followed through their calls", {
  expect_false(anyDuplicated(unlist(fun_table)) > 0)
  expect_true(all(elementwise_funs %in% row_funs))
  expect_length(intersect(smooth_funs, bend_funs), 0)
  total <- function(x) x / sum(x)
  twice <- function(x) 2 * total(x)
  again <- function(x) if (length(x) > 1) again(x[1]) else x
  withr::local_options(jaba.graph.custom_funs = list(twice = twice, again = again, wave = \(x) stats::spline(x)))
  expect_named(user_funs("twice"), c("twice", "total"))
  expect_named(user_funs("again"), "again")
  expect_true(user_fun_mixes("twice"))
  expect_false(user_fun_bends("twice"))
  expect_true(user_fun_smooth("twice"))
  expect_true(user_fun_bends("again"))
  expect_false(user_fun_smooth("wave"))
  expect_length(user_funs("no_such_function"), 0)
})
