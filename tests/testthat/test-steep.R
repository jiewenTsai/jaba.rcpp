# The slope has no finite maximum, but the fit stops on a ripple of the grid (R/steep.R)

steep_2pl <- quote({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
})

steep_data <- function(seed) {
  set.seed(5000 + seed)
  N <- sample(c(30, 50, 80, 150), 1)
  J <- sample(3:6, 1)
  theta <- rnorm(N)
  a <- exp(rnorm(J, 0.2, 0.4))
  a[1] <- sample(c(1, 3, 8, 30), 1)
  b <- rnorm(J)
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  list(y = rbinom(N * J, 1, plogis(a[item] * theta[person] - b[item])), person = person, item = item, N = N, J = J)
}

# Separate program: log-likelihood on a very fine grid, with the slope k fixed and maximized over the other parameters
steep_profile <- function(d, a, b, k, at) {
  g <- seq(-8, 8, length.out = 6001)
  Y <- matrix(d$y, d$N)
  loglik <- function(a, b) {
    L <- matrix(dnorm(g, log = TRUE) + log(g[2] - g[1]), d$N, length(g), byrow = TRUE)
    for (j in seq_len(d$J)) {
      e <- a[j] * g - b[j]
      L <- L + outer(Y[, j], plogis(e, log.p = TRUE)) + outer(1 - Y[, j], plogis(-e, log.p = TRUE))
    }
    top <- apply(L, 1, max)
    sum(top + log(rowSums(exp(L - top))))
  }
  vapply(at, function(x) {
    f <- function(u) {
      a2 <- replace(a, k, x)
      a2[-k] <- exp(u[seq_len(d$J - 1)])
      -loglik(a2, u[d$J - 1 + seq_len(d$J)] * pmax(a2, 1))
    }
    -optim(c(log(a[-k]), b / pmax(a, 1)), f, method = "BFGS", control = list(maxit = 60))$value
  }, numeric(1))
}

fit_quiet <- function(expr) {
  w <- character()
  fit <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  })
  list(fit = fit, w = w)
}

test_that("a slope that goes to infinity is reported when the fit stops on a ripple of the grid", {
  m <- do.call(jaba.graph::jaba_model, list(steep_2pl))
  for (seed in c(9, 13)) {
    d <- steep_data(seed)
    r <- fit_quiet(cond_ecm(cond_model(m, d), prior = "ml"))
    a <- as.numeric(r$fit$values$a)
    k <- which.max(a)
    p <- steep_profile(d, a, as.numeric(r$fit$values$b), k, a[k] * c(1, 3, 20))
    expect_true(all(diff(p) > 0))
    expect_match(r$w, sprintf("there is no maximum inside the range for a[%d]", k), fixed = TRUE, all = FALSE)
    # The table of standard errors also says that there is none
    expect_true(is.na(suppressWarnings(cond_se(r$fit))$se$a[k]))
  }
})

test_that("a steep slope with a finite maximum gives no such warning", {
  m <- do.call(jaba.graph::jaba_model, list(steep_2pl))
  for (seed in c(28, 30)) {
    d <- steep_data(seed)
    r <- fit_quiet(cond_ecm(cond_model(m, d), prior = "ml"))
    a <- as.numeric(r$fit$values$a)
    k <- which.max(a)
    expect_gt(a[k], 7)
    p <- steep_profile(d, a, as.numeric(r$fit$values$b), k, a[k] * c(1, 3))
    expect_lt(p[2], p[1] - 0.01)
    expect_false(any(grepl("no maximum inside the range", r$w)))
  }
  # The prior gives the slope a maximum
  d <- steep_data(13)
  r <- fit_quiet(cond_ecm(cond_model(m, d), prior = "map"))
  expect_false(any(grepl("no maximum inside the range", r$w)))
})

test_that("the check of steep slopes covers graded items and a slope written as exp()", {
  d <- steep_data(13)
  m <- jaba.graph::jaba_model({
    la ~ normal(0, 0.5, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = exp(la[item]) * (theta[person] - b[item]), observed = TRUE)
  })
  r <- fit_quiet(cond_ecm(cond_model(m, d), prior = "ml"))
  expect_match(r$w, "there is no maximum inside the range for la[2]", fixed = TRUE, all = FALSE)

  # The category of item 1 is determined by theta, without error
  set.seed(4)
  N <- 60
  J <- 4
  theta <- rnorm(N)
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  e <- c(0.01, 1, 1, 1)[item] * rlogis(N * J)
  y <- 1 + (theta[person] + e > -0.5) + (theta[person] + e > 0.6)
  g <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    cut ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cut[item, ], observed = TRUE)
  })
  r <- fit_quiet(cond_ecm(cond_model(g, list(y = y, person = person, item = item, N = N, J = J)), prior = "ml"))
  expect_gt(max(r$fit$values$a), 15)
  expect_match(r$w, "there is no maximum inside the range for a[", fixed = TRUE, all = FALSE)
})

test_that("a check of the slopes that fails is not silent", {
  local_mocked_bindings(steep_away = function(...) stop("no memory"), .package = "jaba.rcpp")
  expect_message(fit <- cond_ecm(cond_model(model_2pl, sim_2pl())), "the slopes were not checked for a missing maximum: no memory")
  expect_true(fit$converged)
})

test_that("the dense grid gives the objective of the fit, with a known and with an estimated prior", {
  set.seed(2)
  d <- as.list(expand.grid(person = 1:100, item = 1:6))
  d <- c(d, list(N = 100, J = 6))
  d$y <- stats::rbinom(600, 1, stats::plogis(stats::rnorm(100)[d$person] - stats::rnorm(6)[d$item]))
  known <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  estimated <- jaba.graph::jaba_model({
    s ~ half_normal(1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, s, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  for (m in list(known, estimated)) {
    f <- cond_ecm(cond_model(m, d))
    g <- dense_grid(f)
    expect_equal(ecm_objective(g$cm, g$setup, f$values)$value, utils::tail(f$objective, 1), tolerance = 1e-8)
  }
})
