# 使用者自己寫的步驟：Geweke 檢定、EM 的檢查、抽樣函數、步驟的次序、回呼

normal_steps <- function(extra = 0) list(
  mu = function(ctx) {
    y <- ctx$data$y
    t <- ctx$values$tau
    p <- length(y) * t + 1
    ctx$values$mu <- rnorm(1, t * sum(y) / p, 1 / sqrt(p))
  },
  tau = function(ctx) {
    r <- ctx$data$y - ctx$values$mu
    ctx$values$tau <- rgamma(1, 3 + length(r) / 2 + extra, 2 + sum(r^2) / 2)
  })

test_that("cond_geweke() takes the steps of a cond_sampler(): the right ones pass, a wrong shape fails", {
  test <- function(steps, prior = \(ctx) list(mu = rnorm(1), tau = rgamma(1, 3, 2))) cond_geweke(steps, n_iter = 3000, n_forward = 3000, n_warmup = 0,
    prior = prior, simulate = \(ctx) list(y = rnorm(ctx$data$n, ctx$values$mu, 1 / sqrt(ctx$values$tau))), data = list(n = 6))
  set.seed(1)
  expect_true(attr(test(normal_steps()), "passed"))
  expect_false(attr(test(normal_steps(0.7)), "passed"))
  expect_error(test(normal_steps(), prior = NULL), "`prior` must be a function of `ctx`")
  expect_error(test(normal_steps(), prior = \(ctx) 3), "`prior` must return a named list")
  cm <- cond_model(model_2pl, sim_2pl(N = 10))
  expect_error(cond_geweke(cm, prior = \(ctx) list(b = 1)), "a model already has both")
  expect_error(cond_geweke(cm, n_iter = 100, n_forward = 10), "`n_iter` must be at least 10 times `n_starts`")
})

test_that("cond_check_ecm() checks a cond_em() fit and finds a wrong M step", {
  set.seed(1)
  x <- c(rnorm(70), rnorm(60, 3))
  em <- \(wrong = 1) suppressWarnings(cond_em(list(p = 0.5, m = 2), list(
    E = function(ctx) {
      d <- cbind((1 - ctx$values$p) * dnorm(ctx$data$x), ctx$values$p * dnorm(ctx$data$x, ctx$values$m))
      ctx$w <- d[, 2] / rowSums(d)
    },
    p = \(ctx) ctx$values$p <- mean(ctx$w),
    m = \(ctx) ctx$values$m <- wrong * sum(ctx$w * ctx$data$x) / sum(ctx$w)),
    loglik = \(ctx) sum(log((1 - ctx$values$p) * dnorm(ctx$data$x) + ctx$values$p * dnorm(ctx$data$x, ctx$values$m))), data = list(x = x)))
  good <- cond_check_ecm(em(), seed = 1)
  expect_equal(good$check, c("steps", "gradient", "optim_gain", "starts"))
  expect_true(attr(good, "passed"))
  bad <- cond_check_ecm(em(0.9), seed = 1)
  expect_false(any(bad$passed[2:3]))
  expect_error(cond_check_ecm(3), "cond_ecm\\(\\) or cond_em\\(\\) fit")
})

test_that("the draws of a mean vector, a correlation and item parameters have the right means", {
  set.seed(2)
  S <- matrix(c(1, 0.5, 0.5, 1), 2)
  X <- matrix(rnorm(40), 20) %*% chol(S) + 1
  D <- t(replicate(4000, cond_draw_mean_mvn(X, S, c(0, 0), diag(2))))
  P <- 20 * solve(S) + diag(2)
  expect_lt(max(abs(colMeans(D) - solve(P, solve(S, colSums(X)))) / sqrt(diag(solve(P)) / 4000)), 4)
  expect_equal(cov(D), solve(P), tolerance = 0.1)
  expect_error(cond_draw_mean_mvn(X, -S, c(0, 0), diag(2)), "`Sigma`.*positive definite")

  Z <- X - 1
  q <- seq(-0.999, 0.999, length.out = 4001)
  lp <- -10 * log(1 - q^2) - (sum(Z^2) - 2 * q * sum(Z[, 1] * Z[, 2])) / (2 * (1 - q^2))
  w <- exp(lp - max(lp)) / sum(exp(lp - max(lp)))
  r <- 0.3
  draws <- numeric(8000)
  for (i in seq_along(draws)) draws[i] <- r <- cond_draw_cor(Z[, 1], Z[, 2], r)
  expect_equal(mean(draws), sum(w * q), tolerance = 0.03)
  expect_error(cond_draw_cor(1:3, 1:2, 0), "same length")

  th <- rnorm(60)
  y <- matrix(rbinom(120, 1, plogis(outer(th, c(1, 1.5)) - rep(c(0, 0.75), each = 60))), 60)
  y[3, 1] <- NA
  ab <- list(a = c(1, 1), b = c(0, 0))
  D <- matrix(0, 5000, 2)
  for (i in seq_len(nrow(D))) {
    ab <- cond_draw_items(y, th, ab$a, ab$b, lower = 0)
    D[i, ] <- c(ab$a[1], ab$b[1])
  }
  G <- expand.grid(a = seq(0.01, 5, 0.04), b = seq(-12, 12, 0.08))
  k <- !is.na(y[, 1])
  l <- apply(G, 1, \(g) sum(dbinom(y[k, 1], 1, plogis(g[1] * (th[k] - g[2])), log = TRUE))) + dnorm(G$a, 1, 1, log = TRUE) + dnorm(G$b, 0, 3, log = TRUE)
  w <- exp(l - max(l)) / sum(exp(l - max(l)))
  expect_lt(max(abs(colMeans(D) - c(sum(w * G$a), sum(w * G$b)))), 0.06)
  expect_error(cond_draw_items(y, th[-1], ab$a, ab$b), "needs 60 values in `theta` and 2")
})

test_that("order_steps() changes the order, keeps the answer, and refuses impossible orders", {
  cm <- cond_model(rt_model("irt", "1pl", intercept = TRUE), suppressMessages(cond_simulate(rt_model("irt", "1pl", intercept = TRUE), rt_design(80, 4),
    at = list(b = c(-1, 0, 0.5, 1), beta_theta_0 = 0.3))))
  s <- cond_setup(cm, "gibbs")
  now <- cond_steps(s)$step
  t <- order_steps(s, c("beta_theta_0", "b"))
  expect_equal(sort(cond_steps(t)$step), sort(now))
  expect_true(which(cond_steps(t)$step == "beta_theta_0") < which(cond_steps(t)$step == "b"))
  expect_error(order_steps(s, c("(augment)", "bb")), "no step is named `bb`. Did you mean `b`")
  expect_error(order_steps(s, "b"), "two or more names")
  expect_error(order_steps(s, rev(now)), "this order is not possible")
  e <- cond_setup(cm, "ecm", tol = 1e-9)
  first <- cond_steps(e)$step
  f <- cond_fit(order_steps(e, rev(setdiff(first, "(E)"))))
  expect_equal(utils::tail(f$objective, 1), utils::tail(cond_ecm(cm, tol = 1e-9)$objective, 1), tolerance = 1e-7)
})

test_that("callbacks: log-likelihood and person fit of every draw; keep_burn keeps the first sweeps", {
  set.seed(3)
  p <- rt_priors(sigma = c(shape = 2, scale = 0.1), speed = c(shape = 2, scale = 0.1))
  d <- cond_simulate(rt_model("cross", priors = p), rt_design(40, 4), at = list(a = 1.2))
  cm <- cond_model(rt_model("cross", priors = p), d)
  s <- cond_setup(cm, "gibbs", monitor = c("a", "b", "lambda", "rho", "sigma2", "v", "theta", "zeta"), keep_burn = TRUE)
  f <- cond_fit(s, 60, 30, list(cond_callback_loglik(), cond_callback_person_fit()))
  v <- jaba:::values_from_draw(cm, f, 7, jaba:::draw_index(cm, colnames(f$draws)))
  hand <- sum(dnorm(v$theta, log = TRUE), dnorm(v$zeta, 0, sqrt(v$v), log = TRUE),
    dbinom(d$y, 1, plogis(v$a[d$item] * (v$theta[d$person] - v$b[d$item])), log = TRUE),
    dnorm(d$lt, v$lambda[d$item_t] - v$zeta[d$person_t] - v$rho[d$item_t] * v$theta[d$person_t], sqrt(v$sigma2[d$item_t]), log = TRUE))
  expect_equal(f$records$loglik[7], hand, tolerance = 1e-8)
  expect_equal(as.data.frame(f$records$person_fit), as.data.frame(cond_person_fit(f)), ignore_attr = TRUE)
  expect_equal(dim(f$burn), c(30, ncol(f$draws)))
  more <- cond_continue(f, 40)
  expect_length(more$records$loglik, 100)
  expect_equal(as.data.frame(more$records$person_fit), as.data.frame(cond_person_fit(more)), ignore_attr = TRUE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(f, "trace", pars = "v"))
  expect_error(cond_fit(cond_setup(cm, "ecm"), callbacks = list(cond_callback_person_fit())), "needs draws of a declared model")
  expect_error(cond_gibbs(cm, n_iter = 10, collapse = TRUE, keep_burn = TRUE), "not available with collapse")
})
