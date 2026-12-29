# cond_newton() 和 cond_ecm() 最大化同一個目標函數，要停在同一點

same_top <- function(a, b, label) {
  expect_true(b$converged, label = label)
  expect_lt(abs(utils::tail(a$objective, 1) - utils::tail(b$objective, 1)), 1e-6, label = label)
  expect_lt(max(abs(coef(a) - coef(b))), 1e-5, label = label)
}

test_that("cond_newton() reaches the point cond_ecm() reaches", {
  for (w in c("irt", "null", "cross")) for (prior in c("map", "ml")) {
    cm <- cond_model(birt_model(w), birt_data(w))
    ecm <- cond_ecm(cm, prior = prior, tol = 1e-12)
    for (how in c("newton", "quasi-newton")) {
      if (how == "quasi-newton" && w != "irt") next
      fit <- cond_newton(cm, prior = prior, method = how, tol = 1e-12)
      same_top(ecm, fit, paste(w, prior, how))
      expect_equal(fit$algorithm, how)
    }
  }
})

test_that("cond_newton() works without latent variables, and equals optim() on a hand-written posterior", {
  set.seed(4)
  X <- cbind(1, matrix(stats::rnorm(200), 100))
  y <- stats::rbinom(100, 1, stats::plogis(X %*% c(0.3, 1, -0.5)))
  m <- jaba.graph::jaba_model({
    be ~ normal(0, 2, dim = 3)
    y ~ bernoulli(logit = X %*% be, observed = TRUE)
  })
  fit <- cond_newton(cond_model(m, list(X = X, y = y)))
  f <- \(b) sum(stats::dbinom(y, 1, stats::plogis(X %*% b), log = TRUE)) + sum(stats::dnorm(b, 0, 2, log = TRUE))
  o <- stats::optim(rep(0, 3), \(b) -f(b), method = "BFGS", control = list(reltol = 1e-15))
  expect_equal(fit$values$be, o$par, tolerance = 1e-5)
  expect_equal(utils::tail(fit$objective, 1), -o$value, tolerance = 1e-8)
})

test_that("cond_newton() estimates a covariance matrix of growth factors", {
  cm <- cond_model(model_growth_q, sim_growth(N = 40))
  same_top(cond_ecm(cm, tol = 1e-12), cond_newton(cm), "growth")
})

test_that("the fit of cond_newton() is a cond_ecm() fit: standard errors, AIC and BIC, print", {
  cm <- cond_model(model_2pl, sim_2pl(N = 200, J = 5, seed = 1))
  ecm <- cond_ecm(cm, tol = 1e-12)
  fit <- cond_newton(cm)
  expect_s3_class(fit, "jaba_cond_ecm")
  expect_output(print(fit), "newton")
  expect_equal(cond_se(fit)$se, cond_se(ecm)$se, tolerance = 1e-4)
  expect_equal(AIC(fit), AIC(ecm), tolerance = 1e-6)
  expect_equal(BIC(fit), BIC(ecm), tolerance = 1e-6)
  expect_lt(cond_check_ecm(fit)$gradient, 1e-3)
})

test_that("cond_newton() keeps bounds, reports a boundary, and stops with a reason", {
  cm <- cond_model(model_2pl, sim_2pl(N = 200, J = 5, seed = 1))
  free <- cond_newton(cm)
  up <- min(free$values$a) + 0.01
  init <- replace(cm$values, "a", list(rep(up / 2, 5)))
  fit <- suppressWarnings(cond_newton(cm, init = init, bounds = list(a = c(0, up))))
  ecm <- suppressWarnings(cond_ecm(cm, init = init, bounds = list(a = c(0, up))))
  expect_lte(max(fit$values$a), up)
  expect_equal(utils::tail(fit$objective, 1), utils::tail(ecm$objective, 1), tolerance = 1e-6)
  expect_warning(cond_newton(cm, max_iter = 2), "larger `max_iter`", class = "jaba_not_converged")
  expect_error(cond_newton(1), "cond_model")
})
