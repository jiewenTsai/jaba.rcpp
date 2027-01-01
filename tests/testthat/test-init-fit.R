# init can be a fit of another engine; the results of all engines are read with the same functions

test_that("every engine starts from a fit of another engine", {
  cm <- cond_model(model_2pl, sim_2pl(N = 120, J = 4, seed = 2))
  fit <- cond_ecm(cm, tol = 1e-9)
  near <- c("a", "b")
  # Starting from the solution, it converges at once to the same point
  again <- cond_ecm(cm, init = fit, tol = 1e-9)
  expect_lt(again$iterations, fit$iterations)
  expect_equal(coef(again), coef(fit), tolerance = 1e-4)
  set.seed(1)
  g <- cond_gibbs(cm, init = fit, n_iter = 20, n_burn = 0)
  expect_equal(dim(g$draws), c(20L, 128L))
  expect_equal(coef(cond_ecm(cm, init = g, tol = 1e-9)), coef(fit), tolerance = 1e-3)
  other <- cond_model(model_2pl, sim_2pl(N = 120, J = 5, seed = 2))
  for (f in list(cond_ecm, cond_gibbs)) expect_error(f(other, init = fit), "cannot be used as `init`")
})

test_that("a speed variance that runs to 0 under half_t_var() is a clear warning, not an error", {
  set.seed(1)
  m <- rt_example("null")
  d <- sim_data(m, rt_index(60, 5), at = list(a = 1, b = c(-1, -0.5, 0, 0.5, 1), lambda = 3, sigma2 = 0.25, v = 0.05))
  said <- character()
  fit <- withCallingHandlers(cond_ecm(cond_model(m, d)), warning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_false(fit$converged)
  expect_equal(fit$unbounded, "zeta")
  expect_length(said, 1)
  expect_match(said, "zeta goes to 0.*`v` ~ inv_gamma\\(2, 1\\).*gibbs\\(\\)|zeta goes to 0.*v ~ inv_gamma\\(2, 1\\).*gibbs\\(\\)")
  # Without a prior, 0 is an ordinary boundary; with another prior there is a mode
  fit <- cond_ecm(cond_model(with_line(m, quote(v ~ inv_gamma(2, 0.1))), d))
  expect_true(fit$converged)
  expect_gt(fit$values$v, 0.01)
})

test_that("the refusals for a quantile model and for something that is no model name another way", {
  set.seed(1)
  d <- sim_data(rt_example("null"), rt_index(30, 3), at = list(a = 1, b = 0, lambda = 3, sigma2 = 0.25, cc = 0.3, v = 0.2))
  cm <- cond_model(with_line(rt_example("null"), quote(zeta ~ quadrature(asymmetric_laplace(cc * theta, v, 0.5, dim = N)))), d)
  expect_error(cond_ecm(cm), "`zeta` is marked quadrature.*gibbs")
  g <- cond_gibbs(cm, n_iter = 20, n_burn = 10)
  expect_true(all(is.finite(suppressWarnings(cond_marginal_loglik(g)))))
  expect_error(cond_geweke(list(mu = 1)), "needs a model from cond_model")
})

test_that("cond_ecm(): a slope that depends on a covariate starts from the values of the model", {
  set.seed(12)
  d <- list(N = 80, J = 6, person = rep(1:80, each = 6), item = rep(1:6, 80))
  th <- rnorm(80)
  d$x <- rnorm(80)
  d$y <- rbinom(480, 1, plogis(1.2 * th[d$person] - seq(-1, 1, length.out = 6)[d$item]))
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ normal(1, 1)
    dd ~ normal(0, 1)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = (a + dd * x[person]) * theta[person] - b[item], observed = TRUE)
  }), d)
  fit <- expect_silent(cond_ecm(cm))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(cond_ecm(cm, init = list(a = 1, dd = 0.05)))), tolerance = 1e-5)
})
