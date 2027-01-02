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
  expect_error(cond_marginal_loglik(g), "asymmetric Laplace density")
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
    y ~ bernoulli(logit = (a + dd * x[person]) * theta[person] - b[item]) |> manifest()
  }), d)
  fit <- expect_silent(cond_ecm(cm))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(cond_ecm(cm, init = list(a = 1, dd = 0.05)))), tolerance = 1e-5)
})

test_that("gibbs(init = ) takes a fit of any method, and fit() says what the chains did", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  set.seed(1)
  d <- list(person = rep(1:80, 4), item = rep(1:4, each = 80), N = 80, J = 4)
  d$y <- rbinom(320, 1, plogis(rnorm(80)[d$person] - c(-1, 0, 0.5, 1)[d$item]))
  g <- jaba.graph::jaba_graph(m, d)
  near <- "The chains started near a fit, so R-hat cannot show other solutions."
  e <- jaba.graph::fit(g, ecm())
  expect_message(f <- jaba.graph::fit(g, gibbs(200, 200, init = e)), near, fixed = TRUE)
  expect_true(f$diagnostics$started_near)
  # it goes on with the chains, and this has been said
  said <- testthat::capture_messages(h <- jaba.graph::fit(g, gibbs(50, init = f)))
  expect_false(any(grepl(near, said, fixed = TRUE)))
  expect_true(h$diagnostics$started_near)
  # a fit of another engine gives one draw for each chain. Here the draws stand in for those of nuts() and variational()
  other <- f
  class(other) <- c("jaba_graph_fit", "jaba_other_fit")
  registerS3method("fit_values", "jaba_other_fit", function(f, n = 1) rep(list(list(b = rep(9, 4), theta = rep(0, 80))), n), envir = asNamespace("jaba.graph"))
  seen <- numeric()
  step <- function(x, target, values) {
    seen <<- c(seen, x[1])
    x + 0.001
  }
  expect_message(jaba.graph::fit(g, gibbs(5, 0, init = other, draw_step = list(b = step), control = list(moves = FALSE))), near, fixed = TRUE)
  expect_equal(seen[c(1, 6, 11, 16)], rep(9, 4))
  expect_error(jaba.graph::fit(jaba.graph::jaba_graph(m, replace(d, "y", list(1 - d$y))), gibbs(20, 20, init = other)),
    "cannot be used as `init`: its data are different (`y`)", fixed = TRUE)
  # the persons are not listed, and a line says so
  expect_identical(summary(f)$par, sprintf("b[%d]", 1:4))
  expect_output(print(f), "`theta` (80 values) is not listed", fixed = TRUE)
  expect_false(anyNA(summary(f, pars = "theta")$rhat))
})

test_that("a three-factor CFA: one chain in another place is named, and the advice is a start from a maximum", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  Y <- as.matrix(lavaan::HolzingerSwineford1939[, paste0("x", 1:9)])
  N <- nrow(Y)
  d <- list(y = c(Y), person = rep(1:N, 9), item = rep(1:9, each = N), N = N, J = 9, fac = rep(1:3, each = 3),
    zero = rep(0, 3), I3 = diag(3), lamfix = c(1, NA, NA, 1, NA, NA, 1, NA, NA))
  g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    lam ~ normal(1, 1, dim = J) |> fix(lamfix)
    nu ~ normal(0, 5, dim = J)
    psi ~ inv_gamma(2, 1, dim = J)
    Phi ~ inv_wishart(nu = 5, Sigma = I3)
    eta ~ multi_normal(zero, cov = Phi, dim = N) |> latent()
    y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item])) |> manifest()
  }), d)
  set.seed(15)
  said <- testthat::capture_messages(f <- jaba.graph::fit(g, gibbs(200, 300)))
  said <- grep("different places", said, value = TRUE)
  expect_match(said, "`lam[5]` is about 1.12 in chains 1, 3, 4 and -3.74 in chain 2", fixed = TRUE)
  expect_match(said, "f <- fit(g, ecm()); fit(g, gibbs(init = f))", fixed = TRUE)
  expect_no_match(said, "longer")
  expect_identical(f$diagnostics$places$place, c(1L, 2L, 1L, 1L))
  expect_output(print(f), "the chains are in different places")
})
