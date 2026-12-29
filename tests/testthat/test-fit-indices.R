# DIC、WAIC、LOO（Gibbs）與 logLik、AIC、BIC（ECM）

irt_draws <- function() as_draws(cond_model(birt_model("irt"), birt_data("irt")), birt_ref("gibbs")$marginal$irt$draws)

test_that("the indices of the irt model are those of birtRcpp", {
  skip_if_not_installed("loo")
  r <- birt_ref("gibbs")$marginal$irt$indices
  x <- cond_fit_indices(irt_draws())
  expect_lt(max(abs(unlist(x[c("Deviance", "WAIC", "p_waic", "LOOIC", "SE_LOOIC")]) -
    unlist(r[c("Deviance", "WAIC", "p_waic", "LOOIC", "SE_LOOIC")]))), 1e-3)
  expect_lt(max(abs(unlist(x[c("WAIC", "p_waic", "LOOIC")]) - c(1543.942, 11.97272, 1544.134))), 1e-3)
  # birtRcpp 的 DIC 用全部 600 次抽樣的平均，存下來的是 200 次
  expect_lt(abs(x$DIC - r$DIC), 0.1)
  expect_equal(x$DIC, x$Deviance + x$pD)
  expect_output(print(x), "marginal likelihood \\(200 units, 200 of 200 draws\\)")
})

test_that("pD is the mean deviance minus the deviance at the posterior means", {
  fit <- irt_draws()
  ll <- cond_marginal_loglik(fit)
  at <- as_draws(fit$cm, t(colMeans(fit$draws)))
  expect_equal(cond_fit_indices(fit)$pD, -2 * mean(rowSums(ll)) + 2 * sum(cond_marginal_loglik(at)), tolerance = 1e-6)
})

test_that("loo() and waic() of the package loo work on draws", {
  skip_if_not_installed("loo")
  fit <- irt_draws()
  x <- cond_fit_indices(fit, n_draws = 60)
  w <- suppressWarnings(loo::waic(fit, n_draws = 60))
  l <- suppressWarnings(loo::loo(fit, n_draws = 60))
  expect_equal(w$estimates["waic", "Estimate"], x$WAIC, tolerance = 1e-10)
  expect_equal(w$estimates["p_waic", "Estimate"], x$p_waic, tolerance = 1e-10)
  expect_equal(l$estimates["looic", "Estimate"], x$LOOIC, tolerance = 1e-10)
  expect_equal(dim(l$pointwise)[1], 200)
})

test_that("conditional and complete likelihoods are the declared densities at the drawn values", {
  set.seed(4)
  d <- birt_small("null")
  cm <- cond_model(birt_model("null"), d)
  one <- \() list(a = runif(3, 0.5, 1.5), b = rnorm(3), lam = rnorm(3, 4), s2 = runif(3, 0.2, 0.5), cc = 0.2, v = 0.3, theta = rnorm(8), zeta = rnorm(8, 0, 0.5))
  v <- list(one(), one(), one())
  fit <- do.call(draws_of_values, c(list(cm), v))
  dens <- function(p) {
    row <- dbinom(d$y, 1, plogis(p$a[d$item] * (p$theta[d$person] - p$b[d$item])), log = TRUE) +
      dnorm(d$lt, p$lam[d$item] - p$zeta[d$person], sqrt(p$s2[d$item]), log = TRUE)
    list(data = as.vector(rowsum(row, d$person)), latent = dnorm(p$theta, log = TRUE) + dnorm(p$zeta, p$cc * p$theta, sqrt(p$v), log = TRUE))
  }
  mid <- lapply(stats::setNames(names(v[[1]]), names(v[[1]])), \(n) rowMeans(matrix(vapply(v, \(p) p[[n]], v[[1]][[n]]), ncol = 3)))
  ll <- t(vapply(v, \(p) dens(p)$data, numeric(8)))
  x <- suppressWarnings(cond_fit_indices(fit, "conditional"))
  expect_equal(x$Deviance, -2 * mean(rowSums(ll)), tolerance = 1e-10)
  expect_equal(x$pD, x$Deviance + 2 * sum(dens(mid)$data), tolerance = 1e-9)
  expect_equal(x$p_waic, sum(apply(ll, 2, var)), tolerance = 1e-10)
  z <- cond_fit_indices(fit, "complete")
  expect_equal(z$Deviance, -2 * mean(vapply(v, \(p) sum(unlist(dens(p))), 1)), tolerance = 1e-10)
  expect_equal(z$pD, z$Deviance + 2 * sum(unlist(dens(mid))), tolerance = 1e-9)
  expect_true(is.na(z$WAIC) && is.na(z$LOOIC))
  expect_equal(nobs(fit), 8)
})

test_that("quantile models have the conditional likelihood", {
  set.seed(5)
  d <- birt_small("cross")
  cm <- cond_model(birt_model("cross", quantile = 0.25), d)
  one <- \() list(a = runif(3, 0.5, 1.5), b = rnorm(3), lam = rnorm(3, 4), s2 = runif(3, 0.2, 0.5), rho = rnorm(3), v = 0.3, theta = rnorm(8), zeta = rnorm(8))
  p <- one()
  fit <- draws_of_values(cm, p, one())
  u <- d$lt - (p$lam[d$item] - p$zeta[d$person] - p$rho[d$item] * p$theta[d$person])
  s <- p$s2[d$item]
  row <- dbinom(d$y, 1, plogis(p$a[d$item] * (p$theta[d$person] - p$b[d$item])), log = TRUE) + log(0.25 * 0.75 / s) - u * (0.25 - (u < 0)) / s
  expect_equal(unname(jaba.rcpp:::unit_draws(fit, "conditional", Inf)$loglik[1, ]), as.vector(rowsum(row, d$person)), tolerance = 1e-10)
})

test_that("ECM fits have logLik, AIC and BIC, with priors too", {
  cm <- cond_model(model_2pl, sim_2pl(N = 80))
  for (prior in c("map", "ml")) {
    fit <- cond_ecm(cm, prior = prior)
    x <- cond_fit_indices(fit)
    expect_equal(c(x$logLik, x$npar, x$nobs, x$AIC, x$BIC), c(as.numeric(logLik(fit)), 10, 80, AIC(fit), BIC(fit)))
  }
  expect_error(cond_fit_indices(fit, "conditional"), "cond_gibbs")
  q <- suppressWarnings(cond_ecm(cond_model(birt_model("cross", quantile = 0.5), birt_small("cross")), max_iter = 2))
  expect_error(cond_fit_indices(q), "asymmetric_laplace")
})

test_that("anova() compares draws of different models, not of different data", {
  skip_if_not_installed("loo")
  set.seed(6)
  x <- rnorm(40)
  y <- x + rnorm(40)
  small <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ normal(a, s, observed = TRUE)
  })
  large <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ normal(a + b * x, s, observed = TRUE)
  })
  fit0 <- cond_gibbs(cond_model(small, list(y = y)), n_iter = 300, n_burn = 200)
  fit1 <- cond_gibbs(cond_model(large, list(y = y, x = x)), n_iter = 300, n_burn = 200)
  a <- anova(fit0, fit1)
  expect_s3_class(a, "anova")
  expect_equal(rownames(a), c("fit0", "fit1"))
  expect_equal(a$WAIC[2], cond_fit_indices(fit1)$WAIC)
  l <- suppressWarnings(loo::loo_compare(loo::loo(fit0), loo::loo(fit1)))
  expect_equal(a$diff[1], -2 * l[2, "elpd_diff"], tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(a$SE_diff[1], 2 * l[2, "se_diff"], tolerance = 1e-8, ignore_attr = TRUE)
  other <- cond_gibbs(cond_model(small, list(y = y + 1)), n_iter = 50, n_burn = 20)
  expect_error(anova(fit0, other), "different data")
  expect_error(anova(fit0), "two or more")
  expect_output(print(a), "smaller is better")
})

test_that("classes have no mean: no pD and DIC, and no scores", {
  skip_if_not_installed("loo")
  set.seed(1)
  N <- 60
  z <- rep(1:2, length.out = N)
  d <- list(N = N, J = 4, K = 2, person = rep(1:N, 4), item = rep(1:4, each = N))
  d$y <- rbinom(4 * N, 1, c(0.2, 0.8)[z[d$person]])
  m <- jaba.graph::jaba_model({
    w ~ dirichlet(rep(2, K))
    p ~ beta(2, 2, dim = c(J, K))
    cls ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
  })
  g <- cond_gibbs(cond_model(m, d), n_iter = 80, n_burn = 40)
  x <- suppressWarnings(cond_fit_indices(g, "conditional"))
  expect_true(is.na(x$DIC) && is.na(x$pD))
  expect_true(is.finite(x$WAIC))
  expect_output(print(x), "class number and has no mean")
  expect_true(is.finite(suppressWarnings(cond_fit_indices(g))$DIC))
  expect_error(cond_scores(g, vars = "cls"), "`cls` is a class.*== 1")
})
