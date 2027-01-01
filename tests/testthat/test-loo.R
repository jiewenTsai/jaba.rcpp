# loo() and waic() of the loo package, and the conditional log-likelihood of each person

irt_draws <- function() as_draws(cond_model(birt_model("irt"), birt_data("irt")), birt_ref("gibbs")$marginal$irt$draws)

test_that("loo() and waic() of the irt model are those of birtRcpp", {
  skip_if_not_installed("loo")
  r <- birt_ref("gibbs")$marginal$irt$indices
  fit <- irt_draws()
  w <- suppressWarnings(loo::waic(fit))
  l <- suppressWarnings(loo::loo(fit))
  expect_equal(dim(l$pointwise)[1], 200)
  got <- c(w$estimates["waic", "Estimate"], w$estimates["p_waic", "Estimate"], l$estimates["looic", ])
  expect_lt(max(abs(got - unlist(r[c("WAIC", "p_waic", "LOOIC", "SE_LOOIC")]))), 1e-3)
})

test_that("the conditional likelihood is the declared density at the drawn values", {
  set.seed(4)
  d <- birt_small("null")
  cm <- cond_model(birt_model("null"), d)
  one <- \() list(a = runif(3, 0.5, 1.5), b = rnorm(3), lam = rnorm(3, 4), s2 = runif(3, 0.2, 0.5), cc = 0.2, v = 0.3, theta = rnorm(8), zeta = rnorm(8, 0, 0.5))
  v <- list(one(), one(), one())
  fit <- do.call(draws_of_values, c(list(cm), v))
  dens <- function(p) {
    row <- dbinom(d$y, 1, plogis(p$a[d$item] * (p$theta[d$person] - p$b[d$item])), log = TRUE) +
      dnorm(d$lt, p$lam[d$item] - p$zeta[d$person], sqrt(p$s2[d$item]), log = TRUE)
    as.vector(rowsum(row, d$person))
  }
  expect_equal(unname(unit_draws(fit, "conditional", Inf)), t(vapply(v, dens, numeric(8))), tolerance = 1e-10)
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
  expect_equal(unname(unit_draws(fit, "conditional", Inf)[1, ]), as.vector(rowsum(row, d$person)), tolerance = 1e-10)
})

test_that("classes: loo works with both likelihoods, and there are no scores", {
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
  for (type in c("marginal", "conditional")) expect_true(all(is.finite(suppressWarnings(loo::waic(g, type = type))$estimates)))
})

test_that("the marginal likelihood of a quantile model stops, and the conditional one works", {
  skip_if_not_installed("loo")
  set.seed(5)
  g <- cond_gibbs(cond_model(birt_model("cross", quantile = 0.5), birt_small("cross")), n_iter = 60, n_burn = 60)
  expect_error(loo::waic(g), "asymmetric Laplace density.*conditional")
  expect_true(is.finite(suppressWarnings(loo::waic(g, type = "conditional"))$estimates["waic", 1]))
})
