# 分位數模型的邊際概似（R/quantile_marginal.R）

test_that("the marginal log-likelihood of the 20 quantile fits of birtRcpp", {
  ref <- birt_ref("quantile")
  for (n in names(ref)) {
    p <- strsplit(n, "_")[[1]]
    cm <- cond_model(birt_model(p[1], p[2], p[3], as.numeric(p[4])), birt_data(p[1]))
    x <- cond_marginal_loglik(draws_of_values(cm, birt_values(ref[[n]], cm)))
    # birtRcpp 對 cross 用 61 個 Gauss-Hermite 節點，折點使它在 q = 0.9 差到 0.17
    limit <- if (p[1] == "latent") 1e-6 else if (p[4] == "0.9") 0.2 else 0.01
    expect_lt(abs(sum(x) - ref[[n]]$logLik), limit, label = n)
    expect_lt(attr(x, "error"), 1e-5)
    expect_equal(dim(x), c(1, 200))
  }
})

test_that("both shapes equal a dense double sum", {
  d <- birt_small("cross")
  z <- seq(-9, 9, length.out = 1501)
  check <- function(u, q, s) ifelse(u > 0, q, q - 1) * u / s
  p <- list(a = c(0.8, 1.2, 1), b = c(-0.5, 0, 0.4), lam = c(4, 4.2, 3.9), s2 = c(0.3, 0.2, 0.25), v = 0.3, rho = c(0.5, -0.3, 0.1), cc = 0.4, b2 = 0.2)
  one <- function(w, q, j) {
    r <- which(d$person == j)
    i <- d$item[r]
    M <- outer(z, z, function(t, e) dnorm(t, log = TRUE) + if (w == "cross") dnorm(e, 0, sqrt(p$v), log = TRUE) else
      log(q * (1 - q) / p$v) - check(e - p$b2 * d$x[j] - p$cc * t, q, p$v))
    for (k in seq_along(r)) {
      M <- M + dbinom(d$y[r[k]], 1, plogis(p$a[i[k]] * (z - p$b[i[k]])), log = TRUE) + if (w == "cross")
        outer(z, z, \(t, e) log(q * (1 - q) / p$s2[i[k]]) - check(d$lt[r[k]] - p$lam[i[k]] + e + p$rho[i[k]] * t, q, p$s2[i[k]])) else
        rep(dnorm(d$lt[r[k]], p$lam[i[k]] - z, sqrt(p$s2[i[k]]), log = TRUE), each = length(z))
    }
    log(sum(exp(M))) + 2 * log(z[2] - z[1])
  }
  for (w in c("cross", "latent")) for (q in c(0.2, 0.5)) {
    cm <- cond_model(birt_model(w, quantile = q), if (w == "latent") birt_small("latent") else d)
    if (w == "latent") d <- birt_small("latent")
    x <- cond_marginal_loglik(draws_of_values(cm, p[intersect(names(p), cm$est_vars)]))
    expect_equal(unname(x[1, 1:3]), vapply(1:3, \(j) one(w, q, j), 1), tolerance = 1e-4, label = paste(w, q))
    if (w == "latent") d <- birt_small("cross")
  }
})

test_that("a speed with another sign or scale, and no ability", {
  set.seed(4)
  d <- list(N = 6, J = 4, person = rep(1:6, 4), item = rep(1:4, each = 6), lt = rnorm(24, 3, 0.6))
  m <- jaba.graph::jaba_model({
    lam ~ normal(0, 10, dim = J)
    k ~ normal(1, 1, dim = J)
    s ~ half_normal(1)
    eta ~ normal(0, 1, dim = N) |> quadrature()
    lt ~ asymmetric_laplace(lam[item] + k[item] * eta[person], s, 0.3, observed = TRUE)
  })
  p <- list(lam = c(3, 3.2, 2.9, 3), k = c(0.6, -0.5, 1.2, 0.3), s = 0.2)
  x <- cond_marginal_loglik(draws_of_values(cond_model(m, d), p))
  z <- seq(-9, 9, length.out = 40001)
  hand <- vapply(1:6, \(j) {
    l <- dnorm(z, log = TRUE)
    for (r in which(d$person == j)) {
      u <- d$lt[r] - p$lam[d$item[r]] - p$k[d$item[r]] * z
      l <- l + log(0.3 * 0.7 / p$s) - u * (0.3 - (u < 0)) / p$s
    }
    log(sum(exp(l)) * (z[2] - z[1]))
  }, 1)
  expect_equal(unname(x[1, ]), hand, tolerance = 1e-6)
})

test_that("fit indices of quantile draws, and the shapes without a closed form", {
  skip_if_not_installed("loo")
  d <- birt_small("cross")
  cm <- cond_model(birt_model("cross", quantile = 0.5), d)
  set.seed(5)
  g <- cond_gibbs(cm, n_iter = 60, n_burn = 60)
  x <- suppressWarnings(cond_fit_indices(g, n_draws = 20))
  ll <- cond_marginal_loglik(g, n_draws = 20)
  expect_equal(x$Deviance, -2 * mean(rowSums(ll)))
  expect_output(print(x), "different quantiles")
  m <- jaba.graph::jaba_model({
    lam ~ normal(0, 10, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person], observed = TRUE)
    lt ~ asymmetric_laplace(lam[item] - theta[person], 0.3, 0.5, observed = TRUE)
  })
  expect_error(cond_marginal_loglik(draws_of_values(cond_model(m, d), list(lam = 1:3))), "no single integrated variable.*conditional")
})

test_that("a quantile outside 0 and 1 is refused, and cond_fit_set() samples quantile models", {
  d <- birt_small("cross")
  expect_error(cond_fit_set(rt_model("cross", quantile = "q"), c(d, list(person_t = d$person, item_t = d$item)), over = list(q = 1.2)),
    "quantile of `lt`.*between 0 and 1, and it is 1.2")
  expect_message(s <- cond_fit_set(rt_model("cross", quantile = "q"), c(d, list(person_t = d$person, item_t = d$item)), over = list(q = c(0.3, 0.6)),
    n_iter = 20, n_burn = 20), "uses cond_gibbs\\(\\)")
  expect_s3_class(s$fits[[2]], "jaba_cond_gibbs")
})

test_that("shapes that only look like a quantile model of rt_model() are refused", {
  d <- birt_small("cross")
  d$other <- 8:1
  one <- function(zeta, theta = quote(theta ~ normal(0, 1, dim = N) |> quadrature())) {
    m <- eval(bquote(jaba.graph::jaba_model({
      lam ~ normal(0, 10, dim = J)
      .(theta)
      .(zeta)
      y ~ bernoulli(logit = theta[person], observed = TRUE)
      lt ~ asymmetric_laplace(lam[item] - zeta[person], 0.3, 0.5, observed = TRUE)
    })))
    cond_marginal_loglik(draws_of_values(cond_model(m, d), list(lam = 1:3)))
  }
  expect_true(all(is.finite(one(quote(zeta ~ normal(0.5 * theta, 1, dim = N) |> quadrature())))))
  expect_error(one(quote(zeta ~ normal(0.5 * theta[other], 1, dim = N) |> quadrature())), "`theta` of the same person")
  expect_error(one(quote(zeta ~ normal(0.5 * theta^2, 1, dim = N) |> quadrature())), "not linear")
  expect_error(one(quote(zeta ~ normal(0, 1, dim = N, lower = 0) |> quadrature())), "truncated")
})
