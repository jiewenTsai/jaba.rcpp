# Person covariates: order of the names, and lengths (R/covariates.R)

test_that("the names and the length of a covariate are checked", {
  set.seed(1)
  N <- 300
  b <- seq(-1, 1, length.out = 4)
  id <- sprintf("P%03d", N:1)
  d <- list(N = N, J = 4, person = factor(rep(id, 4), id), item = rep(1:4, each = N), y = rbinom(N * 4, 1, plogis(rnorm(N)[rep(1:N, 4)] - rep(b, each = N))))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    g ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + g * z[person] - b[item], observed = TRUE)
  })
  z <- setNames(seq(-1, 1, length.out = N), id)
  add <- \(z) c(d, list(z = z))
  expect_silent(cond_model(m, add(z)))
  expect_error(cond_model(m, add(rev(z))), "names of `z` are the labels of `theta` in another order")
  expect_message(cond_model(m, add(c(z, 1, 2))), "`z` has 302 values, and `person` has 300")
})
