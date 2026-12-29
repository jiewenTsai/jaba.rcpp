# cond_fit_set()：同一個模型、幾個常數

set_model <- jaba.graph::jaba_model({
  b ~ normal(0, prior_sd, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("every fit equals a separate fit; coef, summary, print, plot", {
  d <- birt_data("irt")
  s <- cond_fit_set(set_model, d, over = list(prior_sd = c(0.3, 1, 3)))
  expect_s3_class(s, "jaba_cond_set")
  for (i in 1:3) {
    one <- cond_ecm(cond_model(set_model, c(d, prior_sd = c(0.3, 1, 3)[i])))
    expect_equal(coef(s$fits[[i]]), coef(one), tolerance = 1e-5)
  }
  M <- coef(s)
  expect_equal(dim(M), c(6, 3))
  expect_equal(colnames(M), c("prior_sd = 0.3", "prior_sd = 1", "prior_sd = 3"))
  expect_true(all(abs(M[, 1]) < abs(M[, 3])))
  tab <- summary(s)
  expect_equal(tab$prior_sd, rep(c(0.3, 1, 3), each = 6))
  expect_equal(tab$estimate, as.numeric(M))
  expect_output(print(s), "3 fits over prior_sd.*converged")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(s))
  expect_error(plot(s, pars = "zz"), "no `zz`")
})

test_that("a grid of two names, a function of your own, Gibbs", {
  m <- jaba.graph::jaba_model({
    mu ~ normal(m0, s0)
    y ~ normal(mu, 1, observed = TRUE)
  })
  y <- c(1, 2, 3)
  s <- cond_fit_set(m, list(y = y), over = list(m0 = c(0, 5), s0 = c(1, 2)))
  expect_equal(nrow(s$grid), 4)
  post <- with(s$grid, (sum(y) + m0 / s0^2) / (3 + 1 / s0^2))
  expect_equal(as.numeric(coef(s)), post, tolerance = 1e-6)
  g <- cond_fit_set(m, list(y = y, s0 = 1), over = list(m0 = c(0, 5)), fit = cond_gibbs, n_iter = 200, n_burn = 50)
  expect_s3_class(g$fits[[2]], "jaba_cond_gibbs")
  expect_true("ess" %in% names(summary(g)))
  own <- cond_fit_set(m, list(y = y), over = list(m0 = 0:1, s0 = 1), fit = \(cm) cond_ecm(cm, prior = "ml"))
  expect_equal(as.numeric(coef(own)), c(2, 2), tolerance = 1e-6)
})

test_that("messages name the value; wrong use stops", {
  d <- birt_data("irt")
  expect_error(cond_fit_set(set_model, d, over = list(q = 1:2)), "does not read `q`")
  expect_error(cond_fit_set(set_model, d, over = c(1, 2)), "named list")
  w <- capture_warnings(cond_fit_set(set_model, d, over = list(prior_sd = c(1, 2)), fit = \(cm) { warning("look here"); cond_ecm(cm) }))
  expect_equal(w, c("prior_sd = 1: look here", "prior_sd = 2: look here"))
})
