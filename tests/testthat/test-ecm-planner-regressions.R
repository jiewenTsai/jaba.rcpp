test_that("jaba.rcpp::ecm() and jaba.rcpp::gibbs() expose declarative capabilities and stay single-path", {
  m_ecm <- ecm()
  m_gibbs <- gibbs()
  expect_equal(m_ecm$capabilities$mode, "point")
  expect_true(m_ecm$capabilities$has_marginal_lik)
  expect_false(m_ecm$capabilities$requires_gllvam)
  expect_equal(m_gibbs$capabilities$mode, "mcmc")
  expect_true("cut_from" %in% m_gibbs$capabilities$supports_actions)
  expect_true(m_gibbs$capabilities$supports_crossed_mixed)

  # Single-path ecm() fits standard 1PL & agrees with frozen jaba.rtmb::direct_max()
  set.seed(20261228L)
  N <- 40L; J <- 4L
  grid2 <- expand.grid(person = seq_len(N), item = seq_len(J))
  d <- list(y = rbinom(nrow(grid2), 1L, 0.5), person = grid2$person, item = grid2$item, N = N, J = J)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J); theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  g <- jaba.graph::jaba_graph(m, d) |> jaba.graph::integrate_out(theta)
  f_ecm <- jaba.graph::fit(g, ecm(objective = "map"))
  expect_s3_class(f_ecm, "jaba_graph_fit")
  expect_s3_class(f_ecm, "jaba_cond_ecm")
  expect_true(is.finite(as.numeric(logLik(f_ecm))))
  expect_true(is.finite(AIC(f_ecm)))
  expect_true(is.finite(BIC(f_ecm)))

  if (requireNamespace("jaba.rtmb", quietly = TRUE)) {
    f_dm <- jaba.graph::fit(g, jaba.rtmb::direct_max(objective = "map"))
    expect_lt(max(abs(coef(f_ecm) - coef(f_dm))), 1e-3)
  }
})
