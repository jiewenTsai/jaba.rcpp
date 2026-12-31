
test_that("fit_layers() says what ecm() and gibbs() did with each variable", {
  set.seed(1)
  d <- list(y = rbinom(120, 1, 0.5), person = rep(1:30, 4), item = rep(1:4, each = 30), N = 30, J = 4)
  g <- jaba_graph(jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), d)
  e <- suppressMessages(fit(g, ecm()))
  how <- jaba.graph::fit_layers(e)
  expect_identical(how$how[how$var == "b"], "one point: maximised")
  expect_match(how$how[how$var == "theta"], sprintf("integrated on %d nodes; 30 units merged into %d patterns", e$n_nodes, e$n_patterns), fixed = TRUE)
  s <- suppressWarnings(fit(g, gibbs(draws = 20, warmup = 10, chains = 1)))
  how <- jaba.graph::fit_layers(s)
  expect_match(how$how[how$var == "b"], "^drawn")
})
