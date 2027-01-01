
test_that("jaba.graph::fit_layers() says what ecm() and gibbs() did with each variable", {
  set.seed(1)
  d <- list(y = rbinom(120, 1, 0.5), person = rep(1:30, 4), item = rep(1:4, each = 30), N = 30, J = 4)
  g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), d)
  e <- suppressMessages(jaba.graph::fit(g, ecm()))
  how <- jaba.graph::fit_layers(e)
  expect_identical(how$how[how$var == "b"], "one point: maximised")
  expect_match(how$how[how$var == "theta"], sprintf("integrated on %d nodes; 30 units merged into %d patterns", e$n_nodes, e$n_patterns), fixed = TRUE)
  s <- suppressWarnings(jaba.graph::fit(g, gibbs(draws = 20, warmup = 10, chains = 1)))
  how <- jaba.graph::fit_layers(s)
  expect_match(how$how[how$var == "b"], "^drawn")
})

test_that("jaba.graph::fit_layers() does not call a Metropolis step exact, and names a step of your own", {
  set.seed(1)
  g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = 2)
    y ~ normal(X %*% b, 1) |> manifest()
  }), list(X = cbind(1, rnorm(30)), y = rnorm(30)))
  how <- function(...) jaba.graph::fit_layers(suppressWarnings(jaba.graph::fit(g, gibbs(draws = 20, warmup = 10, chains = 1, ...))))$how
  expect_match(how(), "drawn: exact")
  expect_match(how(control = list(mh = "rw")), "Metropolis")
})
