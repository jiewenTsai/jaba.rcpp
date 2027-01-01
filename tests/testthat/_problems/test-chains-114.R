# Extracted from test-chains.R:114

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "jaba.rcpp", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
cm_small <- function(seed = 1) cond_model(model_2pl, sim_2pl(N = 40, J = 4, seed = seed))

# test -------------------------------------------------------------------------
skip_if_not_installed("jaba.graph")
set.seed(3)
N <- 150
J <- 6
d <- jaba.graph::jaba_data(matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), rep(1.5, J)))), N, J))
g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = J)
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] - b[item]) |> manifest()
  }), d)
start <- lapply(c(1, -1), \(s) list(a = rep(s * 1.5, J)))
fit <- jaba.graph::fit(g, gibbs(draws = 100, warmup = 100, chains = 2, init = start))
more <- jaba.graph::fit(g, gibbs(draws = 100, init = fit))
expect_equal(nrow(more$draws), 400)
expect_true(all(is.finite(diag(vcov(more)))))
expect_equal(nrow(predict(more, type = "theta")), N)
other <- jaba.graph::jaba_graph(g$model, utils::modifyList(d, list(y = 1 - d$y)))
expect_error(jaba.graph::fit(other, gibbs(init = fit)), "another graph")
expect_error(jaba.graph::fit(g, gibbs(chains = 3, init = start)), "2 sets of values for 3 chains")
