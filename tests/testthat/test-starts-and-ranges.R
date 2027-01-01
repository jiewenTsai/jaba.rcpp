test_that("answers outside the range of the distribution stop, for every distribution", {
  for (line in list(quote(y ~ half_t(3, s) |> manifest()), quote(y ~ half_normal(s) |> manifest()), quote(y ~ exponential(s) |> manifest()))) {
    g <- jaba.graph::jaba_graph(eval(bquote(jaba.graph::jaba_model({ s ~ half_normal(2); .(line) }))), list(y = c(0.5, -2, 1)))
    expect_error(jaba.graph::fit(g, ecm()), "values below 0 \\(first at element 2: -2\\)")
  }
  u <- jaba.graph::jaba_graph(jaba.graph::jaba_model({ s ~ half_normal(2); y ~ uniform(0, 1) |> manifest(); z ~ normal(0, s) |> manifest() }), list(y = c(0.5, 3), z = c(1, 2)))
  expect_error(jaba.graph::fit(u, ecm()), "values above 1")
})

test_that("gibbs(init = ) moves each chain away from the fit that it starts from", {
  set.seed(1)
  d <- list(y = rbinom(160, 1, 0.5), person = rep(1:40, 4), item = rep(1:4, each = 40), N = 40, J = 4)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g <- jaba.graph::jaba_graph(m, d)
  f <- suppressMessages(jaba.graph::fit(jaba.graph::integrate_out(g, theta), ecm()))
  seen <- list()
  suppressMessages(trace("gibbs_run", where = asNamespace("jaba.rcpp"), print = FALSE, tracer = bquote(.(function(x) seen[[length(seen) + 1L]] <<- x$b)(init))))
  on.exit(suppressMessages(untrace("gibbs_run", where = asNamespace("jaba.rcpp"))))
  suppressWarnings(jaba.graph::fit(g, gibbs(draws = 2, warmup = 0, chains = 2, init = f)))
  expect_length(seen, 2L)
  expect_gt(max(abs(seen[[1L]] - seen[[2L]])), 0.01)
})
