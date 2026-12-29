test_that("order_steps() keeps every reader of the augmentation variables behind it, also a curve block", {
  set.seed(21)
  Z <- matrix(rnorm(40), 20)
  m <- jaba.graph::jaba_model({
    m ~ student_t(5, 0, 1.5)
    s ~ half_t(3, 1)
    w ~ normal(0, s, dim = 2)
    y ~ bernoulli(probit = m + Z %*% w, observed = TRUE)
  })
  s <- cond_setup(cond_model(m, list(y = rbinom(20, 1, 0.5), Z = Z)), "gibbs")
  steps <- cond_steps(s)
  expect_true("curve" %in% steps$update)
  expect_error(order_steps(s, c("(augment)", "(joint proposals)", "m", "w")), "this order is not possible")
})

test_that("cond_continue() gives aligned draws after an aligned fit", {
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
  # two chains that start on the two sides of the sign symmetry
  start <- lapply(c(1, -1), \(s) list(a = rep(s * 1.5, J)))
  fit <- jaba.graph::fit(g, gibbs(draws = 100, warmup = 100, chains = 2, start = start))
  more <- cond_continue(fit, 100)
  expect_identical(class(more), class(fit))
  expect_equal(nrow(more$draws), 400)
  expect_true(all(more$draws[, "a[1]"] > 0) || all(more$draws[, "a[1]"] < 0))
  raw <- jaba.graph::fit(g, gibbs(draws = 50, warmup = 50, chains = 2, start = start, align = FALSE))
  expect_null(cond_continue(raw, 10)$alignment)
})
