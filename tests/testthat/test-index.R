# Index out of range, a variable larger than the data, names of the data

idx_model <- jaba.graph::jaba_model({
  b ~ normal(0, 1, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("an index outside 1..size stops with its value", {
  d <- sim_2pl(N = 20, J = 4)
  bad <- d
  bad$item[7] <- 0L
  expect_error(cond_model(idx_model, bad), "item.* 0")
  bad$item[7] <- 999L
  expect_error(cond_model(idx_model, bad), "item.*999")
  bad$item <- d$item + 0.5
  expect_error(cond_model(idx_model, bad), "item")
})

test_that("elements that no row reads are named in a message, and keep their prior", {
  d <- sim_2pl(N = 20, J = 4)
  d$N <- 23
  expect_message(cm <- cond_model(idx_model, d), "3 of the 23 elements of `theta`")
  d$N <- 20
  expect_no_message(cond_model(idx_model, d))
})

test_that("a response without variation in a group with its own sd stops", {
  d <- sim_2pl(N = 20, J = 3)
  d$log_t[d$item == 2] <- 1.2
  m <- jaba.graph::jaba_model({
    be ~ normal(0, 2, dim = J)
    se ~ half_normal(1, dim = J)
    log_t ~ normal(be[item], se[item], observed = TRUE)
  })
  expect_error(cond_model(m, d), "`log_t` has the same value \\(1.2\\)")
  # The posterior is proper when the density of the prior is 0 at 0
  m2 <- jaba.graph::jaba_model({
    be ~ normal(0, 2, dim = J)
    se ~ lognormal(0, 1, dim = J)
    log_t ~ normal(be[item], se[item], observed = TRUE)
  })
  expect_no_error(cond_model(m2, d))
})

test_that("a data vector may have any name", {
  set.seed(1)
  x <- rnorm(12)
  y <- 0.5 * x + rnorm(12)
  for (nm in c("x", "values", "k", "d", "n", "row", "a", "c")) {
    m <- eval(substitute(jaba.graph::jaba_model({
      b0 ~ normal(0, 1)
      y ~ normal(b0 * X, 1, observed = TRUE)
    }), list(X = as.name(nm))))
    cm <- cond_model(m, stats::setNames(list(y, x), c("y", nm)))
    expect_equal(cond_ecm(cm)$values$b0, sum(x * y) / (sum(x^2) + 1), tolerance = 1e-6)
  }
})
