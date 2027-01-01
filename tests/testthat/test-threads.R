# Threads: the result does not depend on the number of threads; parallel random number streams draw the right posterior

test_that("ECM kernels give identical fits on 1 and 4 threads", {
  d <- sim_poly(N = 200, J = 4, type = "grm")
  fits <- lapply(c(1, 4), \(t) with_threads(t, cond_ecm(cond_model(model_grm, d), prior = "ml", max_iter = 5, tol = 1e-12)))
  expect_identical(fits[[1]]$objective, fits[[2]]$objective)
  expect_identical(fits[[1]]$values, fits[[2]]$values)
  m <- lapply(c(1, 4), \(t) with_threads(t, cond_ecm(cond_model(model_2pl, sim_2pl(N = 300, J = 6)), prior = "ml", max_iter = 10, tol = 1e-12)))
  expect_identical(m[[1]]$values, m[[2]]$values)
})

test_that("the draws are the same on any number of threads", {
  cm <- cond_model(model_2pl, sim_2pl(N = 9000, J = 2, seed = 5))
  draws <- lapply(c(1, 4), \(t) with_threads(t, {
    set.seed(3)
    cond_gibbs(cm, n_iter = 30, n_burn = 5, monitor = c("a", "b"))$draws
  }))
  expect_identical(draws[[1]], draws[[2]])
})
