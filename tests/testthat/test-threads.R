# Threads: the result does not depend on the number of threads; parallel random number streams draw the right posterior

test_that("ECM kernels give identical fits on 1 and 4 threads", {
  d <- sim_poly(N = 200, J = 4, type = "grm")
  fits <- lapply(c(1, 4), \(t) with_threads(t, cond_ecm(cond_model(model_grm, d), prior = "ml", max_iter = 5, tol = 1e-12)))
  expect_identical(fits[[1]]$objective, fits[[2]]$objective)
  expect_identical(fits[[1]]$values, fits[[2]]$values)
  m <- lapply(c(1, 4), \(t) with_threads(t, cond_ecm(cond_model(model_2pl, sim_2pl(N = 300, J = 6)), prior = "ml", max_iter = 10, tol = 1e-12)))
  expect_identical(m[[1]]$values, m[[2]]$values)
})

test_that("stream RNG: same draws on any number of threads, same posterior as R's generator", {
  cm <- cond_model(model_2pl, sim_2pl(N = 9000, J = 2, seed = 5))
  draws <- lapply(c(1, 4), \(t) with_threads(t, {
    set.seed(3)
    cond_gibbs(cm, n_iter = 30, n_burn = 5, rng = "stream", monitor = c("a", "b"))$draws
  }))
  expect_identical(draws[[1]], draws[[2]])
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  cm <- cond_model(model_2pl, sim_2pl(N = 300, J = 5, seed = 6))
  set.seed(4)
  gr <- cond_gibbs(cm, n_iter = 3000, n_burn = 500, rng = "r", monitor = c("a", "b"))$draws
  set.seed(4)
  gs <- cond_gibbs(cm, n_iter = 3000, n_burn = 500, rng = "stream", monitor = c("a", "b"))$draws
  # Batch-means standard errors of each of the two chains
  bse <- function(x) sd(colMeans(matrix(x, 100))) / sqrt(ncol(matrix(x, 100)))
  z <- (colMeans(gr) - colMeans(gs)) / sqrt(apply(gr, 2, bse)^2 + apply(gs, 2, bse)^2)
  expect_lt(max(abs(z)), 4)
})
