# ecm(starts = ), classes that start equal, and the curvature for probability vectors and class indices

classes_graph <- function(seed, K, N = 300, J = 8) {
  set.seed(seed)
  p <- matrix(sample(c(0.2, 0.8), J * K, TRUE), J)
  Y <- matrix(rbinom(N * J, 1, t(p[, sample(K, N, TRUE)])), N)
  m <- jaba.graph::jaba_model({
    w ~ dirichlet(one)
    p ~ beta(1, 1, dim = c(J, K))
    z ~ categorical(w, dim = N) |> latent()
    y ~ bernoulli(p = p[item, z[person]]) |> manifest()
  })
  jaba.graph::jaba_graph(m, c(jaba.graph::jaba_data(Y), list(K = K, one = rep(1, K))))
}

test_that("the best start is kept, set.seed() gives the same ones, and the print says how many reached it", {
  g <- classes_graph(1, 2)
  run <- \(...) {
    set.seed(5)
    suppressWarnings(suppressMessages(jaba.graph::fit(g, ecm("ml", ...))))
  }
  f <- run()
  expect_equal(nrow(f$starts), 10L)
  expect_equal(f$starts$value[f$starts$kept], max(f$starts$value[f$starts$converged]))
  expect_equal(as.numeric(logLik(f)), max(f$starts$value[f$starts$converged]))
  expect_output(print(f), "the highest value was reached by [0-9]+ of 10 starts")
  expect_identical(run()$starts, f$starts)
  expect_null(run(starts = 1)$starts)
  # Your own starting values are one start
  expect_null(run(init = f)$starts)
  expect_error(run(starts = 0), "whole number")
})

test_that("classes with probability vectors start equal, and ecm() leaves that point without a warning", {
  set.seed(2)
  N <- 300
  J <- 6
  z <- rbinom(N, 1, 0.4) + 1
  P <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
  Y <- sapply(seq_len(J), \(j) apply(P[if (j %% 2 == 1) z else 3 - z, ], 1, \(p) sample(3, 1, prob = p)))
  m <- jaba.graph::jaba_model({
    w ~ dirichlet(one2)
    p ~ dirichlet(one3, dim = c(J, 2))
    z ~ categorical(w, dim = N) |> latent()
    y ~ categorical(p[item, z[person], ]) |> manifest()
  })
  m2 <- jaba.graph::jaba_graph(m, c(jaba.graph::jaba_data(Y), list(one2 = c(1, 1), one3 = rep(1, 3))))
  expect_no_warning(f <- suppressMessages(jaba.graph::fit(m2, ecm("ml", starts = 1))))
  expect_true(f$converged)
})

test_that("class means of data on a large scale start at the data", {
  set.seed(6)
  z <- rbinom(300, 1, 0.5)
  Y <- 500 + 100 * (matrix(rnorm(1200), 300) + 2 * z)
  m <- jaba.graph::jaba_model({
    w ~ dirichlet(rep(1, K))
    mu ~ normal(500, 1000, dim = c(J, K))
    s ~ half_normal(500, dim = J)
    z ~ categorical(w, dim = N) |> latent()
    y ~ normal(mu[item, z[person]], s[item]) |> manifest()
  })
  g <- jaba.graph::jaba_graph(m, c(jaba.graph::jaba_data(Y), list(K = 2)))
  f <- suppressMessages(jaba.graph::fit(g, ecm("ml", starts = 1)))
  expect_true(f$converged)
  mu <- matrix(unname(coef(f)[grep("^mu\\[", names(coef(f)))]), 4)
  mu <- mu[, order(colMeans(mu))]
  expect_equal(mu, sapply(0:1, \(k) colMeans(Y[z == k, ])), tolerance = 0.05)
})
