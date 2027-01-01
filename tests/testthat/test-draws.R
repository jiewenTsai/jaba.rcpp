test_that("PG(n, z) draws have the mean n tanh(z / 2) / (2 z)", {
  set.seed(1)
  z <- c(0.01, 1, 3)
  for (n in c(1, 2)) {
    w <- matrix(jaba.rcpp:::.draw_aug_stream(0L, n, rep(z, 4000), sample.int(1e6, 1), sample.int(1e6, 1)), 3)
    expected <- n * tanh(z / 2) / (2 * z)
    se <- apply(w, 1, stats::sd) / sqrt(4000)
    expect_lt(max(abs(rowMeans(w) - expected) / se), z_max)
  }
})

test_that("truncated normal and Albert-Chib draws respect their bounds", {
  set.seed(2)
  x <- jaba.rcpp:::.draw_tgauss(rep(1, 500), rep(-3, 500), rep(0, 500), rep(Inf, 500))
  expect_true(all(x >= 0))
  z <- jaba.rcpp:::.draw_aug_stream(1L, rep(c(0, 1), 250), rep(0.5, 500), 3, 4)
  expect_true(all(z[c(TRUE, FALSE)] < 0))
  expect_true(all(z[c(FALSE, TRUE)] > 0))
  # The means of N(0.5, 1) below 0 and above 0
  z <- jaba.rcpp:::.draw_aug_stream(1L, rep(c(0, 1), 2e4), rep(0.5, 4e4), 5, 6)
  expected <- 0.5 + c(-dnorm(0.5) / pnorm(-0.5), dnorm(0.5) / pnorm(0.5))
  z <- matrix(z, 2)
  expect_lt(max(abs(rowMeans(z) - expected) / (apply(z, 1, stats::sd) / sqrt(ncol(z)))), z_max)
})
