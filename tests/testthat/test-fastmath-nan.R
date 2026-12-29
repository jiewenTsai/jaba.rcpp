test_that("exp_neg_abs propagates NaN in binary and binomial logit_units", {
  X <- array(c(-1, 0, 1), dim = c(3, 1, 1))
  G <- matrix(1, nrow = 1, ncol = 1)
  unit <- 1L
  map <- 1:3
  freq <- numeric(0)

  # Binary branch (size == 1): NaN g0 must produce NaN, not 0
  out_bin_nan <- jaba.rcpp:::.logit_units(1, 1, NaN, G, unit, X, 1L, map, freq)
  expect_equal(dim(out_bin_nan), c(1L, 3L))
  expect_true(all(is.nan(out_bin_nan)))

  # Binomial branch (size > 1): NaN g0 must produce NaN
  out_binom_nan <- jaba.rcpp:::.logit_units(1, 2, NaN, G, unit, X, 1L, map, freq)
  expect_equal(dim(out_binom_nan), c(1L, 3L))
  expect_true(all(is.nan(out_binom_nan)))

  # Extreme finite inputs remain finite and accurate
  out_pos <- jaba.rcpp:::.logit_units(1, 1, 1000, G, unit, X, 1L, map, freq)
  expect_equal(dim(out_pos), c(1L, 3L))
  expect_true(all(is.finite(out_pos)))
  expect_equal(as.numeric(out_pos), c(0, 0, 0), tolerance = 1e-12)

  out_neg <- jaba.rcpp:::.logit_units(1, 1, -1000, G, unit, X, 1L, map, freq)
  expect_equal(dim(out_neg), c(1L, 3L))
  expect_true(all(is.finite(out_neg)))
  expect_equal(as.numeric(out_neg), c(-1001, -1000, -999), tolerance = 1e-12)
})

test_that("louis_scores does not fabricate finite scores from NaN eta", {
  X <- array(c(-1, 0, 1), dim = c(3, 1, 1))
  W <- matrix(c(0.25, 0.5, 0.25), nrow = 1, ncol = 3)
  size <- 1
  task <- list(
    kind = 0L,
    y = 1,
    a1 = 1,
    g0 = NaN,
    dg0 = 1,
    dls = numeric(0),
    freq = numeric(0),
    G = matrix(1, nrow = 1, ncol = 1),
    dG = matrix(0, nrow = 1, ncol = 1),
    unit = 1L,
    col = 1L
  )
  sc <- jaba.rcpp:::.louis_scores(list(task), X, W, size, 1L)
  expect_equal(dim(sc), c(1L, 1L))
  expect_equal(as.numeric(sc), 0)
})
