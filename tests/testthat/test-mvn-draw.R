# Draws of multivariate normal blocks (.mvn_draw_prec() in C++ and the same algorithm in R)

# The same order of random numbers: D values of rnorm() per unit
mvn_draw_units_r <- function(Q, num) {
  D <- ncol(num)
  t(vapply(seq_len(nrow(num)), \(i) {
    L <- chol(Q[, , i])
    mu <- backsolve(L, forwardsolve(t(L), num[i, ]))
    mu + backsolve(L, stats::rnorm(D))
  }, numeric(D)))
}

rand_prec <- function(D, s) {
  A <- matrix(sin(seq_len(D * D) * 1.7 + s), D) + diag(D)
  crossprod(A) + diag(0.3, D)
}

test_that("the C++ draw equals the R version with the same seed", {
  D <- 3
  n <- 50
  Q <- array(unlist(lapply(seq_len(n), \(i) rand_prec(D, i))), c(D, D, n))
  num <- matrix(cos(seq_len(n * D)), n, D)
  set.seed(1)
  a <- .mvn_draw_prec(Q, num)
  set.seed(1)
  b <- mvn_draw_units_r(Q, num)
  expect_equal(a, b, tolerance = 1e-12)
  # One dimension, a single unit
  set.seed(2)
  a <- mvn_draw_units(array(2, c(1, 1, 1)), matrix(1, 1, 1), "x")
  set.seed(2)
  expect_equal(a, mvn_draw_units_r(array(2, c(1, 1, 1)), matrix(1, 1, 1)), tolerance = 1e-12)
})

test_that("draws with a shared precision match the target mean and covariance", {
  D <- 3
  n <- 40000
  P <- rand_prec(D, 0)
  b <- c(1, -0.5, 2)
  set.seed(3)
  x <- mvn_draw_units(array(P, c(D, D, n)), matrix(b, n, D, byrow = TRUE), "x")
  S <- solve(P)
  mu <- drop(S %*% b)
  se <- sqrt(diag(S) / n)
  expect_lt(max(abs(colMeans(x) - mu) / se), 5)
  expect_lt(max(abs(stats::cov(x) - S) / sqrt(outer(diag(S), diag(S)) / n)), 6)
})

test_that("draws with a per-unit precision match each unit's target", {
  # A different Q_i for each unit: the standardized U_i (x_i - mu_i) must be iid N(0, I)
  D <- 3
  n <- 40000
  Q <- array(0, c(D, D, n))
  num <- matrix(0, n, D)
  for (i in seq_len(n)) {
    Q[, , i] <- rand_prec(D, i / 7)
    num[i, ] <- sin(i + 1:3)
  }
  set.seed(4)
  x <- mvn_draw_units(Q, num, "x")
  z <- t(vapply(seq_len(n), \(i) {
    U <- chol(Q[, , i])
    drop(U %*% (x[i, ] - solve(Q[, , i], num[i, ])))
  }, numeric(D)))
  expect_lt(max(abs(colMeans(z))) * sqrt(n), 5)
  expect_lt(max(abs(stats::cov(z) - diag(D))) * sqrt(n), 6)
  # Three groups with different Q, 15000 units each: sample means and covariances within the groups against the target
  m <- 15000
  Qs <- lapply(1:3, \(s) rand_prec(2, s))
  bs <- list(c(1, 0), c(-2, 1), c(0.5, 3))
  Q3 <- array(unlist(lapply(Qs, \(P) rep(P, m))), c(2, 2, 3 * m))
  num3 <- do.call(rbind, lapply(bs, \(b) matrix(b, m, 2, byrow = TRUE)))
  set.seed(5)
  x3 <- mvn_draw_units(Q3, num3, "x")
  for (s in 1:3) {
    xs <- x3[(s - 1) * m + seq_len(m), ]
    S <- solve(Qs[[s]])
    expect_lt(max(abs(colMeans(xs) - drop(S %*% bs[[s]])) / sqrt(diag(S) / m)), 5)
    expect_lt(max(abs(stats::cov(xs) - S) / sqrt(outer(diag(S), diag(S)) / m)), 6)
  }
})

test_that("no units give no rows, and a distribution that is not finite stops with the name of the variable", {
  expect_equal(nrow(mvn_draw_units(array(1, c(2, 2, 0)), matrix(0, 0, 2), "x")), 0L)
  expect_error(mvn_draw_units(array(c(1, 0, 0, Inf), c(2, 2, 1)), matrix(0, 1, 2), "x"), "conditional distribution of `x` is not finite")
  expect_error(mvn_draw_units(array(diag(2), c(2, 2, 1)), matrix(NaN, 1, 2), "x"), "conditional distribution of `x` is not finite")
})
