# Type 5: latent classes and DINA. The likelihood is an exact sum over the classes, without integration error.
# Standard errors, several starts, Gibbs against a posterior written by hand, Geweke
source(test_path("test-eight-tools.R"), local = TRUE)

lca_model <- jaba.graph::jaba_model({
  w ~ dirichlet(rep(2, 2))
  p ~ beta(2, 2, dim = c(J, 2))
  z ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
})
dina_model <- jaba.graph::jaba_model({
  pk ~ beta(2, 2, dim = 2)
  al ~ enumerate(bernoulli(p = pk, dim = c(N, 2)))
  g ~ beta(2, 5, dim = J)
  h ~ beta(5, 2, dim = J)
  m <- prod(al[person, ]^Q[item, ])
  y ~ bernoulli(p = m * h[item] + (1 - m) * g[item], observed = TRUE)
})

class_case <- function(type, N, seed) {
  set.seed(seed)
  J <- 6
  i <- seq_len(J)
  if (type == "lca") {
    z <- 1 + rbinom(N, 1, 0.4)
    P <- cbind(seq(0.15, 0.4, length.out = J), seq(0.85, 0.6, length.out = J))
    Y <- matrix(rbinom(N * J, 1, t(P[, z])), N)
    pt <- eight_patterns(Y)
    list(cm = cond_model(lca_model, eight_long(Y)), J = J, start = c(0.3, rep(-1, J), rep(1, J)),
      # x is the proportion of the first class, followed by the probabilities correct in the two classes
      f = function(x) {
        if (any(x <= 0 | x >= 1)) return(-Inf)
        p <- matrix(x[-1], J)
        sum(pt$n * eight_row_lse(sweep(pt$Y %*% log(p) + (1 - pt$Y) %*% log1p(-p), 2, log(c(x[1], 1 - x[1])), `+`)))
      },
      pick = \(v) c(v$w[1], v$p),
      prior = \(x) sum(dbeta(x, 2, 2, log = TRUE)),
      draw = \(v) { w <- runif(1, 0.1, 0.9); list(w = c(w, 1 - w), p = matrix(runif(2 * J), J)) })
  } else {
    Q <- rbind(diag(2), diag(2), 1, 1)
    A <- cbind(rbinom(N, 1, 0.5), rbinom(N, 1, 0.6))
    has <- \(a) vapply(i, \(j) prod(a^Q[j, ]), 1)
    Y <- matrix(rbinom(N * J, 1, t(apply(A, 1, \(a) 0.2 + 0.6 * has(a)))), N)
    pt <- eight_patterns(Y)
    classes <- as.matrix(expand.grid(0:1, 0:1))
    M <- apply(classes, 1, has)
    list(cm = cond_model(dina_model, c(eight_long(Y), list(Q = Q))), J = J, start = c(0, 0, rep(-1, J), rep(1, J)),
      # x is the proportions of the two attributes, the guessing probabilities, the probabilities correct with the attributes
      f = function(x) {
        if (any(x <= 0 | x >= 1)) return(-Inf)
        p <- M * x[8 + i] + (1 - M) * x[2 + i]
        lw <- drop(classes %*% log(x[1:2]) + (1 - classes) %*% log1p(-x[1:2]))
        sum(pt$n * eight_row_lse(sweep(pt$Y %*% log(p) + (1 - pt$Y) %*% log1p(-p), 2, lw, `+`)))
      },
      pick = \(v) c(v$pk, v$g, v$h),
      prior = \(x) sum(dbeta(x[1:2], 2, 2, log = TRUE)) + sum(dbeta(x[2 + i], 2, 5, log = TRUE)) + sum(dbeta(x[8 + i], 5, 2, log = TRUE)),
      # All starts are on the side where the guessing probability is below the probability correct with the attributes
      draw = \(v) list(pk = runif(2, 0.1, 0.9), g = runif(J, 0.02, 0.48), h = runif(J, 0.52, 0.98)))
  }
}

test_that("LCA and DINA: maximum, standard errors, and starts (exact sum over the classes)", {
  for (type in c("lca", "dina")) {
    k <- class_case(type, N = 400, seed = 23)
    set.seed(1)
    init <- utils::modifyList(k$cm$values, k$draw(k$cm$values))
    expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-11, init = init))
    top <- expect_eight_top(fit, k$f, k$pick, type)
    best <- eight_climb(\(u) k$f(plogis(u)), k$start)$value
    expect_equal(top, best, tolerance = 1e-8, label = type)
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, type, n = 8)
  }
})

test_that("DINA: the default start and starts with guess below 1 - slip reach the top; the others can end at a lower maximum", {
  # On the side where the guessing probability is above the probability correct with the attributes, the likelihood has
  # a real local maximum, 11.8 below the highest point. Only a start given by the user on that side leads there. From
  # that point one cannot see that it is higher elsewhere, so there is no warning. The help page says to compare several
  # starts when giving your own
  set.seed(1504)
  N <- 150
  i <- 1:6
  Q <- rbind(diag(2), diag(2), 1, 1)
  A <- cbind(rbinom(N, 1, 0.5), rbinom(N, 1, 0.6))
  M <- vapply(i, \(j) A[, 1]^Q[j, 1] * A[, 2]^Q[j, 2], numeric(N))
  g <- runif(6, 0.1, 0.3)
  h <- runif(6, 0.7, 0.9)
  Y <- matrix(rbinom(N * 6, 1, c(t(t(M) * h + t(1 - M) * g))), N)
  cm <- cond_model(dina_model, c(eight_long(Y), list(Q = Q)))
  right <- cond_ecm(cm, prior = "ml")
  low <- function(s, ordered) {
    set.seed(s)
    x <- list(pk = runif(2), g = runif(6), h = runif(6))
    if (ordered) x[c("g", "h")] <- list(pmin(x$g, x$h), pmax(x$g, x$h))
    r <- eight_run(cond_ecm(cm, prior = "ml", init = utils::modifyList(cm$values, x)))
    c(as.numeric(logLik(right)) - as.numeric(logLik(r$value)), r$value$converged)
  }
  good <- vapply(1:8, low, numeric(2), ordered = TRUE)
  expect_lt(max(good[1, ]), 1e-4)
  free <- vapply(1:8, low, numeric(2), ordered = FALSE)
  # No start ends higher than the default one, and those that end lower are at real maxima (converged)
  expect_gt(min(free[1, ]), -1e-4)
  expect_true(all(free[2, ] == 1))
})

test_that("LCA and DINA: the Gibbs sampler has the hand-written posterior", {
  skip_on_cran()
  # The posterior of the LCA is symmetric when the classes are swapped: the class with the lower probability correct on the
  # first item is put first. After the swap the mode is the same one, so the reference uses only one side
  k <- class_case("lca", N = 150, seed = 24)
  name <- c("w", sprintf("p%d", 1:12))
  sorted <- \(x) if (x[2] < x[8]) x else c(1 - x[1], x[8:13], x[2:7])
  lp <- \(u) { x <- plogis(u); k$f(x) + k$prior(x) + sum(dlogis(u, log = TRUE)) }
  ref <- eight_posterior(lp, k$start, \(u) stats::setNames(sorted(plogis(u)), name))
  set.seed(1)
  g <- cond_gibbs(k$cm, n_iter = 6000, n_burn = 500, monitor = c("w", "p"))
  D <- g$draws[, c("w[1]", sprintf("p[%d,%d]", 1:6, rep(1:2, each = 6)))]
  D <- t(apply(D, 1, sorted))
  colnames(D) <- name
  expect_eight_posterior(D, ref, "lca")

  k <- class_case("dina", N = 150, seed = 24)
  name <- c("pk[1]", "pk[2]", sprintf("g[%d]", 1:6), sprintf("h[%d]", 1:6))
  ref <- eight_posterior(\(u) { x <- plogis(u); k$f(x) + k$prior(x) + sum(dlogis(u, log = TRUE)) }, k$start, \(u) stats::setNames(plogis(u), name))
  set.seed(2)
  init <- k$cm$values
  init$g[] <- 0.2
  init$h[] <- 0.8
  g <- cond_gibbs(k$cm, n_iter = 6000, n_burn = 500, init = init, monitor = c("pk", "g", "h"))
  expect_eight_posterior(g$draws, ref, "dina")
})

test_that("Geweke: LCA and DINA with beta priors reproduce the prior", {
  skip_on_cran()
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  d <- list(N = 5, J = 3, person = rep(1:5, 3), item = rep(1:3, each = 5), y = rep(0:1, length.out = 15))
  set.seed(25)
  expect_lt(max(abs(cond_geweke(cond_model(lca_model, d), n_iter = 6000, n_forward = 10000)$z)), z_max)
  expect_lt(max(abs(cond_geweke(cond_model(dina_model, c(d, list(Q = Q))), n_iter = 6000, n_forward = 10000)$z)), z_max)
})
