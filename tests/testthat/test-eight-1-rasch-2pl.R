# Type 1: Rasch and 2PL. Estimates, log-likelihood and standard errors against integration written by hand, several
# starts, and a report when a slope goes to infinity
source(test_path("test-eight-tools.R"), local = TRUE)

rasch_sd <- jaba.graph::jaba_model({
  s ~ half_normal(1)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, s, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
two_pl <- jaba.graph::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})
sim_eight_1 <- function(N, J, seed) {
  set.seed(seed)
  matrix(rbinom(N * J, 1, plogis(outer(rnorm(N), runif(J, 0.5, 2)) + rep(rnorm(J), each = N))), N)
}
ll_2pl <- function(Y, rule = eight_rule()) {
  p <- eight_patterns(Y)
  function(a, d) {
    if (any(a < 0)) return(-Inf)
    E <- outer(a, rule$x) + d
    L <- p$Y %*% plogis(E, log.p = TRUE) + (1 - p$Y) %*% plogis(-E, log.p = TRUE)
    sum(p$n * eight_row_lse(sweep(L, 2, rule$lw, `+`)))
  }
}

test_that("Rasch with a free SD and 2PL: maximum, standard errors, and six starts (hand-written integral)", {
  J <- 5
  Y <- sim_eight_1(200, J, 21)
  ll <- ll_2pl(Y)
  cases <- list(
    rasch = list(model = rasch_sd, f = \(x) ll(rep(x[1], J), -x[-1]), pick = \(v) c(v$s, v$b), u0 = numeric(J + 1),
      nat = \(u) c(exp(u[1]), u[-1]), draw = \(v) list(s = exp(rnorm(1, 0, 1.2)), b = rnorm(J, 0, 2.5))),
    `2pl` = list(model = two_pl, f = \(x) ll(x[1:J], x[J + 1:J]), pick = \(v) c(v$a, v$d), u0 = numeric(2 * J),
      nat = \(u) c(exp(u[1:J]), u[J + 1:J]), draw = \(v) list(a = exp(rnorm(J, 0, 1.2)), d = rnorm(J, 0, 2.5)))
  )
  for (n in names(cases)) {
    k <- cases[[n]]
    cm <- cond_model(k$model, eight_long(Y))
    expect_no_warning(fit <- cond_ecm(cm, prior = "ml", tol = 1e-10))
    top <- expect_eight_top(fit, k$f, k$pick, n)
    best <- eight_climb(\(u) k$f(k$nat(u)), k$u0)$value
    expect_equal(top, best, tolerance = 1e-8, label = n)
    expect_eight_starts(cm, k$f, k$pick, k$draw, best, n)
  }
})

test_that("2PL: a slope that goes to infinity gives a warning", {
  # 60 persons, 4 items. With the location of the response function fixed, the likelihood grows with the slope, and there is
  # no finite maximum.
  # Data set 4062 stopped at a[4] = 90, and data set 4068 at a[2] = 22 with a standard error of 12.7
  for (k in list(c(4062, 4), c(4068, 2))) {
    j <- k[2]
    Y <- sim_eight_1(60, 4, k[1])
    ll <- ll_2pl(Y, eight_rule(0.01))
    r <- eight_run(cond_ecm(cond_model(two_pl, eight_long(Y)), prior = "ml"))
    v <- r$value$values
    best_cut <- \(slope) optimize(\(cut) ll(replace(v$a, j, slope), replace(v$d, j, -cut * slope)), c(-1.5, 1.5), maximum = TRUE)$objective
    up <- vapply(c(5, 10, 30, 100), best_cut, 1)
    expect_true(all(diff(up) > 1e-3))
    expect_gt(v$a[j], 20)
    expect_true(any(grepl("infinity|finer grid|too coarse", r$warnings)), label = sprintf("seed %d: ecm() warns", k[1]))
    # A finite standard error is wrong too
    s <- eight_run(cond_se(r$value))
    expect_true(is.na(s$value$se$a[j]), label = sprintf("seed %d: no standard error for the slope", k[1]))
  }
})
