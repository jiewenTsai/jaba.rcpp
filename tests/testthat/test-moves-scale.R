# Finding the group moves does not depend on the unit: with the data times S, the moves are the same and the posterior
# differs only by the factor S

shift_model <- jaba.graph::jaba_model({
  beta ~ normal(0, S)
  theta ~ normal(0, S, dim = N)
  y ~ normal(theta[person] + beta, S, observed = TRUE)
})
shift_data <- function(S) {
  set.seed(4)
  N <- 20
  person <- rep(1:N, 4)
  list(y = S * (rnorm(80) + 1.5 + rnorm(N)[person]), person = person, N = N, S = S)
}
# Posterior of beta: the variance of the person means is S^2 (1 + 1/4), the prior N(0, S^2)
shift_exact <- function(d) {
  m <- tapply(d$y, d$person, mean) / d$S
  prec <- length(m) / 1.25 + 1
  c(mean = sum(m) / 1.25 / prec, sd = 1 / sqrt(prec))
}
move_names <- function(cm) {
  vapply(group_moves(cm, cond_plan(cm)), \(m) paste(m$type, m$t, paste(names(m$coef), unlist(m$coef)), m$quadratic), "")
}

test_that("data times 1e8 or 1e-8 gives the same moves and the same posterior", {
  ref <- move_names(cond_model(shift_model, shift_data(1)))
  expect_equal(ref, "shift theta beta -1 TRUE")
  for (S in c(1e8, 1e-8)) {
    d <- shift_data(S)
    cm <- cond_model(shift_model, d)
    expect_equal(move_names(cm), ref)
    set.seed(1)
    expect_lt(max(cond_check_mixing(cm)), 1e-6)
    x <- as.matrix(cond_gibbs(cm, n_iter = 4000, n_burn = 500))[, "beta"] / S
    ex <- shift_exact(d)
    expect_equal(mean(x), ex[["mean"]], tolerance = 0.03)
    expect_equal(sd(x), ex[["sd"]], tolerance = 0.06)
  }
})

test_that("a scale move is found for 2PL slopes at any size, and never a wrong one", {
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 1, dim = J)
    tau ~ half_normal(S)
    theta ~ normal(0, tau, dim = N)
    y ~ normal(a[item] * theta[person], S, observed = TRUE)
  })
  set.seed(2)
  N <- 30
  J <- 4
  y <- rnorm(N * J) + rep(rnorm(N), J)
  find <- function(S) {
    cm <- cond_model(m, list(y = S * y, person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J, S = S))
    list(moves = move_names(cm), check = max(cond_check_mixing(cm)))
  }
  a <- find(1)
  b <- find(1e8)
  expect_true(any(grepl("scale theta a -1", a$moves)))
  expect_equal(b$moves, a$moves)
  expect_lt(b$check, 1e-3)
})

test_that("a spike that is far too narrow gives a warning before the sampling", {
  m <- jaba.graph::jaba_model({
    gam ~ bernoulli(0.5, dim = J)
    lam ~ normal(0, sqrt(gam * 1 + (1 - gam) * v0), dim = J)
    y ~ normal(lam[g], 1, observed = TRUE)
  })
  set.seed(1)
  J <- 3
  g <- rep(1:J, each = 20)
  d <- list(y = rnorm(60, c(0, 0.5, 1)[g]), g = g, J = J)
  expect_warning(cond_gibbs(cond_model(m, c(d, v0 = 1e-6)), n_iter = 5, n_burn = 5), "narrow spike")
  expect_no_warning(cond_gibbs(cond_model(m, c(d, v0 = 1e-2)), n_iter = 5, n_burn = 5))
})
