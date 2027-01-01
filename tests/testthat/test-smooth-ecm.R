# Smooth curves in cond_ecm(): laplace() integrates out the weights. Reference values: jaba.torch and a separate program
# that looks for the mode of L directly

close_to <- function(got, want, tol) expect_lt(max(abs(got - want) / pmax(abs(want), 1e-8)), tol)
fit_values <- \(f, vars) unlist(f$values[vars], use.names = FALSE)

test_that("a curve on a normal response is at the mode with the weights integrated out", {
  d <- smooth_data1()
  f <- cond_ecm(smooth_cm(smooth_m1, d))
  expect_true(f$converged)
  close_to(fit_values(f, c("curve_sd", "slope", "sigma")), c(0.26331, -0.46573, 0.51035), 1e-4)
  g <- cond_ecm(smooth_cm(smooth_m1, smooth_data1(TRUE)))
  expect_true(g$converged)
  close_to(fit_values(g, c("curve_sd", "slope", "sigma")), c(0.05337, 0.24553, 0.50946), 2e-4)

  # w comes after the parameters and does not count as free parameters
  expect_equal(names(coef(f)), c("level", "slope", "curve_sd", "sigma", sprintf("w[%d]", 1:18)))
  expect_equal(attr(logLik(f), "df"), 4)
  # logLik: the marginal distribution of y is multivariate normal, and the Laplace approximation of this model is exact
  v <- f$values
  S <- v$curve_sd^2 * tcrossprod(d$wiggle) + diag(v$sigma^2, 300)
  r <- d$y - v$level - v$slope * d$line
  exact <- -0.5 * (300 * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(r * solve(S, r)))
  expect_equal(as.numeric(logLik(f)), exact, tolerance = 1e-8)
  expect_output(print(f), "Integrated out (Laplace): w (18)", fixed = TRUE)

  # Data outside the prior make no difference: prior = "ml" still keeps the prior of w
  ml <- cond_ecm(smooth_cm(smooth_m1, d), prior = "ml")
  expect_true(ml$converged)
  expect_gt(as.numeric(logLik(ml)), exact)

  # Band: in a linear Gaussian model, w and slope given the standard deviations have a closed form, and the band must be at
  # least that wide
  s <- summary(f)
  expect_equal(s$par, names(coef(f)))
  expect_true(all(is.finite(s$se)))
  X <- cbind(1, d$line, d$wiggle)
  V <- solve(crossprod(X) / v$sigma^2 + diag(1 / c(5, 1, rep(v$curve_sd, 18))^2))
  A <- cbind(d$line, d$wiggle)[1:20, ]
  given_sd <- sqrt(rowSums((A %*% V[-1, -1]) * A))
  cv <- jaba.graph::smooth_curve(f, d$basis, at = NULL)
  expect_equal(nrow(cv), 101)
  C <- vcov(f)
  j <- c("slope", sprintf("w[%d]", 1:18))
  full <- sqrt(rowSums((A %*% C[j, j]) * A))
  expect_true(all(full > given_sd * (1 - 1e-6)))
  expect_lt(max(full / given_sd), 1.2)
})

test_that("a curve in the mean of an ability", {
  d <- smooth_data2()
  f <- cond_ecm(smooth_cm(smooth_m2, d))
  expect_true(f$converged)
  close_to(fit_values(f, c("curve_sd", "slope")), c(0.3777, -0.4773), 0.01)
  g <- cond_ecm(smooth_cm(smooth_m2, smooth_data2(TRUE)))
  close_to(fit_values(g, c("curve_sd", "slope")), c(0.1321, 0.4557), 0.01)

  # The band is close to that of the sampler
  set.seed(2)
  draws <- cond_gibbs(smooth_cm(smooth_m2, d), n_iter = 3000, n_burn = 1000)
  at <- seq(6, 18, length.out = 41)
  e <- jaba.graph::smooth_curve(f, d$basis, at = at)
  b <- jaba.graph::smooth_curve(draws, d$basis, at = at)
  expect_lt(sqrt(mean((e$curve - b$curve)^2)), 0.03)
  expect_gt(mean(e$se) / mean(b$se), 0.85)
  expect_lt(mean(e$se) / mean(b$se), 1.05)
})

test_that("one curve per group, a curve on a logit, two curves", {
  f <- cond_ecm(smooth_cm(smooth_mA, smooth_dataA()))
  close_to(fit_values(f, c("level", "slope", "curve_sd", "sigma")),
    c(0.12517, 0.59724, -0.44988, 0.21325, 0.46341, 0.09346, 0.47825), 3e-4)

  f <- cond_ecm(smooth_cm(smooth_mB, smooth_dataB()))
  close_to(fit_values(f, c("level", "slope", "curve_sd")), c(0.4779, -0.7560, 1.0523), 0.01)
  f <- cond_ecm(smooth_cm(smooth_mC, smooth_dataC()))
  got <- fit_values(f, c("sigma", "speed_sd", "slope", "curve_sd", "p_slope", "p_sd"))
  expect_lt(max(abs(got - c(0.40827, 0.27901, -0.19600, 0.15161, -0.08598, 0.03179))), 1e-4)
  expect_equal(f$setup$laplace$vars, c("w", "v"))
})

# Differences of L, and differences of the expected objective that the CM step uses (with x_r)
gradients <- function(cm, vars, move = \(v) v) {
  plan <- jaba.rcpp:::ald_blocks_numeric(cond_plan(cm))
  setup <- jaba.rcpp:::ecm_setup(cm, plan, "map", NULL)
  values <- move(cm$values)
  if (!is.null(setup$grid_z)) {
    # First solve for u, then place the grid
    for (i in 1:3) {
      setup <- jaba.rcpp:::adapt_setup_numeric(cm, setup, values)
      values <- jaba.rcpp:::ecm_objective(cm, setup, values)$values
    }
  }
  setup$laplace$tol <- 1e-16
  o <- jaba.rcpp:::ecm_objective(cm, setup, values)
  jaba.rcpp:::laplace_use(setup, o)
  sapply(vars, \(v) {
    b <- plan[[v]]
    h <- 1e-4 * max(1, abs(o$values[[v]][1]))
    at <- function(d) replace(o$values, v, list(replace(o$values[[v]], 1, o$values[[v]][1] + d)))
    L <- \(d) jaba.rcpp:::ecm_objective(cm, setup, at(d))$value
    Q <- \(d) if (is.null(b$unit)) jaba.rcpp:::expected_block_target(cm, setup, b, at(d), o$weights)[1] else
      jaba.rcpp:::expected_unit_target(cm, setup, b, at(d), o$weights)[1]
    c(L = (L(h) - L(-h)) / (2 * h), Q = (Q(h) - Q(-h)) / (2 * h))
  })
}

test_that("the CM steps climb the objective: every term for the uncertainty of the weights", {
  start <- function(v) {
    v$curve_sd[] <- 0.2
    v$sigma[] <- 0.6
    v
  }
  g <- gradients(smooth_cm(smooth_mC, smooth_dataC()), c("sigma", "speed_sd", "curve_sd", "p_sd", "slope", "xi"), start)
  expect_equal(g["L", ], g["Q", ], tolerance = 1e-4)
  # Factor loadings: the slope of the residual changes with the parameters
  set.seed(3)
  N <- 120
  age <- runif(N, 6, 18)
  b <- jaba.graph::smooth_basis(age, k = 10)
  th <- smooth_wave(age) + rnorm(N)
  dat <- list(N = N, J = 4, person = rep(1:N, 4), item = rep(1:4, each = N), line = b$line, wiggle = b$wiggle, K = b$K)
  dat$y <- c(0.6, 1, 0.8, 1.2)[dat$item] * th[dat$person] + rnorm(4 * N, 0, 0.7)
  m <- jaba.graph::jaba_model({
    lam ~ normal(1, 0.5, dim = J)
    nu ~ normal(0, 2, dim = J)
    s ~ half_normal(1, dim = J)
    slope ~ normal(0, 1)
    curve_sd ~ gamma(2, 2)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    theta ~ normal(slope * line + wiggle %*% w, 1, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item] * theta[person], s[item], observed = TRUE)
  })
  cm <- cond_model(m, dat)
  g <- gradients(cm, c("lam", "nu", "s", "slope", "curve_sd"))
  expect_equal(g["L", ], g["Q", ], tolerance = 1e-4)
  f <- cond_ecm(cm)
  expect_true(f$converged)
  chk <- cond_check_ecm(f)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-5)
})

test_that("the closed form and the loop over the nodes agree", {
  cm <- smooth_cm(smooth_mC, smooth_dataC(40, 6))
  setup <- jaba.rcpp:::ecm_setup(cm, jaba.rcpp:::ald_blocks_numeric(cond_plan(cm)), "map", 21)
  setup <- jaba.rcpp:::adapt_setup_numeric(cm, setup, cm$values)
  a <- jaba.rcpp:::ecm_objective(cm, setup, cm$values)
  expect_true(setup$laplace$closed)
  setup$laplace$closed <- FALSE
  b <- jaba.rcpp:::ecm_objective(cm, setup, cm$values)
  expect_equal(a$value, b$value, tolerance = 1e-9)
  expect_equal(a$x, b$x, tolerance = 1e-6)
})

test_that("without laplace() the fit says that the SD is not an estimate", {
  d <- smooth_data1()
  plain <- do.call(jaba.graph::jaba_model, list(quote({
    level ~ normal(0, 5)
    slope ~ normal(0, 1)
    curve_sd ~ gamma(2, 2)
    sigma ~ half_normal(1)
    w ~ normal(0, curve_sd, dim = K)
    y ~ normal(level + slope * line + wiggle %*% w, sigma, observed = TRUE)
  })))
  expect_warning(f <- cond_ecm(smooth_cm(plain, d)), "laplace()", fixed = TRUE)
  if (length(f$zero_sd$zero) > 0) expect_false(f$converged)
  expect_equal(f$zero_sd$joint, "w")
  # An ordinary hierarchical prior: the standard deviation drops to 0
  set.seed(1)
  g <- list(y = rnorm(60, 0, 1), id = rep(1:12, 5), G = 12)
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    sg ~ half_normal(1)
    s ~ half_normal(1)
    b ~ normal(0, sg, dim = G)
    y ~ normal(mu + b[id], s, observed = TRUE)
  })
  expect_warning(f <- cond_ecm(cond_model(m, g)), "the SD of `b` went to 0. This is not an estimate", fixed = TRUE)
  expect_false(f$converged)
})

test_that("an SD of 0 with laplace() is a straight line, and the fit says so", {
  m <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 1)
    curve_sd ~ half_normal(1)
    sigma ~ half_normal(1)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    y ~ normal(level + slope * line + wiggle %*% w, sigma, observed = TRUE)
  })
  d <- smooth_data1(TRUE)
  expect_message(f <- cond_ecm(smooth_cm(m, d)), "`curve_sd` is 0, so the curve is a straight line", fixed = TRUE)
  expect_true(f$converged)
  expect_equal(as.numeric(f$values$curve_sd), 0)
  cv <- jaba.graph::smooth_curve(f, d$basis, at = c(7, 12, 17))
  expect_true(all(is.finite(cv$se)))
  expect_equal(diff(cv$curve)[1], diff(cv$curve)[2], tolerance = 1e-4)
})

test_that("a weak curve ends at an SD of 0 when a straight line is the higher maximum", {
  # The profile has two peaks: su about 0.31 (-155.3096) and 0 (-154.6836), with a valley in between
  hinge <- function(x, K) outer(x, seq(0.1, 0.9, length.out = K), \(a, b) pmax(a - b, 0))
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 50)
    b1 ~ normal(0, 50)
    s ~ half_normal(9)
    su ~ half_normal(20)
    w ~ normal(0, su, dim = K) |> laplace()
    y ~ normal(b0 + b1 * x + Z %*% w, s, observed = TRUE)
  })
  set.seed(312)
  n <- 200
  sample(3, 1)
  x <- sort(runif(n))
  Z <- hinge(x, 9)
  tr <- sample(c(0, 0.1, 0.3, 1), 1)
  y <- 1 + x + drop(Z %*% rnorm(9)) * tr + rnorm(n, 0, 0.5)
  X <- cbind(1, x)
  # Exact likelihood of su / s after maximizing over the other parameters
  profile <- function(ratio) {
    ch <- chol(diag(n) + ratio^2 * tcrossprod(Z))
    r <- qr.resid(qr(backsolve(ch, X, transpose = TRUE)), backsolve(ch, y, transpose = TRUE))
    -0.5 * (n * log(2 * pi * mean(r^2)) + n) - sum(log(diag(ch)))
  }
  inside <- optimize(profile, c(0.4, 1), maximum = TRUE)
  expect_gt(profile(0), inside$objective + 0.5)
  expect_lt(profile(0.3), inside$objective)
  expect_message(f <- cond_ecm(cond_model(m, list(y = y, x = x, Z = Z, K = ncol(Z))), prior = "ml"),
    "`su` is 0, so the curve is a straight line", fixed = TRUE)
  expect_true(f$converged)
  expect_equal(as.numeric(f$values$su), 0)
  expect_equal(tail(f$objective, 1), profile(0), tolerance = 1e-8)
})

test_that("cond_ecm() stops when it cannot integrate the vector", {
  text <- "with laplace() only when it has a normal prior and enters normal, logit or probit rows through a sum such as Z %*%"
  stops <- function(code, dat, also = "gibbs()") {
    cm <- cond_model(do.call(jaba.graph::jaba_model, list(code)), dat)
    err <- suppressWarnings(tryCatch(cond_ecm(cm), error = conditionMessage))
    expect_match(err, text, fixed = TRUE)
    expect_match(err, also, fixed = TRUE)
  }
  set.seed(1)
  n <- 60
  b <- jaba.graph::smooth_basis(runif(n), k = 6)
  d <- list(n = n, line = b$line, wiggle = b$wiggle, K = b$K, id = rep(1:4, 15), G = 4, y = rnorm(n), k = rpois(n, 2), z = rbinom(n, 1, 0.5))
  stops(quote({ s ~ gamma(2, 2); w ~ normal(0, s, dim = K) |> laplace(); k ~ poisson(exp(wiggle %*% w), observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); w ~ normal(0, s, dim = K) |> laplace(); y ~ normal(0, exp(wiggle %*% w), observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); w ~ normal(0, s, dim = K, lower = -2) |> laplace(); y ~ normal(wiggle %*% w, 1, observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); w ~ student_t(4, 0, s, dim = K) |> laplace(); y ~ normal(wiggle %*% w, 1, observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); c ~ normal(1, 1); w ~ normal(0, s, dim = K) |> laplace(); y ~ normal(c * (wiggle %*% w), 1, observed = TRUE) }),
    d, "multiplied by another unknown")
  d$r <- sample(1:3, n, TRUE)
  d$Y <- cbind(d$y, rnorm(n))
  d$S <- diag(2)
  d$K2 <- 2
  stops(quote({ s ~ gamma(2, 2); cut ~ normal(0, 2, dim = 2) |> ordered(); w ~ normal(0, s, dim = K) |> laplace()
    r ~ ordered_logistic(wiggle %*% w, cut, observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); w ~ normal(0, s, dim = K) |> laplace(); y ~ asymmetric_laplace(wiggle %*% w, 1, 0.5, observed = TRUE) }), d)
  stops(quote({ s ~ gamma(2, 2); w ~ normal(0, s, dim = K) |> laplace(); m ~ normal(0, 1, dim = K2)
    z1 ~ categorical(c(0.5, 0.5), dim = n) |> enumerate(); y ~ normal(m[z1] + wiggle %*% w, 1, observed = TRUE) }), d, "enumerate()")
  # The sampler with collapse = TRUE does not integrate out w
  cm <- smooth_cm(smooth_m2, smooth_data2(N = 40, J = 4))
  expect_error(cond_gibbs(cm, collapse = TRUE), "Use collapse = FALSE", fixed = TRUE)
  expect_error(cond_ecm(cm, bounds = list(w = c(-1, 1))), "cannot have `bounds`", fixed = TRUE)
  # The other methods work as usual
  fit <- cond_ecm(cm)
  expect_length(fit$eap, 40)
  expect_equal(nrow(confint(fit)), length(coef(fit)))
  expect_true(is.finite(BIC(fit)))
})
