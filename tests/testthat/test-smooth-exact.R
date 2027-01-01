# Smooth curves: checks about the mode of L, units, 0 and the basis. The reference values are optim() directly on L, or
# the same data in another unit

quiet <- \(e) suppressMessages(suppressWarnings(e))
smooth_binary <- function(seed, n, f, ...) {
  set.seed(seed)
  x <- runif(n)
  b <- jaba.graph::smooth_basis(x, ...)
  list(y = rbinom(n, 1, plogis(f(x))), line = b$line, wiggle = b$wiggle, K = b$K, basis = b)
}

test_that("the fit is at the mode of the objective for logit and probit rows", {
  at_mode <- function(f) {
    L <- function(p) {
      v <- f$values
      v$level[] <- p[1]
      v$slope[] <- p[2]
      v$curve_sd[] <- exp(p[3])
      jaba.rcpp:::ecm_objective(f$cm, f$setup, v)$value
    }
    p0 <- c(coef(f)[1:2], log(coef(f)[3]))
    o <- optim(p0, L, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14))
    expect_true(f$converged)
    expect_lt(max(abs(o$par - p0)), 1e-3)
  }
  # When few persons answer correctly, leaving out the third-order term makes a difference of up to 5%
  at_mode(cond_ecm(smooth_cm(smooth_mB, smooth_binary(3, 600, \(x) -3 + 1.5 * sin(2 * pi * x)))))
  probit <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 2)
    curve_sd ~ gamma(2, 2)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    y ~ bernoulli(probit = level + slope * line + wiggle %*% w, observed = TRUE)
  })
  at_mode(cond_ecm(smooth_cm(probit, smooth_binary(4, 400, \(x) -2 + 3 * sin(2 * pi * x)))))
})

test_that("a small binary sample converges and is not reported as a boundary", {
  # It used to be pulled back once every 25 iterations and ran all 1000 iterations
  m <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 1)
    curve_sd ~ gamma(2, 2)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    y ~ bernoulli(logit = level + slope * line + wiggle %*% w, observed = TRUE)
  })
  set.seed(1102)
  x <- runif(200)
  y <- rbinom(200, 1, plogis(x))
  b <- jaba.graph::smooth_basis(x, range = c(0, 1))
  f <- cond_ecm(cond_model(m, list(y = y, line = b$line, wiggle = b$wiggle, K = b$K)))
  expect_true(f$converged)
  expect_lt(f$iterations, 200)
  expect_equal(as.numeric(f$values$curve_sd), 0.4269, tolerance = 1e-3)
  expect_no_match(paste(capture.output(print(f)), collapse = " "), "boundary")
})

test_that("rows that read the curve and an integrated variable: the SD climbs the objective", {
  set.seed(2)
  N <- 30
  J <- 8
  s <- jaba.graph::smooth_basis(1:J, k = 7)
  d <- list(person = rep(1:N, J), item = as.vector(t(replicate(N, sample(J)))), position = rep(1:J, each = N), N = N, J = J,
    line = s$line, wiggle = s$wiggle, K = s$K)
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - 1 + cos(d$position)))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    slope ~ normal(0, 1)
    curve_sd ~ gamma(2, 2)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    pos <- slope * line + wiggle %*% w
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] + pos[position], observed = TRUE)
  })
  cm <- cond_model(m, d)
  setup <- jaba.rcpp:::ecm_setup(cm, jaba.rcpp:::ald_blocks_numeric(cond_plan(cm)), "map", NULL)
  setup$laplace$tol <- 1e-16
  v <- cm$values
  v$curve_sd[] <- 0.7
  o <- jaba.rcpp:::ecm_objective(cm, setup, v)
  jaba.rcpp:::laplace_use(setup, o)
  b <- cond_plan(cm)$curve_sd
  at <- \(h) replace(o$values, "curve_sd", list(0.7 + h))
  slope <- \(f, h = 1e-4) (f(at(h)) - f(at(-h))) / (2 * h)
  expect_equal(slope(\(v) jaba.rcpp:::expected_block_target(cm, setup, b, v, o$weights)), slope(\(v) jaba.rcpp:::ecm_objective(cm, setup, v)$value),
    tolerance = 1e-6)
  # The shortcut for straight lines equals evaluation node by node
  slow <- setup
  slow$laplace$straight <- integer()
  expect_length(setup$laplace$straight, 1)
  expect_equal(jaba.rcpp:::ecm_objective(cm, slow, v)$x, o$x, tolerance = 1e-8)
})

test_that("standard errors and the band do not depend on the unit of the response", {
  m <- jaba.graph::jaba_model({
    level ~ normal(M, 5 * S)
    slope ~ normal(0, S)
    curve_sd ~ gamma(2, 2 / S)
    sigma ~ half_normal(S)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    y ~ normal(level + slope * line + wiggle %*% w, sigma, observed = TRUE)
  })
  d <- smooth_data1()
  fit_in <- function(unit) {
    y <- (d$y + 3) * unit
    f <- cond_ecm(cond_model(m, list(y = y, line = d$line, wiggle = d$wiggle, K = d$K, M = mean(y), S = sd(y))))
    list(se = cond_se(f)$se_vector / unit, band = jaba.graph::smooth_curve(f, d$basis, at = c(7, 12, 17))$se / unit)
  }
  one <- fit_in(1)
  expect_true(all(is.finite(one$se)))
  for (unit in c(1e-6, 1e4, 1e8)) expect_equal(fit_in(unit), one, tolerance = 1e-4)
  # Equal to the formula of the linear model: standard error of level with sigma and curve_sd fixed
  expect_equal(one$se[["level"]], 0.51 / sqrt(300), tolerance = 0.03)
})

test_that("an SD whose mode is 0 ends at exactly 0", {
  m <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 1)
    curve_sd ~ half_normal(1)
    sigma ~ half_normal(1)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    y ~ normal(level + slope * line + wiggle %*% w, sigma, observed = TRUE)
  })
  for (seed in 1:4) {
    set.seed(seed)
    x <- runif(300)
    b <- jaba.graph::smooth_basis(x)
    cm <- cond_model(m, list(y = x + rnorm(300, 0, 0.3), line = b$line, wiggle = b$wiggle, K = b$K))
    expect_message(f <- cond_ecm(cm), "`curve_sd` is 0")
    expect_true(f$converged)
    expect_equal(as.numeric(f$values$curve_sd), 0)
    # Band of a straight line
    expect_silent(cv <- jaba.graph::smooth_curve(f, b, at = c(0.2, 0.8)))
    s <- summary(lm(f$cm$values$y ~ b$line))$coefficients[2, 2]
    expect_equal(cv$se, abs(predict(b, c(0.2, 0.8))$line) * s, tolerance = 0.02)
  }
  # It is not moved to 0 when there is a real curve
  expect_gt(as.numeric(quiet(cond_ecm(smooth_cm(m, smooth_data1())))$values$curve_sd), 0.1)
})

test_that("smooth_curve() wants the basis of this curve", {
  set.seed(6)
  n <- 200
  age <- runif(n, 6, 18)
  pos <- runif(n, 1, 40)
  a <- jaba.graph::smooth_basis(age)
  p <- jaba.graph::smooth_basis(pos)
  m <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    sigma ~ half_normal(1)
    slope ~ normal(0, 1)
    curve_sd ~ gamma(2, 2)
    w ~ normal(0, curve_sd, dim = K) |> laplace()
    p_slope ~ normal(0, 1)
    p_sd ~ gamma(2, 2)
    v ~ normal(0, p_sd, dim = K) |> laplace()
    y ~ normal(level + slope * line + wiggle %*% w + p_slope * p_line + p_wiggle %*% v, sigma, observed = TRUE)
  })
  d <- list(y = sin(age / 2) + 0.5 * cos(pos / 6) + rnorm(n, 0, 0.4), line = a$line, wiggle = a$wiggle, K = a$K, p_line = p$line,
    p_wiggle = p$wiggle)
  cm <- cond_model(m, d)
  curve <- jaba.graph::smooth_curve
  for (f in list(cond_ecm(cm), cond_gibbs(cm, n_iter = 20, n_burn = 5), cond_gibbs(cm, n_iter = 10, n_burn = 5, chains = 2))) {
    expect_equal(nrow(curve(f, a)), 101)
    expect_equal(nrow(curve(f, p, slope = "p_slope", w = "v", at = c(2, 30))), 2)
    expect_error(curve(f, p), "In the model `w` is multiplied by `wiggle`, which is not the `wiggle` of the basis", fixed = TRUE)
    expect_error(curve(f, p, w = "v"), "`slope` is multiplied by `line`, which is not the `line` of the basis", fixed = TRUE)
    expect_error(curve(f, p, slope = "p_slope"), "does not belong to this curve")
    expect_error(curve(f, jaba.graph::smooth_basis(age[age < 14])), "does not belong to this curve")
  }
  # With some rows missing or with new x added, it is still the same curve
  new <- predict(a, c(7, 8))
  i <- 1:50
  d2 <- list(y = c(d$y[i], 0, 0), line = c(a$line[i], new$line), wiggle = rbind(a$wiggle[i, ], new$wiggle), K = a$K,
    p_line = p$line[1:52], p_wiggle = p$wiggle[1:52, ])
  expect_equal(nrow(curve(cond_gibbs(cond_model(m, d2), n_iter = 10, n_burn = 5), a, at = 7)), 1)
  # Groups, and a curve that reads an index
  g <- smooth_dataA(100)
  expect_equal(nrow(curve(cond_ecm(smooth_cm(smooth_mA, g)), g$basis, at = 7)), 2)
  d <- smooth_dataC(40, 6)
  f <- cond_gibbs(smooth_cm(smooth_mC, d), n_iter = 10, n_burn = 5)
  expect_equal(nrow(curve(f, d$p_basis, slope = "p_slope", w = "v", at = 1:3)), 3)
  expect_equal(nrow(curve(f, d$basis, at = 7)), 1)
})

test_that("no band when the slope has no standard error, and a warning when the fit did not converge", {
  d <- smooth_data1()
  cm <- smooth_cm(smooth_m1, d)
  f <- cond_ecm(cm, bounds = list(slope = c(-0.02, 0.02)))
  expect_warning(cv <- jaba.graph::smooth_curve(f, d$basis, at = c(7, 12)), "no standard error for `slope`", fixed = TRUE)
  expect_true(all(is.na(cv$se)) && all(is.na(cv$upper)) && all(is.finite(cv$curve)))
  f <- suppressWarnings(cond_ecm(cm, max_iter = 2))
  expect_warning(jaba.graph::smooth_curve(f, d$basis, at = 7), "did not converge", fixed = TRUE)
  # The standard errors are computed only once, and again when an estimate is changed
  f <- cond_ecm(cm)
  first <- cond_se(f)
  expect_identical(cond_se(f), first)
  f$values$sigma[] <- 1
  expect_gt(cond_se(f)$se_vector[["level"]], 1.5 * first$se_vector[["level"]])
})

test_that("an effect per person, u[person] |> laplace(), is the same as an indicator matrix", {
  set.seed(1)
  G <- 15
  id <- rep(1:G, 6)
  x <- runif(90)
  y <- 0.5 * x + rnorm(G, 0, 0.7)[id] + rnorm(90, 0, 0.5)
  by_index <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    b ~ normal(0, 1)
    u_sd ~ gamma(2, 2)
    s ~ half_normal(1)
    u ~ normal(0, u_sd, dim = G) |> laplace()
    y ~ normal(level + b * x + u[id], s, observed = TRUE)
  })
  by_matrix <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    b ~ normal(0, 1)
    u_sd ~ gamma(2, 2)
    s ~ half_normal(1)
    u ~ normal(0, u_sd, dim = G) |> laplace()
    y ~ normal(level + b * x + Z %*% u, s, observed = TRUE)
  })
  f <- cond_ecm(cond_model(by_index, list(y = y, x = x, id = id, G = G)))
  g <- cond_ecm(cond_model(by_matrix, list(y = y, x = x, Z = diag(G)[id, ], G = G)))
  expect_true(f$converged)
  expect_equal(coef(f), coef(g), tolerance = 1e-5)
  expect_equal(cond_se(f)$se_vector, cond_se(g)$se_vector, tolerance = 1e-5)
  # After u is integrated out, y is multivariate normal
  v <- f$values
  V <- v$u_sd^2 * outer(id, id, "==") + diag(v$s^2, 90)
  r <- y - v$level - v$b * x
  expect_equal(as.numeric(logLik(f)), -0.5 * (90 * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r))), tolerance = 1e-8)
  # Without the mark, the warning says that it can be marked
  plain <- jaba.graph::jaba_model({
    s ~ half_normal(1)
    u_sd ~ half_normal(1)
    u ~ normal(0, u_sd, dim = G)
    y ~ normal(u[id], s, observed = TRUE)
  })
  set.seed(1)
  expect_warning(cond_ecm(cond_model(plain, list(y = rnorm(90), id = id, G = G))), "Write |> laplace() after its prior", fixed = TRUE)
})

test_that("cond_check_ecm() wants a fit", {
  expect_error(cond_check_ecm(smooth_cm(smooth_m1, smooth_data1())), "needs a cond_ecm() fit", fixed = TRUE)
})

test_that("what has no version for laplace() stops and says so", {
  d <- smooth_data1(n = 80)
  cm <- smooth_cm(smooth_m1, d)
  f <- quiet(cond_ecm(cm))
  no <- "not available with laplace()"
  expect_error(cond_se(f, "xpd"), no, fixed = TRUE)
  expect_error(cond_se(f, "louis"), no, fixed = TRUE)
  expect_error(cond_check_grid(quiet(cond_ecm(smooth_cm(smooth_m2, smooth_data2(N = 40, J = 4))))), no, fixed = TRUE)
  # The standard errors of the two algorithms are the same
  a <- cond_se(f)
  b <- cond_se(f, "hessian")
  expect_equal(a$method, "gradient")
  expect_equal(b$se_vector, a$se_vector, tolerance = 1e-3)
})
