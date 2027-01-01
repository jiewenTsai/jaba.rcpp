# ifelse() whose condition does not change by row, a Q-matrix indexed by the class, standard deviations at 0, singular
# covariance matrices

caught <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = \(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  }, message = \(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
ml <- \(m, d, ...) caught(cond_ecm(cond_model(m, d), prior = "ml", ...))
jm <- jaba.graph::jaba_model
df_of <- \(f) attr(logLik(f), "df")

test_that("a parameter times ifelse() with one condition for all rows counts", {
  set.seed(1)
  n <- 100
  x <- rnorm(n)
  g <- rep(0:1, n / 2)
  y <- 1 + 0.8 * x + 0.6 * g + rnorm(n)
  # g[1] is 0: looking only at the first row, one would think that w has no effect
  d <- list(y = y, x = x, g = g, flag = 1, X = cbind(g, x), i = 1:n, gr = rep(1:2, each = n / 2), q = c(0, 1))
  one <- jm({ k ~ normal(0, 5); w ~ normal(0, 5); s ~ half_normal(5); y ~ normal(k + w * ifelse(flag == 1, g, 0), s, observed = TRUE) })
  f <- ml(one, d)
  expect_identical(f$w, character())
  expect_equal(AIC(f$v), AIC(lm(y ~ g)), tolerance = 1e-6)
  expect_equal(BIC(f$v), BIC(lm(y ~ g)), tolerance = 1e-6)
  expect_false(any(grepl("Not read", capture.output(print(f$v)))))
  if (requireNamespace("sandwich", quietly = TRUE)) expect_identical(colnames(sandwich::estfun(f$v)), c("k", "w", "s"))
  others <- list(
    jm({ k ~ normal(0, 5); w ~ normal(0, 5); s ~ half_normal(5); h <- ifelse(flag == 1, g, x); y ~ normal(k + w * h, s, observed = TRUE) }),
    jm({ k ~ normal(0, 5); w ~ normal(0, 5); s ~ half_normal(5); y ~ normal(k + w * sum(ifelse(flag == 1, X[i, 1:2], 0)), s, observed = TRUE) }),
    jm({ k ~ normal(0, 5); w ~ normal(0, 5); s ~ half_normal(5); y ~ normal(k + w * ifelse(flag == 1, q[gr], 1), s, observed = TRUE) }),
    jm({ k ~ normal(0, 5); w ~ normal(0, 5); s ~ half_normal(5); y ~ normal(k + w * ifelse(flag == 2, 0, g), s, observed = TRUE) }))
  for (m in others) expect_equal(df_of(ml(m, d)$v), 3)
  # When the switch is off, w really has no effect
  d$flag <- 2
  expect_equal(df_of(ml(one, d)$v), 2)
})

test_that("ifelse() whose condition is one estimated number", {
  set.seed(1)
  n <- 100
  x <- rnorm(n)
  invisible(rnorm(5))
  y <- 0.8 * x + 1.5 + rnorm(n)
  z <- rnorm(n, 1.5, 1)
  ll <- \(q) sum(dnorm(z, q[1], 1, log = TRUE)) + sum(dnorm(y, if (q[1] > 0.7) q[1] + q[2] * x else 0.5, q[3], log = TRUE))
  # For k > 0.7 it is a normal model where two means share k: the maximum comes from optim()
  best <- optim(c(1.5, 0.5, 1), \(q) if (q[3] > 0) -ll(q) else Inf, control = list(reltol = 1e-14, maxit = 5000))
  f <- ml(jm({
    k ~ normal(0, 5)
    b ~ normal(0, 5)
    s ~ half_normal(5)
    z ~ normal(k, 1, observed = TRUE)
    y ~ normal(ifelse(k > 0.7, k + b * x, 0.5), s, observed = TRUE)
  }), list(x = x, y = y, z = z), init = list(k = 1.5, b = 0.5))$v
  expect_equal(unname(unlist(f$values[c("k", "b", "s")])), best$par, tolerance = 1e-3)
  expect_equal(as.numeric(logLik(f)), -best$value, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(f)), ll(unlist(f$values[c("k", "b", "s")])), tolerance = 1e-8)
})

test_that("a user function with ifelse() on one estimated number is computed row by row", {
  old <- options(jaba.graph.custom_funs = list(part = TRUE, near = TRUE, late = TRUE))
  on.exit(options(old))
  part <- function(k, a) ifelse(k > 0.7, a, 0.5)
  near <- function(k, a) ifelse(a > k, a, k)
  late <- function(k, a) {
    d <- a - k
    ifelse(d > 0, d, 0)
  }
  local_mocked_bindings(cond_fun_env = \() list2env(list(part = part, near = near, late = late), parent = baseenv()))
  expect_true(mixes_rows(quote(1 + part(k, b * x[i])), "i", c("k", "b")))
  expect_false(mixes_rows(quote(1 + near(k, b * x[i])), "i", c("k", "b")))
  expect_false(mixes_rows(quote(1 + late(k, b * x[i])), "i", c("k", "b")))
  # The condition reads only data: the comparison at the beginning already shows it
  expect_false(mixes_rows(quote(1 + part(flag, b * x[i])), "i", "b"))
})

test_that("a loading matrix whose column is the class, times a Q-matrix", {
  set.seed(42)
  N <- 300
  J <- 6
  p <- rep(1:N, J)
  it <- rep(1:J, each = N)
  zz <- rbinom(N, 1, 0.5)
  Q <- cbind(c(1, 1, 1, 1, 0, 0), c(0, 0, 0, 1, 1, 1))
  y <- rbinom(N * J, 1, plogis(-0.8 + 2 * Q[cbind(it, zz[p] + 1)]))
  d <- list(N = N, J = J, K = 2, p = p, it = it, y = y, Q = Q)
  f <- ml(jm({
    w ~ dirichlet(rep(1, K))
    k ~ normal(0, 2, dim = J)
    A ~ normal(1, 1, dim = c(J, K))
    cls ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(logit = k[it] + A[it, cls[p]] * Q[it, cls[p]], observed = TRUE)
  }), d)
  expect_identical(f$w, character())
  # 1 class probability, 6 k, 7 loadings
  expect_equal(df_of(f$v), 14)
  fixed <- ml(jm({
    w ~ dirichlet(rep(1, K))
    k ~ normal(0, 2, dim = J)
    A ~ normal(1, 1, dim = c(J, K)) |> fix(FA)
    cls ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(logit = k[it] + A[it, cls[p]], observed = TRUE)
  }), c(d[c("N", "J", "K", "p", "it", "y")], list(FA = ifelse(Q == 1, NA, 0))))$v
  expect_equal(AIC(f$v), AIC(fixed), tolerance = 1e-6)
})

test_that("two attributes of one class variable in a row: every element that a pattern can read counts", {
  # alpha[p, 1] * (1 - alpha[p, 2]): the two attributes need not be equal; when all are set to the same value, this term is
  # always 0
  set.seed(3)
  N <- 200
  J <- 6
  p <- rep(1:N, J)
  it <- rep(1:J, each = N)
  al <- matrix(rbinom(2 * N, 1, 0.5), N)
  y <- rbinom(N * J, 1, plogis(-1 + 2 * al[p, 1] * (1 - al[p, 2])))
  cm <- cond_model(jm({
    a ~ normal(0, 2, dim = J)
    d ~ normal(0, 2, dim = J)
    al ~ bernoulli(p = 0.5, dim = c(N, 2)) |> enumerate()
    y ~ bernoulli(logit = a[it] + d[it] * al[p, 1] * (1 - al[p, 2]), observed = TRUE)
  }), list(N = N, J = J, p = p, it = it, y = y))
  k <- which(vapply(cm$ir$decls, `[[`, "", "target") == "y")
  expect_setequal(used_elems(cm, k, "d"), 1:J)
})

test_that("an SD that ends very close to 0 is recognized when its slope is only rounding noise", {
  m <- jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    s0 ~ half_normal(5)
    u ~ normal(0, s0, dim = N) |> quadrature()
    y ~ normal(b0 + b1 * x + u[g], s, observed = TRUE)
  })
  for (seed in c(5120, 5142, 5225)) {
    set.seed(seed)
    N <- 80
    g <- rep(1:N, each = 5)
    x <- rnorm(400)
    s0 <- if (seed %% 2) 0.15 else 0
    w <- rnorm(N)
    y <- 1 + 0.5 * x + s0 * rnorm(N)[g] + 0 * rnorm(N)[g] + rnorm(400)
    f <- ml(m, list(y = y, x = x, g = g, N = N))
    expect_length(f$w, 1)
    expect_match(f$w, "the objective is highest when s0 is 0")
    expect_identical(f$v$at_zero, "s0")
    s <- caught(cond_se(f$v))
    expect_match(s$w, "no standard error for s0: the objective is almost flat from the estimate down to 0")
    skip_if_not_installed("sandwich")
    skip_if_not_installed("strucchange")
    V <- suppressWarnings(sandwich::sandwich(f$v))
    expect_identical(colnames(V), c("b0", "b1", "s"))
    expect_false(anyNA(V))
    test <- caught(strucchange::sctest(f$v, order.by = w, functional = "DM", sandwich = FALSE))
    expect_identical(test$w, character())
    expect_true(is.finite(test$v$p.value))
  }
})

test_that("an SD at 0 in a model with laplace()", {
  set.seed(1)
  G <- 40
  R <- 8
  g <- rep(1:G, each = 5)
  r <- rep_len(sample(R), 200)
  x <- rnorm(200)
  y <- 1 + 0.5 * x + 0.5 * rnorm(R)[r] + rnorm(200) + 0 * rnorm(G)[g]
  d <- list(y = y, x = x, g = g, r = r, N = G, R = R)
  prior <- jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    st ~ half_normal(2)
    su ~ half_normal(2)
    u ~ normal(0, su, dim = R) |> laplace()
    th ~ normal(0, st, dim = N) |> quadrature()
    y ~ normal(b0 + b1 * x + u[r] + th[g], s, observed = TRUE)
  })
  product <- jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    st ~ half_normal(2)
    su ~ half_normal(2)
    u ~ normal(0, su, dim = R) |> laplace()
    th ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(b0 + b1 * x + u[r] + st * th[g], s, observed = TRUE)
  })
  for (m in list(prior, product)) {
    f <- ml(m, d)
    expect_length(f$w, 1)
    expect_match(f$w, "the objective is highest when st is 0")
    s <- caught(cond_se(f$v))
    expect_length(s$w, 1)
    expect_match(s$w, "no standard error for st: the objective is almost flat from the estimate down to 0")
    expect_identical(names(which(is.na(s$v$se_vector))), "st")
  }
  # Data whose standard deviation is not 0 do not get this message
  set.seed(2)
  d$y <- y + 0.7 * rnorm(G)[g]
  f <- ml(prior, d)
  expect_identical(f$w, character())
  expect_false(is.na(cond_se(f$v)$se_vector[["st"]]))
})

test_that("a singular covariance matrix whose slope variance goes to 0", {
  set.seed(5021)
  G <- 60
  g <- rep(1:G, each = 5)
  x <- rnorm(300)
  w <- rnorm(G)
  y <- 1 + 0.5 * x + 0.7 * rnorm(G)[g] + 0.1 * rnorm(G)[g] * x + rnorm(300)
  f <- ml(jm({
    mu ~ normal(0, 10, dim = 2)
    s ~ half_normal(5)
    Phi ~ inv_wishart(nu = 4, Sigma = I2)
    u ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
    y ~ normal(u[g, 1] + u[g, 2] * x, s, observed = TRUE)
  }), list(y = y, x = x, g = g, N = G, I2 = diag(2)))
  expect_match(f$w, "the covariance matrix Phi is singular at the estimate", all = TRUE)
  s <- caught(cond_se(f$v))
  # lme4: 0.1053, 0.0615
  expect_equal(unname(s$v$se_vector[c("mu[1]", "mu[2]")]), c(0.1053, 0.0615), tolerance = 3e-3)
  # The variance that is almost 0 has no standard error, and the reason is given
  expect_identical(names(which(is.na(s$v$se_vector))), "Phi[2,2]")
  expect_length(s$w, 1)
  expect_match(s$w, "no standard error for Phi[2,2]: the covariance matrix is singular", fixed = TRUE)
  skip_if_not_installed("sandwich")
  expect_false(anyNA(suppressWarnings(sandwich::sandwich(f$v))))
})

# An intercept and two slopes, 60 groups with 6 rows each. The whole fit takes more than a minute, so it starts
# directly at the maximum
three <- function(seed) {
  set.seed(seed)
  G <- 60
  g <- rep(1:G, each = 6)
  x <- rnorm(6 * G)
  z <- rnorm(6 * G)
  y <- 1 + 0.5 * x + 0.7 * rnorm(G)[g] + 0.15 * rnorm(G)[g] * x + rnorm(6 * G) + (0.3 * z + 0.15 * rnorm(G)[g] * z)
  cond_model(jm({
    mu ~ normal(0, 10, dim = 3)
    s ~ half_normal(5)
    Phi ~ inv_wishart(nu = 5, Sigma = I3)
    u ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
    y ~ normal(u[g, 1] + u[g, 2] * x + u[g, 3] * z, s, observed = TRUE)
  }), list(y = y, x = x, z = z, g = g, N = G, I3 = diag(3)))
}

test_that("three correlated random effects with a singular covariance matrix", {
  # Seed 11: the chol() that places the nodes stopped at this matrix
  cm <- three(11)
  fit <- suppressWarnings(cond_ecm(cm, prior = "ml", max_iter = 1))
  v <- fit$values
  v$mu[] <- c(1.0, 0.5, 0.3)
  v$s <- 1
  v$Phi[] <- c(0.54800402060869624, -0.010703498867398081, -0.022756812000897485, -0.010703498867398081, 0.00023771772716161402,
    -0.00027839196041207475, -0.022756812000897485, -0.00027839196041207475, 0.01917807308259965)
  expect_silent(s <- place_nodes(cm, fit$setup, v))
  expect_true(is.finite(ecm_objective(cm, s, v)$value))
  # Seed 3: the matrix at the maximum is singular. The closer to singular, the closer the log-likelihood on the grid must be
  # to its limit; it must not jump around
  cm <- three(3)
  fit <- suppressWarnings(cond_ecm(cm, prior = "ml", max_iter = 1))
  v <- fit$values
  v$mu[] <- c(0.919147653178, 0.470049812356, 0.233035608971)
  v$s <- 1.03651464527
  at <- function(sd) {
    L <- rbind(c(0.66439128, 0, 0), c(-0.02553317, 0.1279499, 0), c(0.09991514, -0.0790276, sd))
    v$Phi[] <- tcrossprod(L)
    v
  }
  ll <- vapply(c(1e-4, 1e-5, 5e-6, 1e-6), \(sd) ecm_objective(cm, place_nodes(cm, fit$setup, at(sd)), at(sd))$value, 0)
  expect_lt(max(abs(ll - ll[1])), 0.001)
  fit$values <- at(1e-4)
  expect_identical(ecm_downhill(fit)$singular, "chol(Phi)[6]")
})

test_that("nodes for a covariance matrix that is almost singular", {
  # 3 dimensions, the standard deviation in one direction is sd: A must satisfy A A' = Q^-1, and the smallest standard
  # deviation must be right
  for (sd in c(1e-3, 1e-5, 1e-6, 1e-7)) {
    L <- rbind(c(0.66, 0, 0), c(-0.026, 0.128, 0), c(0.1, -0.079, sd))
    P <- inverse_cov(tcrossprod(L))
    expect_equal(P, t(P))
    A <- inverse_root(P + diag(c(6, 5, 5)))
    expect_true(all(A[upper.tri(A)] == 0) && all(diag(A) > 0))
    # Standard deviation given the other dimensions: the diagonal of the Cholesky factor of Q
    expect_equal(A[3, 3], sd, tolerance = 1e-2)
    # The other two dimensions: the model without the third direction
    Z <- L[, 1:2]
    V <- Z %*% solve(diag(2) + t(Z) %*% diag(c(6, 5, 5)) %*% Z) %*% t(Z)
    expect_equal(tcrossprod(A), V, tolerance = max(1e-3, 10 * sd))
  }
})

test_that("ifelse() with one condition per row inside sum() over a slice gives the first element, as in R", {
  set.seed(4)
  n <- 120
  X <- cbind(rnorm(n), rnorm(n))
  z <- rnorm(40, 1.5, 1)
  y <- 1.5 + 0.8 * X[, 1] - 0.6 * X[, 2] + rnorm(n)
  d <- list(X = X, y = y, z = z, i = 1:n)
  m <- jm({
    k ~ normal(0, 5)
    b ~ normal(0, 5, dim = 2)
    s ~ half_normal(5)
    z ~ normal(k, 1, observed = TRUE)
    y ~ normal(k + sum(ifelse(k > 0.7, b[1:2] * X[i, 1:2], 0)), s, observed = TRUE)
  })
  expect_warning(cm <- cond_model(m, d), "has one condition per row, so it gives only the first element")
  f <- cond_ecm(cm, prior = "ml", init = list(k = 1.5, b = c(0.5, -0.3)))
  ll <- \(q) sum(dnorm(z, q[1], 1, log = TRUE)) + sum(dnorm(y, q[1] + (q[1] > 0.7) * q[2] * X[, 1], q[3], log = TRUE))
  best <- optim(c(1.5, 0.5, 1), \(q) if (q[3] > 0) -ll(q) else Inf, control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(as.numeric(logLik(f)), -best$value, tolerance = 1e-6)
  expect_equal(c(f$values$k, f$values$b[1], f$values$s), best$par, tolerance = 1e-3)
  # The value of each row equals the one computed row by row, whichever side the condition is on
  k <- which(vapply(cm$ir$decls, `[[`, "", "target") == "y")
  for (at in c(0.2, 1.5)) {
    v <- replace(cm$values, c("k", "b"), list(at, c(0.4, -0.9)))
    expect_equal(eval_decl(cm, k, cm$families[[k]]$eta, v), drop(eval_rows_vec(cm, k, cm$families[[k]]$eta, v)))
  }
  # The condition is a slice, or has sum() inside: no warning
  expect_no_warning(cond_model(jm({
    k ~ normal(0, 5)
    b ~ normal(0, 5, dim = 2)
    s ~ half_normal(5)
    z ~ normal(k, 1, observed = TRUE)
    y ~ normal(k + ifelse(k > 0.7, sum(b[1:2] * X[i, 1:2]), 0) + sum(ifelse(q[1:2] == 1, X[i, 1:2], 0)), s, observed = TRUE)
  }), c(d, list(q = c(1, 0)))))
})

test_that("an SD at 0 is recognized for every kind of rows", {
  jobs <- list(
    pois = list(1, \(e, n) rpois(n, exp(e)), quote(poisson(log = b0 + b1 * x + u[g], observed = TRUE))),
    gamma = list(2, \(e, n) rgamma(n, 2, 2 / exp(e)), quote(gamma(2, 2 / exp(b0 + b1 * x + u[g]), observed = TRUE))),
    student = list(1, \(e, n) e + rt(n, 5), quote(student_t(5, b0 + b1 * x + u[g], s, observed = TRUE))),
    probit = list(4, \(e, n) rbinom(n, 1, pnorm(e)), quote(bernoulli(probit = b0 + b1 * x + u[g], observed = TRUE))))
  g <- rep(1:40, each = 5)
  w <- as.numeric(1:40 %% 7)
  for (nm in names(jobs)) {
    job <- jobs[[nm]]
    set.seed(7000 + job[[1]])
    x <- rnorm(200)
    y <- job[[2]](0.4 + 0.5 * x + 0 * rnorm(40)[g], 200)
    m <- do.call(jm, list(bquote({
      b0 ~ normal(0, 10)
      b1 ~ normal(0, 10)
      s0 ~ half_normal(5)
      ..(if (nm == "student") list(quote(s ~ half_normal(5))) else list())
      u ~ normal(0, s0, dim = N) |> quadrature()
      y ~ .(job[[3]])
    }, splice = TRUE)))
    f <- ml(m, list(y = y, x = x, g = g, N = 40))
    expect_length(f$w, 1)
    expect_match(f$w, "the objective is highest when s0 is 0", info = nm)
    expect_identical(f$v$at_zero, "s0")
    s <- caught(cond_se(f$v))
    expect_match(s$w, "no standard error for s0: the objective is almost flat from the estimate down to 0")
    expect_identical(names(which(is.na(s$v$se_vector))), "s0")
    if (nm == "pois") {
      expect_equal(unname(s$v$se_vector[c("b0", "b1")]), unname(sqrt(diag(vcov(glm(y ~ x, family = poisson))))), tolerance = 1e-3)
    }
    skip_if_not_installed("sandwich")
    skip_if_not_installed("strucchange")
    keep <- c("b0", "b1", if (nm == "student") "s")
    expect_identical(colnames(sandwich::estfun(f$v)), keep)
    test <- caught(strucchange::sctest(f$v, order.by = ordered(w), functional = "WDMo", sandwich = FALSE))
    expect_identical(test$w, character())
    expect_true(is.finite(test$v$p.value))
  }
})

test_that("a small SD that is not 0 keeps its standard error", {
  set.seed(11)
  g <- rep(1:200, each = 5)
  x <- rnorm(1000)
  y <- rpois(1000, exp(0.4 + 0.5 * x + 0.25 * rnorm(200)[g]))
  f <- ml(jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s0 ~ half_normal(5)
    u ~ normal(0, s0, dim = N) |> quadrature()
    y ~ poisson(log = b0 + b1 * x + u[g], observed = TRUE)
  }), list(y = y, x = x, g = g, N = 200))
  expect_identical(f$w, character())
  expect_false(anyNA(cond_se(f$v)$se_vector))
})

test_that("an SD that ends on the limit of its range has no scores", {
  skip_if_not_installed("sandwich")
  skip_if_not_installed("strucchange")
  g <- rep(1:40, each = 5)
  set.seed(7003)
  x <- rnorm(200)
  y <- 0.4 + 0.5 * x + 0 * rnorm(40)[g] + rt(200, 5)
  f <- ml(jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s0 ~ half_normal(5)
    s ~ half_normal(5)
    u ~ normal(0, 1, dim = N) |> quadrature()
    y ~ student_t(5, b0 + b1 * x + s0 * u[g], s, observed = TRUE)
  }), list(y = y, x = x, g = g, N = 40))$v
  expect_identical(c(f$at_limits, f$at_zero), "s0")
  V <- suppressWarnings(sandwich::sandwich(f))
  expect_identical(colnames(V), c("b0", "b1", "s"))
  expect_false(anyNA(V))
  expect_true(is.finite(strucchange::sctest(f, order.by = 1:40, functional = "DM", sandwich = FALSE)$p.value))
})

test_that("coefficients that go to infinity only together are named", {
  set.seed(3)
  a <- rep(0:1, each = 200)
  b <- rep(0:1, 200)
  m <- jm({
    b0 ~ normal(0, 3)
    b1 ~ normal(0, 3)
    b2 ~ normal(0, 3)
    b3 ~ normal(0, 3)
    y ~ bernoulli(logit = b0 + b1 * a + b2 * b + b3 * a * b, observed = TRUE)
  })
  y <- rbinom(400, 1, 0.4)
  full <- ml(m, list(y = y, a = a, b = b))
  expect_length(full$w, 0)
  # One cell is empty: the coefficients in that cell run off together, the others still have standard errors (the same as
  # glm on the other cells)
  y[a == 1 & b == 0] <- 0L
  f <- ml(m, list(y = y, a = a, b = b))
  expect_true(f$v$converged)
  expect_match(f$w, "there is no maximum inside the range for b1, b3: the objective goes up", all = FALSE)
  s <- caught(cond_se(f$v))
  expect_match(s$w, "no standard error for b1, b3: they go to infinity together (complete separation", fixed = TRUE)
  g <- glm(y ~ b, binomial, subset = a == 0)
  expect_equal(unname(s$v$se_vector[c("b0", "b2")]), unname(sqrt(diag(vcov(g)))), tolerance = 1e-3)
  y[a == 1 & b == 0] <- rbinom(100, 1, 0.4)
  y[a == 0 & b == 0] <- 0L
  expect_match(ml(m, list(y = y, a = a, b = b))$w, "for b0, b1, b2, b3: the objective goes up", all = FALSE)
  # With collinear covariates it is equally high whichever way one goes; it does not run off to infinity
  y <- rbinom(400, 1, 0.4)
  f <- ml(m, list(y = y, a = a, b = a))
  expect_length(f$w, 0)
  expect_match(caught(cond_se(f$v))$w, "the data do not identify", all = FALSE)
})

test_that("messages name double_exponential() when the model has it", {
  skip_if_not_installed("sandwich")
  set.seed(2)
  d <- list(y = rnorm(60))
  for (nm in c("double_exponential", "asymmetric_laplace")) {
    row <- if (nm == "double_exponential") quote(double_exponential(b0, s, observed = TRUE)) else quote(asymmetric_laplace(b0, s, 0.5, observed = TRUE))
    f <- ml(do.call(jm, list(bquote({
      b0 ~ normal(0, 10)
      s ~ half_normal(5)
      y ~ .(row)
    }))), d)$v
    expect_match(caught(cond_se(f))$w, paste0("the log-likelihood with ", nm, "() data has kinks"), fixed = TRUE)
    expect_error(sandwich::estfun(f), paste0("is not available for ", nm, "() data"), fixed = TRUE)
  }
})

test_that("a small SD of a laplace() vector that is not 0 is not named as 0", {
  set.seed(3018)
  g <- rep(1:12, 20)
  x <- rnorm(240)
  y <- 0.2 + 0.4 * x + 0 * rnorm(12)[g] + rnorm(240)
  f <- ml(jm({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(5)
    su ~ half_normal(3)
    u ~ normal(0, su, dim = 12) |> laplace()
    y ~ normal(b0 + b1 * x + u[g], s, observed = TRUE)
  }), list(y = y, x = x, g = g))
  expect_gt(f$v$values$su, 0.01)
  expect_gt(as.numeric(logLik(f$v)), as.numeric(logLik(lm(y ~ x))) + 1e-4)
  expect_length(f$v$at_zero, 0)
  expect_length(f$w, 0)
  expect_true(is.finite(cond_se(f$v)$se_vector[["su"]]))
})

test_that("a condition on a parameter is found inside a function that a function calls", {
  gate <- function(k, x) ifelse(k > 0, x, 0)
  bend <- function(x, k) ifelse(x > 0, x, 0) + gate(k, x)
  swap <- function(x, k) { z <- x * 0; z <- k; ifelse(z > 0, x, 0) }
  safe <- function(x, k) { z <- x - k; z <- z * 2; ifelse(z > 0, x, 0) }
  outer <- function(x, k) ifelse(x > 0, x, 0) + safe(x, k)
  withr::local_options(jaba.graph.custom_funs = list(gate = gate, bend = bend, swap = swap, safe = safe, outer = outer))
  set.seed(5)
  n <- 40
  d <- list(x = rnorm(n), i = 1:n)
  d$y <- 0.5 + 2 * d$x + rnorm(n, 0, 0.5)
  for (f in c("bend", "swap", "safe", "outer")) {
    cm <- cond_model(eval(bquote(jaba.graph::jaba_model({
      h ~ normal(0, 5)
      cp ~ normal(0.4, 0.3)
      s ~ half_normal(2)
      y ~ normal(h * .(as.name(f))(x[i], cp), s, observed = TRUE)
    }))), d)
    for (cp in c(0.4, -0.4)) {
      v <- cm$values
      v[c("h", "cp", "s")] <- list(2, cp, 0.5)
      hand <- sum(dnorm(d$y, 2 * vapply(d$x, get(f), 1, cp), 0.5, log = TRUE))
      expect_equal(sum(decl_loglik(cm, 4, v)), hand, tolerance = 1e-10, info = paste(f, cp))
    }
  }
  # Conditions that change by row need not be computed row by row
  expect_false(mixes_rows(quote(safe(x[i], cp)), "i", "cp"))
  expect_false(mixes_rows(quote(outer(x[i], cp)), "i", "cp"))
  expect_true(mixes_rows(quote(bend(x[i], cp)), "i", "cp"))
  expect_true(mixes_rows(quote(swap(x[i], cp)), "i", "cp"))
})
