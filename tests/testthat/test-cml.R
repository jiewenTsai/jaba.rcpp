# Conditional maximum likelihood (CML) and Bayesian CML

model_rasch_cml <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J) |> fix(fixb)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

model_pcm_cml <- jaba.graph::jaba_model({
  d ~ normal(0, 3, dim = c(J, L)) |> fix(fixd)
  theta ~ normal(0, 1, dim = N)
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})

sim_rasch <- function(N = 400, J = 6, seed = 3, missing = FALSE) {
  set.seed(seed)
  th <- stats::rnorm(N)
  b <- seq(-1, 1, length.out = J)
  y <- as.integer(stats::runif(N * J) < stats::plogis(rep(th, J) - rep(b, each = N)))
  # Booklet design: the first 1/4 of the persons did not answer items 1 and 2, the next 1/4 did not answer the last two
  if (missing) {
    y[rep(seq_len(N) <= N / 4, J) & rep(seq_len(J) <= 2, each = N)] <- NA
    y[rep(seq_len(N) > N / 4 & seq_len(N) <= N / 2, J) & rep(seq_len(J) > J - 2, each = N)] <- NA
  }
  list(y = y, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), N = N, J = J,
    fixb = c(0, rep(NA, J - 1)))
}

test_that("Rasch CML equals psychotools::raschmodel(), with and without missing responses", {
  skip_if_not_installed("psychotools")
  for (miss in c(FALSE, TRUE)) {
    d <- sim_rasch(missing = miss)
    cm <- cond_model(model_rasch_cml, d, cml = "theta")
    if (miss) expect_equal(length(cm$cml$patterns), 3)
    f <- cond_ecm(cm, prior = "ml")
    ps <- psychotools::raschmodel(matrix(d$y, d$N, d$J))
    expect_true(f$converged)
    expect_close(f$objective, as.numeric(stats::logLik(ps)), 1e-6)
    expect_close(f$values$b[-1], stats::coef(ps), 1e-5)
    expect_close(f$se$b[-1], sqrt(diag(stats::vcov(ps))), 1e-4)
  }
})

test_that("PCM CML equals psychotools::pcmodel()", {
  skip_if_not_installed("psychotools")
  d <- sim_poly(N = 400, J = 5, type = "pcm")
  d$fixd <- matrix(NA, d$J, d$L)
  d$fixd[1, 1] <- 0
  cm <- cond_model(model_pcm_cml, d, cml = "theta")
  f <- cond_ecm(cm, prior = "ml")
  pp <- psychotools::pcmodel(d$wide)
  expect_close(f$objective, as.numeric(stats::logLik(pp)), 1e-6)
  # The parameters of psychotools are cumulative thresholds (the first one of the first item is fixed at 0)
  expect_close(as.vector(apply(f$values$d, 1, cumsum))[-1], stats::coef(pp), 1e-5)
})

test_that("CML plan drops the person variable and its hyperparameters", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(fixb)
    sigma ~ gamma(2, 2)
    theta ~ normal(0, sigma, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, sim_rasch(N = 20, J = 3), cml = "theta")
  expect_setequal(cm$cml$excluded, c("theta", "sigma"))
  plan <- cond_plan(cm)
  expect_equal(names(plan), ".cml")
  expect_equal(plan$.cml$free$b, c(FALSE, TRUE, TRUE))
  expect_error(cond_model(model_gpcm, sim_poly(N = 20, J = 3, type = "gpcm"), cml = "theta"), "Rasch")
})

test_that("Bayesian CML: Gibbs draws reproduce the posterior mean from a grid", {
  d <- sim_rasch(N = 150, J = 3, seed = 8)
  cm <- cond_model(model_rasch_cml, d, cml = "theta")
  # Engine B: the conditional likelihood by listing all 8 response patterns
  X <- matrix(d$y, d$N, d$J)
  pats <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  logpost <- function(b) {
    lp <- -pats %*% b
    r <- rowSums(pats)
    lg <- vapply(0:3, \(s) log(sum(exp(lp[r == s]))), numeric(1))
    sum(-X %*% b - lg[rowSums(X) + 1]) + sum(stats::dnorm(b[-1], 0, 3, log = TRUE))
  }
  map <- cond_ecm(cm, prior = "map")
  # b[1], fixed by fix(), is not in the joint density
  expect_close(map$objective, logpost(map$values$b), 1e-8)
  g2 <- map$values$b[2] + seq(-6, 6, length.out = 121) * map$se$b[2]
  g3 <- map$values$b[3] + seq(-6, 6, length.out = 121) * map$se$b[3]
  lp <- outer(g2, g3, Vectorize(\(u, v) logpost(c(0, u, v))))
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  mean_grid <- c(sum(rowSums(w) * g2), sum(colSums(w) * g3))
  set.seed(11)
  fit <- cond_gibbs(cm, n_iter = 6000, n_burn = 1000)
  mean_mc <- colMeans(fit$draws)[2:3]
  sd_mc <- apply(fit$draws[, 2:3], 2, stats::sd)
  expect_true(all(abs(mean_mc - mean_grid) < 0.1 * sd_mc))
  expect_true(all(fit$draws[, 1] == 0))
})

test_that("the CML score and information equal numerical derivatives", {
  set.seed(3)
  J <- 5
  L <- 3
  D <- matrix(stats::rnorm(J * L, 0, 1.2), J)
  pats <- list(0:4, c(0L, 2L, 3L), c(1L, 4L), 3L)
  cn <- lapply(pats, \(p) as.numeric(stats::rpois(length(p) * L + 1, 8)))
  m <- matrix(as.numeric(stats::rpois(J * L, 30)), J)
  r <- .cml_score(D, m, pats, cn, TRUE)
  f <- function(D) .cml_loglik(D, m, pats, cn)
  bump <- function(k, h) replace(D, k, D[k] + h)
  expect_close(r$value, f(D), 1e-9)
  expect_close(as.vector(r$grad), vapply(1:15, \(k) (f(bump(k, 1e-5)) - f(bump(k, -1e-5))) / 2e-5, numeric(1)), 1e-6)
  g <- function(D) as.vector(.cml_score(D, m, pats, cn, FALSE)$grad)
  expect_close(r$info, -vapply(1:15, \(k) (g(bump(k, 1e-5)) - g(bump(k, -1e-5))) / 2e-5, numeric(15)), 1e-6)
})

test_that("the CML score is right when the coefficients are outside the range of a double", {
  for (L in 1:2) {
    J <- 40
    D <- matrix(seq(-50, 50, length.out = J * L), J)
    pats <- list(0:(J - 1), 3:(J - 2))
    cn <- lapply(pats, \(p) as.numeric(seq_len(length(p) * L + 1) %% 3 + 1))
    m <- matrix(as.numeric(seq_len(J * L) %% 5 + 20), J)
    r <- .cml_score(D, m, pats, cn, TRUE)
    f <- function(D) .cml_loglik(D, m, pats, cn)
    bump <- function(k, h) replace(D, k, D[k] + h)
    expect_true(r$ok)
    expect_close(r$value, f(D), 1e-9)
    at <- c(1, J %/% 2, J * L)
    expect_close(r$grad[at], vapply(at, \(k) (f(bump(k, 1e-3)) - f(bump(k, -1e-3))) / 2e-3, numeric(1)), 1e-5)
    g <- function(D) as.vector(.cml_score(D, m, pats, cn, FALSE)$grad)
    expect_close(r$info[, at], -vapply(at, \(k) (g(bump(k, 1e-4)) - g(bump(k, -1e-4))) / 2e-4, numeric(J * L)), 1e-5)
  }
})

test_that("conditional ML stops when the likelihood is not a finite number", {
  d <- sim_poly(N = 50, J = 3, type = "pcm")
  d$fixd <- matrix(c(0, rep(NA, d$J * d$L - 1)), d$J)
  cm <- cond_model(model_pcm_cml, d, cml = "theta")
  testthat::local_mocked_bindings(cml_newton = function(...) NULL, .package = "jaba.rcpp")
  expect_error(cond_ecm(cm), "not a finite number.*init")
})

# An independent maximiser for the test below: BFGS with numerical differences
bfgs_mode <- function(cm, u, unpack, f, prior, max_iter, ...) {
  slope <- \(u) vapply(seq_along(u), \(j) {
    e <- replace(numeric(length(u)), j, 1e-5)
    (f(u + e) - f(u - e)) / 2e-5
  }, numeric(1))
  opt <- stats::optim(u, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15, maxit = max_iter))
  u <- opt$par
  H <- stats::optimHess(u, f)
  for (it in 1:5) {
    step <- solve(H, slope(u))
    if (f(u - step) < f(u)) break
    u <- u - step
    H <- stats::optimHess(u, f)
  }
  list(u = u, g = slope(u), H = H, converged = opt$convergence == 0, iterations = opt$counts[[1]], method = "bfgs")
}

test_that("Newton and BFGS with numerical differences give the same CML fit, also for transformed parameters", {
  d <- sim_poly(N = 300, J = 4, type = "pcm")
  d$fixd <- matrix(NA, d$J, d$L)
  d$fixd[1, 1] <- 0
  rsm <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    w ~ gamma(2, 2)
    theta ~ normal(0, 1, dim = N)
    y ~ partial_credit(eta = theta[person], steps = b[item] + w * k0, observed = TRUE)
  })
  d2 <- d
  d2$k0 <- seq_len(d$L) - 1
  for (case in list(list(model_pcm_cml, d, "map"), list(model_pcm_cml, d, "ml"), list(rsm, d2, "map"))) {
    cm <- cond_model(case[[1]], case[[2]], cml = "theta")
    a <- cond_ecm(cm, prior = case[[3]])
    expect_equal(a$method, "newton")
    b <- local({
      testthat::local_mocked_bindings(cml_newton = bfgs_mode, .package = "jaba.rcpp")
      cond_ecm(cm, prior = case[[3]])
    })
    expect_true(a$converged)
    expect_close(a$objective, b$objective, 1e-6)
    expect_close(unlist(a$values[cm$cml$item_vars]), unlist(b$values[cm$cml$item_vars]), 1e-4)
    expect_close(unlist(a$se), unlist(b$se), 1e-3)
  }
})
