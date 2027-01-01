# fix(): by default the fixed elements are not data for the prior; only as_data = TRUE makes them so. Against conditional
# distributions derived by hand and a marginal likelihood by numerical integration

held_model <- function(as_data) {
  eval(bquote(jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    s2 ~ inv_gamma(3, 2)
    b ~ normal(mu, sqrt(s2), dim = J) |> fix(fb, as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })))
}

held_data <- local({
  set.seed(12)
  N <- 60
  J <- 5
  b <- c(-1, -0.4, 0.1, 0.6, 1.4)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = person, item = item, y = stats::rbinom(N * J, 1, stats::plogis(stats::rnorm(N)[person] - b[item])),
    fb = c(-1, NA, NA, 0.6, NA))
})

# Marginal likelihood of each person: numerical integration, without the nodes of jaba
held_marginal <- function(b, d = held_data) {
  Y <- matrix(d$y, d$N)
  sum(vapply(seq_len(d$N), \(i) log(stats::integrate(\(t) vapply(t, \(x) prod(stats::dbinom(Y[i, ], 1, stats::plogis(x - b))) * stats::dnorm(x), 0),
    -9, 9, rel.tol = 1e-10)$value), 0))
}

log_ig <- function(x, shape, rate) shape * log(rate) - lgamma(shape) - (shape + 1) * log(x) - rate / x

quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("the full conditionals read the free elements only, and all elements with as_data = TRUE", {
  free <- is.na(held_data$fb)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    plan <- cond_plan(cm)
    v <- cm$values
    v$mu[] <- 0.4
    v$s2[] <- 0.8
    v$b[free] <- c(-0.3, 0.2, 1.1)
    in_use <- if (as_data) rep(TRUE, 5) else free
    # mu | b, s2: n normal observations and the prior N(0, 2)
    part <- normal_conditional(cm, plan$mu, v, list())
    P <- 1 / 4 + sum(in_use) / 0.8
    expect_equal(as.numeric(part$prec), P, tolerance = 1e-12)
    expect_equal(as.numeric(part$num), sum(v$b[in_use]) / 0.8, tolerance = 1e-12)
    # s2 | b, mu: IG(3 + n / 2, 2 + SS / 2)
    part <- gamma_conditional(cm, plan$s2, v)
    expect_equal(as.numeric(part$shape), 3 + sum(in_use) / 2, tolerance = 1e-12)
    expect_equal(as.numeric(part$rate), 2 + sum((v$b[in_use] - 0.4)^2) / 2, tolerance = 1e-12)
    expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
  }
})

test_that("cond_ecm(): the objective, logLik(), AIC(), BIC() and nobs() agree with numerical integration", {
  free <- is.na(held_data$fb)
  prior_b <- \(b, mu, s2) stats::dnorm(b, mu, sqrt(s2), log = TRUE)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    fit <- quiet(cond_ecm(cm, n_nodes = 41, tol = 1e-10))
    v <- fit$values
    expect_equal(as.numeric(v$b[!free]), held_data$fb[!free])
    held <- if (as_data) sum(prior_b(v$b[!free], v$mu, v$s2)) else 0
    ll <- held_marginal(v$b) + held
    hyper <- stats::dnorm(v$mu, 0, 2, log = TRUE) + log_ig(v$s2, 3, 2)
    expect_equal(utils::tail(fit$objective, 1), as.numeric(ll + sum(prior_b(v$b[free], v$mu, v$s2)) + hyper), tolerance = 1e-8)
    expect_equal(as.numeric(logLik(fit)), as.numeric(ll), tolerance = 1e-8)
    expect_equal(attr(logLik(fit), "df"), 5)
    expect_equal(nobs(fit), 60)
    expect_equal(AIC(fit), 2 * 5 - 2 * as.numeric(ll), tolerance = 1e-8)
    expect_equal(BIC(fit), log(60) * 5 - 2 * as.numeric(ll), tolerance = 1e-8)
    # The mode satisfies the two first-order conditions: closed forms of mu and s2
    x <- if (as_data) v$b else v$b[free]
    expect_equal(as.numeric(v$mu), sum(x) / v$s2 / (1 / 4 + length(x) / v$s2), tolerance = 1e-5)
    expect_equal(as.numeric(v$s2), (2 + sum((x - v$mu)^2) / 2) / (3 + length(x) / 2 + 1), tolerance = 1e-5)
  }
})

test_that("prior = \"ml\" reads the fixed values only with as_data = TRUE", {
  free <- is.na(held_data$fb)
  no <- quiet(cond_ecm(cond_model(held_model(FALSE), held_data), prior = "ml", n_nodes = 41, tol = 1e-10))
  yes <- quiet(cond_ecm(cond_model(held_model(TRUE), held_data), prior = "ml", n_nodes = 41, tol = 1e-10))
  expect_equal(no$values$b, yes$values$b, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(no)), held_marginal(no$values$b), tolerance = 1e-8)
  # mu and s2 are only in the prior, and the likelihood does not read them
  expect_equal(attr(logLik(no), "df"), 3)
  x <- held_data$fb[!free]
  expect_equal(as.numeric(yes$values$mu), mean(x), tolerance = 1e-6)
  expect_equal(as.numeric(yes$values$s2), mean((x - mean(x))^2), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(yes)), held_marginal(yes$values$b) + sum(stats::dnorm(x, mean(x), sqrt(yes$values$s2), log = TRUE)), tolerance = 1e-8)
  expect_equal(attr(logLik(yes), "df"), 5)
  expect_equal(nobs(yes), 60)
  # Standard errors: that of mu is sqrt(s2 / n), those of the item difficulties are the same in both models, and the fixed
  # elements have none
  a <- cond_se(no)$se
  b <- cond_se(yes)$se
  expect_equal(as.numeric(b$mu), sqrt(as.numeric(yes$values$s2) / 2), tolerance = 1e-4)
  expect_equal(as.numeric(b$s2), sqrt(2 / 2) * as.numeric(yes$values$s2), tolerance = 1e-4)
  expect_equal(a$b, b$b, tolerance = 1e-4)
  expect_true(all(is.na(a$b[!free])) && all(is.finite(a$b[free])) && is.na(a$mu))
  num <- -stats::optimHess(no$values$b[free], \(x) held_marginal(replace(as.numeric(no$values$b), which(free), x)), control = list(ndeps = rep(1e-3, 3)))
  expect_equal(as.numeric(a$b[free]), sqrt(diag(solve(num))), tolerance = 1e-3)
})

test_that("the scores of a fit stop with as_data = TRUE", {
  no <- quiet(cond_ecm(cond_model(held_model(FALSE), held_data), prior = "ml", tol = 1e-9))
  yes <- quiet(cond_ecm(cond_model(held_model(TRUE), held_data), prior = "ml", tol = 1e-9))
  expect_equal(ncol(sandwich::estfun(no)), 3)
  expect_lt(max(abs(colSums(sandwich::estfun(no)))), 1e-3)
  expect_error(sandwich::estfun(yes), "as_data = TRUE", fixed = TRUE)
})

test_that("cond_gibbs(): both samplers agree with a grid over the hyperparameters", {
  # Without responses only the prior is left: when the fixed elements are not data, (mu, s2) is the prior; when they are, it
  # is the posterior given two observations
  d <- held_data
  m <- function(as_data) eval(bquote(jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    b ~ normal(mu, 0.5, dim = J) |> fix(fb, as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })))
  free <- is.na(d$fb)
  # Posterior of the three free difficulties: for each mu the integral over b has no closed form, so the reference is
  # importance sampling from a Laplace approximation
  Y <- matrix(d$y, d$N)
  grid <- seq(-6, 6, length.out = 61)
  w <- stats::dnorm(grid) / sum(stats::dnorm(grid))
  marg <- function(b) {
    p <- stats::plogis(outer(grid, b, "-"))
    sum(log(as.vector(exp(Y %*% t(log(p)) + (1 - Y) %*% t(log(1 - p))) %*% w)))
  }
  for (as_data in c(FALSE, TRUE)) {
    x <- d$fb[!free]
    lp <- function(u) {
      b <- replace(d$fb, which(free), u[2:4])
      marg(b) + stats::dnorm(u[1], 0, 2, log = TRUE) + sum(stats::dnorm(if (as_data) b else b[free], u[1], 0.5, log = TRUE))
    }
    top <- stats::optim(c(0, 0, 0, 0), \(u) -lp(u), method = "BFGS", hessian = TRUE)
    set.seed(3)
    R <- chol(solve(top$hessian))
    Z <- matrix(stats::rt(4 * 8000, 8), ncol = 4)
    U <- sweep(Z %*% R, 2, top$par, "+")
    lw <- apply(U, 1, lp) - rowSums(stats::dt(Z, 8, log = TRUE))
    iw <- exp(lw - max(lw))
    ref <- colSums(iw * U) / sum(iw)
    ref_sd <- sqrt(colSums(iw * sweep(U, 2, ref)^2) / sum(iw))
    cm <- cond_model(m(as_data), d)
    for (collapse in c(FALSE, TRUE)) {
      set.seed(4)
      g <- quiet(cond_gibbs(cm, n_iter = 6000, n_burn = 500, collapse = collapse))
      D <- g$draws[, c("mu", "b[2]", "b[3]", "b[5]")]
      expect_lt(max(abs(colMeans(D) - ref) / ref_sd), 0.12)
      expect_lt(max(abs(apply(D, 2, stats::sd) / ref_sd - 1)), 0.08)
      expect_true(all(g$draws[, "b[1]"] == -1) && all(g$draws[, "b[4]"] == 0.6))
    }
  }
})

test_that("a variable with all elements fixed keeps its name in tables, draws and derived quantities", {
  m <- function(as_data) eval(bquote(jaba.graph::jaba_model({
    la ~ normal(0, 1)
    a ~ lognormal(la, 0.5, dim = J) |> fix(a0, as_data = .(as_data))
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })))
  a0 <- c(1, 0.8, 1.2, 1, 1.5)
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(m(as_data), c(held_data, list(a0 = a0)))
    expect_false("a" %in% names(cond_plan(cm)))
    expect_output(print(cm), "a: 5 (all fixed)", fixed = TRUE)
    fit <- quiet(cond_ecm(cm))
    n <- if (as_data) 5 else 0
    # The log a0 are n normal observations of la
    expect_equal(coef(fit)[["la"]], sum(log(a0)) * (n > 0) / 0.25 / (1 + n / 0.25), tolerance = 1e-6)
    expect_equal(as.numeric(cond_se(fit)$se$la), 1 / sqrt(1 + n / 0.25), tolerance = 1e-4)
    expect_equal(unname(coef(fit)[sprintf("a[%d]", 1:5)]), a0)
    expect_equal(attr(logLik(fit), "df"), 6)
    s <- as.data.frame(summary(fit))
    expect_true(all(is.na(s$se[startsWith(s$par, "a[")])))
    set.seed(6)
    g <- quiet(cond_gibbs(cm, n_iter = 3000, n_burn = 100, monitor = c("la", "a", "b")))
    expect_equal(unname(g$draws[7, sprintf("a[%d]", 1:5)]), a0)
    expect_lt(abs(mean(g$draws[, "la"]) - coef(fit)[["la"]]), 0.08)
    expect_lt(abs(stats::sd(g$draws[, "la"]) * sqrt(1 + n / 0.25) - 1), 0.08)
  }
})

test_that("every fit prints which rule was used, once", {
  no <- cond_model(held_model(FALSE), held_data)
  yes <- cond_model(held_model(TRUE), held_data)
  notes <- function(expr) {
    out <- character()
    withCallingHandlers(suppressWarnings(expr), message = \(m) {
      if (grepl("fix(", conditionMessage(m), fixed = TRUE)) out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    out
  }
  runs <- list(\(cm) cond_ecm(cm), \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5), \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE),
    \(cm) cond_gibbs(cm, n_iter = 5, n_burn = 5, chains = 2))
  for (run in runs) {
    a <- notes(run(no))
    expect_length(a, 1)
    expect_match(a, "do not count as data for `mu`, `s2`", fixed = TRUE)
    b <- notes(run(yes))
    expect_length(b, 1)
    expect_match(b, "the fixed values count as data for `mu`, `s2`", fixed = TRUE)
  }
  expect_output(print(quiet(cond_ecm(no))), "do not count as data")
  expect_output(print(yes), "count as data")
})

test_that("simulated data keep the fixed values, and the samplers pass the joint tests", {
  for (as_data in c(FALSE, TRUE)) {
    cm <- cond_model(held_model(as_data), held_data)
    s <- simulate_values(cm, cm$values, cm$held_data)
    expect_equal(as.numeric(s$b[c(1, 4)]), c(-1, 0.6))
    new <- sim_data(held_model(as_data), held_data, at = list(mu = 1, s2 = 1))
    expect_equal(as.numeric(attr(new, "truth")$b[c(1, 4)]), c(-1, 0.6))
    expect_false(any(grepl("_fixed", names(new))))
    small <- held_data
    keep <- small$person <= 8
    small[c("person", "item", "y")] <- lapply(small[c("person", "item", "y")], `[`, keep)
    small$N <- 8
    set.seed(7)
    g <- quiet(cond_geweke(cond_model(held_model(as_data), small), n_iter = 6000, n_forward = 6000))
    expect_true(all(g$passed))
    expect_false(any(grepl("b[1]", g$check, fixed = TRUE)))
  }
  set.seed(8)
  small$N <- 8
  p <- quiet(calibration_p(cond_model(held_model(TRUE), small), \(cm) cond_gibbs(cm, n_iter = 60, n_burn = 40)$draws, n_rep = 20, n_draws = 9))
  expect_gt(min(p), 1e-4)
})

test_that("multi_normal(): some elements of a row are fixed", {
  R0 <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3)
  set.seed(9)
  n <- 12
  fx <- matrix(NA_real_, n, 3)
  fx[1:4, 1] <- stats::rnorm(4)
  fx[5:6, ] <- stats::rnorm(6)
  y <- stats::rnorm(n * 3)
  d <- list(N = n, i = rep(1:n, 3), k = rep(1:3, each = n), R0 = R0, fx = fx, y = y)
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 3)
    x ~ multi_normal(mu, R0, dim = N) |> fix(fx)
    y ~ normal(x[i, k], 0.8, observed = TRUE)
  })
  cm <- cond_model(m, d)
  expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
  # Everything is normal: the joint precision of (mu, free x) is written by hand, and the free elements use their own
  # marginal distribution
  free <- is.na(fx)
  id <- matrix(0, n, 3)
  id[free] <- 3 + seq_len(sum(free))
  Q <- diag(c(1, 1, 1, rep(1 / 0.64, sum(free))))
  h <- c(0, 0, 0, matrix(y, n)[free] / 0.64)
  for (r in seq_len(n)) {
    o <- which(free[r, ])
    if (length(o) == 0) next
    P <- solve(R0[o, o])
    A <- matrix(0, length(o), ncol(Q))
    A[cbind(seq_along(o), id[r, o])] <- 1
    A[cbind(seq_along(o), o)] <- -1
    Q <- Q + t(A) %*% P %*% A
  }
  V <- solve(Q)
  mean <- drop(V %*% h)
  set.seed(10)
  g <- quiet(cond_gibbs(cm, n_iter = 8000, n_burn = 200))
  xs <- sprintf("x[%d,%d]", row(free), col(free))
  D <- g$draws[, c(sprintf("mu[%d]", 1:3), xs[free])]
  expect_lt(max(abs(colMeans(D) - mean) / sqrt(diag(V))), 0.1)
  expect_lt(max(abs(apply(D, 2, stats::sd) / sqrt(diag(V)) - 1)), 0.06)
  expect_equal(unname(g$draws[3, xs[!free]]), fx[!free])
  # Mode and log density
  fit <- quiet(cond_ecm(cm, tol = 1e-12))
  expect_equal(c(fit$values$mu, fit$values$x[free]), mean, tolerance = 1e-4)
  row_lp <- sum(vapply(which(rowSums(free) > 0), \(r) {
    o <- which(free[r, ])
    e <- fit$values$x[r, o] - fit$values$mu[o]
    -0.5 * (length(o) * log(2 * pi) + as.numeric(determinant(R0[o, o, drop = FALSE])$modulus) + sum(e * solve(R0[o, o], e)))
  }, 0))
  ll <- sum(stats::dnorm(y, fit$values$x[cbind(d$i, d$k)], 0.8, log = TRUE))
  expect_equal(utils::tail(fit$objective, 1), ll + row_lp + sum(stats::dnorm(fit$values$mu, log = TRUE)), tolerance = 1e-8)
})

test_that("classes and probability vectors: fixed elements", {
  set.seed(11)
  z <- rep(1:2, each = 15)
  d <- list(N = 30, a = c(1, 1), cc = c(2, 1, 1), y = NULL, zf = replace(rep(NA, 30), c(1:6, 16:18), c(rep(1, 6), rep(2, 3))),
    pf = rbind(c(0.6, 0.3, 0.1), NA))
  d$y <- vapply(z, \(k) sample(3, 1, prob = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.2, 0.7))[k, ]), 1L)
  for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      w ~ dirichlet(a)
      p ~ dirichlet(cc, dim = 2) |> fix(pf, as_data = .(as_data))
      z ~ categorical(w, dim = N) |> fix(zf, as_data = .(as_data))
      y ~ categorical(p[z, ], observed = TRUE)
    })))
    cm <- cond_model(m, d)
    plan <- cond_plan(cm)
    v <- cm$values
    v$z[] <- z
    counts <- tabulate(if (as_data) z else z[is.na(d$zf)], 2)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$w, v)), 1 + counts)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$p, v))[c(2, 4, 6)], d$cc + tabulate(d$y[z == 2], 3))
    expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
    g <- quiet(cond_gibbs(cm, n_iter = 20, n_burn = 5))
    expect_equal(unname(g$draws[4, c("p[1,1]", "p[1,2]", "p[1,3]")]), c(0.6, 0.3, 0.1))
  }
})

test_that("one free element: the SD of the prior goes to 0 and the fit says so", {
  set.seed(13)
  d <- list(x = stats::rnorm(40), fb = c(NA, 0.5))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(40)
  m <- function(as_data) eval(bquote(jaba.graph::jaba_model({
    m ~ normal(0, 1)
    tb ~ half_t(3, 1)
    b ~ normal(m, tb, dim = 2) |> fix(fb, as_data = .(as_data))
    y ~ normal(b[1] + b[2] * x, 1, observed = TRUE)
  })))
  expect_warning(suppressMessages(fit <- cond_ecm(cond_model(m(FALSE), d))), "count the fixed values with fix(as_data = TRUE)", fixed = TRUE)
  expect_false(fit$converged)
})
