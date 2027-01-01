# laplace() in cond_ecm(): is the point where it stops a maximum of the objective that is printed? The judge is a Laplace
# approximation written here, without any code of jaba

# The predictor of each row is alpha t + beta + Z u, with t ~ N(0, 1) the integrated variable of each person and
# u ~ N(0, sd^2). When the mean of ability reads u, write theta = u + t, and the coefficient of u is the slope.
# Returns the log-likelihood after t and u are integrated out
hand_laplace <- function(y, person, alpha, beta, Z, sd, link = "logit") {
  rows <- switch(link,
    logit = \(e) list(l = plogis((2 * y - 1) * e, log.p = TRUE), s = y - plogis(e), w = plogis(e) * plogis(-e)),
    probit = \(e) {
      z <- (2 * y - 1) * e
      r <- exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
      list(l = pnorm(z, log.p = TRUE), s = (2 * y - 1) * r, w = r * (r + z))
    },
    log = \(e) list(l = dpois(y, exp(e), log = TRUE), s = y - exp(e), w = exp(e)))
  t <- seq(-7, 7, length.out = 121)
  K <- ncol(Z)
  sd <- rep_len(sd, K)
  part <- function(u) {
    o <- rows(outer(alpha, t) + beta + drop(Z %*% u))
    joint <- rowsum(o$l, person) + rep(dnorm(t, log = TRUE) + log(t[2] - t[1]), each = max(person))
    top <- apply(joint, 1, max)
    W <- exp(joint - top)
    size <- rowSums(W)
    W <- W / size
    w <- W[person, ]
    score <- lapply(seq_len(K), \(k) rowsum(o$s * Z[, k], person))
    m <- sapply(score, \(S) rowSums(W * S))
    H <- diag(1 / sd^2, K) + crossprod(Z, rowSums(w * o$w) * Z) + crossprod(m)
    for (j in seq_len(K)) for (k in seq_len(K)) H[j, k] <- H[j, k] - sum(W * score[[j]] * score[[k]])
    list(value = sum(top + log(size)) - sum(u^2 / sd^2) / 2 - sum(log(sd)), g = colSums(m) - u / sd^2, H = H)
  }
  u <- numeric(K)
  for (i in 1:60) {
    o <- part(u)
    step <- pmax(pmin(solve(o$H, o$g), 1), -1)
    u <- u + step
    if (max(abs(step)) < 1e-11) break
  }
  o <- part(u)
  o$value - as.numeric(determinant(o$H)$modulus) / 2
}

# x is the estimate, f the log posterior written by hand. Returns how much one Newton step would gain, the step length in
# standard errors, and the standard errors
hand_check <- function(f, x) {
  p <- length(x)
  e <- \(i, h) replace(numeric(p), i, h)
  g <- vapply(seq_len(p), \(i) (f(x + e(i, 1e-4)) - f(x - e(i, 1e-4))) / 2e-4, 1)
  h <- 2e-3
  H <- matrix(0, p, p)
  for (i in seq_len(p)) for (j in seq_len(i)) {
    H[i, j] <- H[j, i] <- -(f(x + e(i, h) + e(j, h)) - f(x + e(i, h) - e(j, h)) - f(x - e(i, h) + e(j, h)) + f(x - e(i, h) - e(j, h))) / (4 * h^2)
  }
  V <- solve(H)
  list(gain = sum(g * (V %*% g)) / 2, shift = max(abs(V %*% g) / sqrt(diag(V))), se = sqrt(diag(V)))
}

rater_data <- function(N = 60, J = 4, R = 6) {
  set.seed(11)
  first <- sample(R, N, TRUE)
  second <- (first + sample(R - 1, N, TRUE) - 1) %% R + 1
  d <- list(N = N, J = J, R = R, person = rep(1:N, 2 * J), item = rep(rep(1:J, each = N), 2), rater = c(rep(first, J), rep(second, J)))
  a <- c(1.3, 0.8, 1, 1.6)
  b <- c(-1, -0.3, 0.4, 1)
  u <- c(-0.9, 0.7, 0.2, -0.4, 1.1, -0.6)
  eta <- a[d$item] * (rnorm(N)[d$person] - b[d$item]) - u[d$rater]
  d$y <- rbinom(length(eta), 1, plogis(eta))
  d
}
item_prior <- \(a, b) sum(dlnorm(a, 0, 0.5, log = TRUE)) + sum(dnorm(b, 0, 2, log = TRUE))
half_normal <- \(s) dnorm(s, log = TRUE) + log(2)
at_the_top <- function(fit, f, prior) {
  x <- unname(coef(fit)[seq_len(attr(logLik(fit), "df"))])
  chk <- hand_check(f, x)
  expect_true(fit$converged)
  expect_equal(utils::tail(fit$objective, 1), f(x), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(fit)), f(x) - prior(x), tolerance = 1e-6)
  expect_lt(chk$gain, 1e-5)
  expect_lt(chk$shift, 2e-3)
  expect_equal(unname(cond_se(fit)$se_vector[seq_along(x)]), chk$se, tolerance = 1e-3)
}

test_that("rows that read the ability and the raters: the fit is the maximum", {
  d <- rater_data()
  Z <- -outer(d$rater, 1:6, `==`) * 1
  model <- function(link) do.call(jaba.graph::jaba_model, list(bquote({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ half_normal(1)
    u ~ normal(0, s, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ .(as.call(c(as.name("bernoulli"), stats::setNames(list(quote(a[item] * (theta[person] - b[item]) - u[rater])), link), list(observed = TRUE))))
  })))
  prior <- \(x) item_prior(x[1:4], x[5:8]) + half_normal(x[9])
  for (link in c("logit", "probit")) {
    f <- \(x) hand_laplace(d$y, d$person, x[d$item], -(x[1:4] * x[5:8])[d$item], Z, x[9], link) + prior(x)
    at_the_top(cond_ecm(cond_model(model(link), d)), f, prior)
  }
})

test_that("a group effect in the mean of the ability: logit and Poisson rows", {
  set.seed(3)
  N <- 80
  d <- list(N = N, J = 4, G = 8, person = rep(1:N, 4), item = rep(1:4, each = N), group = rep(1:8, length.out = N))
  u <- c(-1, 0.6, 0.1, -0.4, 1.2, -0.3, 0.5, -0.7)
  th <- rnorm(N, u[d$group])
  d$y <- rbinom(4 * N, 1, plogis(c(1.3, 0.8, 1, 1.6)[d$item] * (th[d$person] - c(-1, -0.3, 0.4, 1)[d$item])))
  k <- d
  k$y <- rpois(4 * N, exp(0.4 * th[d$person] + 0.2))
  own <- outer(d$group[d$person], 1:8, `==`) * 1
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ half_normal(1)
    u ~ normal(0, s, dim = G) |> laplace()
    theta ~ normal(u[group], 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), d)
  prior <- \(x) item_prior(x[1:4], x[5:8]) + half_normal(x[9])
  at_the_top(cond_ecm(cm), \(x) hand_laplace(d$y, d$person, x[d$item], -(x[1:4] * x[5:8])[d$item], x[d$item] * own, x[9]) + prior(x), prior)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ half_normal(1)
    u ~ normal(0, s, dim = G) |> laplace()
    theta ~ normal(u[group], 1, dim = N) |> quadrature()
    y ~ poisson(exp(a[item] * theta[person] - b[item]), observed = TRUE)
  }), k)
  at_the_top(cond_ecm(cm), \(x) hand_laplace(k$y, d$person, x[d$item], -x[4 + d$item], x[d$item] * own, x[9], "log") + prior(x), prior)
})

test_that("a coefficient in the prior mean of the vector, and coefficients drawn as one vector", {
  d <- rater_data()
  d$x <- c(-1, 0.4, 1.3, -0.2, 0.6, -1.1)
  Z <- -outer(d$rater, 1:6, `==`) * 1
  # u = g x + e: g moves into the predictor
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1)
    s ~ half_normal(1)
    u ~ normal(g * x, s, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] - u[rater], observed = TRUE)
  }), d)
  prior <- \(x) sum(dnorm(x[1:4], 0, 2, log = TRUE)) + dnorm(x[5], log = TRUE) + half_normal(x[6])
  one <- rep(1, length(d$y))
  at_the_top(cond_ecm(cm), \(x) hand_laplace(d$y, d$person, one, -x[d$item] - x[5] * d$x[d$rater], Z, x[6]) + prior(x), prior)
  d <- c(d[setdiff(names(d), "x")], list(X = outer(d$item, 1:4, `==`) * 1, m0 = rep(0, 4), S0 = diag(4, 4)))
  cm <- cond_model(jaba.graph::jaba_model({
    beta ~ multi_normal(m0, S0)
    s ~ half_normal(1)
    u ~ normal(0, s, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = X %*% beta + theta[person] - u[rater], observed = TRUE)
  }), d[setdiff(names(d), c("item", "J"))])
  prior <- \(x) sum(dnorm(x[1:4], 0, 2, log = TRUE)) + half_normal(x[5])
  at_the_top(cond_ecm(cm), \(x) hand_laplace(d$y, d$person, one, x[d$item], Z, x[5]) + prior(x), prior)
})

test_that("the end point is compared with the objective itself, not with the steps", {
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    u ~ normal(0, 0.7, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]) - u[rater], observed = TRUE)
  }), rater_data())
  expect_no_warning(good <- cond_ecm(cm))
  full <- jaba.rcpp:::laplace_tilt
  # Without the derivative of log det(H) it stops a little lower, and must say so
  local_mocked_bindings(laplace_tilt = function(cm, setup, values, weights, V, g_plain) {
    out <- full(cm, setup, values, weights, V, g_plain)
    out$tilt <- weights
    for (w in c("var", "kappa")) out[[w]] <- lapply(out[[w]], `*`, 0)
    out
  }, .package = "jaba.rcpp")
  expect_warning(low <- cond_ecm(cm), "`init`, a smaller `tol` or more `n_nodes`, or use gibbs()", class = "jaba_not_converged", fixed = TRUE)
  expect_false(low$converged)
  expect_gt(length(low$not_stationary), 0)
  expect_gt(utils::tail(good$objective, 1) - utils::tail(low$objective, 1), 1e-3)
})

test_that("on a fixed grid that is too coarse the advice is more nodes", {
  d <- rater_data()
  set.seed(5)
  d$y <- c(1.3, 0.8, 1, 1.6)[d$item] * (rnorm(d$N)[d$person] - c(-1, -0.3, 0.4, 1)[d$item]) -
    c(-0.9, 0.7, 0.2, -0.4, 1.1, -0.6)[d$rater] + rnorm(length(d$y), 0, 0.8)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    sig ~ half_normal(1)
    u ~ normal(0, 0.7, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(a[item] * (theta[person] - b[item]) - u[rater], sig, observed = TRUE)
  }), d)
  # With 21 nodes it stops where it could still go up, with 17 it uses up all steps
  for (n in c(21, 17)) {
    notes <- character()
    low <- withCallingHandlers(cond_ecm(cm, n_nodes = n, adaptive = FALSE, max_iter = 200), warning = \(w) {
      if (inherits(w, "jaba_not_converged")) notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_false(low$converged)
    expect_length(notes, 1)
    expect_match(notes, "too coarse for these steps: use more `n_nodes` or adaptive = TRUE", fixed = TRUE)
    expect_no_match(notes, "init", fixed = TRUE)
  }
  # Doing what it says leads to convergence
  expect_no_warning(good <- cond_ecm(cm))
  expect_true(good$converged)
  expect_no_warning(fine <- cond_ecm(cm, n_nodes = 121, adaptive = FALSE), class = "jaba_not_converged")
  expect_true(fine$converged)
})

test_that("a trial step from a point without a finite objective is not made", {
  set.seed(311)
  N <- 40
  R <- 8
  g <- rep(1:N, each = 8)
  r <- rep_len(sample(R), N * 8)
  x <- rnorm(N * 8)
  y <- rbinom(N * 8, 1, plogis(0.4 + 0.5 * x + 0 * rnorm(R)[r] + 0 * rnorm(N)[g]))
  cm <- cond_model(jaba.graph::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    st ~ half_normal(2)
    su ~ half_normal(2)
    u ~ normal(0, su, dim = R) |> laplace()
    th ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = b0 + b1 * x + u[r] + st * th[g], observed = TRUE)
  }), list(y = y, x = x, g = g, r = r, N = N, R = R))
  notes <- character()
  fit <- withCallingHandlers(suppressMessages(cond_ecm(cm, prior = "ml")), warning = \(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_match(notes, "^jaba: ")
  expect_true(fit$converged)
})

test_that("the extra term of normal rows is the sum over the nodes", {
  d <- rater_data()
  set.seed(5)
  d$v <- 0.4 + 0.7 * rnorm(d$N)[d$person] + rnorm(length(d$y), 0, 0.8)
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    m ~ normal(0, 2)
    a ~ normal(0, 2)
    sig ~ half_normal(1)
    u ~ normal(0, 0.7, dim = R) |> laplace()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    v ~ normal(m + a * theta[person] - u[rater], sig, observed = TRUE)
  }), d)
  fit <- cond_ecm(cm)
  setup <- fit$setup
  values <- fit$values
  k <- setup$laplace$on_latent
  laplace_use(setup, list(x = ecm_objective(fit$cm, setup, values)$x))
  now <- setup$laplace$now$x
  # Another slope and standard deviation: this is how the CM step uses it
  values$a[] <- values$a + 0.3
  values$sig[] <- 1.1 * values$sig
  unit <- latent_elem(setup, k)
  by_node <- lapply(seq_len(ncol(now$weights)), \(q) {
    e <- laplace_deriv(fit$cm, k, set_node(setup, values, q))
    now$weights[unit, q] * (now$kappa[[1]][, q] * e$d1 - 0.5 * now$var[[1]] * e$d2)
  })
  expect_equal(laplace_node_term(fit$cm, setup, k, values), Reduce(`+`, by_node), tolerance = 1e-10)
})
