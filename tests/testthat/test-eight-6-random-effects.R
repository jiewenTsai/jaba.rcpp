# Type 6: random effects of schools or raters. Normal rows against the closed-form marginal likelihood, binary rows
# against integration written by hand.
# Standard errors, several starts, Gibbs against a posterior written by hand, Geweke, and a report when a standard
# deviation is 0
source(test_path("test-eight-tools.R"), local = TRUE)

school_models <- list(
  normal = jaba.graph::jaba_model({
    m ~ normal(0, 2)
    b ~ normal(0, 1)
    w ~ normal(0, 1)
    t ~ lognormal(-0.5, 0.5)
    s ~ lognormal(0, 0.5)
    u ~ normal(m + w * z, t, dim = K) |> quadrature()
    y ~ normal(u[k] + b * x, s, observed = TRUE)
  }),
  logit = jaba.graph::jaba_model({
    m ~ normal(0, 2)
    b ~ normal(0, 1)
    w ~ normal(0, 1)
    t ~ lognormal(-0.5, 0.5)
    u ~ normal(0, t, dim = K) |> quadrature()
    y ~ bernoulli(logit = m + w * z[k] + u[k] + b * x, observed = TRUE)
  })
)

# K schools with n persons each; x is a predictor of the students, z of the schools. Order of the parameters: m, b, w,
# t, s
school_case <- function(type, K, n, t, seed) {
  set.seed(seed)
  k <- rep(seq_len(K), each = n)
  z <- rnorm(K)
  x <- rnorm(K * n) + rnorm(K)[k]
  e <- 0.3 - 0.5 * z[k] - 0.7 * x + t * rnorm(K)[k]
  y <- if (type == "normal") rnorm(K * n, e, 1) else rbinom(K * n, 1, plogis(e))
  rule <- eight_rule(0.2, 7)
  f <- if (type == "normal") function(p) {
    if (p[4] < 0 || p[5] <= 0) return(-Inf)
    r <- y - p[1] - p[2] * x - p[3] * z[k]
    v <- p[5]^2
    q <- v + n * p[4]^2
    -0.5 * (K * n * log(2 * pi) + K * ((n - 1) * log(v) + log(q)) + sum(r^2) / v - p[4]^2 * sum(rowsum(r, k)^2) / (v * q))
  } else function(p) {
    if (p[4] < 0) return(-Inf)
    E <- outer(p[1] + p[2] * x + p[3] * z[k], p[4] * rule$x, `+`)
    sum(eight_row_lse(sweep(rowsum(plogis((2 * y - 1) * E, log.p = TRUE), k), 2, rule$lw, `+`)))
  }
  sds <- if (type == "normal") 4:5 else 4
  list(cm = cond_model(school_models[[type]], list(y = y, x = x, z = z, k = k, K = K)), f = f, sds = sds,
    nat = \(u) c(u[1:3], exp(u[sds])),
    pick = \(v) c(v$m, v$b, v$w, v$t, v$s),
    prior = \(u) sum(dnorm(u[1:3], 0, c(2, 1, 1), log = TRUE)) + sum(dnorm(u[sds], c(-0.5, 0)[seq_along(sds)], 0.5, log = TRUE)),
    names = c("m", "b", "w", "t", "s")[seq_len(3 + length(sds))],
    draw = \(v) c(list(m = rnorm(1, 0, 3), b = rnorm(1, 0, 3), w = rnorm(1, 0, 3), t = exp(rnorm(1))), if (type == "normal") list(s = exp(rnorm(1)))))
}

test_that("schools, normal and logit rows: maximum, standard errors, and six starts (hand-written likelihood)", {
  for (type in names(school_models)) for (K in c(12, 40)) {
    k <- school_case(type, K, n = 8, t = 0.8, seed = 31)
    label <- paste(type, K, "schools")
    expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-11))
    top <- expect_eight_top(fit, k$f, k$pick, label)
    best <- eight_climb(\(u) k$f(k$nat(u)), numeric(3 + length(k$sds)))$value
    expect_equal(top, best, tolerance = 1e-8, label = label)
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, label)
  }
})

test_that("schools: an SD whose best value is 0 is reported, and the other estimates are those without schools", {
  # The true value is 0. Looks for data where the school means vary less than sampling error
  for (type in names(school_models)) {
    k <- school_case(type, K = 10, n = 8, t = 0, seed = 33)
    at0 <- eight_climb(\(u) k$f(replace(c(u[1:3], 0, if (type == "normal") exp(u[4])), 4, 0)), numeric(if (type == "normal") 4 else 3))
    expect_lt(k$f(replace(c(at0$u[1:3], 0, if (type == "normal") exp(at0$u[4])), 4, 0.05)), at0$value)
    r <- eight_run(cond_ecm(k$cm, prior = "ml"))
    expect_match(r$warnings, "highest when t is 0", all = FALSE)
    expect_equal(k$f(k$pick(r$value$values)), at0$value, tolerance = 1e-6)
    expect_true(is.na(suppressWarnings(cond_se(r$value))$se$t))
  }
})

test_that("schools: both Gibbs samplers have the hand-written posterior", {
  skip_on_cran()
  for (type in names(school_models)) {
    k <- school_case(type, K = 15, n = 6, t = 0.8, seed = 32)
    ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), numeric(3 + length(k$sds)), \(u) stats::setNames(k$nat(u), k$names))
    set.seed(1)
    plain <- cond_gibbs(k$cm, n_iter = 8000, n_burn = 1000, monitor = k$names)
    expect_eight_posterior(plain$draws, ref, paste(type, "plain"))
    # The merged sampler is slow, runs only with JABA_COND_LONG=true
    if (identical(Sys.getenv("JABA_COND_LONG"), "true")) {
      merged <- cond_gibbs(k$cm, n_iter = 2500, n_burn = 500, collapse = TRUE, n_weights = 0)
      expect_eight_posterior(merged$draws, ref, paste(type, "collapse = TRUE"))
    }
  }
})

# Each person is scored by two raters; persons and raters are crossed
rated <- jaba.graph::jaba_model({
  b ~ normal(0, 1, dim = J)
  sr ~ lognormal(-0.5, 0.5)
  r ~ normal(0, sr, dim = R) |> laplace()
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item] - r[rater], observed = TRUE)
})
rated_data <- function(N, J, R, seed) {
  set.seed(seed)
  first <- sample(R, N, TRUE)
  second <- (first + sample(R - 1, N, TRUE) - 1) %% R + 1
  d <- list(N = N, J = J, R = R, person = rep(1:N, 2 * J), item = rep(rep(1:J, each = N), 2), rater = c(rep(first, J), rep(second, J)))
  d$y <- rbinom(2 * N * J, 1, plogis(rnorm(N)[d$person] - seq(-0.8, 0.8, length.out = J)[d$item] - 0.8 * rnorm(R)[d$rater]))
  d
}

test_that("crossed raters with laplace(): six starts reach one maximum", {
  d <- rated_data(N = 60, J = 3, R = 5, seed = 34)
  cm <- cond_model(rated, d)
  value <- vapply(1:6, \(s) {
    set.seed(s)
    init <- utils::modifyList(cm$values, list(b = rnorm(3, 0, 2), sr = exp(rnorm(1)), r = rnorm(5)))
    r <- eight_run(cond_ecm(cm, prior = "ml", init = init))
    if (r$value$converged && length(r$warnings) == 0) tail(r$value$objective, 1) else NA_real_
  }, 1)
  expect_gte(sum(!is.na(value)), 5)
  expect_lt(diff(range(value, na.rm = TRUE)), 1e-4)
})

test_that("crossed raters: the Gibbs sampler has the posterior of a sum over the raters' effects", {
  skip_on_cran()
  # Three raters: the three-dimensional integral over the effects is a direct sum over a grid, and so is the integral over
  # the persons. b is fixed as known, which leaves the single parameter sr
  d <- rated_data(N = 50, J = 2, R = 3, seed = 35)
  d$b0 <- c(-0.8, 0.8)
  m <- jaba.graph::jaba_model({
    sr ~ lognormal(-0.5, 0.5)
    r ~ normal(0, sr, dim = R)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b0[item] - r[rater], observed = TRUE)
  })
  g <- eight_rule(0.4, 6)
  grid <- seq(-3.6, 3.6, by = 0.3)
  R <- as.matrix(expand.grid(grid, grid, grid))
  # Each person meets only two raters, so a table is computed first for every pair of raters
  ll <- 0
  for (i in seq_len(d$N)) {
    rows <- which(d$person == i)
    who <- unique(d$rater[rows])
    E <- expand.grid(grid, grid)
    L <- vapply(g$x, \(t) rowSums(vapply(rows, \(q) plogis((2 * d$y[q] - 1) * (t - d$b0[d$item[q]] - E[[match(d$rater[q], who)]]), log.p = TRUE), E[[1]])), E[[1]])
    P <- matrix(eight_row_lse(sweep(L, 2, g$lw, `+`)), length(grid))
    ll <- ll + P[cbind(match(R[, who[1]], grid), match(R[, who[2]], grid))]
  }
  lsr <- seq(log(0.05), log(6), length.out = 80)
  joint <- vapply(lsr, \(u) ll + rowSums(dnorm(R, 0, exp(u), log = TRUE)) + dnorm(u, -0.5, 0.5, log = TRUE), ll)
  w <- exp(joint - max(joint))
  w <- w / sum(w)
  S <- colSums(w)
  mean <- c(colSums(rowSums(w) * R), sum(S * exp(lsr)))
  names(mean) <- c("r[1]", "r[2]", "r[3]", "sr")
  sd <- sqrt(c(colSums(rowSums(w) * R^2), sum(S * exp(2 * lsr))) - mean^2)
  set.seed(1)
  fit <- cond_gibbs(cond_model(m, d), n_iter = 12000, n_burn = 1000, monitor = c("r", "sr"))
  expect_eight_posterior(fit$draws, list(mean = mean, sd = sd, mcse = 0 * sd, mcse2 = 0 * sd, ess = Inf), "raters")
})

test_that("Geweke: school and crossed rater effects reproduce the prior", {
  skip_on_cran()
  set.seed(36)
  d <- list(y = rnorm(12), x = rnorm(12), z = c(-1, 0, 1), k = rep(1:3, 4), K = 3)
  schools <- jaba.graph::jaba_model({
    m ~ normal(0, 1)
    b ~ normal(0, 1)
    w ~ normal(0, 1)
    t2 ~ inv_gamma(5, 4)
    s2 ~ inv_gamma(5, 4)
    u ~ normal(m + w * z, sqrt(t2), dim = K)
    y ~ normal(u[k] + b * x, sqrt(s2), observed = TRUE)
  })
  expect_lt(max(abs(cond_geweke(cond_model(schools, d), n_iter = 6000, n_forward = 10000)$z)), z_max)
  expect_lt(max(abs(cond_geweke(cond_model(rated, rated_data(N = 4, J = 2, R = 3, seed = 37)), n_iter = 6000, n_forward = 10000)$z)), z_max)
})
