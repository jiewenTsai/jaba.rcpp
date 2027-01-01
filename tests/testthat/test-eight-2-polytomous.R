# Type 2: PCM, GPCM, GRM. Estimates, log-likelihood and standard errors against integration written by hand, several
# starts, two Gibbs samplers against a posterior written by hand, and a report when the grid is too coarse
source(test_path("test-eight-tools.R"), local = TRUE)

poly_models <- list(
  pcm = jaba.graph::jaba_model({
    s ~ lognormal(0, 0.5)
    d ~ normal(0, 1, dim = c(J, L))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = s, observed = TRUE)
  }),
  gpcm = jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    d ~ normal(0, 1, dim = c(J, L))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item], observed = TRUE)
  }),
  grm = jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    d ~ normal(0, 2, dim = c(J, L)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = d[item, ], observed = TRUE)
  })
)

# Three kinds of items, J items. x is the slopes (one for PCM) followed by the first steps and the second steps
poly_case <- function(type, N, J, seed) {
  set.seed(seed)
  a <- if (type == "pcm") rep(1.2, J) else seq(0.8, 1.6, length.out = J)
  D <- cbind(seq(-1.2, 0, length.out = J), seq(0.3, 1.2, length.out = J))
  th <- rnorm(N)
  Y <- vapply(seq_len(J), \(j) if (type == "grm") {
    z <- a[j] * th + rlogis(N)
    1 + (z > D[j, 1]) + (z > D[j, 2])
  } else {
    P <- cbind(1, exp(a[j] * (th - D[j, 1])), exp(a[j] * (2 * th - sum(D[j, ]))))
    1 + rowSums(runif(N) > t(apply(P / rowSums(P), 1, cumsum)))
  }, numeric(N))
  storage.mode(Y) <- "integer"
  k <- if (type == "pcm") 1 else J
  p <- eight_patterns(Y)
  g <- eight_rule(0.2, 7)
  f <- function(x) {
    if (any(x[1:k] < 0)) return(-Inf)
    a <- rep_len(x[1:k], J)
    D <- matrix(x[-(1:k)], J)
    if (type == "grm" && any(D[, 1] >= D[, 2])) return(-Inf)
    L <- matrix(g$lw, nrow(p$Y), length(g$x), byrow = TRUE)
    for (j in seq_len(J)) {
      lp <- if (type == "grm") {
        up <- plogis(a[j] * g$x - D[j, 1])
        up2 <- plogis(a[j] * g$x - D[j, 2])
        log(rbind(1 - up, up - up2, up2))
      } else {
        e <- rbind(0, a[j] * (g$x - D[j, 1]), a[j] * (2 * g$x - sum(D[j, ])))
        sweep(e, 2, eight_row_lse(t(e)))
      }
      L <- L + lp[p$Y[, j], ]
    }
    sum(p$n * eight_row_lse(L))
  }
  list(cm = cond_model(poly_models[[type]], c(eight_long(Y), L = 2)), data = c(eight_long(Y), L = 2), f = f, k = k,
    pick = \(v) c(v$s, v$a, v$d),
    nat = \(u) c(exp(u[1:k]), u[k + 1:J], if (type == "grm") u[k + 1:J] + exp(u[k + J + 1:J]) else u[k + J + 1:J]),
    names = c(if (k == 1) "s" else sprintf("a[%d]", 1:J), sprintf("d[%d,%d]", 1:J, rep(1:2, each = J))),
    draw = \(v) c(if (k == 1) list(s = exp(rnorm(1))) else list(a = exp(rnorm(J))),
      list(d = if (type == "grm") t(apply(matrix(rnorm(2 * J, 0, 2), J), 1, sort)) else matrix(rnorm(2 * J, 0, 2), J))))
}

test_that("PCM, GPCM and GRM: maximum, standard errors, and six starts (hand-written integral)", {
  for (type in names(poly_models)) {
    k <- poly_case(type, N = 250, J = 4, seed = 5)
    expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-10))
    top <- expect_eight_top(fit, k$f, k$pick, type)
    best <- eight_climb(\(u) k$f(k$nat(u)), c(numeric(k$k + 8)))$value
    expect_equal(top, best, tolerance = 1e-8, label = type)
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, type)
  }
})

test_that("PCM, GPCM and GRM: both Gibbs samplers have the hand-written posterior", {
  skip_on_cran()
  for (type in names(poly_models)) {
    k <- poly_case(type, N = 100, J = 3, seed = 6)
    slopes <- seq_len(k$k)
    lp <- function(u) {
      x <- k$nat(u)
      jac <- sum(u[slopes]) + if (type == "grm") sum(u[k$k + 3 + 1:3]) else 0
      k$f(x) + sum(dlnorm(x[slopes], 0, 0.5, log = TRUE)) + sum(dnorm(x[-slopes], 0, if (type == "grm") 2 else 1, log = TRUE)) + jac
    }
    ref <- eight_posterior(lp, numeric(k$k + 6), \(u) stats::setNames(k$nat(u), k$names), n = 6000)
    set.seed(1)
    plain <- cond_gibbs(k$cm, n_iter = 5000, n_burn = 500, monitor = setdiff(k$cm$est_vars, "theta"))
    expect_eight_posterior(plain$draws, ref, paste(type, "plain"))
    # The merged sampler is slow, runs only with JABA_COND_LONG=true
    if (identical(Sys.getenv("JABA_COND_LONG"), "true")) {
      merged <- cond_gibbs(k$cm, n_iter = 1500, n_burn = 300, collapse = TRUE, n_weights = 0)
      expect_eight_posterior(merged$draws, ref, paste(type, "collapse = TRUE"))
    }
  }
})

test_that("Geweke: the PCM with one slope reproduces the prior", {
  skip_on_cran()
  d <- list(N = 6, J = 2, L = 2, person = rep(1:6, 2), item = rep(1:2, each = 6), y = rep(1:3, 4))
  set.seed(7)
  expect_lt(max(abs(cond_geweke(cond_model(poly_models$pcm, d), n_iter = 5000, n_forward = 8000)$z)), z_max)
})

test_that("GPCM and GRM: a grid that is too coarse is reported", {
  for (type in c("gpcm", "grm")) {
    k <- poly_case(type, N = 250, J = 8, seed = 8)
    r <- eight_run(cond_ecm(k$cm, prior = "ml", n_nodes = 4, adaptive = FALSE))
    # 4 fixed nodes: the printed log-likelihood differs from the true value by more than 1
    expect_gt(abs(tail(r$value$objective, 1) - k$f(k$pick(r$value$values))), 1)
    expect_false(r$value$converged)
    expect_match(r$warnings, "finer grid", all = FALSE)
  }
})

test_that("a category that nobody chose is reported", {
  for (type in c("gpcm", "grm")) {
    k <- poly_case(type, N = 150, J = 4, seed = 9)
    d <- k$data
    d$y[d$item == 2 & d$y == 3] <- 2L
    r <- eight_run(cond_ecm(cond_model(poly_models[[type]], d), prior = "ml"))
    expect_match(c(r$warnings, eight_run(cond_se(r$value))$warnings), "infinity", all = FALSE)
  }
})
