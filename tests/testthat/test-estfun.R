# Scores of each person, bread and sandwich standard errors: against the saved values of birtRcpp, computation by
# hand, glm

birt_fit <- function(w, tol = 1e-10) {
  cm <- cond_model(birt_model(w), birt_data(w))
  ref <- birt_ref("ecm")[[paste0(w, "_2pl_free")]]
  init <- cm$values
  v <- birt_values(ref, cm)
  init[names(v)] <- v
  cond_ecm(cm, prior = "ml", n_nodes = if (w == "irt") 41 else c(theta = 21, zeta = 3), tol = tol, init = init)
}

test_that("scores, bread and sandwich equal those of birtRcpp", {
  skip_if_not_installed("sandwich")
  ref <- birt_ref("tests")
  for (w in c("irt", "null", "latreg", "latent", "cross")) {
    fit <- birt_fit(w)
    S <- sandwich::estfun(fit)
    expect_equal(dim(S), c(200, length(ref$parameters[[w]])), label = w)
    expect_lt(max(abs(S - ref$estfun[[w]])), 1e-3, label = w)
    expect_lt(max(abs(colSums(S))), 1e-3, label = w)
    B <- sandwich::bread(fit)
    expect_identical(colnames(B), colnames(S))
    expect_lt(max(abs(diag(B) / diag(ref$bread[[w]]) - 1)), 1e-3, label = w)
    expect_lt(max(abs(sqrt(diag(sandwich::sandwich(fit))) / ref$sandwich_se[[w]] - 1)), 1e-3, label = w)
    own <- cond_se(fit, method = "sandwich")
    expect_equal(own$method, "sandwich")
    expect_lt(max(abs(sqrt(diag(own$vcov_free)) / ref$sandwich_se[[w]] - 1)), 1e-3, label = w)
    # Standard errors of birtRcpp from the observed information, original scale
    r <- birt_ref("ecm")[[paste0(w, "_2pl_free")]]$estimates
    se <- cond_se(fit)$se
    expect_lt(max(abs(c(se$a, se$b) / r$se[seq_len(12)] - 1)), 0.005, label = w)
  }
})

test_that("a score is the derivative of one person's log-likelihood", {
  d <- sim_2pl(N = 70, J = 4, seed = 2)
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml", n_nodes = 61, tol = 1e-10)
  S <- estfun.jaba_cond_ecm(fit)
  expect_equal(colnames(S), names(coef(fit)))
  # By hand: the score is the posterior mean of (y - p) times d eta / d parameter, with log for a
  # The reference uses a very dense equally spaced grid: with a up to 3.75, 61 fixed Gauss-Hermite nodes alone are off
  # by 3e-4
  x <- seq(-12, 12, length.out = 5001)
  gh <- list(x = x, w = stats::dnorm(x))
  Y <- matrix(d$y, d$N, d$J)
  a <- fit$values$a
  b <- fit$values$b
  by_hand <- t(vapply(seq_len(d$N), \(i) {
    P <- vapply(seq_len(d$J), \(j) stats::plogis(a[j] * (gh$x - b[j])), gh$x)
    L <- apply(vapply(seq_len(d$J), \(j) stats::dbinom(Y[i, j], 1, P[, j]), gh$x), 1, prod)
    w <- gh$w * L / sum(gh$w * L)
    r <- sweep(-P, 2, Y[i, ], "+")
    c(colSums(w * r * outer(gh$x, b, "-")) * a, -colSums(w * r) * a)
  }, numeric(8)))
  expect_lt(max(abs(S - by_hand)), 1e-6)
})

test_that("a regression without latent variables: scores of glm(), and a Huber-White covariance", {
  skip_if_not_installed("sandwich")
  set.seed(4)
  x <- rnorm(120)
  y <- rbinom(120, 1, plogis(0.3 + 0.8 * x))
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    y ~ bernoulli(logit = b0 + b1 * x, observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, list(x = x, y = y)), prior = "ml", tol = 1e-12)
  g <- glm(y ~ x, binomial, control = list(epsilon = 1e-14))
  expect_equal(unname(estfun.jaba_cond_ecm(fit)), unname(sandwich::estfun(g)), tolerance = 1e-5)
  expect_equal(unname(cond_se(fit, "sandwich")$vcov), unname(sandwich::sandwich(g)), tolerance = 1e-4)
  expect_equal(unname(vcov(fit)), unname(vcov(g)), tolerance = 1e-4)
  expect_equal(cond_se(fit, "xpd")$se_vector, sqrt(diag(solve(crossprod(sandwich::estfun(g))))), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("parameters that the likelihood does not read have no column", {
  skip_if_not_installed("sandwich")
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    b ~ normal(mu, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, sim_2pl(N = 80, J = 4)), prior = "ml")
  S <- sandwich::estfun(fit)
  expect_equal(colnames(S), sprintf("b[%d]", 1:4))
  expect_equal(ncol(S), attr(logLik(fit), "df"))
  expect_true(all(is.finite(sandwich::sandwich(fit))))
})

test_that("scores refuse a posterior mode, a fit that did not converge and kinks, and say what to run", {
  d <- sim_2pl(N = 60, J = 4)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm)
  expect_error(estfun.jaba_cond_ecm(fit), "posterior mode.*fit\\(g, ecm\\(\"ml\", init = f\\)\\)")
  # What the message tells the user to do really works
  fit_ml <- cond_ecm(fit$cm, prior = "ml", init = fit$values)
  expect_equal(dim(estfun.jaba_cond_ecm(fit_ml)), c(60, 8))
  short <- suppressWarnings(cond_ecm(cm, prior = "ml", max_iter = 2))
  expect_error(bread.jaba_cond_ecm(short), "converged.*max_iter")
  g <- cond_gibbs(cm, n_iter = 5, n_burn = 5)
  expect_error(estfun.jaba_cond_ecm(g), "not posterior draws")
  q <- jaba.graph::jaba_model({
    m ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ asymmetric_laplace(m, s, 0.25, observed = TRUE)
  })
  set.seed(1)
  fq <- suppressWarnings(cond_ecm(cond_model(q, list(y = rnorm(40))), prior = "ml"))
  fq$converged <- TRUE
  expect_error(estfun.jaba_cond_ecm(fq), "kinks")
  expect_warning(s <- cond_se(fq), "kinks.*gibbs")
  expect_true(all(is.na(s$se_vector)))
})
