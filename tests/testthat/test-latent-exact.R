# For a latent variable that is normal given the other latent variables (speed), 3 nodes already give the exact integral;
# by default the grid follows each person

# Names of the standard errors of the item parameters in birtRcpp; of the other parameters, only those written in the same
# way on both sides are compared
birt_se <- function(ref, w, type, speed) {
  e <- ref$estimates
  kind <- sub("\\[.*", "", e$parameter)
  item <- c(a = "a", b = "b", lam = "lambda", s2 = "sigma2t", rho = "rho")
  out <- lapply(item, \(k) e$se[kind == k])
  if (type == "1pl") out$a <- NULL
  one <- \(k) e$se[e$parameter == k]
  if (w == "irt") out$b1 <- one("beta[x1]")
  if (w == "latreg") out <- c(out, list(b1 = one("beta_ability[x1]"), b2 = one("beta_speed[x1]")))
  if (w == "latent") out <- c(out, list(b2 = one("beta[x1]"), cc = one("b_ability"), v = one("var_speed")))
  if (w == "cross" && speed == "free") out$v <- one("var_speed")
  if (w %in% c("null", "latreg") && speed == "fixed") out$cc <- one("cor_ability_speed")
  out[lengths(out) > 0]
}

test_that("the default grid reaches the values and the standard errors of birtRcpp (ML)", {
  all <- birt_ref("ecm")
  for (k in list(c("irt", "2pl", "free"), c("null", "2pl", "free"), c("null", "2pl", "fixed"),
    c("latreg", "1pl", "fixed"), c("latent", "2pl", "free"), c("cross", "2pl", "free"))) {
    label <- paste(k, collapse = " ")
    ref <- all[[paste(k, collapse = "_")]]
    cm <- cond_model(birt_model(k[1], k[2], k[3]), birt_data(k[1]))
    fit <- cond_ecm(cm, prior = "ml", tol = 1e-10)
    expect_equal(fit$n_nodes, if (k[1] == "irt") c(theta = 15L) else c(theta = 15L, zeta = 3L), label = label)
    expect_lt(abs(as.numeric(logLik(fit)) - ref$logLik), 1e-4, label = label)
    v <- birt_values(ref, cm)
    expect_lt(max(abs(unlist(fit$values[names(v)]) - unlist(v))), 1e-3, label = label)
    se <- cond_se(fit)$se
    want <- birt_se(ref, k[1], k[2], k[3])
    expect_true(all(c("b", if (k[1] != "irt") c("lam", "s2")) %in% names(want)), label = label)
    for (p in names(want)) expect_lt(max(abs(se[[p]] / want[[p]] - 1)), 5e-3, label = paste(label, p))
  }
})

test_that("3 nodes for the speed equal 21, in the log-likelihood and the standard errors", {
  for (w in c("null", "cross")) {
    cm <- cond_model(birt_model(w), birt_data(w))
    few <- cond_ecm(cm, prior = "ml", n_nodes = c(theta = 21, zeta = 3), tol = 1e-10)
    ref <- fit_frame(few)
    many <- few
    # The same estimates, only with another number of nodes for speed
    setup <- ecm_setup(cm, cond_plan(cm), "ml", c(theta = 21, zeta = 21))
    setup$adaptive <- TRUE
    setup <- place_nodes(cm, setup, few$values)
    many$setup <- setup
    many$collapse <- NULL
    many$n_nodes <- setup$n_nodes
    fine <- fit_frame(many)
    expect_equal(sum(fine$unit_loglik(fine$v0)), as.numeric(logLik(few)), tolerance = 1e-8, label = w)
    expect_equal(sqrt(diag(solve(-fine$hessian()))), sqrt(diag(solve(-ref$hessian()))), tolerance = 1e-4, label = w)
  }
})

test_that("the speed is found to be exact, last in the grid, and can be switched off", {
  cm <- cond_model(birt_model("null"), birt_data("null"))
  fit <- cond_ecm(cm)
  expect_equal(fit$setup$exact_vars, "zeta")
  expect_output(print(fit), "zeta 3 \\(exact given theta\\)")
  off <- cond_ecm(cm, analytic = FALSE, n_nodes = 15)
  expect_length(off$setup$exact_vars, 0)
  expect_output(print(off), "zeta 15")
  expect_equal(utils::tail(off$objective, 1), utils::tail(fit$objective, 1), tolerance = 1e-6)
  # When speed enters the logit of the responses, it is no longer normal
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    lam ~ normal(3, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(0, 0.5, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + zeta[person] - b[item], observed = TRUE)
    lt ~ normal(lam[item] - zeta[person], 0.5, observed = TRUE)
  })
  cm <- cond_model(m, birt_data("null"))
  expect_length(ecm_setup(cm, cond_plan(cm), "map", 2, TRUE)$exact_vars, 0)
})

test_that("the answers of many items: 15 nodes per person where 41 fixed ones are not enough", {
  skip_on_cran()
  ref <- birt_ref("ecm")$long
  cm <- cond_model(birt_model("null"), birt_long(500, 100))
  fit <- cond_ecm(cm, prior = "ml")
  expect_true(fit$converged)
  expect_lt(abs(as.numeric(logLik(fit)) - ref$logLik), 1e-3)
  v <- birt_values(ref, cm)
  expect_lt(max(abs(unlist(fit$values[names(v)]) - unlist(v))), 1e-3)
})

test_that("the default grid gives the integral of a dense sum for steep and flat items", {
  at <- seq(-9, 9, length.out = 20001)
  w <- stats::dnorm(at) * (at[2] - at[1])
  for (case in list(c(1, 6), c(3, 15), c(1, 40))) {
    J <- case[2]
    N <- 100
    set.seed(J)
    a <- rep(case[1], J)
    b <- seq(-1.5, 1.5, length.out = J)
    th <- stats::rnorm(N)
    d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
    d$y <- stats::rbinom(N * J, 1, stats::plogis(a[d$item] * (th[d$person] - b[d$item])))
    fit <- cond_ecm(cond_model(model_2pl, d))
    v <- fit$values
    Y <- matrix(d$y, N)
    eta <- sapply(at, \(t) v$a * (t - v$b))
    L <- Y %*% stats::plogis(eta, log.p = TRUE) + (1 - Y) %*% stats::plogis(-eta, log.p = TRUE)
    expect_lt(abs(as.numeric(logLik(fit)) - ref_log_marginal(L, w)), 2e-3)
    expect_lte(fit$n_nodes[["theta"]], 63)
  }
})

test_that("the default number of nodes", {
  cm <- cond_model(model_2pl, sim_2pl(N = 100, J = 4))
  expect_equal(cond_ecm(cm)$n_nodes, c(theta = 15L))
  expect_equal(cond_ecm(cm, adaptive = FALSE)$n_nodes, c(theta = 61L))
})

test_that("answers that are nearly a step function fall back to the fixed grid", {
  # The ML slope runs off to infinity and the posterior does not look normal: the 15 adaptive points were off by more
  # than 100
  cm <- cond_model(model_2pl, sim_2pl(N = 80, J = 5, seed = 3))
  fit <- cond_ecm(cm, prior = "ml")
  fixed <- cond_ecm(cm, prior = "ml", adaptive = FALSE)
  expect_false(fit$adaptive)
  expect_equal(fit$n_nodes, fixed$n_nodes)
  expect_equal(utils::tail(fit$objective, 1), utils::tail(fixed$objective, 1), tolerance = 1e-6)
})

test_that("cond_check_grid() of a fit says how far a finer grid moves the estimates", {
  d <- sim_2pl(N = 200, J = 10, seed = 1)
  cm <- cond_model(model_2pl, d)
  good <- cond_check_grid(cond_ecm(cm))
  expect_equal(good$n_nodes, list(coarse = c(theta = 15L), fine = c(theta = 31L)))
  expect_lt(abs(good$gap), 1e-4)
  expect_lt(good$max_shift, 1e-4)
  expect_warning(fit <- cond_ecm(cm, n_nodes = 9, adaptive = FALSE), class = "jaba_coarse_grid")
  bad <- cond_check_grid(fit, n_nodes = 121)
  expect_equal(bad$gap, bad$loglik_fine - bad$loglik_coarse)
  expect_named(bad$shift, names(coef(fit)))
  # The predicted shift equals that of a real run on a fine grid (in units of standard errors)
  fine <- cond_ecm(cm, n_nodes = 121, adaptive = FALSE)
  u <- \(f) c(log(f$values$a), f$values$b)
  se <- cond_se(fine)
  move <- (u(fine) - u(fit)) / (c(se$se$a / fine$values$a, se$se$b))
  expect_lt(max(abs(move - bad$shift)), 0.02)
  expect_equal(cond_ecm(cm)$grid_gap, cond_ecm(cm)$grid_check$change)
  expect_error(cond_check_grid(list()), "needs a cond_ecm\\(\\) fit")
})

test_that("warnings have classes: not converged, a boundary, a coarse grid", {
  cm <- cond_model(birt_model("null"), birt_data("null"))
  expect_warning(f <- cond_ecm(cm, max_iter = 3), "larger `max_iter`", class = "jaba_not_converged")
  expect_false(f$converged)
  # An item that everybody got right: the ML difficulty is minus infinity
  rasch <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d <- sim_2pl(N = 100, J = 5, seed = 1)
  d$y[d$item == 2] <- 1
  expect_warning(cond_ecm(cond_model(rasch, d), prior = "ml"), "b\\[2\\]", class = "jaba_boundary")
  expect_no_warning(cond_ecm(cond_model(rasch, d)))
  # The declared range stops the slope
  m <- jaba.graph::jaba_model({
    a ~ uniform(0.8, 1.2, dim = J)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  expect_warning(f <- cond_ecm(cond_model(m, sim_2pl(N = 300, J = 5, seed = 1))), "a\\[1\\]", class = "jaba_boundary")
  expect_equal(f$values$a[1], 1.2, tolerance = 1e-5)
})

test_that("intercepts and residual variances start from the data", {
  d <- birt_data("null")
  cm <- cond_model(birt_model("null"), d)
  s <- cond_start(cm)
  expect_equal(s$lam, as.vector(tapply(d$lt, d$item, mean)), tolerance = 0.01)
  expect_equal(s$a, cm$values$a)
  # The same for data far from 0: the grid need not follow all the way
  d$lt <- d$lt + 500
  m <- birt_model("null")
  far <- cond_ecm(cond_model(m, d), prior = "ml")
  near <- cond_ecm(cm, prior = "ml")
  expect_equal(far$values$lam, near$values$lam + 500, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(far)), as.numeric(logLik(near)), tolerance = 1e-6)
  expect_lt(nrow(far$phases), 10)
})
