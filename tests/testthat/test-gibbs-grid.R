# cond_gibbs(collapse = TRUE): ability is eliminated on a grid, persons with the same posterior are merged, and the
# parameters are drawn from the marginal posterior

test_that("the merged sampler returns parameters and person summaries", {
  d <- sim_poly(N = 300, J = 4, K = 3, type = "pcm")
  cm <- cond_model(model_pcm, d)
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 60, n_burn = 60, collapse = TRUE)
  expect_equal(nrow(g$draws), 60)
  expect_false(any(grepl("^theta", colnames(g$draws))))
  # All items share one slope: one class is one total score
  expect_equal(g$n_patterns, length(unique(rowSums(d$wide))))
  expect_length(g$eap, d$N)
  expect_true(all(g$psd > 0))
  expect_gt(g$accept, 0.2)
  # Persons with the same total score have the same summary, and the higher the total score, the higher the ability
  score <- rowSums(d$wide)
  expect_true(all(tapply(g$eap, score, \(x) diff(range(x))) == 0))
  expect_gt(stats::cor(g$eap, score), 0.95)
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE, monitor = "theta"), "only the parameters")
  expect_error(suppressWarnings(cond_gibbs(cond_model(model_lca, sim_lca()), n_iter = 5, n_burn = 5, collapse = TRUE)),
    "collapse = TRUE needs")
})

test_that("the curvature from Louis's identity equals the differenced gradient", {
  for (case in list(list(model_2pl, sim_2pl(N = 300, J = 4, seed = 5)), list(model_pcm, sim_poly(N = 300, J = 4, K = 3, type = "pcm")))) {
    fit <- cond_ecm(cond_model(case[[1]], case[[2]]), prior = "map")
    setup <- fit$collapse$setup %||% fit$setup
    # The formula of Louis is for nodes that do not move: they stay where they were at the end of the fit
    setup$adaptive <- FALSE
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$values
    m <- marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
    fast <- marginal_hessian_louis(m, m$u0)
    expect_false(is.null(fast))
    dense <- marginal_hessian_dense(m, m$u0)
    expect_lt(max(abs(fast - dense)) / max(abs(dense)), 1e-3)
  }
})

test_that("two-dimensional variables and covariance blocks are sampled; eap has one column per dimension", {
  d <- sim_cfa(N = 150)
  d$mk <- c(1, 0, 0, 1, 0, 0)
  set.seed(3)
  g <- suppressWarnings(cond_gibbs(cond_model(model_cfa_q, d), n_iter = 300, n_burn = 100, collapse = TRUE, n_nodes = 5))
  expect_equal(dim(g$eap), c(150L, 2L))
  expect_gt(g$accept, 0.2)
  expect_equal(g$curvature, "dense")
  expect_gt(stats::cor(g$eap[, 1], d$eta_true[, 1]), 0.8)
})

test_that("the log Jacobian of the covariance and simplex transforms matches numerical determinants", {
  b <- list(update = "invwishart", dim = 3L)
  u <- c(0.2, -0.3, 0.5, -0.1, 0.4, 0.3)
  low <- which(lower.tri(diag(3), diag = TRUE))
  J <- vapply(seq_along(u), \(j) {
    e <- replace(numeric(6), j, 1e-6)
    (chol_from_free(u + e, 3)[low] - chol_from_free(u - e, 3)[low]) / 2e-6
  }, numeric(6))
  expect_equal(block_log_jacobian(b, u), log(abs(det(J))), tolerance = 1e-6)
  bd <- list(update = "dirichlet", n_elem = 4L)
  ud <- c(0.3, -0.6, 0.1)
  Jd <- vapply(seq_along(ud), \(j) {
    e <- replace(numeric(3), j, 1e-6)
    (block_from_free(bd, ud + e)[1:3] - block_from_free(bd, ud - e)[1:3]) / 2e-6
  }, numeric(3))
  expect_equal(block_log_jacobian(bd, ud), log(abs(det(Jd))), tolerance = 1e-6)
})

test_that("the gradient from the EM identity is the gradient of the marginal posterior", {
  d <- sim_2pl(N = 300, J = 4, seed = 5)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map")
  setup <- fit$collapse$setup %||% fit$setup
  ccm <- fit$collapse$cm %||% fit$cm
  plan <- fit$collapse$plan %||% fit$plan
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(ccm, setup, plan[setup$params], fit$values)
  set.seed(1)
  u <- m$u0 + stats::rnorm(m$p, 0, 0.1)
  numeric_grad <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, 1e-5)
    (m$lp(u + e)$value - m$lp(u - e)$value) / 2e-5
  }, numeric(1))
  expect_equal(m$grad(u), numeric_grad, tolerance = 1e-5)
  # At the mode the gradient is 0 and the curvature is positive definite
  lap <- marginal_laplace(m)
  expect_lt(max(abs(m$grad(lap$mode)) * sqrt(diag(lap$cov))), 1e-3)
  expect_true(all(eigen(lap$cov, symmetric = TRUE)$values > 0))
})

test_that("the merged sampler and the sampler with one theta per person agree", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  agree <- function(model, d, vars) {
    cm <- cond_model(model, d)
    set.seed(1)
    a <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, collapse = TRUE)
    set.seed(2)
    b <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, monitor = vars)
    keep <- apply(a$draws, 2, stats::sd) > 0
    A <- a$draws[, keep]
    B <- b$draws[, colnames(A)]
    z <- (colMeans(A) - colMeans(B)) / sqrt(apply(A, 2, batch_mcse)^2 + apply(B, 2, batch_mcse)^2)
    expect_lt(max(abs(z)), z_max)
    # Compares the width of the middle 90%: the difficulty of an item with a slope near 0 has a very long tail, and with 5000
    # draws even a difference of thirty percent in the standard deviation is only sampling error
    width <- \(x) diff(stats::quantile(x, c(0.05, 0.95)))
    ratio <- apply(A, 2, width) / apply(B, 2, width)
    expect_gt(min(ratio), 0.8)
    expect_lt(max(ratio), 1.25)
  }
  agree(model_pcm, sim_poly(N = 800, J = 5, K = 3, type = "pcm"), setdiff(cond_model(model_pcm, sim_poly(N = 50, J = 5, K = 3, type = "pcm"))$est_vars, "theta"))
  agree(model_2pl, sim_2pl(N = 500, J = 5, seed = 3), c("a", "b"))
})

test_that("the proposal weights give the log marginal likelihood (against a direct integral)", {
  # One item with two categories: a slope and a step, two free parameters, so direct integration over the plane is possible
  d <- sim_poly(N = 300, J = 1, K = 2, type = "pcm")
  cm <- cond_model(model_pcm, d)
  set.seed(4)
  g <- cond_gibbs(cm, n_iter = 100, n_burn = 100, collapse = TRUE, n_weights = 3000)
  expect_named(g$proposal, c("n", "ess", "log_evidence", "mcse"))
  fit <- g$start
  setup <- fit$collapse$setup %||% fit$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
  expect_equal(m$p, 2)
  lap <- marginal_laplace(m)
  z <- seq(-8, 8, length.out = 81)
  grid <- as.matrix(expand.grid(z, z))
  lw <- apply(grid, 1, \(zz) m$lp(lap$mode + as.numeric(crossprod(lap$R, zz)))$value)
  lw[!is.finite(lw)] <- -Inf
  direct <- max(lw) + log(sum(exp(lw - max(lw))) * (z[2] - z[1])^2) + sum(log(diag(lap$R)))
  expect_lt(abs(g$proposal$log_evidence - direct), max(4 * g$proposal$mcse, 0.02))
  # n_weights = 0 computes nothing and does not touch the draws
  set.seed(4)
  g0 <- cond_gibbs(cm, n_iter = 100, n_burn = 100, collapse = TRUE, n_weights = 0)
  expect_null(g0$proposal)
  expect_identical(g0$draws, g$draws)
})

test_that("cond_check_grid() sees a grid that is too coarse and passes the default one", {
  d <- sim_2pl(N = 2000, J = 8)
  cm <- cond_model(model_2pl, d)
  set.seed(2)
  coarse <- cond_gibbs(cm, n_iter = 300, n_burn = 200, collapse = TRUE, n_nodes = 5, n_weights = 0)
  set.seed(2)
  fine <- cond_gibbs(cm, n_iter = 300, n_burn = 200, collapse = TRUE, n_weights = 0)
  ck5 <- cond_check_grid(coarse, n_nodes = 41)
  ck21 <- cond_check_grid(fine)
  expect_equal(unname(ck21$n_nodes), c(61, 123))
  expect_equal(ck5$n_draws, 200)
  expect_length(ck5$shift, ncol(coarse$draws))
  expect_gt(ck21$ess, 0.999)
  expect_lt(ck21$max_shift, 0.01)
  expect_lt(ck5$ess, 0.95)
  expect_gt(ck5$sd_log_weight, 20 * ck21$sd_log_weight)
  expect_error(cond_check_grid(cond_gibbs(cm, n_iter = 5, n_burn = 5)), "collapse = TRUE")
})

test_that("the marginal sampler mixes three moves and reports them", {
  cm <- cond_model(model_2pl, sim_2pl(N = 80, J = 4))
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  expect_named(g$moves, c("independent", "random_walk", "augmentation", "slice", "hamiltonian"))
  expect_equal(g$moves[["slice"]], 0)
  expect_equal(sum(g$moves), 1)
  expect_true(all(g$moves[c("independent", "random_walk", "augmentation")] > 0))
  expect_true(g$adapted)
  expect_false(anyNA(g$draws))
  # The same seed gives the same result
  set.seed(1)
  again <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  expect_identical(again$draws, g$draws)
  # When there are MH blocks in the sweep, their acceptance rates are reported
  cm2 <- cond_model(model_gpcm, sim_poly(N = 120, J = 4, K = 3, type = "gpcm"))
  set.seed(2)
  g2 <- cond_gibbs(cm2, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0)
  expect_gt(g2$moves[["augmentation"]], 0)
  expect_true(all(g2$accept_da > 0 & g2$accept_da < 1))
  # A very short burn-in also runs (the proposal is not changed and the proportions are not tuned)
  set.seed(3)
  short <- cond_gibbs(cm, collapse = TRUE, n_iter = 20, n_burn = 1, n_weights = 0)
  expect_false(short$adapted)
  expect_false(anyNA(short$draws))
  set.seed(3)
  none <- cond_gibbs(cm, collapse = TRUE, n_iter = 20, n_burn = 0, n_weights = 0)
  expect_false(anyNA(none$draws))
  # Keeping no draws is not an error either
  empty <- cond_gibbs(cm, collapse = TRUE, n_iter = 0, n_burn = 10, n_weights = 0)
  expect_equal(nrow(empty$draws), 0)
  expect_null(empty$eap)
  # The user's settings for random numbers do not affect the result (the sweep always uses the parallel random streams)
  old <- options(jaba.rng = "r")
  set.seed(1)
  other <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  options(old)
  expect_identical(other$draws, g$draws)
  # Switch for the tests: 0 and 0L both turn off the sweep
  for (off in list(0, 0L)) {
    old <- options(jaba.collapse_da = off)
    set.seed(1)
    no_da <- cond_gibbs(cm, collapse = TRUE, n_iter = 30, n_burn = 30, n_weights = 0)
    options(old)
    expect_equal(no_da$moves[["augmentation"]], 0)
    expect_null(no_da$accept_da)
  }
})

# Start and sweep, tested directly on the internal parts
grid_parts <- function(cm) {
  old <- options(jaba.rng = "stream")
  on.exit(options(old))
  plan <- cond_plan(cm)
  st <- jaba.rcpp:::grid_start(cm, plan)
  cur <- st$m$lp(st$lap$mode)
  da <- jaba.rcpp:::grid_da(cm, plan, st$start, st$setup, st$m, cur, st$lap)
  list(m = st$m, lap = st$lap, cur = cur, da = da, values = st$m$values_at(st$lap$mode))
}

test_that("a start at a saddle point is left, towards the mirror mode with the larger parameters", {
  # The NRM slopes start at 0: the sign is symmetric, ECM stops at the saddle point, and the negative Hessian there is not
  # positive definite
  d <- sim_poly(N = 400, J = 3, K = 3, type = "gpcm")
  d$zero <- matrix(c(0, NA, NA), 3, 3, byrow = TRUE)
  cm <- cond_model(model_nrm, d)
  set.seed(1)
  # Only the warning that the chain mixes slowly (600 draws are too few), no warning about the start
  said <- capture_warnings(g <- cond_gibbs(cm, collapse = TRUE, n_iter = 600, n_burn = 600, n_weights = 0))
  expect_match(said, "collapse = TRUE move badly.*effective draws out of 600")
  expect_length(said, 1)
  expect_gt(g$accept, 0.1)
  # The two mirrored modes are equally high, and the one with positive slopes is always taken: the ability estimates go in
  # the same direction as the total score
  slopes <- colMeans(g$draws)[sprintf("sl[%d,%d]", rep(1:3, 2), rep(2:3, each = 3))]
  expect_true(all(slopes > 0.3))
  expect_gt(cor(as.numeric(g$eap), as.numeric(tapply(d$y, d$person, sum))), 0.9)
  # The user can give the start, also for only some of the variables; elements fixed by fix() cannot be changed
  init <- cm$values
  init$sl[, -1] <- -matrix(c(0.7, 1.4), 3, 2, byrow = TRUE)
  init$sl[, 1] <- 1
  set.seed(1)
  h <- cond_gibbs(cm, collapse = TRUE, n_iter = 50, n_burn = 50, n_weights = 0, init = list(sl = init$sl))
  expect_lt(mean(h$draws[, "sl[3,3]"]), 0)
  expect_true(all(h$draws[, sprintf("sl[%d,1]", 1:3)] == 0))
  expect_error(cond_gibbs(cm, collapse = TRUE, n_iter = 5, n_burn = 5, init = list(sl = 1:2)), "init\\$sl")
  expect_error(cond_gibbs(cm, collapse = TRUE, n_iter = 5, n_burn = 5, init = list(nothing = 1)), "named list")
})

test_that("a parameter that the ECM fit puts on its bound is sampled, and slopes near 0 do not break the mode search", {
  # One reverse-scored item: the ECM value of its slope is at the lower bound 0, minus infinity on the free scale. It must
  # not be taken as fixed
  d <- sim_2pl(N = 300, J = 6, seed = 3)
  d$y[d$item == 1] <- 1L - d$y[d$item == 1]
  cm <- cond_model(model_2pl, d)
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 1500, n_burn = 1000, n_weights = 0)
  expect_lt(g$start$values$a[1], 1e-8)
  expect_equal(g$n_free, 12)
  expect_true(all(apply(g$draws, 2, sd) > 0))
  expect_gt(mean(g$draws[, "a[1]"]), 0.01)
  expect_lt(mean(g$draws[, "a[1]"]), 0.3)
  # Three items are pure noise: the slopes are very small, and at the ECM point the gradient is 1 and the curvature close to
  # 0 on the free scale, so a Newton step without damping would fly away
  d <- sim_2pl(N = 400, J = 8, seed = 3)
  set.seed(3)
  for (j in 1:3) d$y[d$item == j] <- rbinom(400, 1, 0.5)
  parts <- grid_parts(cond_model(model_2pl, d))
  expect_null(parts$lap$downhill)
  expect_true(all(is.finite(parts$lap$mode)))
  expect_lt(max(abs(parts$m$grad(parts$lap$mode))), 0.05)
  expect_lt(max(sqrt(diag(parts$lap$cov))), 5)
})

test_that("slopes that a Metropolis block leaves at 1e-100 count as on the bound; odd curvatures do not break the search", {
  # The slopes of the GRM are an MH block. The slope of the reversed item does not become exactly 0 but stops at a very
  # small number (below -100 on the free scale)
  d <- sim_poly(N = 250, J = 5, K = 4, type = "grm", seed = 22)
  d$y[d$item == 1] <- 5L - d$y[d$item == 1]
  parts <- grid_parts(cond_model(model_grm, d))
  # The Newton steps of ECM have an upper limit, so it stops at about 1e-21: not always small enough to count as at the
  # bound, but the mode must be found
  expect_lte(parts$m$n_edge, 1)
  expect_true(parts$lap$converged)
  expect_lt(max(abs(parts$m$grad(parts$lap$mode)) * sqrt(diag(parts$lap$cov))), 0.1)
  expect_lt(max(sqrt(diag(parts$lap$cov))), 5)
  # Only one parameter, and the start is the saddle point of the mirror: no eigenvalue of the negative Hessian is positive
  one <- jaba.graph::jaba_model({
    s ~ normal(0, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = s * theta[person], observed = TRUE)
  })
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cond_model(one, sim_2pl(N = 200, J = 5)[c("y", "person", "N")]), collapse = TRUE,
    n_iter = 200, n_burn = 200, n_weights = 0))
  expect_gt(mean(g$draws), 0.5)
})

# Rasch with an estimated standard deviation of ability
model_ri <- jaba.graph::jaba_model({
  sg ~ normal(0, 1, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, sg, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
test_that("a grid that depends on the parameters is placed again for every set of values", {
  # The standard deviation of ability is estimated: the grid of each person is placed at that person's own conditional mode.
  # If it were placed only once, at the ECM solution, the target would be wrong when the standard deviation moves far away.
  # The reference is direct integration on standardized nodes (the nodes are sg * z and move with sg)
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N, 0, 0.3)[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J)
  cm <- cond_model(model_ri, d)
  parts <- grid_parts(cm)
  expect_true(parts$m$adaptive)
  expect_null(parts$da)
  Y <- matrix(d$y, N, J)
  z <- seq(-7, 7, length.out = 141)
  w <- dnorm(z) / sum(dnorm(z))
  direct <- function(log_sg, b) {
    eta <- outer(exp(log_sg) * z, b, "-")
    ll <- Y %*% t(plogis(eta, log.p = TRUE)) + (1 - Y) %*% t(plogis(-eta, log.p = TRUE))
    top <- apply(ll, 1, max)
    sum(top + log(exp(ll - top) %*% w)) - exp(2 * log_sg) / 2 + log_sg + sum(dnorm(b, 0, 1.5, log = TRUE))
  }
  at <- parts$m$index
  gap <- vapply(c(0, -0.5, -1, -2, -3, -4), \(log_sg) {
    u <- parts$m$u0
    u[at$sg] <- log_sg
    parts$m$lp(u)$value - direct(log_sg, u[at$b])
  }, numeric(1))
  # They differ only by a constant (the constant of the half-normal prior)
  expect_lt(diff(range(gap)), 0.01)
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0)
  expect_equal(g$moves[["augmentation"]], 0)
  expect_gt(g$moves[["slice"]], 0.05)
  expect_equal(dim(as.matrix(g$eap)), c(N, 1))
  # The grid depends only on the parameters: after going through other points and computing gradients, the value,
  # weights and nodes at the same point are exactly the same
  u <- parts$m$u0
  u[at$sg] <- -1
  first <- parts$m$lp(u)
  for (k in 1:5) parts$m$lp(u + 0.3 * k)
  parts$m$grad(parts$m$u0)
  again <- parts$m$lp(u)
  expect_identical(again$value, first$value)
  expect_identical(again$setup$node_array, first$setup$node_array)
  # Slice sampling: it stays on the same coordinate, and the marginal posterior at the new position is the one computed at
  # that point
  set.seed(5)
  cur <- parts$m$lp(parts$m$u0)
  moved <- grid_slice(parts$m, parts$m$u0, cur, at$sg, rep(0.5, parts$m$p))
  expect_identical(moved$u[-at$sg], parts$m$u0[-at$sg])
  expect_false(moved$u[at$sg] == parts$m$u0[at$sg])
  expect_identical(moved$state$value, parts$m$lp(moved$u)$value)
  # cond_check_grid() shows when the grid is too coarse
  set.seed(1)
  coarse <- cond_gibbs(cm, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0, n_nodes = 3)
  expect_lt(cond_check_grid(coarse)$ess, cond_check_grid(g)$ess)
})

test_that("a parameter far from its bound is not taken to be on it (a variance of 1e14)", {
  model_big <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    m0 ~ normal(0, 10)
    s2 ~ inv_gamma(2, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    x ~ normal(m0 * sc + L * theta[person], sqrt(s2), observed = TRUE)
  })
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  th <- rnorm(N)
  sc <- 1e7
  d <- list(y = rbinom(N * J, 1, plogis(th[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J,
    x = sc * (0.3 + 0.5 * th[person] + rnorm(N * J)), sc = sc, L = 0.5 * sc)
  parts <- grid_parts(cond_model(model_big, d))
  expect_equal(parts$m$n_edge, 0)
  expect_true(parts$lap$converged)
  expect_gt(parts$values$s2, 1e13)
})

test_that("a hierarchical scale that the ECM fit sends to 0: restart from other values, or stop", {
  model_h <- jaba.graph::jaba_model({
    sg ~ normal(0, 1, lower = 0)
    b ~ normal(0, sg, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  data_h <- function(sd_b) {
    set.seed(8)
    N <- 300
    J <- 8
    person <- rep(1:N, J)
    item <- rep(1:J, each = N)
    b <- rnorm(J, 0, sd_b)
    list(y = rbinom(N * J, 1, plogis(rnorm(N)[person] - b[item])), person = person, item = item, N = N, J = J)
  }
  # When b starts at 0, one CM step takes sg to 0, a singular point of the joint density. Running again from perturbed
  # starting values finds the interior mode
  cm <- cond_model(model_h, data_h(1))
  expect_warning(zero <- cond_ecm(cm, prior = "map", init = cm$values), "the SD of `b` went to 0", fixed = TRUE)
  expect_lt(zero$values$sg, 1e-8)
  expect_false(zero$converged)
  # The default starting values come from the data (cond_start()) and lead directly to the interior mode
  expect_gt(cond_ecm(cm, prior = "map")$values$sg, 0.2)
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0))
  expect_gt(g$start$values$sg, 0.2)
  expect_gt(mean(g$draws[, "sg"]), 0.3)
  # When the items differ little, there is no interior mode to start from: it stops, and does not return a chain that is
  # stuck near 0
  set.seed(1)
  expect_error(cond_gibbs(cond_model(model_h, data_h(0.3)), collapse = TRUE, n_iter = 50, n_burn = 50), "collapse = FALSE")
})

test_that("the sweep starts its Metropolis steps from the normal approximation and reports acceptance after the burn-in", {
  # With much merging the sweep has only a small share, and the burn-in can tune only a few times. The step sizes start from
  # the conditional standard deviations of the normal approximation
  cm <- cond_model(model_gpcm, sim_poly(N = 1500, J = 4, K = 3, type = "gpcm"))
  parts <- grid_parts(cm)
  csd <- 1 / sqrt(diag(solve(parts$lap$cov)))
  for (v in c("a", "d")) expect_equal(as.numeric(parts$da$state$step[[v]]), as.numeric(1.5 * csd[parts$m$index[[v]]]))
  # The counters go back to zero
  old <- options(jaba.rng = "stream")
  state <- parts$da$state
  state$it <- 1
  set.seed(2)
  state <- parts$da$sweep(state, parts$values, parts$cur$weights)
  options(old)
  expect_gt(sum(unlist(state$tries[c("a", "d")])), 0)
  expect_equal(sum(unlist(parts$da$reset(state)$tries)), 0)
  set.seed(6)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 1500, n_burn = 800, n_weights = 0)
  expect_lt(g$moves[["augmentation"]], 0.15)
  expect_true(all(g$accept_da > 0.25 & g$accept_da < 0.7))
  # The counters go back to zero at the end of the burn-in: with no draws after it, the acceptance rate is 0 out of 0
  set.seed(6)
  none <- cond_gibbs(cm, collapse = TRUE, n_iter = 0, n_burn = 400, n_weights = 0)
  expect_true(all(none$accept_da == 0))
})

test_that("the sweep draws the lasso scale variable again: what an earlier sweep left does not matter", {
  # Two blocks that pull on each other (theta - b - dl). Other moves change the parameters in between, so the target
  # would be wrong if the scale variables of the last sweep were used again
  model_conf <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    dl ~ double_exponential(0, s, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] - dl[item], observed = TRUE)
  })
  set.seed(11)
  N <- 40
  J <- 3
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N)[person] - c(2, -2, 2.5)[item])), person = person, item = item, N = N, J = J, s = 1)
  parts <- grid_parts(cond_model(model_conf, d))
  expect_false(is.null(parts$da))
  old <- options(jaba.rng = "stream")
  sweep_from <- function(tau2) {
    state <- parts$da$state
    state$it <- 1
    state$lasso_tau2 <- list(dl = rep(tau2, J))
    set.seed(4)
    parts$da$sweep(state, parts$values, parts$cur$weights)$values[c("b", "dl")]
  }
  small <- sweep_from(1e-6)
  large <- sweep_from(1e6)
  options(old)
  expect_identical(small, large)
  expect_true(all(small$dl != parts$values$dl))
})

# Effective sample size by batch means
batch_ess <- function(x) {
  n <- length(x)
  if (stats::var(x) == 0) return(0)
  nb <- floor(sqrt(n))
  len <- n %/% nb
  bm <- colMeans(matrix(x[seq_len(nb * len)], len, nb))
  min(n, n * stats::var(x) / (len * stats::var(bm)))
}

test_that("the three moves have the same target: the sampler agrees with the sweep-only and the no-sweep chains, tails included", {
  # The posterior of these data has the shape of a funnel: where the slope is small, the range of the difficulty is 2 to 3
  # times wider. Proposals with a fixed scale do not move in the tail
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"))
  d <- sim_2pl(N = 200, J = 5)
  cm <- cond_model(model_2pl, d)
  run <- function(da, seed, n_iter) {
    old <- options(jaba.collapse_da = da)
    on.exit(options(old))
    set.seed(seed)
    cond_gibbs(cm, collapse = TRUE, n_iter = n_iter, n_burn = 3000, n_weights = 0)
  }
  # Only data augmentation on the grid: the same target distribution as the marginal sampler, used as the reference
  ref <- run(1, 11, 40000)
  fit <- run(NULL, 1, 40000)
  off <- run(0, 2, 40000)
  expect_equal(ref$moves[["augmentation"]], 1)
  expect_equal(off$moves[["augmentation"]], 0)
  expect_gt(fit$moves[["augmentation"]], 0.1)
  sd_ref <- apply(ref$draws, 2, sd)
  expect_lt(max(abs(log(apply(fit$draws, 2, sd) / sd_ref))), 0.1)
  expect_lt(max(abs(colMeans(fit$draws) - colMeans(ref$draws)) / sd_ref), 0.1)
  # The chain without the sweep has the same target but mixes badly on these data, so the limits are wider
  expect_lt(max(abs(log(apply(off$draws, 2, sd) / sd_ref))), 0.35)
  expect_lt(max(abs(colMeans(off$draws) - colMeans(ref$draws)) / sd_ref), 0.2)
  # Tails: the proportions outside the 5% and 95% quantiles of the reference chain, and the effective sample size of these
  # two indicators (the idea of the tail-ESS of Vehtari et al. 2021)
  lo <- apply(ref$draws, 2, quantile, 0.05)
  hi <- apply(ref$draws, 2, quantile, 0.95)
  below <- sweep(fit$draws, 2, lo, "<")
  above <- sweep(fit$draws, 2, hi, ">")
  expect_true(all(abs(colMeans(below) - 0.05) < 0.015))
  expect_true(all(abs(colMeans(above) - 0.05) < 0.015))
  tail_ess <- pmin(apply(below, 2, batch_ess), apply(above, 2, batch_ess))
  expect_gt(min(tail_ess), 1000)
  # The chain without data augmentation has a smaller effective sample size in the tails
  tail_off <- pmin(apply(sweep(off$draws, 2, lo, "<"), 2, batch_ess), apply(sweep(off$draws, 2, hi, ">"), 2, batch_ess))
  expect_gt(median(tail_ess), median(tail_off))
  # It also agrees with the ordinary Gibbs sampler that draws continuous abilities (the targets differ by the grid error,
  # very small with 21 nodes)
  set.seed(13)
  gibbs <- cond_gibbs(cm, n_iter = 20000, n_burn = 2000)
  cn <- colnames(fit$draws)
  expect_lt(max(abs(log(apply(fit$draws, 2, sd) / apply(gibbs$draws[, cn], 2, sd)))), 0.15)
  expect_lt(max(abs(colMeans(fit$draws) - colMeans(gibbs$draws[, cn])) / apply(gibbs$draws[, cn], 2, sd)), 0.1)
})

test_that("a sampled scale of the quadrature variable: tail near 0 and eap agree with references", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"))
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N, 0, 0.3)[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J)
  cm <- cond_model(model_ri, d)
  # Reference: direct integration on standardized nodes (the nodes are sg x z), with a random walk on top of it
  Y <- matrix(d$y, N, J)
  z <- seq(-7, 7, length.out = 141)
  w <- dnorm(z) / sum(dnorm(z))
  direct <- function(u) {
    eta <- outer(exp(u[1]) * z, u[-1], "-")
    ll <- Y %*% t(plogis(eta, log.p = TRUE)) + (1 - Y) %*% t(plogis(-eta, log.p = TRUE))
    top <- apply(ll, 1, max)
    sum(top + log(exp(ll - top) %*% w)) - exp(2 * u[1]) / 2 + u[1] + sum(dnorm(u[-1], 0, 1.5, log = TRUE))
  }
  set.seed(901)
  n <- 150000
  ref <- numeric(n)
  u <- c(-1, rep(0, J))
  cur <- direct(u)
  step <- c(0.8, rep(0.15, J))
  for (t in seq_len(n)) {
    new <- u + step * rnorm(J + 1) * if (runif(1) < 0.3) 2 else 0.7
    value <- direct(new)
    if (log(runif(1)) < value - cur) {
      u <- new
      cur <- value
    }
    ref[t] <- exp(u[1])
  }
  ref <- ref[-(1:5000)]
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 40000, n_burn = 2000, n_weights = 0)
  sg <- g$draws[, "sg"]
  expect_lt(abs(mean(sg) - mean(ref)), 0.015)
  expect_lt(abs(mean(sg < 0.1) - mean(ref < 0.1)), 0.025)
  # Without slice sampling this cell is 0.0006 to 0.0051 (reference 0.009 to 0.010)
  expect_gt(mean(sg < 0.01), 0.006)
  expect_lt(mean(sg < 0.01), 0.016)
  set.seed(2)
  plain <- cond_gibbs(cm, n_iter = 20000, n_burn = 2000, monitor = c("sg", "theta"))
  theta <- colMeans(plain$draws[, grep("^theta", colnames(plain$draws))])
  expect_lt(max(abs(as.numeric(g$eap) - theta)), 0.1)
})

test_that("the slice step is exact on a known target (log of an exponential variable)", {
  # u = log X with X ~ Exp(1): the log density is u - exp(u), and the lower tail is exponential, P(u < c) = 1 - exp(-exp(c))
  m <- list(lp = function(u) list(value = u[1] - exp(u[1])))
  set.seed(11)
  n <- 20000
  draws <- numeric(n)
  u <- 0
  cur <- m$lp(u)
  for (t in seq_len(n)) {
    at <- grid_slice(m, u, cur, 1, 1)
    u <- at$u
    cur <- at$state
    draws[t] <- u
  }
  expect_identical(cur$value, m$lp(u)$value)
  expect_lt(abs(mean(draws < -3) - (1 - exp(-exp(-3)))), 0.008)
  expect_lt(abs(mean(draws < -5) - (1 - exp(-exp(-5)))), 0.003)
  expect_lt(abs(mean(draws > 1) - exp(-exp(1))), 0.008)
})

test_that("the Hamiltonian move keeps a known distribution, also with a wrong gradient", {
  # Target: a correlated normal times a skewed direction. The gradient is multiplied by 0.9 on purpose: the acceptance rate
  # gets lower, the distribution does not change
  S <- matrix(c(1, 0.8, 0.8, 1), 2)
  P <- solve(S)
  lp <- function(u) list(value = -drop(u %*% P %*% u) / 2 - exp(u[1] / 2))
  for (wrong in c(1, 0.9)) {
    m <- list(p = 2, lp = lp, grad = \(u) wrong * (-drop(P %*% u) - c(exp(u[1] / 2) / 2, 0)))
    set.seed(5)
    u <- c(0, 0)
    cur <- lp(u)
    x <- matrix(0, 20000, 2)
    hits <- 0
    for (i in seq_len(nrow(x))) {
      at <- jaba.rcpp:::grid_hmc(m, u, cur, chol(S), 0.7)
      if (at$ok) {
        u <- at$u
        cur <- at$state
        hits <- hits + 1
      }
      x[i, ] <- u
    }
    expect_gt(hits / nrow(x), 0.6)
    # The marginal density of u1 is proportional to dnorm(u1) exp(-exp(u1 / 2))
    f <- \(t) stats::dnorm(t) * exp(-exp(t / 2))
    z <- stats::integrate(f, -10, 10, rel.tol = 1e-10)$value
    m1 <- stats::integrate(\(t) t * f(t), -10, 10, rel.tol = 1e-10)$value / z
    v1 <- stats::integrate(\(t) (t - m1)^2 * f(t), -10, 10, rel.tol = 1e-10)$value / z
    expect_lt(abs(mean(x[, 1]) - m1), 0.04)
    expect_lt(abs(mean(x[, 2]) - 0.8 * m1), 0.04)
    expect_lt(abs(stats::var(x[, 1]) / v1 - 1), 0.05)
  }
  # The gradient cannot be computed: not accepted, and no stop
  bad <- list(p = 2, lp = lp, grad = \(u) stop("no"))
  expect_false(jaba.rcpp:::grid_hmc(bad, u, cur, chol(S), 0.7)$ok)
})

test_that("collapse = TRUE uses Hamiltonian moves when every person has their own grid, with the same posterior", {
  testthat::skip_on_cran()
  set.seed(8)
  N <- 150
  J <- 4
  p <- rep(1:N, J)
  i <- rep(1:J, each = N)
  th <- rnorm(N)
  ze <- 0.4 * th + rnorm(N, 0, 0.4)
  d <- list(N = N, J = J, person = p, item = i, y = rbinom(N * J, 1, plogis(1.2 * th[p])), person_t = p, item_t = i,
    lt = 2 - ze[p] + rnorm(N * J, 0, 0.5))
  cm <- cond_model(rt_example("null"), d)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 500, n_burn = 200, n_weights = 0)
  expect_gt(g$moves[["hamiltonian"]], 0.4)
  expect_gt(g$accept_hmc, 0.6)
  h <- cond_gibbs(cm, n_iter = 4000, n_burn = 500)
  a <- summary(g)
  b <- summary(h)
  b <- b[match(a$par, b$par), ]
  z <- (a$mean - b$mean) / sqrt(a$sd^2 / a$ess + b$sd^2 / b$ess)
  expect_lt(max(abs(z)), 4.5)
  expect_gt(min(a$ess), 50)
})
