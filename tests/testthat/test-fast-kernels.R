# The compiled fast paths (R/affine_fast.R, src/local.cpp) must equal the generic path and the direct sum in R

kernel_case <- function(type) {
  set.seed(11)
  N <- 60
  J <- 5
  i <- rep(1:J, each = N)
  p <- rep(1:N, J)
  th <- rnorm(N)
  if (type == "2pl") {
    m <- jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      d ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
    })
    y <- rbinom(N * J, 1, plogis(th[p] + c(-1, 0, 1, 0.5, 0)[i]))
    y[c(3, 77)] <- NA
    dat <- list(y = y, person = p, item = i, N = N, J = J)
  } else if (type == "grm") {
    m <- jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      cc ~ normal(0, 2, dim = c(J, 3)) |> ordered()
      theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ ordered_logistic(a[item] * theta[person], cc[item, ], observed = TRUE)
    })
    y <- 1 + rowSums(outer(th[p] + rlogis(N * J), c(-1, 0, 1), ">"))
    dat <- list(y = y, person = p, item = i, N = N, J = J)
  } else {
    m <- rt_example("cross")
    ze <- 0.5 * th + rnorm(N, 0, 0.5)
    dat <- list(N = N, J = J, person = p, item = i, y = rbinom(N * J, 1, plogis(th[p])), person_t = p, item_t = i,
      lt = 1 - ze[p] - 0.2 * th[p] + rnorm(N * J, 0, 0.4))
  }
  fit <- suppressWarnings(suppressMessages(cond_ecm(cond_model(m, dat), max_iter = 4, collapse = FALSE)))
  setup <- fit$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  W <- jaba.rcpp:::ecm_objective(fit$cm, setup, fit$values)$weights
  kids <- lapply(setup$latent_children, \(ch) list(k = ch$decl, unit = as.integer(ch$elem)))
  list(cm = fit$cm, setup = setup, values = fit$values, plan = fit$plan, W = W, kids = kids)
}

# One pass first so that the cache has a base point, then the item parameters are moved a little and a lot
moved <- function(values, by) {
  for (v in intersect(c("a", "d", "cc", "lambda", "rho"), names(values))) values[[v]] <- values[[v]] + by
  values
}

test_that("row and unit log-likelihoods agree with the generic kernel, also after small and large moves", {
  for (type in c("2pl", "grm", "cross")) {
    s <- kernel_case(type)
    for (kid in s$kids) for (by in c(0, 0.001, 0.3)) {
      v <- moved(s$values, by)
      fa <- jaba.rcpp:::affine_parts(s$cm, s$setup, kid$k, v, kid$unit)
      expect_false(is.null(fa))
      slow <- as.vector(jaba.rcpp:::affine_direct(s$cm, s$setup, kid$k, v, kid$unit, fa, s$W))
      fast <- jaba.rcpp:::fast_row_loglik(s$cm, s$setup, kid$k, v, kid$unit, fa, s$W)
      expect_false(is.null(fast), label = type)
      expect_lt(max(abs(fast - slow)), 1e-8)
      slow_u <- jaba.rcpp:::affine_direct(s$cm, s$setup, kid$k, v, kid$unit, fa)
      expect_lt(max(abs(jaba.rcpp:::fast_unit_loglik(s$cm, s$setup, kid$k, v, kid$unit, fa) - slow_u)), 1e-9)
    }
  }
})

test_that("changing one item updates only its rows and gives the same unit log-likelihoods", {
  for (type in c("2pl", "grm")) {
    s <- kernel_case(type)
    kid <- s$kids[[1]]
    at <- \(v) jaba.rcpp:::affine_parts(s$cm, s$setup, kid$k, v, kid$unit)
    jaba.rcpp:::fast_unit_loglik(s$cm, s$setup, kid$k, s$values, kid$unit, at(s$values))
    v <- s$values
    v$a[2] <- v$a[2] * 1.2
    expect_lt(max(abs(jaba.rcpp:::fast_unit_loglik(s$cm, s$setup, kid$k, v, kid$unit, at(v)) -
      jaba.rcpp:::affine_direct(s$cm, s$setup, kid$k, v, kid$unit, at(v)))), 1e-10)
  }
})

test_that("the contributions to normal and gamma blocks agree with the generic kernel", {
  for (type in c("2pl", "cross")) {
    s <- kernel_case(type)
    n <- 0
    for (v in intersect(c("a", "b", "d", "lambda", "rho"), names(s$plan))) for (ch in jaba.rcpp:::with_units(s$plan[v], s$setup$unit)[[1]]$children) {
      b <- s$plan[[v]]
      fast <- jaba.rcpp:::child_normal_part_affine(s$cm, s$setup, b, ch, s$values, s$W)
      if (is.null(fast)) next
      slow <- testthat::with_mocked_bindings(jaba.rcpp:::child_normal_part_affine(s$cm, s$setup, b, ch, s$values, s$W),
        fast_normal_part = \(...) NULL, .package = "jaba.rcpp")
      expect_equal(fast, slow, tolerance = 1e-9)
      n <- n + 1
    }
    expect_gt(n, 0)
  }
})

test_that("the nodes are placed at the exact mode, like the numerical search", {
  s <- kernel_case("cross")
  fast <- jaba.rcpp:::adapt_setup_numeric(s$cm, s$setup, s$values)
  slow <- jaba.rcpp:::adapt_setup_numeric(s$cm, s$setup, s$values,
    target = \(X) jaba.rcpp:::unit_logjoint(s$cm, s$setup, jaba.rcpp:::set_joint(s$setup, s$values, X)))
  expect_equal(fast$node_array, slow$node_array, tolerance = 1e-4)
  value <- \(set) {
    set$stack_cache <- new.env(parent = emptyenv())
    jaba.rcpp:::ecm_objective(s$cm, set, s$values)$value
  }
  expect_lt(abs(value(fast) - value(slow)), 1e-3)
})

test_that("Louis' curvature in one pass agrees with the score of every parameter by itself", {
  for (type in c("2pl", "grm", "cross")) {
    s <- kernel_case(type)
    s$setup$adaptive <- FALSE
    m <- jaba.rcpp:::marginal_frame(s$cm, s$setup, jaba.rcpp:::with_units(s$plan[s$setup$params], s$setup$unit), s$values, with_jacobian = FALSE)
    W <- m$lp(m$u0)$weights
    expect_false(is.null(m$louis_part(m$u0, W, 1e-4)), label = type)
    slow <- m
    slow$louis_part <- \(...) NULL
    fast <- jaba.rcpp:::marginal_hessian_louis(m, m$u0, central = TRUE)
    expect_lt(max(abs(fast - jaba.rcpp:::marginal_hessian_louis(slow, m$u0, central = TRUE))) / max(abs(fast)), 1e-6)
  }
})

test_that("node posteriors: rows without a finite value have probability 0", {
  J <- rbind(c(0, log(3), -Inf), c(-Inf, -Inf, -Inf), c(1, NaN, 2), c(-2000, -2001, -2002))
  p <- jaba.rcpp:::.node_posterior(J, TRUE)
  expect_equal(p$log_marginal, c(log(4), -Inf, -Inf, -2000 + log(1 + exp(-1) + exp(-2))))
  expect_equal(rowSums(p$weights), c(1, 0, 0, 1))
  expect_equal(p$weights[1, ], c(0.25, 0.75, 0))
})

test_that("flat directions alone are differenced again, and give the same basis", {
  # Quadratic function with a ridge: two columns of X are almost the same
  set.seed(3)
  X <- cbind(1, matrix(rnorm(200), 40))
  X <- cbind(X, X[, 1] + 1e-4 * rnorm(40))
  H <- crossprod(X)
  grad <- \(u, h) -drop(H %*% u)
  d <- 1 / sqrt(diag(H))
  ev <- eigen(H * outer(d, d), symmetric = TRUE)
  basis <- sweep(d * ev$vectors, 2, sqrt(ev$values), "/")
  flat <- which(ev$values < 1e-2)
  expect_length(flat, 1)
  # The scale of the flat direction is made wrong first and must be corrected by the differences
  basis[, flat] <- basis[, flat] * 30 + 0.1 * basis[, 1]
  V <- solve(H)
  for (w in list(jaba.rcpp:::whiten(grad, numeric(7), basis), jaba.rcpp:::whiten(grad, numeric(7), basis, flat = flat))) {
    expect_equal(tcrossprod(w$basis), V, tolerance = 1e-6)
    expect_true(all(w$sign > 0))
  }
})

test_that("a slope that comes back from 1e15 leaves no rounding error in the objective", {
  s <- kernel_case("2pl")
  k <- s$setup$latent_children[[1]]$decl
  objective <- \(setup, v) jaba.rcpp:::ecm_objective(s$cm, setup, v)$value
  s$setup$stack_cache <- new.env(parent = emptyenv())
  far <- s$values
  far$a[2] <- 5e15
  objective(s$setup, far)
  now <- objective(s$setup, s$values)
  s$setup$stack_cache <- new.env(parent = emptyenv())
  expect_equal(now, objective(s$setup, s$values), tolerance = 1e-13)
})

test_that("many elements that move together do not start a Newton step with a huge Hessian", {
  # The latent variables are also estimated by the joint mode: when more than a thousand elements move slowly in the same
  # direction, 2 * k^2 evaluations would never finish
  n_eval <- 0
  k <- 40
  b <- list(list(var = "x", n_elem = k))
  history <- lapply(1:25, \(i) rep(i, k))
  local_mocked_bindings(drifting_elements = \(blocks, history) paste0("x[", seq_len(k), "]"),
    block_free_names = \(b) paste0("x[", seq_len(k), "]"), ecm_pack = \(blocks, values) values$x,
    ecm_unpack = \(blocks, u, values) list(x = u), .package = "jaba.rcpp")
  quad <- function(v) {
    n_eval <<- n_eval + 1
    list(values = v, objective = -sum((v$x - 3)^2))
  }
  state <- list(values = list(x = numeric(k)), objective = -9 * k)
  expect_null(jaba.rcpp:::newton_on_drift(b, state, history, quad))
  expect_equal(n_eval, 0)
  k <- 5
  state <- list(values = list(x = numeric(k)), objective = -9 * k)
  expect_equal(jaba.rcpp:::newton_on_drift(b, state, history, quad)$values$x, rep(3, k), tolerance = 1e-6)
})
