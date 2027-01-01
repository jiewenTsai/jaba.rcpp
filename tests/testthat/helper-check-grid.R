# Is the grid fine enough? (Moved here from R/gibbs_grid.R; nothing in the package calls it.) The check of a fit itself is
# grid_check(), with the result in fit$grid_gap.
# A solution of ECM: objective and gradient are computed again on a finer grid, and the difference of the gradients
# gives one Newton step; shift is how many standard errors each free parameter would move.
# Draws of collapse = TRUE: for some draws the marginal posterior is computed again on a finer grid, and they are
# weighted; on a fine enough grid the weights are almost equal (ess close to 1), and shift is the move of the
# weighted mean in posterior standard deviations. Without n_nodes it is twice the old number plus one (for an ECM
# solution with several dimensions about half as many more per dimension, finer_nodes())
cond_check_grid <- function(fit, n_nodes = NULL) {
  if (inherits(fit, "jaba_cond_ecm")) return(check_grid_ecm(fit, n_nodes))
  if (inherits(fit, "jaba_cond_gibbs")) return(check_grid_draws(fit, n_nodes))
  stop("jaba: cond_check_grid() needs a cond_ecm() fit or the result of cond_gibbs(collapse = TRUE)", call. = FALSE)
}

check_grid_ecm <- function(fit, n_nodes = NULL) {
  run <- fit$collapse %||% list(cm = fit$cm, plan = fit$plan, setup = fit$setup)
  coarse <- fit$n_nodes
  if (is.null(coarse)) stop("jaba: this fit has no quadrature() variable on a grid of nodes, so there is nothing to check", call. = FALSE)
  setup <- run$setup
  no_laplace(fit$cm, "cond_check_grid()", "Fit again with more `n_nodes`")
  if (!is.null(setup$bifactor)) stop("jaba: cond_check_grid() is not available for the bifactor reduction; fit again with more `n_nodes`", call. = FALSE)
  fine <- n_nodes %||% finer_nodes(coarse, length(setup$cont_cols))
  grid <- keep_seed(ecm_setup(fit$cm, fit$plan, fit$prior, fine, fit$adaptive, length(setup$exact_vars) > 0))
  frame <- function(s, place) {
    s <- if (place) place_nodes(run$cm, s, fit$values) else s
    s$stack_cache <- new.env(parent = emptyenv())
    s$stack_init <- fit$values
    s$adaptive <- FALSE
    marginal_frame(run$cm, s, run$plan[s$params], fit$values, with_jacobian = FALSE)
  }
  a <- frame(setup, FALSE)
  b <- frame(swap_grid(setup, grid), TRUE)
  ll <- c(a$lp(a$u0)$value, b$lp(b$u0)$value)
  shift <- numeric()
  if (a$p > 0) {
    H <- marginal_hessian_louis(a, a$u0) %||% marginal_hessian_dense(a, a$u0)
    V <- tryCatch(solve(-H), error = function(e) matrix(NA_real_, a$p, a$p))
    shift <- drop(V %*% (b$grad(b$u0) - a$grad(a$u0))) / sqrt(ifelse(diag(V) > 0, diag(V), NA))
    blocks <- run$plan[setup$params]
    names(shift) <- coordinate_names(blocks)[!is.na(unlist(a$index))]
  }
  list(n_nodes = list(coarse = coarse, fine = grid$n_nodes), loglik_coarse = ll[1], loglik_fine = ll[2], gap = ll[2] - ll[1],
    shift = shift, max_shift = if (length(shift) > 0) max(abs(shift)) else 0)
}

# The draws (first chain, at most 200) go back to the free scale, and the marginal posterior is computed again on
# both grids, so the sampler need not keep anything for this check
check_grid_draws <- function(fit, n_nodes = NULL) {
  if (is.null(fit$start)) stop("jaba: cond_check_grid() needs the result of cond_gibbs(collapse = TRUE)", call. = FALSE)
  coarse <- fit$start$n_nodes
  if (is.null(n_nodes)) {
    if (is.null(coarse)) stop("jaba: the grid of this fit is not a regular one; give `n_nodes` for the finer grid", call. = FALSE)
    n_nodes <- 2 * coarse + 1
  }
  params <- fit$grid$params
  fine <- suppressWarnings(ecm_fit(fit$cm, fit$plan, "map", n_nodes, 1, 1e-6, fit$start$values, FALSE, fit$start$adaptive, 1, NULL,
    FALSE, 1, TRUE))
  frame <- function(f) {
    setup <- f$collapse$setup %||% f$setup
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$start$values
    marginal_frame(f$collapse$cm %||% f$cm, setup, (f$collapse$plan %||% f$plan)[params], fit$start$values)
  }
  m0 <- frame(fit$start)
  m <- frame(fine)
  if (m$p != m0$p) stop("jaba: the finer grid changed the free parameters; cannot compare", call. = FALSE)
  size <- lengths(fit$start$values[params])
  if (sum(size) != ncol(fit$draws)) stop("jaba: cond_check_grid() needs the draws of all parameters (leave `monitor` out)", call. = FALSE)
  rows <- if (is.null(fit$chain)) seq_len(nrow(fit$draws)) else which(fit$chain == fit$chain[1])
  index <- rows[unique(round(seq(1, max(length(rows), 1), length.out = min(length(rows), 200))))]
  x <- fit$draws[index, , drop = FALSE]
  of <- rep(seq_along(params), size)
  u <- lapply(seq_len(nrow(x)), \(i) {
    values <- fit$start$values
    for (k in seq_along(params)) values[[params[k]]][] <- x[i, of == k]
    m0$free_of(values)
  })
  r <- vapply(u, \(ui) m$lp(ui)$value - m0$lp(ui)$value, numeric(1))
  ok <- is.finite(r)
  w <- numeric(length(r))
  w[ok] <- exp(r[ok] - max(r[ok]))
  sd <- apply(fit$draws, 2, stats::sd)
  # Fixed elements do not move: the standard deviation of their draws is only rounding error
  still <- sd <= 1e-12 * (1 + abs(fit$draws[1, ]))
  shift <- ifelse(still, 0, (colSums(w * x) / sum(w) - colMeans(x)) / pmax(sd, 1e-12))
  # One number each when all variables have the same number of nodes
  one <- \(n) if (length(unique(n)) == 1) unname(n[1]) else n
  coarse <- one(coarse %||% round(fit$n_nodes^(1 / ncol((fit$start$collapse$setup %||% fit$start$setup)$nodes))))
  counts <- if (length(coarse) == 1 && length(one(n_nodes)) == 1) c(coarse = coarse, fine = one(n_nodes)) else list(coarse = coarse, fine = n_nodes)
  list(n_nodes = counts, n_draws = length(r), ess = sum(w)^2 / (length(w) * sum(w^2)),
    sd_log_weight = stats::sd(r[ok]), shift = shift, max_shift = max(abs(shift)))
}
