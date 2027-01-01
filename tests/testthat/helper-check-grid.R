# Is the grid fine enough? (Nothing in the package calls it.) The check of a fit itself is
# grid_check(), with the result in fit$grid_gap.
# A solution of ECM: objective and gradient are computed again on a finer grid, and the difference of the gradients
# gives one Newton step; shift is how many standard errors each free parameter would move.
# Without n_nodes the finer grid is that of finer_nodes()
cond_check_grid <- function(fit, n_nodes = NULL) {
  if (inherits(fit, "jaba_cond_ecm")) return(check_grid_ecm(fit, n_nodes))
  stop("jaba: cond_check_grid() needs a cond_ecm() fit", call. = FALSE)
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
    marginal_frame(run$cm, s, run$plan[s$params], fit$values)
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
