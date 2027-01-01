# Marginal log-likelihood of each draw: log p(y_i | parameters), with the integrated variables (ability, speed)
# already integrated out.
# loo::loo() and loo::waic() (R/loo.R) use it, so that models with different latent structures can be compared
# (Merkle, Furr & Rabe-Hesketh, 2019).
#
# Method: draw i is put back into cm$values, the grid is placed again on each person's own mode (starting from the
# mode of the previous draw), and then the same integral as in ECM is used, unit_loglik_at(). A finer grid checks
# whether there are enough nodes; if not, more are used.

# The result of cond_gibbs()
check_draws <- function(x, what) {
  if (!inherits(x, "jaba_cond_gibbs")) {
    stop(sprintf("jaba: %s needs the draws of gibbs()%s", what,
      if (inherits(x, "jaba_cond_ecm")) ", and this is an ecm() fit" else ""), call. = FALSE)
  }
  if (is.null(x$draws) || nrow(x$draws) == 0 || ncol(x$draws) == 0) stop(sprintf("jaba: %s: there are no draws", what), call. = FALSE)
  invisible(x)
}

# Was every element of the needed variables drawn (fixed ones are not needed)? One that was not drawn would stay at
# its starting value, and the numbers would be wrong
check_monitored <- function(cm, index, vars, extra = "") {
  lost <- Filter(\(v) length(setdiff(seq_along(cm$values[[v]]), c(index[[v]]$element, which(is.finite(cm$fixed[[v]]))))) > 0, vars)
  if (length(lost) == 0) return(invisible())
  stop(sprintf("jaba: the draws do not have all of `%s`. Run gibbs() again with control = list(monitor = c(%s))%s", lost[1],
    paste0("\"", paste(vars, collapse = "\", \""), "\""), extra), call. = FALSE)
}

spaced_draws <- function(n, n_draws) {
  if (!is.numeric(n_draws) || length(n_draws) != 1 || is.na(n_draws) || n_draws < 1) {
    stop("jaba: `n_draws` must be one number, 1 or more (Inf uses all draws)", call. = FALSE)
  }
  if (n <= n_draws) seq_len(n) else unique(round(seq(1, n, length.out = n_draws)))
}

draw_mean <- function(fit) t(colMeans(fit$draws))

# The density of a quantile model is a device to estimate a quantile, not the distribution of the data, and its kinks need
# an integral of their own
refuse_quantile <- function(cm) {
  for (d in cm$ir$decls) {
    if (!identical(d$type, "stoch") || d$dist != "dald") next
    v <- intersect(cm$latent$quadrature, c(all.vars(d$rhs), d$target))
    if (length(v) > 0) {
      stop(sprintf("jaba: the marginal likelihood is not available when `%s` is integrated over an asymmetric Laplace density (`%s`). loo::loo(fit, type = \"conditional\") works",
        v[1], d$target), call. = FALSE)
    }
  }
}

# Marginal log-likelihood of each draw (and of the posterior mean)
marginal_draws <- function(fit, n_draws, n_nodes = NULL, tol = 1e-6) {
  cm <- fit$cm
  if (!is.null(cm$cml)) stop("jaba: the marginal likelihood is not available for a model with conditional ML (cml = )", call. = FALSE)
  if (length(cm$gibbs_only) > 0) {
    stop(sprintf("jaba: the marginal likelihood is not available: %s. loo::loo(fit, type = \"conditional\") works",
      gsub("ecm()", "the quadrature", cm$gibbs_only[1], fixed = TRUE)), call. = FALSE)
  }
  refuse_quantile(cm)
  index <- draw_index(cm, colnames(fit$draws))
  mean_row <- draw_mean(fit)
  centre <- values_from_draw(cm, mean_row, 1, index)
  # The grid starts from the posterior mean, not from the starting values of the model
  at <- cm
  at$values <- centre
  plan <- fit$plan %||% cond_plan(cm)
  for (v in cm$latent$quadrature) {
    if (!cm$ir$decls[[plan[[v]]$prior_decl]]$dist %in% c("dnorm", "dmnorm")) {
      stop(sprintf("jaba: the marginal likelihood is not available: the distribution of `%s` is not normal. loo::loo(fit, type = \"conditional\") works", v),
        call. = FALSE)
    }
  }
  make <- function(n, adaptive = NULL) ecm_setup(at, plan, "ml", n, adaptive)
  # For a one-dimensional variable with a constant prior the grid also follows each person
  setup <- make(n_nodes, if (moving_grid(cm, plan)) TRUE)
  if (isTRUE(setup$kinks)) {
    stop("jaba: the marginal likelihood is not available : the likelihood has kinks in an integrated variable, which make the quadrature inaccurate. ",
      "Use loo::loo(fit, type = \"conditional\")", call. = FALSE)
  }
  check_monitored(cm, index, setup$params)
  note_not_integrated(cm, setup)
  adaptive <- !is.null(setup$grid_z) && length(setup$disc_cols) == 0 && is.null(setup$bifactor)
  prepare <- function(n) {
    s <- make(n, adaptive)
    s$adaptive <- adaptive
    s
  }
  others <- if (length(setup$latent) > 0) setdiff(setup$other_decls, held_copies(cm))
  # One set of parameter values: the log-likelihood of each unit, together with the modes of this time (the next draw
  # searches from here)
  one <- function(setup, values, from = NULL) {
    if (!is.null(from)) values <- set_joint(setup, values, from)
    s <- place_nodes(cm, setup, values)
    ll <- c(unit_loglik_at(cm, s, values, held = FALSE), unlist(lapply(others, \(k) decl_loglik(cm, k, values))))
    list(loglik = as.numeric(ll), mode = if (adaptive) node_centres(s))
  }
  rows <- spaced_draws(nrow(fit$draws), n_draws)
  run <- function(setup) {
    mid <- one(setup, centre)
    last <- mid$mode
    ll <- matrix(NA_real_, length(rows), length(mid$loglik))
    for (i in seq_along(rows)) {
      now <- one(setup, values_from_draw(cm, fit, rows[i], index), last)
      ll[i, ] <- now$loglik
      last <- now$mode
    }
    list(loglik = ll, mode = mid$mode)
  }
  gap <- function(setup, finer, values, from = NULL) {
    d <- abs(one(setup, values, from)$loglik - one(finer, values, from)$loglik)
    if (all(is.finite(d))) max(d) else Inf
  }
  # A number of nodes given by the user is used as it is, and only checked
  can_grow <- \(s) is.null(n_nodes) && max(s$n_nodes) < if (adaptive && length(s$cont_cols) == 1) 63 else most_nodes(length(s$cont_cols))
  setup <- prepare(n_nodes)
  error <- 0
  grids <- !is.null(setup$n_nodes)
  if (grids) {
    finer <- finer_grid(setup, prepare)
    error <- gap(setup, finer, centre)
    while (error > tol && can_grow(setup)) {
      setup <- finer
      finer <- finer_grid(setup, prepare)
      error <- gap(setup, finer, centre)
    }
  }
  repeat {
    out <- run(setup)
    if (!grids) break
    total <- rowSums(out$loglik)
    probe <- unique(c(which.min(total), which.max(total), 1L, length(rows)))
    error <- max(error, vapply(probe, \(i) gap(setup, finer, values_from_draw(cm, fit, rows[i], index), out$mode), 1))
    if (error <= tol || !can_grow(setup)) break
    setup <- finer
    finer <- finer_grid(setup, prepare)
    error <- gap(setup, finer, centre)
  }
  if (error > 1e-2) {
    warning(sprintf(paste0("jaba: the quadrature is not accurate: with %s nodes the log-likelihood of one unit changes by %.2g on a finer grid. ",
      "Use more `n_nodes`"), paste(sprintf("%s = %d", names(setup$n_nodes), as.integer(setup$n_nodes)), collapse = ", "), error), call. = FALSE)
  }
  if (any(!is.finite(out$loglik))) {
    warning(sprintf("jaba: the marginal log-likelihood is not finite for %d of the %d draws", sum(rowSums(!is.finite(out$loglik)) > 0),
      length(rows)), call. = FALSE)
  }
  colnames(out$loglik) <- marginal_names(cm, setup, others, ncol(out$loglik))
  list(loglik = out$loglik, draw = rows, n_nodes = setup$n_nodes, error = error)
}

# Centres of the adaptive grid (units × dimensions). The standardised nodes are symmetric, so it is the mean of the nodes
node_centres <- function(setup) {
  X <- setup$node_array
  # With a single one-dimensional variable there is no third dimension
  if (length(dim(X)) == 2) return(matrix(rowMeans(X)))
  matrix(vapply(seq_len(dim(X)[3]), \(j) rowMeans(X[, , j, drop = FALSE]), numeric(dim(X)[1])), dim(X)[1])
}

# For variables that are exactly normal given the others, 3 nodes are already exact, so they get no more
finer_grid <- function(setup, prepare) {
  n <- setup$n_nodes
  up <- !(isTRUE(setup$adaptive) & names(n) %in% setup$exact_vars)
  n[up] <- finer_nodes(n[up], length(setup$cont_cols))
  prepare(n)
}

marginal_names <- function(cm, setup, others, n) {
  v <- setup$latent
  row_names <- \(ks) unlist(lapply(ks, \(k) elem_names(cm$ir$decls[[k]]$target, length(cm$values[[cm$ir$decls[[k]]$target]]))[cm$elem_of_row[[k]]]))
  if (length(v) == 0) return(row_names(setdiff(setup$other_decls, held_copies(cm))))
  if (!is.null(setup$bifactor)) v <- v[1]
  extra <- row_names(others)
  c(as.character(unit_column(cm, v[1], n - length(extra))), extra)
}

# Variables with one value per person that are not marked: they stay at the drawn value and are not integrated out
note_not_integrated <- function(cm, setup) {
  v <- setup$latent
  big <- Filter(\(w) length(cm$values[[w]]) > 1, setup$params)
  if (length(v) == 0) {
    if (length(big) > 0) {
      message(sprintf(paste0("jaba: the model marks no variable to integrate, so every observed row is a unit and all variables are taken at ",
        "their drawn values. If one of `%s` belongs to persons, integrate it out before the draws: fit(g |> integrate_out(theta), gibbs())"), paste(big, collapse = "`, `")))
    }
    return(invisible())
  }
  n <- if (is.null(setup$bifactor)) setup$n_units else setup$bifactor$n_person
  left <- Filter(\(w) length(cm$values[[w]]) == n, big)
  if (length(left) > 0) {
    message(sprintf(paste0("jaba: `%s` has as many elements as there are persons and is not integrated out; it is taken at its drawn values. ",
      "If it belongs to persons, draw from g |> integrate_out(%s)"), left[1], left[1]))
  }
}
