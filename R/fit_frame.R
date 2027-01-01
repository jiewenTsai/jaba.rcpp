# Free coordinates: back and forth between the ECM estimates and one vector v on the unbounded scale.
# cond_se(), ecm_elements(), marginal_frame(), cond_check_ecm(), the scores and the tests all use the functions
# here.
#
# The unbounded scale of each block is that of ecm_pack(..., ordered_free = TRUE): log for positive values, log
# ratios for probability vectors, log-Cholesky for covariance matrices, log of the differences between
# neighbours for ordered(). Elements fixed with fix() and elements that stopped at a bound (±Inf on the
# unbounded scale) are not in v.

# Free coordinates of a list of blocks. u and free can be replaced (marginal_frame() has to move elements at a
# bound inside)
free_space <- function(blocks, values, u = NULL, free = NULL) {
  u <- as.numeric(u %||% ecm_pack(blocks, values, ordered_free = TRUE))
  n <- vapply(blocks, block_n_free, numeric(1))
  offset <- cumsum(c(0, n))[seq_along(n)]
  kept <- as.logical(unlist(lapply(seq_along(blocks), \(k) if (length(blocks[[k]]$free) == n[k]) blocks[[k]]$free else rep(TRUE, n[k]))))
  free <- free %||% (is.finite(u) & kept)
  full <- function(v) {
    u[free] <- v
    u
  }
  at <- cumsum(free)
  list(blocks = blocks, u = u, n = n, offset = offset, kept = kept, free = free, p = sum(free), full = full,
    values_at = function(v) ecm_unpack(blocks, full(v), values, ordered_free = TRUE),
    free_of = function(vals) as.numeric(ecm_pack(blocks, vals, ordered_free = TRUE))[free],
    # Positions in v of the free coordinates of each variable (NA for those not in v)
    index = stats::setNames(lapply(seq_along(blocks), \(k) {
      e <- offset[k] + seq_len(n[k])
      ifelse(free[e], at[e], NA_integer_)
    }), vapply(blocks, `[[`, "", "var")))
}

# Names of the free coordinates: the name of the element when there is one coordinate per element (the same as
# coef()), alr(p)[k] for probability vectors, chol(S)[k] for covariance matrices
coordinate_names <- function(blocks) {
  as.character(unlist(lapply(blocks, \(b) {
    n <- block_n_free(b)
    if (b$update == "dirichlet") return(sprintf("alr(%s)[%d]", b$var, seq_len(n)))
    if (b$update %in% c("wishart", "invwishart")) return(sprintf("chol(%s)[%d]", b$var, seq_len(n)))
    block_names(b, n)
  })))
}

# The result of ECM in free coordinates, for standard errors, scores and tests. The nodes stay where they were
# at the end of the fit.
#
#   cm, setup, blocks  model, quadrature setup and parameter blocks used by the objective. shown also has the
#                      variables that are fixed as a whole. With collapse = TRUE these hold the collapsed
#                      persons (same values, much faster)
#   values             estimates
#   v0, p              free coordinates of the estimates, and their number
#   free               whether each coordinate (including fixed ones and those at a bound) is in v
#   names              names of v; elements holds the names of x(v), the same as coef()
#   index              list, positions in v of the coordinates of each variable
#   unit               own unit of each coordinate (1 for those with a range)
#   at(v)              turns v into values; back(values) is the reverse
#   x(v)               the estimates on the original scale, joined to one vector
#   jacobian(v)        dx/dv, elements × names
#   objective(v)       objective of ECM: for ml the log marginal likelihood, for map plus the prior (original
#                      scale, without the Jacobian)
#   unit_loglik(v)     log marginal likelihood of each person (each unit of the integration variable); without
#                      an integration variable, of each observed row. Not affected by collapse
#   rest(v)            objective(v) minus sum(unit_loglik(v)): the prior and the data that belong to nobody
#   gradient_moving(v) as gradient(v), but adaptive nodes are placed again along with v; for use far from the
#                      estimates
#   gradient(v)        gradient of objective; hessian(v) is the Hessian (by the identity of Louis where
#                      possible)
#   louis(v), dense(v)  the two ways to compute hessian(v), separate for cond_se(). NULL when Louis does not
#                      apply
# With follow = TRUE the nodes are always placed again along with the parameters (settled_curves())
#   point(v)           only with a vector u under laplace(): objective, gradient, mode and covariance of u
#                      (laplace_points())
fit_frame <- function(fit, collapse = TRUE, follow = FALSE) {
  if (!inherits(fit, "jaba_cond_ecm") || inherits(fit, "jaba_cond_cml")) {
    stop("jaba: this needs an ecm() fit (not conditional ML)", call. = FALSE)
  }
  small <- isTRUE(collapse) && !is.null(fit$collapse)
  cm <- if (small) fit$collapse$cm else fit$cm
  setup <- if (small) fit$collapse$setup else fit$setup
  # Start from an empty cache every time: the one left by the fit is changed by the previous call, and the same
  # fit with the same call has to give the same numbers (to the last digit)
  fresh <- function(setup) {
    if (is.null(setup$stack_cache)) return(setup)
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$values
    setup
  }
  setup <- fresh(setup)
  fit$setup <- fresh(fit$setup)
  # The last stage was still moving: the curvature must be computed on nodes that are placed well
  if (lagging(setup, fit)) setup <- place_nodes(cm, setup, fit$values)
  blocks <- (if (small) fit$collapse$plan else fit$plan)[setup$params]
  # Variables that are fixed as a whole have no coordinates, they appear only in elements and x()
  shown <- c(blocks, held_blocks(cm))
  s <- free_space(blocks, fit$values)
  v0 <- s$u[s$free]
  names <- coordinate_names(fit$plan[setup$params])[s$free]
  elements <- as.character(unlist(lapply(c(fit$plan[setup$params], held_blocks(cm)), \(b) block_names(b, length(fit$values[[b$var]])))))
  if (!is.null(setup$laplace)) {
    setup$laplace$tol <- 1e-16
    setup$laplace$now <- new.env(parent = emptyenv())
  }
  x <- function(v) {
    vals <- s$values_at(v)
    as.numeric(unlist(lapply(shown, \(b) vals[[b$var]]), use.names = FALSE))
  }
  # Integration variables with a standard deviation of almost 0: the nodes are placed again along with the
  # parameters, otherwise the differences cannot measure anything (tiny_prior())
  small_sd <- is.null(setup$laplace) && (follow || tiny_prior(cm, setup, fit$values))
  settle <- \(cm, setup, vals) if (small_sd) place_nodes(cm, setup, vals) else setup
  objective <- function(v) {
    vals <- s$values_at(v)
    ecm_objective(cm, settle(cm, setup, vals), vals)$value
  }
  # full: one row for each person; with FALSE the collapsed ones are used (one row per pattern)
  whole <- NULL
  unit_loglik <- function(v, full = TRUE) {
    no_laplace(fit$cm, "the log-likelihood of every person")
    vals <- s$values_at(v)
    if (!full || !small) return(unit_loglik_at(cm, settle(cm, setup, vals), vals))
    if (is.null(whole)) whole <<- if (lagging(fit$setup, fit)) place_nodes(fit$cm, fit$setup, fit$values) else fit$setup
    unit_loglik_at(fit$cm, settle(fit$cm, whole, vals), vals)
  }
  # The nodes are placed again along with the parameters. Collapsed means one row per pattern
  unit_moving <- function(v) {
    vals <- s$values_at(v)
    unit_loglik_at(cm, if (nodes_move(setup)) place_nodes(cm, setup, vals) else setup, vals)
  }
  # The gradient uses the EM identity. This part has to prepare the blocks first, so it is done only when needed
  m <- m_moving <- NULL
  frame <- function(at) marginal_frame(cm, at, with_units(blocks, setup$unit), fit$values, with_jacobian = FALSE, free = s$free)
  still <- function() {
    if (is.null(m)) m <<- frame(replace(setup, "adaptive", FALSE))
    m
  }
  # Gradient with the nodes placed again along with the parameters. In directions where intercept and slope cancel
  # each other (a covariate far from 0), the integration variable leaves the original nodes within less than one
  # standard error
  moving <- function() {
    if (!nodes_move(setup)) return(still())
    if (is.null(m_moving)) m_moving <<- frame(setup)
    m_moving
  }
  marginal <- if (small_sd) moving else still
  # For parameters without a range the differences are taken in their own unit (R/scale.R)
  unit <- as.numeric(unlist(lapply(blocks, \(b) rep_len(setup$unit[[b$var]] %||% 1, block_n_free(b)))))[s$free]
  raw <- \(H) if (!is.null(H)) H / outer(unit, unit)
  if (!is.null(setup$laplace)) {
    point <- laplace_points(cm, setup, blocks, s, unit)
    grad <- function(v = v0, h = 1e-4, at = marginal) stats::setNames(point(v, h)$g, names)
    louis <- function(v = v0) NULL
    dense <- function(v = v0) {
      G <- vapply(seq_len(s$p), \(i) {
        e <- replace(numeric(s$p), i, 1e-3 * unit[i])
        (point(v + e)$g - point(v - e)$g) / (2e-3 * unit[i])
      }, numeric(s$p))
      matrix((G + t(G)) / 2, s$p)
    }
  } else {
    point <- NULL
    # The differences are taken in the own unit of each coordinate (the coordinates of marginal() are v / unit), and
    # the results are converted back to the scale of v
    grad <- function(v = v0, h = 1e-4, at = marginal) stats::setNames(at()$grad(v / unit, h) / unit, names)
    # The formula of Louis is accurate on nodes that are placed well, so the nodes need not move along
    louis <- function(v = v0) raw(marginal_hessian_louis(still(), v / unit, central = TRUE))
    dense <- function(v = v0) raw(marginal_hessian_dense(marginal(), v / unit))
  }
  list(cm = cm, setup = setup, blocks = blocks, shown = shown, values = fit$values, v0 = v0, p = s$p, free = s$free, names = names,
    elements = elements, index = s$index, unit = unit, at = s$values_at, back = s$free_of, x = x,
    jacobian = function(v = v0, h = 1e-6) {
      J <- vapply(seq_len(s$p), \(i) {
        d <- h * max(unit[i], abs(v[i]))
        e <- replace(numeric(s$p), i, d)
        (x(v + e) - x(v - e)) / (2 * d)
      }, numeric(length(elements)))
      matrix(J, length(elements), s$p, dimnames = list(elements, names))
    },
    objective = objective, unit_loglik = unit_loglik, unit_moving = unit_moving, rest = function(v) objective(v) - sum(unit_loglik(v)),
    point = point,
    gradient = function(v = v0, h = 1e-4) if (s$p == 0) numeric(0) else grad(v, h),
    gradient_moving = function(v = v0, h = 1e-4) if (s$p == 0) numeric(0) else grad(v, h, moving),
    louis = function(v = v0) if (s$p > 0) louis(v),
    dense = function(v = v0) if (s$p > 0) dense(v),
    hessian = function(v = v0) {
      if (s$p == 0) return(matrix(numeric(0), 0, 0))
      H <- louis(v) %||% dense(v)
      dimnames(H) <- list(names, names)
      H
    })
}

nodes_move <- function(setup) isTRUE(setup$adaptive) && !is.null(setup$node_array)

# The last stage was still moving: the nodes are not at the estimates
lagging <- function(setup, fit) nodes_move(setup) && isTRUE(fit$grid_lag > 1e-4)

# The prior standard deviation of the integration variable is almost 0 (the su of u ~ normal(mu, su)): the nodes
# of each person crowd next to mu, and a tiny move of mu leaves them, so differences with fixed nodes cannot
# measure the curvature of mu. The nodes then have to be placed again along with the parameters.
# The same holds for multi_normal(): when the covariance matrix is almost singular (the correlation of intercept
# and slope is 1 or -1, or one variance is almost 0), the nodes crowd on a line
tiny_prior <- function(cm, setup, values, by = 1e-2) {
  if (!nodes_move(setup) || !isTRUE(setup$prior_varies)) return(FALSE)
  any(vapply(setup$parts, \(p) {
    if (p$discrete) return(FALSE)
    k <- p$block$prior_decl
    if (length(p$cols) > 1) return(nearly_singular(cm, p, values))
    if (!p$block$update %in% c("normal", "mh")) return(FALSE)
    if (!any(all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])$mean) %in% setup$params)) return(FALSE)
    size <- setup$param_size[[p$var]] %||% param_sizes(cm)$size[[p$var]]
    isTRUE(min(decl_args(cm, k, values)$sd) < by * stats::median(size))
  }, logical(1)))
}

# The multi_normal() prior of the integration variable is almost singular at values
narrow_latent <- function(cm, setup, values) {
  nodes_move(setup) && any(vapply(setup$parts, \(p) !p$discrete && length(p$cols) > 1 && nearly_singular(cm, p, values), logical(1)))
}

# One entry p of setup$parts (a multi_normal() variable): some dimension, given the other dimensions, has less
# than by times its variance left, or its standard deviation is less than by_size times the typical size of this
# dimension (R/scale.R)
nearly_singular <- function(cm, p, values, by = 0.02, by_size = 0.01) {
  k <- p$block$prior_decl
  if (!cm$ir$decls[[k]]$dist %in% "dmnorm") return(FALSE)
  if (!any(all.vars(cm$ir$decls[[k]]$rhs) %in% cm$est_vars)) return(FALSE)
  prec <- tryCatch(mvn_prior(cm, k, values)$prec, error = function(e) NULL)
  if (is.null(prec)) return(TRUE)
  size <- param_sizes(cm)$size[[p$var]][as.vector(p$unit_elems)]
  size <- apply(matrix(size, ncol = length(p$cols)), 2, stats::median, na.rm = TRUE)
  !all(vapply(unique(prec), \(P) {
    # Dimensions fixed with fix() are 0 in the precision matrix
    free <- diag(P) != 0
    P <- P[free, free, drop = FALSE]
    if (any(1 / sqrt(diag(P)) < by_size * size[free], na.rm = TRUE)) return(FALSE)
    if (length(P) <= 1) return(TRUE)
    S <- tryCatch(solve(P), error = function(e) NULL)
    !is.null(S) && all(is.finite(S)) && min(1 / (diag(S) * diag(P))) > by
  }, logical(1)))
}

# Log-likelihood of each unit at the nodes that setup has now (far from the fitted point call place_nodes()
# first). Without an integration variable one observed row is one unit (as in nobs())
# fix(as_data = TRUE): each fixed element counts as one more unit, placed at the end (left out when held =
# FALSE). Only then do the scores add up to the score of the whole likelihood
unit_loglik_at <- function(cm, setup, values, held = TRUE) {
  rows <- \(ks) as.numeric(unlist(lapply(ks, \(i) decl_loglik(cm, i, values))))
  latent <- !is.null(setup$latent) || isTRUE(setup$joint)
  own <- if (latent) as.numeric(unit_log_marginal(cm, setup, values)) else rows(user_data_decls(cm))
  c(own, if (held) rows(held_copies(cm)))
}

# Collapsed model: how many units each value of unit_loglik_at() stands for
unit_freq <- function(setup, n) if (!is.null(setup$freq)) c(setup$freq, rep(1, n - length(setup$freq)))

# Before computing at values far from the fitted point: adaptive nodes are placed again at the position of
# values (the mode is searched from the latent variables in values),
# and intermediate results in setup that were stored for the old values are dropped. For a fixed grid only the
# latter is done
place_nodes <- function(cm, setup, values) {
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  if (!isTRUE(setup$adaptive) || is.null(setup$grid_z)) return(setup)
  adapt <- if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  setup <- adapt(cm, setup, values)
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  setup
}

# ---- Putting posterior draws back into the model ---------------------------------

# Maps the columns of the draws to positions in cm$values: one list(column, element) per variable.
# For a model with labels both kinds of names are recognised: a[item01] and a[1]
draw_index <- function(cm, names) {
  out <- list()
  for (v in cm$est_vars) {
    n <- length(cm$values[[v]])
    e <- match(names, elem_names(v, n, cm))
    if (all(is.na(e))) e <- match(names, elem_names(v, n))
    if (any(!is.na(e))) out[[v]] <- list(column = which(!is.na(e)), element = e[!is.na(e)])
  }
  out
}

# Puts draw i back into cm$values. draws is a result of cond_gibbs() or a matrix with column names.
# Variables that were not drawn keep cm$values, and elements of fix() keep the fixed values. For many runs
# compute index = draw_index(cm, colnames(draws)) in advance
values_from_draw <- function(cm, draws, i = 1, index = NULL) {
  if (inherits(draws, "jaba_cond_gibbs")) draws <- draws$draws
  if (!is.matrix(draws)) draws <- as.matrix(draws)
  index <- index %||% draw_index(cm, colnames(draws))
  if (length(index) == 0) {
    stop(sprintf("jaba: no column of the draws is a variable of the model (%s)", paste(utils::head(cm$est_vars, 5), collapse = ", ")),
      call. = FALSE)
  }
  values <- cm$values
  for (v in names(index)) values[[v]][index[[v]]$element] <- draws[i, index[[v]]$column]
  enforce_fixed(cm, values)
}
