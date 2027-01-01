# A slope runs to infinity but stops on a ripple of the grid ---------------------------------
#
# When a slope is very large the response function becomes a step, and the probability jumps from 0 to 1 between two
# nodes. The objective on the grid then goes up and down with the positions of the nodes, and the slope stops on one
# of these ripples: there is curvature there, and ecm_downhill() does not see that it is still running to infinity.
# So do this separately:
#   1. Find the observed rows whose probability jumps from almost 0 to almost 1 between the node before and the node
#      after (the response is discrete). If there are none, stop; ordinary models spend only this step
#   2. Multiply the slopes of these rows (the parameters that multiply the integrated variable, read
#      from the expressions) by 3 and by 9, maximise again over the other parameters read by the same rows, and
#      compare the objective on a very dense equally spaced grid
#   3. It never gets lower: there is no finite maximum. Uses the same warning as other elements that run to infinity
# Only for a one-dimensional integrated variable. A grid of more dimensions cannot be this dense

step_dists <- c("dbern", "dbin", "dcat", "dcatlogit", ordinal_dists)

# Returns the names of the elements without a finite maximum
steep_away <- function(fit, jump = 0.9, slack = 1e-3, max_tried = 5, max_others = 8) {
  cm <- fit$cm
  setup <- fit$setup
  if (is.null(setup$latent) || length(setup$latent) != 1 || isTRUE(setup$discrete) || length(setup$disc_cols) > 0 ||
    !is.null(setup$bifactor) || !is.null(setup$laplace) || ncol(setup$nodes) != 1 || !is.finite(utils::tail(fit$objective, 1))) return(character())
  rows <- steep_rows(cm, setup, fit$values, jump)
  if (length(rows) == 0) return(character())
  reads <- lapply(stats::setNames(nm = setup$params), \(v) {
    r <- var_reads(cm, v)
    r <- r[r$row %in% rows, , drop = FALSE]
    r[free_mask(cm, v, length(fit$values[[v]]))[r$elem], , drop = FALSE]
  })
  reads <- Filter(\(r) nrow(r) > 0, reads)
  reads <- reads[vapply(names(reads), \(v) !is.null(fit$plan[[v]]) && fit$plan[[v]]$update %in% grid_updates, logical(1))]
  exprs <- unlist(lapply(unique(cm$ir$row_decl[rows]), \(k) {
    eta <- cm$families[[k]]$eta
    if (is.null(eta)) jaba.graph::ir_dist_args(cm$ir$decls[[k]]) else list(eta)
  }), recursive = FALSE)
  exprs <- Filter(\(e) is.language(e) && reads_any(e, setup$latent), exprs)
  slopes <- setdiff(intersect(names(reads), unlist(lapply(exprs, slope_reads, vars = setup$latent))), names(cm$ordered))
  times <- \(v) all(vapply(exprs, affine_in, logical(1), vars = v))
  at <- unlist(lapply(slopes, \(v) lapply(unique(reads[[v]]$elem), \(e) list(var = v, elem = e, name = elem_names(v, length(fit$values[[v]]), cm)[e]))), recursive = FALSE)
  at <- Filter(\(a) !a$name %in% fit$running_away, at)
  if (length(at) == 0) return(character())
  # Look at the largest slopes first
  at <- utils::head(at[order(-vapply(at, \(a) abs(as.numeric(fit$values[[a$var]])[a$elem]), numeric(1)))], max_tried)
  dense <- dense_grid(fit)
  if (is.null(dense)) stop("the dense grid would be too large", call. = FALSE)
  value <- \(v) tryCatch(ecm_objective(dense$cm, dense$setup, v)$value, error = function(e) -Inf)
  runs <- vapply(at, \(a) {
    mine <- reads[[a$var]]$row[reads[[a$var]]$elem == a$elem]
    others <- unlist(lapply(names(reads), \(v) {
      e <- unique(reads[[v]]$elem[reads[[v]]$row %in% mine])
      if (v == a$var) e <- setdiff(e, a$elem)
      lapply(e, \(i) list(var = v, elem = i, support = elem_side(fit$plan[[v]]$support, i), scales = !v %in% slopes && times(v)))
    }), recursive = FALSE)
    s <- elem_side(fit$plan[[a$var]]$support, a$elem)
    grow <- \(x, t) if (identical(s, c(0, Inf)) || times(a$var)) x * t else x + log(t)
    # The other parameters start from their original values or from values enlarged along with the slope (the b of
    # a * theta + b: the step stays in place), whichever is better
    out <- function(values, t) {
      moved <- values
      moved[[a$var]][a$elem] <- grow(values[[a$var]][a$elem], t)
      if (!all(moved[[a$var]][a$elem] > s[1], moved[[a$var]][a$elem] < s[2])) return(NULL)
      wide <- moved
      for (o in Filter(\(o) o$scales, others)) wide[[o$var]][o$elem] <- wide[[o$var]][o$elem] * t
      best <- if (isTRUE(value(wide) > value(moved))) wide else moved
      best_others(best, others, value, max_others)
    }
    now <- best_others(fit$values, others, value, max_others)
    for (t in c(3, 3)) {
      new <- out(now$values, t)
      if (is.null(new) || !isTRUE(new$value > now$value - slack)) return(FALSE)
      now <- new
    }
    TRUE
  }, logical(1))
  vapply(at[runs], `[[`, "", "name")
}

elem_side <- function(support, i) as.numeric(if (is.matrix(support)) support[i, ] else support)

# The observed rows (row numbers of the whole model) whose probability differs by more than jump between the node
# before and the node after. Two adjacent nodes are not compared: when the step lies exactly on a node, each side
# differs by only half
steep_rows <- function(cm, setup, values, jump) {
  decls <- Filter(\(k) {
    d <- cm$ir$decls[[k]]
    d$dist %in% step_dists && !d$target %in% cm$est_vars
  }, unique(setup$latent_decls))
  if (length(decls) == 0) return(integer())
  at <- order(setup$nodes[, 1])
  unlist(lapply(decls, \(k) {
    hit <- logical(cm$ir$decls[[k]]$n_rows)
    last <- list()
    for (q in at) {
      p <- exp(decl_loglik(cm, k, set_node(setup, values, q)))
      if (length(last) == 2) hit <- hit | (abs(p - last[[1]]) > jump) %in% TRUE
      last <- c(utils::tail(last, 1), list(p))
    }
    which(hit) + which(cm$ir$row_decl == k)[1] - 1L
  }))
}

# The setup of the objective with a very dense equally spaced grid that covers 6 standard deviations of each person's
# prior
dense_grid <- function(fit, spacing = 0.005, reach = 6) {
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  n <- affine_n_units(setup, fit$values)
  k <- if (isTRUE(setup$joint)) setup$prior_list[[1]]$decl else fit$plan[[setup$latent]]$prior_decl
  a <- decl_args(cm, k, fit$values)
  from <- min(a$mean - reach * a$sd)
  to <- max(a$mean + reach * a$sd)
  n_rows <- sum(vapply(setup$latent_decls, \(k) as.numeric(cm$ir$decls[[k]]$n_rows), numeric(1)))
  Q <- min(ceiling((to - from) / (spacing * min(a$sd))) + 1, max(3e7 / n, 100), max(1e8 / n_rows, 1000))
  # When it is too coarse, no difference shows
  if (!is.finite(Q) || (to - from) / Q > 10 * spacing * min(a$sd)) return(NULL)
  x <- seq(from, to, length.out = Q)
  h <- x[2] - x[1]
  setup$nodes <- setup$grid_z <- matrix(x)
  setup$adaptive <- FALSE
  if (isTRUE(setup$joint)) {
    # The objective adds the density of the prior itself
    setup$node_array <- array(rep(x, each = n), c(n, length(x), 1))
    setup$log_prior_nodes <- rep(log(h), length(x))
  } else {
    setup$log_prior_nodes <- stats::dnorm(x, a$mean[1], a$sd[1], log = TRUE) + log(h)
  }
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  list(cm = cm, setup = setup)
}

# Maximise again over the elements listed in others (on the free scale). When there are too many they are not moved,
# which is only more conservative
best_others <- function(values, others, value, max_others) {
  if (length(others) == 0 || length(others) > max_others) return(list(values = values, value = value(values)))
  x <- vapply(others, \(o) as.numeric(values[[o$var]])[o$elem], numeric(1))
  u <- unname(mapply(\(o, x) to_free(x, o$support), others, x))
  put <- function(u) {
    for (i in seq_along(others)) values[[others[[i]]$var]][others[[i]]$elem] <- from_free(u[i], others[[i]]$support)
    values
  }
  if (!all(is.finite(u))) return(list(values = values, value = value(values)))
  # A large intercept (the b of a * theta + b grows with a) uses its own size as the unit
  o <- tryCatch(stats::optim(u, \(u) {
    f <- -value(put(u))
    if (is.finite(f)) f else 1e10
  }, method = "BFGS", control = list(parscale = pmax(1, abs(u)), maxit = 50, reltol = 1e-9)), error = function(e) NULL)
  if (is.null(o) || o$value >= 1e10) list(values = values, value = value(values)) else list(values = put(o$par), value = -o$value)
}
