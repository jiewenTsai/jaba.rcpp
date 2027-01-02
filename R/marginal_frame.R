# The marginal posterior of the parameters, with the latent variables integrated out as in ECM: its value, its gradient and its
# curvature on the free scale. Used by ecm() (long steps, the check for a saddle point), by the standard errors and by
# the sandwich
#
# The gradient uses the EM identity: the gradient of the marginal target equals the gradient of the expected complete-data
# log-likelihood with the posterior weights fixed, so the expected_*_target() of ECM are differenced directly, and a block
# needs only a few evaluations. The Hessian takes differences of the gradient.
# A fixed grid (a normal variable whose prior has no parameters) is set once. An adaptive grid is placed again at the
# conditional mode of each person for every set of parameters, so that the target is still a function of the parameters.

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

# Starting values given by the user: may hold only some of the variables, the shape follows the model, and
# elements fixed with fix() cannot be changed
grid_init <- function(cm, init) {
  init <- fit_values(cm, init)
  if (!is.list(init) || is.null(names(init)) || !all(names(init) %in% names(cm$values))) {
    stop("jaba: `init` must be a fit of this model, or a named list of its variables, like `cm$values`", call. = FALSE)
  }
  values <- cm$values
  for (v in names(init)) {
    if (v %in% names(held_whole(cm))) next
    if (!v %in% cm$est_vars) {
      if (!identical(init[[v]], values[[v]])) {
        stop(sprintf("jaba: `init$%s` cannot change a data variable", v), call. = FALSE)
      }
      next
    }
    x <- init[[v]]
    if (!is.numeric(x) || length(x) != length(values[[v]]) || !all(is.finite(x))) {
      stop(sprintf("jaba: `init$%s` must be %d finite numbers. It has %d%s", v, length(values[[v]]), length(x),
        if (is.numeric(x) && all(is.finite(x))) "" else ", and not all are finite numbers"), call. = FALSE)
    }
    attributes(x) <- attributes(values[[v]])
    values[[v]] <- x
  }
  values <- enforce_fixed(cm, values)
  check_start(cm, values, names(init), "`init` value")
  values
}

# The marginal posterior on the free scale and its gradient. u is the free vector of all parameter blocks joined
# together; fixed elements do not move. It is the target of the original scale in the unbounded coordinates, without a
# Jacobian: its mode is the one that ECM finds. Elements on a bound or at a kink of the lasso are left out. When free is
# given, these coordinates are used (fit_frame())
marginal_frame <- function(cm, setup, blocks, values, free = NULL) {
  blocks <- lapply(blocks, ecm_filter_block, setup = setup)
  # The adaptive grid follows the parameters. The mode of each person is searched from the mode at the end of ECM
  # (the centre of the grid), so the positions depend only on the parameters
  adapt <- if (nodes_move(setup)) grid_mover(setup)
  if (!is.null(adapt)) values <- set_joint(setup, values, apply(setup$node_array, c(1, 3), mean))
  # setup$stack_cache holds what does not change within one ECM stage; among these, the stacks of the nodes and
  # the computed results go with the nodes. They must be computed again after the grid is placed again; what has
  # nothing to do with the nodes (whether an expression is affine, dependencies, indices) is reused
  cache <- setup$stack_cache
  placed <- NULL
  setup_at <- function(vals) {
    if (is.null(adapt)) return(setup)
    # lp() and grad() are often called one after the other with the same values
    if (identical(placed$vals, vals)) return(placed$at)
    at <- adapt(cm, setup, vals)
    if (!is.null(cache)) {
      fresh <- new.env(parent = emptyenv())
      for (k in ls(cache, all.names = TRUE)) {
        x <- cache[[k]]
        if (!k %in% c("T", ".stacked") && !(is.list(x) && !is.null(x$snap))) assign(k, x, envir = fresh)
      }
      cache <<- fresh
      at$stack_cache <- fresh
      at$stack_init <- vals
    }
    placed <<- list(vals = vals, at = at)
    at
  }
  space <- free_space(blocks, values)
  u_hat <- space$u
  n <- space$n
  offset <- space$offset
  fixed_ok <- space$kept
  # When ECM puts an element at a bound (for example the lower bound 0 of a slope), the free scale is infinite. A Newton
  # block does not stop exactly at the bound but at values such as 1e-100, where the free scale is -230
  bounded <- unlist(lapply(blocks, \(b) {
    if (!is.null(b$ordered_tr)) return(b$ordered_tr$is_log)
    rep(b$update %in% grid_updates && length(b$mvn_children) == 0 & !sup_open(b$support), length.out = block_n_free(b))
  }))
  kink <- unlist(lapply(blocks, \(b) {
    if (b$update == "lasso" && isTRUE(setup$use_prior)) {
      abs(as.numeric(values[[b$var]]) - laplace_args(cm, b, values)$mu) < 1e-8
    } else {
      rep(FALSE, block_n_free(b))
    }
  }))
  far <- bounded & is.finite(u_hat) & abs(u_hat) > 30 & fixed_ok
  if (is.null(free)) free <- is.finite(u_hat) & fixed_ok & !far & !kink
  space <- free_space(blocks, values, u_hat, free)
  full <- space$full
  values_at <- space$values_at
  # Blocks with independent elements and an expected target get the gradient from the EM identity, and so do probability
  # vectors, from their expected counts; the other blocks (covariance matrices, normal blocks drawn jointly) difference the
  # marginal posterior directly
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  simplex <- vapply(blocks, \(b) b$update == "dirichlet", logical(1))
  lp <- function(v) {
    vals <- values_at(v)
    if (is.null(adapt)) return(ecm_objective(cm, setup, vals))
    # The parameters are so extreme that the grid cannot be placed (the curvature is not positive definite, for
    # example): take the posterior as 0, and this point is not used
    tryCatch({
      at <- setup_at(vals)
      c(ecm_objective(cm, at, vals), list(setup = at))
    }, error = function(e) list(value = -Inf))
  }
  # Elements that can be perturbed together: the same block, at the same position within their own units
  groups <- list()
  for (k in which(easy)) {
    b <- blocks[[k]]
    pos <- b$pos %||% rep(1L, b$n_elem)
    unit <- b$unit %||% seq_len(b$n_elem)
    for (h in sort(unique(pos))) {
      e <- which(pos == h & free[offset[k] + seq_len(n[k])])
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(block = k, index = offset[k] + e, unit = unit[e])
    }
  }
  target <- function(b, vals, weights, at) {
    expected_target(cm, at, b, vals, weights)
  }
  to_v <- cumsum(free)
  # The EM identity: weights fixed, nodes fixed on the grid of u. The nodes of an adaptive grid move with the
  # parameters, but the value of the integral does not depend on where the nodes are placed (only the error of the
  # numerical integration differs), so this is still the gradient of the marginal target
  grad <- function(v, h = 1e-4, weights = NULL) {
    u <- full(v)
    at <- setup_at(ecm_unpack(blocks, u, values, ordered_free = TRUE))
    if (is.null(weights) || !is.null(adapt)) weights <- ecm_objective(cm, at, ecm_unpack(blocks, u, values, ordered_free = TRUE))$weights
    g <- numeric(length(u))
    for (gr in groups) {
      b <- blocks[[gr$block]]
      up <- um <- u
      up[gr$index] <- u[gr$index] + h
      um[gr$index] <- u[gr$index] - h
      tp <- target(b, ecm_unpack(blocks, up, values, ordered_free = TRUE), weights, at)
      tm <- target(b, ecm_unpack(blocks, um, values, ordered_free = TRUE), weights, at)
      g[gr$index] <- (tp[gr$unit] - tm[gr$unit]) / (2 * h)
    }
    for (k in which(simplex)) {
      vals <- ecm_unpack(blocks, u, values, ordered_free = TRUE)
      num <- Reduce(`+`, dirichlet_counts(cm, at, blocks[[k]], vals, weights))
      p <- as.numeric(vals[[blocks[[k]]$var]])
      g[offset[k] + seq_len(n[k])] <- unlist(lapply(simplex_rows(blocks[[k]]), \(e) (num[e] - sum(num[e]) * p[e])[-length(e)]))
    }
    hard <- which(free & rep(!easy & !simplex, n))
    for (j in hard) {
      e <- replace(numeric(length(u)), j, h)
      g[j] <- (lp((u + e)[free])$value - lp((u - e)[free])$value) / (2 * h)
    }
    g[free]
  }
  # Variation of the complete-data scores under the posterior distribution of the nodes (the second part of the
  # Louis formula); one pass through the data gives the scores of all parameters
  louis_part <- function(v, weights, h) {
    if (!is.null(adapt) || !all(easy)) return(NULL)
    u <- full(v)
    at <- \(x) ecm_unpack(blocks, x, values, ordered_free = TRUE)
    affine_louis_part(cm, setup, blocks, lapply(groups, \(gr) {
      list(block = gr$block, unit = gr$unit, col = to_v[gr$index], up = at(replace(u, gr$index, u[gr$index] + h)), down = at(replace(u, gr$index, u[gr$index] - h)))
    }), at(u), weights, h, sum(free))
  }
  list(p = sum(free), u0 = u_hat[free], lp = lp, grad = grad, louis_part = louis_part, values_at = values_at, free_of = space$free_of, index = space$index,
    pattern = if (all(easy | simplex) && is.null(adapt)) tryCatch(marginal_pattern(cm, setup, blocks, values, offset, n, free), error = function(e) NULL),
    free = free, freq = setup$freq, plain = is.null(setup$bifactor), adaptive = !is.null(adapt),
    # How many evaluations one gradient takes, and how many numbers the weights have (marginal_curve() uses them to
    # estimate the cost)
    grad_cost = 2 * length(groups) + sum(simplex) + 2 * sum(free & rep(!easy & !simplex, n)),
    # How many evaluations of the marginal posterior one gradient equals: one for the weights, two for each element
    # without a usable identity (covariance matrices, the mean of multi_normal()),
    # and two per group for the rest, where the nodes need not be placed again and the two together are about one
    # seventh
    grad_evals = 1 + 2 * sum(free & rep(!easy & !simplex, n)) + length(groups) / 7,
    n_row = if (is.null(setup$latent)) NULL else as.numeric(setup$n_units) * nrow(setup$nodes))
}

# Which positions of the Hessian of the expected complete-data log-likelihood (weights fixed) may be nonzero:
# two elements appear in the same row of the same declaration. One row of a unit block counts as touching the
# whole unit. Through a class index a row reads another element in every class. Returns the adjacency matrix between the
# free parameters
marginal_pattern <- function(cm, setup, blocks, values, offset, n, free) {
  to_v <- cumsum(free)
  simplex <- vapply(blocks, \(b) b$update == "dirichlet", logical(1))
  # One node of each class
  classes <- if (length(setup$disc_cols) > 0) lapply(which(!duplicated(setup$nodes[, setup$disc_cols, drop = FALSE])), \(q) set_node(setup, values, q)) else list(values)
  by_decl <- list()
  add <- function(k, b, key, decl) {
    cur <- by_decl[[as.character(decl)]] %||% list()
    cur[[length(cur) + 1]] <- list(block = k, key = key)
    by_decl[[as.character(decl)]] <<- cur
  }
  for (k in which(!simplex)) {
    b <- blocks[[k]]
    unit <- b$unit
    e <- cm$elem_of_row[[b$prior_decl]]
    add(k, b, if (is.null(unit)) e else unit[e], b$prior_decl)
    for (ch in b$children) {
      key <- if (isTRUE(ch$dynamic)) vapply(classes, \(v) as.integer(child_at(cm, ch, v)$elem), integer(length(cm$elem_of_row[[ch$decl]]))) else ch$elem
      add(k, b, if (is.null(unit)) key else ch$unit_row, ch$decl)
    }
  }
  p <- sum(free)
  A <- diag(p) > 0
  members <- function(k, id) {
    b <- blocks[[k]]
    e <- if (is.null(b$unit)) id else which(b$unit == id)
    g <- offset[k] + e
    to_v[g[free[g]]]
  }
  for (entries in by_decl) {
    # All rows in the first class, then all rows in the second: a key that is the same in all classes is repeated
    len <- max(vapply(entries, \(x) length(x$key), numeric(1)))
    keys <- vapply(entries, \(x) as.integer(rep_len(x$key, len)), integer(len))
    keys <- unique(matrix(keys, ncol = length(entries)))
    for (r in seq_len(nrow(keys))) {
      idx <- unlist(lapply(seq_along(entries), \(j) if (!is.na(keys[r, j])) members(entries[[j]]$block, keys[r, j])))
      if (length(idx) > 0) A[idx, idx] <- TRUE
    }
  }
  # The elements of one probability vector, and all of them with the parameters of their prior
  at <- lapply(seq_along(blocks), \(k) offset[k] + seq_len(n[k]))
  for (k in which(simplex)) {
    row <- unlist(lapply(seq_along(r <- simplex_rows(blocks[[k]])), \(i) rep(i, length(r[[i]]) - 1L)))
    for (own in split(at[[k]], row)) A[to_v[own[free[own]]], to_v[own[free[own]]]] <- TRUE
    for (l in which(vapply(blocks, \(b) blocks[[k]]$prior_decl %in% vapply(b$children, `[[`, 1L, "decl"), NA))) {
      own <- to_v[at[[k]][free[at[[k]]]]]
      other <- to_v[at[[l]][free[at[[l]]]]]
      A[own, other] <- A[other, own] <- TRUE
    }
  }
  A
}

# Groups of columns: two columns of the same group have no common neighbour, so a whole group is perturbed at
# once and the response of each row comes from only one of the columns
color_columns <- function(A) {
  B <- (A %*% A) > 0
  color <- integer(ncol(A))
  for (j in seq_len(ncol(A))) {
    used <- color[B[, j]]
    k <- 1L
    while (k %in% used) k <- k + 1L
    color[j] <- k
  }
  color
}

# Hessian of the marginal posterior (the identity of Louis 1982):
#   the Hessian of the expected complete-data log-likelihood with the weights fixed (sparse, the gradient is
#     differenced by the groups above)
#   plus, within each class, the variation of the complete-data scores under the posterior distribution of the
#     nodes (the scores are differences of the log weights; the constant of a class does not affect the
#     variation)
# central = TRUE: central differences for the scores (used for standard errors and tests, needed for accuracy in
# the weak directions), with twice as many evaluations of the objective
marginal_hessian_louis <- function(m, u, h = 1e-4, central = FALSE) {
  if (is.null(m$pattern) || !isTRUE(m$plain)) return(NULL)
  o <- m$lp(u)
  W <- o$weights
  if (!is.matrix(W)) return(NULL)
  # Columns linked to many elements (for example a slope shared by all items) are perturbed alone, and their rows
  # are filled in by symmetry; the other columns are grouped after these columns have been taken out
  A <- m$pattern
  hub <- rep(FALSE, m$p)
  color <- color_columns(A)
  repeat {
    j <- which.max(colSums(A))
    if (sum(A[, j]) <= 1) break
    A2 <- A
    A2[j, ] <- FALSE
    A2[, j] <- FALSE
    color2 <- color_columns(A2)
    if (max(color2[!hub & seq_len(m$p) != j]) + sum(hub) + 1 >= max(color[!hub]) + sum(hub)) break
    A <- A2
    hub[j] <- TRUE
    color <- color2
  }
  color[hub] <- 0L
  H <- matrix(0, m$p, m$p)
  column <- function(cols) {
    e <- numeric(m$p)
    e[cols] <- h
    (m$grad(u + e, weights = W) - m$grad(u - e, weights = W)) / (2 * h)
  }
  for (k in seq_len(max(color))) {
    cols <- which(color == k)
    d <- column(cols)
    for (j in cols) H[A[, j], j] <- d[A[, j]]
  }
  for (j in which(hub)) H[, j] <- H[j, ] <- column(j)
  fast <- m$louis_part(u, W, h)
  if (!is.null(fast)) {
    H <- H + fast
    return((H + t(H)) / 2)
  }
  live <- W > 0
  logW <- log(W)
  S <- matrix(0, length(W), m$p)
  for (j in seq_len(m$p)) {
    e <- replace(numeric(m$p), j, h)
    up <- log(m$lp(u + e)$weights)
    s <- if (central) (up - log(m$lp(u - e)$weights)) / (2 * h) else (up - logW) / h
    s[!live | !is.finite(s)] <- 0
    S[, j] <- s
  }
  H <- H + .louis_cross(S, dbl(W), dbl(m$freq %||% rep(1, nrow(W))))
  (H + t(H)) / 2
}

# Mode and curvature: the Hessian uses central differences of the gradient, then a few Newton steps move the
# mode to the mode on the free scale (with the Jacobian)
marginal_hessian_dense <- function(m, u, h = 1e-3) {
  H <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, h)
    (m$grad(u + e) - m$grad(u - e)) / (2 * h)
  }, numeric(m$p))
  (H + t(H)) / 2
}

# Walks out of a saddle point along the direction in which the marginal posterior bends upwards: the step length
# starts at 1 / sqrt(curvature) and is doubled while it still gets higher (at most 6 times).
# The higher of the two directions is taken. In models with sign symmetry both directions are equally high; then
# both points are returned
grid_escape <- function(m, downhill) {
  at <- function(t) {
    v <- m$lp(downhill$at + t * downhill$dir)$value
    if (is.finite(v)) v else -Inf
  }
  t <- 1 / sqrt(downhill$curv)
  up <- at(t)
  down <- at(-t)
  tie <- abs(up - down) <= 1e-9 * (1 + abs(up))
  if (!tie && down > up) t <- -t
  best <- max(up, down)
  for (i in 1:6) {
    nxt <- at(2 * t)
    if (nxt <= best) break
    t <- 2 * t
    best <- nxt
  }
  lapply(if (tie) c(t, -t) else t, \(s) m$values_at(downhill$at + s * downhill$dir))
}
