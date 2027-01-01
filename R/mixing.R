# Two steps that improve Gibbs mixing: MH with Newton proposals, and group moves that leave the likelihood unchanged ----

# ---- MH blocks that share units ---------------------------------------------------
# When the units of several MH blocks match one to one (a[j] and cc[j, ] of the GRM), they are merged into one group and
# proposed together.
# Condition: the same declarations read them, and every row of each declaration falls in the same unit

mh_groups <- function(cm, plan, max_d = 12) {
  ok <- Filter(\(b) is.null(b$own) && (b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))) &&
    length(b$children) > 0 && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1))), plan)
  parts <- lapply(ok, \(b) {
    unit <- b$unit %||% seq_len(b$n_elem)
    list(vars = b$var, blocks = list(b), unit = list(unit), n_unit = max(unit),
      rows = lapply(b$children, \(ch) ch$unit_row %||% ch$elem),
      decls = vapply(b$children, `[[`, integer(1), "decl"))
  })
  groups <- list()
  for (p in parts) {
    hit <- FALSE
    for (g in seq_along(groups)) {
      map <- match_units(groups[[g]], p)
      if (is.null(map)) next
      groups[[g]]$vars <- c(groups[[g]]$vars, p$vars)
      groups[[g]]$blocks <- c(groups[[g]]$blocks, p$blocks)
      groups[[g]]$unit <- c(groups[[g]]$unit, list(map[p$unit[[1]]]))
      hit <- TRUE
      break
    }
    if (!hit) groups <- c(groups, list(p))
  }
  groups <- lapply(groups, \(g) {
    tab <- do.call(rbind, lapply(seq_along(g$vars), \(i) {
      b <- g$blocks[[i]]
      e <- which(rep_len(b$free %||% TRUE, b$n_elem))
      data.frame(var = i, elem = e, unit = g$unit[[i]][e])
    }))
    if (nrow(tab) == 0) return(NULL)
    tab$pos <- stats::ave(tab$unit, tab$unit, FUN = seq_along)
    g$tab <- tab
    g$D <- max(tab$pos)
    g
  })
  groups <- Filter(Negate(is.null), groups)
  names(groups) <- vapply(groups, \(g) paste(g$vars, collapse = "+"), character(1))
  # The Hessian needs D^2 / 2 evaluations; units that are too large are left to the random walk
  Filter(\(g) g$D <= max_d, groups)
}

# After the first quarter of the burn-in, compute the negative Hessian at the current state every n_burn / 20 sweeps
# and use the mean of the last 8.
# No more updates after the burn-in. Groups whose median acceptance rate in the second half of the burn-in is below 0.3
# go back to the random walk
newton_learn <- function(cm, state, it, n_burn) {
  every <- max(n_burn %/% 20, 10)
  start <- n_burn %/% 4
  for (i in seq_along(state$groups)) {
    g <- state$groups[[i]]
    if (it == n_burn) {
      active <- tabulate(g$tab$unit, g$n_unit) > 0
      if (!is.null(g$L) && isTRUE(g$tries > 0) && stats::median(g$acc[active] / g$tries) < 0.3) g$L <- NULL
    } else if (it >= start && (it - start) %% every == 0) {
      g <- group_resize(g, state$step)
      u <- group_free(g, state$values)
      g$P <- utils::tail(c(g$P, list(group_curvature(cm, g, state$values, u))), 8)
      g <- group_whiten(g)
      g$L <- curvature_chol(g, Reduce(`+`, g$P) / length(g$P))
      if (is.null(g$acc) || it <= n_burn %/% 2) {
        g$acc <- numeric(g$n_unit)
        g$tries <- 0
      }
    }
    state$groups[[i]] <- g
  }
  state
}

# Turns the unit numbers of p into the unit numbers of g; NULL when they do not match one to one
match_units <- function(g, p) {
  if (g$n_unit != p$n_unit || !setequal(g$decls, p$decls)) return(NULL)
  map <- rep(NA_integer_, p$n_unit)
  for (i in seq_along(p$decls)) {
    a <- g$rows[[match(p$decls[i], g$decls)]]
    b <- p$rows[[i]]
    if (!identical(is.na(a), is.na(b))) return(NULL)
    pairs <- unique(cbind(a, b)[!is.na(a), , drop = FALSE])
    if (anyDuplicated(pairs[, 1]) || anyDuplicated(pairs[, 2])) return(NULL)
    old <- map[pairs[, 2]]
    if (any(!is.na(old) & old != pairs[, 1])) return(NULL)
    map[pairs[, 2]] <- pairs[, 1]
  }
  if (anyNA(map) || anyDuplicated(map)) return(NULL)
  as.integer(map)
}

# The coordinates in the group are divided by size: an element without a range uses its conditional standard deviation
# (converted from the step size of the random walk), so that the step of the differences and the lower limit of the
# curvature do not depend on the unit of the data. On the log and logit scales size is 1. Curvatures already stored are
# converted along
group_resize <- function(g, step) {
  old <- g$tab$size %||% rep(1, nrow(g$tab))
  size <- old
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    if (is_linear(g$blocks[[i]])) size[r] <- step[[g$vars[i]]][g$tab$elem[r]] / rw_best
  }
  g$tab$size <- size
  if (!is.null(g$A)) {
    at <- cbind(g$tab$unit, g$tab$pos)
    ratio <- matrix(1, g$n_unit, g$D)
    ratio[at] <- old / size
    for (k in seq_len(g$D)) {
      g$A[, , k] <- g$A[, , k] * ratio
      g$A_inv[, k, ] <- g$A_inv[, k, ] / ratio
    }
    return(g)
  }
  if (length(g$P) > 0 && !identical(old, size)) {
    ratio <- matrix(1, g$n_unit, g$D)
    ratio[cbind(g$tab$unit, g$tab$pos)] <- size / old
    g$P <- lapply(g$P, \(P) {
      for (i in seq_len(g$D)) for (j in seq_len(g$D)) P[, i, j] <- P[, i, j] * ratio[, i] * ratio[, j]
      P
    })
  }
  g
}

# When covariates are not centred, intercept and slope are highly correlated (0.999999 when x is the year), and
# differences in the original coordinates do not show that very small eigenvalue.
# So when the correlation is high, change the coordinates: u = A w, where the curvature estimated so far is the identity
# matrix in w; later it is measured again in w and the coordinates are changed again.
# Only elements without a range are mixed. Ordinary models do not need it, and A is NULL
group_whiten <- function(g) {
  if (g$D == 1) return(g)
  line <- matrix(FALSE, g$n_unit, g$D)
  line[cbind(g$tab$unit, g$tab$pos)] <- vapply(g$blocks, is_linear, logical(1))[g$tab$var]
  units <- which(rowSums(line) > 1)
  if (length(units) == 0) return(g)
  P <- Reduce(`+`, g$P) / length(g$P)
  M <- array(rep(diag(g$D), each = g$n_unit), dim(P))
  M_inv <- M
  worst <- 1
  for (j in units) {
    at <- which(line[j, ])
    Q <- matrix(P[j, at, at], length(at))
    if (!all(is.finite(Q)) || any(diag(Q) <= 0)) next
    s <- 1 / sqrt(diag(Q))
    e <- eigen(Q * outer(s, s), symmetric = TRUE)
    lam <- floor_eigen(e$values)
    worst <- min(worst, lam / max(lam))
    # Symmetric square root: u = V lam^(-1/2) w
    M[j, at, at] <- s * e$vectors %*% diag(1 / sqrt(lam), length(at))
    M_inv[j, at, at] <- t(t(diag(sqrt(lam), length(at)) %*% t(e$vectors)) / s)
  }
  if (is.null(g$A) && worst > 1e-3) return(g)
  times <- function(a, b) {
    out <- array(0, dim(a))
    for (i in seq_len(g$D)) for (k in seq_len(g$D)) for (l in seq_len(g$D)) out[, i, k] <- out[, i, k] + a[, i, l] * b[, l, k]
    out
  }
  g$A <- if (is.null(g$A)) M else times(g$A, M)
  g$A_inv <- if (is.null(g$A_inv)) M_inv else times(M_inv, g$A_inv)
  Mt <- aperm(M, c(1, 3, 2))
  g$P <- lapply(g$P, \(P) times(Mt, times(P, M)))
  g
}

# Lower limit of the eigenvalues. Small positive eigenvalues are real; negative ones and 0 are replaced by one millionth
# of the largest
floor_eigen <- function(e) {
  top <- max(e, 1e-6)
  ifelse(e > top * 1e-9, e, top * 1e-6)
}

# Multiplies the coordinates by the own matrix of each unit (in the row order of g$tab)
group_turn <- function(g, A, u) {
  at <- cbind(g$tab$unit, g$tab$pos)
  U <- matrix(0, g$n_unit, g$D)
  U[at] <- u
  out <- 0
  for (k in seq_len(g$D)) out <- out + matrix(A[, , k], g$n_unit) * U[, k]
  out[at]
}

# The coordinates of the group back to values on the unbounded scale
group_raw <- function(g, u) {
  if (!is.null(g$A)) u <- group_turn(g, g$A, u)
  if (is.null(g$tab$size)) u else u * g$tab$size
}

# The values of a group on the unbounded scale (in the row order of g$tab), and putting them back
group_free <- function(g, values) {
  u <- numeric(nrow(g$tab))
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    e <- g$tab$elem[r]
    u[r] <- to_free(values[[g$vars[i]]][e], sup_at(g$blocks[[i]]$support, e)) / (g$blocks[[i]]$size[e] %||% 1)
  }
  if (!is.null(g$tab$size)) u <- u / g$tab$size
  if (is.null(g$A)) u else group_turn(g, g$A_inv, u)
}

# take: write back only these elements (the units that were accepted)
group_set <- function(g, values, u, take = TRUE) {
  u <- group_raw(g, u)
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i & take
    e <- g$tab$elem[r]
    values[[g$vars[i]]][e] <- from_free(u[r] * (g$blocks[[i]]$size[e] %||% 1), sup_at(g$blocks[[i]]$support, e))
  }
  values
}

# The order constraint of each unit (-Inf when violated)
group_order <- function(cm, g, values) {
  out <- numeric(g$n_unit)
  for (i in seq_along(g$vars)) {
    b <- g$blocks[[i]]
    if (is.null(cm$ordered[[b$var]])) next
    own <- b$unit %||% seq_len(b$n_elem)
    pen <- order_penalty(cm, b, values[[b$var]])
    to <- g$unit[[i]][match(seq_along(pen), own)]
    out[to] <- out[to] + pen
  }
  out
}

# The prior of each unit (order constraint included)
group_prior <- function(cm, g, values) {
  out <- group_order(cm, g, values)
  for (i in seq_along(g$vars)) {
    k <- g$blocks[[i]]$prior_decl
    out <- out + sum_by(decl_loglik(cm, k, values), g$unit[[i]][cm$elem_of_row[[k]]], g$n_unit)
  }
  out
}

# The log conditional density of each unit on the unbounded scale: the priors of the blocks and the Jacobian, plus the
# child declarations (computed only once)
group_logtarget <- function(cm, g, values, u) {
  raw <- group_raw(g, u)
  values <- group_set(g, values, u)
  out <- group_prior(cm, g, values)
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    out <- out + sum_by(log_jacobian(raw[r], g$blocks[[i]]$support), g$tab$unit[r], g$n_unit)
  }
  for (i in seq_along(g$decls)) {
    out <- out + loglik_by(cm, g$decls[i], values, g$rows[[i]], g$n_unit)
  }
  out
}

# Gradient by forward differences (units × positions). The same position moves in all units at once, so it takes D + 1
# evaluations.
# The differences only decide the centre of the proposal, which is a deterministic function of the current state, so
# they do not affect the correctness of the MH step
group_gradient <- function(cm, g, values, u, h = 1e-4) {
  fused <- group_score(cm, g, values, u)
  if (!is.null(fused)) return(fused)
  f0 <- group_logtarget(cm, g, values, u)
  G <- matrix(0, g$n_unit, g$D)
  for (k in seq_len(g$D)) {
    v <- u + h * (g$tab$pos == k)
    d <- (group_logtarget(cm, g, values, v) - f0) / h
    d[!is.finite(d)] <- 0
    G[, k] <- d
  }
  list(f = f0, G = G)
}

# Categorical likelihoods (partial credit, nominal logit, GRM): the value and the gradient are computed in one pass over
# the data (.score_by of src/expr.cpp).
# The prior, the order constraint and the Jacobian have only as many elements as there are parameters and still use
# differences. Returns NULL when any child declaration does not qualify
group_score <- function(cm, g, values, u, h = 1e-6) {
  if (!all(vapply(g$decls, \(k) has_score(cm, k), logical(1)))) return(NULL)
  own <- function(u, values) {
    raw <- group_raw(g, u)
    out <- group_prior(cm, g, values)
    for (i in seq_along(g$vars)) {
      r <- g$tab$var == i
      out <- out + sum_by(log_jacobian(raw[r], g$blocks[[i]]$support), g$tab$unit[r], g$n_unit)
    }
    out
  }
  at <- lapply(seq_len(g$D), \(k) u + h * (g$tab$pos == k))
  base <- group_set(g, values, u)
  moved <- lapply(at, \(v) group_set(g, values, v))
  f <- own(u, base)
  G <- matrix(0, g$n_unit, g$D)
  for (k in seq_len(g$D)) G[, k] <- (own(at[[k]], moved[[k]]) - f) / h
  for (i in seq_along(g$decls)) {
    s <- score_by(cm, g$decls[i], base, moved, h, g$rows[[i]], g$n_unit)
    if (is.null(s)) return(NULL)
    f <- f + s[, 1]
    G <- G + s[, -1, drop = FALSE]
  }
  G[!is.finite(G)] <- 0
  list(f = f, G = G)
}

# The negative Hessian (units × D × D); positions that do not exist get the identity matrix.
# Elements without a range move by 0.01 conditional standard deviations (the coordinates are already divided by it), the
# others by 0.001 on the log scale
group_curvature <- function(cm, g, values, u) {
  f0 <- group_logtarget(cm, g, values, u)
  h <- ifelse(vapply(g$blocks, is_linear, logical(1))[g$tab$var], 0.01, 0.001)
  if (is.null(g$tab$size)) h[] <- 0.001
  H <- matrix(1, g$n_unit, g$D)
  H[cbind(g$tab$unit, g$tab$pos)] <- h
  bump <- lapply(seq_len(g$D), \(k) h * (g$tab$pos == k))
  fi <- lapply(bump, \(b) group_logtarget(cm, g, values, u + b))
  P <- array(0, c(g$n_unit, g$D, g$D))
  for (i in seq_len(g$D)) for (j in seq_len(i)) {
    fij <- if (i == j) {
      group_logtarget(cm, g, values, u - bump[[i]]) + fi[[i]] - 2 * f0
    } else group_logtarget(cm, g, values, u + bump[[i]] + bump[[j]]) - fi[[i]] - fi[[j]] + f0
    P[, i, j] <- P[, j, i] <- -fij / (H[, i] * H[, j])
  }
  P
}

# Average the precision of each unit, correct it to positive definite, and give the Cholesky factor L (P = L L').
# absolute = TRUE (the Newton step of ECM): negative eigenvalues take their absolute value, so the step is on the scale
# of the size of the curvature. If they were replaced by a very small positive number, the step would be a million times
# larger, still too far after 20 halvings, so nothing would move and it would look like convergence
curvature_chol <- function(g, P, absolute = FALSE) {
  size <- tabulate(g$tab$unit, g$n_unit)
  if (g$D == 1) {
    p <- P[, 1, 1]
    if (absolute) p <- abs(p)
    p[size < 1 | !is.finite(p) | p < 1e-6] <- 1
    return(array(sqrt(p), dim(P)))
  }
  L <- array(0, dim(P))
  for (j in seq_len(g$n_unit)) {
    d <- size[j]
    A <- diag(1, g$D)
    if (d > 0) {
      M <- matrix(P[j, seq_len(d), seq_len(d)], d)
      if (all(is.finite(M))) {
        # The units of the elements can differ a lot: first scale the diagonal to 1, so that the lower limit of the eigenvalues
        # does not depend on the units
        s <- if (absolute) sqrt(abs(diag(M))) else rep(1, d)
        s[s == 0] <- 1
        e <- eigen(M / outer(s, s), symmetric = TRUE)
        if (absolute) e$values <- abs(e$values)
        # Small positive eigenvalues can be trusted only when the unit of the coordinates is the conditional standard deviation
        lam <- if (absolute || is.null(g$tab$size)) pmax(e$values, max(e$values, 1e-6) * 1e-6) else floor_eigen(e$values)
        A[seq_len(d), seq_len(d)] <- e$vectors %*% (lam * t(e$vectors)) * outer(s, s)
      }
    }
    L[j, , ] <- t(chol(A))
  }
  L
}

# Solves L x = b and L' x = b for all units at once (b is units × D)
solve_lower <- function(L, b) {
  for (i in seq_len(ncol(b))) {
    for (k in seq_len(i - 1)) b[, i] <- b[, i] - L[, i, k] * b[, k]
    b[, i] <- b[, i] / L[, i, i]
  }
  b
}

solve_upper <- function(L, b) {
  for (i in rev(seq_len(ncol(b)))) {
    for (k in seq_len(ncol(b))[seq_len(ncol(b)) > i]) b[, i] <- b[, i] - L[, k, i] * b[, k]
    b[, i] <- b[, i] / L[, i, i]
  }
  b
}

# Proposal u' = u + P^-1 g(u) + L'^-1 e. When the target is exactly a normal with precision P, this is a direct draw
# from the conditional distribution
newton_step <- function(cm, g, state) {
  L <- g$L
  at <- cbind(g$tab$unit, g$tab$pos)
  u <- group_free(g, state$values)
  cur <- group_gradient(cm, g, state$values, u)
  shift <- solve_upper(L, solve_lower(L, cur$G))
  e <- matrix(0, g$n_unit, g$D)
  e[at] <- stats::rnorm(nrow(at))
  move <- shift + solve_upper(L, e)
  u_new <- u + move[at]
  new <- group_gradient(cm, g, state$values, u_new)
  # Standardised residual of the reverse move: L' (u - u' - P^-1 g(u'))
  back <- -move - solve_upper(L, solve_lower(L, new$G))
  r <- matrix(0, g$n_unit, g$D)
  for (i in seq_len(g$D)) for (k in i:g$D) r[, i] <- r[, i] + L[, k, i] * back[, k]
  have <- matrix(0, g$n_unit, g$D)
  have[at] <- 1
  active <- rowSums(have) > 0
  vals_new <- group_set(g, state$values, u_new)
  bad_open <- logical(g$n_unit)
  for (ii in seq_along(g$vars)) {
    rr <- g$tab$var == ii
    bad_ii <- !in_open_support(vals_new[[g$vars[ii]]][g$tab$elem[rr]], g$blocks[[ii]]$support)
    if (any(bad_ii)) bad_open[g$tab$unit[rr][bad_ii]] <- TRUE
  }
  log_ratio <- new$f - cur$f - rowSums(r^2 * have) / 2 + rowSums(e^2) / 2
  accept <- active & !bad_open & is.finite(new$f) & (log(stats::runif(g$n_unit)) < log_ratio)
  accept[is.na(accept)] <- FALSE
  take <- accept[g$tab$unit]
  u[take] <- u_new[take]
  state$values <- group_set(g, state$values, u, take)
  i <- match(paste(g$vars, collapse = "+"), names(state$groups))
  state$groups[[i]]$acc <- g$acc + accept
  state$groups[[i]]$tries <- g$tries + 1
  for (i in seq_along(g$vars)) {
    v <- g$vars[i]
    r <- g$tab$var == i
    state$accepted[[v]][g$tab$elem[r]] <- state$accepted[[v]][g$tab$elem[r]] + take[r]
    state$tries[[v]][g$tab$elem[r]] <- state$tries[[v]][g$tab$elem[r]] + 1
  }
  state
}

# Groups with changed coordinates (group_whiten()) make one more random walk step along each new coordinate. When the
# chain is far from the mode, Newton proposals are not accepted, and the one-by-one random walk cannot get through the
# long thin ridge; this step can. The step size is 2.4 times the conditional standard deviation of the new coordinate
# and does not change after the burn-in
turned_step <- function(cm, g, state) {
  u <- group_free(g, state$values)
  f <- group_logtarget(cm, g, state$values, u)
  P <- Reduce(`+`, g$P) / length(g$P)
  for (k in seq_len(g$D)) {
    on <- g$tab$pos == k & vapply(g$blocks, is_linear, logical(1))[g$tab$var]
    if (!any(on)) next
    p <- P[, k, k]
    size <- rw_best / sqrt(ifelse(is.finite(p) & p > 0, p, 1))
    u_new <- u
    u_new[on] <- u[on] + (size * stats::rnorm(g$n_unit))[g$tab$unit[on]]
    f_new <- group_logtarget(cm, g, state$values, u_new)
    accept <- is.finite(f_new) & log(stats::runif(g$n_unit)) < f_new - f
    accept[is.na(accept)] <- FALSE
    u[accept[g$tab$unit]] <- u_new[accept[g$tab$unit]]
    f[accept] <- f_new[accept]
  }
  state$values <- group_set(g, state$values, u)
  state
}

# ---- Group moves that leave the likelihood unchanged (Liu & Sabatti, 2000) -----------
# Shift: t + delta. Shear: t + delta * w, where w is another variable of the same length. In both, the companion
# variables v get k * delta added, where k is 1, -1 or another variable that does not move. Scaling: t * exp(kappa),
# the companion variables are multiplied by exp(s * kappa), where s is -1 or 1.
# The expressions decide the direction: it must be visible from every declaration that reads these variables that the
# likelihood does not change (R/invariance.R). When it is not, the move
# is not made, so along the orbit only the priors remain in the target.
# When the target is quadratic, draw directly from a normal; otherwise draw delta or kappa by slice sampling (Neal, 2003)
#
# For the joint move of weakly linked groups, the step of the numerical differences that give the information
# (link_directions()) follows the size of the variable (trial_sizes()), so that it suits any unit of the data

group_moves <- function(cm, plan) {
  warn_narrow_spike(cm, plan)
  sizes <- trial_sizes(cm, plan)
  # lasso blocks do not move: their augmentation variable tau2 is kept across sweeps, and a move would break the relation
  # between the two
  cont <- Filter(\(b) b$update %in% c("mh", "normal", "gamma", "invgamma", "coef", "scale", "curve") &&
    length(b$mvn_children) == 0 && is.null(b$cut) && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1))), plan)
  readers <- lapply(plan, \(b) vapply(c(b$children, b$mvn_children), `[[`, integer(1), "decl"))
  out <- list()
  seen <- character()
  # Those with many elements are tried as t first. Shifting b along with theta and the other way round are the same orbit,
  # so only one is kept
  for (t in cont[order(-vapply(cont, `[[`, numeric(1), "n_elem"))]) {
    if (!all(is.infinite(t$support)) || t$n_elem < 10 || length(t$children) == 0 || !all(t$free %||% TRUE)) next
    if (length(dim(cm$values[[t$var]])) > 1) next
    others <- setdiff(names(readers)[vapply(readers, \(r) any(r %in% readers[[t$var]]), logical(1))], t$var)
    near <- cont[intersect(names(cont), others)]
    along <- Filter(\(w) length(cm$values[[w]]) == t$n_elem && length(dim(cm$values[[w]])) < 2, names(near))
    kinds <- c(list(list(type = "shift"), list(type = "scale")), lapply(along, \(w) list(type = "shear", by = w)))
    for (kind in kinds) {
      move <- find_move(cm, plan, t, near[setdiff(names(near), kind$by)], others, readers, kind, sizes)
      if (is.null(move)) next
      moved <- c(t$var, names(move$coef))
      orbit <- paste(c(move$type, sort(moved), move$by), collapse = " ")
      if (orbit %in% seen) next
      seen <- c(seen, orbit)
      move$priors <- vapply(plan[moved], `[[`, integer(1), "prior_decl")
      move$n_scaled <- t$n_elem + sum(vapply(names(move$coef), \(v)
        if (move$type == "scale") move$coef[[v]] * sum(rep_len(plan[[v]]$free %||% TRUE, plan[[v]]$n_elem)) else 0, numeric(1)))
      move$quadratic <- is_quadratic(cm, plan, move)
      move$size <- move_size(cm, plan, move)
      out <- c(out, list(move), carry_means(cm, plan, move))
    }
  }
  out
}

# Spike and slab prior (lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))): when the spike is much too narrow compared
# with the slab, Gibbs can switch only when lam happens to fall within the width of the spike; gam stays near its
# starting value and the inclusion probabilities are wrong. An enumerated gam is integrated out by ECM and does not
# have this problem
warn_narrow_spike <- function(cm, plan, ratio = 1e3) {
  for (b in plan) {
    if (!b$update %in% c("normal", "mh", "coef", "curve")) next
    d <- cm$ir$decls[[b$prior_decl]]
    if (d$dist != "dnorm") next
    on <- Filter(\(v) is_discrete_var(cm, v), intersect(all.vars(jaba.graph::ir_dist_args(d)$sd), names(plan)))
    for (g in on) {
      s2 <- vapply(range(plan[[g]]$levels), \(l) {
        v <- cm$values
        v[[g]][] <- l
        max(decl_args(cm, b$prior_decl, v)$sd)^2
      }, numeric(1))
      if (isTRUE(max(s2) > ratio * min(s2))) {
        warning(sprintf(paste0("jaba: the prior variance of `%s` is %.3g times larger for one value of `%s` than for the other. ",
          "With such a narrow spike the Gibbs sampler rarely changes `%s`, and its probabilities can be wrong. ",
          "Use a wider spike (a variance ratio of at most %g)"), b$var, max(s2) / min(s2), g, g, ratio), call. = FALSE)
      }
    }
  }
  invisible()
}

# The companion variables of one kind of move: first list, separately for each declaration that reads t, the
# combinations that leave it unchanged, then join them on the shared variables,
# and finally check all declarations involved. Those that move fewer variables are tried first
find_move <- function(cm, plan, t, near, others, readers, kind, sizes = list(), max_try = 1000) {
  opts <- lapply(near, \(b) move_options(cm, b, others, t$var, kind$type))
  base <- list(type = kind$type, t = t$var, by = kind$by, sizes = sizes)
  as_move <- function(idx) {
    coef <- lapply(names(idx), \(v) opts[[v]][[idx[[v]]]])
    names(coef) <- names(idx)
    move <- base
    move$coef <- coef[unlist(idx) > 1]
    move$decls <- sort(unique(unlist(readers[c(t$var, names(move$coef))])))
    move
  }
  found <- NULL
  for (k in readers[[t$var]]) {
    vs <- names(near)[vapply(names(near), \(v) k %in% readers[[v]], logical(1))]
    if (length(vs) == 0 || prod(lengths(opts[vs])) > max_try) return(NULL)
    grid <- expand.grid(lapply(opts[vs], seq_along))
    ok <- vapply(seq_len(nrow(grid)), \(i) {
      move <- as_move(as.list(grid[i, , drop = FALSE]))
      if (length(move$coef) == 0 || moves_multiplier(move)) return(FALSE)
      move$decls <- k
      move_invariant(cm, move)
    }, logical(1))
    if (!any(ok)) return(NULL)
    found <- if (is.null(found)) grid[ok, , drop = FALSE] else merge(found, grid[ok, , drop = FALSE])
    if (nrow(found) == 0) return(NULL)
  }
  found <- found[order(rowSums(found > 1)), , drop = FALSE]
  for (i in seq_len(min(nrow(found), 50))) {
    move <- as_move(as.list(found[i, , drop = FALSE]))
    if (!moves_multiplier(move) && move_invariant(cm, move)) return(move)
  }
  NULL
}

# A variable used in the coefficient moves itself: then it is not a plain shift and is not accepted
moves_multiplier <- function(move) {
  moved <- c(move$t, names(move$coef))
  any(vapply(move$coef, \(k) is.list(k) && k$var %in% moved, logical(1))) || isTRUE(move$by %in% moved)
}

# The possible coefficients of a companion variable. The first is always 0 (does not move)
move_options <- function(cm, b, others, t, type) {
  if (type == "scale") {
    if (all(is.infinite(b$support)) || (b$support[1] == 0 && is.infinite(b$support[2]))) return(list(0, -1, 1))
    return(list(0))
  }
  if (!all(is.infinite(b$support))) return(list(0))
  opts <- list(0, 1, -1)
  x <- cm$values[[b$var]]
  for (w in setdiff(others, c(b$var, t))) {
    m <- length(cm$values[[w]])
    if (m %in% c(1, length(x)) || identical(m, dim(x)[1])) {
      opts <- c(opts, list(list(var = w, sign = 1)), list(list(var = w, sign = -1)))
    }
  }
  opts
}

# When the coefficient is w, it is matched in order to the elements of v (the length of w is 1, the length of v or the
# first dimension of v; all follow the recycling rule of R)
apply_move <- function(move, values, delta) {
  new <- values
  if (move$type != "scale") {
    new[[move$t]][] <- values[[move$t]] + delta * (if (is.null(move$by)) 1 else as.vector(values[[move$by]]))
    for (v in names(move$coef)) {
      k <- move$coef[[v]]
      k <- if (is.list(k)) k$sign * rep_len(as.vector(values[[k$var]]), length(values[[v]])) else k
      new[[v]][] <- as.vector(values[[v]]) + k * delta * (move$mask[[v]] %||% 1)
    }
  } else {
    new[[move$t]][] <- values[[move$t]] * exp(delta)
    for (v in names(move$coef)) new[[v]][] <- values[[v]] * exp(move$coef[[v]] * delta)
  }
  new
}

# For variables without a range: how large a perturbation must be to show a change in the log density without being so
# large that only rounding error is left: a power of 10, unchanged when 1 is suitable
trial_sizes <- function(cm, plan) {
  out <- list()
  for (b in plan) {
    x <- cm$values[[b$var]]
    if (!b$update %in% c("mh", "normal", "coef", "curve") || !all(is.infinite(b$support)) || length(b$children) == 0) next
    decls <- unique(vapply(b$children, `[[`, integer(1), "decl"))
    ll <- function(v) unlist(lapply(decls, \(k) decl_loglik(cm, k, v)))
    a <- ll(cm$values)
    ok <- is.finite(a)
    z <- 0.3 * cos(2.4 * seq_along(x) + 0.4)
    change <- function(size) {
      values <- cm$values
      values[[b$var]][] <- as.vector(x) + size * z
      max(abs(ll(values) - a)[ok], 0)
    }
    size <- 1
    d <- change(1)
    if (!any(ok) || !is.finite(d)) next
    low <- 1e-4 * (1 + max(abs(a[ok])))
    while (is.finite(d) && d < low && size < 1e20) d <- change(size <- size * 10)
    if (size == 1) while (is.finite(d) && d > 1e6 && size > 1e-20) d <- change(size <- size / 10)
    if (is.finite(d) && size != 1 && size < 1e20) out[[b$var]] <- size
  }
  out
}

# The factor for the width of the slice sampler: changed (by powers of 10) only when, near the starting values, the
# target along the orbit changes too little or too much over the default width
move_size <- function(cm, plan, move, values = cm$values) {
  if (move$type == "scale") return(1)
  f <- move_target(cm, plan, move, values)
  w <- move_width(move, values)
  f0 <- f(0)
  drop_at <- function(s) {
    d <- f0 - c(f(s * w), f(-s * w))
    if (all(is.finite(d))) max(abs(d)) else Inf
  }
  if (!is.finite(f0)) return(1)
  size <- 1
  while (drop_at(size) < 1e-3 && size < 1e20) size <- size * 10
  if (size > 1) return(if (size < 1e20) size * 10 else 1)
  while (drop_at(size) > 1e5 && size > 1e-20) size <- size / 10
  size
}

# The log density along the orbit (up to a constant): the priors of the moved variables, plus the Jacobian for scaling.
# Returns a function of delta: one move asks for several values of delta, and the prior arguments and truncation that do
# not read a moved variable are computed only once
move_target <- function(cm, plan, move, values) {
  moved <- c(move$t, names(move$coef))
  priors <- lapply(move$priors, \(k) {
    d <- cm$ir$decls[[k]]
    slow <- \(new) sum(decl_loglik(cm, k, new))
    if (is.null(dist_table[[d$dist]]) || cm$families[[k]]$type %in% c("logit", "probit") || any(all.vars(d$rhs) %in% moved)) return(slow)
    entry <- dist_entry(d$dist)
    args <- decl_args(cm, k, values)
    if (!d$truncated) return(\(new) sum(entry$logd(decl_target(cm, k, new), args)))
    b <- decl_bounds(cm, k, values)
    mass <- log_trunc_mass(entry, b, args)
    \(new) {
      x <- decl_target(cm, k, new)
      out <- entry$logd(x, args) - mass
      out[!(x >= b$lower & x <= b$upper)] <- -Inf
      sum(out)
    }
  })
  ordered <- intersect(moved, names(cm$ordered))
  function(delta) {
    new <- apply_move(move, values, delta)
    out <- if (move$type == "scale") move$n_scaled * delta else 0
    for (f in priors) out <- out + f(new)
    for (v in ordered) out <- out + sum(order_penalty(cm, plan[[v]], new[[v]]))
    out
  }
}

# For shifts and shears, when the priors of all moved variables are normal without truncation, the target along the
# orbit is quadratic.
# A variable with an order constraint counts only when the whole stretch is shifted together. Only the expressions are
# looked at
is_quadratic <- function(cm, plan, move) {
  if (move$type == "scale") return(FALSE)
  normal <- vapply(move$priors, \(k) cm$ir$decls[[k]]$dist == "dnorm" && !cm$ir$decls[[k]]$truncated, logical(1))
  if (!all(normal)) return(FALSE)
  moved <- c(move$t, names(move$coef))
  if (!all(vapply(move$priors, \(k) {
    a <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])
    affine_in(a$mean, moved) && !reads_any(a$sd, moved)
  }, logical(1)))) return(FALSE)
  # Shifting the whole stretch together does not violate the order
  whole <- \(v) if (v == move$t) is.null(move$by) else is.numeric(move$coef[[v]]) && is.null(move$mask[[v]])
  all(vapply(intersect(moved, names(cm$ordered)), whole, logical(1)))
}

# When theta is shifted, take along the parameter read by its prior mean (the group means). Elements fixed by fix() do
# not move.
# When only theta is shifted, the prior of every group holds it back and it can move only a little at a time. When the
# means go along, only the fixed group still holds it back.
# A shift in any direction is a valid move and the target includes the priors of everything moved, so no invariance
# beyond that of the likelihood is needed
carry_means <- function(cm, plan, move) {
  if (move$type != "shift") return(NULL)
  k0 <- plan[[move$t]]$prior_decl
  d <- cm$ir$decls[[k0]]
  if (d$dist != "dnorm" || d$truncated) return(NULL)
  vars <- Filter(\(v) {
    b <- plan[[v]]
    b$update %in% c("normal", "mh", "coef", "curve") && all(is.infinite(b$support)) && is.null(b$cut) && !v %in% c(names(cm$ordered), names(move$coef)) &&
      length(b$mvn_children) == 0 && length(b$children) == 1 && b$children[[1]]$decl == k0
  }, intersect(all.vars(jaba.graph::ir_dist_args(d)$mean), names(plan)))
  # The mean must follow the shift exactly (a regression coefficient does not)
  vars <- Filter(\(v) mean_follows(cm, jaba.graph::ir_dist_args(d)$mean, v), vars)
  if (length(vars) != 1) return(NULL)
  move$coef[[vars]] <- 1
  move$mask <- stats::setNames(list(as.numeric(free_mask(cm, vars, length(cm$values[[vars]])))), vars)
  move$priors <- c(move$priors, stats::setNames(plan[[vars]]$prior_decl, vars))
  move$quadratic <- is_quadratic(cm, plan, move)
  move$size <- move_size(cm, plan, move)
  list(move)
}

move_draw <- function(cm, plan, move, values) {
  target <- move_target(cm, plan, move, values)
  if (isTRUE(move$quadratic)) {
    # f(-1), f(0) and f(1) determine the quadratic, and the normal is drawn directly. The spacing must be near the standard
    # deviation: when it is too short, only rounding error is left; when it is too long, the quadratic term is too large and
    # the linear term (the position of the mean) is lost in rounding
    step <- 1
    for (k in 1:40) {
      f <- vapply(c(-1, 0, 1) * step, target, numeric(1))
      prec <- 2 * f[2] - f[1] - f[3]
      if (!is.finite(prec)) step <- step / 1000 else
        if (abs(prec) <= 1e-6 * (1 + abs(f[2]))) step <- step * 10 else
        if (abs(prec) > 1e4) step <- step / sqrt(abs(prec)) else break
    }
    if (is.finite(prec) && prec > 0) {
      delta <- step * ((f[3] - f[1]) / 2 / prec + stats::rnorm(1) / sqrt(prec))
      return(enforce_fixed(cm, apply_move(move, values, delta)))
    }
  }
  delta <- slice_draw(target, move_width(move, values) * (move$size %||% 1))
  enforce_fixed(cm, apply_move(move, values, delta))
}

# The width of the slice sampler (not yet multiplied by size)
move_width <- function(move, values) {
  w <- 3 / sqrt(length(values[[move$t]]))
  if (is.null(move$by)) return(w)
  by <- sqrt(mean(values[[move$by]]^2))
  if (by > 0) w / by else w
}

# One-dimensional slice sampling starting from 0 (stepping out plus shrinkage)
slice_draw <- function(f, width, max_out = 20) {
  f_na <- \(x) { y <- f(x); if (is.na(y)) -Inf else y }
  level <- f_na(0) - stats::rexp(1)
  # The density at the current state is 0: there is no slice to draw from, so do not move
  if (!is.finite(level)) return(0)
  lo <- -width * stats::runif(1)
  hi <- lo + width
  left <- floor(max_out * stats::runif(1))
  right <- max_out - 1 - left
  while (left > 0 && f_na(lo) > level) { lo <- lo - width; left <- left - 1 }
  while (right > 0 && f_na(hi) > level) { hi <- hi + width; right <- right - 1 }
  repeat {
    x <- stats::runif(1, lo, hi)
    if (f_na(x) > level) return(x)
    if (x < 0) lo <- x else hi <- x
    if (hi - lo < 1e-14 * width) return(0)
  }
}

# ---- Weakly linked groups move together -----------------------------------------------------
# The groups of a multiple-group model are linked by common items. When the link is weak, the abilities and means of some
# groups, together with the items answered mainly by them, can drift together while the likelihood hardly changes, and
# block-by-block Gibbs is very slow in this direction.
#
# Given the shifts x of the groups (its length is the number of groups), item u moves by the information-weighted mean
# w_u = sum_g I_gu x_g / I_.u, and the quadratic approximation of the change in likelihood is
# Q(x) = sum_gu I_gu (x_g - w_u)^2, where I_gu is the information of group g about ability in item u.
# The precision of the means given the abilities is M = diag(number of persons / variance). The small eigenvalues of
# Q x = lambda M x are the slow directions.
# During the burn-in the directions are computed from the information at that time and the step sizes are tuned; after
# that they are fixed, so this is a valid (one-dimensional random walk) MH step.

link_setup <- function(cm, plan, moves, max_dirs = 3) {
  for (m in moves) {
    if (is.null(m$mask) || length(m$mask) != 1 || !is.null(cm$ordered[[m$t]])) next
    v <- names(m$mask)
    t <- plan[[m$t]]
    G <- length(cm$values[[v]])
    child <- plan[[v]]$children[[1]]
    if (G < 3 || length(t$children) != 1 || length(child$elem) != t$n_elem || anyNA(child$elem)) next
    items <- setdiff(names(m$coef), v)
    if (length(items) != 1) next
    b <- plan[[items]]
    k <- t$children[[1]]$decl
    ch <- Filter(\(ch) ch$decl == k, b$children)
    if (length(ch) != 1 || length(b$children) != 1) next
    row_unit <- ch[[1]]$unit_row %||% ch[[1]]$elem
    group <- integer(t$n_elem)
    group[cm$elem_of_row[[t$prior_decl]]] <- child$elem
    row_group <- group[t$children[[1]]$elem]
    if (is.null(row_unit) || anyNA(row_unit) || anyNA(row_group)) next
    return(list(move = m, mean = v, items = items, G = G, group = group, decl = k, row_unit = as.integer(row_unit),
      row_group = as.integer(row_group), unit = b$unit %||% seq_len(b$n_elem), max_dirs = max_dirs, dirs = list(),
      one = rep(1L, length(row_unit))))
  }
  NULL
}

# The slow directions at the current state
link_directions <- function(cm, l, values, size = 1) {
  h <- 0.01 * size
  at <- function(d) {
    new <- values
    new[[l$move$t]][] <- values[[l$move$t]] + d
    decl_loglik(cm, l$decl, new)
  }
  info <- pmax(-(at(h) - 2 * at(0) + at(-h)) / h^2, 0)
  U <- max(l$unit)
  I <- matrix(sum_by(as.vector(info), l$row_group + (l$row_unit - 1L) * l$G, l$G * U), l$G, U)
  W <- sweep(I, 2, pmax(colSums(I), 1e-10 * max(I), 1e-300), "/")
  Q <- diag(rowSums(I), l$G) - I %*% t(W)
  Q <- (Q + t(Q)) / 2
  kp <- cm_prior_decl(cm, l$move$t)
  sd_elem <- rep(NA_real_, length(l$group))
  sd_elem[cm$elem_of_row[[kp]]] <- decl_args(cm, kp, values)$sd
  M <- sum_by(1 / sd_elem^2, l$group, l$G)
  M <- pmax(M, 1e-8 * max(M))
  e <- eigen(Q / sqrt(outer(M, M)), symmetric = TRUE)
  # The smallest one is the overall shift, which already has its own move. In directions with a ratio above 1 Gibbs moves
  # well by itself
  use <- utils::head(rev(seq_len(l$G))[-1], l$max_dirs)
  use <- use[e$values[use] < 1]
  fixed <- which(l$move$mask[[l$mean]] == 0)
  Filter(Negate(is.null), lapply(use, \(j) {
    x <- e$vectors[, j] / sqrt(M)
    if (length(fixed) == 1) x <- x - x[fixed]
    mx <- max(abs(x))
    if (!is.finite(mx) || mx == 0) return(NULL)
    x <- x / mx
    w <- as.vector(crossprod(W, x))
    # The direction of the item elements: the coefficient of the overall shift times the weighted shift of that item
    k <- l$move$coef[[l$items]]
    list(x = x, w = w[l$unit], coef = k, step = 1 / sqrt(max(sum((x * (Q %*% x))), 1e-3 * sum(x^2 * M))), acc = 0, tries = 0, n = 0)
  }))
}

cm_prior_decl <- function(cm, v) which(vapply(cm$ir$decls, \(d) d$type == "stoch" && d$target == v, logical(1)))[1]

link_step <- function(cm, plan, l, values) {
  target <- function(values) {
    out <- loglik_by(cm, l$decl, values, l$one, 1L)
    for (k in l$move$priors) out <- out + sum(decl_loglik(cm, k, values))
    o <- cm$ordered[[l$items]]
    if (!is.null(o)) out <- out + sum(order_penalty(cm, plan[[l$items]], values[[l$items]]))
    out
  }
  now <- NULL
  for (j in seq_along(l$dirs)) {
    d <- l$dirs[[j]]
    delta <- d$step * stats::rnorm(1)
    new <- values
    new[[l$move$t]][] <- values[[l$move$t]] + delta * d$x[l$group]
    new[[l$mean]][] <- values[[l$mean]] + delta * d$x * l$move$mask[[l$mean]]
    k <- if (is.list(d$coef)) d$coef$sign * rep_len(as.vector(values[[d$coef$var]]), length(d$w)) else d$coef
    new[[l$items]][] <- as.vector(values[[l$items]]) + k * d$w * delta
    now <- now %||% target(values)
    after <- target(new)
    ok <- is.finite(after) && log(stats::runif(1)) < after - now
    if (ok) {
      values <- new
      now <- after
    }
    d$acc <- d$acc + ok
    d$tries <- d$tries + 1
    l$dirs[[j]] <- d
  }
  list(link = l, values = values)
}

# Burn-in: the directions are computed again at one quarter and at one half, and the step size is tuned every 25 times
# (target acceptance rate 0.44)
link_learn <- function(cm, state, it, n_burn) {
  l <- state$link
  if (is.null(l) || n_burn < 200) return(state)
  if (it %in% c(n_burn %/% 4, n_burn %/% 2)) {
    l$dirs <- link_directions(cm, l, state$values, l$move$sizes[[l$move$t]] %||% 1)
  } else if (it %% 25 == 0) {
    l$dirs <- lapply(l$dirs, \(d) {
      if (d$tries >= 20) {
        d$step <- tuned_step(d$step, d$acc, d$tries)
        d$acc <- d$tries <- 0
      }
      d
    })
  }
  state$link <- l
  state
}

# The moves at the end of a sweep: the group moves that leave the likelihood unchanged, and the joint move of weakly
# linked groups
add_moves <- function(cm, plan, state) {
  state$moves <- keep_seed(group_moves(cm, plan))
  state$link <- link_setup(cm, plan, state$moves)
  state
}
