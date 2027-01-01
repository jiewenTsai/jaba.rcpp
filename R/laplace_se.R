# What cond_se() needs in addition when there is laplace() --------------------------------------------
#
# Once u is integrated out, the standard errors of phi take the same route as in other models: free coordinates
# (fit_frame()), step sizes (frame_curves(), in the own unit of each parameter), inverse matrix (invert_info()).
# This file only gives the objective, the gradient and u at each point, and at the end attaches u.
# Gradient: with the weights, u_hat and V taken at that point, the derivative of the expected objective (with the
# terms added to it) is the gradient of L, so each point needs only one solve for u.
# Blocks that are not elementwise (Dirichlet, covariance matrices, multivariate normal) have no such formula; the
# gradient of those elements is a difference of L.

# Returns a function v -> list(value, u, V, g, h). V = Cov(u | phi); h is the second difference of the expected
# objective (each element moved alone)
laplace_points <- function(cm, setup, blocks, space, unit) {
  blocks <- laplace_blocks(lapply(blocks, ecm_filter_block, setup = setup), setup)
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  # Elements that can move together: same block, same position within their own units
  groups <- list()
  for (b in blocks[easy]) {
    of <- b$unit %||% seq_len(b$n_elem)
    pos <- rep_len(b$pos %||% 1L, b$n_elem)
    at <- space$index[[b$var]]
    for (q in unique(pos)) {
      e <- which(pos == q & !is.na(at))
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(b = b, index = at[e], unit = of[e])
    }
  }
  # The expected objective after each element of a group has moved by `move`
  moved <- function(gr, v, o, move) {
    v[gr$index] <- v[gr$index] + move
    values <- o$values
    values[[gr$b$var]] <- space$values_at(v)[[gr$b$var]]
    (if (is.null(gr$b$unit)) expected_block_target(cm, setup, gr$b, values, cm_weights(o)) else
      expected_unit_target(cm, setup, gr$b, values, cm_weights(o)))[gr$unit]
  }
  value_at <- \(v) ecm_objective(cm, setup, space$values_at(v))$value
  function(v, h = 1e-4, curvature = FALSE) {
    o <- ecm_objective(cm, setup, space$values_at(v))
    out <- list(value = o$value, u = unlist(lapply(setup$laplace$vars, \(w) as.numeric(o$values[[w]]))), V = o$x$V)
    out$g <- out$h <- rep(NA_real_, length(v))
    if (is.finite(o$value)) {
      laplace_use(setup, o)
      for (gr in groups) {
        d <- h * unit[gr$index]
        up <- moved(gr, v, o, d)
        down <- moved(gr, v, o, -d)
        out$g[gr$index] <- (up - down) / (2 * d)
        if (curvature) out$h[gr$index] <- (up - 2 * moved(gr, v, o, 0) + down) / d^2
      }
      # Other blocks take differences of L. When the standard deviation of u is exactly 0, the parameters in its prior mean
      # (the m of u ~ normal(m * z, s)) have no expected objective to compute, so they take differences of L too
      lost <- which(!is.finite(out$g) | curvature & !is.finite(out$h))
      for (i in union(setdiff(seq_along(v), unlist(lapply(groups, `[[`, "index"))), lost)) {
        e <- replace(numeric(length(v)), i, h * unit[i])
        out$g[i] <- (value_at(v + e) - value_at(v - e)) / (2 * e[i])
        # The second difference is accurate only with a larger step
        if (curvature) out$h[i] <- (value_at(v + 10 * e) - 2 * o$value + value_at(v - 10 * e)) / (10 * e[i])^2
      }
    }
    out
  }
}

# At each pair of points visited by frame_curves(), the difference of the gradient is the Hessian and the difference
# of u is du / dphi
laplace_diff <- function(curves, what) {
  D <- vapply(curves$steps, \(s) (s$up[[what]] - s$down[[what]]) / (2 * s$step), numeric(length(curves$at[[what]])))
  matrix(D, ncol = length(curves$steps))
}

laplace_hessian <- function(curves) {
  H <- laplace_diff(curves, "g")
  (H + t(H)) / 2
}

laplace_slope <- function(curves) laplace_diff(curves, "u")

# The result and the warnings are kept in fit. Computed again when key differs (other estimates, method or step size)
laplace_keep <- function(fit, key, compute) {
  now <- fit$setup$laplace$now
  kept <- now$se
  if (is.null(kept) || !identical(kept$key, key)) {
    notes <- list()
    out <- withCallingHandlers(compute(), warning = \(w) {
      notes <<- c(notes, list(w))
      invokeRestart("muffleWarning")
    })
    kept <- list(key = key, out = out, notes = notes)
    if (is.environment(now)) now$se <- kept
  }
  for (w in kept$notes) warning(w)
  kept$out
}

# Estimates and names of u
laplace_estimate <- function(fit) {
  lap <- fit$setup$laplace
  if (is.null(lap)) return(NULL)
  unlist(lapply(unname(lap$vars), \(v) stats::setNames(as.numeric(fit$values[[v]]), elem_names(v, length(fit$values[[v]]), fit$cm))))
}

# Attaches u to the end of the result of cond_se(). cross is Cov(phi, u) and V is Cov(u); both include the
# uncertainty of phi. Unchanged when there is no u
laplace_join <- function(out, fit, cross = NA_real_, V = NA_real_) {
  u <- laplace_estimate(fit)
  if (is.null(u)) return(out)
  p <- length(out$estimate)
  K <- length(u)
  cross <- matrix(cross, p, K)
  V <- matrix(V, K, K)
  out$vcov <- rbind(cbind(out$vcov, cross), cbind(t(cross), V))
  dimnames(out$vcov) <- rep(list(c(names(out$estimate), names(u))), 2)
  out$estimate <- c(out$estimate, u)
  se <- stats::setNames(sqrt(diag(V)), names(u))
  out$se_vector <- c(out$se_vector, se)
  lap <- fit$setup$laplace
  for (v in lap$vars) {
    x <- fit$values[[v]]
    x[] <- se[lap$at[[v]]]
    out$se[[v]] <- x
  }
  out
}

# ---- Is the stopping point a maximum of L --------------------------------------------
#
# Used by ecm_leave_saddle(). It looks only at differences of the printed objective L itself, not at the formulas of
# the CM steps: when a term is missing from those formulas, their own gradient is 0 and nothing shows. First take
# differences along a few directions (two evaluations per direction). In coordinates whose unit is the conditional
# standard error of each element, the sum of squares of the gradient is rho, and one Newton step can gain at most
# rho / (2 lambda), where lambda is the smallest eigenvalue of the information matrix (with diagonal 1).
# When rho is below 1e-7, lambda would have to be below 5e-5 for a gain of 0.001, so nothing more is computed; most
# fits stop here. The others compute the whole gradient and the Hessian, in the same way as models without laplace().
# settled: no further step is needed, only say which standard deviations are 0.
laplace_downhill <- function(fit, enough = 1e-7) {
  if (fit_has_kinks(fit)) return(NULL)
  fr <- fit_frame(fit)
  p <- fr$p
  if (p == 0) return(NULL)
  o <- fr$point(fr$v0, curvature = TRUE)
  # On the scale of the conditional standard errors. Elements without curvature (gone to infinity, or not read by the
  # data) stay in their own unit
  h <- -o$h * fr$unit^2
  live <- is.finite(h) & h > 1e-4
  size <- fr$unit / ifelse(live, sqrt(pmax(h, 1e-4)), 1)
  # Standard deviations that stopped next to 0 are not looked at: there is always a slope along them, and
  # laplace_shrink() has already compared them with the side of 0
  near <- unlist(lapply(names(fit$near_zero), \(v) elem_names(v, length(fit$values[[v]]), fit$cm)[fit$near_zero[[v]]]))
  keep <- which(!fr$names %in% near)
  whole <- \(u) replace(fr$v0, keep, u * size[keep])
  p <- length(keep)
  live <- live[keep]
  names <- fr$names[keep]
  # Adaptive nodes are placed again as the parameters move, as in ecm_downhill(): when the standard deviation of an
  # integrated variable is very small, nodes that stay still would measure an uphill direction that does not exist
  setup <- fr$setup
  setup$laplace$tol <- 1e-12
  value_at <- \(v) {
    vals <- fr$at(v)
    ecm_objective(fr$cm, if (nodes_move(setup)) place_nodes(fr$cm, setup, vals) else setup, vals)$value
  }
  value <- \(u) value_at(whole(u))
  u0 <- (fr$v0 / size)[keep]
  slope <- \(d, by = 1e-3) (value(u0 + by * d) - value(u0 - by * d)) / (2 * by)
  # The standard deviation is 0: from the estimate down to 0 the objective hardly changes and does not get lower (with
  # a standard deviation that is small but not 0 it gets lower), and there is no curvature nearby.
  # Same meaning as at_zero of ecm_downhill(). Those that stopped next to 0 are looked at too
  top <- value_at(fr$v0)
  log_step <- \(i, t) tryCatch(value_at(replace(fr$v0, i, fr$v0[i] + t)), error = function(e) NA_real_)
  zero <- Filter(\(i) {
    rise <- log_step(i, -3) - top
    isTRUE(rise > -1e-6 && rise < 0.01) && isTRUE(abs(log_step(i, 0.1) + log_step(i, -0.1) - 2 * top) < 1e-4)
  },
    which((toward_zero(fr$blocks) & small_scale(fit, fr$blocks))[fr$free] & (isTRUE(setup$use_prior) | read_coordinates(fit, fr))))
  ends <- list(away = fr$names[zero], at_zero = fr$names[zero])
  k <- min(3, sum(live))
  if (k == 0) return(c(ends, list(settled = TRUE)))
  way <- \(i) {
    d <- numeric(p)
    d[live] <- if (sum(live) <= 3) seq_len(sum(live)) == i else sign(cos(2.4 * i * seq_len(sum(live)) + i))
    d
  }
  s <- vapply(seq_len(k), \(i) slope(way(i)), numeric(1))
  rho <- if (sum(live) <= 3) sum(s^2) else mean(s^2)
  if (isTRUE(rho < enough)) return(c(ends, list(settled = TRUE)))
  grad <- \(u, h = 1e-3) vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, h)
    (value(u + e) - value(u - e)) / (2 * h)
  }, numeric(1))
  m <- list(p = p, u0 = u0, lp = \(u) list(value = value(u)), grad = \(u, h = 1e-3) grad(u, max(h, 1e-3)),
    values_at = \(u) fr$at(whole(u)), grad_cost = 15,
    hessian = \(u) {
      H <- vapply(seq_len(p), \(i) {
        e <- replace(numeric(p), i, 1e-3)
        ((fr$point(whole(u + e))$g - fr$point(whole(u - e))$g) * size)[keep] / 2e-3
      }, numeric(p))
      matrix((H + t(H)) / 2, p)
    })
  # No Hessian when there are many parameters: only the diagonal
  if (p <= 200) curve <- marginal_curve(m, u0) else {
    g <- m$grad(u0)
    curve <- list(g = g, H = diag(-1, p), low = 1, dir = numeric(p), dir_curv = 0, basis = diag(1, p), step = g, gain = sum(g^2) / 2)
  }
  if (is.null(curve)) return(c(ends, list(settled = TRUE)))
  part <- abs(curve$step * curve$g)
  main <- order(-part)
  out <- list(away = ends$away, at_zero = ends$at_zero, m = m, at_rest = value, params = fr$setup$params, curve = curve, gain = curve$gain,
    names = names[main[part[main] > 0.1 * max(part)]])
  if (curve$low < -1e-3) {
    out$downhill <- list(at = u0, dir = curve$dir, curv = curve$dir_curv)
    out$names <- names[abs(curve$dir) > 0.3 * max(abs(curve$dir))]
  }
  out
}
