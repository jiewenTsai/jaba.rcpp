# Weights of laplace(): third-order term of logit and probit rows, and the check for a standard deviation exactly 0 ----
#
# L = max_u h - log det(H) / 2. Given V = H^-1, the expected objective of the CM step replaces the (u - m)^2 in h by
# (u - m)^2 + V. When the rows are logit or probit, H also changes with u_hat; without this term ECM does not stop at
# the mode of L and the standard deviations are too small (by up to 5% when very few persons answer correctly).
# Let g = -d tr(V H) / du / 2 (V fixed); delta = V g is the distance of the posterior mean of the weights from the
# mode (to this order). With the derivative of L completed:
#   prior: x_k = V_kk + 2 (u_k - m_k) delta_k,
#   rows that read only u: x_r = z_r'V z_r - 2 residual_r z_r'delta (normal rows), plus the linear term q_r eta_r,
#     q_r = -w3_r z_r'V z_r / 2 - w2_r z_r'delta, where w2 and w3 are the negative second derivative and its derivative.
#   When the prior mean has parameters too, add the linear term delta_k m_k / sd_k^2.
#
# With integrated variables (when the posterior is not normal, or u also enters logit or probit rows), H also holds
# E[w2] and Var(S_i), which both change with the node weights.
# Let F_iq = S'delta - (a - S'V S + 2 S'V E[S]) / 2, where S is the score of person i at node q and
#   a = sum_r w2_r z_r'V z_r.
#   The derivative of E[f] with respect to phi is E[df / dphi] + Cov(f, complete-data score), so the covariance term
#   amounts to replacing the node weights by
#     w_iq (1 + F_iq - E[F_i]). Every row that reads an integrated variable uses these weights, whether or not it
#     reads u. They can be negative; their sum is still 1.
#   Rows that read u also add sum_q w_iq (kappa_rq l'_rq - z_r'V z_r w2_rq / 2), kappa_rq = z_r'(delta + V (S - E[S])).
# The gradient of the expected objective of the CM step at the current point is then the gradient of L, and ECM stops
# at the mode of L.

# Derivative of the negative second derivative with respect to the linear predictor
laplace_third <- function(cm, k, values, eta = eval_decl(cm, k, cm$families[[k]]$eta, values)) {
  fam <- cm$families[[k]]
  if (fam$type == "gauss") return(0)
  if (fam$type == "logit") {
    p <- stats::plogis(eta)
    return(eval_decl(cm, k, fam$size, values) * p * (1 - p) * (1 - 2 * p))
  }
  s <- ifelse(decl_target(cm, k, values) > 0.5, 1, -1)
  r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
  a <- r + s * eta
  s * r * (1 - r * a - a^2)
}

# The part of g that comes from rows that read only u
laplace_shift <- function(cm, setup, values, V) {
  lap <- setup$laplace
  g <- numeric(lap$K)
  for (k in lap$plain) {
    if (cm_is_gauss(cm, k)) next
    Z <- lap$Z[[as.character(k)]]
    g <- g - 0.5 * drop(crossprod(Z, laplace_third(cm, k, values) * quad_rows(Z, V)))
  }
  g
}

# Rows that read integrated variables: g = -d{ sum_r E[w2_r] z_r'V z_r - sum_i tr(V Var(S_i)) } / du / 2.
# The derivative of an expectation with respect to u is E[df / du] + Cov(f, S_i), with dS_i / du = -sum_r w2_r z_r z_r'.
# g_plain is laplace_shift(). Returns delta, the node weights tilt of the CM step, and for each declaration that reads
# u its kappa (rows × nodes) and z_r'V z_r
laplace_tilt <- function(cm, setup, values, weights, V, g_plain) {
  lap <- setup$laplace
  n <- nrow(weights)
  K <- lap$K
  Z <- lapply(lap$on_latent, \(k) lap$Z[[as.character(k)]])
  x <- lapply(Z, quad_rows, V = V)
  units <- lapply(lap$on_latent, \(k) latent_elem(setup, k))
  X <- node_values(setup, n)
  eta <- lapply(lap$on_latent, \(k) laplace_eta(cm, setup, k, values, X))
  node <- lapply(seq_len(ncol(weights)), \(q) {
    vq <- set_node(setup, values, q)
    d <- lapply(seq_along(eta), \(i) {
      e <- eta[[i]](vq, q)
      c(laplace_deriv(cm, lap$on_latent[i], vq, e), list(d3 = laplace_third(cm, lap$on_latent[i], vq, e)))
    })
    s <- matrix(0, n, K)
    a <- numeric(n)
    for (i in seq_along(d)) {
      s <- s + by_unit(d[[i]]$d1 * Z[[i]], units[[i]], n)
      a <- a + drop(by_unit(as.matrix(d[[i]]$d2 * x[[i]]), units[[i]], n))
    }
    list(d = d, s = s, a = a)
  })
  mean_of <- function(f) Reduce(`+`, lapply(seq_along(node), \(q) weights[, q] * f(node[[q]])))
  m_s <- mean_of(\(o) o$s)
  Vm <- m_s %*% V
  # A = E[a], B = E[S'VS], C = E[S]'V E[S], one per person. total = A - B + C
  f <- vapply(node, \(o) o$a - rowSums((o$s %*% V) * o$s) + 2 * rowSums(o$s * Vm), numeric(n))
  f <- matrix(f, n)
  m_f <- rowSums(weights * f)
  g <- numeric(K)
  kappa <- lapply(units, \(r) matrix(0, length(r), length(node)))
  for (q in seq_along(node)) {
    o <- node[[q]]
    w <- weights[, q]
    g <- g + colSums(w * f[, q] * o$s)
    U <- o$s %*% V - Vm
    for (i in seq_along(o$d)) {
      r <- units[[i]]
      kappa[[i]][, q] <- rowSums(Z[[i]] * U[r, , drop = FALSE])
      g <- g + drop(crossprod(Z[[i]], w[r] * (o$d[[i]]$d3 * x[[i]] + 2 * o$d[[i]]$d2 * kappa[[i]][, q])))
    }
  }
  delta <- drop(V %*% (g_plain - 0.5 * (g - colSums(m_f * m_s))))
  move <- matrix(vapply(node, \(o) drop(o$s %*% delta), numeric(n)), n) - 0.5 * f
  names(kappa) <- names(x) <- lap$on_latent
  list(delta = delta, tilt = weights * (1 + move - rowSums(weights * move)), weights = weights, var = x,
    kappa = Map(\(k, Z) k + drop(Z %*% delta), kappa, Z))
}

# The extra term in the expected objective of a declaration k that reads u and integrated variables, one per row
laplace_node_term <- function(cm, setup, k, values) {
  now <- setup$laplace$now$x
  key <- as.character(k)
  unit <- latent_elem(setup, k)
  X <- node_values(setup, nrow(now$weights))
  # Normal rows: residual = e0 + C t, so the sum over the nodes is computed in one go
  if (cm_is_gauss(cm, k)) {
    line <- laplace_residual(cm, setup, k, values)
    w <- now$weights[unit, , drop = FALSE]
    wk <- w * now$kappa[[key]]
    out <- line$e0 * rowSums(wk) - 0.5 * now$var[[key]] * rowSums(w)
    for (d in seq_len(ncol(line$C))) out <- out + line$C[, d] * rowSums(wk * matrix(X[unit, , d], length(unit)))
    return(out / eval_decl(cm, k, cm$families[[k]]$scale, values)^2)
  }
  eta <- laplace_eta(cm, setup, k, values, X)
  out <- 0
  for (q in seq_len(ncol(now$weights))) {
    vq <- set_node(setup, values, q)
    d <- laplace_deriv(cm, k, vq, eta(vq, q))
    out <- out + now$weights[unit, q] * (now$kappa[[key]][, q] * d$d1 - 0.5 * now$var[[key]] * d$d2)
  }
  out
}

# The x_r, the linear term q_r and the node weights used by the CM step
laplace_skewed <- function(cm, setup, values, u, weights, x, prior) {
  lap <- setup$laplace
  g <- laplace_shift(cm, setup, values, x$V)
  if (lap$tilt) {
    more <- laplace_tilt(cm, setup, values, weights, x$V, g)
    delta <- more$delta
    x[setdiff(names(more), "delta")] <- more[setdiff(names(more), "delta")]
  } else {
    delta <- drop(x$V %*% g)
  }
  for (k in lap$plain) {
    key <- as.character(k)
    Z <- lap$Z[[key]]
    d <- laplace_deriv(cm, k, values)
    move <- drop(Z %*% delta)
    x$linear[[key]] <- -0.5 * laplace_third(cm, k, values) * quad_rows(Z, x$V) - d$d2 * move
    if (cm$families[[k]]$type == "gauss") x$rows[[key]] <- x$rows[[key]] - 2 * d$d1 / d$d2 * move
  }
  # (u - m)^2 + x is the expectation of a square and cannot be negative
  v <- diag(x$V)
  x_u <- pmax(v + 2 * (u - prior$mean) * delta, 0.01 * v - (u - prior$mean)^2)
  pull <- ifelse(prior$sd > 0, delta / prior$sd^2, 0)
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    at <- lap$at[[i]][cm$elem_of_row[[k]]]
    x$rows[[as.character(k)]] <- x_u[at]
    x$linear[[as.character(k)]] <- pull[at]
  }
  x
}

# The other extra term of declaration k in the expected objective, one per row: the linear term, or
# laplace_node_term() for logit and probit rows that read integrated variables.
# Normal rows that read integrated variables are written as x_r (laplace_x())
laplace_linear_term <- function(cm, setup, k, values) {
  lap <- setup$laplace
  if (isTRUE(lap$tilt) && k %in% lap$on_latent) return(if (!cm_is_gauss(cm, k)) laplace_node_term(cm, setup, k, values))
  q <- lap$now$x$linear[[as.character(k)]]
  if (!is.null(q)) q * eval_decl(cm, k, cm$families[[k]]$eta, values)
}

# ---- The standard deviation is exactly 0 ---------------------------------------------------

# The parameters read by the standard deviations of the laplace() vectors
laplace_sds <- function(cm, lap) {
  unique(unlist(lapply(lap$priors, \(k) intersect(all.vars(cm$families[[k]]$scale), cm$est_vars))))
}

# ECM moves very slowly near 0 and would stop at a small positive value. When the objective no longer changes, compare
# directly with 0: if the objective at 0 is not lower, move to 0.
# Returns NULL when there is nothing to move
laplace_try_zero <- function(cm, setup, blocks, state, evaluate) {
  if (is.null(setup$laplace)) return(NULL)
  best <- NULL
  for (b in blocks[intersect(names(blocks), laplace_sds(cm, setup$laplace))]) {
    if (!all(sup_side(b$support, 1) == 0)) next
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    for (e in which(free & as.numeric(state$values[[b$var]]) > 0)) {
      values <- state$values
      values[[b$var]][e] <- 0
      new <- tryCatch(evaluate(values), error = function(e) NULL)
      if (!is.null(new) && is.finite(new$objective) && new$objective >= state$objective - 1e-13 * (1 + abs(state$objective))) best <- state <- new
    }
  }
  best
}

# When the standard deviation of an integrated variable is very small, the nodes cover only a narrow stretch near u:
# find the mode of u, place the nodes again, and repeat until u no longer moves. Returns values with the new u
laplace_follow <- function(cm, setup, values, max_iter = 50) {
  lap <- setup$laplace
  u_of <- \(v) unlist(lapply(lap$vars, \(w) as.numeric(v[[w]])))
  width <- min(unlist(lapply(setup$parts, \(p) if (!p$discrete) decl_args(cm, p$block$prior_decl, values)$sd)))
  for (it in seq_len(max_iter)) {
    new <- ecm_objective(cm, place_nodes(cm, setup, values), values)
    if (!is.finite(new$value)) break
    moved <- max(abs(u_of(new$values) - u_of(values)))
    values[lap$vars] <- new$values[lap$vars]
    if (moved < 0.01 * width) break
  }
  values
}

# When the best standard deviation of an integrated variable (theta) itself is 0, the grid cannot be placed at 0 and
# each stage shrinks it only a little, so it stops about 0.001 too low; when the standard deviation is very small and
# keeps changing, one step goes to a place that the nodes cannot follow and leaves the maximum. So when the fit is
# about to stop, look directly: is the value higher after halving? For a small standard deviation L = L0 - c s^2; this
# gives the point to shrink to where only 1e-5 is missing. Shrink to it and fix it there, and let the other parameters
# stop by themselves. No further down: with a smaller standard deviation, u can only take very short steps in each
# stage if the nodes are to follow.
# After the other parameters have stopped, look at the fixed ones (near_zero) once more: shrink again if more than
# 2e-5 is missing, and release them if shrinking is not higher.
# Returns list(values, near_zero, changed)
laplace_shrink <- function(cm, setup, values, near_zero = list()) {
  decls <- unlist(lapply(setup$parts, \(p) if (!p$discrete) p$block$prior_decl))
  vars <- lapply(stats::setNames(nm = decls), \(k) intersect(all.vars(cm$families[[k]]$scale), setup$params))
  size <- param_sizes(cm)$size
  setup$laplace$tol <- 1e-16
  value <- function(v) tryCatch({
    v <- laplace_follow(cm, setup, v)
    ecm_objective(cm, place_nodes(cm, setup, v), v)$value
  }, error = function(e) -Inf)
  changed <- FALSE
  top <- NULL
  for (k in decls) for (v in vars[[as.character(k)]]) for (e in which(free_mask(cm, v, length(values[[v]])))) {
    x <- as.numeric(values[[v]])[e]
    held <- e %in% near_zero[[v]]
    if (!isTRUE(x > 0 && x < 0.3 * size[[v]][e])) next
    at <- \(s) replace(values, v, list(replace(values[[v]], e, s)))
    # Which power of the parameter the standard deviation is: 1/2 for a variance. Parameters for which shrinking does not
    # make the standard deviation smaller (precisions) are not looked at
    sd_of <- \(v) eval_decl(cm, k, cm$families[[k]]$scale, v)
    power <- -log2(min(sd_of(at(x / 2)) / sd_of(values)))
    if (!isTRUE(power > 0.1)) next
    top <- top %||% value(values)
    half <- value(at(x / 2))
    if (!isTRUE(half > top + 1e-8)) {
      near_zero[[v]] <- setdiff(near_zero[[v]], e)
      changed <- changed || held
      next
    }
    left <- (half - top) / (1 - 2^(-2 * power))
    if (!held) near_zero[[v]] <- c(near_zero[[v]], e)
    changed <- changed || !held || left > 2e-5
    if (left < 2e-5) next
    s <- x * max(1e-3, min(0.5, (1e-5 / left)^(0.5 / power)))
    far <- if (s < x / 2) value(at(s)) else -Inf
    values <- if (isTRUE(far > half)) at(s) else at(x / 2)
    top <- max(far, half)
  }
  list(values = values, near_zero = near_zero[lengths(near_zero) > 0], changed = changed)
}

# The elements of the standard deviations that did not become 0: ECM moved some way along them for acceleration,
# which does not mean that they went to the boundary
laplace_inside <- function(cm, setup, values) {
  unlist(lapply(laplace_sds(cm, setup$laplace), \(v) elem_names(v, length(values[[v]]), cm)[as.numeric(values[[v]]) > 0]))
}
