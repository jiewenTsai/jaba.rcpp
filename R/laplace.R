# cond_ecm(): integrating out the vectors of |> laplace() ------------------------------------
#
# u is all vectors marked with laplace() joined together (the weights of smooth curves); its prior is normal,
# and the data rows read Z u. h(phi, u) is the original objective (integration variables already summed out)
# plus the prior of u, and phi is the other parameters. The target becomes
#   L(phi) = max_u h - log det(H) / 2 + K log(2 pi) / 2, H is the negative Hessian of h at the mode u_hat of u.
# When the mode is taken jointly with u, the standard deviation is too small or becomes 0; integrating u out
# removes this problem.
#
# u_hat is found with Newton's method in ecm_objective(). u is written as mean + sd * v, so that it can be
# computed even when the standard deviation is 0:
#   L = l(u) - v'v / 2 - log det(I + S G S) / 2, S = diag(sd), G is the negative Hessian of l.
# The gradient of l and G use the identity of Louis: with the posterior weights of the integration variables
# fixed, the score of each person is S_i = sum_r l'_r z_r,
#   gradient = sum_i E[S_i], G = sum_r E[-l''_r] z_r z_r' - sum_i Var(S_i).
# When all rows that read u are normal, S_i is a linear function of the integration variables, and only the
# posterior mean and covariance of each person are needed, without going through the nodes.
#
# CM step: given V = H^-1, the squared residual of each normal declaration gets the uncertainty of u added
#   x_r = g_r' V g_r, g_r = d E[residual_r] / du = -z_r + C_r T_i,
#   T_i = d E[integration variable_i] / du = Cov(integration variable_i, S_i).
# The residual is e0 + C_r t (t is the integration variable). Rows that read only the integration variable have
# z_r = 0, but the second term is still there. For the prior of u itself x_k = V_kk.
# This is enough only when all rows that read the integration variables are normal and u does not enter logit or
# probit rows. In other models H also changes with the node weights and u_hat, and the terms to be added are in
# R/laplace_skew.R. The standard errors and the final checks are in R/laplace_se.R.

laplace_text <- function(v) {
  sprintf(paste("jaba: ecm() can integrate `%s` with laplace() only when it has a normal prior and enters normal, logit or",
    "probit rows through a sum such as Z %%*%% %s or as %s[index]"), v, v, v)
}

laplace_stop <- function(v, why = NULL) {
  stop(laplace_text(v), if (!is.null(why)) paste0(". Here ", why), ". Use gibbs()", call. = FALSE)
}

# The end of ecm_setup(): u leaves the parameters, and its prior leaves the objective (laplace_objective()
# computes it itself)
laplace_setup <- function(cm, plan, setup) {
  vars <- intersect(cm$est_vars, cm$latent$laplace)
  if (length(vars) == 0) return(setup)
  # u[person]: the index is just a matrix of 0 and 1, computed in the same way as Z %*% u
  plan[vars] <- keep_seed(lapply(plan[vars], \(b) if (is.null(b$curve)) plan_curve(cm, b) else b))
  laplace_check(cm, plan, setup, vars)
  blocks <- plan[vars]
  n <- vapply(blocks, `[[`, numeric(1), "n_elem")
  at <- stats::setNames(split(seq_len(sum(n)), rep(seq_along(vars), n)), vars)
  priors <- vapply(blocks, `[[`, integer(1), "prior_decl")
  Z <- list()
  for (v in vars) for (ch in blocks[[v]]$children) {
    key <- as.character(ch$decl)
    if (is.null(Z[[key]])) Z[[key]] <- matrix(0, cm$ir$decls[[ch$decl]]$n_rows, sum(n))
    Z[[key]][, at[[v]]] <- curve_Z(cm, blocks[[v]], ch$decl, cm$values)
  }
  kids <- as.integer(names(Z))
  gauss <- \(k) identical(cm$families[[k]]$type, "gauss")
  weighted <- as.integer(Filter(gauss, setup$weighted_decls))
  setup$params <- setdiff(setup$params, vars)
  setup$other_decls <- setdiff(setup$other_decls, priors)
  setup$active_decls <- union(setup$active_decls, priors)
  setup$laplace <- list(vars = vars, n = n, at = at, K = sum(n), priors = priors, Z = Z, tol = 1e-10,
    plain = setdiff(kids, setup$weighted_decls), on_latent = intersect(kids, setup$weighted_decls), weighted = weighted,
    now = new.env(parent = emptyenv()))
  setup$laplace$closed <- all(vapply(setup$laplace$on_latent, gauss, logical(1)))
  setup$laplace$skew <- !all(vapply(kids, gauss, logical(1)))
  # The posterior is not normal, or the node weights change when u_hat moves: the CM steps use the weights of
  # laplace_tilt() instead
  setup$laplace$tilt <- length(setup$laplace$on_latent) > 0 && (setup$laplace$skew || !all(vapply(setup$weighted_decls, gauss, logical(1))))
  setup$laplace$straight <- if (!setup$laplace$closed) {
    Filter(\(k) affine_in(cm$families[[k]]$eta, setup$latent), setup$laplace$on_latent)
  }
  setup$laplace$slopes <- laplace_slopes(cm, setup, weighted)
  setup
}

laplace_check <- function(cm, plan, setup, vars) {
  latent <- c(cm$latent$quadrature, cm$latent$sum)
  if (length(cm$latent$sum) > 0) laplace_stop(vars[1], sprintf("the model also has the enumerate() variable `%s`", cm$latent$sum[1]))
  if (!is.null(setup$bifactor)) laplace_stop(vars[1], "the model has one group factor per item")
  for (v in vars) {
    b <- plan[[v]]
    if (is.null(b$curve)) laplace_stop(v)
    if (!b$curve$constant) laplace_stop(v, "the sum is multiplied by another unknown")
    pf <- cm$families[[b$prior_decl]]
    if (any(all.vars(pf$eta) %in% c(vars, latent)) || any(all.vars(pf$scale) %in% c(vars, latent))) {
      laplace_stop(v, sprintf("its prior reads `%s`", intersect(c(all.vars(pf$eta), all.vars(pf$scale)), c(vars, latent))[1]))
    }
  }
  for (k in setup$weighted_decls) {
    fam <- cm$families[[k]]
    y <- cm$ir$decls[[k]]$target
    if (identical(cm$ir$decls[[k]]$dist, "dmnorm")) laplace_stop(vars[1], sprintf("the multi_normal() of `%s` has unknowns", y))
    if (fam$type == "gauss" && any(latent %in% all.vars(fam$scale))) {
      laplace_stop(vars[1], sprintf("the SD of `%s` depends on a variable that is summed out", y))
    }
  }
}

# Which parameters change the slope C of the residuals (factor loadings of normal rows), judged from the
# expressions. The CM steps of these parameters must include x_r
laplace_slopes <- function(cm, setup, weighted) {
  latent <- setup$latent
  out <- character()
  for (k in weighted) {
    eta <- cm$families[[k]]$eta
    # When the response is taken in logs and is itself an integration variable, it is not linear
    if (!affine_in(eta, latent) || (cm$families[[k]]$log_response && cm$ir$decls[[k]]$target %in% latent)) laplace_stop(setup$laplace$vars[1], sprintf("the mean of `%s` is not linear in the variable that is summed out", cm$ir$decls[[k]]$target))
    out <- union(out, intersect(setdiff(slope_reads(eta, latent), setup$laplace$vars), setup$params))
  }
  out
}

# Residual of declaration k = e0 + C t. t holds the integration variables of the person of this row (C is rows ×
# dimensions). laplace_slopes() has confirmed that it is linear
laplace_residual <- function(cm, setup, k, values) {
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  at <- function(Tm) {
    v <- set_latent_units(setup, values, Tm)
    y <- decl_target(cm, k, v)
    if (cm$families[[k]]$log_response) y <- log(y)
    y - eval_decl(cm, k, cm$families[[k]]$eta, v)
  }
  zero <- matrix(0, n, D)
  e0 <- at(zero)
  C <- vapply(seq_len(D), \(d) at(replace(zero, cbind(seq_len(n), d), 1)) - e0, numeric(length(e0)))
  C <- matrix(C, ncol = D)
  list(e0 = e0, C = C)
}

# Linear predictor of the rows = e0 + C t. If so, each node needs only multiplications and additions, not
# another evaluation of the whole expression. Used only for setup$laplace$straight
laplace_straight <- function(cm, setup, k, values) {
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  at <- \(Tm) eval_decl(cm, k, cm$families[[k]]$eta, set_latent_units(setup, values, Tm))
  zero <- matrix(0, n, D)
  e0 <- at(zero)
  C <- matrix(vapply(seq_len(D), \(d) at(replace(zero, cbind(seq_len(n), d), 1)) - e0, numeric(length(e0))), ncol = D)
  list(e0 = e0, C = C)
}

# Returns a function (values with node q put in, q) -> linear predictor. X is node_values()
laplace_eta <- function(cm, setup, k, values, X) {
  if (!k %in% setup$laplace$straight) return(\(vq, q) eval_decl(cm, k, cm$families[[k]]$eta, vq))
  line <- laplace_straight(cm, setup, k, values)
  unit <- latent_elem(setup, k)
  function(vq, q) {
    eta <- line$e0
    for (d in seq_len(ncol(line$C))) eta <- eta + line$C[, d] * X[unit, q, d]
    eta
  }
}

laplace_put <- function(lap, values, u) {
  for (v in lap$vars) values[[v]][] <- u[lap$at[[v]]]
  values
}

# Mean and standard deviation of the prior of u
laplace_prior <- function(cm, lap, values) {
  mean <- sd <- numeric(lap$K)
  for (i in seq_along(lap$vars)) {
    p <- curve_prior(cm, list(prior_decl = lap$priors[[i]], n_elem = lap$n[[i]]), values)
    mean[lap$at[[i]]] <- p$mean
    sd[lap$at[[i]]] <- p$sd
  }
  list(mean = mean, sd = sd)
}

# First derivative and negative second derivative of the log density of a row with respect to the linear
# predictor
laplace_deriv <- function(cm, k, values, eta = eval_decl(cm, k, cm$families[[k]]$eta, values)) {
  fam <- cm$families[[k]]
  y <- decl_target(cm, k, values)
  if (fam$type == "gauss") {
    prec <- 1 / eval_decl_short(cm, k, fam$scale, values)^2
    return(list(d1 = prec * ((if (fam$log_response) log(y) else y) - eta), d2 = rep_len(prec, length(eta))))
  }
  if (fam$type == "logit") {
    size <- eval_decl(cm, k, fam$size, values)
    p <- stats::plogis(eta)
    return(list(d1 = y - size * p, d2 = size * p * (1 - p)))
  }
  s <- ifelse(y > 0.5, 1, -1)
  r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
  list(d1 = s * r, d2 = pmin(pmax(r * (r + s * eta), 0), 1))
}

# The rows of X summed by person: persons × K
by_unit <- function(X, unit, n) {
  if (nrow(X) == n && identical(as.integer(unit), seq_len(n))) return(X)
  s <- rowsum(X, unit)
  if (nrow(s) == n) return(unname(s))
  out <- matrix(0, n, ncol(X))
  out[as.integer(rownames(s)), ] <- s
  out
}

# The parts that are fixed given phi: residuals, slopes and standard deviations of each declaration, and B in
# the normal case (S_i = b0 + B t)
laplace_fixed <- function(cm, setup, values, u) {
  lap <- setup$laplace
  if (length(lap$weighted) == 0) return(NULL)
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  res <- list()
  B <- rep(list(matrix(0, n, lap$K)), D)
  for (k in lap$weighted) {
    r <- laplace_residual(cm, setup, k, values)
    r$prec <- 1 / eval_decl_short(cm, k, cm$families[[k]]$scale, values)^2
    r$unit <- latent_elem(setup, k)
    if (lap$closed && k %in% lap$on_latent) {
      Z <- lap$Z[[as.character(k)]]
      r$e0 <- r$e0 + drop(Z %*% u)
      for (d in seq_len(D)) B[[d]] <- B[[d]] + by_unit((r$prec * r$C[, d]) * Z, r$unit, n)
      r$G <- crossprod(Z, r$prec * Z)
    }
    res[[as.character(k)]] <- r
  }
  list(res = res, B = B)
}

# Gradient g and negative Hessian G of l (without the prior of u) at u, and T (one persons × K matrix per
# dimension)
laplace_info <- function(cm, setup, values, u, weights, fixed) {
  lap <- setup$laplace
  g <- numeric(lap$K)
  G <- matrix(0, lap$K, lap$K)
  for (k in lap$plain) {
    Z <- lap$Z[[as.character(k)]]
    d <- laplace_deriv(cm, k, values)
    g <- g + drop(crossprod(Z, d$d1))
    G <- G + crossprod(Z, d$d2 * Z)
  }
  if (is.null(setup$latent)) return(list(g = g, G = G))
  n <- nrow(weights)
  X <- node_values(setup, n)
  D <- dim(X)[3]
  m <- matrix(vapply(seq_len(D), \(d) rowSums(weights * X[, , d]), numeric(n)), n)
  Tm <- rep(list(matrix(0, n, lap$K)), D)
  if (lap$closed) {
    # Subtract the mean first, then square: when the standard deviation is much smaller than the mean (0.005 and 3),
    # only rounding error is left of E[X^2] - E[X]^2
    off <- lapply(seq_len(D), \(d) matrix(X[, , d], n) - m[, d])
    cov_t <- function(d, e) rowSums(weights * off[[d]] * off[[e]])
    if (length(lap$on_latent) > 0) {
      for (k in lap$on_latent) {
        r <- fixed$res[[as.character(k)]]
        Z <- lap$Z[[as.character(k)]]
        g <- g + drop(crossprod(Z, r$prec * (r$e0 - drop(Z %*% u) + rowSums(r$C * m[r$unit, , drop = FALSE]))))
        G <- G + r$G
      }
      for (d in seq_len(D)) for (e in seq_len(D)) Tm[[d]] <- Tm[[d]] + cov_t(d, e) * fixed$B[[e]]
      for (d in seq_len(D)) G <- G - crossprod(fixed$B[[d]], Tm[[d]])
    }
  } else {
    mean_s <- matrix(0, n, lap$K)
    eta <- lapply(lap$on_latent, \(k) laplace_eta(cm, setup, k, values, X))
    d2 <- lapply(lap$on_latent, \(k) 0)
    for (q in seq_len(ncol(weights))) {
      vq <- set_node(setup, values, q)
      s <- matrix(0, n, lap$K)
      for (i in seq_along(lap$on_latent)) {
        k <- lap$on_latent[i]
        unit <- latent_elem(setup, k)
        d <- laplace_deriv(cm, k, vq, eta[[i]](vq, q))
        s <- s + by_unit(d$d1 * lap$Z[[as.character(k)]], unit, n)
        d2[[i]] <- d2[[i]] + weights[unit, q] * d$d2
      }
      ws <- weights[, q] * s
      mean_s <- mean_s + ws
      G <- G - crossprod(s, ws)
      for (d in seq_len(D)) Tm[[d]] <- Tm[[d]] + X[, q, d] * ws
    }
    for (i in seq_along(d2)) {
      Z <- lap$Z[[as.character(lap$on_latent[i])]]
      G <- G + crossprod(Z, d2[[i]] * Z)
    }
    g <- g + colSums(mean_s)
    G <- G + crossprod(mean_s)
    for (d in seq_len(D)) Tm[[d]] <- Tm[[d]] - m[, d] * mean_s
  }
  list(g = g, G = (G + t(G)) / 2, Tm = Tm)
}

# When ecm_objective() meets laplace(): L, the node weights, values with u_hat, and x of each normal declaration
laplace_objective <- function(cm, setup, values) {
  lap <- setup$laplace
  inner <- setup
  inner$laplace <- NULL
  p <- laplace_prior(cm, lap, values)
  if (!all(is.finite(p$sd)) || any(p$sd < 0)) return(list(value = -Inf, weights = NULL, values = values))
  u <- unlist(lapply(lap$vars, \(v) as.numeric(values[[v]])))
  u[p$sd == 0] <- p$mean[p$sd == 0]
  white <- \(u) ifelse(p$sd > 0, (u - p$mean) / p$sd, 0)
  at <- function(u) {
    vals <- laplace_put(lap, values, u)
    o <- ecm_objective(cm, inner, vals)
    list(u = u, values = vals, weights = o$weights, h = o$value - 0.5 * sum(white(u)^2))
  }
  fixed <- laplace_fixed(cm, setup, laplace_put(lap, values, u), u)
  now <- at(u)
  if (!is.finite(now$h)) return(list(value = now$h, weights = now$weights, values = now$values))
  for (it in 1:50) {
    info <- laplace_info(cm, setup, now$values, now$u, now$weights, fixed)
    if (!all(is.finite(info$G)) || !all(is.finite(info$g))) return(list(value = -Inf, weights = now$weights, values = now$values))
    H <- diag(lap$K) + p$sd * info$G * rep(p$sd, each = lap$K)
    g <- p$sd * info$g - white(now$u)
    R <- tryCatch(chol(H), error = function(e) NULL)
    step <- if (!is.null(R)) {
      backsolve(R, forwardsolve(t(R), g))
    } else {
      # Not near the mode: take the absolute value of the curvature, and still go upwards
      e <- eigen(H, symmetric = TRUE)
      drop(e$vectors %*% (crossprod(e$vectors, g) / pmax(abs(e$values), 1e-8 * max(abs(e$values)))))
    }
    if (sum(step * g) < lap$tol) break
    for (halving in 1:20) {
      new <- at(now$u + p$sd * step)
      up <- is.finite(new$h) && new$h >= now$h - 1e-12 * (1 + abs(now$h))
      if (up) break
      step <- step / 2
    }
    if (!up) break
    now <- new
  }
  if (is.null(R)) return(list(value = -Inf, weights = now$weights, values = now$values))
  V <- p$sd * chol2inv(R) * rep(p$sd, each = lap$K)
  x <- list(V = V, Tm = info$Tm)
  for (k in lap$plain) if (cm$families[[k]]$type == "gauss") x$rows[[as.character(k)]] <- quad_rows(lap$Z[[as.character(k)]], V)
  if (!lap$tilt) for (k in lap$weighted) x$rows[[as.character(k)]] <- laplace_rows(setup, k, fixed$res[[as.character(k)]]$C, x)
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    x$rows[[as.character(k)]] <- diag(V)[lap$at[[i]]][cm$elem_of_row[[k]]]
  }
  if (lap$skew || lap$tilt) x <- laplace_skewed(cm, setup, now$values, now$u, now$weights, x, p)
  list(value = now$h - sum(log(diag(R))), weights = now$weights, values = now$values, x = x)
}

quad_rows <- function(G, V) rowSums((G %*% V) * G)

# x_r, where C is the slope of the residual on the integration variables
laplace_rows <- function(setup, k, C, x) {
  unit <- latent_elem(setup, k)
  Z <- setup$laplace$Z[[as.character(k)]]
  G <- if (is.null(Z)) matrix(0, length(unit), setup$laplace$K) else -Z
  for (d in seq_len(ncol(C))) G <- G + C[, d] * x$Tm[[d]][unit, , drop = FALSE]
  quad_rows(G, x$V)
}

# Node weights for the CM steps. x is the x in the state (result of laplace_objective())
cm_weights <- function(state) state$x$tilt %||% state$weights

# The x that the CM steps need: the result of evaluate() goes with the state and is put into setup$laplace$now
# at the start of each round
laplace_use <- function(setup, state) {
  if (!is.null(setup$laplace)) setup$laplace$now$x <- state$x
}

# x of each row of declaration k. When the loadings change the slope changes too, so it must be computed again
# with the current values
laplace_x <- function(cm, setup, k, values) {
  lap <- setup$laplace
  now <- lap$now$x
  if (isTRUE(lap$tilt) && k %in% lap$on_latent && cm_is_gauss(cm, k)) {
    return(-2 * eval_decl(cm, k, cm$families[[k]]$scale, values)^2 * laplace_node_term(cm, setup, k, values))
  }
  x <- now$rows[[as.character(k)]]
  if (is.null(x)) return(NULL)
  if (k %in% lap$weighted && any(lap$slopes %in% all.vars(cm$families[[k]]$eta))) {
    x <- laplace_rows(setup, k, laplace_residual(cm, setup, k, values)$C, now)
  }
  x
}

# The additional terms of the child declarations of block b in the expected target: -x_r / (2 sd_r^2), summed by
# element (or unit)
laplace_target <- function(cm, setup, b, values, rows, n) {
  out <- numeric(n)
  if (is.null(setup$laplace)) return(out)
  for (ch in b$children) {
    e <- ch[[rows]]
    ok <- !is.na(e)
    for (add in laplace_extra(cm, setup, ch$decl, values)) out <- out + sum_by(add[ok], e[ok], n)
  }
  out
}

# The additional terms of declaration k, one per row: -x_r / (2 sd_r^2) and laplace_linear_term()
laplace_extra <- function(cm, setup, k, values) {
  out <- list(laplace_linear_term(cm, setup, k, values))
  x <- laplace_x(cm, setup, k, values)
  # When the standard deviation is 0, x is 0 too
  if (!is.null(x)) out <- c(list(ifelse(x == 0, 0, -0.5 * x / eval_decl(cm, k, cm$families[[k]]$scale, values)^2)), out)
  Filter(Negate(is.null), out)
}

# Derivative of the additional terms with respect to the linear predictor of declaration k, one per row (the
# part of node q when an integration variable is read). The coefficients of a multivariate normal are solved as
# a whole vector at once, without elementwise steps: cm_mvnormal() adds it to the right-hand side of the normal
# equations
laplace_row_slope <- function(cm, setup, k, values, q) {
  lap <- setup$laplace
  now <- lap$now$x
  key <- as.character(k)
  if (is.null(lap) || !(isTRUE(lap$tilt) && k %in% lap$on_latent)) return(now$linear[[key]] %||% 0)
  d <- laplace_deriv(cm, k, values)
  now$weights[latent_elem(setup, k), q] * (-now$kappa[[key]][, q] * d$d2 - 0.5 * now$var[[key]] * laplace_third(cm, k, values))
}

# Blocks whose closed-form solution does not include x_r and the linear term use Newton steps instead: those on
# which the slope depends (factor loadings of normal rows), and those that enter logit rows or the prior of u
# together with u
laplace_blocks <- function(blocks, setup) {
  lap <- setup$laplace
  if (is.null(lap)) return(blocks)
  more <- c(if (lap$skew || lap$tilt) c(lap$plain, lap$priors), if (lap$tilt) lap$on_latent)
  reads <- \(b) any(child_decls(b) %in% more)
  for (v in names(blocks)) {
    if (blocks[[v]]$update %in% c("normal", "lasso") && (!lap$tilt && v %in% lap$slopes || reads(blocks[[v]]))) blocks[[v]]$update <- "mh"
  }
  blocks
}

# Starting values: ECM moves slowly when the standard deviation of a curve starts from a very small value, so
# take at least one tenth of the typical size (not more than the default starting value)
laplace_start <- function(cm, plan, init) {
  sizes <- param_sizes(cm)$size
  for (v in cm$latent$laplace) {
    if (is.null(plan[[v]])) next
    s <- intersect(all.vars(cm$families[[plan[[v]]$prior_decl]]$scale), cm$est_vars)
    for (w in s) if (all(cm$values[[w]] > 0)) init[[w]][] <- pmax(init[[w]], 0.1 * pmin(cm$values[[w]], sizes[[w]], na.rm = TRUE))
  }
  enforce_fixed(cm, init)
}

# Features without a laplace() version
no_laplace <- function(cm, what, instead = NULL) {
  no_variational(cm)
  if (length(cm$latent$laplace) == 0) return(invisible())
  stop(sprintf("jaba: %s is not available with laplace(), which integrates `%s` out for all persons together%s", what, cm$latent$laplace[1],
    if (is.null(instead)) "" else paste0(". ", instead)), call. = FALSE)
}

laplace_options <- function(cm, bounds) {
  vars <- cm$latent$laplace
  v <- intersect(vars, names(bounds))
  if (length(v) > 0) stop(sprintf("jaba: `%s` is integrated out with laplace(), so it cannot have `bounds`", v[1]), call. = FALSE)
}

# ---- The standard deviation goes to 0 -----------------------------------------------

# The standard deviation of a normal vector (two or more elements) has dropped below one millionth of its
# typical size (R/scale.R). Without the mark laplace() the joint density has no upper bound there.
# joint: vectors that every row reads as a whole and whose standard deviation is estimated, but that are not
# marked with laplace()
zero_sd_vectors <- function(cm, plan, setup, values) {
  out <- list(zero = character(), joint = character(), flat = character())
  if (!isTRUE(setup$use_prior) && is.null(setup$laplace)) return(out)
  sizes <- param_sizes(cm)$size
  for (v in setdiff(cm$est_vars, setup$latent)) {
    b <- plan[[v]]
    if (is.null(b) || (b$n_elem %||% 0) < 2) next
    k <- b$prior_decl
    fam <- cm$families[[k]]
    if (is.null(fam) || !identical(fam$type, "gauss") || fam$log_response || k %in% setup$weighted_decls) next
    s <- intersect(all.vars(fam$scale), setup$params)
    if (length(s) == 0 || !any(unlist(lapply(s, \(w) free_mask(cm, w, length(cm$values[[w]])))))) next
    marked <- v %in% setup$laplace$vars
    if (!marked && !setup$use_prior) next
    if (!marked && !is.null(b$curve)) out$joint <- c(out$joint, v)
    now <- eval_decl(cm, k, fam$scale, values)
    # One row is enough when fix() leaves only one free element
    if (sum(now < 1e-6 * stats::median(sizes[[v]])) < min(2, length(now))) next
    if (marked) out$flat <- union(out$flat, s) else out$zero <- c(out$zero, v)
  }
  out
}

# Vectors that can be integrated out once they are marked with laplace()
can_laplace <- function(cm, b) {
  cm$latent$laplace <- b$var
  length(cm$latent$sum) == 0 && isTRUE(keep_seed(plan_curve(cm, b))$curve$constant)
}

report_zero_sd <- function(fit) {
  found <- fit$zero_sd
  sd_of <- \(v) paste(sprintf("`%s`", intersect(all.vars(fit$cm$families[[fit$plan[[v]]$prior_decl]]$scale), fit$cm$est_vars)), collapse = ", ")
  for (v in setdiff(found$joint, found$zero)) {
    warn_as("jaba_boundary", sprintf(paste("`%s` and its SD %s are estimated together, and the SD is then too small or 0. Write",
      "%s ~ normal(0, %s, dim = K) |> laplace(), or use gibbs()"), v, sd_of(v), v, gsub("`", "", sd_of(v))))
  }
  for (v in found$zero) {
    if (!is.null(fit$cm$fixed[[v]])) {
      warn_as("jaba_not_converged", sprintf(paste("the SD of `%s` went to 0. This is not an estimate: the joint density has no upper limit there",
        "(converged = FALSE). Use gibbs()%s"), v,
        if (isFALSE(fit$cm$held[[v]]$as_data)) ", or count the fixed values with fix(as_data = TRUE)" else ""))
      next
    }
    warn_as("jaba_not_converged", sprintf(paste("the SD of `%s` went to 0. This is not an estimate: the joint density has no upper limit there",
      "(converged = FALSE). %s"), v, if (v %in% found$joint || can_laplace(fit$cm, fit$plan[[v]])) "Write |> laplace() after its prior, or use gibbs()" else "Use gibbs()"))
  }
  for (s in found$flat) {
    message(sprintf(paste("jaba: `%s` is 0, so the curve is a straight line and its band ignores any bend. gamma(2, 2) keeps the",
      "SD above 0"), s))
  }
}
