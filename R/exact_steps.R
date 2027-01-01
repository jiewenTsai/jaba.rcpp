# Blocks with an exact conditional distribution given auxiliary variables ------------------
#
# These blocks have no direct conjugate distribution. cond_plan() records them as "mh" (ECM treats them as "mh")
# and also records b$exact:
#   "normal"  the prior of a latent variable is asymmetric_laplace(): given the exponential mixing variable v
#             the prior is normal
#   "coef"    coefficients with a normal prior where one row reads several elements (X %*% beta): given the
#             augmentation variables it is a multivariate normal, one vector per unit
#   "scale"   the scale of an ALD, or a standard deviation or variance with a half-t prior: given the auxiliary
#             variable of the half-t it is an inverse Gamma
# cond_gibbs(mh = "newton") (the default) uses exact sampling; mh = "rw" uses the random walk. gibbs_plan()
# decides which one is used

exact_update <- function(cm, v, b) {
  d <- cm$ir$decls[[b$prior_decl]]
  types <- vapply(b$children, `[[`, character(1), "type")
  if (b$update != "mh" || length(b$children) == 0 || length(b$mvn_children) > 0 || v %in% names(cm$ordered) ||
    any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1)))) return(NULL)
  linear_ok <- all(types %in% c("logit", "probit", "gauss", "ald"))
  if (!is.null(b$unit)) {
    b <- coef_units(b)
    if (is.null(b) || d$dist != "dnorm" || !linear_ok) return(NULL)
    if (!all(vapply(b$children, \(ch) is_coef_affine(cm, b, ch), logical(1)))) return(NULL)
    return(c(b[c("unit_elems", "n_units", "dim")], exact = "coef"))
  }
  if (d$dist == "dald" && !d$truncated && linear_ok && all(vapply(b$children, \(ch) is_affine(cm, v, ch), logical(1)))) {
    return(list(exact = "normal"))
  }
  if (d$truncated || !d$dist %in% c("dinvgamma", "d_half_t_var", "d_half_t") || !all(types %in% c("gauss", "ald"))) return(NULL)
  # The parameter of half_t() is a standard deviation: the standard deviation of the response must be proportional
  # to it; the scale of an ALD is not allowed
  sd <- d$dist == "d_half_t"
  if (sd && any(types == "ald")) return(NULL)
  ok <- !any(vapply(b$children, \(ch) v %in% all.vars(cm$families[[ch$decl]]$tau), logical(1))) &&
    all(vapply(b$children, \(ch) is_scale_linear(cm, v, ch, if (ch$type == "ald" || sd) 1 else 2), logical(1)))
  if (ok) list(exact = "scale", sd = sd)
}

# ---- The plan that the sampler really uses ------------------------------------------

# mh = "newton": blocks with an exact draw use it, and the item steps that were found are added.
# mh = "rw": only the joint steps that cut needs
gibbs_plan <- function(plan, mh) {
  groups <- attr(plan, "groups")
  if (mh == "rw") groups <- Filter(\(g) !isTRUE(g$auto), groups)
  asked <- unlist(lapply(groups, \(g) c(g$vars, g$out)))
  for (v in names(plan)) {
    if (!is.null(plan[[v]]$exact) && (mh == "newton" || v %in% asked)) plan[[v]]$update <- plan[[v]]$exact
  }
  attr(plan, "groups") <- groups
  attr(plan, "resolved") <- TRUE
  plan
}

# Combined steps of this sweep: the plan must have gone through gibbs_plan() first
plan_groups <- function(plan, own = plan) {
  if (!isTRUE(attr(plan, "resolved"))) return(list())
  Filter(\(g) all(c(g$vars, g$out) %in% names(own)), attr(plan, "groups"))
}

# ---- Normal blocks with an ALD prior -----------------------------------------------------

# Given the mixing variable v: x ~ N(mu + shift v, k2 sigma v)
prior_ald_part <- function(cm, b, values, aug) {
  k <- b$prior_decl
  v <- aug[[as.character(k)]]
  a <- ald_terms(cm, k, values)
  e <- cm$elem_of_row[[k]]
  w <- 1 / (a$k2 * a$sigma * v)
  prec <- rep(1, b$n_elem)
  num <- numeric(b$n_elem)
  prec[e] <- w
  num[e] <- w * (eval_decl(cm, k, cm$families[[k]]$eta, values) + a$shift * v)
  list(prec = prec, num = num)
}

is_ald_prior <- function(cm, b) b$update == "normal" && cm$ir$decls[[b$prior_decl]]$dist == "dald"

# ---- Coefficient vectors --------------------------------------------------------------

# Table of elements by units × positions. None when the units have different sizes
coef_units <- function(b) {
  D <- max(b$pos)
  if (b$n_elem != D * b$n_unit || D > 200) return(NULL)
  U <- matrix(0L, b$n_unit, D)
  U[cbind(b$unit, b$pos)] <- seq_len(b$n_elem)
  b$unit_elems <- U
  b$n_units <- b$n_unit
  b$dim <- D
  b$children <- lapply(b$children, \(ch) {
    ch$unit <- ch$unit_row
    ch
  })
  b
}

is_coef_affine <- function(cm, b, child) {
  fam <- cm$families[[child$decl]]
  !any(vapply(list(fam$scale, fam$size, fam$tau), reads_any, logical(1), vars = b$var)) && affine_in(fam$eta, b$var)
}

# Precision (D × D × units) and linear term (units × D) of each unit
coef_conditional <- function(cm, b, values, aug) {
  b <- coef_units(b)
  p <- prior_normal_part(cm, b, values)
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  for (i in seq_len(D)) Q[i, i, ] <- p$prec[b$unit_elems[, i]]
  num <- matrix(p$num[b$unit_elems], b$n_units)
  for (ch in b$children) {
    r <- child_mvn_part(cm, b, ch, values, aug[[as.character(ch$decl)]])
    Q <- Q + r$Q
    num <- num + r$num
  }
  list(Q = Q, num = num, unit_elems = b$unit_elems)
}

coef_draw <- function(cm, b, values, aug) {
  part <- coef_conditional(cm, b, values, aug)
  U <- part$unit_elems
  lim <- normal_limits(cm, b, values)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  x <- as.vector(values[[b$var]])
  if (all(free) && all(is.infinite(unlist(lim)))) {
    x[as.vector(U)] <- as.vector(matrix(mvn_draw_units(part$Q, part$num, b$var), nrow(U)))
  } else {
    for (i in seq_len(nrow(U))) x[U[i, ]] <- draw_given(part$Q[, , i], part$num[i, ], x[U[i, ]], free[U[i, ]], lim$lower[U[i, ]], lim$upper[U[i, ]])
  }
  values[[b$var]][] <- x
  values
}

# Limits of a truncated normal prior, in the order of the elements
normal_limits <- function(cm, b, values) {
  k <- b$prior_decl
  lower <- rep(-Inf, b$n_elem)
  upper <- rep(Inf, b$n_elem)
  if (cm$ir$decls[[k]]$truncated) {
    bounds <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lower[e] <- bounds$lower
    upper[e] <- bounds$upper
  }
  list(lower = lower, upper = upper)
}

# One draw from N(Q^-1 h, Q^-1), given the fixed elements (free is FALSE), restricted to [lower, upper]
draw_given <- function(Q, h, x, free, lower, upper) {
  if (!any(free)) return(x)
  Q <- matrix(Q, length(x))
  h <- h - as.vector(Q[, !free, drop = FALSE] %*% x[!free])
  x[free] <- draw_mvn_box(Q[free, free, drop = FALSE], h[free], lower[free], upper[free], x[free])
  x
}

# Truncated multivariate normal: first draw the whole vector, at most 50 times; when all fall outside, do one
# round element by element, starting from the current value x.
# Whether "all 50 tries fail" does not depend on x, so the mixture of the two methods still keeps the invariant
# distribution
draw_mvn_box <- function(Q, h, lower, upper, x) {
  R <- chol(Q)
  m <- backsolve(R, forwardsolve(t(R), h))
  d <- length(h)
  if (all(is.infinite(lower)) && all(is.infinite(upper))) return(m + backsolve(R, stats::rnorm(d)))
  for (i in 1:50) {
    new <- m + backsolve(R, stats::rnorm(d))
    if (all(new >= lower & new <= upper)) return(new)
  }
  if (is.null(x)) return(NULL)
  for (i in seq_len(d)) {
    num <- h[i] - sum(Q[i, -i] * x[-i])
    x[i] <- .draw_tgauss(Q[i, i], num, lower[i], upper[i])
  }
  x
}

# ---- Scales --------------------------------------------------------------------------

# The likelihood part of a variance or ALD scale s, s^-shape exp(-rate / s).
# Normal rows: shape 1/2, rate r^2 / (2 c) (the variance is c s).
# ALD rows (the scale is c s): with the mixing variable integrated out the density is
# (c s)^-1 exp(-rho(r) / (c s)), rho(r) = r (tau - I(r < 0)), so shape 1, rate rho(r) / c, and no mixing
# variable is needed. The version given the mixing variable (shape 3/2) is also conjugate, but the two hold each
# other back and the chain moves very slowly. This step must therefore come before the augmentation variables
scale_part <- function(cm, b, values) {
  shape <- rate <- numeric(b$n_elem)
  for (ch in b$children) {
    k <- ch$decl
    fam <- cm$families[[k]]
    rows <- used_rows(ch$elem)
    y <- decl_target(cm, k, values)
    if (isTRUE(fam$log_response)) y <- log(y)
    r <- y - eval_decl(cm, k, fam$eta, values)
    one <- values
    one[[b$var]][] <- 1
    c1 <- eval_decl(cm, k, fam$scale, one)
    if (ch$type == "ald") {
      s <- 1
      q <- r * (eval_decl(cm, k, fam$tau, values) - (r < 0)) / c1
    } else {
      s <- 0.5
      q <- r^2 / (2 * c1^2)
    }
    e <- pick(ch$elem, rows)
    shape <- shape + sum_by(rep(s, length(e)), e, b$n_elem)
    rate <- rate + sum_by(as.vector(pick(q, rows)), e, b$n_elem)
  }
  list(shape = shape, rate = rate)
}

# The part of the prior. half-t: s | u ~ IG(df / 2, df / u), u ~ IG(1 / 2, 1 / A^2) (Huang & Wand, 2013).
# u is drawn again from the current s every time and need not be stored
scale_prior <- function(cm, b, values, s) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  shape <- rate <- rep(1, b$n_elem)
  if (cm$ir$decls[[k]]$dist == "dinvgamma") {
    shape[e] <- a$shape
    rate[e] <- 1 / a$rate
  } else {
    u <- 1 / stats::rgamma(length(e), (a$df + 1) / 2, rate = a$df / s[e] + 1 / a$scale^2)
    shape[e] <- a$df / 2
    rate[e] <- a$df / u
  }
  list(shape = shape, rate = rate)
}

scale_draw <- function(cm, b, values) {
  x <- as.vector(values[[b$var]])
  prior <- scale_prior(cm, b, values, if (isTRUE(b$sd)) x^2 else x)
  part <- scale_part(cm, b, values)
  new <- 1 / stats::rgamma(b$n_elem, prior$shape + part$shape, rate = prior$rate + part$rate)
  values[[b$var]][] <- if (isTRUE(b$sd)) sqrt(new) else new
  enforce_fixed(cm, values)
}

# ---- Rescaling a scale together with its latent variable ---------------------------------
#
# z ~ N(mu, v) or ALD(mu, v, tau), where v is a "scale" block, or a standard deviation with a random walk
# (priors such as half_normal()). When v is drawn given z, v can move only as far as 1 / sqrt(number of z) at a
# time; when the data say little about z (latent regression for quantiles) the chain moves very slowly. This
# step holds the standardised residuals fixed:
#   v -> v c (standard deviation, ALD scale) or v c^2 (variance), z -> mu + (z - mu) c
# The prior density of z times the Jacobian does not change, so the target along log c has only the prior of v
# left (plus the Jacobian) and the likelihood of the rows that read z.
# Uses slice sampling. The likelihood is without augmentation variables, so this step is placed after the steps
# that use augmentation variables (the interweaving strategy of Yu & Meng, 2011)

rescale_pairs <- function(cm, own) {
  out <- list()
  # Standard deviation with a random walk: the standard deviation of the response must be proportional to it
  mh_sd <- \(b) b$update == "mh" && is.null(b$unit) && identical(as.numeric(b$support), c(0, Inf)) && length(b$children) == 1 &&
    b$children[[1]]$type == "gauss" && !isTRUE(b$children[[1]]$dynamic) && !is.null(b$children[[1]]$elem) &&
    isTRUE(tryCatch(is_scale_linear(cm, b$var, b$children[[1]], 1), error = function(e) FALSE))
  for (b in Filter(\(b) b$update == "scale" || mh_sd(b), own)) {
    if (length(b$children) != 1 || b$n_elem > 5 || !all(b$free %||% TRUE)) next
    k <- b$children[[1]]$decl
    z <- own[[cm$ir$decls[[k]]$target]]
    if (is.null(z) || !z$update %in% c("normal", "coef", if (b$update == "mh") "mh") || !is_linear(z) || length(z$children) == 0 || length(z$mvn_children) > 0) next
    if (!all(z$free %||% TRUE) || z$var %in% names(cm$ordered) || cm$ir$decls[[k]]$truncated || !is.null(z$cut) || !is.null(b$cut)) next
    if (any(vapply(z$children, \(ch) isTRUE(ch$dynamic), logical(1)))) next
    if (z$n_elem != cm$ir$decls[[k]]$n_rows) next
    power <- if (b$children[[1]]$type == "ald" || isTRUE(b$sd) || b$update == "mh") 1 else 2
    out <- c(out, list(list(scale = b$var, latent = z$var, decl = k, elem = b$children[[1]]$elem, power = power, block = b,
      children = vapply(z$children, `[[`, integer(1), "decl"), always = b$update == "scale", name = sprintf("(rescale %s, %s)", b$var, z$var))))
  }
  out
}

# Standard deviation with a random walk: when the data say much about z (ability from 20 items) this step is not
# needed, and it takes several evaluations. During burn-in the median of "precision of the likelihood /
# precision of the prior" is looked at four times; when the last three are all above 2 the step is not done, and
# after that it is fixed
rescale_learn <- function(cm, plan, state, it, n_burn) {
  if (is.null(state$moves) || n_burn < 40 || !it %in% ((1:4 * n_burn) %/% 4)) return(state)
  for (r in Filter(\(r) !r$always, state$rescale)) {
    z <- plan[[r$latent]]
    sd <- eval_decl(cm, r$decl, cm$families[[r$decl]]$scale, state$values)
    s <- tryCatch(elem_size(cm, z, state$values, stats::median(sd), target = block_likelihood), error = function(e) NA_real_)
    ratio <- stats::median(sd)^2 / stats::median(s, na.rm = TRUE)^2
    seen <- utils::tail(c(state$informed[[r$name]], if (is.finite(ratio)) ratio else 0), 3)
    state$informed[[r$name]] <- seen
  }
  state
}

rescale_skip <- function(state, r) !r$always && length(state$informed[[r$name]]) > 0 && min(state$informed[[r$name]]) > 2

rescale_draw <- function(cm, r, values) {
  fam <- cm$families[[r$decl]]
  k0 <- r$block$prior_decl
  for (j in seq_len(r$block$n_elem)) {
    rows <- which(r$elem == j)
    if (length(rows) == 0) next
    at <- cm$elem_of_row[[r$decl]][rows]
    mu <- rep_len(eval_decl(cm, r$decl, fam$eta, values), length(r$elem))[rows]
    z <- as.vector(values[[r$latent]])[at]
    v <- values[[r$scale]][j]
    put <- function(d) {
      values[[r$scale]][j] <- v * exp(r$power * d)
      values[[r$latent]][at] <- mu + (z - mu) * exp(d)
      values
    }
    target <- function(d) {
      new <- put(d)
      sum(decl_loglik(cm, k0, new)) + r$power * d + sum(vapply(r$children, \(k) sum(decl_loglik(cm, k, new)), numeric(1)))
    }
    values <- put(slice_draw(target, 3 / sqrt(length(rows))))
  }
  values
}
