# Standard errors (information matrix at the ECM solution) ------------------------------
#
# ECM gives point estimates (ML or MAP). The standard errors use the inverse of the negative Hessian of the observed-data
# objective (the marginal log-likelihood, plus the prior for MAP) at the solution, the same as SE.type = "Oakes" of mirt
# and the observed information of TAM and lavaan.
# Gibbs does not need this: the posterior standard deviations come directly from the draws.
#
# Method: compute the Hessian on the unbounded scale u of ECM (log for positive values, log ratios for the Dirichlet,
# log-Cholesky for covariance matrices, as in ecm_pack()) with fixed nodes, then go back to the original scale by the
# delta method:
#   Cov(x) = J (−H_u)^{-1} J', J = dx/du.
# Elements that stopped on a bound of their range (u is ±Inf) or are fixed (fix()) are not estimated; their standard
# error is NA.
# Three ways to compute the Hessian ("auto" tries them in order):
#   louis     the identity of Louis (1982): the expected complete-data Hessian plus the posterior variance of the
#             complete-data score
#   gradient  central differences of the gradient from the EM identity (bifactor, covariance matrices, no integrated
#             variable)
#   hessian   second differences of the objective, about 2p^2 evaluations
# The step of the differences is adjusted to the curvature of each element (curve_step()), so the standard errors do not
# depend on the units of the data. The diagonal from direct differences is also used to check the first two ways: when it
# differs by more than 1%, go on to the next.
# "xpd" is the cross-product of the scores of the units (the cross-product of Mislevy 1984); it needs only 2p evaluations
# of the objective and is faster for large models, but it applies only to ML and is an approximation. "sandwich" is
# H^{-1} J H^{-1}, where J is the cross-product (R/estfun.R).

# Returns list(se, vcov (original scale), vcov_free (unbounded scale), estimate, method (differences of the EM
# gradient are recorded as "gradient"), n_eval, on_bend).
# Each element whose standard error is NA has a warning: an estimate that runs to infinity and those tied to it (a
# and b in a * (theta - b)); one exactly on a kink or a flat piece (on_bend: the other elements treat it as known; on
# a flat piece map gives the standard error of the prior); a random-effect standard deviation of almost 0; one that
# neither data nor prior determine. All are NA when the nodes are more than 2 posterior standard deviations apart,
# when the data are asymmetric_laplace() or double_exponential(), and when the likelihood has a kink in the
# integration variable (with a kink only "xpd" gives numbers).
# h is the first step of the differences on the unbounded scale; when the objective changes too little or too much it
# becomes about 2% of the conditional standard error of the element. A vector with laplace() has only "auto" and
# "hessian".
# Louis, T. A. (1982). Finding the observed information matrix when using the EM algorithm. JRSS B, 44(2), 226-233
cond_se <- function(fit, method = c("auto", "louis", "hessian", "xpd", "sandwich"), h = 1e-3) {
  method <- match.arg(method)
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba: cond_se() needs a cond_ecm() fit", call. = FALSE)
  if (is.null(fit$setup$laplace)) return(cond_se_impl(fit, method, h))
  if (!method %in% c("auto", "hessian")) {
    stop(sprintf("jaba: method = \"%s\" is not available with laplace(). Use \"auto\" or \"hessian\"", method), call. = FALSE)
  }
  # smooth_curve(), summary() and vcov() all need it, so compute it once and keep it
  laplace_keep(fit, list(fit$values, method, h), \() cond_se_impl(fit, method, h))
}

cond_se_impl <- function(fit, method, h) {
  # For a collapsed fit the objective is computed from the patterns (same value, much faster).
  # Within a class merged by total score each person has a different score vector (different items answered correctly), so
  # the cross-product must be computed person by person
  collapse <- !(method == "xpd" && isTRUE(fit$collapse$setup$by_score))
  fr <- fit_frame(fit, collapse = collapse)
  cm <- fr$cm
  blocks <- fr$blocks
  if (method == "xpd" && fit$prior != "ml") stop("jaba: method = \"xpd\" needs prior = \"ml\"", call. = FALSE)
  if (method %in% c("xpd", "sandwich")) check_unit_data(fit, sprintf("method = \"%s\"", method), held = TRUE)
  p <- fr$p
  # When the nodes are too far apart, the curvature of the objective comes from the grid and is not information in the data
  coarse <- coarse_grid(fit)
  # The contribution of the kinks to the curvature falls between the nodes, where differences do not see it. With kinks such
  # as min(theta - b, 1.5), "xpd" uses only the scores and is still acceptable
  kinks <- data_kinks(fit) || (method != "xpd" && fit_has_kinks(fit))
  if (coarse) {
    warning("jaba: the nodes are too far apart for standard errors (more than 2 posterior sds), so they are NA. ",
      "Fit again with more `n_nodes`", call. = FALSE)
  } else if (kinks && p > 0) {
    how <- if (data_kinks(fit)) paste(ald_name(fit), "data") else
      paste0(paste0(utils::head(kink_names(cm, fr$setup$weighted_decls, setdiff(fr$setup$latent, cm$latent$sum)), 3), "()", collapse = " and "),
        " of an integrated variable")
    warning("jaba: standard errors are NA, because the log-likelihood with ", how, " has kinks and no second ",
      "derivative. Use the posterior standard deviations of gibbs()", call. = FALSE)
  }
  nm <- fr$elements
  if (p == 0 || coarse || kinks) {
    x0 <- unlist(lapply(fr$shown, \(b) fit$values[[b$var]]), use.names = FALSE)
    se <- stats::setNames(rep(NA_real_, length(nm)), nm)
    V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
    return(laplace_join(structure(list(se = shape_elements(fr$shown, fit$values, se), se_vector = se, vcov = V, vcov_free = matrix(NA_real_, p, p),
      estimate = stats::setNames(x0, nm), method = method, n_eval = 0L, info_free = matrix(NA_real_, p, p)),
      class = "jaba_cond_se"), fit))
  }
  v0 <- fr$v0
  # An element of the lasso lies exactly at mu (set to 0 by soft thresholding): the objective is not differentiable
  # there, it has no standard error, and the other elements take it as fixed
  kink <- rep(FALSE, p)
  for (b in Filter(\(b) b$update == "lasso" && fit$setup$use_prior, blocks)) {
    at_mu <- which(fit$values[[b$var]] == laplace_args(cm, b, fit$values)$mu)
    kink[stats::na.omit(fr$index[[b$var]][at_mu])] <- TRUE
  }
  # "xpd" needs the value of each unit; with laplace() the gradient and u at that point are taken along; the others need
  # only the sum
  settled <- settled_curves(fit, fr, method, h, collapse, \(fr) if (method == "xpd") \(v) fr$unit_loglik(v, full = FALSE) else fr$point %||% fr$objective, kink)
  fr <- settled$fr
  curves <- settled$curves
  # The estimate lies on a kink of the parameter (the a of pmin(a, 1) is exactly 1): no second derivative either
  # (R/crease.R)
  creased <- frame_creases(fit, fr, curves)
  warn_crease(fr$names, creased)
  kink <- kink | nzchar(creased)
  curves <- leave_out(curves, nzchar(creased))
  n_eval <- curves$n_eval
  if (method == "xpd") {
    scores <- vapply(curves$steps, \(s) (s$up - s$down) / (2 * s$step), numeric(curves$n))
    scores <- matrix(scores, ncol = p)
    # Collapsed: each row is a pattern, and the cross-product is multiplied by the number of persons
    info <- if (is.null(fr$setup$freq)) crossprod(scores) else crossprod(scores, scores * unit_freq(fr$setup, nrow(scores)))
    used <- method
  } else if (method == "auto" && !is.null(curves$at$g)) {
    info <- -laplace_hessian(curves)
    used <- "gradient"
  } else {
    H <- frame_hessian(fr, if (method == "sandwich") "auto" else method, curves, settled$louis)
    info <- -H$hessian
    n_eval <- n_eval + H$n_eval
    used <- if (method == "sandwich") method else H$method
  }
  # Elements already known at the fit to have no maximum (an item that everyone answers wrong): the curvature there is not
  # information.
  # A gap of an ordered variable that shrinks to 0 does not count: the cutpoints themselves are finite
  gaps <- rep(vapply(blocks, \(b) !is.null(b$ordered_tr), logical(1)), vapply(blocks, block_n_free, numeric(1)))[fr$free]
  # The covariance matrix is singular: the diagonal element that goes to 0 is taken as known (the fit already said so), and
  # the other elements still have standard errors
  edge <- fr$names %in% fit$singular_cov
  curves <- leave_out(curves, edge)
  open <- curves$open
  away <- fr$names %in% fit$running_away & !gaps & !curves$flat & !open
  # Elements tied to those that ran away (a and b of a * (theta - b)) have no standard error either: taking the ones
  # that ran away as known would make it too small
  if (any(away)) {
    s <- 1 / sqrt(abs(diag(info)))
    R <- abs(info * outer(s, s))[, away, drop = FALSE]
    open <- open | away | (!curves$flat & apply(R > 0.9 & is.finite(R), 1, any))
  }
  # Another way to write a standard deviation (s1 * u1[g]): the differences measure no curvature; it also goes to 0
  say <- open | (curves$flat & fr$names %in% fit$at_zero)
  if (any(say)) warn_infinite(fr$names[say], near_zero(fr, say))
  # Elements on which the objective does not depend at all (for example loadings masked by mk = 1): the information is
  # 0, not identified, standard error NA
  flat <- curves$flat | open | kink
  bad <- !flat
  bad[bad] <- apply(!is.finite(info[!flat, !flat, drop = FALSE]), 1, any)
  if (any(bad)) {
    warning("jaba: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  flat <- flat | bad
  vcov_free <- matrix(NA_real_, p, p)
  keep <- which(!flat)
  if (length(keep) > 0) {
    grad <- \(t, h) fr$gradient_moving(replace(v0, keep, v0[keep] + t), h)[keep]
    free <- free_directions(fit, fr, info[keep, keep, drop = FALSE], keep, grad,
      if (method %in% c("auto", "louis", "sandwich")) NULL else \() -frame_hessian(fr, "auto", curves)$hessian[keep, keep, drop = FALSE])
    n_eval <- n_eval + free$n_eval
    inv <- invert_info(info[keep, keep, drop = FALSE], if (method != "xpd") grad, free$rest)
    if (is.null(inv$V)) {
      warning("jaba: the information matrix is singular; standard errors are NA", call. = FALSE)
    } else {
      if (!inv$positive) {
        warning("jaba: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
          call. = FALSE)
      }
      vcov_free[keep, keep] <- inv$V
    }
    if (method == "sandwich" && !is.null(inv$V)) {
      scores <- unit_scores(fr$unit_loglik, v0, curves$size / 10)[, keep, drop = FALSE]
      n_eval <- n_eval + 2 * p + 1
      # The scores of map do not add up to 0 (they cancel with the slope of the prior), so the cross-product is taken around the
      # mean
      vcov_free[keep, keep] <- inv$V %*% crossprod(sweep(scores, 2, colMeans(scores))) %*% inv$V
    }
    if (any(free$tied)) {
      flat[keep[free$tied]] <- TRUE
      vcov_free[flat, ] <- NA_real_
      vcov_free[, flat] <- NA_real_
    }
    tied <- keep[free$tied]
    warn_not_identified(whole_names(fr$names, tied), fit$prior, all(fr$names[tied] %in% fit$running_together))
  }
  # Delta method: the Jacobian on the original scale (only unpack is run, the objective is not computed)
  x0 <- fr$x(v0)
  Jm <- unname(fr$jacobian(v0))
  # Elements that touch a coordinate with information 0 have no standard error; that coordinate must not be taken as known
  # (when the covariance matrix is singular, the square of the diagonal element that goes to 0 is much smaller than the
  # element itself, and this does not count as touching)
  touch <- abs(Jm) > ifelse(outer(rep(TRUE, length(x0)), edge), 0.01 * abs(x0), 0)
  lost <- rowSums(touch[, flat, drop = FALSE]) > 0
  V <- Jm[, !flat, drop = FALSE] %*% vcov_free[!flat, !flat, drop = FALSE] %*% t(Jm[, !flat, drop = FALSE])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # Elements without a standard error only because of the diagonal element that goes to 0 (a variance of nearly 0): give the
  # reason
  gone <- lost & rowSums(touch[, flat & !edge, drop = FALSE]) == 0
  if (any(gone)) {
    warning("jaba: no standard error for ", paste(nm[gone], collapse = ", "), ": the covariance matrix is singular at the estimate, and the ",
      "part of it that goes to 0 is a large part of this value", call. = FALSE)
  }
  # Elements that were not estimated (fixed, on a bound of the range) also have a Jacobian of 0 on the original scale; their
  # standard error is set to NA
  se[lost | rowSums(abs(Jm)) == 0] <- NA
  names(se) <- nm
  V[is.na(se), ] <- NA
  V[, is.na(se)] <- NA
  if (isTRUE(abs(fit$grid_gap %||% 0) > 5e-3) && !isTRUE(fit$bad_grid)) warn_grid_se(fit, method, h, se)
  out <- structure(list(se = shape_elements(fr$shown, fit$values, se), se_vector = se, vcov = V, vcov_free = vcov_free,
    estimate = stats::setNames(x0, nm), method = used, n_eval = n_eval, info_free = info, on_bend = fr$names[nzchar(creased)]), class = "jaba_cond_se")
  if (is.null(fr$point)) return(out)
  # The covariance of u is V plus the part that comes from the uncertainty of the parameters
  J <- laplace_slope(curves)[, !flat, drop = FALSE]
  spread <- J %*% vcov_free[!flat, !flat, drop = FALSE]
  cross <- Jm[, !flat, drop = FALSE] %*% t(spread)
  cross[is.na(se), ] <- NA
  laplace_join(out, fit, cross, curves$at$V + spread %*% t(J))
}

# The objective changed a little on a finer grid: the curvature may differ more (in directions where the ML is flat), so
# compute the standard errors once more on that grid and compare
warn_grid_se <- function(fit, method, h, se) {
  n <- fit$grid_check$finer
  if (is.null(n) || is.null(fit$setup$grid_z)) return(invisible())
  finer <- fit
  finer$collapse <- NULL
  other <- tryCatch({
    s <- keep_seed(ecm_setup(fit$cm, fit$plan, fit$prior, n, fit$adaptive))
    s$adaptive <- isTRUE(fit$adaptive)
    s$unit <- fit$setup$unit
    finer$setup <- place_nodes(fit$cm, s, fit$values)
    finer$grid_gap <- 0
    suppressWarnings(cond_se(finer, method = method, h = h))$se_vector
  }, error = function(e) NULL)
  if (is.null(other)) return(invisible())
  off <- abs(log(se / other))
  off[!is.finite(off)] <- 0
  off[is.na(other) != is.na(se)] <- Inf
  bad <- order(-off)[seq_len(sum(off > 0.1))]
  if (length(bad) == 0) return(invisible())
  warn_as("jaba_coarse_grid", sprintf(paste0("the grid is too coarse for the standard errors of %s: %.3g, and %.3g with %s nodes. ",
    "Fit again with n_nodes = %s"), paste(c(utils::head(names(se)[bad], 5), if (length(bad) > 5) "..."), collapse = ", "), se[bad[1]],
    other[bad[1]], paste(n, collapse = " x "), if (length(n) == 1) n else sprintf("c(%s)", paste(sprintf("%s = %d", names(n), as.integer(n)),
      collapse = ", "))))
}

# Put the elements joined into one vector back into the original shape of each variable
shape_elements <- function(blocks, values, x) {
  at <- 0
  out <- list()
  for (b in blocks) {
    v <- values[[b$var]]
    v[] <- x[at + seq_along(v)]
    out[[b$var]] <- v
    at <- at + length(v)
  }
  out
}

# An asymmetric_laplace of the data (or of a latent variable) has kinks. The prior of a parameter (lasso) has one only at
# mu and is handled separately
data_kinks <- function(fit) {
  reads_ald(fit$cm, setdiff(fit$setup$active_decls, which(vapply(fit$cm$ir$decls, \(d) d$target %in% fit$setup$params, logical(1)))))
}

# Messages use the name that the user wrote in the declaration of the data: double_exponential() and asymmetric_laplace()
# are the same density
ald_name <- function(fit) {
  target <- vapply(Filter(\(k) reads_ald(fit$cm, k), fit$setup$active_decls), \(k) fit$cm$ir$decls[[k]]$target, character(1))
  own <- Filter(\(s) is.call(s) && identical(s[[1]], as.name("~")) && any(setdiff(target, fit$setup$params) %in% all.vars(s[[2]])),
    as.list(fit$cm$source$model$expr))
  if (any(vapply(own, \(s) "asymmetric_laplace" %in% all.names(s), logical(1))) || length(own) == 0) "asymmetric_laplace()" else "double_exponential()"
}

# Plus the kinks in an integrated variable: min(theta - b, 1.5), max(), abs()
fit_has_kinks <- function(fit) isTRUE(fit$setup$kinks) || data_kinks(fit)

coarse_grid <- function(fit) isTRUE(fit$grid_check$collapsed) || any(!(fit$grid_check$spacing %||% 0 <= 2))

# The step and the curvature of each free coordinate near v0 (curve_step()). eval_at(v) returns the objective, or the
# value of each unit. Coordinates in skip are not computed.
# The search for the step starts at h times the own unit of the parameter (fr$unit); everything returned is on the scale
# of v
frame_curves <- function(fr, h = 1e-3, eval_at = fr$objective, skip = rep(FALSE, fr$p)) {
  p <- fr$p
  v0 <- fr$v0
  unit <- fr$unit
  n_eval <- 1
  collapsed <- !is.null(fr$setup$freq)
  total <- \(x) if (is.list(x)) x$value else if (length(x) > 1 && collapsed) sum(x * unit_freq(fr$setup, length(x))) else sum(x)
  at0 <- eval_at(v0)
  linear <- unlist(lapply(fr$blocks, free_is_linear))[fr$free]
  steps <- lapply(seq_len(p), \(i) {
    if (skip[i]) return(list(up = at0, down = at0, step = h * unit[i], curv = 0, flat = TRUE, open = FALSE))
    s <- curve_step(\(t) {
      n_eval <<- n_eval + 2
      e <- replace(numeric(p), i, t * unit[i])
      list(up = eval_at(v0 + e), down = eval_at(v0 - e))
    }, total(at0), total, h, linear[i], abs(v0[i] / unit[i]))
    s$step <- s$step * unit[i]
    s$curv <- s$curv / unit[i]^2
    s
  })
  curv <- vapply(steps, `[[`, numeric(1), "curv")
  # Elements without a unit (log and logit scales) can be compared directly: a curvature below one hundred-millionth of the
  # largest is taken as 0
  flat <- vapply(steps, `[[`, logical(1), "flat") | (!linear & abs(curv) <= 1e-8 * max(0, abs(curv[!linear]), na.rm = TRUE))
  list(at = if (is.list(at0)) at0, steps = steps, size = vapply(steps, `[[`, numeric(1), "step"), curv = curv, flat = flat,
    open = vapply(steps, `[[`, logical(1), "open"), n = length(at0), n_eval = n_eval)
}

# Coordinates that stopped on a kink (out) are taken as known; their differences are not looked at
leave_out <- function(curves, out) {
  curves$curv[out] <- 0
  curves$flat[out] <- TRUE
  curves$open[out] <- FALSE
  curves
}

# The diagonal of the Hessian differs by less than 1% from the curvature by direct differences
hessian_agrees <- function(H, curves) {
  use <- which(!curves$flat & !curves$open)
  all(is.finite(H[use, use])) && all(abs(diag(H)[use] + curves$curv[use]) <= 0.01 * abs(curves$curv[use]))
}

# An fr for which the differences of the objective (frame_curves()) agree with the way the nodes are placed. Variables
# that are normal given the other integrated variables have only 3 nodes (R/latent_exact.R): the integral is exact
# where the nodes were placed, and so is the formula of Louis, but no longer when the nodes stay and the parameters
# move further.
# For a random slope with a very small standard deviation, the standard error on the log scale is very large and the step
# is necessarily long: when the differences do not agree with Louis, place the nodes again as the parameters move and take
# the differences once more
settled_curves <- function(fit, fr, method, h = 1e-3, collapse = TRUE, eval_of = \(fr) fr$objective, skip = rep(FALSE, fr$p)) {
  curves <- frame_curves(fr, h, eval_of(fr), skip = skip)
  louis <- NULL
  if (length(fr$setup$exact_vars) > 0 && nodes_move(fr$setup) && is.null(fr$setup$laplace)) {
    if (method %in% c("auto", "louis", "sandwich")) louis <- fr$louis()
    if (any(curves$open) || method == "hessian" || (!is.null(louis) && !hessian_agrees(louis, curves))) {
      fr <- fit_frame(fit, collapse = collapse, follow = TRUE)
      n <- curves$n_eval
      curves <- frame_curves(fr, h, eval_of(fr), skip = skip)
      curves$n_eval <- curves$n_eval + n
    }
  }
  list(fr = fr, curves = curves, louis = louis)
}

# The Hessian of the objective at v0. auto: Louis, differences of the gradient, second differences of the objective; uses
# the first one that agrees with the diagonal from direct differences.
# Coordinates that are flat or ran to infinity (curves$flat, curves$open) are not looked at
frame_hessian <- function(fr, method = "auto", curves = frame_curves(fr), louis = NULL) {
  p <- fr$p
  use <- which(!curves$flat & !curves$open)
  agrees <- \(H) hessian_agrees(H, curves)
  if (method != "hessian") {
    H <- louis %||% fr$louis()
    if (is.null(H) && method == "louis") {
      stop("jaba: method = \"louis\" does not cover this model (a bifactor reduction, a covariance matrix, class probabilities, ",
        "or no integrated variable). Use method = \"auto\"", call. = FALSE)
    }
    if (!is.null(H) && agrees(H)) return(list(hessian = H, method = "louis", n_eval = 4 * p + 1))
    if (method == "louis") {
      stop("jaba: method = \"louis\" does not agree with a direct difference of the objective at this fit. Use method = \"auto\"",
        call. = FALSE)
    }
    H <- fr$dense()
    if (agrees(H)) return(list(hessian = H, method = "gradient", n_eval = 2 * p))
  }
  v0 <- fr$v0
  f <- fr$objective
  size <- curves$size
  H <- diag(-curves$curv, p)
  for (a in seq_along(use)) for (b in seq_len(a - 1)) {
    i <- use[a]
    j <- use[b]
    ei <- replace(numeric(p), i, size[i])
    ej <- replace(numeric(p), j, size[j])
    H[i, j] <- H[j, i] <- (f(v0 + ei + ej) - f(v0 + ei - ej) - f(v0 - ei + ej) + f(v0 - ei - ej)) / (4 * size[i] * size[j])
  }
  list(hessian = H, method = "hessian", n_eval = 2 * length(use) * max(length(use) - 1, 0))
}

# The directions in which parameters can move together without changing the objective (adding c to the mean of ability and
# to all difficulties in the Rasch model, perfectly collinear covariates).
# Every method uses the same test, so that one does not give NA and another a very large number:
# 1. The candidate directions are those with small eigenvalues of information() (the information of method = "auto", first
#    scaled to diagonal 1).
# 2. Place the nodes again as the parameters move and take the differences of the gradient once more along these
#    directions (whiten()). Those whose curvature is only rounding error are flat.
# 3. For ML, in a truly flat direction the likelihood of no person changes; in an identified direction the sum of squares
#    of the persons' scores is about equal to the curvature.
#    When the curvature is above 0 but the scores of all persons are 0, that curvature comes from the grid (a two-factor
#    model without rotation).
# Returns tied (the elements in the flat directions) and rest (an orthogonal basis of the remaining directions, with
# coordinates in multiples of the "conditional standard error"; NULL when there is no flat direction)
free_directions <- function(fit, fr, info, keep, grad, information = NULL) {
  p <- ncol(info)
  out <- list(tied = logical(p), rest = NULL, n_eval = 0)
  split <- function(A) {
    s <- 1 / sqrt(abs(diag(A)))
    R <- A * outer(s, s)
    list(s = s, ev = eigen((R + t(R)) / 2, symmetric = TRUE))
  }
  ml <- identical(fit$prior, "ml")
  limit <- if (ml) 0.02 else if (p <= 60) 1e-3 else 1e-4
  e <- split(info)
  if (!all(is.finite(e$s)) || min(e$ev$values) >= limit) return(out)
  if (!is.null(information)) {
    A <- information()
    if (all(is.finite(A)) && all(diag(A) > 0)) e <- split(A)
  }
  near <- which(e$ev$values < limit)
  # A very negative eigenvalue: not a maximum, not flat
  near <- near[e$ev$values[near] > -1e-3]
  if (length(near) == 0) return(out)
  basis <- sweep(e$s * e$ev$vectors, 2, sqrt(pmax(abs(e$ev$values), 1e-12)), "/")
  w <- tryCatch(whiten(grad, numeric(p), basis, flat = near), error = function(err) NULL)
  if (is.null(w)) return(out)
  B <- w$basis[, near, drop = FALSE]
  none <- w$sign[near] == 0 | sqrt(colSums((B / e$s)^2)) > 2e5
  F <- B[, none, drop = FALSE]
  left <- which(!none)
  if (ml && length(left) > 0) {
    G <- direction_scores(fit, fr, keep, B[, left, drop = FALSE])
    if (!is.null(G)) {
      out$n_eval <- 2 * length(left)
      g <- eigen(G, symmetric = TRUE)
      F <- cbind(F, B[, left, drop = FALSE] %*% g$vectors[, g$values < 0.01, drop = FALSE])
    }
  }
  if (ncol(F) == 0) return(out)
  Z <- F / e$s
  Q <- qr.Q(qr(sweep(Z, 2, sqrt(colSums(Z^2)), "/")), complete = TRUE)
  on <- sqrt(rowSums(Q[, seq_len(ncol(F)), drop = FALSE]^2))
  out$tied <- on > 0.02 * max(on)
  out$rest <- Q[, -seq_len(ncol(F)), drop = FALSE]
  out
}

# The slopes of each person's log-likelihood along several directions, summed as cross-products. NULL when there are not
# enough persons (fewer than five times the parameters) or the data are not divided by person
direction_scores <- function(fit, fr, keep, B, h = 0.01) {
  if (!is.null(fit$setup$laplace) || inherits(tryCatch(check_unit_data(fit, "", held = TRUE), error = identity), "error")) return(NULL)
  # Classes merged by total score have only the mean, so compute person by person
  if (!is.null(fr$setup$freq) && isTRUE(fr$setup$by_score)) fr <- fit_frame(fit, collapse = FALSE)
  at <- \(d) fr$unit_moving(replace(fr$v0, keep, fr$v0[keep] + d))
  S <- tryCatch(apply(B, 2, \(d) {
    # A step of at most 0.05 on the log scale; further away it is no longer a slope
    t <- min(h, 0.05 / max(abs(d / fr$unit[keep])))
    (at(t * d) - at(-t * d)) / (2 * t)
  }), error = function(e) NULL)
  if (is.null(S) || !all(is.finite(S))) return(NULL)
  # The fixed values of fix(as_data = TRUE) come last, each counting as one unit
  freq <- unit_freq(fr$setup, nrow(S)) %||% rep(1, nrow(S))
  if (sum(freq) < 5 * fr$p) return(NULL)
  crossprod(S, S * freq)
}

# Inverse of the information matrix. First scale the diagonal to 1. Covariates that are not centred (years, an x far
# from 0) bring the correlation of intercept and slope very close to 1, and the error of the differences then hides
# the smallest eigenvalue: take the differences of the gradient once more along the eigenvectors, which makes the
# curvature in those directions accurate (whiten()).
# rest: look only at these directions, the others are flat (free_directions())
invert_info <- function(info, grad = NULL, rest = NULL) {
  s <- 1 / sqrt(abs(diag(info)))
  W <- rest %||% diag(length(s))
  R <- crossprod(W, (info * outer(s, s)) %*% W)
  if (ncol(R) == 0) return(list(V = matrix(0, length(s), length(s)), positive = TRUE))
  ev <- eigen((R + t(R)) / 2, symmetric = TRUE)
  low <- min(ev$values)
  if (!is.null(grad) && low < (if (length(s) <= 60) 1e-3 else 1e-4) && low > -1e-3) {
    basis <- sweep(s * (W %*% ev$vectors), 2, sqrt(pmax(abs(ev$values), 1e-12)), "/")
    w <- tryCatch(whiten(grad, numeric(length(s)), basis), error = function(e) NULL)
    if (!is.null(w) && all(w$sign > 0)) return(list(V = tcrossprod(w$basis), positive = TRUE))
  }
  V <- tryCatch(solve(R), error = function(e) NULL)
  list(V = if (!is.null(V)) (W %*% V %*% t(W)) * outer(s, s), positive = low > 0)
}

# When every element of a variable is included, give only the name of the variable
whole_names <- function(names, at) {
  v <- coordinate_vars(names)
  all_in <- vapply(split(seq_along(names) %in% at, v), all, logical(1))
  unique(ifelse(all_in[v[at]], v[at], names[at]))
}

warn_not_identified <- function(who, prior, together = FALSE) {
  if (length(who) == 0) return(invisible())
  some <- paste(c(utils::head(who, 5), if (length(who) > 5) "..."), collapse = ", ")
  if (together) {
    warn_as("jaba_not_identified", "no standard error for ", some, ": they go to infinity together (complete separation, or a group in ",
      "which everyone gives the same answer). Use ", if (identical(prior, "ml")) "prior = \"map\"" else "a tighter prior")
    return(invisible())
  }
  warn_as("jaba_not_identified", "the data do not identify ", some,
    ": the objective stays the same when they move together (collinear covariates, or a free mean or SD that the other parameters ",
    "can take over). They have no standard error (NA). Leave one out, set it to a known value with fix(), or ",
    if (identical(prior, "ml")) "use prior = \"map\"" else "give it a prior that is not flat")
}

# how is the result of frame_creases()
warn_crease <- function(names, how, what = "no standard error for ", rest = paste0("The other standard errors take it as known. ",
                        "Use the posterior standard deviations of gibbs()")) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  if (any(how == "bend")) {
    warn_as("jaba_crease", what, some(names[how == "bend"]),
      ": the estimate lies on or next to a bend of the model (pmin(), pmax(), abs(), ifelse()), where the objective has a different slope on each side. ",
      rest)
  }
  if (any(how == "flat")) {
    warn_as("jaba_crease", what, some(names[how == "flat"]),
      ": the objective does not change when the value moves, because a function such as pmax() or ifelse() is flat there. ", rest)
  }
}

# Among the positive parameters (standard deviations) without a standard error, those for which the objective hardly
# changes on the way to 0
near_zero <- function(fr, open) {
  positive <- as.logical(unlist(lapply(fr$blocks, \(b) rep_len(identical(as.numeric(b$support), c(0, Inf)), block_n_free(b)))))[fr$free]
  value <- \(v) tryCatch(suppressWarnings(ecm_objective(fr$cm, place_nodes(fr$cm, fr$setup, fr$at(v)), fr$at(v))$value), error = function(e) NA_real_)
  out <- logical(fr$p)
  for (i in which(open & positive)) {
    f <- vapply(c(0, -3), \(t) value(replace(fr$v0, i, fr$v0[i] + t)), numeric(1))
    out[i] <- isTRUE(abs(f[2] - f[1]) < 0.5)
  }
  out[open]
}

warn_infinite <- function(who, zero = logical(length(who))) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  low <- unique(who[zero])
  who <- unique(who[!zero])
  if (length(low) > 0) {
    warning("jaba: no standard error for ", some(low), ": the objective is almost flat from the estimate down to 0, so the data cannot tell the ",
      "value from 0. Compare with the model without it, or use prior = \"map\" with a prior that is 0 at 0", call. = FALSE)
  }
  if (length(who) == 0) return(invisible())
  warning("jaba: no standard error for ", some(who),
    ": the objective is not curved like that of a finite estimate. The estimate probably goes to infinity ",
    "(complete separation, or an item that everyone passes). Use prior = \"map\"", call. = FALSE)
}

# The step for the differences of one element: the second difference of the objective should be around 4e-4, that is,
# a step of 0.02 (conditional) standard errors. Try t first and change it only when it is not suitable.
# The log and logit scales (linear = FALSE) have no unit, and the step is at most 0.05; for elements on the original scale
# it can keep growing.
# flat: no step changes anything. open: after the step was changed, the second difference at twice the distance is not
# four times as large. Within 0.02 standard errors of a finite estimate the curve is always a parabola, so this means
# that the estimate ran to infinity (complete separation), and the curvature there must not be taken as information
curve_step <- function(pair, f0, total, t, linear, size) {
  aim <- 4e-4
  noise <- 1e3 * .Machine$double.eps * (1 + abs(f0))
  cap <- if (linear) 1e12 * max(1, size) else max(0.05, t)
  second <- \(p) 2 * f0 - total(p$up) - total(p$down)
  out <- function(p, t, flat = FALSE, open = FALSE) {
    list(up = p$up, down = p$down, step = t, curv = if (flat || open) 0 else second(p) / t^2, flat = flat, open = open)
  }
  lo <- 0
  hi <- Inf
  first <- t
  for (k in 1:60) {
    p <- pair(t)
    d <- abs(second(p))
    ok <- is.finite(d)
    if (ok && d > noise && (d >= aim / 100 && d <= 10 * aim || d < aim && t >= cap)) {
      if (t == first) return(out(p, t))
      far <- abs(second(pair(2 * t))) / d
      return(out(p, t, open = !isTRUE(far > 1.5 && far < 8)))
    }
    if (ok && d <= aim) lo <- t else hi <- t
    if (lo >= cap) return(out(p, t, flat = TRUE))
    if (hi < 1.01 * lo) break
    new <- if (!ok) t / 30 else if (d > noise) t * sqrt(aim / d) else 30 * t
    if (new <= lo || new >= hi) new <- if (lo > 0) sqrt(lo * hi) else t / 30
    t <- min(new, cap)
  }
  out(p, t, open = TRUE)
}

# Whether an element on the unbounded scale is on the original scale (has a unit): elements without a range, the first one
# of an ordered variable, the off-diagonal of the Cholesky factor of a covariance matrix
free_is_linear <- function(b) {
  n <- block_n_free(b)
  if (!is.null(b$ordered_tr)) {
    out <- logical(n)
    if (!is.finite(b$ordered_tr$lower)) out[vapply(b$ordered_tr$blocks, `[`, numeric(1), 1L)] <- TRUE
    return(out)
  }
  if (b$update == "dirichlet") return(logical(n))
  if (b$update %in% c("invwishart", "wishart")) {
    at <- which(lower.tri(diag(b$dim), diag = TRUE), arr.ind = TRUE)
    return(at[, 1] != at[, 2])
  }
  rep_len(sup_open(b$support), n)
}

# The log marginal likelihood of each unit (one value per unit of the integrated variable), for xpd
unit_log_marginal <- function(cm, setup, values) {
  joint <- node_loglik(cm, setup, values)
  # bifactor: the groups of the same person are not independent over g, so the scores must be per person
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, 0, person_only = TRUE))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- sweep(joint, 2, setup$log_prior_nodes, "+")
  }
  row_logsumexp(joint)
}

#' @export
print.jaba_cond_se <- function(x, ...) {
  cat(sprintf("jaba standard errors (%s, %d evaluations)\n", x$method, x$n_eval))
  print(as_cond_table(data.frame(par = names(x$se_vector), estimate = unname(x$estimate), se = unname(x$se_vector))), ...)
  invisible(x)
}
