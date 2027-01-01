# Checks of an ECM result: monotone, gradient, another search with optim(), other starting values, derivatives at the
# bounds, grid, collapse

#' Checks of an ECM fit
#'
#' One row per check:
#' * `monotone`: the smallest change of the objective between iterations. It must
#'   not fall;
#' * `gradient`: the largest absolute numerical gradient of the marginal
#'   objective over the free elements (not at a bound), on the unconstrained
#'   scale. The limit grows with the square root of the number of units, like the
#'   precision of the estimates;
#' * `optim_gain`: how much higher the objective gets when `stats::optim()`
#'   (BFGS on the unconstrained scale) starts from the ECM solution;
#' * `optim_diff`: the largest change of a parameter in that search. It has no
#'   limit, because a flat objective moves a parameter without a gain;
#' * `starts`: how much higher the objective gets from `n_start` random starting
#'   values. A gain means that the fit is a local maximum. The best values found are
#'   then in `attr(x, "better")`, ready for `cond_ecm(init = )`;
#' * `bound_gradient`: the largest one-sided derivative, from the bound into the
#'   allowed range, over the elements that end on a bound. At a maximum it is
#'   not above 0;
#' * `node_spacing`: the largest distance between quadrature nodes in posterior
#'   standard deviations (above 1.5 the integral is not accurate, above 2 the
#'   standard errors are not usable);
#' * `grid_change`: how much the objective moves on a finer grid;
#' * `rows_wrong`: the number of data rows that are not in the objective exactly
#'   once;
#' * `collapse_diff`: the difference between the objective with and without
#'   merging persons;
#' * `unbounded`: the number of data variables whose standard deviation goes to 0
#'   (`fit$unbounded` has their names), where the likelihood has no maximum.
#'
#' @param fit A result of [cond_ecm()].
#' @param n_start Number of random starting values to fit again from; 0 skips this
#'   check.
#' @param seed Seed for the starting values. The random numbers of the session
#'   are then not touched.
#' @return A data frame of class `jaba_cond_check` with `check`, `worst`,
#'   `limit`, `passed` and `detail`. `passed` is `NA` for a check that does not
#'   apply or has no limit; `attr(x, "passed")` is `TRUE` when no check
#'   failed. `x$gradient` gives the value `worst` of the check `gradient`, and
#'   so on for the others.
#' @noRd
cond_check_ecm <- function(fit, n_start = 3, seed = NULL) {
  if (!inherits(fit, "jaba_cond_ecm") && !inherits(fit, "jaba_cond_cml")) {
    stop("jaba: cond_check_ecm() needs a cond_ecm() fit", call. = FALSE)
  }
  if (!is.numeric(n_start) || length(n_start) != 1 || !isTRUE(n_start >= 0 && n_start == round(n_start))) {
    stop("jaba: `n_start` must be a whole number, 0 or more", call. = FALSE)
  }
  k <- if (inherits(fit, "jaba_cond_cml")) check_cml_values(fit) else check_ecm_values(fit)
  if (inherits(fit, "jaba_cond_cml")) {
    n_unit <- 1
    kinks <- FALSE
    starts <- list(gain = NA_real_, detail = "not used for conditional ML")
  } else {
    n_unit <- max(1, stats::nobs(fit))
    kinks <- fit_has_kinks(fit)
    starts <- if (n_start == 0) list(gain = NA_real_, detail = "not run") else if (is.null(seed)) other_starts(fit, n_start) else
      keep_seed({
        set.seed(seed)
        other_starts(fit, n_start)
      })
  }
  small <- 1e-6 * (1 + abs(k$objective))
  rows <- list(
    list("monotone", k$monotone, -small, k$monotone >= -small, ""),
    list("gradient", k$gradient, 0.01 * sqrt(n_unit), k$gradient <= 0.01 * sqrt(n_unit), k$where),
    list("optim_gain", k$optim_gain, max(1e-4, small), k$optim_gain <= max(1e-4, small), ""),
    list("optim_diff", k$optim_diff, NA, NA, "no limit"),
    list("starts", starts$gain, max(1e-3, small), starts$gain <= max(1e-3, small), starts$detail),
    list("bound_gradient", k$bound_gradient, 0.01 * sqrt(n_unit), k$bound_gradient <= 0.01 * sqrt(n_unit), ""),
    list("node_spacing", k$node_spacing, 1.5, k$node_spacing <= 1.5, "posterior sds"),
    list("grid_change", k$grid_change, 0.1, abs(k$grid_change) <= 0.1, ""),
    list("rows_wrong", k$rows_wrong, 0, k$rows_wrong == 0, ""),
    list("collapse_diff", k$collapse_diff, small, abs(k$collapse_diff) <= small, ""),
    list("unbounded", k$unbounded, 0, k$unbounded == 0, paste(fit$unbounded, collapse = ", "))
  )
  col <- function(j, type) vapply(rows, \(r) as.vector(r[[j]], typeof(type)), type)
  out <- data.frame(check = col(1, ""), worst = col(2, 0), limit = col(3, 0), passed = col(4, NA), detail = col(5, ""))
  if (kinks) {
    # A derivative at a kink has no meaning
    at <- out$check %in% c("gradient", "optim_gain")
    out$passed[at] <- NA
    out$detail[at] <- "not judged: the likelihood has kinks"
  }
  out$detail[is.na(out$worst) & out$detail %in% c("", "posterior sds")] <- "does not apply"
  out <- as_cond_check(out, title = sprintf("Checks of a cond_ecm() fit (converged = %s)", fit$converged %||% NA))
  attr(out, "better") <- starts$better
  out
}

# Runs again from random starting values: the model's own starting values, scattered on the free scale. How much higher
# the objective gets than before
other_starts <- function(fit, n_start) {
  cm <- fit$cm
  top <- utils::tail(fit$objective, 1)
  runs <- lapply(seq_len(n_start), \(i) tryCatch(
    suppressMessages(suppressWarnings(cond_ecm(cm, fit$plan, prior = fit$prior, n_nodes = fit$n_nodes, adaptive = fit$adaptive,
      init = jitter_values(cm, cm$values)))), error = function(e) NULL))
  value <- vapply(runs, \(f) if (is.null(f)) NA_real_ else utils::tail(f$objective, 1), numeric(1))
  if (!any(is.finite(value))) return(list(gain = NA_real_, detail = "no start gave a finite objective"))
  near <- sum(abs(value - top) <= 1e-3 + 1e-6 * abs(top), na.rm = TRUE)
  best <- which.max(value)
  gain <- value[best] - top
  higher <- gain > max(1e-3, 1e-6 * (1 + abs(top)))
  list(gain = gain, better = if (higher) runs[[best]]$values,
    detail = if (higher) "a start ends higher: fit again with init = attr(x, \"better\")" else
      sprintf("%d of %d starts end at the same height", near, n_start))
}

check_cml_values <- function(fit) {
  b <- fit$plan$.cml
  pack <- \(values) unlist(lapply(b$vars, \(v) to_free(values[[v]][b$free[[v]]], sup_at(b$support[[v]], b$free[[v]]))))
  unpack <- function(u) {
    values <- fit$values
    at <- 0
    for (v in b$vars) {
      idx <- which(b$free[[v]])
      values[[v]][idx] <- from_free(u[at + seq_along(idx)], sup_at(b$support[[v]], idx))
      at <- at + length(idx)
    }
    values
  }
  u0 <- pack(fit$values)
  f <- \(u) { val <- cml_logpost(fit$cm, unpack(u), prior = fit$prior == "map"); if (is.finite(val)) val else -1e300 }
  none <- list(objective = f(u0), where = "", bound_gradient = 0, node_spacing = NA_real_, grid_change = NA_real_, rows_wrong = 0,
    collapse_diff = NA_real_, unbounded = 0)
  if (length(u0) == 0) return(c(list(monotone = 0, gradient = 0, optim_gain = 0, optim_diff = 0), none))
  opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14, maxit = 500))
  x0 <- unlist(fit$values[b$vars], use.names = FALSE)
  x1 <- unlist(unpack(opt$par)[b$vars], use.names = FALSE)
  c(list(monotone = 0, gradient = fit$gradient, optim_gain = opt$value - f(u0), optim_diff = max(abs(x1 - x0))), none)
}

check_ecm_values <- function(fit) {
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  # Differences and optim() work in the unit of each parameter
  blocks <- with_units(fit$plan[setup$params], setup$unit)
  # Elements that stopped at the end of their range (bounds, ±Inf on the unbounded scale) stay fixed; only the other
  # elements are checked
  space <- free_space(blocks, fit$values)
  u_hat <- space$u
  free <- space$free
  unpack <- function(u) ecm_unpack(blocks, u, fit$values, ordered_free = TRUE)
  monotone <- if (length(fit$objective) > 1) min(diff(fit$objective)) else 0
  value_at <- function(values) ecm_objective(cm, setup, values)$value
  chk <- fit$grid_check
  rows <- fit$rows_used
  more <- list(objective = utils::tail(fit$objective, 1),
    bound_gradient = bound_gradient(blocks, fit$values, value_at),
    node_spacing = if (is.null(chk)) NA_real_ else if (isTRUE(chk$collapsed)) Inf else max(chk$spacing),
    grid_change = chk$change %||% NA_real_,
    rows_wrong = if (is.null(rows)) NA_real_ else sum(abs(rows$used - rows$times)),
    collapse_diff = if (is.null(fit$collapse)) NA_real_ else
      value_at(fit$values) - ecm_objective(fit$cm, fit$setup, fit$values)$value,
    unbounded = length(fit$unbounded)
  )
  if (!any(free)) return(c(list(monotone = monotone, gradient = 0, where = "", optim_gain = 0, optim_diff = 0), more))
  objective <- function(u) {
    full <- u_hat
    full[free] <- u
    val <- ecm_objective(cm, setup, unpack(full))$value
    if (is.finite(val)) val else -1e300
  }
  h <- 1e-5
  grad <- numeric(length(u_hat))
  grad[free] <- vapply(seq_len(sum(free)), \(i) {
    e <- replace(numeric(sum(free)), i, h)
    (objective(u_hat[free] + e) - objective(u_hat[free] - e)) / (2 * h)
  }, numeric(1))
  x_hat <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  at_bound <- unlist(lapply(blocks, \(b) {
    x <- fit$values[[b$var]]
    if (b$update == "dirichlet") return(unlist(lapply(simplex_rows(b), \(e) rep(any(x[e] < 1e-8), length(e) - 1))))
    if (!is.null(b$ordered_tr)) {
      ab <- logical(length(x))
      lo <- b$ordered_tr$lower
      for (pos_b in b$ordered_tr$blocks) {
        vals <- as.numeric(x)[pos_b]
        if (is.finite(lo)) ab[pos_b[1L]] <- abs(vals[1L] - lo) < 1e-8
        if (length(pos_b) > 1L) ab[pos_b[-1L]] <- diff(vals) < 1e-8
      }
      return(ab)
    }
    # A covariance matrix has no boundary on the log-Cholesky scale; only an eigenvalue near 0 counts as on the boundary
    if (b$update %in% c("invwishart", "wishart")) {
      ev <- eigen(matrix(x, b$dim), symmetric = TRUE, only.values = TRUE)$values
      return(rep(min(ev) < 1e-8, block_n_free(b)))
    }
    abs(x - sup_side(b$support, 1)) < 1e-8 | abs(x - sup_side(b$support, 2)) < 1e-8
  }))
  opt <- tryCatch(stats::optim(u_hat[free], objective, method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500)),
    error = function(e) stats::optim(u_hat[free], objective, method = "Nelder-Mead",
      control = list(fnscale = -1, reltol = 1e-14, maxit = 1000)))
  u_opt <- u_hat
  u_opt[free] <- opt$par
  x_opt <- unlist(lapply(blocks, \(b) unpack(u_opt)[[b$var]]), use.names = FALSE)
  interior <- !at_bound & free
  c(list(
    monotone = monotone,
    gradient = if (any(interior)) max(abs(grad[interior])) else 0,
    where = if (any(interior)) paste("largest at", coordinate_names(blocks)[interior][which.max(abs(grad[interior]))]) else "",
    optim_gain = opt$value - objective(u_hat[free]),
    optim_diff = max(abs(x_opt - x_hat))
  ), more)
}

#' Marginal log-likelihood of every person for every draw
#'
#' For posterior draws of [cond_gibbs()], the log-likelihood of each person's
#' data given the parameters, with the variables marked `quadrature()` or
#' `enumerate()` (ability, speed, class) integrated out by the same quadrature
#' as in [cond_ecm()]. The drawn values of these variables are not used.
#'
#' This is the likelihood that WAIC and leave-one-out cross-validation need
#' to compare models with different latent variables (Merkle, Furr and
#' Rabe-Hesketh, 2019). `loo::loo()` and `loo::waic()` use it.
#'
#' The model must say what to integrate: `theta ~ normal(0, 1, dim = N) |>
#' quadrature()`. [cond_gibbs()] ignores the mark, so it costs nothing. In a
#' model without a mark every observed row is a unit.
#' Data that do not depend on the integrated variables get one more column per
#' row.
#'
#' The number of nodes is checked against a finer grid at the posterior mean and
#' at four draws (the lowest and the highest likelihood, the first and the
#' last), and raised until no person changes by
#' more than 1e-6. A warning tells when a change is above 0.01.
#'
#' **Quantile models.** The density of `asymmetric_laplace()` has kinks, which nodes do
#' not integrate well. The speed is therefore integrated in closed form, for the two shapes of
#' the usual response time models:
#' `asymmetric_laplace()` times that are linear in a normal speed, or normal times with a
#' speed from `asymmetric_laplace()`. The ability has equally spaced nodes, 81 or more.
#' Other models with `asymmetric_laplace()` are refused with the reason; use
#' `type = "conditional"` in `loo::loo()` for them. The values of two
#' quantiles, or of a quantile model and a model for the mean, cannot be compared.
#'
#' @param fit The result of [cond_gibbs()]. All parameters must be monitored.
#' @param n_draws Number of draws to use, evenly spaced. `Inf` uses all.
#' @param n_nodes Nodes per integrated variable, as in [cond_ecm()]. Chosen
#'   automatically by default.
#' @return A matrix with one row per draw and one column per person. The attribute
#'   `draw` has the row numbers of the draws, `n_nodes` the nodes, and `error`
#'   the largest change of a person's value on a finer grid.
#' @references
#' Merkle, E. C., Furr, D., and Rabe-Hesketh, S. (2019). Bayesian comparison of
#' latent variable models: Conditional versus marginal likelihoods.
#' *Psychometrika*, 84, 802-829. \doi{10.1007/s11336-019-09679-0}
#' @noRd
cond_marginal_loglik <- function(fit, n_draws = 200, n_nodes = NULL) {
  check_draws(fit, "cond_marginal_loglik()")
  out <- keep_seed(marginal_draws(fit, n_draws, n_nodes))
  structure(out$loglik, draw = out$draw, n_nodes = out$n_nodes, error = out$error)
}

# One-sided derivatives (original scale) of the elements that stopped at a bound, going into the range; the largest one.
# For a 0 in a Dirichlet, a little probability is given to that category.
# Returns 0 when no element is at a bound
bound_gradient <- function(blocks, values, value_at) {
  f0 <- value_at(values)
  slope <- function(v, x, h) {
    values[[v]][] <- x
    f <- value_at(values)
    if (is.finite(f)) (f - f0) / h else -Inf
  }
  out <- numeric()
  for (b in blocks) {
    x <- as.numeric(values[[b$var]])
    if (b$update == "dirichlet") {
      for (e in which(x < 1e-8)) {
        h <- 1e-6
        el <- Find(\(r) e %in% r, simplex_rows(b))
        x_h <- replace(x, el, (x[el] + h * (el == e)) / (1 + h))
        out <- c(out, slope(b$var, x_h, h))
      }
      next
    }
    if (!b$update %in% grid_updates || !is.null(b$ordered_tr) || length(x) == 0) next
    free <- rep_len(b$free %||% TRUE, length(x))
    for (side in 1:2) {
      s <- rep_len(sup_side(b$support, side), length(x))
      other <- rep_len(sup_side(b$support, 3 - side), length(x))
      for (e in which(free & is.finite(s) & abs(x - s) < 1e-8 * pmax(1, abs(s)))) {
        h <- 1e-5 * (if (is.finite(other[e])) abs(other[e] - s[e]) else max(1, abs(s[e])))
        out <- c(out, slope(b$var, replace(x, e, s[e] + if (side == 1) h else -h), h))
      }
    }
  }
  if (length(out) == 0) 0 else max(out)
}

# NA (a check that was not done) is not a failure
check_passed <- function(x) {
  if (is.null(x[["passed"]])) attr(x, "passed") else all(x[["passed"]] %in% c(TRUE, NA))
}

#' @rdname jaba-tables
print.jaba_cond_check <- function(x, digits = 3, n = 40, ...) {
  NextMethod()
  passed <- check_passed(x)
  bad <- if (!is.null(x[["passed"]])) which(x[["passed"]] %in% FALSE)
  what <- if (!is.null(x[["check"]])) x[["check"]][bad] else as.character(bad)
  if (isTRUE(passed)) {
    cat("All checks passed\n")
  } else if (isFALSE(passed)) {
    cat("Failed", if (length(bad) > 0) paste0(": ", paste(utils::head(what, 8), collapse = ", "), if (length(bad) > 8) ", ..."), "\n", sep = "")
  }
  invisible(x)
}

# The name of a check also works with $ and gives its worst
`$.jaba_cond_check` <- function(x, name) {
  if (name %in% names(x)) return(x[[name]])
  if (all(c("check", "worst") %in% names(x)) && name %in% x[["check"]]) return(x[["worst"]][match(name, x[["check"]])])
  NULL
}


.S3method("print", "jaba_cond_check", print.jaba_cond_check)
.S3method("$", "jaba_cond_check", `$.jaba_cond_check`)
