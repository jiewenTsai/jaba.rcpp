# Pointwise log-likelihood per unit for the loo package: marginal (R/marginal_loglik.R) or conditional, and how the
# units are counted (nobs())

# Log-likelihood, draws × units
unit_draws <- function(fit, type, n_draws, n_nodes = NULL) {
  if (type == "marginal") return(keep_seed(marginal_draws(fit, n_draws, n_nodes))$loglik)
  cm <- fit$cm
  index <- draw_index(cm, colnames(fit$draws))
  if (!is.null(cm$cml)) stop(sprintf("jaba: type = \"%s\" is not available for conditional ML (cml = )", type), call. = FALSE)
  check_monitored(cm, index, cm$est_vars)
  latent <- unlist(cm$latent, use.names = FALSE)
  latent <- intersect(latent, cm$est_vars)
  map <- unit_rows(cm, fit$plan %||% cond_plan(cm), latent)
  one <- function(values) {
    ll <- unlist(lapply(map$decls, \(k) decl_loglik(cm, k, values)))
    sum_by(ll, map$unit, map$n)
  }
  rows <- spaced_draws(nrow(fit$draws), n_draws)
  ll <- vapply(rows, \(i) one(values_from_draw(cm, fit, i, index)), numeric(map$n))
  matrix(t(matrix(ll, map$n)), length(rows), dimnames = list(NULL, map$names))
}

# The unit each data row belongs to: the person of the first integrated variable; a row that reads no latent variable
# is a unit of its own
unit_rows <- function(cm, plan, latent) {
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  decls <- user_data_decls(cm)
  if (length(decls) == 0) stop("jaba: the model has no observed variable", call. = FALSE)
  layouts <- lapply(stats::setNames(latent, latent), \(v) person_layout(cm, plan, v))
  n <- if (length(latent) == 0) 0L else min(vapply(layouts, nrow, 1L))
  whole <- names(layouts)[vapply(layouts, \(l) nrow(l) == n, TRUE)]
  unit <- names <- list()
  last <- n
  for (k in decls) {
    rows <- which(cm$ir$row_decl == k)
    size <- length(decl_loglik(cm, k, cm$values))
    u <- rep(NA_integer_, size)
    for (v in whole) {
      person <- integer(length(cm$values[[v]]))
      person[as.vector(layouts[[v]])] <- rep(seq_len(n), ncol(layouts[[v]]))
      reads <- var_reads(cm, v)
      at <- match(rows, reads$row)
      if (length(rows) == size) u <- ifelse(is.na(u), person[reads$elem[at]], u)
    }
    alone <- which(is.na(u))
    u[alone] <- last + seq_along(alone)
    last <- last + length(alone)
    unit <- c(unit, list(u))
    if (length(alone) > 0) names <- c(names, list(elem_names(target[k], length(cm$values[[target[k]]]))[cm$elem_of_row[[k]][alone]]))
  }
  list(decls = decls, unit = unlist(unit), n = last, names = c(if (n > 0) as.character(unit_column(cm, whole[1], n)), unlist(names)))
}

# How many persons (units of the latent variable) have no data at all. A variable whose number of units differs from
# the others (the school in persons within schools) is not looked at
units_without_data <- function(cm, plan, latent) {
  if (length(latent) == 0L) return(0L)
  layouts <- lapply(latent, \(v) person_layout(cm, plan, v))
  n <- min(vapply(layouts, nrow, 1L))
  # From the data rows upwards, find the elements read, level by level. The prior row of an unknown goes up as well
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  got <- lapply(cm$values, \(x) logical(length(x)))
  front <- which(cm$ir$row_decl %in% user_data_decls(cm))
  while (length(front) > 0L) {
    now <- integer()
    for (v in names(cm$ir$reads)) {
      r <- cm$ir$reads[[v]]
      e <- unique(r$elem[r$row %in% front])
      e <- e[!got[[v]][e]]
      got[[v]][e] <- TRUE
      for (k in if (length(e) > 0L) which(target == v)) {
        rows <- which(cm$ir$row_decl == k)
        of <- cm$elem_of_row[[k]]
        now <- c(now, if (length(of) == length(rows)) rows[of %in% e] else rows)
      }
    }
    front <- now
  }
  has <- logical(n)
  for (i in seq_along(latent)) if (nrow(layouts[[i]]) == n) {
    seen <- got[[latent[i]]][layouts[[i]]]
    has <- has | rowSums(matrix(seen, n)) > 0
  }
  sum(!has)
}

# The elements of variable v arranged as persons x number per person
person_layout <- function(cm, plan, v) {
  x <- cm$values[[v]]
  e <- plan[[v]]$unit_elems
  if (!is.null(e)) return(e)
  if (length(dim(x)) == 2) matrix(seq_along(x), nrow(x)) else matrix(seq_along(x))
}

#' WAIC and leave-one-out cross-validation of the draws
#'
#' `loo::loo()` and `loo::waic()` work on the result of `fit(g, gibbs())` and of `fit(g, nuts())` of jaba.nuts. One unit, a person, is left out at a time.
#' `loo::loo_compare()` compares models. After `nuts()` the
#' likelihood is computed by jaba.rcpp, so the model must be one that `gibbs()` takes: not with `lkj_corr()` or `tie()`.
#'
#' `type = "marginal"` (the default) integrates the latent variables of the persons out (Merkle, Furr and Rabe-Hesketh, 2019).
#' Use it to compare models, also when they have different latent variables. The graph must say what to integrate:
#' `fit(g |> integrate_out(theta), gibbs())`. Without it every observed row is a unit, at the drawn values of all variables,
#' and a message says so. The number of nodes is checked against a finer grid and raised when needed.
#' `type = "conditional"` uses the density of the data at the drawn values of the latent
#' variables, so it needs draws of them. It only compares models with the same latent variables.
#'
#' Do not compare values of the two types, of normal and `asymmetric_laplace()` data, or of different quantiles.
#'
#' @param x The result of `fit(g, gibbs())` or `fit(g, nuts())`. All parameters must be stored.
#' @param type The likelihood; see above.
#' @param n_draws Number of draws to use, evenly spaced. `Inf` uses all.
#' @param n_nodes Nodes per integrated variable for `"marginal"`. Chosen automatically by default.
#' @param ... Passed to the package loo.
#' @return The objects of the package loo.
#' @references
#' Merkle, E. C., Furr, D., and Rabe-Hesketh, S. (2019). Bayesian comparison of
#' latent variable models: Conditional versus marginal likelihoods.
#' *Psychometrika*, 84, 802-829. \doi{10.1007/s11336-019-09679-0}
#'
#' Vehtari, A., Gelman, A., and Gabry, J. (2017). Practical Bayesian model
#' evaluation using leave-one-out cross-validation and WAIC. *Statistics and
#' Computing*, 27, 1413-1432. \doi{10.1007/s11222-016-9696-4}
#' @name jaba-loo
#' @exportS3Method loo::loo
loo.jaba_cond_gibbs <- function(x, type = c("marginal", "conditional"), n_draws = 200, n_nodes = NULL, ...) {
  check_draws(x, "loo()")
  loo::loo(unit_draws(x, match.arg(type), n_draws, n_nodes), ...)
}

#' @rdname jaba-loo
#' @exportS3Method loo::loo
loo.jaba_nuts_fit <- function(x, type = c("marginal", "conditional"), ...) {
  type <- match.arg(type)
  loo.jaba_cond_gibbs(gibbs_view(x, type, "loo()"), type, ...)
}

#' @rdname jaba-loo
#' @exportS3Method loo::waic
waic.jaba_nuts_fit <- function(x, type = c("marginal", "conditional"), ...) {
  type <- match.arg(type)
  waic.jaba_cond_gibbs(gibbs_view(x, type, "waic()"), type, ...)
}

# The draws of nuts() as if gibbs() had drawn them: the model compiled from the same graph, and the matrix of draws
gibbs_view <- function(x, type, what) {
  if (type == "conditional" && length(x$disc_latents) > 0L) {
    stop(sprintf("%s: nuts() sums `%s` out, so there are no draws of it for type = \"conditional\". Use type = \"marginal\"", what, x$disc_latents[1L]),
      call. = FALSE)
  }
  cm <- tryCatch(graph_cond_model(attr(x, "jaba_graph"), NULL), jaba_refused = \(e) {
    stop(sprintf("%s after nuts() computes the likelihood with jaba.rcpp, which does not have %s (`%s`)", what, e$what, e$var), call. = FALSE)
  })
  structure(list(cm = cm, draws = x$draws, chain = x$chain), class = "jaba_cond_gibbs")
}

#' @rdname jaba-loo
#' @exportS3Method loo::waic
waic.jaba_cond_gibbs <- function(x, type = c("marginal", "conditional"), n_draws = 200, n_nodes = NULL, ...) {
  check_draws(x, "waic()")
  loo::waic(unit_draws(x, match.arg(type), n_draws, n_nodes), ...)
}

#' @rdname jaba-methods
#' @export
nobs.jaba_cond_gibbs <- function(object, ...) {
  check_draws(object, "nobs()")
  cm <- object$cm
  latent <- intersect(unlist(cm$latent, use.names = FALSE), cm$est_vars)
  plan <- object$plan %||% cond_plan(cm)
  as.integer(unit_rows(cm, plan, latent)$n - units_without_data(cm, plan, latent))
}
