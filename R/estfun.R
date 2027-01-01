# Scores of each unit (person): derivatives of the marginal log-likelihood in the free coordinates, computed
# once at the ECM solution. Used by the sandwich standard errors (cond_se()), and also registered as estfun()
# and bread() of the sandwich package, so strucchange and sandwich can use them directly.

# Units × coordinates. f(v) returns the log-likelihood of each unit, with the nodes fixed. h is the step length
# of each coordinate (frame_curves()$size / 10)
unit_scores <- function(f, v0, h = 1e-4) {
  p <- length(v0)
  h <- rep_len(h, p)
  S <- vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, h[i])
    (f(v0 + e) - f(v0 - e)) / (2 * h[i])
  }, numeric(length(f(v0))))
  matrix(S, ncol = p)
}

# When data that belong to no unit read parameters, the sum of the scores of the units is not the score of the
# whole likelihood
# held: the fixed values of fix(as_data = TRUE) may each count as one unit (unit_loglik_at())
check_unit_data <- function(fit, what, held = FALSE) {
  cm <- fit$cm
  setup <- fit$setup
  copy <- if (!held) held_copies(cm)
  if (length(copy) > 0) {
    v <- names(cm$held)[vapply(cm$held, \(h) identical(h$data_var, cm$ir$decls[[copy[1]]]$target), logical(1))]
    stop(sprintf("jaba: %s needs all data to belong to observed units, and fix(as_data = TRUE) counts the fixed elements of `%s` as data. Fit again without as_data = TRUE",
      what, v), call. = FALSE)
  }
  if (is.null(setup$latent) && !isTRUE(setup$joint)) return(invisible())
  data_decls <- intersect(setup$other_decls, user_data_decls(cm))
  for (k in data_decls) {
    reads <- unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[k]]), all.vars))
    if (!any(reads %in% setup$params)) next
    stop(sprintf("jaba: %s needs all data to belong to units of `%s`, and the rows of `%s` do not. vcov() still gives standard errors",
      what, paste(node_vars(setup), collapse = "`, `"), cm$ir$decls[[k]]$target), call. = FALSE)
  }
  invisible()
}

# Tests that need the derivative of the likelihood to be 0 all require the ML solution. The message gives a next
# step that can be run directly
need_ml <- function(fit, what) {
  if (!inherits(fit, "jaba_cond_ecm")) {
    stop(sprintf("jaba: %s needs a fit of ecm(\"ml\")%s", what,
      if (inherits(fit, "jaba_cond_cml")) ", not conditional ML" else if (inherits(fit, "jaba_cond_gibbs")) ", not posterior draws" else ""),
      call. = FALSE)
  }
  no_laplace(fit$cm, what)
  if (!identical(fit$prior, "ml")) {
    stop(sprintf(paste0("jaba: %s needs the maximum of the likelihood, and this fit is a posterior mode. ",
      "Fit it again: fit(g, ecm(\"ml\", init = f)), where f is this fit"), what), call. = FALSE)
  }
  if (!isTRUE(fit$converged)) {
    stop(sprintf(paste0("jaba: %s needs a fit that converged. Continue it: ",
      "fit(g, ecm(\"ml\", init = f, max_iter = 10000)), where f is this fit"), what), call. = FALSE)
  }
  if (data_kinks(fit)) {
    stop(sprintf("jaba: %s is not available for %s data: the log-likelihood has kinks. Compare models by gibbs()",
      what, ald_name(fit)), call. = FALSE)
  }
  if (coarse_grid(fit)) {
    stop(sprintf("jaba: %s needs a finer grid: the nodes are more than 2 posterior sds apart. Fit again with more nodes, for example ecm(\"ml\", quadrature(41))", what),
      call. = FALSE)
  }
  check_unit_data(fit, what)
}

# Free coordinates that the likelihood reads (hyperparameters of the prior and items without data do not count).
# The same rules as for the df of logLik()
read_coordinates <- function(fit, fr) {
  unlist(lapply(fit$plan[fit$setup$params], \(b) likelihood_reads(fit$cm, fit$setup, b)))[fr$free]
}

#' Scores of the units, for the packages sandwich and strucchange
#'
#' `estfun()` gives the derivative of the marginal log-likelihood of every
#' person with respect to the free parameters, at the estimates of a
#' fit with `ecm("ml")`. The latent variables are integrated out. `bread()` gives
#' the inverse of the average observed information. Both generics are in the
#' package sandwich, so `sandwich::sandwich(f)`, `sandwich::vcovCL()` and
#' `strucchange::sctest()` work with a fit.
#'
#' `strucchange::sctest(f, order.by = z, functional = "DM", sandwich = FALSE)` tests whether the parameters change with a
#' variable `z` of the persons (parameter invariance, DIF; Merkle and Zeileis, 2013). `parm = "b[2]"` tests one parameter. When
#' many persons share a value of `z`, use `order.by = ordered(z)` and `functional = "WDMo"`: the result then does not depend on the
#' order of these persons. For groups without an order use `order.by = factor(z)` and `functional = "LMuo"`. The script
#' `system.file("examples", "score_test.R", package = "jaba.rcpp")` shows all three.
#'
#' The parameters are on the unconstrained scale of the fit: the log of a
#' positive parameter, the logit of a parameter between two limits, log ratios
#' of probabilities (`alr(p)[1]`) and the log-Cholesky factor of a covariance
#' matrix (`chol(S)[1]`). The columns are named like `coef()`. Fixed elements,
#' elements on a bound and parameters that the likelihood does not read have no
#' column. Neither has a parameter whose estimate lies on a bend of the model (`pmin(a, 1)` with `a`
#' at 1): the likelihood has a different slope on each side, so there is no score. A warning names it, and
#' the other columns take it as known. A standard deviation at 0, and the part of a covariance matrix
#' that is 0 when the matrix is singular, have no column either: their scores are 0 for everyone.
#'
#' The scores add up to 0 only at the maximum of the likelihood, so the fit
#' must come from `ecm("ml")` and must have converged.
#'
#' @param x The result of `fit(g, ecm("ml"))`.
#' @param ... Not used.
#' @return `estfun()`: a matrix, units (persons) by parameters, in the order
#'   of the integrated variable. A model without an integrated variable has one
#'   row per observed row. `bread()`: a square matrix.
#' @seealso `vcov(f, method = "sandwich")`, which gives the covariance matrix on the scale of the model.
#' @references Merkle, E. C., and Zeileis, A. (2013). Tests of measurement invariance without subgroups: A generalization of
#'   classical methods. *Psychometrika*, 78(1), 59-82. \doi{10.1007/s11336-012-9302-4}
#' @examples
#' library(jaba.graph)
#' set.seed(1)
#' Y <- matrix(rbinom(1000, 1, plogis(outer(rnorm(200), c(-1, -0.5, 0, 0.5, 1), "-"))), 200)
#' model <- jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' f <- fit(jaba_graph(model, jaba_data(Y)) |> integrate_out(theta), ecm("ml"))
#' if (requireNamespace("sandwich", quietly = TRUE)) {
#'   S <- sandwich::estfun(f)
#'   colSums(S)
#'   sandwich::sandwich(f)
#' }
#' age <- runif(200, 20, 60)
#' if (requireNamespace("strucchange", quietly = TRUE)) {
#'   strucchange::sctest(f, order.by = age, functional = "DM", sandwich = FALSE)
#' }
#' @name estfun.jaba_cond_ecm
NULL

#' @rdname estfun.jaba_cond_ecm
#' @exportS3Method sandwich::estfun
estfun.jaba_cond_ecm <- function(x, ...) {
  need_ml(x, "estfun()")
  fr <- fit_frame(x, collapse = FALSE)
  at <- settled_curves(x, fr, "xpd", collapse = FALSE)
  read <- read_coordinates(x, fr)
  # A parameter that stopped at a kink has no score: the slopes on the two sides differ, and the sum of their
  # average is not 0 either
  bent <- frame_creases(x, at$fr, at$curves)
  warn_crease(fr$names[read], bent[read], "no scores for ", "It has no column, and the other parameters are tested as if it were known")
  S <- unit_scores(at$fr$unit_loglik, fr$v0, at$curves$size / 10)
  colnames(S) <- fr$names
  # Standard deviations that went to 0, elements that stopped on the edge of the range, and coordinates that a
  # singular covariance matrix does not use: their scores are all 0, and dividing by their sum of squares leaves
  # only error
  S[, read & !nzchar(bent) & !fr$names %in% c(x$singular_cov, x$at_zero, x$at_limits), drop = FALSE]
}

#' @rdname estfun.jaba_cond_ecm
#' @exportS3Method sandwich::bread
bread.jaba_cond_ecm <- function(x, ...) {
  need_ml(x, "bread()")
  fr <- fit_frame(x)
  # The number of units must be the number of rows of estfun() (nobs() also counts rows that belong to nobody)
  s <- in_new_words(cond_se(x))
  V <- s$vcov_free * length(fit_frame(x, collapse = FALSE)$unit_loglik(fit_frame(x, collapse = FALSE)$v0))
  dimnames(V) <- list(fr$names, fr$names)
  read <- read_coordinates(x, fr) & !fr$names %in% c(s$on_bend, x$singular_cov, x$at_zero, x$at_limits)
  V[read, read, drop = FALSE]
}
