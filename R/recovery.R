# 估計值與真值的比較，以及重複模擬。

#' Compare estimates with true values
#'
#' For every variable of the model that has a true value: the mean error, the root
#' mean squared error, the correlation over the elements, and the share of
#' intervals that hold the true value.
#'
#' The estimates are the ones of [coef()]: the maximum or posterior mode of
#' [cond_ecm()], the posterior means of [cond_gibbs()]. For the persons they are
#' the posterior means. The intervals are `confint()` for an ECM fit (posterior
#' mean and 1.96 posterior standard deviations for the persons) and quantiles of
#' the draws for Gibbs.
#'
#' @param fit A fit from [cond_ecm()] or [cond_gibbs()].
#' @param truth A named list of true values, or data from [cond_simulate()].
#' @param pars Names of the variables to compare; all by default.
#' @param level Level of the intervals.
#' @param coverage `FALSE` skips the intervals (no standard errors are computed).
#' @return A table with `par`, `n` (number of elements), `bias`, `rmse`, `corr`
#'   (`NA` with fewer than 3 elements or without variation) and `coverage`.
#' @seealso [cond_simstudy()] repeats this over data sets.
#' @examples
#' set.seed(1)
#' m <- rt_model("irt")
#' d <- cond_simulate(m, rt_design(N = 300, J = 5), at = list(a = 1.2, b = c(-1, -0.5, 0, 0.5, 1)))
#' cond_recovery(cond_ecm(cond_model(m, d)), d)
#' @export
cond_recovery <- function(fit, truth, pars = NULL, level = 0.95, coverage = TRUE) {
  if (!is.null(attr(truth, "truth"))) truth <- attr(truth, "truth")
  if (!is.list(truth) || is.null(names(truth))) {
    stop("jaba: `truth` must be a named list of true values, or data from cond_simulate()", call. = FALSE)
  }
  est <- recovery_estimates(fit, level, coverage, unique(pars %||% names(truth)))
  if (!is.null(pars)) {
    lost <- setdiff(pars, intersect(names(truth), names(est)))
    if (length(lost) > 0) {
      stop(sprintf("jaba: `%s` is not in %s.%s", lost[1], if (lost[1] %in% names(truth)) "the fit" else "`truth`",
        did_you_mean(lost[1], intersect(names(truth), names(est)))), call. = FALSE)
    }
  }
  common <- pars %||% intersect(names(truth), names(est))
  if (length(common) == 0) {
    stop(sprintf("jaba: `truth` (%s) and the fit (%s) have no variable in common", paste(names(truth), collapse = ", "),
      paste(names(est), collapse = ", ")), call. = FALSE)
  }
  rows <- lapply(common, \(v) {
    x <- est[[v]]$estimate
    t <- as.numeric(truth[[v]])
    if (length(x) != length(t)) stop(sprintf("jaba: `%s` has %d estimates and %d true values", v, length(x), length(t)), call. = FALSE)
    ok <- length(x) > 2 && stats::sd(x) > 0 && stats::sd(t) > 0
    inside <- est[[v]]$lower <= t & t <= est[[v]]$upper
    data.frame(par = v, n = length(x), bias = mean(x - t), rmse = sqrt(mean((x - t)^2)), corr = if (ok) stats::cor(x, t) else NA_real_,
      coverage = if (all(is.na(inside))) NA_real_ else mean(inside, na.rm = TRUE))
  })
  as_cond_table(do.call(rbind, rows))
}

# 每個變數的估計值與區間：list(變數 = list(estimate, lower, upper))
recovery_estimates <- function(fit, level, coverage, wanted) {
  z <- stats::qnorm(0.5 + level / 2)
  if (inherits(fit, "jaba_cond_gibbs")) {
    cm <- fit$cm
    index <- draw_index(cm, colnames(fit$draws))
    return(lapply(index[intersect(names(index), wanted)], \(i) {
      o <- i$column[order(i$element)]
      D <- fit$draws[, o, drop = FALSE]
      q <- apply(D, 2, stats::quantile, probs = 0.5 + c(-1, 1) * level / 2, names = FALSE)
      list(estimate = unname(colMeans(D)), lower = q[1, ], upper = q[2, ])
    }))
  }
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba: cond_recovery() needs a fit from cond_ecm() or cond_gibbs()", call. = FALSE)
  setup <- fit$setup
  person <- ecm_persons(fit)
  item <- setdiff(fit$cm$est_vars, names(person))
  ci <- if (isTRUE(coverage) && any(wanted %in% item)) stats::confint(fit, level = level)
  out <- lapply(stats::setNames(item, item), \(v) {
    x <- as.numeric(fit$values[[v]])
    r <- match(elem_names(v, length(x), fit$cm), rownames(ci))
    list(estimate = x, lower = if (is.null(ci)) rep(NA_real_, length(x)) else unname(ci[r, 1]),
      upper = if (is.null(ci)) rep(NA_real_, length(x)) else unname(ci[r, 2]))
  })
  c(out, lapply(person, \(p) list(estimate = p$eap, lower = p$eap - z * p$psd, upper = p$eap + z * p$psd)))
}

# ECM 積分掉的連續變數：list(theta = list(eap, psd), ...)。每人一個數的才有
ecm_persons <- function(fit) {
  latent <- fit$setup$latent
  if (is.null(latent) || is.null(fit$eap)) return(list())
  eap <- as.matrix(fit$eap)
  psd <- as.matrix(fit$psd)
  if (ncol(eap) != length(latent)) return(list())
  out <- lapply(seq_along(latent), \(k) list(eap = unname(eap[, k]), psd = unname(psd[, k])))
  names(out) <- latent
  out[vapply(latent, \(v) length(fit$values[[v]]) == nrow(eap), logical(1))]
}

#' Repeat a simulation
#'
#' Simulates a data set, fits the model, and compares the estimates with the true
#' values, `n_rep` times.
#'
#' The parameters in `at` stay the same in every replication. Everything else is
#' drawn again: the persons, the data, and any parameter that is not in `at` (from
#' its prior). A replication whose fit stops with an error keeps one row, with the
#' message in the column `error`.
#'
#' @param model A model from [jaba.graph::jaba_model()] or [rt_model()].
#' @param data The design, as for [cond_simulate()].
#' @param at True values, a named list.
#' @param n_rep Number of replications.
#' @param fit A function of the compiled model that returns a fit. For another
#'   sample size or another prior, change `data` or this function.
#' @param seed Seed of the random numbers.
#' @param fit_model A model to fit when it is not the one that made the data. It
#'   must read the same data.
#' @param ... Passed to [cond_recovery()], for example `pars` or `coverage`.
#' @return A data frame with one row per replication and variable: `rep`,
#'   `converged` (`NA` for Gibbs), the columns of [cond_recovery()] and `error`.
#' @examples
#' m <- rt_model("irt")
#' s <- cond_simstudy(m, rt_design(N = 200, J = 4), at = list(a = 1, b = c(-1, 0, 0, 1)), n_rep = 3,
#'   seed = 1, coverage = FALSE)
#' aggregate(cbind(bias, rmse) ~ par, s, mean)
#' @export
cond_simstudy <- function(model, data, at, n_rep = 100, fit = function(cm) cond_ecm(cm), seed = NULL, fit_model = model, ...) {
  if (!is.function(fit)) stop("jaba: `fit` must be a function of the compiled model, like function(cm) cond_ecm(cm)", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  one <- function(r) {
    d <- cond_simulate(model, data, at = at)
    row <- tryCatch(withCallingHandlers({
      cm <- cond_model(fit_model, d)
      held <<- held_notes(cm)
      f <- fit(cm)
      data.frame(converged = f$converged %||% NA, unclass(cond_recovery(f, d, ...)), error = NA_character_)
    }, warning = \(w) invokeRestart("muffleWarning"), message = \(m) invokeRestart("muffleMessage")),
    error = \(e) data.frame(converged = NA, par = NA_character_, n = NA_integer_, bias = NA_real_, rmse = NA_real_, corr = NA_real_,
      coverage = NA_real_, error = conditionMessage(e)))
    data.frame(rep = r, row)
  }
  held <- NULL
  out <- do.call(rbind, lapply(seq_len(n_rep), one))
  for (n in held) message("jaba: ", n)
  failed <- length(unique(out$rep[!is.na(out$error)]))
  if (failed == n_rep) stop(sprintf("jaba: every replication stopped with an error, the first with: %s", out$error[1]), call. = FALSE)
  if (failed > 0) warning(sprintf("jaba: %d of %d replications stopped with an error; see the column `error`", failed, n_rep), call. = FALSE)
  slow <- length(unique(out$rep[out$converged %in% FALSE]))
  if (slow > 0) warning(sprintf("jaba: %d of %d replications did not converge; see the column `converged`", slow, n_rep), call. = FALSE)
  out
}
