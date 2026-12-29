# 同一個模型配不同的常數（例如分位數）各擬合一次。

#' Fit a model for several values of a constant
#'
#' Fits the same model once for each value of an entry of the data, for example
#' the quantile of a quantile model or the scale of a prior. Each fit starts at the
#' result of the one before.
#'
#' @param model A model that reads the names in `over`, such as
#'   `rt_model("cross", quantile = "q")`.
#' @param data The data, without the names in `over`.
#' @param over A named list of values. With more than one name every combination is
#'   fitted.
#' @param fit A function that takes the compiled model and returns a fit:
#'   [cond_ecm()], [cond_gibbs()], or your own. By default `cond_gibbs()` for a model with
#'   `asymmetric_laplace()` (a quantile model), and `cond_ecm()` for all others.
#' @param ... More arguments for `fit`.
#' @return An object of class `jaba_cond_set`: `fits` (a list) and `grid` (a data
#'   frame with the values, one row per fit). `coef()` gives a matrix with one
#'   column per fit, `summary()` a table with one column per name in `over`, and
#'   `plot()` draws the estimates against the values. Warnings of a fit start with
#'   its values.
#' @examples
#' # how much the prior of the difficulties matters
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, prior_sd, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' set.seed(1)
#' d <- cond_simulate(rt_model("irt", "1pl"), rt_design(N = 100, J = 4), at = list(b = c(-2, -1, 1, 2)))
#' s <- cond_fit_set(m, d, over = list(prior_sd = c(0.2, 0.5, 1, 3)))
#' s
#' coef(s)
#' plot(s)
#' @export
cond_fit_set <- function(model, data, over, fit = NULL, ...) {
  if (!inherits(model, "jaba_dsl")) stop("jaba: `model` must come from jaba_model() or rt_model()", call. = FALSE)
  if (!is.list(over) || length(over) == 0 || is.null(names(over)) || any(names(over) == "") || any(lengths(over) == 0)) {
    stop("jaba: `over` must be a named list of values, like list(q = c(0.25, 0.5, 0.75))", call. = FALSE)
  }
  if (is.null(fit)) {
    fit <- cond_ecm
    if ("asymmetric_laplace" %in% all.names(model$expr)) {
      message("jaba: cond_fit_set() uses cond_gibbs() for this model, because it has asymmetric_laplace(). `fit` chooses another function")
      fit <- cond_gibbs
    }
  }
  if (!is.function(fit)) stop("jaba: `fit` must be a function, like cond_ecm", call. = FALSE)
  used <- all.names(model$expr)
  lost <- setdiff(names(over), used)
  if (length(lost) > 0) stop(sprintf("jaba: the model does not read `%s`, so every fit would be the same", lost[1]), call. = FALSE)
  grid <- expand.grid(over, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  label <- set_labels(grid)
  fits <- vector("list", nrow(grid))
  last <- NULL
  for (i in seq_len(nrow(grid))) {
    fits[[i]] <- withCallingHandlers({
      d <- data
      for (v in names(grid)) d[[v]] <- grid[[v]][i]
      cm <- if (is.null(last)) cond_model(model, d) else rebuild_model(last$cm, data = as.list(grid[i, , drop = FALSE]), values = last$values)
      if (!is.null(last) && "init" %in% names(formals(fit)) && !"init" %in% names(list(...))) fit(cm, init = cm$values, ...) else fit(cm, ...)
    }, warning = \(w) {
      warning(sprintf("%s: %s", label[i], conditionMessage(w)), call. = FALSE)
      invokeRestart("muffleWarning")
    }, message = \(m) if (i > 1) invokeRestart("muffleMessage"))
    # 使用者的函數可以回傳別的東西；那時每次都從頭開始
    last <- if (is.list(fits[[i]]) && !is.null(fits[[i]]$cm) && !is.null(fits[[i]]$values)) fits[[i]]
  }
  names(fits) <- label
  structure(list(fits = fits, grid = grid), class = "jaba_cond_set")
}

set_labels <- function(grid) {
  do.call(paste, c(lapply(names(grid), \(v) sprintf("%s = %s", v, format(grid[[v]], trim = TRUE, drop0trailing = TRUE))), sep = ", "))
}

#' @rdname cond_fit_set
#' @param object,x A `jaba_cond_set`.
#' @export
coef.jaba_cond_set <- function(object, ...) {
  out <- lapply(object$fits, stats::coef)
  rows <- unique(unlist(lapply(out, names)))
  M <- vapply(out, \(b) unname(b[rows]), numeric(length(rows)))
  matrix(M, length(rows), dimnames = list(rows, names(object$fits)))
}

#' @rdname cond_fit_set
#' @export
summary.jaba_cond_set <- function(object, ...) {
  rows <- lapply(seq_along(object$fits), \(i) {
    s <- as.data.frame(summary(object$fits[[i]], ...))
    data.frame(object$grid[rep(i, nrow(s)), , drop = FALSE], s, row.names = NULL, check.names = FALSE)
  })
  as_cond_table(do.call(rbind, rows))
}

#' @rdname cond_fit_set
#' @export
print.jaba_cond_set <- function(x, ...) {
  cat(sprintf("jaba set: %d fits over %s\n", length(x$fits), paste(names(x$grid), collapse = ", ")))
  for (i in seq_along(x$fits)) {
    f <- x$fits[[i]]
    said <- if (inherits(f, "jaba_cond_ecm")) {
      sprintf("%s, objective %.3f", if (isTRUE(f$converged)) "converged" else "NOT converged", utils::tail(f$objective, 1))
    } else if (inherits(f, "jaba_cond_gibbs")) sprintf("%d draws", nrow(f$draws)) else class(f)[1]
    cat(sprintf("  %s: %s\n", names(x$fits)[i], said))
  }
  cat("coef(), summary() and plot() compare the fits; x$fits holds them\n")
  invisible(x)
}
