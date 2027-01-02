# smooth_curve() after cond_ecm() and cond_gibbs() ---------------------------------------------
#
# Every basis with the default k has 18 columns, so the same number of columns does not mean the same curve. Here the data
# multiplied by slope and w in the model are compared with the basis:
# line is turned back into x, wiggle is computed once more, and it must equal the matrix in the data. Data with a few rows
# fewer or with new values of x make no difference.

#' @importFrom jaba.graph smooth_curve wald_interval
#' @export
smooth_curve.jaba_cond_gibbs <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) {
  check_basis(fit$plan[[w]]$basis, basis, slope, w)
  smooth_curve(as.matrix(fit), basis, slope = slope, w = w, at = at, level = level)
}

#' @export
smooth_curve.jaba_cond_ecm <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) {
  if (w %in% fit$zero_sd$zero) {
    stop(sprintf("jaba: the SD of `%s` went to 0, so the fit has no curve. Write |> laplace() after its prior, or use gibbs()", w),
      call. = FALSE)
  }
  check_basis(fit$plan[[w]]$basis, basis, slope, w)
  se <- in_new_words(cond_se(fit))
  out <- smooth_curve(list(estimate = se$estimate, vcov = se$vcov), basis, slope = slope, w = w, at = at, level = level)
  if (!isTRUE(fit$converged)) {
    warning("jaba: the fit did not converge (converged = FALSE), so the curve and its band can be wrong", call. = FALSE)
  }
  lost <- no_band(fit, se, slope, w)
  if (length(lost) > 0) {
    warning(sprintf("jaba: there is no standard error for %s, so the curve has no band (se, lower and upper are NA)",
      paste(sprintf("`%s`", lost), collapse = " and ")), call. = FALSE)
    out[c("se", "lower", "upper")] <- NA_real_
  }
  out
}

# Those of the slope and the standard deviations that have no standard error. The covariance matrix is 0 there; used as it
# is, the band would take them as known.
# Those fixed by the user with fix() really are known; when a standard deviation is exactly 0, cond_ecm() has already said
# that the band does not include the bending
no_band <- function(fit, se, slope, w) {
  k <- fit$plan[[w]]$prior_decl
  sds <- if (is.null(k)) character() else intersect(all.vars(fit$cm$families[[k]]$scale), names(se$se))
  Filter(\(v) {
    x <- as.numeric(se$se[[v]])
    known <- if (v %in% names(fit$cm$fixed)) !is.na(as.numeric(fit$cm$fixed[[v]])) else rep(FALSE, length(x))
    if (v %in% sds) known <- known | as.numeric(fit$values[[v]]) == 0 | v %in% fit$zero_sd$flat
    any(is.na(x) & !known)
  }, union(intersect(slope, names(se$se)), sds))
}

# The names of the data multiplied by v in the model (slope * line, sum(wiggle[i, ] * w), wiggle %*% w)
multiplied_by <- function(code, v) {
  root <- function(e) {
    while (is.call(e) && (identical(e[[1]], as.name("(")) || identical(e[[1]], as.name("[")))) e <- e[[2]]
    if (is.name(e)) as.character(e) else ""
  }
  # Variables inside an index are not factors
  factors <- function(e) {
    if (is.name(e)) return(as.character(e))
    if (!is.call(e)) return(character())
    if (identical(e[[1]], as.name("["))) return(factors(e[[2]]))
    unlist(lapply(as.list(e)[-1], factors))
  }
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (as.character(e[[1]])[1] %in% c("*", "%*%", "inprod") && length(e) == 3) {
      if (root(e[[2]]) == v) out <<- c(out, factors(e[[3]]))
      if (root(e[[3]]) == v) out <<- c(out, factors(e[[2]]))
    }
    for (x in as.list(e)[-1]) if (!missing(x)) walk(x)
  }
  walk(code)
  unique(out)
}

# The data matrix multiplied by the vector v (wiggle), and the data of the same length multiplied by other parameters
# (line). Kept in the plan, so the results of the sampler carry it too
basis_data <- function(cm, v) {
  if (is.null(cm$code)) return(NULL)
  data_of <- function(v) {
    x <- lapply(stats::setNames(nm = multiplied_by(cm$code, v)), \(nm) get0(nm, envir = cm$input_env, mode = "numeric", inherits = FALSE))
    Filter(Negate(is.null), x)
  }
  M <- Filter(\(x) is.matrix(x) && ncol(x) == length(cm$values[[v]]), data_of(v))
  if (length(M) == 0) return(NULL)
  n <- nrow(M[[1]])
  lines <- lapply(stats::setNames(nm = setdiff(cm$est_vars, v)), \(p) Filter(\(x) length(x) == n, data_of(p)))
  list(wiggle = M[1], line = Filter(\(x) length(x) > 0, lines))
}

check_basis <- function(data, basis, slope, w) {
  if (!inherits(basis, "smooth_basis") || is.null(data) || ncol(data$wiggle[[1]]) != basis$K) return(invisible())
  M <- data$wiggle[[1]]
  line <- data$line[[slope]]
  if (any(vapply(line, \(l) same_curve(basis, as.numeric(l), M), logical(1)))) return(invisible())
  rows <- rows_of_basis(M, basis$wiggle)
  if (length(line) == 0 && rows) return(invisible())
  wrong <- if (rows) c(slope, names(line)[1], "line") else c(w, names(data$wiggle), "wiggle")
  stop(sprintf(paste("jaba: this basis does not belong to this curve. In the model `%s` is multiplied by `%s`, which is not the `%s`",
    "of the basis. Give the names of the curve (slope =, w =) and the smooth_basis() whose columns are in the data"),
    wrong[1], wrong[2], wrong[3]), call. = FALSE)
}

# Turn line back into x and compute wiggle once more
same_curve <- function(basis, line, wiggle) {
  x <- line * basis$scale + basis$centre
  tol <- 1e-6 * diff(basis$range)
  if (!all(is.finite(x)) || min(x) < basis$range[1] - tol || max(x) > basis$range[2] + tol) return(FALSE)
  x <- pmin(pmax(x, basis$range[1]), basis$range[2])
  by <- NULL
  if (!is.null(basis$G)) {
    m <- basis$K / basis$G
    size <- vapply(seq_len(basis$G), \(g) rowSums(abs(wiggle[, (g - 1) * m + seq_len(m), drop = FALSE])), numeric(length(x)))
    by <- max.col(matrix(size, ncol = basis$G), "first")
  }
  isTRUE(max(abs(stats::predict(basis, x, by = by)$wiggle - wiggle)) < 1e-6)
}

# Every row of M is some row of the basis: project on a fixed direction and then compare, so there is no need to compare
# all pairs
rows_of_basis <- function(M, wiggle) {
  r <- cos(seq_len(ncol(M)))
  a <- drop(M %*% r)
  b <- sort(drop(wiggle %*% r))
  i <- findInterval(a, b)
  gap <- pmin(abs(a - b[pmax(i, 1)]), abs(a - b[pmin(i + 1, length(b))]))
  isTRUE(max(gap) < 1e-6)
}
