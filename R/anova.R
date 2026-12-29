# 巢狀模型的概似比檢定，連同 logLik、AIC、BIC。map 的擬合只列這些數字，不給檢定

#' Compare ECM fits
#'
#' `anova()` puts fits of [cond_ecm()] to the same data in one table, from
#' the smallest number of parameters to the largest, with `logLik`, `AIC` and
#' `BIC`. When all fits have `prior = "ml"`, each row is also tested against the
#' row above it by the likelihood ratio.
#'
#' The likelihood ratio test holds only when the smaller model is a special case
#' of the larger one; jaba cannot check this. It is too conservative when the
#' smaller model puts a variance at 0, because 0 is the edge of the allowed
#' range.
#'
#' With `prior = "map"` the estimates are posterior modes, and twice the
#' difference of the log-likelihoods has no chi-square distribution. `Chisq` and
#' the p-value are then empty; use `AIC` and `BIC`, or fit again with
#' `prior = "ml"`. For the value of `logLik` at a posterior mode see
#' [logLik()][jaba-methods].
#'
#' The fits must have the same observed variables with the same values, and the
#' same units (persons). Values held by `fix(as_data = TRUE)` are data too, so they
#' must be the same in all fits. Fits of different data stop with an error. A larger
#' model with a lower log-likelihood gives a warning: one of the two did not reach
#' its maximum, or the models are not nested.
#'
#' @param object A fit from [cond_ecm()].
#' @param ... More fits.
#' @return A data frame of class `anova` with `npar`, `logLik`, `AIC`, `BIC`,
#'   `Chisq`, `Df` and `Pr(>Chisq)`. The rows have the names of the fits.
#' @examples
#' set.seed(1)
#' x <- rnorm(50)
#' y <- 0.3 * x + rnorm(50)
#' small <- jaba.graph::jaba_model({
#'   a ~ normal(0, 10)
#'   s ~ half_normal(5)
#'   y ~ normal(a, s, observed = TRUE)
#' })
#' large <- jaba.graph::jaba_model({
#'   a ~ normal(0, 10)
#'   b ~ normal(0, 10)
#'   s ~ half_normal(5)
#'   y ~ normal(a + b * x, s, observed = TRUE)
#' })
#' fit0 <- cond_ecm(cond_model(small, list(y = y)), prior = "ml")
#' fit1 <- cond_ecm(cond_model(large, list(y = y, x = x)), prior = "ml")
#' anova(fit0, fit1)
#' @export
anova.jaba_cond_ecm <- function(object, ...) {
  fits <- list(object, ...)
  shown <- as.list(substitute(list(object, ...)))[-1]
  label <- vapply(seq_along(fits), \(i) {
    given <- names(shown)[i] %||% ""
    if (nzchar(given)) given else if (is.name(shown[[i]])) as.character(shown[[i]]) else sprintf("fit %d", i)
  }, "")
  if (length(fits) < 2) {
    stop("jaba: anova() compares two or more fits, for example anova(fit0, fit1)", call. = FALSE)
  }
  bad <- which(!vapply(fits, \(f) inherits(f, "jaba_cond_ecm") && !inherits(f, "jaba_cond_cml"), TRUE))
  if (length(bad) > 0) {
    stop(sprintf("jaba: `%s` is not a cond_ecm() fit. anova() compares fits of cond_ecm()", label[bad[1]]), call. = FALSE)
  }
  for (i in seq_along(fits)[-1]) check_same_data(fits[[1]], fits[[i]], label[c(1, i)])
  ll <- lapply(fits, stats::logLik)
  value <- vapply(ll, as.numeric, numeric(1))
  npar <- vapply(ll, \(l) as.numeric(attr(l, "df")), numeric(1))
  o <- order(npar)
  value <- value[o]
  npar <- npar[o]
  label <- label[o]
  df <- c(NA, diff(npar))
  chisq <- c(NA, 2 * diff(value))
  down <- which(df > 0 & chisq < -1e-6 * (1 + abs(value)))
  for (i in down) {
    warning(sprintf(paste0("jaba: `%s` has more parameters than `%s` and a lower log-likelihood (%.4f, %.4f). One of them did not ",
      "reach its maximum, or the models are not nested"), label[i], label[i - 1], value[i], value[i - 1]), call. = FALSE)
  }
  ml <- vapply(fits, \(f) identical(f$prior, "ml"), TRUE)
  tested <- all(ml) & !is.na(df) & df > 0 & chisq >= -1e-6 * (1 + abs(value))
  chisq[!tested] <- NA
  chisq <- pmax(chisq, 0)
  table <- data.frame(npar = npar, logLik = value, AIC = -2 * value + 2 * npar, BIC = -2 * value + log(stats::nobs(object)) * npar,
    Chisq = chisq, Df = ifelse(is.na(df), NA, df), `Pr(>Chisq)` = stats::pchisq(chisq, ifelse(tested, df, NA), lower.tail = FALSE),
    row.names = make.unique(label), check.names = FALSE)
  heading <- c(sprintf("Fits of cond_ecm() to the same data (%d units)", as.integer(stats::nobs(object))),
    if (!all(ml)) paste0("No likelihood ratio test: ", paste(label[!ml[o]], collapse = ", "),
      if (sum(!ml) == 1) " has" else " have", " prior = \"map\". Fit with prior = \"ml\" for the test"),
    if (any(df == 0, na.rm = TRUE)) "Fits with the same number of parameters are not tested against each other", "")
  structure(table, heading = heading, class = c("anova", "data.frame"))
}

# 觀測到的變數與它們的值要相同，單位數也要相同
check_same_data <- function(a, b, label) {
  observed <- function(fit) {
    cm <- fit$cm
    v <- sort(observed_vars(cm))
    stats::setNames(lapply(v, \(x) as.numeric(cm$values[[x]])), v)
  }
  x <- observed(a)
  y <- observed(b)
  only <- c(setdiff(names(x), names(y)), setdiff(names(y), names(x)))
  if (length(only) > 0) {
    stop(sprintf("jaba: `%s` and `%s` do not have the same observed variables: only one of them has `%s`. Their likelihoods cannot be compared",
      label[1], label[2], only[1]), call. = FALSE)
  }
  differs <- names(x)[!vapply(names(x), \(v) isTRUE(all.equal(x[[v]], y[[v]], tolerance = 1e-12)), TRUE)]
  if (length(differs) > 0) {
    stop(sprintf("jaba: `%s` and `%s` are fits of different data: `%s` differs%s. Fit both models to the same rows", label[1], label[2],
      differs[1], if (length(x[[differs[1]]]) != length(y[[differs[1]]])) sprintf(" (%d and %d values)", length(x[[differs[1]]]),
        length(y[[differs[1]]])) else ""), call. = FALSE)
  }
  # fix(as_data = TRUE) 的固定值也在概似裡
  held <- function(fit) lapply(fit$cm$held[vapply(fit$cm$held, \(h) !is.null(h$data_var), logical(1))], \(h) as.numeric(h$values))
  x <- held(a)
  y <- held(b)
  for (v in union(names(x), names(y))) {
    if (isTRUE(all.equal(x[[v]], y[[v]], tolerance = 1e-12))) next
    one <- is.null(x[[v]]) || is.null(y[[v]])
    stop(sprintf(paste0("jaba: `%s` and `%s` are fits of different data: %s. Their likelihoods cannot be compared. ",
      "Use the same fix() in both models"), label[1], label[2],
      if (one) sprintf("only `%s` counts the fixed values of `%s` as data (as_data = TRUE)", label[if (is.null(x[[v]])) 2 else 1], v) else
        sprintf("the fixed values of `%s` count as data (as_data = TRUE) and differ", v)), call. = FALSE)
  }
  n <- c(stats::nobs(a), stats::nobs(b))
  if (n[1] != n[2]) {
    stop(sprintf(paste0("jaba: `%s` has %d units and `%s` has %d, because they integrate out different variables. ",
      "Their likelihoods cannot be compared"), label[1], as.integer(n[1]), label[2], as.integer(n[2])), call. = FALSE)
  }
}
