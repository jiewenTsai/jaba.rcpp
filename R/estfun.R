# 每個單位（人）的分數：邊際對數概似對自由座標的導數，ECM 的解上算一次。
# 給 sandwich 標準誤（cond_se()）、分數檢定（R/score_test.R）與 LM 檢定（R/lm_test.R）用，
# 也註冊成 sandwich 套件的 estfun() 與 bread()，所以 strucchange、sandwich 可以直接拿去用。

# 單位 × 座標。f(v) 回傳每個單位的對數概似，節點固定。h 是每個座標的步長（frame_curves()$size / 10）
unit_scores <- function(f, v0, h = 1e-4) {
  p <- length(v0)
  h <- rep_len(h, p)
  S <- vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, h[i])
    (f(v0 + e) - f(v0 - e)) / (2 * h[i])
  }, numeric(length(f(v0))))
  matrix(S, ncol = p)
}

# 不屬於任何單位的資料如果讀到參數，單位的分數加起來就不是整個概似的分數
# held：fix(as_data = TRUE) 的固定值可以各算一個單位（unit_loglik_at()）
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
    stop(sprintf("jaba: %s needs all data to belong to units of `%s`, and the rows of `%s` do not. Use cond_se(method = \"auto\") for standard errors",
      what, paste(node_vars(setup), collapse = "`, `"), cm$ir$decls[[k]]$target), call. = FALSE)
  }
  invisible()
}

# 概似的導數才是 0 的檢定都要 ML 的解。訊息給可以直接執行的下一步
need_ml <- function(fit, what, held = FALSE) {
  if (!inherits(fit, "jaba_cond_ecm")) {
    stop(sprintf("jaba: %s needs a cond_ecm() fit with prior = \"ml\"%s", what,
      if (inherits(fit, "jaba_cond_cml")) ", not conditional ML" else if (inherits(fit, "jaba_cond_gibbs")) ", not posterior draws" else ""),
      call. = FALSE)
  }
  no_laplace(fit$cm, what)
  if (!identical(fit$prior, "ml")) {
    stop(sprintf(paste0("jaba: %s needs the maximum of the likelihood, and this fit is a posterior mode (prior = \"map\"). ",
      "Fit it again: fit_ml <- cond_ecm(fit$cm, prior = \"ml\", init = fit$values)"), what), call. = FALSE)
  }
  if (!isTRUE(fit$converged)) {
    stop(sprintf(paste0("jaba: %s needs a fit that converged. Continue it: ",
      "cond_ecm(fit$cm, prior = \"ml\", init = fit$values, max_iter = 10000)"), what), call. = FALSE)
  }
  if (data_kinks(fit)) {
    stop(sprintf("jaba: %s is not available for %s data: the log-likelihood has kinks. Compare models by cond_gibbs()",
      what, ald_name(fit)), call. = FALSE)
  }
  if (coarse_grid(fit)) {
    stop(sprintf("jaba: %s needs a finer grid: the nodes are more than 2 posterior sds apart. Fit again with more `n_nodes`", what),
      call. = FALSE)
  }
  check_unit_data(fit, what, held)
}

# 概似讀到的自由座標（先驗的超參數、沒有資料的題目不算）。和 logLik() 的 df 同一套規則
read_coordinates <- function(fit, fr) {
  unlist(lapply(fit$plan[fit$setup$params], \(b) likelihood_reads(fit$cm, fit$setup, b)))[fr$free]
}

#' Scores of the units, for the packages sandwich and strucchange
#'
#' `estfun()` gives the derivative of the marginal log-likelihood of every
#' person with respect to the free parameters, at the estimates of a
#' [cond_ecm()] fit. The latent variables are integrated out. `bread()` gives
#' the inverse of the average observed information. Both generics are in the
#' package sandwich, so `sandwich::sandwich(fit)`, `sandwich::vcovCL()` and
#' `strucchange::gefp()` work with a fit.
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
#' must have `prior = "ml"` and must have converged.
#'
#' @param x A fit from [cond_ecm()] with `prior = "ml"`.
#' @param ... Not used.
#' @return `estfun()`: a matrix, units (persons) by parameters, in the order
#'   of the integrated variable. A model without an integrated variable has one
#'   row per observed row. `bread()`: a square matrix.
#' @seealso [cond_score_test()], and [cond_se()] with `method = "sandwich"`,
#'   which gives the standard errors on the scale of the model.
#' @examples
#' set.seed(1)
#' N <- 200
#' person <- rep(seq_len(N), 5)
#' item <- rep(1:5, each = N)
#' y <- rbinom(N * 5, 1, plogis(rnorm(N)[person] - c(-1, -0.5, 0, 0.5, 1)[item]))
#' model <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = 5))
#' fit <- cond_ecm(cm, prior = "ml")
#' if (requireNamespace("sandwich", quietly = TRUE)) {
#'   S <- sandwich::estfun(fit)
#'   colSums(S)
#'   sandwich::sandwich(fit)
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
  # 停在折點上的參數沒有分數：兩邊的斜率不同，平均起來加總也不是 0
  bent <- frame_creases(x, at$fr, at$curves)
  warn_crease(fr$names[read], bent[read], "no scores for ", "It has no column, and the other parameters are tested as if it were known")
  S <- unit_scores(at$fr$unit_loglik, fr$v0, at$curves$size / 10)
  colnames(S) <- fr$names
  # 走到 0 的標準差、停在範圍邊上的元素、奇異的共變數矩陣沒有用到的座標：分數都是 0，除以它的平方和只剩誤差
  S[, read & !nzchar(bent) & !fr$names %in% c(x$singular_cov, x$at_zero, x$at_limits), drop = FALSE]
}

#' @rdname estfun.jaba_cond_ecm
#' @exportS3Method sandwich::bread
bread.jaba_cond_ecm <- function(x, ...) {
  need_ml(x, "bread()")
  fr <- fit_frame(x)
  # 單位的數目要和 estfun() 的列數相同（nobs() 還算進不屬於任何人的列）
  s <- cond_se(x)
  V <- s$vcov_free * length(fit_frame(x, collapse = FALSE)$unit_loglik(fit_frame(x, collapse = FALSE)$v0))
  dimnames(V) <- list(fr$names, fr$names)
  read <- read_coordinates(x, fr) & !fr$names %in% c(s$on_bend, x$singular_cov, x$at_zero, x$at_limits)
  V[read, read, drop = FALSE]
}
