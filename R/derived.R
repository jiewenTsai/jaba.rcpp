# 參數的函數（相關、截距、標準化的係數）：ECM 用 delta 法，Gibbs 逐次抽樣算

#' Functions of the parameters
#'
#' `cond_derived()` computes quantities that the model does not hold
#' directly, for example a correlation from a regression coefficient and a
#' residual variance, or item intercepts from slopes and difficulties. Write each
#' one as `name = expression`, with the names of the model and of its data. An
#' expression may give a vector.
#'
#' For a [cond_ecm()] fit the standard error comes from the delta method and
#' [cond_se()]. The interval is estimate plus or minus z times se, unless
#' `limits` says that the quantity has limits: then it is computed on the log
#' scale (one limit) or the logit scale (two limits) and transformed back.
#'
#' For [cond_gibbs()] draws the expression is computed for every kept draw.
#' The result has the posterior mean, standard deviation and quantiles, like
#' `summary()`, and the attribute `draws`. All variables that the
#' expression reads must have been monitored.
#'
#' Without any expression the function uses `attr(model, "derived")`, a named
#' list of expressions that a ready-made model can carry, with the limits in
#' `attr(model, "derived_limits")`.
#'
#' @param fit A fit from [cond_ecm()] or draws from [cond_gibbs()].
#' @param ... Named expressions.
#' @param limits A named list with the lower and the upper limit of a quantity,
#'   for example `list(cor = c(-1, 1), ratio = c(0, Inf))`. Only for ECM fits.
#' @param level Level of the interval.
#' @param method How to compute the standard errors, passed to [cond_se()].
#' @return A data frame. For a fit: `par`, `estimate`, `se`, `lower`, `upper`.
#'   For draws: the columns of [summary()][jaba-methods].
#' @examples
#' set.seed(1)
#' x <- rnorm(100)
#' y <- 0.5 * x + rnorm(100)
#' model <- jaba.graph::jaba_model({
#'   b ~ normal(0, 10)
#'   v ~ half_t_var(3, 1)
#'   y ~ normal(b * x, sqrt(v), observed = TRUE)
#' })
#' fit <- cond_ecm(cond_model(model, list(y = y, x = x)))
#' cond_derived(fit, r2 = b^2 / (b^2 + v), limits = list(r2 = c(0, 1)))
#' @export
cond_derived <- function(fit, ..., limits = NULL, level = 0.95, method = "auto") {
  exprs <- as.list(substitute(list(...)))[-1]
  if (inherits(fit, "jaba_cond_cml") || !inherits(fit, c("jaba_cond_ecm", "jaba_cond_gibbs"))) {
    stop("jaba: cond_derived() needs a cond_ecm() fit or cond_gibbs() draws", call. = FALSE)
  }
  check_level(level)
  cm <- fit$cm
  asked <- !is.null(limits)
  if (length(exprs) == 0) {
    model <- cm$source$model
    exprs <- as.list(attr(model, "derived"))
    limits <- limits %||% attr(model, "derived_limits")
    if (length(exprs) == 0) {
      stop("jaba: write the quantities as name = expression, for example cond_derived(fit, ratio = a / b)", call. = FALSE)
    }
  }
  if (is.null(names(exprs)) || any(!nzchar(names(exprs))) || anyDuplicated(names(exprs))) {
    stop("jaba: every quantity needs its own name, for example cond_derived(fit, ratio = a / b)", call. = FALSE)
  }
  limits <- check_limits(limits, names(exprs))
  scope <- parent.frame()
  latent <- if (inherits(fit, "jaba_cond_ecm")) node_vars(fit$setup)
  used <- unique(unlist(lapply(names(exprs), \(n) derived_reads(cm, exprs[[n]], n, scope, latent))))
  data <- cm$source$data
  # 整個固定的變數照原來的名稱
  data[names(held_whole(cm))] <- held_whole(cm)
  evaluate <- function(values) {
    env <- list2env(c(data[setdiff(names(data), used)], values[used]), parent = scope)
    lapply(names(exprs), \(n) {
      out <- tryCatch(eval(exprs[[n]], env), error = function(e) {
        stop(sprintf("jaba: `%s` cannot be computed: %s", n, conditionMessage(e)), call. = FALSE)
      })
      if (!is.numeric(out) && !is.logical(out)) stop(sprintf("jaba: `%s` is not a number", n), call. = FALSE)
      as.numeric(out)
    })
  }
  if (inherits(fit, "jaba_cond_gibbs")) return(derived_draws(fit, exprs, used, evaluate, level, asked))
  derived_fit(fit, exprs, used, evaluate, limits, level, method)
}

# 一條式子讀到的估計變數。讀不到的名稱在這裡停下來
derived_reads <- function(cm, e, name, scope, latent) {
  v <- all.vars(e)
  if (any(v %in% latent)) {
    stop(sprintf("jaba: `%s` reads `%s`, which cond_ecm() integrates out. Use cond_scores() for persons, or cond_gibbs() with monitor = \"%s\"",
      name, v[v %in% latent][1], v[v %in% latent][1]), call. = FALSE)
  }
  known <- v %in% c(named_vars(cm), names(cm$source$data)) | vapply(v, exists, TRUE, envir = scope, mode = "numeric")
  if (!all(known)) {
    stop(sprintf("jaba: `%s` reads `%s`, which is not in the model or its data.%s", name, v[!known][1],
      did_you_mean(v[!known][1], c(named_vars(cm), names(cm$source$data)))), call. = FALSE)
  }
  intersect(v, cm$est_vars)
}

check_limits <- function(limits, names) {
  if (is.null(limits)) return(NULL)
  ok <- is.list(limits) && all(names(limits) %in% names) && length(names(limits)) == length(limits) &&
    all(vapply(limits, \(l) is.numeric(l) && length(l) == 2 && isTRUE(l[1] < l[2]), TRUE))
  if (!ok) stop("jaba: `limits` must be a named list with two numbers per quantity, for example list(cor = c(-1, 1))", call. = FALSE)
  limits
}

# 結果的名稱：和它讀的某個變數一樣長時用那個變數的標籤（d[item01]）
derived_names <- function(cm, exprs, sizes) {
  unlist(lapply(seq_along(exprs), \(k) {
    n <- names(exprs)[k]
    if (sizes[k] == 1) return(n)
    for (v in intersect(all.vars(exprs[[k]]), named_vars(cm))) {
      if (length(cm$values[[v]]) == sizes[k]) return(sub(v, n, elem_names(v, sizes[k], cm), fixed = TRUE))
    }
    sprintf("%s[%d]", n, seq_len(sizes[k]))
  }))
}

derived_fit <- function(x, exprs, used, evaluate, limits, level, method) {
  on_bound <- intersect(sub("\\[.*$", "", x$at_bounds), used)
  if (length(on_bound) > 0) {
    warning(sprintf("jaba: `%s` has elements on a bound. The standard errors treat them as known", on_bound[1]), call. = FALSE)
  }
  marked <- intersect(x$setup$laplace$vars, used)
  if (length(marked) > 0) no_laplace(x$cm, sprintf("the standard error of a quantity of `%s`", marked[1]), "vcov() has its covariance")
  fr <- fit_frame(x)
  s <- cond_se(x, method = method)
  f <- function(v) unlist(evaluate(fr$at(v)))
  parts <- evaluate(x$values)
  sizes <- lengths(parts)
  if (any(sizes == 0)) stop(sprintf("jaba: `%s` gives nothing", names(exprs)[sizes == 0][1]), call. = FALSE)
  est <- unlist(parts)
  # 步長是標準誤的千分之一，和資料的單位無關
  h <- 1e-3 * sqrt(pmax(diag(s$vcov_free), 0))
  h[!is.finite(h) | h == 0] <- 1e-5
  G <- vapply(seq_len(fr$p), \(i) {
    e <- replace(numeric(fr$p), i, h[i])
    (f(fr$v0 + e) - f(fr$v0 - e)) / (2 * h[i])
  }, numeric(length(est)))
  G <- matrix(G, length(est), fr$p)
  touched <- rowSums(G != 0) > 0
  sunk <- x$unbounded
  se <- vapply(seq_along(est), \(i) {
    j <- which(G[i, ] != 0)
    if (length(j) == 0 || !is.finite(est[i])) return(NA_real_)
    v <- drop(G[i, j] %*% s$vcov_free[j, j, drop = FALSE] %*% G[i, j])
    if (is.na(v) || v < 0) NA_real_ else sqrt(v)
  }, numeric(1))
  bounds <- matrix(rep(c(-Inf, Inf), each = length(est)), ncol = 2)
  of <- rep(names(exprs), sizes)
  for (n in names(limits)) bounds[of == n, ] <- rep(limits[[n]], each = sum(of == n))
  out <- which(est < bounds[, 1] | est > bounds[, 2])
  if (length(out) > 0) {
    stop(sprintf("jaba: `%s` is %.4g, outside its `limits`", of[out[1]], est[out[1]]), call. = FALSE)
  }
  ci <- wald_interval(est, se, bounds, level)
  as_cond_table(data.frame(par = derived_names(x$cm, exprs, sizes), estimate = est, se = se, lower = ci[, 1], upper = ci[, 2]),
    title = sprintf("Derived quantities (delta method, %g%% intervals)", 100 * level),
    note = if (!all(touched)) {
      if (length(on_bound) > 0) sprintf("No standard error: `%s` is on a bound", paste(on_bound, collapse = "`, `")) else
        if (length(sunk) > 0) sprintf("No standard error: the standard deviation of `%s` went to 0, so this is not a maximum", sunk[1]) else
          "No standard error: the quantity does not depend on an estimated parameter"
    })
}

derived_draws <- function(x, exprs, used, evaluate, level, has_limits) {
  cm <- x$cm
  if (has_limits) message("jaba: `limits` is not used for draws; the quantiles stay inside the range by themselves")
  index <- draw_index(cm, colnames(x$draws))
  for (v in used) {
    need <- setdiff(seq_along(cm$values[[v]]), c(index[[v]]$element, which(is.finite(cm$fixed[[v]]))))
    if (length(need) > 0) {
      stop(sprintf("jaba: `%s` was not monitored. Run cond_gibbs() again with monitor = c(\"%s\")", v, paste(used, collapse = "\", \"")),
        call. = FALSE)
    }
  }
  index <- index[intersect(used, names(index))]
  values <- enforce_fixed(cm, cm$values)[used]
  one <- function(i) {
    for (v in names(index)) values[[v]][index[[v]]$element] <- x$draws[i, index[[v]]$column]
    evaluate(values)
  }
  sizes <- lengths(one(1))
  D <- vapply(seq_len(nrow(x$draws)), \(i) unlist(one(i)), numeric(sum(sizes)))
  D <- matrix(t(matrix(D, nrow = sum(sizes))), ncol = sum(sizes), dimnames = list(NULL, derived_names(cm, exprs, sizes)))
  fake <- structure(list(draws = D, chain = x$chain, n_chains = x$n_chains), class = "jaba_cond_gibbs")
  out <- summary(fake, probs = c(0.5 - level / 2, 0.5, 0.5 + level / 2))
  attr(out, "title") <- "Derived quantities, computed for every draw"
  attr(out, "draws") <- D
  out
}
