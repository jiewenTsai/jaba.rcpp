# 結果物件的標準方法：coef()、vcov()、logLik()、nobs()、confint()、summary()。
# cond_ecm() 的結果是 jaba_cond_ecm，cond_gibbs() 的結果是 jaba_cond_gibbs。
# 兩者仍然是 list，原本用 $values、$draws 取值的程式不受影響

# ---- cond_ecm() ------------------------------------------------------------------

# 估計的元素：名稱、值、自由參數個數（和 cond_se() 的算法相同）
ecm_elements <- function(fit) {
  blocks <- c(fit$plan[(fit$collapse$setup %||% fit$setup)$params], held_blocks(fit$cm))
  nm <- unlist(lapply(blocks, \(b) block_names(b, length(fit$values[[b$var]]))), use.names = FALSE)
  est <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  free <- free_space(blocks, fit$values)$free
  read <- if (identical(fit$prior, "ml")) unlist(lapply(blocks, \(b) likelihood_reads(fit$cm, fit$setup, b))) else TRUE
  # laplace() 的向量排在參數後面。它已經積掉，不算自由參數
  u <- laplace_estimate(fit)
  list(names = c(nm, names(u)), estimate = c(stats::setNames(est, nm), u), n_free = sum(free & read))
}

# prior = "ml" 的目標函數讀到區塊的哪些自由參數。先驗不在目標函數裡，所以只出現在先驗裡的超參數、
# 沒有資料的題目都不算。simplex 與共變數矩陣的自由參數不對應元素：讀到就全算
likelihood_reads <- function(cm, setup, b) {
  n <- block_n_free(b)
  decl <- cm$ir$row_decl[var_reads(cm, b$var)$row]
  # 前面的因子是 0 的元素（q[item] * a[item] * theta[person] 的 q 是 0）沒有讀到
  elem <- unique(unlist(lapply(intersect(unique(decl), setup$active_decls), \(k) used_elems(cm, k, b$var))))
  if (n != length(cm$values[[b$var]])) return(rep(length(elem) > 0, n))
  seq_len(n) %in% elem
}

# 宣告 k 真的用到變數 v 的哪些元素。只看式子和資料：乘上 0、除 0、0 次方、ifelse() 沒選到的那一邊都不算用到。
# 平的一段（pmax(s, 20)）算用到，因為換一個值就有作用。
# 逐個元素看，不是逐列：Q[it, 1] * A[it, 1] * t1[p] + Q[it, 2] * A[it, 2] * t2[p] 的同一列可以只用到 A 的一個元素。
# 走進式子時帶著 off：這個位置乘上了 0。off 的形狀是一個值、每列一個，或列 × 切片長度（A[it, 1:2]）
# enumerate() 的類別（A[it, cls[p]] * Q[it, cls[p]]）：每個人可以在任何一類，每一類各看一次，再合起來
used_elems <- function(cm, k, v) {
  key <- paste("used", k, v)
  now <- list(values = cm$values, fixed = cm$fixed, latent = cm$latent, grid = cm$grid_cols[[k]])
  hit <- cm$memo[[key]]
  if (!is.null(hit) && identical(hit$now, now)) return(hit$out)
  out <- unique(as.integer(unlist(lapply(class_states(cm, k), \(state) used_in_state(cm, k, v, state)))))
  if (!is.null(cm$memo)) cm$memo[[key]] <- list(now = now, out = out)
  out
}

# 宣告 k 讀到的類別變數的每一種組合：list(變數 = 值)。一列讀到同一個變數的好幾個元素時（屬性矩陣），它們不一定相等，不列
class_states <- function(cm, k, max_states = 100) {
  vars <- intersect(cm$latent$sum, unlist(lapply(decl_exprs(cm, k), all.vars)))
  vars <- Filter(\(w) {
    r <- var_reads(cm, w)
    !anyDuplicated(r$row[cm$ir$row_decl[r$row] == k])
  }, vars)
  levels <- lapply(stats::setNames(vars, vars), \(w) {
    def <- defining_decl(cm, w)
    if (cm$ir$decls[[def]]$dist == "dbern") return(0:1)
    K <- n_categories(cm, def)
    if (is.na(K)) integer() else seq_len(K)
  })
  levels <- levels[lengths(levels) > 0]
  if (length(levels) == 0 || prod(lengths(levels)) > max_states) return(list(list()))
  grid <- expand.grid(levels)
  lapply(seq_len(nrow(grid)), \(i) as.list(grid[i, , drop = FALSE]))
}

# state：類別變數的值
used_in_state <- function(cm, k, v, state) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  reads <- var_reads(cm, v)
  reads <- reads[cm$ir$row_decl[reads$row] == k, ]
  row <- match(reads$row, which(cm$ir$row_decl == k))
  if (identical(d$target, v)) return(unique(reads$elem))
  numbered <- known <- cm$values
  numbered[[v]][] <- seq_along(numbered[[v]])
  # 會變的元素是 NA：算得出數的只有資料與固定的元素
  for (w in cm$est_vars) known[[w]][free_mask(cm, w, length(known[[w]]))] <- state[[w]] %||% NA
  for (w in names(state)) numbered[[w]] <- known[[w]]
  unknown <- setdiff(cm$est_vars, names(state))
  cols <- cm$grid_cols[[k]] %||% as.list(as.data.frame(d$grid))
  # 一個數、每列一個數，或列 × 長度。算不出這三種時是 NULL。row = 迴圈變數：不隨列變的切片（g[1:2]）也是每列一段
  # 整欄一起算和逐列算相同的才整欄算：使用者的函數、max(g[i]) 逐列算
  value <- function(e, values) {
    call <- matrix_index(e, d$index_names, d$index_names)
    x <- tryCatch(suppressWarnings(if (all(expr_call_heads(call) %in% c(elementwise_funs, column_safe))) {
      eval(call, cols, eval_env(cm, values))
    } else {
      eval_rows_vec(cm, k, e, values)
    }), error = function(e) NULL)
    if (is.matrix(x) && nrow(x) == n && ncol(x) > 1) return(unname(x))
    if (n == 1 && length(x) > 1) return(matrix(x, 1))
    if (length(x) %in% c(1, n)) as.vector(x)
  }
  matrix_like <- function(out, x) {
    dim(out) <- dim(x)
    if (length(out) > 0) out
  }
  each_row <- \(x) if (is.matrix(x)) rowSums(!x) == 0 else x
  both <- function(f, a, b) {
    if (is.matrix(a) && is.matrix(b) && ncol(a) != ncol(b)) f(each_row(a), each_row(b)) else f(a, b)
  }
  is_zero <- function(e) {
    x <- value(e, known)
    matrix_like(x %in% 0, x) %||% FALSE
  }
  # 不管還沒固定的元素是多少，式子的值都是 0
  zero <- function(e) {
    if (!is.call(e)) return(is_zero(e))
    a <- call_args(e)
    fn <- call_name(e)
    if (fn == "(") return(zero(a[[1]]))
    if (fn == "*" && length(a) == 2) return(both(`|`, zero(a[[1]]), zero(a[[2]])))
    if (fn == "/") return(zero(a[[1]]))
    if (fn %in% c("+", "-")) return(if (length(a) == 1) zero(a[[1]]) else both(`|`, both(`&`, zero(a[[1]]), zero(a[[2]])), is_zero(e)))
    if (fn == "inprod" && length(a) == 2) return(each_row(zero(call("*", a[[1]], a[[2]]))))
    if (fn == "sum" && length(a) == 1) return(each_row(zero(a[[1]])))
    is_zero(e)
  }
  on <- integer()
  walk <- function(e, off) {
    if (!reads_any(e, v)) return(invisible())
    a <- if (is.call(e)) call_args(e)
    fn <- call_name(e)
    if (is.name(e) || fn == "[" && identical(a[[1]], as.name(v))) {
      # 用哪個元素由資料決定時才知道是哪些。a[z[p]] 的 z 是要估計的類別，或整個向量不加索引（f(beta)）：讀得到的都算
      sure <- if (is.name(e)) length(cm$values[[v]]) == 1 else !any(unlist(lapply(a[-1], all.vars)) %in% unknown)
      at <- if (sure) value(e, numbered)
      if (length(at) == 1) at <- rep(at, n)
      if (is.null(at) || anyNA(at)) {
        on <<- c(on, reads$elem[!rep_len(each_row(off), n)[row]])
      } else {
        if (is.matrix(off) && !identical(dim(off), dim(at))) off <- each_row(off)
        on <<- unique(c(on, at[!(if (is.matrix(off)) off else rep_len(off, length(at)))]))
      }
      for (x in a[-1]) walk(x, each_row(off))
      return(invisible())
    }
    if (fn == "*" && length(a) == 2) {
      walk(a[[1]], both(`|`, off, zero(a[[2]])))
      walk(a[[2]], both(`|`, off, zero(a[[1]])))
    } else if (fn == "/") {
      walk(a[[1]], off)
      walk(a[[2]], both(`|`, off, zero(a[[1]])))
    } else if (fn %in% c("^", "pow")) {
      walk(a[[1]], both(`|`, off, zero(a[[2]])))
      walk(a[[2]], off)
    } else if (fn == "ifelse" && length(a) == 3) {
      no <- is_zero(a[[1]])
      known_true <- matrix_like(!no & !is.na(value(a[[1]], known) %||% NA), no)
      walk(a[[1]], off)
      walk(a[[2]], both(`|`, off, no))
      walk(a[[3]], both(`|`, off, known_true))
    } else if (fn == "inprod" && length(a) == 2) {
      walk(call("*", a[[1]], a[[2]]), each_row(off))
    } else {
      # 逐個元素算的函數：形狀不變。其他的（sum()、使用者的函數）整段一起用，整段都是 0 才不算
      if (!fn %in% setdiff(std_ast_funs, c("[", ":", "c", "sum", "prod"))) off <- each_row(off)
      for (x in a) walk(x, off)
    }
  }
  for (e in decl_exprs(cm, k)) walk(e, FALSE)
  unique(on)
}

# elementwise_funs 之外，整欄一起算不會混到別列的（matrix_index() 改寫過的）
column_safe <- c("pmax", "pmin", "cloglog", "icloglog", "inv_logit", "Phi", ".jc_each", ".jc_cbind", ".jc_rows", ".jc_slice", ".jc_rowreduce", "cbind",
  "rep_len", "length")

# prior = "ml" 時留在起始值的元素（整個變數都沒讀到時只寫變數的名稱）
not_read <- function(fit) {
  if (!identical(fit$prior, "ml") || is.null(fit$setup$active_decls)) return(character())
  unlist(lapply(fit$plan[fit$setup$params], \(b) {
    off <- which(!likelihood_reads(fit$cm, fit$setup, b) & rep_len(b$free %||% TRUE, block_n_free(b)))
    if (length(off) == block_n_free(b)) b$var else if (length(off) > 0) block_names(b, length(fit$values[[b$var]]))[off]
  }), use.names = FALSE)
}

# 估計變數的先驗在目標函數裡的那一部分。prior = "ml" 時這些宣告本來就不在目標函數裡，回 0
ecm_prior_part <- function(fit) {
  if (!identical(fit$prior, "map")) return(0)
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  other <- setup$other_decls
  targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
  on_par <- other[targets %in% cm$est_vars]
  sum(vapply(on_par, \(k) sum(decl_loglik(cm, k, fit$values)), numeric(1)))
}

#' Standard methods for fits and draws
#'
#' [cond_ecm()] returns a `jaba_cond_ecm` object and [cond_gibbs()] a
#' `jaba_cond_gibbs` object. Both are still lists (`fit$values`,
#' `fit$draws` and the other elements work as before). These methods give
#' the usual accessors.
#'
#' For an ECM fit:
#' * `coef()` gives the estimates as a named vector (`a[3]`), on the scale
#'   of the model. A vector marked `laplace()`, such as the weights of a
#'   smooth curve, comes last.
#' * `vcov()` and `confint()` call [cond_se()] (observed information and the
#'   delta method). Elements held by `fix()` or ending on a bound are `NA`.
#' * `confint()` works on the free scale by default: the log of a positive
#'   parameter and the logit of a parameter between two limits (a probability,
#'   a correlation). The limits are transformed back, so they stay inside the
#'   allowed range. `scale = "natural"` gives estimate plus or minus z times se.
#' * `logLik()` gives the marginal log-likelihood at the estimate, with the
#'   latent variables of `quadrature()`, `enumerate()` or `laplace()` summed
#'   out, and `df` is the number of free parameters: the SD of a smooth curve
#'   counts, its weights do not. `AIC()` and `BIC()` use both.
#'   With `prior = "ml"` a parameter that the likelihood does not read (a
#'   hyperparameter of a prior, an item without data, a loading that is multiplied
#'   by 0 in every row) does not count.
#'   With `prior = "map"` the estimate is a posterior mode: the value is the
#'   log-likelihood there, without the priors of the estimated variables. It
#'   is below the maximum, so `AIC()` and `BIC()` are a little larger than
#'   with `prior = "ml"`, and with strong priors `df` overstates how flexible
#'   the model is.
#'   Values held by `fix(as_data = TRUE)` are data: `logLik()` includes the
#'   log density of their prior, and the parameters of that prior count.
#' * `nobs()` gives the number of units of the integrated variable (persons),
#'   or the number of observed rows when the model has none. Fixed values do
#'   not count.
#' * `summary()` gives a data frame with the estimates, the standard errors,
#'   the Wald test of 0 (`z`, `p`) and the intervals of `confint()`. `z` and `p`
#'   are empty when 0 is not inside the allowed range, for example for a
#'   variance. With `prior = "map"` the standard errors, `z` and `p` include the
#'   prior.
#' * [anova()][anova.jaba_cond_ecm] compares fits, [cond_score_test()] and
#'   [cond_lm_test()] test a fit without fitting a larger model, and
#'   [cond_derived()] gives functions of the parameters.
#'
#' For Gibbs draws:
#' * `summary()` gives the posterior mean, standard deviation and quantiles
#'   of every monitored element, with the effective sample size `ess` and
#'   `rhat`. With one chain (the default of [cond_gibbs()]) `rhat` is the
#'   split R-hat of that chain (first half against second half; Gelman et
#'   al., 2013): it detects a chain that is still drifting, not a chain stuck
#'   in one of several modes. With `chains` above 1 every chain is split in
#'   two and `rhat` compares all the halves, so chains that sit in different
#'   places show up; give each chain its own starting values (`init`) for
#'   that. `ess` uses the initial monotone sequence estimator of Geyer (1992),
#'   capped at `n * log10(n)` per chain and summed over the chains. Neither is
#'   rank-normalized.
#' * `coef()` gives the posterior means, `vcov()` the posterior covariance
#'   matrix, and `as.matrix()` the draws.
#'
#' @param object,x A fit from [cond_ecm()] or draws from [cond_gibbs()].
#' @param method How to compute the standard errors, passed to [cond_se()].
#' @param se `FALSE` skips the standard errors.
#' @param parm Variables (`"b"`), elements (`"b[2]"`) or positions; all by
#'   default.
#' @param level Confidence level.
#' @param scale `"free"` computes the interval on the log or logit scale of a
#'   parameter with limits; `"natural"` on the scale of the model.
#' @param probs Quantiles of the draws to report.
#' @param pars Variables (`"a"`) or elements (`"a[3]"`) to report; all by default.
#' @param diagnostics `"classic"` gives `ess` and split `rhat`. `"rank"` gives
#'   the rank-normalized `ess_bulk`, `ess_tail` and `rhat` of
#'   [cond_convergence()].
#' @param ... Not used.
#' @return See above.
#' @references
#' Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., and
#' Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). CRC Press.
#'
#' Geyer, C. J. (1992). Practical Markov chain Monte Carlo. *Statistical
#' Science*, 7(4), 473-483. \doi{10.1214/ss/1177011137}
#' @examples
#' set.seed(1)
#' N <- 200
#' J <- 5
#' person <- rep(seq_len(N), times = J)
#' item <- rep(seq_len(J), each = N)
#' theta <- rnorm(N)
#' y <- rbinom(N * J, 1, plogis(theta[person] - c(-1, -0.5, 0, 0.5, 1)[item]))
#' model <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = J))
#' fit <- cond_ecm(cm, prior = "ml")
#' coef(fit)
#' logLik(fit)
#' AIC(fit)
#' summary(fit)
#' @name jaba-methods
NULL

#' @rdname jaba-methods
#' @export
coef.jaba_cond_ecm <- function(object, ...) ecm_elements(object)$estimate

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_ecm <- function(object, method = c("auto", "louis", "hessian", "xpd", "sandwich"), ...) {
  cond_se(object, method = match.arg(method))$vcov
}

#' @rdname jaba-methods
#' @export
logLik.jaba_cond_ecm <- function(object, ...) {
  why <- loglik_doubt(object)
  if (!is.null(why)) warning("jaba: ", why, call. = FALSE)
  val <- utils::tail(object$objective, 1) - ecm_prior_part(object)
  df <- ecm_elements(object)$n_free
  structure(val, df = df, nobs = stats::nobs(object), class = "logLik")
}

# 對數概似不能用、或不準的理由。沒有時是 NULL
loglik_doubt <- function(fit) {
  gap <- fit$grid_gap %||% 0
  if (isTRUE(abs(gap) > 0.1)) return(sprintf("the log-likelihood is not accurate: it moves by %.2g on a finer grid", gap))
  if (!isTRUE(fit$converged)) "the ECM fit did not converge, so logLik() is not at a maximum"
}

#' @rdname jaba-methods
#' @export
nobs.jaba_cond_ecm <- function(object, ...) {
  # 完全沒有資料的人對概似沒有貢獻，不算
  latent <- unlist(object$cm$latent, use.names = FALSE)
  empty <- units_without_data(object$cm, object$plan %||% cond_plan(object$cm), intersect(latent, object$cm$est_vars))
  # bifactor 的權重一列是一個人的一組，單位還是人
  if (!is.null(object$setup$bifactor)) return(as.integer(object$setup$bifactor$n_person - empty))
  # 不屬於任何人的資料列各算一個單位，沒有積分變數時就是全部的列（和 cond_gibbs() 的 nobs() 相同）。
  # 缺失的列在建模型時已經拿掉
  cm <- object$cm
  alone <- if (is.null(object$weights)) cm$ir$decls else cm$ir$decls[object$setup$other_decls]
  rows <- sum(vapply(alone, \(d) if (identical(d$type, "stoch") && !d$target %in% c(cm$est_vars, cm$held_data)) as.numeric(d$n_rows) else 0, numeric(1)))
  as.integer(rows + if (is.null(object$weights)) 0 else nrow(object$weights) - empty)
}

#' @rdname jaba-methods
#' @export
confint.jaba_cond_ecm <- function(object, parm = NULL, level = 0.95, scale = c("free", "natural"), method = "auto", ...) {
  scale <- match.arg(scale)
  check_level(level)
  se <- cond_se(object, method = method)
  limits <- element_limits(object)
  if (scale == "natural") limits[] <- rep(c(-Inf, Inf), each = nrow(limits))
  out <- wald_interval(se$estimate, se$se_vector, limits, level)
  dimnames(out) <- list(names(se$estimate), sprintf("%g %%", 100 * c(0.5 - level / 2, 0.5 + level / 2)))
  out[chosen_elements(parm, rownames(out)), , drop = FALSE]
}

#' @rdname jaba-methods
#' @export
summary.jaba_cond_ecm <- function(object, pars = NULL, se = TRUE, level = 0.95, method = "auto", ...) {
  check_level(level)
  est <- ecm_elements(object)$estimate
  out <- data.frame(par = names(est), estimate = unname(est), se = NA_real_, z = NA_real_, p = NA_real_, lower = NA_real_,
    upper = NA_real_)
  keep <- chosen_elements(pars, out$par)
  if (isTRUE(se)) {
    s <- cond_se(object, method = method)
    limits <- element_limits(object)
    out$se <- unname(s$se_vector)
    # 0 不在範圍內部的參數（變異數、正的斜率）沒有「等於 0」的 Wald 檢定
    inside <- limits[, 1] < 0 & limits[, 2] > 0
    out$z <- ifelse(inside, out$estimate / out$se, NA_real_)
    out$p <- 2 * stats::pnorm(-abs(out$z))
    out[c("lower", "upper")] <- wald_interval(out$estimate, out$se, limits, level)
  }
  map <- identical(object$prior, "map")
  out <- as_cond_table(out[keep, ], title = sprintf("%s%s", if (map) "Posterior mode" else "Maximum likelihood",
    if (isTRUE(se)) sprintf(", %g%% intervals", 100 * level) else ""),
    note = if (map && isTRUE(se)) "The standard errors, z and p include the priors.")
  rownames(out) <- NULL
  attr(out, "prior") <- object$prior
  attr(out, "converged") <- object$converged
  out
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1 || !isTRUE(level > 0 && level < 1)) {
    stop("jaba: `level` must be one number between 0 and 1, for example 0.95", call. = FALSE)
  }
}

# 每個元素的範圍（元素 × 下界、上界），區間在它的 log 或 logit 尺度上算。
# 共變異數矩陣只有對角線是正的，機率在 0 與 1 之間
element_limits <- function(fit) {
  if (inherits(fit, "jaba_cond_cml")) stop("jaba: this needs a cond_ecm() fit (not conditional ML)", call. = FALSE)
  limits <- do.call(rbind, lapply(c(fit$plan[fit$setup$params], held_blocks(fit$cm)), \(b) {
    n <- length(fit$values[[b$var]])
    if (b$update == "dirichlet") return(cbind(rep(0, n), rep(1, n)))
    if (b$update %in% c("wishart", "invwishart")) return(cbind(ifelse(as.vector(diag(b$dim)) == 1, 0, -Inf), rep(Inf, n)))
    s <- b$support %||% c(-Inf, Inf)
    unname(cbind(rep_len(sup_side(s, 1), n), rep_len(sup_side(s, 2), n)))
  }))
  # laplace() 的向量排在最後，沒有範圍
  n_u <- length(laplace_estimate(fit))
  rbind(limits, matrix(rep(c(-Inf, Inf), each = n_u), n_u, 2))
}

# Wald 區間：有界的在 log 或 logit 尺度上算再轉回來
wald_interval <- function(x, se, limits, level = 0.95) {
  z <- stats::qnorm(0.5 + level / 2)
  lo <- limits[, 1]
  hi <- limits[, 2]
  side <- function(sign) {
    out <- x + sign * z * se
    k <- which(is.finite(lo) & !is.finite(hi))
    out[k] <- lo[k] + (x - lo)[k] * exp(sign * z * (se / (x - lo))[k])
    k <- which(!is.finite(lo) & is.finite(hi))
    out[k] <- hi[k] - (hi - x)[k] * exp(-sign * z * (se / (hi - x))[k])
    k <- which(is.finite(lo) & is.finite(hi))
    w <- hi - lo
    out[k] <- (lo + w * stats::plogis(stats::qlogis((x - lo) / w) + sign * z * se * w / ((x - lo) * (hi - x))))[k]
    out
  }
  unname(cbind(side(-1), side(1)))
}

# 元素或座標的名稱屬於哪個變數：b[2]、alr(b)[1]、chol(b)[1] 都是 b
coordinate_vars <- function(names) sub("^(alr|chol)\\((.*)\\)$", "\\2", sub("\\[.*$", "", names))

# 使用者點名的元素在 names 裡的位置：變數名稱（全部元素）、元素名稱或位置
chosen_elements <- function(pars, names, what = "parameter") {
  if (is.null(pars)) return(seq_along(names))
  if (is.numeric(pars)) {
    if (anyNA(pars) || any(pars != round(pars)) || any(abs(pars) > length(names)) || any(pars == 0)) {
      stop(sprintf("jaba: positions must be whole numbers from 1 to %d", length(names)), call. = FALSE)
    }
    return(seq_along(names)[pars])
  }
  if (!is.character(pars)) stop(sprintf("jaba: give the names of the %ss, for example \"b\" or \"b[2]\"", what), call. = FALSE)
  vars <- coordinate_vars(names)
  unique(unlist(lapply(pars, \(x) {
    at <- which(names == x)
    if (length(at) == 0) at <- which(vars == x)
    if (length(at) == 0) {
      stop(sprintf("jaba: no %s is called `%s`.%s The variables are %s", what, x, did_you_mean(x, c(unique(vars), names)),
        paste(utils::head(unique(vars), 10), collapse = ", ")), call. = FALSE)
    }
    at
  })))
}

# ---- cond_gibbs() ----------------------------------------------------------------

# 自共變異：FFT，O(n log n)
mcmc_autocov <- function(x) {
  n <- length(x)
  x <- x - mean(x)
  m <- stats::nextn(2L * n)
  f <- stats::fft(c(x, numeric(m - n)))
  # 整數相乘在三萬多次抽樣以上會溢位
  Re(stats::fft(Mod(f)^2, inverse = TRUE))[seq_len(n)] / (as.numeric(m) * n)
}

# 有效樣本數：Geyer (1992) 的 initial monotone sequence。相鄰兩個自相關的和，
# 取到第一個不是正數的為止，再壓成不遞增
mcmc_ess <- function(x) {
  n <- length(x)
  if (n < 4L || anyNA(x)) return(NA_real_)
  ac <- mcmc_autocov(x)
  if (!is.finite(ac[1L]) || ac[1L] <= 0) return(NA_real_)
  rho <- ac / ac[1L]
  m <- floor(n / 2)
  pair <- rho[2L * seq_len(m) - 1L] + rho[2L * seq_len(m)]
  stop_at <- which(pair <= 0)[1L]
  if (!is.na(stop_at)) pair <- pair[seq_len(stop_at - 1L)]
  tau <- -1 + 2 * sum(cummin(pair))
  min(n / max(tau, 1 / log10(n)), n * log10(n))
}

# 一條鏈切成前後兩半的 R-hat
mcmc_split_rhat <- function(x) {
  n <- floor(length(x) / 2)
  if (n < 2L || anyNA(x)) return(NA_real_)
  a <- x[seq_len(n)]
  b <- x[length(x) - n + seq_len(n)]
  w <- (stats::var(a) + stats::var(b)) / 2
  if (!is.finite(w) || w <= 0) return(NA_real_)
  between <- n * stats::var(c(mean(a), mean(b)))
  sqrt(((n - 1) / n * w + between / n) / w)
}

# 幾條鏈的 R-hat：每條鏈切成前後兩半，比各段的平均（Gelman et al., 2013 的 split R-hat）。
# 各段取相同長度（最短那條鏈的一半）。只有一條鏈時就是 mcmc_split_rhat()
mcmc_rhat <- function(x, chain = NULL) {
  if (is.null(chain) || length(unique(chain)) < 2L) return(mcmc_split_rhat(x))
  if (anyNA(x)) return(NA_real_)
  parts <- split(x, chain)
  n <- floor(min(lengths(parts)) / 2)
  if (n < 2L) return(NA_real_)
  halves <- unlist(lapply(parts, \(v) list(v[seq_len(n)], v[length(v) - n + seq_len(n)])), recursive = FALSE)
  w <- mean(vapply(halves, stats::var, numeric(1)))
  if (!is.finite(w) || w <= 0) return(NA_real_)
  between <- n * stats::var(vapply(halves, mean, numeric(1)))
  sqrt(((n - 1) / n * w + between / n) / w)
}

# 幾條鏈的有效樣本數：各鏈的相加
mcmc_ess_chains <- function(x, chain = NULL) {
  if (is.null(chain) || length(unique(chain)) < 2L) return(mcmc_ess(x))
  sum(vapply(split(x, chain), mcmc_ess, numeric(1)))
}

#' @rdname jaba-methods
#' @export
summary.jaba_cond_gibbs <- function(object, probs = c(0.025, 0.5, 0.975), pars = NULL, diagnostics = c("classic", "rank"), ...) {
  diagnostics <- match.arg(diagnostics)
  d <- object$draws
  if (!is.null(d) && !is.null(pars)) d <- d[, draws_columns(object, pars), drop = FALSE]
  if (is.null(d) || ncol(d) == 0L) {
    return(data.frame(par = character(), mean = numeric(), sd = numeric(), ess = numeric(), rhat = numeric()))
  }
  q <- t(apply(d, 2L, stats::quantile, probs = probs, names = FALSE, na.rm = TRUE))
  if (length(probs) == 1L) q <- t(q)
  colnames(q) <- paste0("q", 100 * probs)
  diag <- if (diagnostics == "rank") draws_diagnostics(d, object$chain)[-1L] else
    data.frame(ess = apply(d, 2L, mcmc_ess_chains, chain = object$chain), rhat = apply(d, 2L, mcmc_rhat, chain = object$chain))
  out <- data.frame(par = colnames(d), mean = colMeans(d), sd = apply(d, 2L, stats::sd), q, diag, row.names = NULL, check.names = FALSE)
  out <- as_cond_table(out)
  attr(out, "n_draws") <- nrow(d)
  attr(out, "n_chains") <- object$n_chains %||% 1L
  out
}

#' @rdname jaba-methods
#' @export
coef.jaba_cond_gibbs <- function(object, ...) colMeans(object$draws)

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_gibbs <- function(object, ...) stats::cov(object$draws)

#' @rdname jaba-methods
#' @export
as.matrix.jaba_cond_gibbs <- function(x, ...) x$draws

#' @rdname jaba-methods
#' @export
print.jaba_cond_gibbs <- function(x, ...) {
  d <- x$draws
  n_chains <- x$n_chains %||% 1L
  cat(sprintf("jaba Gibbs draws: %d kept draws of %d monitored elements, %d chain%s%s\n", nrow(d), ncol(d), n_chains,
    if (n_chains > 1L) "s" else "", if (!is.null(x$moves)) " (theta summed out)" else ""))
  acc <- x$accept
  acc <- acc[is.finite(acc)]
  if (length(acc) > 0L) {
    cat(sprintf("MH acceptance: %s\n", paste(sprintf("%s %.2f", names(acc) %||% "all", acc), collapse = ", ")))
  }
  if (ncol(d) > 0L && nrow(d) >= 4L) {
    s <- summary(x)
    print(s, n = 20L)
    low <- sum(s$ess < 100, na.rm = TRUE)
    drift <- sum(s$rhat > 1.05, na.rm = TRUE)
    if (low > 0L) cat(sprintf("note: elements with fewer than 100 effective draws: %d; run more iterations\n", low))
    if (drift > 0L) {
      cat(sprintf("note: elements with split R-hat above 1.05 (%s): %d; run longer\n",
        if (n_chains > 1L) "the chains or their halves differ" else "the two halves of the chain differ", drift))
    }
  }
  if (!is.null(x$alignment) && (x$alignment$n_swapped_draws %||% 0L) > 0L) {
    cat(sprintf("alignment: %s\n", x$alignment$summary))
  }
  print_held(x$cm)
  invisible(x)
}
