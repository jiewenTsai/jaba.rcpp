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
  reads <- var_reads(cm, b$var)
  decl <- cm$ir$row_decl[reads$row]
  on <- decl %in% setup$active_decls
  # 前面的因子是 0 的列（q[item] * a[item] * theta[person] 的 q 是 0）沒有讀到它
  for (k in unique(decl[on])) {
    here <- on & decl == k
    on[here] <- counted_rows(cm, k, b$var)[match(reads$row[here], which(cm$ir$row_decl == k))]
  }
  elem <- unique(reads$elem[on])
  if (n != length(cm$values[[b$var]])) return(rep(length(elem) > 0, n))
  seq_len(n) %in% elem
}

# 宣告 k 的哪些列真的用到變數 v。只看式子和資料：乘上 0、除 0、ifelse() 沒選到的那一邊都不算用到。
# 平的一段（pmax(s, 20)）算用到，因為換一個值就有作用
counted_rows <- function(cm, k, v) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  if (identical(d$target, v)) return(rep(TRUE, n))
  # 只讀資料（或固定的元素）的式子每一列的值；其他的是 NA
  known <- function(e) {
    est <- intersect(all.vars(e), cm$est_vars)
    fixed <- rep(TRUE, n)
    for (w in est) {
      r <- var_reads(cm, w)
      r <- r[cm$ir$row_decl[r$row] == k, ]
      open <- is.na((cm$fixed[[w]] %||% rep(NA_real_, length(cm$values[[w]])))[r$elem])
      fixed[match(r$row[open], which(cm$ir$row_decl == k))] <- FALSE
    }
    if (!any(fixed)) return(rep(NA_real_, n))
    x <- tryCatch(suppressWarnings(eval_decl(cm, k, e, cm$values)), error = function(e) NA_real_)
    if (length(x) != n) return(rep(NA_real_, n))
    ifelse(fixed, x, NA_real_)
  }
  zero <- \(e) known(e) %in% 0
  used <- function(e) {
    if (!reads_any(e, v)) return(logical(n))
    if (!is.call(e)) return(rep(TRUE, n))
    a <- call_args(e)
    fn <- call_name(e)
    if (fn == "*" && length(a) == 2) return((used(a[[1]]) & !zero(a[[2]])) | (used(a[[2]]) & !zero(a[[1]])))
    if (fn == "/") return(used(a[[1]]) | (used(a[[2]]) & !zero(a[[1]])))
    if (fn == "ifelse" && length(a) == 3 && !reads_any(a[[1]], v)) {
      yes <- known(a[[1]])
      return((used(a[[2]]) & !yes %in% 0) | (used(a[[3]]) & (is.na(yes) | yes == 0)))
    }
    if (fn == "[") return(rep(TRUE, n))
    Reduce(`|`, lapply(a, used), logical(n))
  }
  # 一列是一個向量的式子（X %*% b、每一類一欄）算不出一列一個數，known() 是 NA，就當成用到
  Reduce(`|`, lapply(decl_exprs(cm, k), used), logical(n))
}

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
#' model <- jaba.ir::jaba_model({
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
  # bifactor 的權重一列是一個人的一組，單位還是人
  if (!is.null(object$setup$bifactor)) return(object$setup$bifactor$n_person)
  # 不屬於任何人的資料列各算一個單位，沒有積分變數時就是全部的列（和 cond_gibbs() 的 nobs() 相同）。
  # 缺失的列在建模型時已經拿掉
  cm <- object$cm
  alone <- if (is.null(object$weights)) cm$ir$decls else cm$ir$decls[object$setup$other_decls]
  rows <- sum(vapply(alone, \(d) if (identical(d$type, "stoch") && !d$target %in% c(cm$est_vars, cm$held_data)) as.numeric(d$n_rows) else 0, numeric(1)))
  as.integer(rows + if (is.null(object$weights)) 0 else nrow(object$weights))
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
  print_held(x$cm)
  invisible(x)
}
