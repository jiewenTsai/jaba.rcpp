# 收斂診斷：依秩常態化的 R-hat 與有效樣本數（Vehtari et al., 2021） ----------------------------

# 每條鏈一欄。鏈長不同時（ctx$stop）取最短的
chain_matrix <- function(x, chain = NULL) {
  if (is.null(chain)) return(matrix(x, ncol = 1))
  parts <- split(x, chain)
  n <- min(lengths(parts))
  matrix(unlist(lapply(parts, `[`, seq_len(n))), n)
}

split_halves <- function(m) {
  n <- nrow(m)
  if (n < 4) return(m)
  half <- n %/% 2
  cbind(m[seq_len(half), , drop = FALSE], m[(n - half + 1):n, , drop = FALSE])
}

rank_normal <- function(m) {
  r <- rank(as.vector(m), ties.method = "average")
  m[] <- stats::qnorm((r - 3 / 8) / (length(r) + 1 / 4))
  m
}

rhat_basic <- function(m) {
  n <- nrow(m)
  within <- mean(apply(m, 2, stats::var))
  sqrt((stats::var(colMeans(m)) + (n - 1) / n * within) / within)
}

# Geyer 的初始單調序列，幾條鏈一起估自相關
ess_basic <- function(m) {
  n <- nrow(m)
  k <- ncol(m)
  if (n < 3 || !all(is.finite(m)) || max(m) - min(m) < 1e-15 * max(1, abs(m))) return(NA_real_)
  acov <- rowMeans(apply(m, 2, mcmc_autocov))
  within <- acov[1] * n / (n - 1)
  total <- within * (n - 1) / n + if (k > 1) stats::var(colMeans(m)) else 0
  rho <- 1 - (within - acov) / total
  rho[1] <- 1
  even <- seq(1, n - 1, by = 2)
  pair <- rho[even] + rho[even + 1]
  # 前幾對（到第一個非正的和為止），再讓它遞減
  stop_at <- which(!(pair > 0))[1]
  last <- if (is.na(stop_at)) length(pair) else stop_at - 1
  last <- max(min(last, (n - 3) %/% 2), 1)
  extra <- if (last < length(pair)) max(rho[even[last + 1]], 0) else 0
  tau <- -1 + 2 * sum(cummin(pair[seq_len(last)])) + extra
  k * n / max(tau, 1 / log10(k * n))
}

# 一個元素的三個診斷
rank_diagnostics <- function(x, chain = NULL) {
  m <- chain_matrix(x, chain)
  if (nrow(m) < 4 || !all(is.finite(m)) || length(unique(as.vector(m))) < 2) return(c(ess_bulk = NA_real_, ess_tail = NA_real_, rhat = NA_real_))
  s <- split_halves(m)
  z <- rank_normal(s)
  # 先取離中位數的距離再切半：長度是奇數時中間那次也算進中位數
  folded <- rank_normal(split_halves(abs(m - stats::median(m))))
  q <- stats::quantile(m, c(0.05, 0.95), names = FALSE)
  # 上尾用 >=，和 posterior 1.8.0 起相同：x 和 -x 的結果才一樣
  tail <- c(ess_basic(split_halves((m <= q[1]) + 0)), ess_basic(split_halves((m >= q[2]) + 0)))
  c(ess_bulk = ess_basic(z), ess_tail = min(tail), rhat = max(rhat_basic(z), rhat_basic(folded)))
}

# 每個元素一列
draws_diagnostics <- function(draws, chain) {
  out <- vapply(seq_len(ncol(draws)), \(j) rank_diagnostics(draws[, j], chain), numeric(3))
  data.frame(par = colnames(draws), t(matrix(out, 3, dimnames = list(c("ess_bulk", "ess_tail", "rhat"), NULL))))
}

# pars：變數名稱（全部元素）或元素名稱。回傳欄的編號
draws_columns <- function(fit, pars) {
  names <- colnames(fit$draws)
  if (is.null(pars)) return(seq_along(names))
  base <- sub("\\[.*$", "", names)
  bad <- setdiff(pars, c(names, base))
  if (length(bad) > 0) {
    stop(sprintf("jaba: `%s` in `pars` is not in the draws.%s The variables are: %s", bad[1], did_you_mean(bad[1], unique(base)),
      paste(unique(base), collapse = ", ")), call. = FALSE)
  }
  which(names %in% pars | base %in% pars)
}

#' Have the chains converged?
#'
#' For every variable: the share of elements with enough effective draws and
#' the share with a small R-hat. It uses the rank-normalized diagnostics of
#' Vehtari et al. (2021), the same as `posterior::ess_bulk()`,
#' `posterior::ess_tail()` and `posterior::rhat()`. An element passes when its
#' bulk and its tail effective sample size are both at least `ess` and its R-hat
#' is at most `rhat`. Elements that never change, such as fixed ones, are left out.
#'
#' With one chain, R-hat only compares the two halves of that chain. Use
#' `chains = 4` in [cond_gibbs()] to see whether chains that start apart agree.
#'
#' @param fit Draws from [cond_gibbs()] or [cond_fit()].
#' @param ess Smallest effective sample size that passes.
#' @param rhat Largest R-hat that passes.
#' @return A check (see [jaba-tables]) with one row per variable: `check` (its
#'   name), `n` (elements), `ess_ok` and `rhat_ok` (shares), `min_ess`,
#'   `max_rhat` and `passed`. `attr(x, "worst")` holds the five worst elements.
#' @references Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner,
#'   P.-C. (2021). Rank-normalization, folding, and localization: An improved
#'   R-hat for assessing convergence of MCMC. *Bayesian Analysis, 16*(2), 667-718.
#' @export
cond_convergence <- function(fit, ess = 400, rhat = 1.01) {
  if (!inherits(fit, "jaba_cond_gibbs")) stop("jaba: cond_convergence() needs draws from cond_gibbs() or cond_fit()", call. = FALSE)
  if (ncol(fit$draws) == 0) stop("jaba: no variable was stored; give `monitor` in cond_gibbs()", call. = FALSE)
  d <- draws_diagnostics(fit$draws, fit$chain)
  d$variable <- sub("\\[.*$", "", d$par)
  constant <- apply(fit$draws, 2, \(x) all(x == x[1]))
  d <- d[!constant, , drop = FALSE]
  if (nrow(d) == 0) stop("jaba: no stored element ever changed", call. = FALSE)
  d$ess <- pmin(d$ess_bulk, d$ess_tail)
  # 算不出來的診斷（抽樣太少）算不通過
  d$ess_ok <- d$ess >= ess & !is.na(d$ess)
  d$rhat_ok <- d$rhat <= rhat & !is.na(d$rhat)
  rows <- lapply(unique(d$variable), \(v) {
    e <- d[d$variable == v, ]
    data.frame(check = v, n = nrow(e), ess_ok = mean(e$ess_ok), rhat_ok = mean(e$rhat_ok), min_ess = min(e$ess), max_rhat = max(e$rhat),
      passed = all(e$ess_ok & e$rhat_ok))
  })
  # 最差的五個：離門檻最遠的
  bad <- pmax(ess / d$ess, (d$rhat - 1) / max(rhat - 1, 1e-8))
  worst <- utils::head(d[order(-ifelse(is.na(bad), Inf, bad)), c("par", "ess_bulk", "ess_tail", "rhat")], 5)
  row.names(worst) <- NULL
  chains <- fit$n_chains %||% 1L
  note <- c("Worst elements:", format_cond_table(worst),
    if (chains == 1L) "One chain: R-hat compares its two halves. Use chains = 4 to compare chains.")
  out <- as_cond_check(do.call(rbind, rows), note = note,
    title = sprintf("Convergence: %d chain%s, %d draws; effective draws >= %g, R-hat <= %g", chains, if (chains > 1) "s" else "", nrow(fit$draws), ess, rhat))
  attr(out, "worst") <- worst
  out
}
