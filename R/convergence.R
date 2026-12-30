# 收斂診斷：由 posterior 套件算 ----------------------------------------------------------------

# 每個元素一列。draws 是抽樣 × 元素，各鏈一條接一條、一樣長。
# "rank" 依秩常態化（Vehtari et al., 2021）；"classic" 的 ess 是各鏈的相加。
# 比獨立抽樣還好的鏈，posterior 會警告有效樣本數有上限：不是問題，不印
draws_diagnostics <- function(draws, chain = NULL, type = c("rank", "classic")) {
  one <- switch(match.arg(type),
    rank = \(x) c(ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x), rhat = posterior::rhat(x)),
    classic = \(x) c(ess = sum(apply(x, 2, chain_ess)), rhat = posterior::rhat_basic(x)))
  n_chains <- if (is.null(chain)) 1L else length(unique(chain))
  out <- suppressWarnings(lapply(seq_len(ncol(draws)), \(j) one(matrix(draws[, j], ncol = n_chains))))
  data.frame(par = colnames(draws), do.call(rbind, out))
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

# 一條鏈的有效樣本數，不切半
chain_ess <- function(x) suppressWarnings(posterior::ess_basic(x, split = FALSE))
