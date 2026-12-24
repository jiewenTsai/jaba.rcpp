# 標準誤（ECM 解之後的資訊矩陣） --------------------------------------------------------
#
# ECM 給的是點估計（ML 或 MAP）。標準誤用觀察資料目標函數（邊際對數概似，MAP 時加上先驗）
# 在解上的負 Hessian 的反矩陣，和 mirt 的 SE.type = "Oakes"、TAM、lavaan 的觀察資訊相同。
# Gibbs 不需要這個：事後標準差直接由抽樣得到。
#
# 作法：在 ECM 的無界尺度 u（正值取 log、Dirichlet 用 log 比、共變數矩陣用 log-Cholesky，
# 同 ecm_pack()）上算 Hessian，節點固定，再用 delta 法轉回原尺度：
#   Cov(x) = J (−H_u)^{-1} J'，J = dx/du。
# 停在範圍上（u 是 ±Inf）或固定（fix()）的元素不估，標準誤是 NA。
# Hessian 的三種算法（"auto" 依序試）：
#   louis     Louis (1982) 的恆等式：期望完整資料的 Hessian 加上完整資料分數的事後變異
#   gradient  EM 恆等式的梯度再做中央差分（bifactor、共變數矩陣、沒有積分變數）
#   hessian   目標函數的二次差分，約 2p^2 次
# "xpd" 是每個單位分數的外積（Mislevy 1984 的 cross-product），只要 2p 次目標函數，
# 大模型較快，但只適用 ML 且是近似。"sandwich" 是 H^{-1} J H^{-1}，J 是外積（R/estfun.R）。

#' Standard errors after ECM
#'
#' Observed information at the ECM solution: the negative Hessian of the
#' observed-data objective (marginal log-likelihood under `prior = "ml"`, log
#' posterior under `"map"`) on ECM's unconstrained scale, carried to the
#' natural scale by the delta method. The quadrature nodes stay where the fit
#' left them.
#'
#' The methods:
#' * `"auto"` (the default) takes the Hessian from the identity of Louis
#'   (1982). Models outside its reach (a bifactor reduction, covariance
#'   matrices, no integrated variable) use central differences of the EM
#'   gradient. If that is not finite, it uses `"hessian"`.
#' * `"louis"` uses only that identity and stops when it does not apply.
#' * `"hessian"` uses second differences of the objective, about 2p^2
#'   evaluations.
#' * `"xpd"` uses the cross-product of the scores of the units (persons)
#'   instead of the Hessian. It needs `prior = "ml"` and 2p evaluations, and is
#'   less accurate in small samples.
#' * `"sandwich"` is H^-1 J H^-1 with the information H of `"auto"` and
#'   the cross-product J. It stays valid when the likelihood is not quite right
#'   but the estimates are still the ones you want. Under `prior = "map"` H
#'   includes the priors and J has the scores of the data around their mean.
#'
#' Elements fixed by `fix()` or ending on a bound get `NA`. When the quadrature
#' nodes are more than 2 posterior standard deviations apart
#' (`fit$grid_check$spacing`), the curvature comes from the grid and not from
#' the data: all standard errors are `NA`, with a warning. The same holds for a
#' model with `asymmetric_laplace()` data: its log-likelihood has kinks and no
#' usable second derivative. Use the posterior standard deviations of
#' [cond_gibbs()] there; Gibbs output needs none of this.
#'
#' @param fit Output of [cond_ecm()].
#' @param method `"auto"`, `"louis"`, `"hessian"`, `"xpd"` or `"sandwich"`; see
#'   above.
#' @param h Step on the unconstrained scale for `"hessian"` and `"xpd"`.
#' @return A list with `se` (a list shaped like the estimated values),
#'   `vcov` (natural scale, rows and columns named like `a[3]`), `vcov_free`
#'   (unconstrained scale), `estimate`, `method` (what was used, with
#'   `"gradient"` for the differences of the EM gradient), and `n_eval`.
#' @references
#' Louis, T. A. (1982). Finding the observed information matrix when using the
#' EM algorithm. *Journal of the Royal Statistical Society B*, 44(2), 226-233.
#' \doi{10.1111/j.2517-6161.1982.tb01203.x}
#' @export
cond_se <- function(fit, method = c("auto", "louis", "hessian", "xpd", "sandwich"), h = 1e-3) {
  method <- match.arg(method)
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba: cond_se() needs a cond_ecm() fit", call. = FALSE)
  # 壓縮過的 fit 用組型算目標函數（值相同，快很多）。
  # 依總分合併的類裡，每個人的分數向量不同（答對的題目不同），外積要逐人算
  fr <- fit_frame(fit, collapse = !(method == "xpd" && isTRUE(fit$collapse$setup$by_score)))
  cm <- fr$cm
  blocks <- fr$blocks
  if (method == "xpd" && fit$prior != "ml") stop("jaba: method = \"xpd\" needs prior = \"ml\"", call. = FALSE)
  if (method %in% c("xpd", "sandwich")) check_unit_data(fit, sprintf("method = \"%s\"", method))
  p <- fr$p
  # 節點太疏時目標函數的曲率是格點造成的，不是資料的資訊
  coarse <- coarse_grid(fit)
  kinks <- data_kinks(fit)
  if (coarse) {
    warning("jaba: the nodes are too far apart for standard errors (more than 2 posterior sds), so they are NA. ",
      "Fit again with more `n_nodes`", call. = FALSE)
  } else if (kinks && p > 0) {
    warning("jaba: standard errors are NA, because the log-likelihood of asymmetric_laplace() data has kinks and no second ",
      "derivative. Use the posterior standard deviations of cond_gibbs()", call. = FALSE)
  }
  nm <- fr$elements
  if (p == 0 || coarse || kinks) {
    x0 <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
    se <- stats::setNames(rep(NA_real_, length(nm)), nm)
    V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
    return(structure(list(se = shape_elements(blocks, fit$values, se), se_vector = se, vcov = V, vcov_free = matrix(NA_real_, p, p),
      estimate = stats::setNames(x0, nm), method = method, n_eval = 0L, info_free = matrix(NA_real_, p, p)),
      class = "jaba_cond_se"))
  }
  v0 <- fr$v0
  scores <- NULL
  if (method == "xpd") {
    scores <- unit_scores(\(v) unit_loglik_at(cm, fr$setup, fr$at(v)), v0, h)
    # 壓縮過：每列是一個組型，外積乘上人數
    info <- if (is.null(fr$setup$freq)) crossprod(scores) else crossprod(scores, scores * fr$setup$freq)
    n_eval <- 2 * p + 1
    used <- method
  } else {
    H <- frame_hessian(fr, if (method == "sandwich") "auto" else method, h)
    info <- -H$hessian
    n_eval <- H$n_eval
    used <- if (method == "sandwich") method else H$method
  }
  # 目標函數完全不依賴的元素（例如被 mk = 1 遮掉的負荷）：資訊為 0，不可識別，標準誤 NA
  if (any(!is.finite(info))) {
    warning("jaba: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  flat <- apply(abs(info), 1, max, na.rm = TRUE) <= 1e-8 * max(abs(info), na.rm = TRUE) | apply(!is.finite(info), 1, any)
  # lasso 的元素剛好在 mu（軟門檻設成 0）：目標在那裡不可微，沒有標準誤，其他元素把它當成固定的
  for (b in Filter(\(b) b$update == "lasso" && fit$setup$use_prior, blocks)) {
    at_mu <- which(fit$values[[b$var]] == laplace_args(cm, b, fit$values)$mu)
    flat[stats::na.omit(fr$index[[b$var]][at_mu])] <- TRUE
  }
  vcov_free <- matrix(NA_real_, p, p)
  inv <- tryCatch(solve(info[!flat, !flat, drop = FALSE]), error = function(e) NULL)
  if (is.null(inv)) {
    warning("jaba: the information matrix is singular; standard errors are NA", call. = FALSE)
  } else {
    sub_info <- info[!flat, !flat, drop = FALSE]
    if (nrow(sub_info) > 0 && any(eigen((sub_info + t(sub_info)) / 2, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
      warning("jaba: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
        call. = FALSE)
    }
    if (method == "sandwich") {
      scores <- unit_scores(fr$unit_loglik, v0)[, !flat, drop = FALSE]
      n_eval <- n_eval + 2 * p + 1
      # map 的分數加起來不是 0（和先驗的斜率相抵），外積要對平均算
      inv <- inv %*% crossprod(sweep(scores, 2, colMeans(scores))) %*% inv
    }
    vcov_free[!flat, !flat] <- inv
  }
  # delta 法：原尺度的 Jacobian（只動 unpack，不算目標函數）
  x0 <- fr$x(v0)
  Jm <- unname(fr$jacobian(v0))
  # 碰到資訊是 0 的座標的元素沒有標準誤，不能當成那個座標是已知的
  lost <- rowSums(abs(Jm[, flat, drop = FALSE])) > 0
  V <- Jm[, !flat, drop = FALSE] %*% vcov_free[!flat, !flat, drop = FALSE] %*% t(Jm[, !flat, drop = FALSE])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # 沒有估的元素（固定、在範圍上）在原尺度的 Jacobian 也是 0，標準誤設成 NA
  se[lost | rowSums(abs(Jm)) == 0] <- NA
  names(se) <- nm
  V[is.na(se), ] <- NA
  V[, is.na(se)] <- NA
  structure(list(se = shape_elements(blocks, fit$values, se), se_vector = se, vcov = V, vcov_free = vcov_free,
    estimate = stats::setNames(x0, nm), method = used, n_eval = n_eval, info_free = info), class = "jaba_cond_se")
}

# 接成一條向量的元素放回每個變數原來的形狀
shape_elements <- function(blocks, values, x) {
  at <- 0
  out <- list()
  for (b in blocks) {
    v <- values[[b$var]]
    v[] <- x[at + seq_along(v)]
    out[[b$var]] <- v
    at <- at + length(v)
  }
  out
}

# 資料（或潛在變數）的 asymmetric_laplace 有尖點。參數的先驗（lasso）只在 mu 有，另外處理
data_kinks <- function(fit) {
  target <- vapply(fit$cm$ir$decls, `[[`, "", "target")
  has_kinks(fit$cm, which(!target %in% fit$setup$params))
}

coarse_grid <- function(fit) isTRUE(fit$grid_check$collapsed) || any(!(fit$grid_check$spacing %||% 0 <= 2))

# 目標函數在 v0 的 Hessian。auto：Louis、梯度的差分、目標函數的二次差分，用第一個算得出來的
frame_hessian <- function(fr, method = "auto", h = 1e-3) {
  p <- fr$p
  if (method != "hessian") {
    H <- marginal_hessian_louis(fr$marginal(), fr$v0, central = TRUE)
    if (!is.null(H) && (method == "louis" || all(is.finite(H)))) return(list(hessian = H, method = "louis", n_eval = 4 * p + 1))
    if (method == "louis") {
      stop("jaba: method = \"louis\" does not cover this model (a bifactor reduction, a covariance matrix, class probabilities, ",
        "or no integrated variable). Use method = \"auto\"", call. = FALSE)
    }
    H <- marginal_hessian_dense(fr$marginal(), fr$v0)
    if (all(is.finite(H))) return(list(hessian = H, method = "gradient", n_eval = 2 * p))
  }
  v0 <- fr$v0
  f <- fr$objective
  f0 <- f(v0)
  H <- matrix(0, p, p)
  for (i in seq_len(p)) {
    e <- replace(numeric(p), i, h)
    H[i, i] <- (f(v0 + e) - 2 * f0 + f(v0 - e)) / h^2
  }
  for (i in seq_len(p - 1)) for (j in seq_len(p)[-seq_len(i)]) {
    ei <- replace(numeric(p), i, h)
    ej <- replace(numeric(p), j, h)
    H[i, j] <- H[j, i] <- (f(v0 + ei + ej) - f(v0 + ei - ej) - f(v0 - ei + ej) + f(v0 - ei - ej)) / (4 * h^2)
  }
  list(hessian = H, method = "hessian", n_eval = 1 + 2 * p + 2 * p * (p - 1))
}

# 每個單位的對數邊際概似（積分變數的每個單位一個值），給 xpd 用
unit_log_marginal <- function(cm, setup, values) {
  joint <- node_loglik(cm, setup, values)
  # bifactor：同一個人的各組在 g 上不獨立，分數要以人為單位
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, 0, person_only = TRUE))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- sweep(joint, 2, setup$log_prior_nodes, "+")
  }
  row_logsumexp(joint)
}

#' @export
print.jaba_cond_se <- function(x, ...) {
  cat(sprintf("jaba standard errors (%s, %d evaluations)\n", x$method, x$n_eval))
  out <- data.frame(estimate = x$estimate, se = x$se_vector)
  print(utils::head(out, 30), digits = 5)
  if (nrow(out) > 30) cat(sprintf("... %d more\n", nrow(out) - 30))
  invisible(x)
}
