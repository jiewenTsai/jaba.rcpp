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
# 差分的步長依每個元素的曲率調整（curve_step()），所以標準誤和資料的單位無關。直接差分的對角
# 也用來核對前兩種算法：差超過 1% 就換下一種。
# "xpd" 是每個單位分數的外積（Mislevy 1984 的 cross-product），只要 2p 次目標函數，
# 大模型較快，但只適用 ML 且是近似。"sandwich" 是 H^{-1} J H^{-1}，J 是外積（R/estfun.R）。

#' Standard errors after ECM
#'
#' Observed information at the ECM solution: the negative Hessian of the
#' observed-data objective (marginal log-likelihood under `prior = "ml"`, log
#' posterior under `"map"`) on ECM's unconstrained scale, carried to the
#' natural scale by the delta method. The quadrature nodes are those of the
#' estimate.
#'
#' The methods:
#' * `"auto"` (the default) takes the Hessian from the identity of Louis
#'   (1982). Models outside its reach (a bifactor reduction, covariance
#'   matrices, no integrated variable) use central differences of the EM
#'   gradient. If that is not finite, or does not agree with a direct
#'   difference of the objective, it uses `"hessian"`.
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
#' Elements fixed by `fix()` or ending on a bound get `NA`. So do elements whose
#' estimate runs to infinity (complete separation, an item that everyone
#' passes): the objective has no curvature there that a standard error could be
#' computed from, and a warning names them. Elements tied to such an element (`a` and `b` in
#' `a * (theta - b)`) also get `NA` and a warning.
#'
#' An estimate can lie exactly on a bend of a parameter: with a slope `pmin(a, 1)` the data ask for
#' `a > 1` and the prior pulls `a` back to 1. The objective has a different slope on each side and no
#' second derivative, so the element gets `NA` with a warning, and the other standard errors take it
#' as known. The posterior standard deviation of [cond_gibbs()] has no such problem. This is tested with
#' values of the objective, for every parameter inside a function that can bend: `pmin()`, `ifelse()`,
#' `sqrt((a - 1)^2)`, or a function of your own, with the functions that it calls. An element that ends on a flat
#' piece (`pmax(s, 20)` with `s` at 15) has no effect on the likelihood: with `prior = "ml"` it gets `NA`, and
#' under `"map"` the standard error is that of its prior.
#'
#' The standard deviation of a random effect can end so close to 0 that the objective is almost flat from the
#' estimate down to 0. It then gets `NA`, and the warning says so.
#'
#' The covariance matrix of random effects (`multi_normal(mu, cov = Phi)`) can end singular: a variance is 0, or a
#' correlation is 1 or -1. The fit says so. The standard errors then hold for the matrix as it is, without the direction in
#' which it is 0, and those of the other parameters are not affected. A variance that is itself almost 0 gets `NA`, with
#' the reason.
#'
#' Elements that the data (and, under `prior = "map"`, the priors) do not identify get `NA`:
#' collinear covariates, a Rasch model where the mean of `theta` and all difficulties are free,
#' two factors without a rule for their rotation. One warning names them. The other elements keep their
#' standard errors, and all methods and all calls give the same elements.
#'
#' When the quadrature
#' nodes are more than 2 posterior standard deviations apart
#' (`fit$grid_check$spacing`), the curvature comes from the grid and not from
#' the data: all standard errors are `NA`, with a warning. The same holds for a
#' model with `asymmetric_laplace()` or `double_exponential()` data, and for a likelihood with a kink in an
#' integrated variable (`min(theta - b, 1.5)`, `max()`, `abs()`): the log-likelihood has no
#' usable second derivative. Only `"xpd"` gives numbers for the second kind. Use the
#' posterior standard deviations of [cond_gibbs()] there; Gibbs output needs none of this.
#'
#' The differences are taken in units of each parameter that come from the data and the
#' model, so the unit of a response or a covariate does not matter. Covariates that are far
#' from 0 (a calendar year) make the intercept and the slope almost perfectly correlated;
#' the differences are then taken along the eigenvectors of the information, with the nodes
#' placed again for each of them.
#'
#' A vector marked `laplace()` (the weights of a smooth curve) comes after the parameters.
#' Its covariance contains the uncertainty of the other parameters, the SD of the curve
#' included. With such a vector the methods are `"auto"` (differences of the EM gradient,
#' with the vector integrated out at each point) and `"hessian"`.
#'
#' @param fit Output of [cond_ecm()].
#' @param method `"auto"`, `"louis"`, `"hessian"`, `"xpd"` or `"sandwich"`; see
#'   above.
#' @param h First step of the differences on the unconstrained scale. Where it changes
#'   the objective too little or too much, the step is set to about 2 percent of
#'   the element's conditional standard error, so the unit of the data does not matter.
#' @return A list with `se` (a list shaped like the estimated values),
#'   `vcov` (natural scale, rows and columns named like `a[3]`), `vcov_free`
#'   (unconstrained scale), `estimate`, `method` (what was used, with
#'   `"gradient"` for the differences of the EM gradient), `n_eval`, and `on_bend` (the names
#'   of the elements left out because they lie on a bend or a flat piece).
#' @references
#' Louis, T. A. (1982). Finding the observed information matrix when using the
#' EM algorithm. *Journal of the Royal Statistical Society B*, 44(2), 226-233.
#' \doi{10.1111/j.2517-6161.1982.tb01203.x}
#' @export
cond_se <- function(fit, method = c("auto", "louis", "hessian", "xpd", "sandwich"), h = 1e-3) {
  method <- match.arg(method)
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba: cond_se() needs a cond_ecm() fit", call. = FALSE)
  if (is.null(fit$setup$laplace)) return(cond_se_impl(fit, method, h))
  if (!method %in% c("auto", "hessian")) {
    stop(sprintf("jaba: method = \"%s\" is not available with laplace(). Use \"auto\" or \"hessian\"", method), call. = FALSE)
  }
  # smooth_curve()、summary() 與 vcov() 都要用，算一次就留著
  laplace_keep(fit, list(fit$values, method, h), \() cond_se_impl(fit, method, h))
}

cond_se_impl <- function(fit, method, h) {
  # 壓縮過的 fit 用組型算目標函數（值相同，快很多）。
  # 依總分合併的類裡，每個人的分數向量不同（答對的題目不同），外積要逐人算
  collapse <- !(method == "xpd" && isTRUE(fit$collapse$setup$by_score))
  fr <- fit_frame(fit, collapse = collapse)
  cm <- fr$cm
  blocks <- fr$blocks
  if (method == "xpd" && fit$prior != "ml") stop("jaba: method = \"xpd\" needs prior = \"ml\"", call. = FALSE)
  if (method %in% c("xpd", "sandwich")) check_unit_data(fit, sprintf("method = \"%s\"", method), held = TRUE)
  p <- fr$p
  # 節點太疏時目標函數的曲率是格點造成的，不是資料的資訊
  coarse <- coarse_grid(fit)
  # 折點對曲率的貢獻落在節點之間，差分看不到。min(theta - b, 1.5) 這種折點，"xpd" 只用分數，還可以
  kinks <- data_kinks(fit) || (method != "xpd" && fit_has_kinks(fit))
  if (coarse) {
    warning("jaba: the nodes are too far apart for standard errors (more than 2 posterior sds), so they are NA. ",
      "Fit again with more `n_nodes`", call. = FALSE)
  } else if (kinks && p > 0) {
    how <- if (data_kinks(fit)) paste(ald_name(fit), "data") else
      paste0(paste0(utils::head(kink_names(cm, fr$setup$weighted_decls, setdiff(fr$setup$latent, cm$latent$sum)), 3), "()", collapse = " and "),
        " of an integrated variable")
    warning("jaba: standard errors are NA, because the log-likelihood with ", how, " has kinks and no second ",
      "derivative. Use the posterior standard deviations of cond_gibbs()", call. = FALSE)
  }
  nm <- fr$elements
  if (p == 0 || coarse || kinks) {
    x0 <- unlist(lapply(fr$shown, \(b) fit$values[[b$var]]), use.names = FALSE)
    se <- stats::setNames(rep(NA_real_, length(nm)), nm)
    V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
    return(laplace_join(structure(list(se = shape_elements(fr$shown, fit$values, se), se_vector = se, vcov = V, vcov_free = matrix(NA_real_, p, p),
      estimate = stats::setNames(x0, nm), method = method, n_eval = 0L, info_free = matrix(NA_real_, p, p)),
      class = "jaba_cond_se"), fit))
  }
  v0 <- fr$v0
  # lasso 的元素剛好在 mu（軟門檻設成 0）：目標在那裡不可微，沒有標準誤，其他元素把它當成固定的
  kink <- rep(FALSE, p)
  for (b in Filter(\(b) b$update == "lasso" && fit$setup$use_prior, blocks)) {
    at_mu <- which(fit$values[[b$var]] == laplace_args(cm, b, fit$values)$mu)
    kink[stats::na.omit(fr$index[[b$var]][at_mu])] <- TRUE
  }
  # "xpd" 要每個單位的值，有 laplace() 時順便拿那一點的梯度與 u，其他只要總和
  settled <- settled_curves(fit, fr, method, h, collapse, \(fr) if (method == "xpd") \(v) fr$unit_loglik(v, full = FALSE) else fr$point %||% fr$objective, kink)
  fr <- settled$fr
  curves <- settled$curves
  # 估計值在參數的折點上（pmin(a, 1) 的 a 剛好是 1）：同樣沒有二階導數（R/crease.R）
  creased <- frame_creases(fit, fr, curves)
  warn_crease(fr$names, creased)
  kink <- kink | nzchar(creased)
  curves <- leave_out(curves, nzchar(creased))
  n_eval <- curves$n_eval
  if (method == "xpd") {
    scores <- vapply(curves$steps, \(s) (s$up - s$down) / (2 * s$step), numeric(curves$n))
    scores <- matrix(scores, ncol = p)
    # 壓縮過：每列是一個組型，外積乘上人數
    info <- if (is.null(fr$setup$freq)) crossprod(scores) else crossprod(scores, scores * unit_freq(fr$setup, nrow(scores)))
    used <- method
  } else if (method == "auto" && !is.null(curves$at$g)) {
    info <- -laplace_hessian(curves)
    used <- "gradient"
  } else {
    H <- frame_hessian(fr, if (method == "sandwich") "auto" else method, curves, settled$louis)
    info <- -H$hessian
    n_eval <- n_eval + H$n_eval
    used <- if (method == "sandwich") method else H$method
  }
  # 擬合時就知道沒有極大點的元素（每個人都答錯的題目）：那裡的曲率不是資訊。
  # 次序變數的間距縮到 0 不算：切點本身是有限的
  gaps <- rep(vapply(blocks, \(b) !is.null(b$ordered_tr), logical(1)), vapply(blocks, block_n_free, numeric(1)))[fr$free]
  # 共變數矩陣是奇異的：往 0 走的那個對角當成已知的（擬合時已經說過），其他元素還有標準誤
  edge <- fr$names %in% fit$singular_cov
  curves <- leave_out(curves, edge)
  open <- curves$open
  away <- fr$names %in% fit$running_away & !gaps & !curves$flat & !open
  # 和跑掉的元素綁在一起的（a * (theta - b) 的 a 與 b）也沒有標準誤：把跑掉的當成已知會太小
  if (any(away)) {
    s <- 1 / sqrt(abs(diag(info)))
    R <- abs(info * outer(s, s))[, away, drop = FALSE]
    open <- open | away | (!curves$flat & apply(R > 0.9 & is.finite(R), 1, any))
  }
  # 標準差的另一種寫法（s1 * u1[g]）：差分量不到曲率，也是往 0 走
  say <- open | (curves$flat & fr$names %in% fit$at_zero)
  if (any(say)) warn_infinite(fr$names[say], near_zero(fr, say))
  # 目標函數完全不依賴的元素（例如被 mk = 1 遮掉的負荷）：資訊為 0，不可識別，標準誤 NA
  flat <- curves$flat | open | kink
  bad <- !flat
  bad[bad] <- apply(!is.finite(info[!flat, !flat, drop = FALSE]), 1, any)
  if (any(bad)) {
    warning("jaba: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  flat <- flat | bad
  vcov_free <- matrix(NA_real_, p, p)
  keep <- which(!flat)
  if (length(keep) > 0) {
    grad <- \(t, h) fr$gradient_moving(replace(v0, keep, v0[keep] + t), h)[keep]
    free <- free_directions(fit, fr, info[keep, keep, drop = FALSE], keep, grad,
      if (method %in% c("auto", "louis", "sandwich")) NULL else \() -frame_hessian(fr, "auto", curves)$hessian[keep, keep, drop = FALSE])
    n_eval <- n_eval + free$n_eval
    inv <- invert_info(info[keep, keep, drop = FALSE], if (method != "xpd") grad, free$rest)
    if (is.null(inv$V)) {
      warning("jaba: the information matrix is singular; standard errors are NA", call. = FALSE)
    } else {
      if (!inv$positive) {
        warning("jaba: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
          call. = FALSE)
      }
      vcov_free[keep, keep] <- inv$V
    }
    if (method == "sandwich" && !is.null(inv$V)) {
      scores <- unit_scores(fr$unit_loglik, v0, curves$size / 10)[, keep, drop = FALSE]
      n_eval <- n_eval + 2 * p + 1
      # map 的分數加起來不是 0（和先驗的斜率相抵），外積要對平均算
      vcov_free[keep, keep] <- inv$V %*% crossprod(sweep(scores, 2, colMeans(scores))) %*% inv$V
    }
    if (any(free$tied)) {
      flat[keep[free$tied]] <- TRUE
      vcov_free[flat, ] <- NA_real_
      vcov_free[, flat] <- NA_real_
    }
    tied <- keep[free$tied]
    warn_not_identified(whole_names(fr$names, tied), fit$prior, all(fr$names[tied] %in% fit$running_together))
  }
  # delta 法：原尺度的 Jacobian（只動 unpack，不算目標函數）
  x0 <- fr$x(v0)
  Jm <- unname(fr$jacobian(v0))
  # 碰到資訊是 0 的座標的元素沒有標準誤，不能當成那個座標是已知的
  # （共變數矩陣奇異時，往 0 走的對角平方後比元素本身小很多，就不算碰到）
  touch <- abs(Jm) > ifelse(outer(rep(TRUE, length(x0)), edge), 0.01 * abs(x0), 0)
  lost <- rowSums(touch[, flat, drop = FALSE]) > 0
  V <- Jm[, !flat, drop = FALSE] %*% vcov_free[!flat, !flat, drop = FALSE] %*% t(Jm[, !flat, drop = FALSE])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # 只因為往 0 走的那個對角而沒有標準誤的元素（幾乎是 0 的變異數）：說明原因
  gone <- lost & rowSums(touch[, flat & !edge, drop = FALSE]) == 0
  if (any(gone)) {
    warning("jaba: no standard error for ", paste(nm[gone], collapse = ", "), ": the covariance matrix is singular at the estimate, and the ",
      "part of it that goes to 0 is a large part of this value", call. = FALSE)
  }
  # 沒有估的元素（固定、在範圍上）在原尺度的 Jacobian 也是 0，標準誤設成 NA
  se[lost | rowSums(abs(Jm)) == 0] <- NA
  names(se) <- nm
  V[is.na(se), ] <- NA
  V[, is.na(se)] <- NA
  if (isTRUE(abs(fit$grid_gap %||% 0) > 5e-3) && !isTRUE(fit$bad_grid)) warn_grid_se(fit, method, h, se)
  out <- structure(list(se = shape_elements(fr$shown, fit$values, se), se_vector = se, vcov = V, vcov_free = vcov_free,
    estimate = stats::setNames(x0, nm), method = used, n_eval = n_eval, info_free = info, on_bend = fr$names[nzchar(creased)]), class = "jaba_cond_se")
  if (is.null(fr$point)) return(out)
  # u 的共變數是 V 加上參數的不確定性帶來的部分
  J <- laplace_slope(curves)[, !flat, drop = FALSE]
  spread <- J %*% vcov_free[!flat, !flat, drop = FALSE]
  cross <- Jm[, !flat, drop = FALSE] %*% t(spread)
  cross[is.na(se), ] <- NA
  laplace_join(out, fit, cross, curves$at$V + spread %*% t(J))
}

# 目標函數在比較密的格點上變了一點：曲率可能差更多（ML 平坦的方向），在那個格點上再算一次標準誤來比
warn_grid_se <- function(fit, method, h, se) {
  n <- fit$grid_check$finer
  if (is.null(n) || is.null(fit$setup$grid_z)) return(invisible())
  finer <- fit
  finer$collapse <- NULL
  other <- tryCatch({
    s <- keep_seed(ecm_setup(fit$cm, fit$plan, fit$prior, n, fit$adaptive))
    s$adaptive <- isTRUE(fit$adaptive)
    s$unit <- fit$setup$unit
    finer$setup <- place_nodes(fit$cm, s, fit$values)
    finer$grid_gap <- 0
    suppressWarnings(cond_se(finer, method = method, h = h))$se_vector
  }, error = function(e) NULL)
  if (is.null(other)) return(invisible())
  off <- abs(log(se / other))
  off[!is.finite(off)] <- 0
  off[is.na(other) != is.na(se)] <- Inf
  bad <- order(-off)[seq_len(sum(off > 0.1))]
  if (length(bad) == 0) return(invisible())
  warn_as("jaba_coarse_grid", sprintf(paste0("the grid is too coarse for the standard errors of %s: %.3g, and %.3g with %s nodes. ",
    "Fit again with n_nodes = %s"), paste(c(utils::head(names(se)[bad], 5), if (length(bad) > 5) "..."), collapse = ", "), se[bad[1]],
    other[bad[1]], paste(n, collapse = " x "), if (length(n) == 1) n else sprintf("c(%s)", paste(sprintf("%s = %d", names(n), as.integer(n)),
      collapse = ", "))))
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
  reads_ald(fit$cm, setdiff(fit$setup$active_decls, which(vapply(fit$cm$ir$decls, \(d) d$target %in% fit$setup$params, logical(1)))))
}

# 訊息裡用使用者在資料的宣告寫的名稱：double_exponential() 和 asymmetric_laplace() 是同一個密度
ald_name <- function(fit) {
  target <- vapply(Filter(\(k) reads_ald(fit$cm, k), fit$setup$active_decls), \(k) fit$cm$ir$decls[[k]]$target, character(1))
  own <- Filter(\(s) is.call(s) && identical(s[[1]], as.name("~")) && any(setdiff(target, fit$setup$params) %in% all.vars(s[[2]])),
    as.list(fit$cm$source$model$expr))
  if (any(vapply(own, \(s) "asymmetric_laplace" %in% all.names(s), logical(1))) || length(own) == 0) "asymmetric_laplace()" else "double_exponential()"
}

# 再加上積分變數上的折點：min(theta - b, 1.5)、max()、abs()
fit_has_kinks <- function(fit) isTRUE(fit$setup$kinks) || data_kinks(fit)

coarse_grid <- function(fit) isTRUE(fit$grid_check$collapsed) || any(!(fit$grid_check$spacing %||% 0 <= 2))

# 每個自由座標在 v0 附近的步長與曲率（curve_step()）。eval_at(v) 回傳目標函數，或每個單位的值。skip 的座標不算。
# 步長從 h 個參數自己的單位（fr$unit）開始找，回傳的都在 v 的尺度上
frame_curves <- function(fr, h = 1e-3, eval_at = fr$objective, skip = rep(FALSE, fr$p)) {
  p <- fr$p
  v0 <- fr$v0
  unit <- fr$unit
  n_eval <- 1
  collapsed <- !is.null(fr$setup$freq)
  total <- \(x) if (is.list(x)) x$value else if (length(x) > 1 && collapsed) sum(x * unit_freq(fr$setup, length(x))) else sum(x)
  at0 <- eval_at(v0)
  linear <- unlist(lapply(fr$blocks, free_is_linear))[fr$free]
  steps <- lapply(seq_len(p), \(i) {
    if (skip[i]) return(list(up = at0, down = at0, step = h * unit[i], curv = 0, flat = TRUE, open = FALSE))
    s <- curve_step(\(t) {
      n_eval <<- n_eval + 2
      e <- replace(numeric(p), i, t * unit[i])
      list(up = eval_at(v0 + e), down = eval_at(v0 - e))
    }, total(at0), total, h, linear[i], abs(v0[i] / unit[i]))
    s$step <- s$step * unit[i]
    s$curv <- s$curv / unit[i]^2
    s
  })
  curv <- vapply(steps, `[[`, numeric(1), "curv")
  # 沒有單位的元素（對數、logit 尺度）之間可以直接比：曲率不到最大的一億分之一當成 0
  flat <- vapply(steps, `[[`, logical(1), "flat") | (!linear & abs(curv) <= 1e-8 * max(0, abs(curv[!linear]), na.rm = TRUE))
  list(at = if (is.list(at0)) at0, steps = steps, size = vapply(steps, `[[`, numeric(1), "step"), curv = curv, flat = flat,
    open = vapply(steps, `[[`, logical(1), "open"), n = length(at0), n_eval = n_eval)
}

# 停在折點上的座標（out）當成已知的，不看它的差分
leave_out <- function(curves, out) {
  curves$curv[out] <- 0
  curves$flat[out] <- TRUE
  curves$open[out] <- FALSE
  curves
}

# Hessian 的對角和直接差分的曲率差不到 1%
hessian_agrees <- function(H, curves) {
  use <- which(!curves$flat & !curves$open)
  all(is.finite(H[use, use])) && all(abs(diag(H)[use] + curves$curv[use]) <= 0.01 * abs(curves$curv[use]))
}

# 目標函數的差分（frame_curves()）和放節點的方式合得來的 fr。給定其他積分變數後是常態的變數只有 3 個節點
# （R/latent_exact.R）：積分在放節點的地方是精確的，Louis 的公式也是，節點不動、參數走遠一點就不是了。
# 標準差很小的隨機斜率，對數尺度上的標準誤很大，步長一定遠：差分和 Louis 不合時，節點跟著參數重放再差分一次
settled_curves <- function(fit, fr, method, h = 1e-3, collapse = TRUE, eval_of = \(fr) fr$objective, skip = rep(FALSE, fr$p)) {
  curves <- frame_curves(fr, h, eval_of(fr), skip = skip)
  louis <- NULL
  if (length(fr$setup$exact_vars) > 0 && nodes_move(fr$setup) && is.null(fr$setup$laplace)) {
    if (method %in% c("auto", "louis", "sandwich")) louis <- fr$louis()
    if (any(curves$open) || method == "hessian" || (!is.null(louis) && !hessian_agrees(louis, curves))) {
      fr <- fit_frame(fit, collapse = collapse, follow = TRUE)
      n <- curves$n_eval
      curves <- frame_curves(fr, h, eval_of(fr), skip = skip)
      curves$n_eval <- curves$n_eval + n
    }
  }
  list(fr = fr, curves = curves, louis = louis)
}

# 目標函數在 v0 的 Hessian。auto：Louis、梯度的差分、目標函數的二次差分，用第一個和直接差分的對角合的。
# 平的與跑到無窮遠的座標（curves$flat、curves$open）不看
frame_hessian <- function(fr, method = "auto", curves = frame_curves(fr), louis = NULL) {
  p <- fr$p
  use <- which(!curves$flat & !curves$open)
  agrees <- \(H) hessian_agrees(H, curves)
  if (method != "hessian") {
    H <- louis %||% fr$louis()
    if (is.null(H) && method == "louis") {
      stop("jaba: method = \"louis\" does not cover this model (a bifactor reduction, a covariance matrix, class probabilities, ",
        "or no integrated variable). Use method = \"auto\"", call. = FALSE)
    }
    if (!is.null(H) && agrees(H)) return(list(hessian = H, method = "louis", n_eval = 4 * p + 1))
    if (method == "louis") {
      stop("jaba: method = \"louis\" does not agree with a direct difference of the objective at this fit. Use method = \"auto\"",
        call. = FALSE)
    }
    H <- fr$dense()
    if (agrees(H)) return(list(hessian = H, method = "gradient", n_eval = 2 * p))
  }
  v0 <- fr$v0
  f <- fr$objective
  size <- curves$size
  H <- diag(-curves$curv, p)
  for (a in seq_along(use)) for (b in seq_len(a - 1)) {
    i <- use[a]
    j <- use[b]
    ei <- replace(numeric(p), i, size[i])
    ej <- replace(numeric(p), j, size[j])
    H[i, j] <- H[j, i] <- (f(v0 + ei + ej) - f(v0 + ei - ej) - f(v0 - ei + ej) + f(v0 - ei - ej)) / (4 * size[i] * size[j])
  }
  list(hessian = H, method = "hessian", n_eval = 2 * length(use) * max(length(use) - 1, 0))
}

# 參數怎麼一起動，目標函數都不變的方向（Rasch 模型裡能力的平均與所有難度一起加上 c，完全共線的共變數）。
# 每一種方法都用同一個判斷，才不會一種給 NA、另一種給很大的數：
# 1. 候選的方向是 information()（method = "auto" 的資訊，先化成對角是 1）特徵值小的那幾個。
# 2. 節點跟著參數重放，沿這些方向再差分一次梯度（whiten()）。曲率只剩捨入誤差的就是平的。
# 3. ML 時，真的平的方向上每個人的概似都不變；可以識別的方向上，每個人分數的平方和差不多等於曲率。
#    曲率大於 0、每個人的分數卻都是 0，那個曲率是格點造成的（沒有轉軸的二因素模型）。
# 回傳 tied（在平的方向裡的元素）與 rest（其餘方向的正交基底，座標是「條件標準誤」的倍數；沒有平的方向時是 NULL）
free_directions <- function(fit, fr, info, keep, grad, information = NULL) {
  p <- ncol(info)
  out <- list(tied = logical(p), rest = NULL, n_eval = 0)
  split <- function(A) {
    s <- 1 / sqrt(abs(diag(A)))
    R <- A * outer(s, s)
    list(s = s, ev = eigen((R + t(R)) / 2, symmetric = TRUE))
  }
  ml <- identical(fit$prior, "ml")
  limit <- if (ml) 0.02 else if (p <= 60) 1e-3 else 1e-4
  e <- split(info)
  if (!all(is.finite(e$s)) || min(e$ev$values) >= limit) return(out)
  if (!is.null(information)) {
    A <- information()
    if (all(is.finite(A)) && all(diag(A) > 0)) e <- split(A)
  }
  near <- which(e$ev$values < limit)
  # 很負的特徵值：不是極大點，不是平的
  near <- near[e$ev$values[near] > -1e-3]
  if (length(near) == 0) return(out)
  basis <- sweep(e$s * e$ev$vectors, 2, sqrt(pmax(abs(e$ev$values), 1e-12)), "/")
  w <- tryCatch(whiten(grad, numeric(p), basis, flat = near), error = function(err) NULL)
  if (is.null(w)) return(out)
  B <- w$basis[, near, drop = FALSE]
  none <- w$sign[near] == 0 | sqrt(colSums((B / e$s)^2)) > 2e5
  F <- B[, none, drop = FALSE]
  left <- which(!none)
  if (ml && length(left) > 0) {
    G <- direction_scores(fit, fr, keep, B[, left, drop = FALSE])
    if (!is.null(G)) {
      out$n_eval <- 2 * length(left)
      g <- eigen(G, symmetric = TRUE)
      F <- cbind(F, B[, left, drop = FALSE] %*% g$vectors[, g$values < 0.01, drop = FALSE])
    }
  }
  if (ncol(F) == 0) return(out)
  Z <- F / e$s
  Q <- qr.Q(qr(sweep(Z, 2, sqrt(colSums(Z^2)), "/")), complete = TRUE)
  on <- sqrt(rowSums(Q[, seq_len(ncol(F)), drop = FALSE]^2))
  out$tied <- on > 0.02 * max(on)
  out$rest <- Q[, -seq_len(ncol(F)), drop = FALSE]
  out
}

# 每個人的對數概似沿幾個方向的斜率，外積加總。人數不夠多（不到參數的五倍）或資料不分人時是 NULL
direction_scores <- function(fit, fr, keep, B, h = 0.01) {
  if (!is.null(fit$setup$laplace) || inherits(tryCatch(check_unit_data(fit, "", held = TRUE), error = identity), "error")) return(NULL)
  # 依總分合併的類只有平均，要逐人算
  if (!is.null(fr$setup$freq) && isTRUE(fr$setup$by_score)) fr <- fit_frame(fit, collapse = FALSE)
  at <- \(d) fr$unit_moving(replace(fr$v0, keep, fr$v0[keep] + d))
  S <- tryCatch(apply(B, 2, \(d) {
    # 對數尺度上一步最多 0.05，走太遠就不是斜率了
    t <- min(h, 0.05 / max(abs(d / fr$unit[keep])))
    (at(t * d) - at(-t * d)) / (2 * t)
  }), error = function(e) NULL)
  if (is.null(S) || !all(is.finite(S))) return(NULL)
  # fix(as_data = TRUE) 的固定值排在最後，各算一個單位
  freq <- unit_freq(fr$setup, nrow(S)) %||% rep(1, nrow(S))
  if (sum(freq) < 5 * fr$p) return(NULL)
  crossprod(S, S * freq)
}

# 資訊矩陣的反矩陣。先把對角化成 1。沒有中心化的共變數（年份、離 0 很遠的 x）讓截距與斜率的相關很接近 1，
# 差分的誤差就會蓋過最小的特徵值：沿特徵方向再差分一次梯度，那些方向上的曲率才準（whiten()）。
# rest：只看這幾個方向，其餘的是平的（free_directions()）
invert_info <- function(info, grad = NULL, rest = NULL) {
  s <- 1 / sqrt(abs(diag(info)))
  W <- rest %||% diag(length(s))
  R <- crossprod(W, (info * outer(s, s)) %*% W)
  if (ncol(R) == 0) return(list(V = matrix(0, length(s), length(s)), positive = TRUE))
  ev <- eigen((R + t(R)) / 2, symmetric = TRUE)
  low <- min(ev$values)
  if (!is.null(grad) && low < (if (length(s) <= 60) 1e-3 else 1e-4) && low > -1e-3) {
    basis <- sweep(s * (W %*% ev$vectors), 2, sqrt(pmax(abs(ev$values), 1e-12)), "/")
    w <- tryCatch(whiten(grad, numeric(length(s)), basis), error = function(e) NULL)
    if (!is.null(w) && all(w$sign > 0)) return(list(V = tcrossprod(w$basis), positive = TRUE))
  }
  V <- tryCatch(solve(R), error = function(e) NULL)
  list(V = if (!is.null(V)) (W %*% V %*% t(W)) * outer(s, s), positive = low > 0)
}

# 一個變數的每個元素都在裡面時只寫變數的名稱
whole_names <- function(names, at) {
  v <- coordinate_vars(names)
  all_in <- vapply(split(seq_along(names) %in% at, v), all, logical(1))
  unique(ifelse(all_in[v[at]], v[at], names[at]))
}

warn_not_identified <- function(who, prior, together = FALSE) {
  if (length(who) == 0) return(invisible())
  some <- paste(c(utils::head(who, 5), if (length(who) > 5) "..."), collapse = ", ")
  if (together) {
    warn_as("jaba_not_identified", "no standard error for ", some, ": they go to infinity together (complete separation, or a group in ",
      "which everyone gives the same answer). Use ", if (identical(prior, "ml")) "prior = \"map\"" else "a tighter prior")
    return(invisible())
  }
  warn_as("jaba_not_identified", "the data do not identify ", some,
    ": the objective stays the same when they move together (collinear covariates, or a free mean or SD that the other parameters ",
    "can take over). They have no standard error (NA). Leave one out, set it to a known value with fix(), or ",
    if (identical(prior, "ml")) "use prior = \"map\"" else "give it a prior that is not flat")
}

# how 是 frame_creases() 的結果
warn_crease <- function(names, how, what = "no standard error for ", rest = paste0("The other standard errors take it as known. ",
                        "Use the posterior standard deviations of cond_gibbs()")) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  if (any(how == "bend")) {
    warn_as("jaba_crease", what, some(names[how == "bend"]),
      ": the estimate lies on or next to a bend of the model (pmin(), pmax(), abs(), ifelse()), where the objective has a different slope on each side. ",
      rest)
  }
  if (any(how == "flat")) {
    warn_as("jaba_crease", what, some(names[how == "flat"]),
      ": the objective does not change when the value moves, because a function such as pmax() or ifelse() is flat there. ", rest)
  }
}

# 沒有標準誤的正參數（標準差）裡，往 0 走時目標函數幾乎不變的
near_zero <- function(fr, open) {
  positive <- as.logical(unlist(lapply(fr$blocks, \(b) rep_len(identical(as.numeric(b$support), c(0, Inf)), block_n_free(b)))))[fr$free]
  value <- \(v) tryCatch(suppressWarnings(ecm_objective(fr$cm, place_nodes(fr$cm, fr$setup, fr$at(v)), fr$at(v))$value), error = function(e) NA_real_)
  out <- logical(fr$p)
  for (i in which(open & positive)) {
    f <- vapply(c(0, -3), \(t) value(replace(fr$v0, i, fr$v0[i] + t)), numeric(1))
    out[i] <- isTRUE(abs(f[2] - f[1]) < 0.5)
  }
  out[open]
}

warn_infinite <- function(who, zero = logical(length(who))) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  low <- unique(who[zero])
  who <- unique(who[!zero])
  if (length(low) > 0) {
    warning("jaba: no standard error for ", some(low), ": the objective is almost flat from the estimate down to 0, so the data cannot tell the ",
      "value from 0. Compare with the model without it, or use prior = \"map\" with a prior that is 0 at 0", call. = FALSE)
  }
  if (length(who) == 0) return(invisible())
  warning("jaba: no standard error for ", some(who),
    ": the objective is not curved like that of a finite estimate. The estimate probably goes to infinity ",
    "(complete separation, or an item that everyone passes). Use prior = \"map\"", call. = FALSE)
}

# 一個元素的差分步長：讓目標函數的二階差分落在 4e-4 上下，也就是走 0.02 個（條件）標準誤。先試 t，不合適才換。
# 對數與 logit 尺度（linear = FALSE）沒有單位，最多走 0.05；原尺度的元素可以一直放大。
# flat：怎麼走都不變。open：換過步長之後，走兩倍遠時二階差分不是四倍。有限的估計值在 0.02 個標準誤以內
# 一定是拋物線，所以這是估計值跑到無窮遠（完全分離），那裡的曲率不能當成資訊
curve_step <- function(pair, f0, total, t, linear, size) {
  aim <- 4e-4
  noise <- 1e3 * .Machine$double.eps * (1 + abs(f0))
  cap <- if (linear) 1e12 * max(1, size) else max(0.05, t)
  second <- \(p) 2 * f0 - total(p$up) - total(p$down)
  out <- function(p, t, flat = FALSE, open = FALSE) {
    list(up = p$up, down = p$down, step = t, curv = if (flat || open) 0 else second(p) / t^2, flat = flat, open = open)
  }
  lo <- 0
  hi <- Inf
  first <- t
  for (k in 1:60) {
    p <- pair(t)
    d <- abs(second(p))
    ok <- is.finite(d)
    if (ok && d > noise && (d >= aim / 100 && d <= 10 * aim || d < aim && t >= cap)) {
      if (t == first) return(out(p, t))
      far <- abs(second(pair(2 * t))) / d
      return(out(p, t, open = !isTRUE(far > 1.5 && far < 8)))
    }
    if (ok && d <= aim) lo <- t else hi <- t
    if (lo >= cap) return(out(p, t, flat = TRUE))
    if (hi < 1.01 * lo) break
    new <- if (!ok) t / 30 else if (d > noise) t * sqrt(aim / d) else 30 * t
    if (new <= lo || new >= hi) new <- if (lo > 0) sqrt(lo * hi) else t / 30
    t <- min(new, cap)
  }
  out(p, t, open = TRUE)
}

# 無界尺度上的元素是不是原尺度（有單位）：沒有範圍的元素、次序變數的第一個、共變數矩陣 Cholesky 因子的非對角
free_is_linear <- function(b) {
  n <- block_n_free(b)
  if (!is.null(b$ordered_tr)) {
    out <- logical(n)
    if (!is.finite(b$ordered_tr$lower)) out[vapply(b$ordered_tr$blocks, `[`, numeric(1), 1L)] <- TRUE
    return(out)
  }
  if (b$update == "dirichlet") return(logical(n))
  if (b$update %in% c("invwishart", "wishart")) {
    at <- which(lower.tri(diag(b$dim), diag = TRUE), arr.ind = TRUE)
    return(at[, 1] != at[, 2])
  }
  rep_len(sup_open(b$support), n)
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
  print(as_cond_table(data.frame(par = names(x$se_vector), estimate = unname(x$estimate), se = unname(x$se_vector))), ...)
  invisible(x)
}
