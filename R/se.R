# 標準誤（ECM 解之後的資訊矩陣） --------------------------------------------------------
#
# ECM 給的是點估計（ML 或 MAP）。標準誤用觀察資料目標函數（邊際對數概似，MAP 時加上先驗）
# 在解上的負 Hessian 的反矩陣，和 mirt 的 SE.type = "Oakes"、TAM、lavaan 的觀察資訊相同。
# Gibbs 不需要這個：事後標準差直接由抽樣得到。
#
# 作法：在 ECM 的無界尺度 u（正值取 log、Dirichlet 用 log 比、共變數矩陣用 log-Cholesky，
# 同 ecm_pack()）上以中央差分算 Hessian，再用 delta 法轉回原尺度：
#   Cov(x) = J (−H_u)^{-1} J'，J = dx/du。
# 停在範圍上（u 是 ±Inf）或固定（fix()）的元素不估，標準誤是 NA。
# 差分的步長依每個元素的曲率調整（curve_step()），所以標準誤和資料的單位無關。
# "xpd" 是每個單位分數的外積（Mislevy 1984 的 cross-product），只要 2p 次目標函數，
# 大模型較快，但只適用 ML 且是近似。

#' Standard errors after ECM
#'
#' Observed information at the ECM solution: the negative Hessian of the
#' observed-data objective (marginal log-likelihood under `prior = "ml"`, log
#' posterior under `"map"`), by central differences on ECM's unconstrained
#' scale, carried to the natural scale by the delta method. Elements fixed by
#' `fix()` or ending on a bound get `NA`. So do elements whose estimate runs to
#' infinity (complete separation, an item that everyone passes): the objective has
#' no curvature there that a standard error could be computed from, and a warning
#' names them. Covariates that are collinear also get `NA` and a warning. When the quadrature nodes are more
#' than 2 posterior standard deviations apart (`fit$grid_check$spacing`), the
#' curvature comes from the grid and not from the data: all standard errors are
#' `NA`, with a warning. They are also `NA` for a model with `asymmetric_laplace()`:
#' its density has a kink, so the curvature is not the information. The same holds for `method = "hessian"`
#' when the likelihood has a kink in an integrated variable (`min(theta - b, 1.5)`, `max()`, `abs()`). Covariates that are far from 0 (a calendar
#' year) make the intercept and the slope almost perfectly correlated; the
#' differences are then taken along the eigenvectors of the information. Gibbs output needs none of this: its
#' posterior standard deviations come from the draws.
#'
#' @param fit Output of [cond_ecm()].
#' @param method `"hessian"` (observed information, the default) or `"xpd"`
#'   (cross-product of per-unit scores, ML only).
#' @param h First step of the differences on the unconstrained scale. Where it changes
#'   the objective too little or too much, the step is set to about 2 percent of
#'   the element's conditional standard error, so the unit of the data does not matter.
#' @return A list with `se` (a list shaped like the estimated values),
#'   `vcov` (natural scale, rows and columns named like `a[3]`), `vcov_free`
#'   (unconstrained scale), `estimate`, `method`, and `n_eval`.
#' @export
cond_se <- function(fit, method = c("hessian", "xpd"), h = 1e-3) {
  method <- match.arg(method)
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba: cond_se() needs a cond_ecm() fit", call. = FALSE)
  # 壓縮過的 fit 用組型算目標函數（值相同，快很多）。
  # 依總分合併的類裡，每個人的分數向量不同（答對的題目不同），外積要逐人算
  fr <- fit_frame(fit, collapse = !(method == "xpd" && isTRUE(fit$collapse$setup$by_score)))
  cm <- fr$cm
  setup <- fr$setup
  blocks <- fr$blocks
  if (method == "xpd" && fit$prior != "ml") stop("jaba: method = \"xpd\" needs prior = \"ml\"", call. = FALSE)
  if (method == "xpd" && is.null(setup$latent) && !isTRUE(setup$joint)) {
    stop("jaba: method = \"xpd\" needs a quadrature or enumerated variable (per-unit scores)", call. = FALSE)
  }
  if (method == "xpd" && length(setup$other_decls) > 0) {
    other_vars <- unique(unlist(lapply(cm$ir$decls[setup$other_decls], \(d) unlist(lapply(jaba.ir::ir_dist_args(d), all.vars)))))
    if (any(other_vars %in% setup$params)) {
      stop("jaba: method = \"xpd\" needs every declaration with parameters to belong to units of the integrated variable; use method = \"hessian\"",
        call. = FALSE)
    }
  }
  p <- fr$p
  # 節點太疏時目標函數的曲率是格點造成的，不是資料的資訊
  coarse <- isTRUE(fit$grid_check$collapsed) || any(!(fit$grid_check$spacing %||% 0 <= 2))
  if (coarse) {
    warning("jaba: the nodes are too far apart for standard errors (more than 2 posterior sds), so they are NA. ",
      "Fit again with more `n_nodes`", call. = FALSE)
  }
  # 參數自己的 Laplace 先驗（lasso）不算：停在尖點上的元素另外給 NA，其他的先驗在那裡是直線
  read <- setdiff(setup$active_decls, which(vapply(cm$ir$decls, \(d) d$target %in% setup$params, logical(1))))
  kinks <- reads_ald(cm, read)
  if (kinks) {
    warning("jaba: no standard errors with asymmetric_laplace(): its density has a kink, so the curvature of the objective does not ",
      "give them. Use the posterior sds of cond_gibbs()", call. = FALSE)
  } else if (method == "hessian" && isTRUE(setup$kinks)) {
    # min(theta - b, 1.5)：折點對曲率的貢獻落在節點之間，差分看不到
    how <- kink_names(cm, setup$weighted_decls, setdiff(setup$latent, cm$latent$sum))
    warning("jaba: no standard errors with ", paste0(utils::head(how, 3), "()", collapse = " and "), " of an integrated variable: the likelihood ",
      "has a kink there, and the curvature on the nodes misses it. Use the posterior sds of cond_gibbs()", call. = FALSE)
    kinks <- TRUE
  }
  nm <- fr$elements
  if (p == 0 || coarse || kinks) {
    x0 <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
    se <- stats::setNames(rep(NA_real_, length(nm)), nm)
    se_list <- lapply(blocks, \(b) {
      x <- fit$values[[b$var]]
      x[] <- NA_real_
      x
    })
    names(se_list) <- vapply(blocks, `[[`, "", "var")
    V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
    return(structure(list(se = se_list, se_vector = se, vcov = V, vcov_free = matrix(numeric(0), 0, 0),
      estimate = stats::setNames(x0, nm), method = method, n_eval = 0L, info_free = matrix(numeric(0), 0, 0)),
      class = "jaba_cond_se"))
  }
  n_eval <- 0
  unit <- fr$unit
  v0 <- fr$v0
  # 下面的 t 是離估計值多遠，以每個元素自己的單位計
  f <- function(t) {
    n_eval <<- n_eval + 1
    fr$objective(v0 + unit * t)
  }
  g <- function(t) {
    n_eval <<- n_eval + 1
    unit_log_marginal(cm, setup, fr$at(v0 + unit * t))
  }
  # "xpd" 要每個單位的值，"hessian" 只要總和
  eval_at <- if (method == "xpd") g else f
  total <- \(x) if (length(x) > 1 && !is.null(setup$freq)) sum(x * setup$freq) else sum(x)
  at0 <- eval_at(numeric(p))
  f0 <- total(at0)
  linear <- unlist(lapply(blocks, free_is_linear))[fr$free]
  steps <- lapply(seq_len(p), \(i) curve_step(\(t) {
    e <- replace(numeric(p), i, t)
    list(up = eval_at(e), down = eval_at(-e))
  }, f0, total, h, linear[i], abs(v0[i] / unit[i])))
  size <- vapply(steps, `[[`, numeric(1), "step")
  curv <- vapply(steps, `[[`, numeric(1), "curv")
  # 沒有單位的元素（對數、logit 尺度）之間可以直接比：曲率不到最大的一億分之一當成 0
  flat <- vapply(steps, `[[`, logical(1), "flat") | (!linear & abs(curv) <= 1e-8 * max(0, abs(curv[!linear]), na.rm = TRUE))
  # 擬合時就知道沒有極大點的元素（每個人都答錯的題目）：那裡的曲率不是資訊
  # 次序變數的間距縮到 0 不算：切點本身是有限的
  gaps <- rep(vapply(blocks, \(b) !is.null(b$ordered_tr), logical(1)), vapply(blocks, block_n_free, numeric(1)))[fr$free]
  open <- vapply(steps, `[[`, logical(1), "open")
  away <- fr$names %in% fit$running_away & !gaps & !flat & !open
  use <- which(!flat & !open)
  if (method == "hessian") {
    H <- diag(-curv, p)
    if (length(use) >= 2) {
      # Louis 的公式：對角要和直接差分的一樣，不一樣就全部直接差分
      L <- tryCatch(fr$hessian(v0) * outer(unit, unit), error = function(e) NULL)
      if (!is.null(L) && all(is.finite(L[use, use])) && all(abs(diag(L)[use] + curv[use]) <= 0.01 * abs(curv[use]))) {
        H[use, use] <- L[use, use]
      } else {
        for (a in seq_along(use)) for (b in seq_len(a - 1)) {
          i <- use[a]
          j <- use[b]
          ei <- replace(numeric(p), i, size[i])
          ej <- replace(numeric(p), j, size[j])
          H[i, j] <- H[j, i] <- (f(ei + ej) - f(ei - ej) - f(ej - ei) + f(-ei - ej)) / (4 * size[i] * size[j])
        }
      }
    }
    info <- -H
  } else {
    S <- vapply(seq_len(p), \(i) (steps[[i]]$up - steps[[i]]$down) / (2 * size[i]), numeric(length(at0)))
    S <- matrix(S, ncol = p)
    # 壓縮過：每列是一個組型，外積乘上人數
    info <- if (is.null(setup$freq)) crossprod(S) else crossprod(S, S * setup$freq)
  }
  # 和跑掉的元素綁在一起的（a * (theta - b) 的 a 與 b）也沒有標準誤：把跑掉的當成已知會太小
  if (any(away)) {
    s <- 1 / sqrt(abs(diag(info)))
    R <- abs(info * outer(s, s))[, away, drop = FALSE]
    open <- open | away | (!flat & apply(R > 0.9 & is.finite(R), 1, any))
  }
  if (any(open)) warn_infinite(fr$names[open])
  # 目標函數完全不依賴的元素（例如被 mk = 1 遮掉的負荷）：資訊為 0，不可識別，標準誤 NA
  bad <- apply(!is.finite(info), 1, any) & !flat & !open
  if (any(bad)) {
    warning("jaba: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  flat <- flat | open | bad
  vcov_free <- matrix(NA_real_, p, p)
  keep <- which(!flat)
  if (length(keep) > 0) {
    inv <- invert_info(info[keep, keep, drop = FALSE], if (method == "hessian") \(t, h) {
      e <- numeric(p)
      e[keep] <- t
      (fr$gradient_moving(v0 + unit * e, h) * unit)[keep]
    })
    if (is.null(inv$V)) {
      warning("jaba: the information matrix is singular; standard errors are NA", call. = FALSE)
    } else {
      if (!inv$positive) {
        warning("jaba: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
          call. = FALSE)
      }
      vcov_free[keep, keep] <- inv$V * outer(unit[keep], unit[keep])
      if (any(inv$tied)) {
        who <- unique(fr$names[keep[inv$tied]])
        warning("jaba: no standard error for ", paste(c(utils::head(who, 5), if (length(who) > 5) "..."), collapse = ", "),
          ": the objective does not change when they move together, so the data cannot tell them apart (collinear covariates). ",
          "Leave one out, or use prior = \"map\"", call. = FALSE)
        flat[keep[inv$tied]] <- TRUE
        vcov_free[flat, ] <- NA_real_
        vcov_free[, flat] <- NA_real_
      }
    }
  }
  info <- info / outer(unit, unit)
  # delta 法：原尺度的 Jacobian（只動 unpack，不算目標函數）
  x0 <- fr$x(v0)
  Jm <- unname(fr$jacobian(v0))
  Jm[, flat] <- 0
  V <- Jm[, !flat, drop = FALSE] %*% vcov_free[!flat, !flat, drop = FALSE] %*% t(Jm[, !flat, drop = FALSE])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # 沒有估的元素（固定、在範圍上）在原尺度的 Jacobian 也是 0，標準誤設成 NA
  touched <- rowSums(abs(Jm)) > 0
  se[!touched] <- NA
  # lasso 的元素剛好在 mu（軟門檻設成 0）：目標在那裡不可微，差分會跨過尖點，標準誤沒有意義
  for (b in Filter(\(b) b$update == "lasso", blocks)) {
    if (!fit$setup$use_prior) next
    at_mu <- fit$values[[b$var]] == laplace_args(cm, b, fit$values)$mu
    se[match(block_names(b, length(at_mu))[at_mu], nm)] <- NA
  }
  se_list <- list()
  pos <- 0
  for (b in blocks) {
    n <- length(fit$values[[b$var]])
    s <- se[pos + seq_len(n)]
    x <- fit$values[[b$var]]
    x[] <- s
    se_list[[b$var]] <- x
    pos <- pos + n
  }
  names(se) <- nm
  structure(list(se = se_list, se_vector = se, vcov = V, vcov_free = vcov_free, estimate = stats::setNames(x0, nm),
    method = method, n_eval = n_eval, info_free = info), class = "jaba_cond_se")
}

# 資訊矩陣的反矩陣。先把對角化成 1。沒有中心化的共變數（年份、離 0 很遠的 x）讓截距與斜率的相關很接近 1，
# 差分的誤差就會蓋過最小的特徵值：沿特徵方向再差分一次梯度，那些方向上的曲率才準（whiten()）
invert_info <- function(info, grad = NULL) {
  s <- 1 / sqrt(abs(diag(info)))
  R <- info * outer(s, s)
  ev <- eigen((R + t(R)) / 2, symmetric = TRUE)
  low <- min(ev$values)
  if (!is.null(grad) && low < (if (length(s) <= 60) 1e-3 else 1e-4) && low > -1e-3) {
    basis <- sweep(s * ev$vectors, 2, sqrt(pmax(abs(ev$values), 1e-12)), "/")
    w <- tryCatch(whiten(grad, numeric(length(s)), basis), error = function(e) NULL)
    if (!is.null(w)) {
      # 曲率只剩捨入誤差的方向：資料分不開這幾個元素（完全共線的共變數）
      z <- w$basis / s
      size <- sqrt(colSums(z^2))
      none <- w$sign == 0 | size > 2e5
      if (!any(none) && all(w$sign > 0)) return(list(V = tcrossprod(w$basis), positive = TRUE))
      if (any(none)) {
        # 拿掉最平的那幾個方向，其他元素照原來的特徵分解
        last <- order(ev$values)[seq_len(sum(none))]
        tied <- rowSums(abs(ev$vectors[, last, drop = FALSE]) > 0.05) > 0
        A <- sweep(s * ev$vectors[, -last, drop = FALSE], 2, sqrt(pmax(ev$values[-last], 0)), "/")
        if (all(ev$values[-last] > 1e-8)) return(list(V = tcrossprod(A), positive = TRUE, tied = tied))
      }
    }
  }
  list(V = tryCatch(solve(R), error = function(e) NULL) |> (\(V) if (!is.null(V)) V * outer(s, s))(), positive = low > 0)
}

warn_infinite <- function(who) {
  who <- unique(who)
  warning("jaba: no standard error for ", paste(c(utils::head(who, 5), if (length(who) > 5) "..."), collapse = ", "),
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
  cat(sprintf("jaba standard errors (%s, %d objective evaluations)\n", x$method, x$n_eval))
  out <- data.frame(estimate = x$estimate, se = x$se_vector)
  print(utils::head(out, 30), digits = 5)
  if (nrow(out) > 30) cat(sprintf("... %d more\n", nrow(out) - 30))
  invisible(x)
}
