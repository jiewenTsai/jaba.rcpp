# 自由座標：ECM 的估計值與無界尺度上的一條向量 v 之間的來回。
# cond_se()、ecm_elements()、marginal_frame()、cond_check_ecm() 與分數、檢定都用這裡的函數。
#
# 每個區塊的無界尺度同 ecm_pack(..., ordered_free = TRUE)：正值取 log、機率向量用 log 比、
# 共變異數矩陣用 log-Cholesky、ordered() 用相鄰差的 log。fix() 固定的元素與停在界上的元素
# （無界尺度是 ±Inf）不在 v 裡。

# 區塊清單的自由座標。u、free 可以換掉（marginal_frame() 要把界上的元素移進來）
free_space <- function(blocks, values, u = NULL, free = NULL) {
  u <- as.numeric(u %||% ecm_pack(blocks, values, ordered_free = TRUE))
  n <- vapply(blocks, block_n_free, numeric(1))
  offset <- cumsum(c(0, n))[seq_along(n)]
  kept <- as.logical(unlist(lapply(seq_along(blocks), \(k) if (length(blocks[[k]]$free) == n[k]) blocks[[k]]$free else rep(TRUE, n[k]))))
  free <- free %||% (is.finite(u) & kept)
  full <- function(v) {
    u[free] <- v
    u
  }
  at <- cumsum(free)
  list(blocks = blocks, u = u, n = n, offset = offset, kept = kept, free = free, p = sum(free), full = full,
    values_at = function(v) ecm_unpack(blocks, full(v), values, ordered_free = TRUE),
    free_of = function(vals) as.numeric(ecm_pack(blocks, vals, ordered_free = TRUE))[free],
    # 每個變數的自由座標在 v 裡的位置（不在 v 裡的是 NA）
    index = stats::setNames(lapply(seq_along(blocks), \(k) {
      e <- offset[k] + seq_len(n[k])
      ifelse(free[e], at[e], NA_integer_)
    }), vapply(blocks, `[[`, "", "var")))
}

# 自由座標的名稱：一個元素一個座標時就是元素的名稱（和 coef() 相同），
# 機率向量是 alr(p)[k]，共變異數矩陣是 chol(S)[k]
coordinate_names <- function(blocks) {
  as.character(unlist(lapply(blocks, \(b) {
    n <- block_n_free(b)
    if (b$update == "dirichlet") return(sprintf("alr(%s)[%d]", b$var, seq_len(n)))
    if (b$update %in% c("wishart", "invwishart")) return(sprintf("chol(%s)[%d]", b$var, seq_len(n)))
    block_names(b, n)
  })))
}

# ECM 的結果在自由座標上的樣子，給標準誤、分數、檢定用。節點固定在擬合結束時的位置。
#
#   cm, setup, blocks  目標函數用的模型、求積設定與參數區塊。shown 再加整個固定的變數。collapse = TRUE 時是合併過的人
#                      （值相同，快很多）
#   values             估計值
#   v0, p              估計值的自由座標與它的長度
#   free               每個座標（含固定的、在界上的）是不是在 v 裡
#   names              v 的名稱；elements 是 x(v) 的名稱，和 coef() 相同
#   index              list，每個變數的座標在 v 裡的位置
#   unit               每個座標自己的單位（有範圍的是 1）
#   at(v)              v 變成 values；back(values) 反過來
#   x(v)               原尺度的估計值接成一條向量
#   jacobian(v)        dx/dv，elements × names
#   objective(v)       ECM 的目標函數：ml 是對數邊際概似，map 再加先驗（原尺度，不含 Jacobian）
#   unit_loglik(v)     每個人（積分變數的每個單位）的對數邊際概似；沒有積分變數時是每一列觀測值。
#                      不受 collapse 影響
#   rest(v)            objective(v) 減掉 sum(unit_loglik(v))：先驗與不屬於任何人的資料
#   gradient_moving(v) 同 gradient(v)，但適應式的節點跟著 v 重放，離估計值遠時用
#   gradient(v)        objective 的梯度；hessian(v) 是 Hessian（可以時用 Louis 的恆等式）
#   louis(v)、dense(v)  hessian(v) 的兩種算法，給 cond_se() 分開用。Louis 不適用時是 NULL
# follow = TRUE 時節點一律跟著參數重放（settled_curves()）
#   point(v)           有 laplace() 的向量 u 時才有：目標函數、梯度、u 的眾數與共變數（laplace_points()）
fit_frame <- function(fit, collapse = TRUE, follow = FALSE) {
  if (!inherits(fit, "jaba_cond_ecm") || inherits(fit, "jaba_cond_cml")) {
    stop("jaba: this needs a cond_ecm() fit (not conditional ML)", call. = FALSE)
  }
  small <- isTRUE(collapse) && !is.null(fit$collapse)
  cm <- if (small) fit$collapse$cm else fit$cm
  setup <- if (small) fit$collapse$setup else fit$setup
  # 每次從空的暫存開始：擬合留下的那一份會被前一次呼叫改掉，同樣的擬合、同樣的呼叫要給同樣的數字（到最後一位）
  fresh <- function(setup) {
    if (is.null(setup$stack_cache)) return(setup)
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$values
    setup
  }
  setup <- fresh(setup)
  fit$setup <- fresh(fit$setup)
  # 最後一個階段還在動：曲率要在放好的節點上算
  if (lagging(setup, fit)) setup <- place_nodes(cm, setup, fit$values)
  blocks <- (if (small) fit$collapse$plan else fit$plan)[setup$params]
  # 整個固定的變數沒有座標，只出現在 elements 與 x()
  shown <- c(blocks, held_blocks(cm))
  s <- free_space(blocks, fit$values)
  v0 <- s$u[s$free]
  names <- coordinate_names(fit$plan[setup$params])[s$free]
  elements <- as.character(unlist(lapply(c(fit$plan[setup$params], held_blocks(cm)), \(b) block_names(b, length(fit$values[[b$var]])))))
  if (!is.null(setup$laplace)) {
    setup$laplace$tol <- 1e-16
    setup$laplace$now <- new.env(parent = emptyenv())
  }
  x <- function(v) {
    vals <- s$values_at(v)
    as.numeric(unlist(lapply(shown, \(b) vals[[b$var]]), use.names = FALSE))
  }
  # 標準差幾乎是 0 的積分變數：節點跟著參數重放，差分才量得到（tiny_prior()）
  small_sd <- is.null(setup$laplace) && (follow || tiny_prior(cm, setup, fit$values))
  settle <- \(cm, setup, vals) if (small_sd) place_nodes(cm, setup, vals) else setup
  objective <- function(v) {
    vals <- s$values_at(v)
    ecm_objective(cm, settle(cm, setup, vals), vals)$value
  }
  # full：每個人各自一列；FALSE 時用壓縮過的（每個組型一列）
  whole <- NULL
  unit_loglik <- function(v, full = TRUE) {
    no_laplace(fit$cm, "the log-likelihood of every person")
    vals <- s$values_at(v)
    if (!full || !small) return(unit_loglik_at(cm, settle(cm, setup, vals), vals))
    if (is.null(whole)) whole <<- if (lagging(fit$setup, fit)) place_nodes(fit$cm, fit$setup, fit$values) else fit$setup
    unit_loglik_at(fit$cm, settle(fit$cm, whole, vals), vals)
  }
  # 節點跟著參數重放。壓縮過的是每個組型一列
  unit_moving <- function(v) {
    vals <- s$values_at(v)
    unit_loglik_at(cm, if (nodes_move(setup)) place_nodes(cm, setup, vals) else setup, vals)
  }
  # 梯度用 EM 的恆等式。這部分要先整理區塊，用到才做
  m <- m_moving <- NULL
  frame <- function(at) marginal_frame(cm, at, with_units(blocks, setup$unit), fit$values, with_jacobian = FALSE, free = s$free)
  still <- function() {
    if (is.null(m)) m <<- frame(replace(setup, "adaptive", FALSE))
    m
  }
  # 節點跟著參數重放的梯度。截距與斜率互相抵消的方向上（離 0 很遠的共變數），走不到一個標準誤，積分變數就離開原來的節點了
  moving <- function() {
    if (!nodes_move(setup)) return(still())
    if (is.null(m_moving)) m_moving <<- frame(setup)
    m_moving
  }
  marginal <- if (small_sd) moving else still
  # 沒有範圍的參數，差分在自己的單位上做（R/scale.R）
  unit <- as.numeric(unlist(lapply(blocks, \(b) rep_len(setup$unit[[b$var]] %||% 1, block_n_free(b)))))[s$free]
  raw <- \(H) if (!is.null(H)) H / outer(unit, unit)
  if (!is.null(setup$laplace)) {
    point <- laplace_points(cm, setup, blocks, s, unit)
    grad <- function(v = v0, h = 1e-4, at = marginal) stats::setNames(point(v, h)$g, names)
    louis <- function(v = v0) NULL
    dense <- function(v = v0) {
      G <- vapply(seq_len(s$p), \(i) {
        e <- replace(numeric(s$p), i, 1e-3 * unit[i])
        (point(v + e)$g - point(v - e)$g) / (2e-3 * unit[i])
      }, numeric(s$p))
      matrix((G + t(G)) / 2, s$p)
    }
  } else {
    point <- NULL
    # 差分在每個座標自己的單位上做（marginal() 的座標是 v / unit），結果換回 v 的尺度
    grad <- function(v = v0, h = 1e-4, at = marginal) stats::setNames(at()$grad(v / unit, h) / unit, names)
    # Louis 的公式在放好的節點上就是準的，節點不必跟著動
    louis <- function(v = v0) raw(marginal_hessian_louis(still(), v / unit, central = TRUE))
    dense <- function(v = v0) raw(marginal_hessian_dense(marginal(), v / unit))
  }
  list(cm = cm, setup = setup, blocks = blocks, shown = shown, values = fit$values, v0 = v0, p = s$p, free = s$free, names = names,
    elements = elements, index = s$index, unit = unit, at = s$values_at, back = s$free_of, x = x,
    jacobian = function(v = v0, h = 1e-6) {
      J <- vapply(seq_len(s$p), \(i) {
        d <- h * max(unit[i], abs(v[i]))
        e <- replace(numeric(s$p), i, d)
        (x(v + e) - x(v - e)) / (2 * d)
      }, numeric(length(elements)))
      matrix(J, length(elements), s$p, dimnames = list(elements, names))
    },
    objective = objective, unit_loglik = unit_loglik, unit_moving = unit_moving, rest = function(v) objective(v) - sum(unit_loglik(v)),
    point = point,
    gradient = function(v = v0, h = 1e-4) if (s$p == 0) numeric(0) else grad(v, h),
    gradient_moving = function(v = v0, h = 1e-4) if (s$p == 0) numeric(0) else grad(v, h, moving),
    louis = function(v = v0) if (s$p > 0) louis(v),
    dense = function(v = v0) if (s$p > 0) dense(v),
    hessian = function(v = v0) {
      if (s$p == 0) return(matrix(numeric(0), 0, 0))
      H <- louis(v) %||% dense(v)
      dimnames(H) <- list(names, names)
      H
    })
}

nodes_move <- function(setup) isTRUE(setup$adaptive) && !is.null(setup$node_array)

# 最後一個階段還在動：節點不在估計值上
lagging <- function(setup, fit) nodes_move(setup) && isTRUE(fit$grid_lag > 1e-4)

# 積分變數的先驗標準差小到幾乎是 0（u ~ normal(mu, su) 的 su）：每個人的節點擠在 mu 旁邊，mu 走一點點就離開了，
# 節點固定的差分量不到 mu 的曲率。這時節點要跟著參數重放。
# multi_normal() 也一樣：共變數矩陣幾乎是奇異的（截距與斜率的相關是 1 或 -1，或一個變異數幾乎是 0）時，節點擠在一條線上
tiny_prior <- function(cm, setup, values, by = 1e-2) {
  if (!nodes_move(setup) || !isTRUE(setup$prior_varies)) return(FALSE)
  any(vapply(setup$parts, \(p) {
    if (p$discrete) return(FALSE)
    k <- p$block$prior_decl
    if (length(p$cols) > 1) return(nearly_singular(cm, p, values))
    if (!p$block$update %in% c("normal", "mh")) return(FALSE)
    if (!any(all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])$mean) %in% setup$params)) return(FALSE)
    size <- setup$param_size[[p$var]] %||% param_sizes(cm)$size[[p$var]]
    isTRUE(min(decl_args(cm, k, values)$sd) < by * stats::median(size))
  }, logical(1)))
}

# 積分變數的 multi_normal() 先驗在 values 上幾乎是奇異的
narrow_latent <- function(cm, setup, values) {
  nodes_move(setup) && any(vapply(setup$parts, \(p) !p$discrete && length(p$cols) > 1 && nearly_singular(cm, p, values), logical(1)))
}

# setup$parts 的一項 p（multi_normal() 的變數）：有一個維度給定其他維度之後，變異數剩不到 by 倍，
# 或標準差不到這個維度典型大小（R/scale.R）的 by_size 倍
nearly_singular <- function(cm, p, values, by = 0.02, by_size = 0.01) {
  k <- p$block$prior_decl
  if (!cm$ir$decls[[k]]$dist %in% "dmnorm") return(FALSE)
  if (!any(all.vars(cm$ir$decls[[k]]$rhs) %in% cm$est_vars)) return(FALSE)
  prec <- tryCatch(mvn_prior(cm, k, values)$prec, error = function(e) NULL)
  if (is.null(prec)) return(TRUE)
  size <- param_sizes(cm)$size[[p$var]][as.vector(p$unit_elems)]
  size <- apply(matrix(size, ncol = length(p$cols)), 2, stats::median, na.rm = TRUE)
  !all(vapply(unique(prec), \(P) {
    # fix() 固定的維度在精確度矩陣裡是 0
    free <- diag(P) != 0
    P <- P[free, free, drop = FALSE]
    if (any(1 / sqrt(diag(P)) < by_size * size[free], na.rm = TRUE)) return(FALSE)
    if (length(P) <= 1) return(TRUE)
    S <- tryCatch(solve(P), error = function(e) NULL)
    !is.null(S) && all(is.finite(S)) && min(1 / (diag(S) * diag(P))) > by
  }, logical(1)))
}

# 每個單位的對數概似，用 setup 現在的節點（離擬合點遠時先 place_nodes()）。沒有積分變數時一列觀測值是一個單位（和 nobs() 相同）
# fix(as_data = TRUE)：每個固定的元素另算一個單位，排在最後（held = FALSE 時不要）。分數加起來才是整個概似的分數
unit_loglik_at <- function(cm, setup, values, held = TRUE) {
  rows <- \(ks) as.numeric(unlist(lapply(ks, \(i) decl_loglik(cm, i, values))))
  latent <- !is.null(setup$latent) || isTRUE(setup$joint)
  own <- if (latent) as.numeric(unit_log_marginal(cm, setup, values)) else rows(user_data_decls(cm))
  c(own, if (held) rows(held_copies(cm)))
}

# 壓縮過的模型：unit_loglik_at() 每個值代表幾個單位
unit_freq <- function(setup, n) if (!is.null(setup$freq)) c(setup$freq, rep(1, n - length(setup$freq)))

# 在離擬合點很遠的 values 上算之前：適應式的節點重新放在 values 的位置（從 values 裡的潛在變數出發找眾數），
# 並丟掉 setup 裡跟著舊的值存下來的中間結果。固定格點只做後者
place_nodes <- function(cm, setup, values) {
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  if (!isTRUE(setup$adaptive) || is.null(setup$grid_z)) return(setup)
  adapt <- if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  setup <- adapt(cm, setup, values)
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  setup
}

# ---- 後驗抽樣值放回模型 -----------------------------------------------------------

# 抽樣值的欄對到 cm$values 的位置：每個變數一個 list(column, element)。
# 有標籤的模型兩種名稱都認得：a[item01] 與 a[1]
draw_index <- function(cm, names) {
  out <- list()
  for (v in cm$est_vars) {
    n <- length(cm$values[[v]])
    e <- match(names, elem_names(v, n, cm))
    if (all(is.na(e))) e <- match(names, elem_names(v, n))
    if (any(!is.na(e))) out[[v]] <- list(column = which(!is.na(e)), element = e[!is.na(e)])
  }
  out
}

# 第 i 次抽樣放回 cm$values。draws 是 cond_gibbs() 的結果或有欄名的矩陣。
# 沒有抽到的變數維持 cm$values，fix() 的元素維持固定值。跑很多次時先算好 index = draw_index(cm, colnames(draws))
values_from_draw <- function(cm, draws, i = 1, index = NULL) {
  if (inherits(draws, "jaba_cond_gibbs")) draws <- draws$draws
  if (!is.matrix(draws)) draws <- as.matrix(draws)
  index <- index %||% draw_index(cm, colnames(draws))
  if (length(index) == 0) {
    stop(sprintf("jaba: no column of the draws is a variable of the model (%s)", paste(utils::head(cm$est_vars, 5), collapse = ", ")),
      call. = FALSE)
  }
  values <- cm$values
  for (v in names(index)) values[[v]][index[[v]]$element] <- draws[i, index[[v]]$column]
  enforce_fixed(cm, values)
}
