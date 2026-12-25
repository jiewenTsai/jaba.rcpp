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
#   cm, setup, blocks  目標函數用的模型、求積設定與參數區塊。collapse = TRUE 時是合併過的人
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
#   gradient(v)        objective 的梯度；hessian(v) 是 Hessian（可以時用 Louis 的恆等式）
#   louis(v)、dense(v)  hessian(v) 的兩種算法，給 cond_se() 分開用。Louis 不適用時是 NULL
#   point(v)           有 laplace() 的向量 u 時才有：目標函數、梯度、u 的眾數與共變數（laplace_points()）
fit_frame <- function(fit, collapse = TRUE) {
  if (!inherits(fit, "jaba_cond_ecm") || inherits(fit, "jaba_cond_cml")) {
    stop("jaba: this needs a cond_ecm() fit (not conditional ML)", call. = FALSE)
  }
  small <- isTRUE(collapse) && !is.null(fit$collapse)
  cm <- if (small) fit$collapse$cm else fit$cm
  setup <- if (small) fit$collapse$setup else fit$setup
  blocks <- (if (small) fit$collapse$plan else fit$plan)[setup$params]
  s <- free_space(blocks, fit$values)
  v0 <- s$u[s$free]
  names <- coordinate_names(fit$plan[setup$params])[s$free]
  elements <- as.character(unlist(lapply(fit$plan[setup$params], \(b) block_names(b, length(fit$values[[b$var]])))))
  if (!is.null(setup$laplace)) {
    setup$laplace$tol <- 1e-16
    setup$laplace$now <- new.env(parent = emptyenv())
  }
  x <- function(v) {
    vals <- s$values_at(v)
    as.numeric(unlist(lapply(blocks, \(b) vals[[b$var]]), use.names = FALSE))
  }
  objective <- function(v) ecm_objective(cm, setup, s$values_at(v))$value
  unit_loglik <- function(v) {
    no_laplace(fit$cm, "the log-likelihood of every person")
    unit_loglik_at(fit$cm, fit$setup, s$values_at(v))
  }
  # 梯度用 EM 的恆等式。這部分要先整理區塊，用到才做
  m <- NULL
  marginal <- function() {
    if (is.null(m)) {
      fixed_nodes <- setup
      fixed_nodes$adaptive <- FALSE
      m <<- marginal_frame(cm, fixed_nodes, with_units(blocks, setup$unit), fit$values, with_jacobian = FALSE, free = s$free)
    }
    m
  }
  # 沒有範圍的參數，差分在自己的單位上做（R/scale.R）
  unit <- as.numeric(unlist(lapply(blocks, \(b) rep_len(setup$unit[[b$var]] %||% 1, block_n_free(b)))))[s$free]
  raw <- \(H) if (!is.null(H)) H / outer(unit, unit)
  if (!is.null(setup$laplace)) {
    point <- laplace_points(cm, setup, blocks, s, unit)
    grad <- function(v = v0, h = 1e-4) stats::setNames(point(v, h)$g, names)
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
    grad <- function(v = v0, h = 1e-4) stats::setNames(marginal()$grad(v / unit, h) / unit, names)
    louis <- function(v = v0) raw(marginal_hessian_louis(marginal(), v / unit, central = TRUE))
    dense <- function(v = v0) raw(marginal_hessian_dense(marginal(), v / unit))
  }
  list(cm = cm, setup = setup, blocks = blocks, values = fit$values, v0 = v0, p = s$p, free = s$free, names = names,
    elements = elements, index = s$index, unit = unit, at = s$values_at, back = s$free_of, x = x,
    jacobian = function(v = v0, h = 1e-6) {
      J <- vapply(seq_len(s$p), \(i) {
        d <- h * max(unit[i], abs(v[i]))
        e <- replace(numeric(s$p), i, d)
        (x(v + e) - x(v - e)) / (2 * d)
      }, numeric(length(elements)))
      matrix(J, length(elements), s$p, dimnames = list(elements, names))
    },
    objective = objective, unit_loglik = unit_loglik, rest = function(v) objective(v) - sum(unit_loglik(v)),
    point = point,
    gradient = function(v = v0, h = 1e-4) if (s$p == 0) numeric(0) else grad(v, h),
    louis = function(v = v0) if (s$p > 0) louis(v),
    dense = function(v = v0) if (s$p > 0) dense(v),
    hessian = function(v = v0) {
      if (s$p == 0) return(matrix(numeric(0), 0, 0))
      H <- louis(v) %||% dense(v)
      dimnames(H) <- list(names, names)
      H
    })
}

# 每個單位的對數概似，用 setup 現在的節點（離擬合點遠時先 place_nodes()）。沒有積分變數時一列觀測值是一個單位（和 nobs() 相同）
unit_loglik_at <- function(cm, setup, values) {
  if (!is.null(setup$latent) || isTRUE(setup$joint)) return(as.numeric(unit_log_marginal(cm, setup, values)))
  k <- which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && !d$target %in% cm$est_vars, logical(1)))
  as.numeric(unlist(lapply(k, \(i) decl_loglik(cm, i, values))))
}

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
