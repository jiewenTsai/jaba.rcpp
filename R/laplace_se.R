# 有 laplace() 時的標準誤 ----------------------------------------------------------------------
#
# phi 的負 Hessian 與 J = d u_hat / d phi，都在自由尺度上，用中央差分。
# 差分的是梯度：權重、u_hat 與 V 取在那一點，期望目標（含 x_r）的導數就是 L 的梯度，每一點只要解一次 u。
# 有不是逐元素的區塊（Dirichlet、共變數矩陣）時，梯度直接差分 L。
# 每個元素的步長先依期望目標的曲率決定，大約 0.02 個（條件）標準誤，所以標準誤和資料的單位無關。

# 自由尺度上沒有單位的元素（對數、logit）一步最多 0.05；原尺度的元素沒有上限
laplace_step_cap <- function(b, h) {
  n <- block_n_free(b)
  cap <- rep(max(0.05, h), n)
  if (!is.null(b$ordered_tr)) {
    if (!is.finite(b$ordered_tr$lower)) cap[vapply(b$ordered_tr$blocks, `[`, numeric(1), 1L)] <- Inf
  } else if (b$update %in% c("invwishart", "wishart")) {
    at <- which(lower.tri(diag(b$dim), diag = TRUE), arr.ind = TRUE)
    cap[at[, 1] != at[, 2]] <- Inf
  } else if (b$update != "dirichlet" && all(is.infinite(b$support))) {
    cap[] <- Inf
  }
  cap
}

# f(move) 是一組互不相干的元素各走 move 之後的目標函數（每個元素一個值）。回傳步長，讓二階差分落在 4e-4 上下。
# 走到上限（或一百萬億倍）目標仍然不變的元素是 0
laplace_steps <- function(f, start, cap) {
  f0 <- f(numeric(length(start)))
  noise <- 1e3 * .Machine$double.eps * (1 + abs(f0))
  t <- pmin(start, cap)
  last <- pmin(cap, 1e14 * pmax(1, start))
  todo <- rep(TRUE, length(t))
  for (k in 1:40) {
    d <- abs(2 * f0 - f(ifelse(todo, t, 0)) - f(ifelse(todo, -t, 0)))
    good <- is.finite(d) & d > noise & (d >= 4e-6 & d <= 4e-3 | d < 4e-6 & t >= last)
    dead <- is.finite(d) & d <= noise & t >= last
    t[todo & dead] <- 0
    todo <- todo & !good & !dead
    if (!any(todo)) break
    new <- ifelse(!is.finite(d), t / 30, ifelse(d > noise, t * pmin(pmax(sqrt(4e-4 / d), 1e-4), 1e4), 30 * t))
    t[todo] <- pmin(new, last)[todo]
  }
  replace(t, todo, 0)
}

laplace_information <- function(cm, setup, blocks, values_at, v0, free, h = 1e-3) {
  setup$laplace$tol <- 1e-16
  cap <- unlist(lapply(blocks, laplace_step_cap, h = h))[free]
  blocks <- laplace_blocks(lapply(blocks, ecm_filter_block, setup = setup), setup)
  p <- length(v0)
  n_eval <- 0
  at <- function(v) {
    n_eval <<- n_eval + 1
    ecm_objective(cm, setup, values_at(v))
  }
  start <- ifelse(is.finite(cap), h, h * pmax(1, abs(v0)))
  easy <- all(vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1)))
  # 可以一起動的元素：同一個區塊、在各自單位裡的同一個位置
  offset <- 0
  groups <- list()
  if (easy) for (b in blocks) {
    unit <- b$unit %||% seq_len(b$n_elem)
    pos <- rep_len(b$pos %||% 1L, b$n_elem)
    for (q in unique(pos)) {
      e <- which(pos == q & free[offset + seq_len(b$n_elem)])
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(b = b, index = cumsum(free)[offset + e], unit = unit[e])
    }
    offset <- offset + b$n_elem
  }
  # 一組元素各走 move 之後的期望目標
  moved <- function(gr, v, o, move) {
    values <- o$values
    w <- v
    w[gr$index] <- w[gr$index] + move
    values[[gr$b$var]] <- values_at(w)[[gr$b$var]]
    (if (is.null(gr$b$unit)) expected_block_target(cm, setup, gr$b, values, o$weights) else
      expected_unit_target(cm, setup, gr$b, values, o$weights))[gr$unit]
  }
  o0 <- at(v0)
  laplace_use(setup, o0)
  size <- numeric(p)
  if (easy) {
    for (gr in groups) size[gr$index] <- laplace_steps(\(move) moved(gr, v0, o0, move), start[gr$index], cap[gr$index])
  } else {
    for (j in seq_len(p)) size[j] <- laplace_steps(\(move) at(replace(v0, j, v0[j] + move))$value, start[j], cap[j])
  }
  gradient <- function(v, o) {
    g <- numeric(p)
    if (!easy) {
      for (j in which(size > 0)) {
        g[j] <- (at(replace(v, j, v[j] + size[j]))$value - at(replace(v, j, v[j] - size[j]))$value) / (2 * size[j])
      }
      return(g)
    }
    laplace_use(setup, o)
    for (gr in groups) {
      d <- size[gr$index]
      g[gr$index] <- ifelse(d > 0, (moved(gr, v, o, d) - moved(gr, v, o, -d)) / (2 * d), 0)
    }
    g
  }
  u_of <- \(o) unlist(lapply(setup$laplace$vars, \(v) as.numeric(o$values[[v]])))
  H <- matrix(0, p, p)
  J <- matrix(0, setup$laplace$K, p)
  for (i in which(size > 0)) {
    up <- replace(v0, i, v0[i] + size[i])
    down <- replace(v0, i, v0[i] - size[i])
    o_up <- at(up)
    g_up <- gradient(up, o_up)
    o_down <- at(down)
    H[, i] <- (g_up - gradient(down, o_down)) / (2 * size[i])
    J[, i] <- (u_of(o_up) - u_of(o_down)) / (2 * size[i])
  }
  laplace_use(setup, o0)
  # 觀察資訊不到條件資訊（4e-4 / 步長平方）的一億分之一的元素，資料與先驗都沒有說什麼
  flat <- size == 0 | (is.finite(diag(H)) & abs(diag(H)) * size^2 <= 1e-12)
  list(info = -(H + t(H)) / 2, J = J, V = o0$x$V, flat = flat, n_eval = n_eval)
}

# cond_se() 遇到 laplace() 時整個在這裡算。結果留在 fit 裡：summary()、vcov() 與每一條曲線都要用
laplace_se <- function(fit, blocks, method, h) {
  if (method == "xpd") stop("jaba: method = \"xpd\" is not available with laplace()", call. = FALSE)
  key <- list(fit$values, h)
  kept <- fit$setup$laplace$now$se
  if (is.null(kept) || !identical(kept$key, key)) {
    notes <- character()
    out <- withCallingHandlers(laplace_se_compute(fit, blocks, h), warning = \(w) {
      notes <<- union(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    kept <- list(key = key, out = out, notes = notes)
    if (is.environment(fit$setup$laplace$now)) fit$setup$laplace$now$se <- kept
  }
  for (w in kept$notes) warning(w, call. = FALSE)
  kept$out
}

laplace_se_compute <- function(fit, blocks, h) {
  cm <- fit$cm
  setup <- fit$setup
  u_hat <- ecm_pack(blocks, fit$values, ordered_free = TRUE)
  fixed_ok <- unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, block_n_free(b)) else b$free))
  free <- is.finite(u_hat) & fixed_ok
  p <- sum(free)
  nm <- unlist(lapply(blocks, \(b) element_names(b$var, fit$values[[b$var]])), use.names = FALSE)
  x_hat <- unlist(lapply(blocks, \(b) as.numeric(fit$values[[b$var]])), use.names = FALSE)
  V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
  finish <- function(V, se, info, vcov_free, n_eval, cross = NA_real_, V_u = NA_real_) {
    pos <- 0
    se_list <- list()
    for (b in blocks) {
      x <- fit$values[[b$var]]
      x[] <- se[pos + seq_along(x)]
      se_list[[b$var]] <- x
      pos <- pos + length(x)
    }
    out <- structure(list(se = se_list, se_vector = stats::setNames(se, nm), vcov = V, vcov_free = vcov_free,
      estimate = stats::setNames(x_hat, nm), method = "hessian", n_eval = n_eval, info_free = info), class = "jaba_cond_se")
    laplace_join(out, fit, cross, V_u)
  }
  # 節點太疏時目標函數的曲率是格點造成的，不是資料的資訊
  coarse <- isTRUE(fit$grid_check$collapsed) || any(!(fit$grid_check$spacing %||% 0 <= 2))
  if (coarse) {
    warning("jaba: the nodes are too far apart for standard errors (more than 2 posterior sds), so they are NA. ",
      "Fit again with more `n_nodes`", call. = FALSE)
  }
  if (p == 0 || coarse) return(finish(V, rep(NA_real_, length(nm)), matrix(0, 0, 0), matrix(0, 0, 0), 0L))
  v0 <- u_hat[free]
  values_at <- function(v) ecm_unpack(blocks, replace(u_hat, free, v), fit$values, ordered_free = TRUE)
  lap <- laplace_information(cm, setup, blocks, values_at, v0, free, h)
  info <- lap$info
  finite <- is.finite(diag(info)) & rowSums(!is.finite(info[, is.finite(diag(info)), drop = FALSE])) == 0
  if (!all(finite)) {
    warning("jaba: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  ok <- finite & !lap$flat
  vcov_free <- matrix(NA_real_, p, p)
  # 各元素的單位可以差很多：先把對角化成 1 再求反矩陣
  unit <- 1 / sqrt(abs(diag(info)[ok]))
  sub <- info[ok, ok, drop = FALSE] * outer(unit, unit)
  inv <- if (any(ok)) tryCatch(solve(sub), error = function(e) NULL)
  if (!is.null(inv)) {
    if (any(eigen(sub, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
      warning("jaba: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
        call. = FALSE)
    }
    vcov_free[ok, ok] <- inv * outer(unit, unit)
  } else if (any(ok)) {
    warning("jaba: the information matrix is singular; standard errors are NA", call. = FALSE)
  }
  # delta 法：原尺度的 Jacobian（只動 unpack，不算目標函數）
  x_of <- function(v) {
    x <- values_at(v)
    unlist(lapply(blocks, \(b) as.numeric(x[[b$var]])), use.names = FALSE)
  }
  D <- matrix(vapply(seq_len(p), \(i) {
    d <- 1e-6 * max(1, abs(v0[i]))
    (x_of(replace(v0, i, v0[i] + d)) - x_of(replace(v0, i, v0[i] - d))) / (2 * d)
  }, numeric(length(x_hat))), ncol = p)[, ok, drop = FALSE]
  C <- vcov_free[ok, ok, drop = FALSE]
  V[] <- D %*% C %*% t(D)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # 沒有估的元素（固定、在範圍上、目標不依賴的）標準誤是 NA
  se[rowSums(abs(D)) == 0] <- NA
  # u 的共變數是 V 加上參數的不確定性帶來的部分
  spread <- lap$J[, ok, drop = FALSE] %*% C
  finish(V, se, info, vcov_free, lap$n_eval, D %*% t(spread), lap$V + spread %*% t(lap$J[, ok, drop = FALSE]))
}

# u 的估計值與名稱
laplace_estimate <- function(fit) {
  lap <- fit$setup$laplace
  if (is.null(lap)) return(NULL)
  unlist(lapply(unname(lap$vars), \(v) stats::setNames(as.numeric(fit$values[[v]]), element_names(v, fit$values[[v]]))))
}

# 把 u 接在 cond_se() 的結果後面。cross 是 Cov(phi, u)，V 是 Cov(u)，都含 phi 的不確定性
laplace_join <- function(out, fit, cross = NA_real_, V = NA_real_) {
  u <- laplace_estimate(fit)
  if (is.null(u)) return(out)
  p <- length(out$estimate)
  K <- length(u)
  cross <- matrix(cross, p, K)
  V <- matrix(V, K, K)
  out$vcov <- rbind(cbind(out$vcov, cross), cbind(t(cross), V))
  dimnames(out$vcov) <- rep(list(c(names(out$estimate), names(u))), 2)
  out$estimate <- c(out$estimate, u)
  se <- stats::setNames(sqrt(diag(V)), names(u))
  out$se_vector <- c(out$se_vector, se)
  lap <- fit$setup$laplace
  for (v in lap$vars) {
    x <- fit$values[[v]]
    x[] <- se[lap$at[[v]]]
    out$se[[v]] <- x
  }
  out
}

