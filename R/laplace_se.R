# 有 laplace() 時 cond_se() 另外需要的部分 --------------------------------------------------------
#
# u 積掉之後，phi 的標準誤和其他模型走同一條路：自由座標（fit_frame()）、步長（frame_curves()，在每個參數自己的
# 單位上）、反矩陣（invert_info()）。這裡只給每一點的目標函數、梯度與 u，以及最後把 u 接上去。
# 梯度：權重、u_hat 與 V 取在那一點，期望目標（含補上的項）的導數就是 L 的梯度，每一點只要解一次 u。
# 不是逐元素的區塊（Dirichlet、共變數矩陣、多變量常態）沒有這樣的式子，那幾個元素的梯度是 L 的差分。

# 回傳函數 v -> list(value, u, V, g, h)。V = Cov(u | phi)，h 是期望目標的二次差分（每個元素單獨動）
laplace_points <- function(cm, setup, blocks, space, unit) {
  blocks <- laplace_blocks(lapply(blocks, ecm_filter_block, setup = setup), setup)
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  # 可以一起動的元素：同一個區塊、在各自單位裡的同一個位置
  groups <- list()
  for (b in blocks[easy]) {
    of <- b$unit %||% seq_len(b$n_elem)
    pos <- rep_len(b$pos %||% 1L, b$n_elem)
    at <- space$index[[b$var]]
    for (q in unique(pos)) {
      e <- which(pos == q & !is.na(at))
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(b = b, index = at[e], unit = of[e])
    }
  }
  # 一組元素各走 move 之後的期望目標
  moved <- function(gr, v, o, move) {
    v[gr$index] <- v[gr$index] + move
    values <- o$values
    values[[gr$b$var]] <- space$values_at(v)[[gr$b$var]]
    (if (is.null(gr$b$unit)) expected_block_target(cm, setup, gr$b, values, cm_weights(o)) else
      expected_unit_target(cm, setup, gr$b, values, cm_weights(o)))[gr$unit]
  }
  value_at <- \(v) ecm_objective(cm, setup, space$values_at(v))$value
  function(v, h = 1e-4, curvature = FALSE) {
    o <- ecm_objective(cm, setup, space$values_at(v))
    out <- list(value = o$value, u = unlist(lapply(setup$laplace$vars, \(w) as.numeric(o$values[[w]]))), V = o$x$V)
    out$g <- out$h <- rep(NA_real_, length(v))
    if (is.finite(o$value)) {
      laplace_use(setup, o)
      for (gr in groups) {
        d <- h * unit[gr$index]
        up <- moved(gr, v, o, d)
        down <- moved(gr, v, o, -d)
        out$g[gr$index] <- (up - down) / (2 * d)
        if (curvature) out$h[gr$index] <- (up - 2 * moved(gr, v, o, 0) + down) / d^2
      }
      # 其他區塊差分 L。u 的標準差剛好是 0 時，它先驗平均裡的參數（u ~ normal(m * z, s) 的 m）沒有期望目標可以算，也差分 L
      lost <- which(!is.finite(out$g) | curvature & !is.finite(out$h))
      for (i in union(setdiff(seq_along(v), unlist(lapply(groups, `[[`, "index"))), lost)) {
        e <- replace(numeric(length(v)), i, h * unit[i])
        out$g[i] <- (value_at(v + e) - value_at(v - e)) / (2 * e[i])
        # 步長大一點，二次差分才準
        if (curvature) out$h[i] <- (value_at(v + 10 * e) - 2 * o$value + value_at(v - 10 * e)) / (10 * e[i])^2
      }
    }
    out
  }
}

# frame_curves() 走過的每一對點上，梯度的差分是 Hessian，u 的差分是 du / dphi
laplace_diff <- function(curves, what) {
  D <- vapply(curves$steps, \(s) (s$up[[what]] - s$down[[what]]) / (2 * s$step), numeric(length(curves$at[[what]])))
  matrix(D, ncol = length(curves$steps))
}

laplace_hessian <- function(curves) {
  H <- laplace_diff(curves, "g")
  (H + t(H)) / 2
}

laplace_slope <- function(curves) laplace_diff(curves, "u")

# 結果與警告留在 fit 裡。key 不同（換了估計值、方法、步長）就重算
laplace_keep <- function(fit, key, compute) {
  now <- fit$setup$laplace$now
  kept <- now$se
  if (is.null(kept) || !identical(kept$key, key)) {
    notes <- list()
    out <- withCallingHandlers(compute(), warning = \(w) {
      notes <<- c(notes, list(w))
      invokeRestart("muffleWarning")
    })
    kept <- list(key = key, out = out, notes = notes)
    if (is.environment(now)) now$se <- kept
  }
  for (w in kept$notes) warning(w)
  kept$out
}

# u 的估計值與名稱
laplace_estimate <- function(fit) {
  lap <- fit$setup$laplace
  if (is.null(lap)) return(NULL)
  unlist(lapply(unname(lap$vars), \(v) stats::setNames(as.numeric(fit$values[[v]]), elem_names(v, length(fit$values[[v]]), fit$cm))))
}

# 把 u 接在 cond_se() 的結果後面。cross 是 Cov(phi, u)，V 是 Cov(u)，都含 phi 的不確定性。沒有 u 時不變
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

# ---- 停下來的點是不是 L 的極大點 -----------------------------------------------------
#
# ecm_leave_saddle() 用。只看印出來的目標函數 L 本身的差分，不用 CM 步的式子：那些式子少了一項時，
# 它們自己的梯度是 0，看不出來。先沿幾個方向差分（每個方向兩次求值）。在每個元素的條件標準誤為單位的座標上，
# 梯度的平方和是 rho，牛頓一步最多能增加 rho / (2 lambda)，lambda 是資訊矩陣（對角是 1）最小的特徵值。
# rho 不到 1e-7 時，lambda 要小於 5e-5 才可能增加 0.001，就不再往下算；大部分的擬合停在這裡。
# 其他的算整個梯度與 Hessian，走法和沒有 laplace() 的模型一樣。settled：不必再走，只說哪些標準差是 0。
laplace_downhill <- function(fit, enough = 1e-7) {
  if (fit_has_kinks(fit)) return(NULL)
  fr <- fit_frame(fit)
  p <- fr$p
  if (p == 0) return(NULL)
  o <- fr$point(fr$v0, curvature = TRUE)
  # 在條件標準誤的尺度上。沒有曲率的元素（跑到無限遠、資料沒有讀到的）留在自己的單位
  h <- -o$h * fr$unit^2
  live <- is.finite(h) & h > 1e-4
  size <- fr$unit / ifelse(live, sqrt(pmax(h, 1e-4)), 1)
  # 停在 0 旁邊的標準差不看：沿著它一定有斜率，laplace_shrink() 已經和 0 那一邊比過
  near <- unlist(lapply(names(fit$near_zero), \(v) elem_names(v, length(fit$values[[v]]), fit$cm)[fit$near_zero[[v]]]))
  keep <- which(!fr$names %in% near)
  whole <- \(u) replace(fr$v0, keep, u * size[keep])
  p <- length(keep)
  live <- live[keep]
  names <- fr$names[keep]
  # 適應式的節點跟著參數重放，和 ecm_downhill() 一樣：積分變數的標準差很小時，停住的節點會量出不存在的上坡
  setup <- fr$setup
  setup$laplace$tol <- 1e-12
  value_at <- \(v) {
    vals <- fr$at(v)
    ecm_objective(fr$cm, if (nodes_move(setup)) place_nodes(fr$cm, setup, vals) else setup, vals)$value
  }
  value <- \(u) value_at(whole(u))
  u0 <- (fr$v0 / size)[keep]
  slope <- \(d, by = 1e-3) (value(u0 + by * d) - value(u0 - by * d)) / (2 * by)
  # 標準差是 0：目標函數從估計值往下到 0 幾乎不變、也沒有變低（很小但不是 0 的標準差會變低），附近也沒有曲率。
  # 和 ecm_downhill() 的 at_zero 同樣的意思。停在 0 旁邊的也要看
  top <- value_at(fr$v0)
  log_step <- \(i, t) tryCatch(value_at(replace(fr$v0, i, fr$v0[i] + t)), error = function(e) NA_real_)
  zero <- Filter(\(i) {
    rise <- log_step(i, -3) - top
    isTRUE(rise > -1e-6 && rise < 0.01) && isTRUE(abs(log_step(i, 0.1) + log_step(i, -0.1) - 2 * top) < 1e-4)
  },
    which((toward_zero(fr$blocks) & small_scale(fit, fr$blocks))[fr$free] & (isTRUE(setup$use_prior) | read_coordinates(fit, fr))))
  ends <- list(away = fr$names[zero], at_zero = fr$names[zero])
  k <- min(3, sum(live))
  if (k == 0) return(c(ends, list(settled = TRUE)))
  way <- \(i) {
    d <- numeric(p)
    d[live] <- if (sum(live) <= 3) seq_len(sum(live)) == i else sign(cos(2.4 * i * seq_len(sum(live)) + i))
    d
  }
  s <- vapply(seq_len(k), \(i) slope(way(i)), numeric(1))
  rho <- if (sum(live) <= 3) sum(s^2) else mean(s^2)
  if (isTRUE(rho < enough)) return(c(ends, list(settled = TRUE)))
  grad <- \(u, h = 1e-3) vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, h)
    (value(u + e) - value(u - e)) / (2 * h)
  }, numeric(1))
  m <- list(p = p, u0 = u0, lp = \(u) list(value = value(u)), grad = \(u, h = 1e-3) grad(u, max(h, 1e-3)),
    values_at = \(u) fr$at(whole(u)), grad_cost = 15,
    hessian = \(u) {
      H <- vapply(seq_len(p), \(i) {
        e <- replace(numeric(p), i, 1e-3)
        ((fr$point(whole(u + e))$g - fr$point(whole(u - e))$g) * size)[keep] / 2e-3
      }, numeric(p))
      matrix((H + t(H)) / 2, p)
    })
  # 參數很多時不算 Hessian：只看對角
  if (p <= 200) curve <- marginal_curve(m, u0) else {
    g <- m$grad(u0)
    curve <- list(g = g, H = diag(-1, p), low = 1, dir = numeric(p), dir_curv = 0, basis = diag(1, p), step = g, gain = sum(g^2) / 2)
  }
  if (is.null(curve)) return(c(ends, list(settled = TRUE)))
  part <- abs(curve$step * curve$g)
  main <- order(-part)
  out <- list(away = ends$away, at_zero = ends$at_zero, m = m, at_rest = value, params = fr$setup$params, curve = curve, gain = curve$gain,
    names = names[main[part[main] > 0.1 * max(part)]])
  if (curve$low < -1e-3) {
    out$downhill <- list(at = u0, dir = curve$dir, curv = curve$dir_curv)
    out$names <- names[abs(curve$dir) > 0.3 * max(abs(curve$dir))]
  }
  out
}
