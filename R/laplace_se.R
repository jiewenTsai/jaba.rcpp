# 有 laplace() 時 cond_se() 另外需要的部分 --------------------------------------------------------
#
# u 積掉之後，phi 的標準誤和其他模型走同一條路：自由座標（fit_frame()）、步長（frame_curves()，在每個參數自己的
# 單位上）、反矩陣（invert_info()）。這裡只給每一點的目標函數、梯度與 u，以及最後把 u 接上去。
# 梯度：權重、u_hat 與 V 取在那一點，期望目標（含 x_r）的導數就是 L 的梯度，每一點只要解一次 u。
# 有不是逐元素的區塊（Dirichlet、共變數矩陣）時沒有梯度，Hessian 是 L 的二次差分。

# 回傳函數 v -> list(value, u, V, g)。V = Cov(u | phi)
laplace_points <- function(cm, setup, blocks, space, unit) {
  blocks <- laplace_blocks(lapply(blocks, ecm_filter_block, setup = setup), setup)
  easy <- all(vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1)))
  # 可以一起動的元素：同一個區塊、在各自單位裡的同一個位置
  groups <- list()
  if (easy) for (b in blocks) {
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
    (if (is.null(gr$b$unit)) expected_block_target(cm, setup, gr$b, values, o$weights) else
      expected_unit_target(cm, setup, gr$b, values, o$weights))[gr$unit]
  }
  function(v, h = 1e-4) {
    o <- ecm_objective(cm, setup, space$values_at(v))
    out <- list(value = o$value, u = unlist(lapply(setup$laplace$vars, \(w) as.numeric(o$values[[w]]))), V = o$x$V)
    if (!easy) return(out)
    out$g <- rep(NA_real_, length(v))
    if (is.finite(o$value)) {
      laplace_use(setup, o)
      for (gr in groups) {
        d <- h * unit[gr$index]
        out$g[gr$index] <- (moved(gr, v, o, d) - moved(gr, v, o, -d)) / (2 * d)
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
