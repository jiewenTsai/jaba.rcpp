# laplace() 的權重：logit、probit 列的三階項，與標準差剛好是 0 的檢查 ----------------------------
#
# L = max_u h - log det(H) / 2。給定 V = H^-1，CM 步用的期望目標把 h 裡的 (u - m)^2 換成 (u - m)^2 + V。
# 列是 logit、probit 時 H 也隨 u_hat 改變，少了這一項的話 ECM 停的地方不是 L 的眾數，標準差偏小（答對的人很少時到 5%）。
# 令 g = -d tr(V H) / du / 2（V 固定），delta = V g 是權重的事後平均離眾數的距離（到這一階）。L 的導數補齊之後是
#   先驗：x_k = V_kk + 2 (u_k - m_k) delta_k，
#   只讀到 u 的列：x_r = z_r'V z_r - 2 殘差_r z_r'delta（常態列），再加上線性項 q_r eta_r，
#     q_r = -w3_r z_r'V z_r / 2 - w2_r z_r'delta，w2、w3 是負的二階導數與它的導數。
#   先驗的平均也有參數時，再加線性項 delta_k m_k / sd_k^2。
#
# 有積分變數時（事後分配不是常態，或 u 也進 logit、probit 列），H 裡還有 E[w2] 與 Var(S_i)，都隨節點權重改變。
# 令 F_iq = S'delta - (a - S'V S + 2 S'V E[S]) / 2，S 是人 i 在節點 q 的分數，a = sum_r w2_r z_r'V z_r。
#   E[f] 對 phi 的導數是 E[df / dphi] + Cov(f, 完整資料的分數)，所以共變異那一項等於把節點權重換成
#     w_iq (1 + F_iq - E[F_i])。每個讀到積分變數的列都用這個權重，不管它讀不讀 u。它可以是負的，總和還是 1。
#   讀到 u 的列再加 sum_q w_iq (kappa_rq l'_rq - z_r'V z_r w2_rq / 2)，kappa_rq = z_r'(delta + V (S - E[S]))。
# 這樣 CM 步的期望目標在目前的點的梯度就是 L 的梯度，ECM 停在 L 的眾數。

# 負的二階導數對線性預測式的導數
laplace_third <- function(cm, k, values, eta = eval_decl(cm, k, cm$families[[k]]$eta, values)) {
  fam <- cm$families[[k]]
  if (fam$type == "gauss") return(0)
  if (fam$type == "logit") {
    p <- stats::plogis(eta)
    return(eval_decl(cm, k, fam$size, values) * p * (1 - p) * (1 - 2 * p))
  }
  s <- ifelse(decl_target(cm, k, values) > 0.5, 1, -1)
  r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
  a <- r + s * eta
  s * r * (1 - r * a - a^2)
}

# 只讀到 u 的列給 g 的部分
laplace_shift <- function(cm, setup, values, V) {
  lap <- setup$laplace
  g <- numeric(lap$K)
  for (k in lap$plain) {
    if (cm_is_gauss(cm, k)) next
    Z <- lap$Z[[as.character(k)]]
    g <- g - 0.5 * drop(crossprod(Z, laplace_third(cm, k, values) * quad_rows(Z, V)))
  }
  g
}

# 讀到積分變數的列：g = -d{ sum_r E[w2_r] z_r'V z_r - sum_i tr(V Var(S_i)) } / du / 2。
# 期望值對 u 的導數是 E[df / du] + Cov(f, S_i)，dS_i / du = -sum_r w2_r z_r z_r'。
# g_plain 是 laplace_shift()。回傳 delta、CM 步的節點權重 tilt、每個讀到 u 的宣告的 kappa（列 × 節點）與 z_r'V z_r
laplace_tilt <- function(cm, setup, values, weights, V, g_plain) {
  lap <- setup$laplace
  n <- nrow(weights)
  K <- lap$K
  Z <- lapply(lap$on_latent, \(k) lap$Z[[as.character(k)]])
  x <- lapply(Z, quad_rows, V = V)
  units <- lapply(lap$on_latent, \(k) latent_elem(setup, k))
  X <- node_values(setup, n)
  eta <- lapply(lap$on_latent, \(k) laplace_eta(cm, setup, k, values, X))
  node <- lapply(seq_len(ncol(weights)), \(q) {
    vq <- set_node(setup, values, q)
    d <- lapply(seq_along(eta), \(i) {
      e <- eta[[i]](vq, q)
      c(laplace_deriv(cm, lap$on_latent[i], vq, e), list(d3 = laplace_third(cm, lap$on_latent[i], vq, e)))
    })
    s <- matrix(0, n, K)
    a <- numeric(n)
    for (i in seq_along(d)) {
      s <- s + by_unit(d[[i]]$d1 * Z[[i]], units[[i]], n)
      a <- a + drop(by_unit(as.matrix(d[[i]]$d2 * x[[i]]), units[[i]], n))
    }
    list(d = d, s = s, a = a)
  })
  mean_of <- function(f) Reduce(`+`, lapply(seq_along(node), \(q) weights[, q] * f(node[[q]])))
  m_s <- mean_of(\(o) o$s)
  Vm <- m_s %*% V
  # A = E[a]，B = E[S'VS]，C = E[S]'V E[S]，每個人一個。total = A - B + C
  f <- vapply(node, \(o) o$a - rowSums((o$s %*% V) * o$s) + 2 * rowSums(o$s * Vm), numeric(n))
  f <- matrix(f, n)
  m_f <- rowSums(weights * f)
  g <- numeric(K)
  kappa <- lapply(units, \(r) matrix(0, length(r), length(node)))
  for (q in seq_along(node)) {
    o <- node[[q]]
    w <- weights[, q]
    g <- g + colSums(w * f[, q] * o$s)
    U <- o$s %*% V - Vm
    for (i in seq_along(o$d)) {
      r <- units[[i]]
      kappa[[i]][, q] <- rowSums(Z[[i]] * U[r, , drop = FALSE])
      g <- g + drop(crossprod(Z[[i]], w[r] * (o$d[[i]]$d3 * x[[i]] + 2 * o$d[[i]]$d2 * kappa[[i]][, q])))
    }
  }
  delta <- drop(V %*% (g_plain - 0.5 * (g - colSums(m_f * m_s))))
  move <- matrix(vapply(node, \(o) drop(o$s %*% delta), numeric(n)), n) - 0.5 * f
  names(kappa) <- names(x) <- lap$on_latent
  list(delta = delta, tilt = weights * (1 + move - rowSums(weights * move)), weights = weights, var = x,
    kappa = Map(\(k, Z) k + drop(Z %*% delta), kappa, Z))
}

# 讀到 u 與積分變數的宣告 k 在期望目標裡多出來的項，每列一個
laplace_node_term <- function(cm, setup, k, values) {
  now <- setup$laplace$now$x
  key <- as.character(k)
  unit <- latent_elem(setup, k)
  X <- node_values(setup, nrow(now$weights))
  # 常態列：殘差 = e0 + C t，對節點的加總一次算完
  if (cm_is_gauss(cm, k)) {
    line <- laplace_residual(cm, setup, k, values, check = FALSE)
    w <- now$weights[unit, , drop = FALSE]
    wk <- w * now$kappa[[key]]
    out <- line$e0 * rowSums(wk) - 0.5 * now$var[[key]] * rowSums(w)
    for (d in seq_len(ncol(line$C))) out <- out + line$C[, d] * rowSums(wk * matrix(X[unit, , d], length(unit)))
    return(out / eval_decl(cm, k, cm$families[[k]]$scale, values)^2)
  }
  eta <- laplace_eta(cm, setup, k, values, X)
  out <- 0
  for (q in seq_len(ncol(now$weights))) {
    vq <- set_node(setup, values, q)
    d <- laplace_deriv(cm, k, vq, eta(vq, q))
    out <- out + now$weights[unit, q] * (now$kappa[[key]][, q] * d$d1 - 0.5 * now$var[[key]] * d$d2)
  }
  out
}

# CM 步用的 x_r、線性項 q_r 與節點權重
laplace_skewed <- function(cm, setup, values, u, weights, x, prior) {
  lap <- setup$laplace
  g <- laplace_shift(cm, setup, values, x$V)
  if (lap$tilt) {
    more <- laplace_tilt(cm, setup, values, weights, x$V, g)
    delta <- more$delta
    x[setdiff(names(more), "delta")] <- more[setdiff(names(more), "delta")]
  } else {
    delta <- drop(x$V %*% g)
  }
  for (k in lap$plain) {
    key <- as.character(k)
    Z <- lap$Z[[key]]
    d <- laplace_deriv(cm, k, values)
    move <- drop(Z %*% delta)
    x$linear[[key]] <- -0.5 * laplace_third(cm, k, values) * quad_rows(Z, x$V) - d$d2 * move
    if (cm$families[[k]]$type == "gauss") x$rows[[key]] <- x$rows[[key]] - 2 * d$d1 / d$d2 * move
  }
  # (u - m)^2 + x 是一個平方的期望值，不能是負的
  v <- diag(x$V)
  x_u <- pmax(v + 2 * (u - prior$mean) * delta, 0.01 * v - (u - prior$mean)^2)
  pull <- ifelse(prior$sd > 0, delta / prior$sd^2, 0)
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    at <- lap$at[[i]][cm$elem_of_row[[k]]]
    x$rows[[as.character(k)]] <- x_u[at]
    x$linear[[as.character(k)]] <- pull[at]
  }
  x
}

# 期望目標裡宣告 k 另外多出來的項，每列一個：線性項，或讀到積分變數的 logit、probit 列的 laplace_node_term()。
# 讀到積分變數的常態列寫成 x_r（laplace_x()）
laplace_linear_term <- function(cm, setup, k, values) {
  lap <- setup$laplace
  if (isTRUE(lap$tilt) && k %in% lap$on_latent) return(if (!cm_is_gauss(cm, k)) laplace_node_term(cm, setup, k, values))
  q <- lap$now$x$linear[[as.character(k)]]
  if (!is.null(q)) q * eval_decl(cm, k, cm$families[[k]]$eta, values)
}

# ---- 標準差剛好是 0 ------------------------------------------------------------------------

# laplace() 向量的標準差讀到的參數
laplace_sds <- function(cm, lap) {
  unique(unlist(lapply(lap$priors, \(k) intersect(all.vars(cm$families[[k]]$scale), cm$est_vars))))
}

# ECM 靠近 0 時走得很慢，會停在很小的正值。目標函數不再變動時直接和 0 比：0 不比較低就搬到 0。
# 沒有可以搬的回傳 NULL
laplace_try_zero <- function(cm, setup, blocks, state, evaluate) {
  if (is.null(setup$laplace)) return(NULL)
  best <- NULL
  for (b in blocks[intersect(names(blocks), laplace_sds(cm, setup$laplace))]) {
    if (!all(sup_side(b$support, 1) == 0)) next
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    for (e in which(free & as.numeric(state$values[[b$var]]) > 0)) {
      values <- state$values
      values[[b$var]][e] <- 0
      new <- tryCatch(evaluate(values), error = function(e) NULL)
      if (!is.null(new) && is.finite(new$objective) && new$objective >= state$objective - 1e-13 * (1 + abs(state$objective))) best <- state <- new
    }
  }
  best
}

# 積分變數的標準差很小時，節點只蓋住 u 附近很窄的一段：找到 u 的眾數、重放節點，再找，直到 u 不動。回傳換了 u 的 values
laplace_follow <- function(cm, setup, values, max_iter = 50) {
  lap <- setup$laplace
  u_of <- \(v) unlist(lapply(lap$vars, \(w) as.numeric(v[[w]])))
  width <- min(unlist(lapply(setup$parts, \(p) if (!p$discrete) decl_args(cm, p$block$prior_decl, values)$sd)))
  for (it in seq_len(max_iter)) {
    new <- ecm_objective(cm, place_nodes(cm, setup, values), values)
    if (!is.finite(new$value)) break
    moved <- max(abs(u_of(new$values) - u_of(values)))
    values[lap$vars] <- new$values[lap$vars]
    if (moved < 0.01 * width) break
  }
  values
}

# 積分變數（theta）自己的標準差最好是 0 時，格點放不到 0，每個階段只縮一點，停的地方低 0.001 上下；標準差很小又繼續變時，
# 一步就走到節點接不住的地方，離開極大點。所以快停的時候直接看：縮一半有沒有變高。標準差小時 L = L0 - c s^2，由此算出縮到
# 哪裡只差 1e-5，縮過去就固定住，讓其他參數自己停。不再往下：標準差更小時，u 每個階段只能走很短，節點才接得住。
# 其他參數停了之後再看一次固定住的（near_zero）：差得比 2e-5 多就再縮，縮小沒有比較高就放開。
# 回傳 list(values, near_zero, changed)
laplace_shrink <- function(cm, setup, values, near_zero = list()) {
  decls <- unlist(lapply(setup$parts, \(p) if (!p$discrete) p$block$prior_decl))
  vars <- lapply(stats::setNames(nm = decls), \(k) intersect(all.vars(cm$families[[k]]$scale), setup$params))
  size <- param_sizes(cm)$size
  setup$laplace$tol <- 1e-16
  value <- function(v) tryCatch({
    v <- laplace_follow(cm, setup, v)
    ecm_objective(cm, place_nodes(cm, setup, v), v)$value
  }, error = function(e) -Inf)
  changed <- FALSE
  top <- NULL
  for (k in decls) for (v in vars[[as.character(k)]]) for (e in which(free_mask(cm, v, length(values[[v]])))) {
    x <- as.numeric(values[[v]])[e]
    held <- e %in% near_zero[[v]]
    if (!isTRUE(x > 0 && x < 0.3 * size[[v]][e])) next
    at <- \(s) replace(values, v, list(replace(values[[v]], e, s)))
    # 標準差是參數的幾次方：變異數是 1/2。縮小參數而標準差不變小的（精確度）不看
    sd_of <- \(v) eval_decl(cm, k, cm$families[[k]]$scale, v)
    power <- -log2(min(sd_of(at(x / 2)) / sd_of(values)))
    if (!isTRUE(power > 0.1)) next
    top <- top %||% value(values)
    half <- value(at(x / 2))
    if (!isTRUE(half > top + 1e-8)) {
      near_zero[[v]] <- setdiff(near_zero[[v]], e)
      changed <- changed || held
      next
    }
    left <- (half - top) / (1 - 2^(-2 * power))
    if (!held) near_zero[[v]] <- c(near_zero[[v]], e)
    changed <- changed || !held || left > 2e-5
    if (left < 2e-5) next
    s <- x * max(1e-3, min(0.5, (1e-5 / left)^(0.5 / power)))
    far <- if (s < x / 2) value(at(s)) else -Inf
    values <- if (isTRUE(far > half)) at(s) else at(x / 2)
    top <- max(far, half)
  }
  list(values = values, near_zero = near_zero[lengths(near_zero) > 0], changed = changed)
}

# 標準差的元素裡沒有變成 0 的：ECM 為了加速沿著它走過一段，不代表它跑到邊界
laplace_inside <- function(cm, setup, values) {
  unlist(lapply(laplace_sds(cm, setup$laplace), \(v) elem_names(v, length(values[[v]]), cm)[as.numeric(values[[v]]) > 0]))
}
