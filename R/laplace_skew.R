# laplace() 的權重：logit、probit 列的三階項，與標準差剛好是 0 的檢查 ----------------------------
#
# L = max_u h - log det(H) / 2。給定 V = H^-1，CM 步用的期望目標把 h 裡的 (u - m)^2 換成 (u - m)^2 + V。
# 列是 logit、probit 時 H 也隨 u_hat 改變，少了這一項的話 ECM 停的地方不是 L 的眾數，標準差偏小（答對的人很少時到 5%）。
# 令 g = -d tr(V H) / du / 2（V 固定），delta = V g 是權重的事後平均離眾數的距離（到這一階）。L 的導數補齊之後是
#   先驗：x_k = V_kk + 2 (u_k - m_k) delta_k，
#   只讀到 u 的列：x_r = z_r'V z_r - 2 殘差_r z_r'delta（常態列），再加上線性項 q_r eta_r，
#     q_r = -w3_r z_r'V z_r / 2 - w2_r z_r'delta，w2、w3 是負的二階導數與它的導數。
# 列也讀到積分變數時（題目位置的曲線），g 要走過節點：S_i 是一個人的分數，H 裡有 E[w2] 與 Var(S_i)。
# 這時只補先驗那一項，所以標準差是準的，其他參數仍然是近似。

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

# delta：權重的事後平均離眾數的距離
laplace_shift <- function(cm, setup, values, u, weights, V) {
  lap <- setup$laplace
  g <- numeric(lap$K)
  for (k in lap$plain) {
    if (cm$families[[k]]$type == "gauss") next
    Z <- lap$Z[[as.character(k)]]
    g <- g - 0.5 * drop(crossprod(Z, laplace_third(cm, k, values) * quad_rows(Z, V)))
  }
  if (!lap$closed) g <- g + laplace_shift_nodes(cm, setup, values, weights, V)
  drop(V %*% g)
}

# 讀到積分變數的列：g = -d{ sum_r E[w2_r] z_r'V z_r - sum_i tr(V Var(S_i)) } / du / 2。
# 期望值對 u 的導數是 E[df / du] + Cov(f, S_i)，dS_i / du = -sum_r w2_r z_r z_r'
laplace_shift_nodes <- function(cm, setup, values, weights, V) {
  lap <- setup$laplace
  n <- nrow(weights)
  K <- lap$K
  x <- lapply(lap$on_latent, \(k) quad_rows(lap$Z[[as.character(k)]], V))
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
      s <- s + by_unit(d[[i]]$d1 * lap$Z[[as.character(lap$on_latent[i])]], units[[i]], n)
      a <- a + drop(by_unit(as.matrix(d[[i]]$d2 * x[[i]]), units[[i]], n))
    }
    list(d = d, s = s, a = a)
  })
  mean_of <- function(f) Reduce(`+`, lapply(seq_along(node), \(q) weights[, q] * f(node[[q]])))
  m_s <- mean_of(\(o) o$s)
  Vm <- m_s %*% V
  # A = E[a]，B = E[S'VS]，C = E[S]'V E[S]，每個人一個。total = A - B + C
  f_of <- \(o) o$a - rowSums((o$s %*% V) * o$s) + 2 * rowSums(o$s * Vm)
  m_f <- mean_of(f_of)
  g <- numeric(K)
  for (q in seq_along(node)) {
    o <- node[[q]]
    w <- weights[, q]
    g <- g + colSums(w * f_of(o) * o$s)
    U <- o$s %*% V - Vm
    for (i in seq_along(o$d)) {
      Z <- lap$Z[[as.character(lap$on_latent[i])]]
      r <- units[[i]]
      g <- g + drop(crossprod(Z, w[r] * (o$d[[i]]$d3 * x[[i]] + 2 * o$d[[i]]$d2 * rowSums(Z * U[r, , drop = FALSE]))))
    }
  }
  -0.5 * (g - colSums(m_f * m_s))
}

# CM 步用的 x_r 與線性項 q_r
laplace_skewed <- function(cm, setup, values, u, weights, x, prior) {
  lap <- setup$laplace
  delta <- laplace_shift(cm, setup, values, u, weights, x$V)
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
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    x$rows[[as.character(k)]] <- x_u[lap$at[[i]]][cm$elem_of_row[[k]]]
  }
  x
}

# 期望目標裡宣告 k 的線性項，每列一個
laplace_linear_term <- function(cm, setup, k, values) {
  q <- setup$laplace$now$x$linear[[as.character(k)]]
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
      if (!is.null(new) && is.finite(new$objective) && new$objective >= state$objective) best <- state <- new
    }
  }
  best
}

# 標準差的元素裡沒有變成 0 的：ECM 為了加速沿著它走過一段，不代表它跑到邊界
laplace_inside <- function(cm, setup, values) {
  unlist(lapply(laplace_sds(cm, setup$laplace), \(v) elem_names(v, length(values[[v]]), cm)[as.numeric(values[[v]]) > 0]))
}
