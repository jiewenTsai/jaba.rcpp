# cond_ecm()：把 |> laplace() 的向量積掉 ------------------------------------------------------
#
# u 是所有標了 laplace() 的向量接起來（平滑曲線的權重），先驗是常態，資料列讀的是 Z u。
# h(phi, u) 是原來的目標函數（積分變數已經加總掉）加上 u 的先驗，phi 是其他的參數。目標改成
#   L(phi) = max_u h - log det(H) / 2 + K log(2 pi) / 2，H 是 h 在 u 的眾數 u_hat 的負 Hessian。
# 和 w 一起求眾數的話，標準差會太小或變成 0；把 w 積掉就沒有這個問題。
#
# u_hat 在 ecm_objective() 裡用牛頓法找。u 寫成 平均 + sd * v，標準差是 0 時也算得出來：
#   L = l(u) - v'v / 2 - log det(I + S G S) / 2，S = diag(sd)，G 是 l 的負 Hessian。
# l 的梯度與 G 用 Louis 的恆等式：積分變數的事後權重固定，每個人的分數 S_i = sum_r l'_r z_r，
#   梯度 = sum_i E[S_i]，G = sum_r E[-l''_r] z_r z_r' - sum_i Var(S_i)。
# 讀到 u 的列都是常態時，S_i 是積分變數的線性函數，只需要每個人的事後平均與共變數，不必走過節點。
#
# CM 步：給定 V = H^-1，每個常態宣告的殘差平方要加上 u 的不確定性
#   x_r = g_r' V g_r，g_r = d E[殘差_r] / du = -z_r + C_r T_i，T_i = d E[積分變數_i] / du = Cov(積分變數_i, S_i)。
# 殘差是 e0 + C_r t（t 是積分變數）。只讀積分變數的列 z_r = 0，但第二項還在。u 自己的先驗 x_k = V_kk。
# 列是 logit、probit 時沒有這一項，所以是近似（和直接求 L 的眾數差不到百分之一）。

laplace_text <- function(v) {
  sprintf(paste("jaba: cond_ecm() can integrate `%s` with laplace() only when it has a normal prior and enters normal, logit or",
    "probit rows through a sum such as Z %%*%% %s"), v, v)
}

laplace_stop <- function(v, why = NULL) {
  stop(laplace_text(v), if (!is.null(why)) paste0(". Here ", why), ". Use cond_gibbs()", call. = FALSE)
}

# ecm_setup() 的最後：u 離開參數，它的先驗離開目標函數（laplace_objective() 自己算）
laplace_setup <- function(cm, plan, setup) {
  vars <- intersect(cm$est_vars, cm$latent$laplace)
  if (length(vars) == 0) return(setup)
  laplace_check(cm, plan, setup, vars)
  blocks <- plan[vars]
  n <- vapply(blocks, `[[`, numeric(1), "n_elem")
  at <- stats::setNames(split(seq_len(sum(n)), rep(seq_along(vars), n)), vars)
  priors <- vapply(blocks, `[[`, integer(1), "prior_decl")
  Z <- list()
  for (v in vars) for (ch in blocks[[v]]$children) {
    key <- as.character(ch$decl)
    if (is.null(Z[[key]])) Z[[key]] <- matrix(0, cm$ir$decls[[ch$decl]]$n_rows, sum(n))
    Z[[key]][, at[[v]]] <- curve_Z(cm, blocks[[v]], ch$decl, cm$values)
  }
  kids <- as.integer(names(Z))
  gauss <- \(k) identical(cm$families[[k]]$type, "gauss")
  weighted <- as.integer(Filter(gauss, setup$weighted_decls))
  setup$params <- setdiff(setup$params, vars)
  setup$other_decls <- setdiff(setup$other_decls, priors)
  setup$active_decls <- union(setup$active_decls, priors)
  setup$laplace <- list(vars = vars, n = n, at = at, K = sum(n), priors = priors, Z = Z, tol = 1e-10,
    plain = setdiff(kids, setup$weighted_decls), on_latent = intersect(kids, setup$weighted_decls), weighted = weighted,
    now = new.env(parent = emptyenv()))
  setup$laplace$closed <- all(vapply(setup$laplace$on_latent, gauss, logical(1)))
  setup$laplace$slopes <- keep_seed(laplace_slopes(cm, setup, weighted))
  setup
}

laplace_check <- function(cm, plan, setup, vars) {
  latent <- c(cm$latent$quadrature, cm$latent$sum)
  if (length(cm$latent$sum) > 0) laplace_stop(vars[1], sprintf("the model also has the enumerate() variable `%s`", cm$latent$sum[1]))
  if (!is.null(setup$bifactor)) laplace_stop(vars[1], "the model has one group factor per item")
  for (v in vars) {
    b <- plan[[v]]
    if (is.null(b$curve)) laplace_stop(v)
    if (!b$curve$constant) laplace_stop(v, "the sum is multiplied by another unknown")
    pf <- cm$families[[b$prior_decl]]
    if (any(all.vars(pf$eta) %in% c(vars, latent)) || any(all.vars(pf$scale) %in% c(vars, latent))) {
      laplace_stop(v, sprintf("its prior reads `%s`", intersect(c(all.vars(pf$eta), all.vars(pf$scale)), c(vars, latent))[1]))
    }
  }
  for (k in setup$weighted_decls) {
    fam <- cm$families[[k]]
    y <- cm$ir$decls[[k]]$target
    if (identical(cm$ir$decls[[k]]$dist, "dmnorm")) laplace_stop(vars[1], sprintf("the multi_normal() of `%s` has unknowns", y))
    if (fam$type == "gauss" && any(latent %in% all.vars(fam$scale))) {
      laplace_stop(vars[1], sprintf("the SD of `%s` depends on a variable that is summed out", y))
    }
  }
}

# 殘差的斜率 C 會隨哪些參數改變（常態列的因素負荷）。這些參數的 CM 步要把 x_r 一起算進去
laplace_slopes <- function(cm, setup, weighted) {
  latent <- setup$latent
  out <- character()
  for (k in weighted) {
    values <- jitter_values(cm, cm$values)
    C <- laplace_residual(cm, setup, k, values)
    if (is.null(C)) laplace_stop(setup$laplace$vars[1], sprintf("the mean of `%s` is not linear in the variable that is summed out", cm$ir$decls[[k]]$target))
    for (v in intersect(setdiff(all.vars(cm$families[[k]]$eta), c(latent, setup$laplace$vars)), setup$params)) {
      moved <- values
      moved[[v]] <- jitter_values(cm, values)[[v]]
      C2 <- laplace_residual(cm, setup, k, moved)
      if (is.null(C2) || max(abs(C2$C - C$C)) > 1e-9 * (1 + max(abs(C$C)))) out <- union(out, v)
    }
  }
  out
}

# 宣告 k 的殘差 = e0 + C t。t 是這一列的人的積分變數（列 × 維度的 C）。不是線性時是 NULL
laplace_residual <- function(cm, setup, k, values, check = TRUE) {
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  at <- function(Tm) {
    v <- set_latent_units(setup, values, Tm)
    y <- decl_target(cm, k, v)
    if (cm$families[[k]]$log_response) y <- log(y)
    y - eval_decl(cm, k, cm$families[[k]]$eta, v)
  }
  zero <- matrix(0, n, D)
  e0 <- at(zero)
  C <- vapply(seq_len(D), \(d) at(replace(zero, cbind(seq_len(n), d), 1)) - e0, numeric(length(e0)))
  C <- matrix(C, ncol = D)
  if (check) {
    Tm <- probe_units(n, D)
    if (!near(at(Tm), e0 + rowSums(C * Tm[latent_elem(setup, k), , drop = FALSE]))) return(NULL)
  }
  list(e0 = e0, C = C)
}

laplace_put <- function(lap, values, u) {
  for (v in lap$vars) values[[v]][] <- u[lap$at[[v]]]
  values
}

# u 先驗的平均與標準差
laplace_prior <- function(cm, lap, values) {
  mean <- sd <- numeric(lap$K)
  for (i in seq_along(lap$vars)) {
    p <- curve_prior(cm, list(prior_decl = lap$priors[[i]], n_elem = lap$n[[i]]), values)
    mean[lap$at[[i]]] <- p$mean
    sd[lap$at[[i]]] <- p$sd
  }
  list(mean = mean, sd = sd)
}

# 一列的對數密度在線性預測式上的一階導數與負的二階導數
laplace_deriv <- function(cm, k, values) {
  fam <- cm$families[[k]]
  eta <- eval_decl(cm, k, fam$eta, values)
  y <- decl_target(cm, k, values)
  if (fam$type == "gauss") {
    prec <- 1 / eval_decl_short(cm, k, fam$scale, values)^2
    return(list(d1 = prec * ((if (fam$log_response) log(y) else y) - eta), d2 = rep_len(prec, length(eta))))
  }
  if (fam$type == "logit") {
    size <- eval_decl(cm, k, fam$size, values)
    p <- stats::plogis(eta)
    return(list(d1 = y - size * p, d2 = size * p * (1 - p)))
  }
  s <- ifelse(y > 0.5, 1, -1)
  r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
  list(d1 = s * r, d2 = pmin(pmax(r * (r + s * eta), 0), 1))
}

# 每列的量乘上 Z，依人加總：人 × K
by_unit <- function(X, unit, n) {
  if (nrow(X) == n && identical(as.integer(unit), seq_len(n))) return(X)
  s <- rowsum(X, unit)
  if (nrow(s) == n) return(unname(s))
  out <- matrix(0, n, ncol(X))
  out[as.integer(rownames(s)), ] <- s
  out
}

# 給定 phi 就固定的部分：每個宣告的殘差、斜率、標準差，以及常態時的 B（S_i = b0 + B t）
laplace_fixed <- function(cm, setup, values, u) {
  lap <- setup$laplace
  if (length(lap$weighted) == 0) return(NULL)
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  res <- list()
  B <- rep(list(matrix(0, n, lap$K)), D)
  for (k in lap$weighted) {
    r <- laplace_residual(cm, setup, k, values, check = FALSE)
    r$prec <- 1 / eval_decl_short(cm, k, cm$families[[k]]$scale, values)^2
    r$unit <- latent_elem(setup, k)
    if (lap$closed && k %in% lap$on_latent) {
      Z <- lap$Z[[as.character(k)]]
      r$e0 <- r$e0 + drop(Z %*% u)
      for (d in seq_len(D)) B[[d]] <- B[[d]] + by_unit((r$prec * r$C[, d]) * Z, r$unit, n)
      r$G <- crossprod(Z, r$prec * Z)
    }
    res[[as.character(k)]] <- r
  }
  list(res = res, B = B)
}

# l（不含 u 的先驗）在 u 的梯度 g 與負 Hessian G，以及 T（每個維度一個 人 × K 的矩陣）
laplace_info <- function(cm, setup, values, u, weights, fixed) {
  lap <- setup$laplace
  g <- numeric(lap$K)
  G <- matrix(0, lap$K, lap$K)
  for (k in lap$plain) {
    Z <- lap$Z[[as.character(k)]]
    d <- laplace_deriv(cm, k, values)
    g <- g + drop(crossprod(Z, d$d1))
    G <- G + crossprod(Z, d$d2 * Z)
  }
  if (is.null(setup$latent)) return(list(g = g, G = G))
  n <- nrow(weights)
  X <- node_values(setup, n)
  D <- dim(X)[3]
  m <- matrix(vapply(seq_len(D), \(d) rowSums(weights * X[, , d]), numeric(n)), n)
  Tm <- rep(list(matrix(0, n, lap$K)), D)
  if (lap$closed) {
    cov_t <- function(d, e) rowSums(weights * X[, , d] * X[, , e]) - m[, d] * m[, e]
    if (length(lap$on_latent) > 0) {
      for (k in lap$on_latent) {
        r <- fixed$res[[as.character(k)]]
        Z <- lap$Z[[as.character(k)]]
        g <- g + drop(crossprod(Z, r$prec * (r$e0 - drop(Z %*% u) + rowSums(r$C * m[r$unit, , drop = FALSE]))))
        G <- G + r$G
      }
      for (d in seq_len(D)) for (e in seq_len(D)) Tm[[d]] <- Tm[[d]] + cov_t(d, e) * fixed$B[[e]]
      for (d in seq_len(D)) G <- G - crossprod(fixed$B[[d]], Tm[[d]])
    }
  } else {
    mean_s <- matrix(0, n, lap$K)
    for (q in seq_len(ncol(weights))) {
      vq <- set_node(setup, values, q)
      s <- matrix(0, n, lap$K)
      for (k in lap$on_latent) {
        unit <- latent_elem(setup, k)
        Z <- lap$Z[[as.character(k)]]
        d <- laplace_deriv(cm, k, vq)
        s <- s + by_unit(d$d1 * Z, unit, n)
        G <- G + crossprod(Z, (weights[unit, q] * d$d2) * Z)
      }
      ws <- weights[, q] * s
      mean_s <- mean_s + ws
      G <- G - crossprod(s, ws)
      for (d in seq_len(D)) Tm[[d]] <- Tm[[d]] + X[, q, d] * ws
    }
    g <- g + colSums(mean_s)
    G <- G + crossprod(mean_s)
    for (d in seq_len(D)) Tm[[d]] <- Tm[[d]] - m[, d] * mean_s
  }
  list(g = g, G = (G + t(G)) / 2, Tm = Tm)
}

# ecm_objective() 遇到 laplace() 時：L、節點權重、含 u_hat 的 values、每個常態宣告的 x
laplace_objective <- function(cm, setup, values) {
  lap <- setup$laplace
  inner <- setup
  inner$laplace <- NULL
  p <- laplace_prior(cm, lap, values)
  if (!all(is.finite(p$sd)) || any(p$sd < 0)) return(list(value = -Inf, weights = NULL, values = values))
  u <- unlist(lapply(lap$vars, \(v) as.numeric(values[[v]])))
  u[p$sd == 0] <- p$mean[p$sd == 0]
  white <- \(u) ifelse(p$sd > 0, (u - p$mean) / p$sd, 0)
  at <- function(u) {
    vals <- laplace_put(lap, values, u)
    o <- ecm_objective(cm, inner, vals)
    list(u = u, values = vals, weights = o$weights, h = o$value - 0.5 * sum(white(u)^2))
  }
  fixed <- laplace_fixed(cm, setup, laplace_put(lap, values, u), u)
  now <- at(u)
  if (!is.finite(now$h)) return(list(value = now$h, weights = now$weights, values = now$values))
  for (it in 1:50) {
    info <- laplace_info(cm, setup, now$values, now$u, now$weights, fixed)
    if (!all(is.finite(info$G)) || !all(is.finite(info$g))) return(list(value = -Inf, weights = now$weights, values = now$values))
    H <- diag(lap$K) + p$sd * info$G * rep(p$sd, each = lap$K)
    g <- p$sd * info$g - white(now$u)
    R <- tryCatch(chol(H), error = function(e) NULL)
    step <- if (!is.null(R)) {
      backsolve(R, forwardsolve(t(R), g))
    } else {
      # 不是眾數附近：曲率取絕對值，仍然往上走
      e <- eigen(H, symmetric = TRUE)
      drop(e$vectors %*% (crossprod(e$vectors, g) / pmax(abs(e$values), 1e-8 * max(abs(e$values)))))
    }
    if (sum(step * g) < lap$tol) break
    for (halving in 1:20) {
      new <- at(now$u + p$sd * step)
      up <- is.finite(new$h) && new$h >= now$h - 1e-12 * (1 + abs(now$h))
      if (up) break
      step <- step / 2
    }
    if (!up) break
    now <- new
  }
  if (is.null(R)) return(list(value = -Inf, weights = now$weights, values = now$values))
  V <- p$sd * chol2inv(R) * rep(p$sd, each = lap$K)
  x <- list(V = V, Tm = info$Tm)
  for (k in lap$plain) if (cm$families[[k]]$type == "gauss") x$rows[[as.character(k)]] <- quad_rows(lap$Z[[as.character(k)]], V)
  for (k in lap$weighted) x$rows[[as.character(k)]] <- laplace_rows(setup, k, fixed$res[[as.character(k)]]$C, x)
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    x$rows[[as.character(k)]] <- diag(V)[lap$at[[i]]][cm$elem_of_row[[k]]]
  }
  list(value = now$h - sum(log(diag(R))), weights = now$weights, values = now$values, x = x)
}

quad_rows <- function(G, V) rowSums((G %*% V) * G)

# x_r，C 是殘差在積分變數上的斜率
laplace_rows <- function(setup, k, C, x) {
  unit <- latent_elem(setup, k)
  Z <- setup$laplace$Z[[as.character(k)]]
  G <- if (is.null(Z)) matrix(0, length(unit), setup$laplace$K) else -Z
  for (d in seq_len(ncol(C))) G <- G + C[, d] * x$Tm[[d]][unit, , drop = FALSE]
  quad_rows(G, x$V)
}

# CM 步要用的 x：evaluate() 的結果跟著狀態走，每一輪開始時放進 setup$laplace$now
laplace_use <- function(setup, state) {
  if (!is.null(setup$laplace)) setup$laplace$now$x <- state$x
}

# 宣告 k 每一列的 x。負荷改變時斜率也變，要用目前的值重算
laplace_x <- function(cm, setup, k, values) {
  lap <- setup$laplace
  now <- lap$now$x
  x <- now$rows[[as.character(k)]]
  if (is.null(x)) return(NULL)
  if (k %in% lap$weighted && any(lap$slopes %in% all.vars(cm$families[[k]]$eta))) {
    x <- laplace_rows(setup, k, laplace_residual(cm, setup, k, values, check = FALSE)$C, now)
  }
  x
}

# 期望目標裡區塊 b 的子宣告多出來的項：-x_r / (2 sd_r^2)，依元素（或單位）加總
laplace_target <- function(cm, setup, b, values, rows, n) {
  out <- numeric(n)
  if (is.null(setup$laplace)) return(out)
  for (ch in b$children) {
    x <- laplace_x(cm, setup, ch$decl, values)
    if (is.null(x)) next
    e <- ch[[rows]]
    ok <- !is.na(e)
    out <- out + sum_by((-0.5 * x / eval_decl(cm, ch$decl, cm$families[[ch$decl]]$scale, values)^2)[ok], e[ok], n)
  }
  out
}

# 斜率依賴的區塊（常態列的因素負荷）：封閉解沒有包含 x_r，改用牛頓步
laplace_blocks <- function(blocks, setup) {
  for (v in intersect(setup$laplace$slopes, names(blocks))) if (blocks[[v]]$update %in% c("normal", "lasso")) blocks[[v]]$update <- "mh"
  blocks
}

# 起始值：曲線的標準差從很小的值出發時 ECM 走得很慢，至少取預設起始值的十分之一
laplace_start <- function(cm, plan, init) {
  for (v in cm$latent$laplace) {
    if (is.null(plan[[v]])) next
    s <- intersect(all.vars(cm$families[[plan[[v]]$prior_decl]]$scale), cm$est_vars)
    for (w in s) if (all(cm$values[[w]] > 0)) init[[w]][] <- pmax(init[[w]], 0.1 * cm$values[[w]])
  }
  enforce_fixed(cm, init)
}

laplace_options <- function(cm, bounds, custom) {
  vars <- cm$latent$laplace
  v <- intersect(vars, names(bounds))
  if (length(v) > 0) stop(sprintf("jaba: `%s` is integrated out with laplace(), so it cannot have `bounds`", v[1]), call. = FALSE)
  v <- intersect(vars, unlist(lapply(custom, `[[`, "replaces")))
  if (length(v) > 0) stop(sprintf("jaba: `%s` is integrated out with laplace(), so it has no step to replace", v[1]), call. = FALSE)
}

# ---- 標準差變成 0 -------------------------------------------------------------------

# 常態向量（兩個元素以上）的標準差掉到起始值的百萬分之一以下。沒有標 laplace() 的話，聯合密度在那裡沒有上界。
# joint：每列讀到整個向量、標準差要估、卻沒有標 laplace() 的向量
zero_sd_vectors <- function(cm, plan, setup, values) {
  out <- list(zero = character(), joint = character(), flat = character())
  if (!isTRUE(setup$use_prior) && is.null(setup$laplace)) return(out)
  for (v in setdiff(cm$est_vars, setup$latent)) {
    b <- plan[[v]]
    if (is.null(b) || (b$n_elem %||% 0) < 2) next
    k <- b$prior_decl
    fam <- cm$families[[k]]
    if (is.null(fam) || !identical(fam$type, "gauss") || fam$log_response || k %in% setup$weighted_decls) next
    s <- intersect(all.vars(fam$scale), setup$params)
    if (length(s) == 0 || !any(unlist(lapply(s, \(w) free_mask(cm, w, length(cm$values[[w]])))))) next
    marked <- v %in% setup$laplace$vars
    if (!marked && !setup$use_prior) next
    if (!marked && !is.null(b$curve)) out$joint <- c(out$joint, v)
    now <- eval_decl(cm, k, fam$scale, values)
    if (sum(now < 1e-6 * eval_decl(cm, k, fam$scale, cm$values)) < 2) next
    if (marked) out$flat <- union(out$flat, s) else out$zero <- c(out$zero, v)
  }
  out
}

report_zero_sd <- function(fit) {
  found <- fit$zero_sd
  sd_of <- \(v) paste(sprintf("`%s`", intersect(all.vars(fit$cm$families[[fit$plan[[v]]$prior_decl]]$scale), fit$cm$est_vars)), collapse = ", ")
  for (v in setdiff(found$joint, found$zero)) {
    warning(sprintf(paste("jaba: `%s` and its SD %s are estimated together, and the SD is then too small or 0. Write",
      "%s ~ normal(0, %s, dim = K) |> laplace(), or use cond_gibbs()"), v, sd_of(v), v, gsub("`", "", sd_of(v))), call. = FALSE)
  }
  for (v in found$zero) {
    warning(sprintf(paste("jaba: the SD of `%s` went to 0. This is not an estimate: the joint density has no upper limit there",
      "(converged = FALSE). %s"), v, if (v %in% found$joint) "Write |> laplace() after its prior, or use cond_gibbs()" else "Use cond_gibbs()"),
      call. = FALSE)
  }
  for (s in found$flat) {
    message(sprintf(paste("jaba: `%s` is 0, so the curve is a straight line and its band ignores any bend. gamma(2, 2) keeps the",
      "SD above 0"), s))
  }
}

# ---- 標準誤 --------------------------------------------------------------------------

# phi 的負 Hessian 與 J = d u_hat / d phi，都在自由尺度上，用中央差分。
# 差分的是梯度：權重、u_hat 與 V 取在那一點，期望目標（含 x_r）的導數就是 L 的梯度，每一點只要解一次 u。
# 有不是逐元素的區塊（Dirichlet、共變數矩陣）時，梯度直接差分 L
laplace_information <- function(cm, setup, blocks, values_at, v0, free, h = 1e-3) {
  setup$laplace$tol <- 1e-16
  blocks <- laplace_blocks(lapply(blocks, ecm_filter_block, setup = setup), setup)
  p <- length(v0)
  n_eval <- 0
  at <- function(v) {
    n_eval <<- n_eval + 1
    ecm_objective(cm, setup, values_at(v))
  }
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
  gradient <- function(v, o, d = 1e-4) {
    if (!easy) return(vapply(seq_len(p), \(j) (at(replace(v, j, v[j] + h))$value - at(replace(v, j, v[j] - h))$value) / (2 * h), numeric(1)))
    laplace_use(setup, o)
    g <- numeric(p)
    for (gr in groups) {
      f <- function(move) {
        values <- o$values
        w <- v
        w[gr$index] <- w[gr$index] + move
        values[[gr$b$var]] <- values_at(w)[[gr$b$var]]
        (if (is.null(gr$b$unit)) expected_block_target(cm, setup, gr$b, values, o$weights) else
          expected_unit_target(cm, setup, gr$b, values, o$weights))[gr$unit]
      }
      g[gr$index] <- (f(d) - f(-d)) / (2 * d)
    }
    g
  }
  u_of <- \(o) unlist(lapply(setup$laplace$vars, \(v) as.numeric(o$values[[v]])))
  H <- matrix(0, p, p)
  J <- matrix(0, setup$laplace$K, p)
  for (i in seq_len(p)) {
    up <- replace(v0, i, v0[i] + h)
    down <- replace(v0, i, v0[i] - h)
    o_up <- at(up)
    g_up <- gradient(up, o_up)
    o_down <- at(down)
    H[, i] <- (g_up - gradient(down, o_down)) / (2 * h)
    J[, i] <- (u_of(o_up) - u_of(o_down)) / (2 * h)
  }
  list(info = -(H + t(H)) / 2, J = J, V = at(v0)$x$V, n_eval = n_eval)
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

#' @export
smooth_curve.jaba_cond_ecm <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) {
  if (w %in% fit$zero_sd$zero) {
    stop(sprintf("jaba: the SD of `%s` went to 0, so the fit has no curve. Write |> laplace() after its prior, or use cond_gibbs()", w),
      call. = FALSE)
  }
  se <- cond_se(fit)
  smooth_curve(list(estimate = se$estimate, vcov = se$vcov), basis, slope = slope, w = w, at = at, level = level)
}
