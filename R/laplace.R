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
# 這只在讀到積分變數的列都是常態、u 也不進 logit 或 probit 列時足夠。其他的模型 H 也隨節點權重與 u_hat 改變，
# 要補的項在 R/laplace_skew.R。標準誤與最後的檢查在 R/laplace_se.R。

laplace_text <- function(v) {
  sprintf(paste("jaba: cond_ecm() can integrate `%s` with laplace() only when it has a normal prior and enters normal, logit or",
    "probit rows through a sum such as Z %%*%% %s or as %s[index]"), v, v, v)
}

laplace_stop <- function(v, why = NULL) {
  stop(laplace_text(v), if (!is.null(why)) paste0(". Here ", why), ". Use cond_gibbs()", call. = FALSE)
}

# ecm_setup() 的最後：u 離開參數，它的先驗離開目標函數（laplace_objective() 自己算）
laplace_setup <- function(cm, plan, setup) {
  vars <- intersect(cm$est_vars, cm$latent$laplace)
  if (length(vars) == 0) return(setup)
  # u[person]：索引就是一個 0、1 的矩陣，和 Z %*% u 一樣算
  plan[vars] <- keep_seed(lapply(plan[vars], \(b) if (is.null(b$curve)) plan_curve(cm, b) else b))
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
  setup$laplace$skew <- !all(vapply(kids, gauss, logical(1)))
  # 事後分配不是常態、或 u_hat 移動時節點權重跟著變：CM 步改用 laplace_tilt() 的權重
  setup$laplace$tilt <- length(setup$laplace$on_latent) > 0 && (setup$laplace$skew || !all(vapply(setup$weighted_decls, gauss, logical(1))))
  setup$laplace$straight <- if (!setup$laplace$closed) {
    keep_seed(Filter(\(k) affine_in(cm$families[[k]]$eta, setup$latent) && !is.null(laplace_straight(cm, setup, k, jitter_values(cm, cm$values), TRUE)), setup$laplace$on_latent))
  }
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

# 殘差的斜率 C 會隨哪些參數改變（常態列的因素負荷），從式子看。這些參數的 CM 步要把 x_r 一起算進去
laplace_slopes <- function(cm, setup, weighted) {
  latent <- setup$latent
  out <- character()
  for (k in weighted) {
    eta <- cm$families[[k]]$eta
    C <- if (affine_in(eta, latent)) laplace_residual(cm, setup, k, jitter_values(cm, cm$values))
    if (is.null(C)) laplace_stop(setup$laplace$vars[1], sprintf("the mean of `%s` is not linear in the variable that is summed out", cm$ir$decls[[k]]$target))
    out <- union(out, intersect(setdiff(slope_reads(eta, latent), setup$laplace$vars), setup$params))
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

# 列的線性預測式 = e0 + C t。是的話每個節點只要乘加，不必整個式子再算一次。不是線性時是 NULL
laplace_straight <- function(cm, setup, k, values, check = FALSE) {
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  at <- \(Tm) eval_decl(cm, k, cm$families[[k]]$eta, set_latent_units(setup, values, Tm))
  zero <- matrix(0, n, D)
  e0 <- at(zero)
  C <- matrix(vapply(seq_len(D), \(d) at(replace(zero, cbind(seq_len(n), d), 1)) - e0, numeric(length(e0))), ncol = D)
  if (check) {
    Tm <- probe_units(n, D)
    if (!near(at(Tm), e0 + rowSums(C * Tm[latent_elem(setup, k), , drop = FALSE]))) return(NULL)
  }
  list(e0 = e0, C = C)
}

# 回傳函數 (放好節點 q 的 values, q) -> 線性預測式。X 是 node_values()
laplace_eta <- function(cm, setup, k, values, X) {
  if (!k %in% setup$laplace$straight) return(\(vq, q) eval_decl(cm, k, cm$families[[k]]$eta, vq))
  line <- laplace_straight(cm, setup, k, values)
  unit <- latent_elem(setup, k)
  function(vq, q) {
    eta <- line$e0
    for (d in seq_len(ncol(line$C))) eta <- eta + line$C[, d] * X[unit, q, d]
    eta
  }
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
laplace_deriv <- function(cm, k, values, eta = eval_decl(cm, k, cm$families[[k]]$eta, values)) {
  fam <- cm$families[[k]]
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
    # 先減平均再平方：標準差比平均小很多時（0.005 與 3），E[X^2] - E[X]^2 只剩捨入誤差
    off <- lapply(seq_len(D), \(d) matrix(X[, , d], n) - m[, d])
    cov_t <- function(d, e) rowSums(weights * off[[d]] * off[[e]])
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
    eta <- lapply(lap$on_latent, \(k) laplace_eta(cm, setup, k, values, X))
    d2 <- lapply(lap$on_latent, \(k) 0)
    for (q in seq_len(ncol(weights))) {
      vq <- set_node(setup, values, q)
      s <- matrix(0, n, lap$K)
      for (i in seq_along(lap$on_latent)) {
        k <- lap$on_latent[i]
        unit <- latent_elem(setup, k)
        d <- laplace_deriv(cm, k, vq, eta[[i]](vq, q))
        s <- s + by_unit(d$d1 * lap$Z[[as.character(k)]], unit, n)
        d2[[i]] <- d2[[i]] + weights[unit, q] * d$d2
      }
      ws <- weights[, q] * s
      mean_s <- mean_s + ws
      G <- G - crossprod(s, ws)
      for (d in seq_len(D)) Tm[[d]] <- Tm[[d]] + X[, q, d] * ws
    }
    for (i in seq_along(d2)) {
      Z <- lap$Z[[as.character(lap$on_latent[i])]]
      G <- G + crossprod(Z, d2[[i]] * Z)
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
  if (!lap$tilt) for (k in lap$weighted) x$rows[[as.character(k)]] <- laplace_rows(setup, k, fixed$res[[as.character(k)]]$C, x)
  for (i in seq_along(lap$vars)) {
    k <- lap$priors[[i]]
    x$rows[[as.character(k)]] <- diag(V)[lap$at[[i]]][cm$elem_of_row[[k]]]
  }
  if (lap$skew || lap$tilt) x <- laplace_skewed(cm, setup, now$values, now$u, now$weights, x, p)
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

# CM 步用的節點權重。x 是狀態裡的 x（laplace_objective() 的結果）
cm_weights <- function(state) state$x$tilt %||% state$weights

# CM 步要用的 x：evaluate() 的結果跟著狀態走，每一輪開始時放進 setup$laplace$now
laplace_use <- function(setup, state) {
  if (!is.null(setup$laplace)) setup$laplace$now$x <- state$x
}

# 宣告 k 每一列的 x。負荷改變時斜率也變，要用目前的值重算
laplace_x <- function(cm, setup, k, values) {
  lap <- setup$laplace
  now <- lap$now$x
  if (isTRUE(lap$tilt) && k %in% lap$on_latent && cm_is_gauss(cm, k)) {
    return(-2 * eval_decl(cm, k, cm$families[[k]]$scale, values)^2 * laplace_node_term(cm, setup, k, values))
  }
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
    e <- ch[[rows]]
    ok <- !is.na(e)
    for (add in laplace_extra(cm, setup, ch$decl, values)) out <- out + sum_by(add[ok], e[ok], n)
  }
  out
}

# 宣告 k 多出來的項，每列一個：-x_r / (2 sd_r^2) 與 laplace_linear_term()
laplace_extra <- function(cm, setup, k, values) {
  out <- list(laplace_linear_term(cm, setup, k, values))
  x <- laplace_x(cm, setup, k, values)
  # 標準差是 0 時 x 也是 0
  if (!is.null(x)) out <- c(list(ifelse(x == 0, 0, -0.5 * x / eval_decl(cm, k, cm$families[[k]]$scale, values)^2)), out)
  Filter(Negate(is.null), out)
}

# 多出來的項對宣告 k 的線性預測式的導數，每列一個（讀到積分變數時是第 q 個節點的部分）。
# 多變量常態的係數一次解完整個向量，沒有逐元素的步驟：cm_mvnormal() 把它加在正規方程式的右邊
laplace_row_slope <- function(cm, setup, k, values, q) {
  lap <- setup$laplace
  now <- lap$now$x
  key <- as.character(k)
  if (is.null(lap) || !(isTRUE(lap$tilt) && k %in% lap$on_latent)) return(now$linear[[key]] %||% 0)
  d <- laplace_deriv(cm, k, values)
  now$weights[latent_elem(setup, k), q] * (-now$kappa[[key]][, q] * d$d2 - 0.5 * now$var[[key]] * laplace_third(cm, k, values))
}

# 封閉解沒有包含 x_r 與線性項的區塊改用牛頓步：斜率依賴的（常態列的因素負荷），以及和 u 一起進 logit 列或 u 的先驗的
laplace_blocks <- function(blocks, setup) {
  lap <- setup$laplace
  if (is.null(lap)) return(blocks)
  more <- c(if (lap$skew || lap$tilt) c(lap$plain, lap$priors), if (lap$tilt) lap$on_latent)
  reads <- \(b) any(child_decls(b) %in% more)
  for (v in names(blocks)) {
    if (blocks[[v]]$update %in% c("normal", "lasso") && (!lap$tilt && v %in% lap$slopes || reads(blocks[[v]]))) blocks[[v]]$update <- "mh"
  }
  blocks
}

# 起始值：曲線的標準差從很小的值出發時 ECM 走得很慢，至少取典型大小（不超過預設起始值）的十分之一
laplace_start <- function(cm, plan, init) {
  sizes <- param_sizes(cm)$size
  for (v in cm$latent$laplace) {
    if (is.null(plan[[v]])) next
    s <- intersect(all.vars(cm$families[[plan[[v]]$prior_decl]]$scale), cm$est_vars)
    for (w in s) if (all(cm$values[[w]] > 0)) init[[w]][] <- pmax(init[[w]], 0.1 * pmin(cm$values[[w]], sizes[[w]], na.rm = TRUE))
  }
  enforce_fixed(cm, init)
}

# 沒有 laplace() 版本的功能
no_laplace <- function(cm, what, instead = NULL) {
  no_variational(cm)
  if (length(cm$latent$laplace) == 0) return(invisible())
  stop(sprintf("jaba: %s is not available with laplace(), which integrates `%s` out for all persons together%s", what, cm$latent$laplace[1],
    if (is.null(instead)) "" else paste0(". ", instead)), call. = FALSE)
}

laplace_options <- function(cm, bounds, custom) {
  vars <- cm$latent$laplace
  v <- intersect(vars, names(bounds))
  if (length(v) > 0) stop(sprintf("jaba: `%s` is integrated out with laplace(), so it cannot have `bounds`", v[1]), call. = FALSE)
  v <- intersect(vars, unlist(lapply(custom, `[[`, "replaces")))
  if (length(v) > 0) stop(sprintf("jaba: `%s` is integrated out with laplace(), so it has no step to replace", v[1]), call. = FALSE)
}

# ---- 標準差變成 0 -------------------------------------------------------------------

# 常態向量（兩個元素以上）的標準差掉到它的典型大小（R/scale.R）的百萬分之一以下。沒有標 laplace() 的話，聯合密度在那裡沒有上界。
# joint：每列讀到整個向量、標準差要估、卻沒有標 laplace() 的向量
zero_sd_vectors <- function(cm, plan, setup, values) {
  out <- list(zero = character(), joint = character(), flat = character())
  if (!isTRUE(setup$use_prior) && is.null(setup$laplace)) return(out)
  sizes <- param_sizes(cm)$size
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
    # fix() 只留一個自由元素時一列就夠
    if (sum(now < 1e-6 * stats::median(sizes[[v]])) < min(2, length(now))) next
    if (marked) out$flat <- union(out$flat, s) else out$zero <- c(out$zero, v)
  }
  out
}

# 標了 laplace() 就積得掉的向量
can_laplace <- function(cm, b) {
  cm$latent$laplace <- b$var
  length(cm$latent$sum) == 0 && isTRUE(keep_seed(plan_curve(cm, b))$curve$constant)
}

report_zero_sd <- function(fit) {
  found <- fit$zero_sd
  sd_of <- \(v) paste(sprintf("`%s`", intersect(all.vars(fit$cm$families[[fit$plan[[v]]$prior_decl]]$scale), fit$cm$est_vars)), collapse = ", ")
  for (v in setdiff(found$joint, found$zero)) {
    warn_as("jaba_boundary", sprintf(paste("`%s` and its SD %s are estimated together, and the SD is then too small or 0. Write",
      "%s ~ normal(0, %s, dim = K) |> laplace(), or use cond_gibbs()"), v, sd_of(v), v, gsub("`", "", sd_of(v))))
  }
  for (v in found$zero) {
    if (!is.null(fit$cm$fixed[[v]])) {
      warn_as("jaba_not_converged", sprintf(paste("the SD of `%s` went to 0. This is not an estimate: the joint density has no upper limit there",
        "(converged = FALSE). Use cond_gibbs()%s"), v,
        if (isFALSE(fit$cm$held[[v]]$as_data)) ", or count the fixed values with fix(as_data = TRUE)" else ""))
      next
    }
    warn_as("jaba_not_converged", sprintf(paste("the SD of `%s` went to 0. This is not an estimate: the joint density has no upper limit there",
      "(converged = FALSE). %s"), v, if (v %in% found$joint || can_laplace(fit$cm, fit$plan[[v]])) "Write |> laplace() after its prior, or use cond_gibbs()" else "Use cond_gibbs()"))
  }
  for (s in found$flat) {
    message(sprintf(paste("jaba: `%s` is 0, so the curve is a straight line and its band ignores any bend. gamma(2, 2) keeps the",
      "SD above 0"), s))
  }
}
