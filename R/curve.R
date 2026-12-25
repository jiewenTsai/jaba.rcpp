# 平滑曲線的權重：w ~ normal(m, sd)，資料列讀的是 Z %*% w ----------------------------------------
#
# 矩陣乘積讓每一列讀到 w 的每個元素，逐元素的隨機漫步走得很慢，而且 w 小的時候 sd 也小，兩者互相拖住。
# 這裡把 (sd, w) 一起抽：給定擴充變數，w 的條件分配是常態，所以可以先把 w 積掉、在 log sd 上做一次切片抽樣，
# 再從常態抽 w。兩步合起來就是從 (sd, w) 的聯合條件分配抽，和 sd 一開始在哪裡無關的部分越多，混合越好。

# 每列讀好幾個元素的區塊能不能整段抽、整段積掉。能的話 b$curve 記下要用的東西，和標準差一起抽的 update 是 "curve"：
# constant：Z 不依賴任何未知數；joint：可以和 w 一起抽的標準差（每個元素一筆），cols 是它管的 w
plan_curve <- function(cm, b) {
  v <- b$var
  b$basis <- basis_data(cm, v)
  k <- b$prior_decl
  prior <- cm$ir$decls[[k]]
  marked <- v %in% cm$latent$laplace
  if (prior$dist != "dnorm" || prior$truncated || v %in% c(names(cm$ordered), names(cm$fixed))) return(b)
  # 好幾個單位（每題一組步驟）的區塊照舊；標了 laplace() 的才收
  if (!marked && b$n_unit > 1 || b$n_elem > (if (marked) 1000 else 200) || length(b$children) == 0) return(b)
  ok <- vapply(b$children, \(ch) {
    fam <- cm$families[[ch$decl]]
    fam$type %in% c("logit", "probit", "gauss") && !isTRUE(ch$dynamic) &&
      !v %in% c(all.vars(fam$scale), all.vars(fam$size), all.vars(fam$tau))
  }, logical(1))
  if (!all(ok)) return(b)
  constant <- vapply(b$children, \(ch) curve_affine(cm, v, ch$decl), logical(1))
  if (anyNA(constant) || (!all(constant) && b$n_elem > 60)) return(b)
  b$curve <- list(constant = all(constant), joint = curve_scales(cm, v, k), cache = new.env(parent = emptyenv()))
  # 沒有標準差可以一起抽時就是一般的係數向量（"coef"，R/exact_steps.R，最多 200 個元素）
  if (length(b$curve$joint) > 0 || b$n_elem > 200) b$update <- "curve"
  b
}

# eta 是不是 c0 + Z w。NA：不是。TRUE：是，而且 Z 是常數。FALSE：是，但 Z 隨其他未知數改變
# 由式子決定，代值只確認算得出來
curve_affine <- function(cm, v, k) {
  eta <- cm$families[[k]]$eta
  if (!affine_in(eta, v)) return(NA)
  n <- length(cm$values[[v]])
  probe <- list(numeric(n), stats::rnorm(n), stats::rnorm(n))
  probe[[4]] <- probe[[2]] - 2.5 * probe[[3]]
  slopes <- lapply(1:2, \(state) {
    values <- jitter_values(cm, cm$values, include_discrete = TRUE)
    e <- tryCatch(lapply(probe, \(u) curve_eta(cm, k, v, values, u)), error = function(e) NULL)
    if (is.null(e) || !all(is.finite(unlist(e)))) return(NULL)
    d <- lapply(e[2:4], \(x) x - e[[1]])
    if (max(abs(d[[3]] - (d[[1]] - 2.5 * d[[2]]))) > 1e-8 * (1 + max(abs(unlist(e))))) return(NULL)
    d[[1]]
  })
  if (any(vapply(slopes, is.null, logical(1)))) return(NA)
  reads <- intersect(slope_reads(eta, v), cm$est_vars)
  !any(vapply(reads, \(w) any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))
}

curve_eta <- function(cm, k, v, values, u) {
  values[[v]][] <- u
  eval_decl(cm, k, cm$families[[k]]$eta, values)
}

# w 的標準差裡，可以和 w 一起抽的元素：先驗的 sd 就是某個變數的元素，而且那個元素只有 w 的先驗讀到
curve_scales <- function(cm, v, k) {
  fam <- cm$families[[k]]
  s <- intersect(all.vars(fam$scale), cm$est_vars)
  # sd 要正好是那個元素：max(s, 0.1) 在 s 大的時候看起來也是 s
  if (length(s) != 1 || !only_reads(fam$scale, s) || s %in% c(all.vars(fam$eta), names(cm$fixed), names(cm$ordered)) || is_discrete_var(cm, s)) return(list())
  pk <- defining_decl(cm, s)
  if (cm$ir$decls[[pk]]$dist %in% c("ddirch", "dmnorm", mat_dists) || !all(block_support(cm, pk)[1] >= 0)) return(list())
  reads <- var_reads(cm, s)
  row <- reads$row - cm$ir$gid0[k]
  mine <- cm$ir$row_decl[reads$row] == k
  if (sum(mine) != cm$ir$decls[[k]]$n_rows || anyDuplicated(row[mine])) return(list())
  elem <- integer(sum(mine))
  elem[row[mine]] <- reads$elem[mine]
  values <- cm$values
  for (i in 1:2) {
    x <- stats::runif(length(values[[s]]), 0.5, 2)
    values[[s]][] <- x
    if (!isTRUE(max(abs(eval_decl(cm, k, fam$scale, values) - x[elem])) < 1e-12)) return(list())
  }
  only_here <- setdiff(elem, reads$elem[!mine])
  lapply(sort(only_here), \(e) {
    list(var = s, elem = e, cols = cm$elem_of_row[[k]][elem == e], prior_decl = pk, prior_row = match(e, cm$elem_of_row[[pk]]))
  })
}

# 宣告 k 的 Z（列 × w 的元素）。Z 是常數時只算一次
curve_Z <- function(cm, b, k, values) {
  key <- as.character(k)
  if (!is.null(b$curve$cache[[key]])) return(b$curve$cache[[key]])
  n <- b$n_elem
  e0 <- curve_eta(cm, k, b$var, values, 0)
  Z <- vapply(seq_len(n), \(j) as.numeric(curve_eta(cm, k, b$var, values, replace(numeric(n), j, 1)) - e0), numeric(length(e0)))
  Z <- matrix(Z, ncol = n)
  if (b$curve$constant) b$curve$cache[[key]] <- Z
  Z
}

# 資料對 w 的精確度 M 與線性項 h（不含 w 的先驗）：log 密度是 -w'Mw / 2 + h'w。aug 是擴充變數
curve_parts <- function(cm, b, values, aug) {
  M <- matrix(0, b$n_elem, b$n_elem)
  h <- numeric(b$n_elem)
  for (ch in b$children) {
    k <- ch$decl
    fam <- cm$families[[k]]
    Z <- curve_Z(cm, b, k, values)
    c0 <- curve_eta(cm, k, b$var, values, 0)
    y <- decl_target(cm, k, values)
    if (fam$type == "logit") {
      om <- aug[[as.character(k)]]
      lin <- y - eval_decl_short(cm, k, fam$size, values) / 2 - om * c0
    } else if (fam$type == "probit") {
      om <- 1
      lin <- aug[[as.character(k)]] - c0
    } else {
      om <- 1 / eval_decl_short(cm, k, fam$scale, values)^2
      lin <- om * ((if (fam$log_response) log(y) else y) - c0)
    }
    if (length(om) == 1 && b$curve$constant) {
      key <- paste0("ZZ", k)
      if (is.null(b$curve$cache[[key]])) b$curve$cache[[key]] <- crossprod(Z)
      M <- M + om * b$curve$cache[[key]]
    } else {
      M <- M + crossprod(Z, om * Z)
    }
    h <- h + drop(crossprod(Z, lin))
  }
  list(M = M, h = h)
}

# w 先驗的平均與標準差，依元素排好
curve_prior <- function(cm, b, values) {
  a <- decl_args(cm, b$prior_decl, values)
  e <- cm$elem_of_row[[b$prior_decl]]
  mean <- numeric(b$n_elem)
  sd <- rep(1, b$n_elem)
  mean[e] <- a$mean
  sd[e] <- a$sd
  list(mean = mean, sd = sd)
}

# 一個標準差 s 與它管的權重 w[cols]。d = w - 平均，給定 s 時 d 的精確度是 Q diag(l + 1 / s^2) Q'，
# 線性項是 Q g。log_sd(s)：把 d 積掉之後 s 的對數條件密度
curve_group <- function(cm, values, part, prior, j, w) {
  i <- j$cols
  M <- part$M[i, i, drop = FALSE]
  h <- part$h[i] - drop(part$M[i, -i, drop = FALSE] %*% w[-i]) - drop(M %*% prior$mean[i])
  e <- eigen(M, symmetric = TRUE)
  l <- pmax(e$values, 0)
  g <- drop(crossprod(e$vectors, h))
  log_prior <- function(s) {
    values[[j$var]][j$elem] <- s
    decl_loglik(cm, j$prior_decl, values)[j$prior_row]
  }
  list(Q = e$vectors, l = l, g = g, log_sd = \(s) log_prior(s) - 0.5 * sum(log1p(l * s^2)) + 0.5 * sum(g^2 / (l + 1 / s^2)))
}

# (sd, w) 一起抽。不能一起抽的標準差當成已知，w 仍然整段從常態抽
curve_draw <- function(cm, b, state) {
  values <- state$values
  part <- curve_parts(cm, b, values, state$aug)
  prior <- curve_prior(cm, b, values)
  w <- as.numeric(values[[b$var]])
  for (j in b$curve$joint) {
    p <- curve_group(cm, values, part, prior, j, w)
    s <- exp(slice_step(\(t) p$log_sd(exp(t)) + t, log(max(values[[j$var]][j$elem], 1e-300))))
    q <- p$l + 1 / s^2
    # 亂數先轉到特徵向量上：抽到的值和特徵向量的正負號無關
    w[j$cols] <- prior$mean[j$cols] + drop(p$Q %*% (p$g / q + drop(crossprod(p$Q, stats::rnorm(length(q)))) / sqrt(q)))
    values[[j$var]][j$elem] <- s
  }
  i <- curve_rest(b)
  if (length(i) > 0) {
    p <- curve_rest_part(b, part, prior, i, w)
    w[i] <- backsolve(p$R, forwardsolve(t(p$R), p$h) + stats::rnorm(length(i)))
  }
  values[[b$var]][] <- w
  state$values <- values
  state
}

curve_rest <- function(b) setdiff(seq_len(b$n_elem), unlist(lapply(b$curve$joint, `[[`, "cols")))

curve_rest_part <- function(b, part, prior, i, w) {
  R <- chol(part$M[i, i, drop = FALSE] + diag(1 / prior$sd[i]^2, length(i)))
  list(R = R, h = part$h[i] - drop(part$M[i, -i, drop = FALSE] %*% w[-i]) + prior$mean[i] / prior$sd[i]^2)
}

# 一步切片抽樣（Neal, 2003）：往外踏再縮回。往外最多踏 m 步，左右的步數隨機分配，所以仍然保持目標分配
slice_step <- function(f, x, width = 1, m = 100) {
  y <- f(x) - stats::rexp(1)
  left <- x - stats::runif(1, 0, width)
  right <- left + width
  n_left <- floor(stats::runif(1, 0, m))
  n_right <- m - 1 - n_left
  while (n_left > 0 && isTRUE(f(left) > y)) {
    left <- left - width
    n_left <- n_left - 1
  }
  while (n_right > 0 && isTRUE(f(right) > y)) {
    right <- right + width
    n_right <- n_right - 1
  }
  repeat {
    new <- stats::runif(1, left, right)
    if (isTRUE(f(new) > y) || right - left < 1e-12) return(if (isTRUE(f(new) > y)) new else x)
    if (new < x) left <- new else right <- new
  }
}

# 和 w 一起抽的標準差不再需要自己的步驟。使用者換掉標準差的步驟時，w 只抽自己
curve_own <- function(own) {
  done <- list()
  for (v in names(own)[vapply(own, \(b) identical(b$update, "curve"), logical(1))]) {
    joint <- Filter(\(j) j$var %in% names(own), own[[v]]$curve$joint)
    own[[v]]$curve$joint <- joint
    for (j in joint) done[[j$var]] <- c(done[[j$var]], j$elem)
  }
  for (s in names(done)) if (setequal(done[[s]], seq_len(own[[s]]$n_elem))) own[[s]] <- NULL
  own
}

# cond_ecm() 與格點抽樣器沒有這種步驟：w 沒標 laplace() 時照逐元素的牛頓步
curve_blocks_numeric <- function(plan) {
  for (v in names(plan)) if (identical(plan[[v]]$update, "curve")) plan[[v]]$update <- "mh"
  plan
}

# 檢查：計畫的 (sd, w) 對數密度減掉整個模型的（擴充）對數聯合密度是常數。一個標準差一次，其他的固定
curve_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- curve_parts(cm, b, values, aug)
  prior <- curve_prior(cm, b, values)
  w0 <- as.numeric(values[[b$var]])
  spread <- function(log_q) {
    d <- vapply(seq_len(n_points), \(p) {
      x <- log_q()
      x$log_q - full_augmented_logjoint(cm, x$values, aug, aug_decls)
    }, numeric(1))
    diff(range(d))
  }
  out <- vapply(b$curve$joint, \(j) {
    p <- curve_group(cm, values, part, prior, j, w0)
    spread(\() {
      s <- stats::runif(1, 0.3, 1.5)
      q <- p$l + 1 / s^2
      z <- stats::rnorm(length(q))
      values[[j$var]][j$elem] <- s
      values[[b$var]][j$cols] <- prior$mean[j$cols] + drop(p$Q %*% (p$g / q + z / sqrt(q)))
      list(values = values, log_q = p$log_sd(s) + 0.5 * sum(log(q)) - 0.5 * sum(z^2))
    })
  }, numeric(1))
  i <- curve_rest(b)
  if (length(i) > 0) {
    p <- curve_rest_part(b, part, prior, i, w0)
    out <- c(out, spread(\() {
      z <- stats::rnorm(length(i))
      values[[b$var]][i] <- backsolve(p$R, forwardsolve(t(p$R), p$h) + z)
      list(values = values, log_q = -0.5 * sum(z^2))
    }))
  }
  max(out)
}
