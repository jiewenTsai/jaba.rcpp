# cond_cavi() 的線性回應共變異數（Giordano、Broderick 與 Jordan 2018） -----------------------------
#
# 對數後驗加上 t * f 之後，q 的平均對 t 的導數就是 f 與每個參數的共變異數。q 的每個區塊是指數族，s 是它的
# 充分統計量，自然參數是 F(E[s]) 的導數。F 是 E_q[log p]，節點的權重、Polya-Gamma 與 half-t 的輔助變數都已經取最好的。
# 所以不動點的導數是
#   Sigma = V_ff + V_fs (I - G V_ss)^-1 G V_sf，G = F 的二階導數
# V 是 q 之下的共變異數，每個區塊各自一塊。f 是參數在自己的尺度上的值，不一定是 s 的線性組合（變異數 v 的 s 是 1/v 與 log v）。
#   常態             s = x、(x - m)^2，m 是現在的平均
#   變異數           s = 1 / v、log v
#   beta、dirichlet  s = 每個機率的 log
# 一列資料同時讀到兩組節點變數時，只有一組能取最好的，其他組的權重也當成 s。

cavi_lr_vcov <- function(fit, max_stats = 3000) {
  E <- fit$frame
  Q <- fit$q
  names <- names(cavi_elements(fit, "mean"))
  out <- matrix(NA_real_, length(names), length(names), dimnames = list(names, names))
  no <- function(why) {
    warning("jaba: the linear response covariance matrix is not available: ", why, ". The result is NA", call. = FALSE)
    out
  }
  if (!fit$converged) return(no("the fit did not converge"))
  if (!any(unlist(lapply(Q, `[[`, "sd")) > 0)) return(out)
  S <- cavi_lr_stats(E, Q)
  if (S$P > max_stats) return(no(sprintf("the model is too large (%d quantities, the limit is %d)", S$P, max_stats)))
  if (length(S$free) == 0) return(out)
  G <- cavi_lr_hessian(E, Q, S)
  if (!all(is.finite(G))) return(no("the second derivatives of the bound are not finite"))
  A <- diag(S$P) - S$root(t(S$root(G)))
  R <- tryCatch(chol((A + t(A)) / 2), error = \(e) NULL)
  flat <- "the bound is almost flat in one direction, so the parameters are not identified or depend on each other very strongly"
  if (is.null(R)) {
    low <- min(eigen((A + t(A)) / 2, symmetric = TRUE, only.values = TRUE)$values)
    return(no(if (low > -1e-4) flat else "the solution is not a strict maximum of the bound"))
  }
  # 最小的特徵值：反冪法。1 減去它是座標上升最慢的方向的收斂率
  x <- cos(2.4 * seq_len(S$P))
  for (i in 1:50) {
    x <- x / sqrt(sum(x^2))
    x <- backsolve(R, backsolve(R, x, transpose = TRUE))
  }
  if (1 / sqrt(sum(x^2)) < 1e-6) return(no(flat))
  GC <- S$to_free(G)
  K <- backsolve(R, S$root(GC), transpose = TRUE)
  V <- S$V_ff + S$to_free(t(GC)) + crossprod(K)
  V <- (V + t(V)) / 2
  d <- diag(V)
  bad <- !is.finite(d)
  if (any(bad)) {
    some <- names[S$free][bad]
    warning(sprintf("jaba: the variance of %s in q is not finite, so its linear response values are NA", paste(utils::head(some, 5), collapse = ", ")),
      call. = FALSE)
    V[bad, ] <- V[, bad] <- NA
  }
  if (any(d[!bad] <= 0)) return(no("it is not positive definite"))
  out[S$free, S$free] <- V
  out
}

# 充分統計量的編號與它們在 q 之下的共變異數。每個元素最多兩個：id[[v]] 是元素 × 2。
# root(x) = t(L) x，L L' = V_ss；to_free(x) = x V_sf（欄變成自由的參數）
cavi_lr_stats <- function(E, Q) {
  P <- 0
  id <- list()
  one <- list()
  dir <- list()
  names <- character()
  n_f <- 0
  for (v in names(Q)) {
    q <- Q[[v]]
    n <- length(q$mean)
    if (q$form == "dirichlet") {
      id[[v]] <- matrix(P + seq_len(n))
      P <- P + n
      for (e in split(which(q$sd > 0), E$blocks[[v]]$row[q$sd > 0])) {
        a <- q$alpha[e]
        s <- q$total[e[1]]
        dir <- c(dir, list(list(id = id[[v]][e], f = n_f + e, root = t(chol(diag(trigamma(a), length(a)) - trigamma(s))),
          fs = (diag(length(a)) - outer(a, 0 * a + 1 / s)) / s, ff = (diag(a / s, length(a)) - outer(a, a) / s^2) / (s + 1))))
      }
    } else {
      id[[v]] <- matrix(P + seq_len(2 * n), n)
      P <- P + 2 * n
      m <- cavi_lr_moments(q)
      m[q$sd == 0, ] <- 0
      one <- c(one, list(cbind(id[[v]], n_f + seq_len(n), m)))
    }
    n_f <- n_f + n
  }
  # 其他組節點變數的權重：一個單位一塊
  weights <- list()
  explicit <- unique(unlist(lapply(E$decls, \(D) if (length(D$groups) > 1) setdiff(D$groups, length(E$groups)))))
  for (g in explicit) {
    w <- E$W[[g]]
    weights[[g]] <- list(id = matrix(P + seq_along(w), nrow(w)), w = w)
    P <- P + length(w)
  }
  one <- do.call(rbind, one)
  if (is.null(one)) one <- cbind(0, 0, 0, cavi_lr_moments(list(form = "normal", mean = 0, sd = 0, lower = -Inf, upper = Inf)))[0, , drop = FALSE]
  l11 <- sqrt(one[, "v11"])
  l21 <- ifelse(l11 > 0, one[, "v12"] / l11, 0)
  l22 <- sqrt(pmax(one[, "v22"] - l21^2, 0))
  root <- function(x) {
    out <- 0 * x
    out[one[, 1], ] <- l11 * x[one[, 1], , drop = FALSE] + l21 * x[one[, 2], , drop = FALSE]
    out[one[, 2], ] <- l22 * x[one[, 2], , drop = FALSE]
    for (b in dir) out[b$id, ] <- crossprod(b$root, x[b$id, , drop = FALSE])
    # diag(w) - w w' = B B'，B = diag(sqrt(w)) - w sqrt(w)'
    for (k in weights) if (!is.null(k)) {
      r <- sqrt(k$w)
      unit <- rep(seq_len(nrow(r)), ncol(r))
      y <- x[as.vector(k$id), , drop = FALSE]
      out[as.vector(k$id), ] <- as.vector(r) * (y - rowsum(as.vector(k$w) * y, unit, reorder = FALSE)[unit, , drop = FALSE])
    }
    out
  }
  free <- which(unlist(lapply(Q, \(q) q$sd > 0), use.names = FALSE))
  to_free <- function(x) {
    out <- matrix(0, nrow(x), n_f)
    fin <- \(z) ifelse(is.finite(z), z, 0)
    out[, one[, 3]] <- x[, one[, 1], drop = FALSE] * rep(fin(one[, "f1"]), each = nrow(x)) + x[, one[, 2], drop = FALSE] * rep(fin(one[, "f2"]), each = nrow(x))
    for (b in dir) out[, b$f] <- x[, b$id, drop = FALSE] %*% t(b$fs)
    out[, free, drop = FALSE]
  }
  V_ff <- matrix(0, n_f, n_f)
  V_ff[one[, c(3, 3), drop = FALSE]] <- ifelse(is.finite(one[, "f1"] + one[, "f2"]), one[, "ff"], Inf)
  for (b in dir) V_ff[b$f, b$f] <- b$ff
  list(P = P, id = id, weights = weights, root = root, to_free = to_free, V_ff = V_ff[free, free, drop = FALSE], free = free)
}

# 每個元素的 Var(s1)、Cov(s1, s2)、Var(s2)、Cov(f, s1)、Cov(f, s2)、Var(f)
cavi_lr_moments <- function(q) {
  put <- \(v11, v12, v22, f1, f2, ff) cbind(v11 = v11, v12 = v12, v22 = v22, f1 = f1, f2 = f2, ff = ff)
  if (q$form == "normal") {
    s <- q$sd^2
    m3 <- 0 * s
    m4 <- 3 * s^2
    for (e in which(q$sd > 0 & (is.finite(q$lower) | is.finite(q$upper)))) {
      x <- cavi_trunc_nodes(q$mu[e], q$sigma[e], q$lower[e], q$upper[e])
      z <- x$x - sum(x$w * x$x)
      s[e] <- sum(x$w * z^2)
      m3[e] <- sum(x$w * z^3)
      m4[e] <- sum(x$w * z^4)
    }
    return(put(s, m3, m4 - s^2, s, m3, s))
  }
  if (q$form == "beta") {
    a <- q$shape1
    b <- q$shape2
    s <- a + b
    return(put(trigamma(a) - trigamma(s), -trigamma(s), trigamma(b) - trigamma(s), b / s^2, -a / s^2, a * b / (s^2 * (s + 1))))
  }
  a <- q$shape
  b <- q$scale
  f <- switch(q$form,
    variance = list(ifelse(a > 1, -1 / (a - 1), NA), ifelse(a > 1, q$mean / (a - 1), NA)),
    sd = list(ifelse(a > 0.5, -q$mean / (2 * b), NA), ifelse(a > 0.5, q$mean * (digamma(a) - digamma(pmax(a - 0.5, 1e-300))), NA)),
    precision = list(a / b^2, -1 / b))
  put(a / b^2, -1 / b, trigamma(a), f[[1]], f[[2]], q$sd^2)
}

# 截斷常態的節點與權重：Gauss-Legendre，放在有機率的那一段
cavi_trunc_nodes <- function(mu, sigma, lower, upper, n = 80) {
  a <- (lower - mu) / sigma
  b <- (upper - mu) / sigma
  hi <- min(b, sqrt(max(a, 0)^2 + 90))
  lo <- max(a, -sqrt(max(-b, 0)^2 + 90))
  g <- legendre(n, hi - lo)
  z <- lo + g$x
  w <- g$w * exp(-(z^2 - min(z^2)) / 2)
  list(x = mu + sigma * z, w = w / sum(w))
}

# F 的二階導數
cavi_lr_hessian <- function(E, Q, S) {
  P <- S$P
  G <- matrix(0, P, P)
  add <- function(i, j, x) {
    if (length(x) == 0) return()
    y <- rowsum(as.vector(x), as.vector(i) + P * (as.vector(j) - 1), reorder = FALSE)
    at <- as.numeric(rownames(y))
    G[at] <<- G[at] + y[, 1]
  }
  spread <- list()
  for (D in E$decls) {
    if (length(D$groups) == 0) D$n_col <- 1
    L <- cavi_lr_rows(E, Q, D, S)
    profiled <- which(!D$groups %in% which(!vapply(seq_along(E$groups), \(g) is.null(S$weights[g][[1]]), logical(1))))
    if (length(L$slots) > 0) {
      w <- cavi_weights(D, E$W)
      for (h in L$pairs) add(L$slots[[h$x]]$id, L$slots[[h$y]]$id, if (h$x == h$y) w * h$value else w * h$value)
    }
    # 其他組的權重也是未知數：一次導數就是那一格的下界
    slots <- lapply(L$slots, \(s) c(s, list(skip = integer())))
    r <- NULL
    for (h in setdiff(seq_along(D$groups), profiled)) {
      r <- r %||% cavi_full(cavi_rows(Q, D, E$X), D)
      # 不可能的類別權重是 0
      r[!is.finite(r)] <- 0
      k <- S$weights[[D$groups[h]]]
      slots <- c(slots, list(list(id = k$id[D$unit[[h]], D$at[[h]], drop = FALSE], g = r, skip = h)))
    }
    for (x in seq_along(slots)) for (y in seq_len(x - 1)) if (length(slots[[x]]$skip) > 0) {
      both <- c(slots[[x]]$skip, slots[[y]]$skip)
      value <- cavi_weights(D, E$W, skip = both) * slots[[if (length(slots[[y]]$skip) > 0) x else y]]$g
      add(slots[[x]]$id, slots[[y]]$id, value)
      add(slots[[y]]$id, slots[[x]]$id, value)
    }
    if (length(profiled) == 1) {
      g <- D$groups[profiled]
      spread[[as.character(g)]] <- c(spread[[as.character(g)]], lapply(slots, \(s) {
        list(id = s$id, unit = D$unit[[profiled]], node = D$at[[profiled]], x = cavi_full(cavi_weights(D, E$W, skip = c(profiled, s$skip)) * s$g, D))
      }))
    }
  }
  # 節點的權重取最好的：每個單位的下界對 s 的導數在節點之間的共變異數
  for (g in names(spread)) G <- G + cavi_lr_spread(E$W[[as.integer(g)]], spread[[g]], P)
  # half-t 的輔助變數取最好的
  for (v in names(Q)) {
    b <- E$blocks[[v]]
    if (!identical(b$prior, "half_t")) next
    i <- S$id[[v]][, 1]
    G[cbind(i, i)] <- G[cbind(i, i)] + (b$df + 1) / 2 * (b$df / (b$df * Q[[v]]$e_inv + 1 / b$scale0^2))^2
  }
  G
}

cavi_lr_spread <- function(W, slots, P) {
  n <- nrow(W)
  K <- ncol(W)
  G <- matrix(0, P, P)
  size <- max(1, floor(4e6 / (K * P)))
  for (u in split(seq_len(n), ceiling(seq_len(n) / size))) {
    parts <- lapply(slots, \(s) {
      at <- which(s$unit >= u[1] & s$unit <= u[length(u)])
      list(id = as.vector(s$id[at, ]), row = rep(s$unit[at] - u[1], length(s$node)) + length(u) * rep(s$node - 1, each = length(at)) + 1, x = as.vector(s$x[at, ]))
    })
    id <- unlist(lapply(parts, `[[`, "id"))
    if (length(id) == 0) next
    on <- sort(unique(id))
    N <- length(u) * K
    cell <- unlist(lapply(parts, `[[`, "row")) + N * (match(id, on) - 1)
    A <- matrix(sum_by(unlist(lapply(parts, `[[`, "x")), as.integer(cell), as.integer(N * length(on))), N)
    w <- as.vector(W[u, ])
    mean <- rowsum(w * A, rep(seq_along(u), K), reorder = FALSE)
    # 減掉平均再平方，權重很小的節點不必算
    A <- A - mean[rep(seq_along(u), K), , drop = FALSE]
    keep <- w > 1e-14
    G[on, on] <- G[on, on] + crossprod(sqrt(w[keep]) * A[keep, , drop = FALSE])
  }
  G
}

# 一個宣告每一列（每一欄）的下界對它讀到的統計量的導數：slots 是編號與一階導數（列 × 欄），pairs 是二階導數
cavi_lr_rows <- function(E, Q, D, S) {
  full <- \(x) cavi_full(x, D)
  if (D$type == "known") return(list(slots = list()))
  if (D$type %in% c("beta", "dirichlet")) {
    id <- S$id[[D$prob]]
    at <- \(j) full(cavi_pick(id[, j], D$elem))
    if (D$type == "dirichlet") return(list(slots = list(list(id = at(1), g = full(1)))))
    return(list(slots = list(list(id = at(1), g = full(D$y)), list(id = at(2), g = full(D$size - D$y)))))
  }
  M <- cavi_moments(Q, D, E$X)
  # f 是線性預測式（常態列是殘差），下界是 r(E[f], E[f^2])：一階與二階導數
  s2 <- cavi_square(D, M)
  r1 <- r11 <- r22 <- 0
  if (D$type == "gauss") {
    w <- cavi_precision(Q, D)$w
    r2 <- -w / 2
  } else if (D$type == "logit") {
    c <- sqrt(s2)
    small <- c < 1e-3
    h <- ifelse(small, 1 / 8 - s2 / 96, tanh(c / 2) / (4 * c))
    r1 <- D$kappa
    r2 <- -D$size * h
    r22 <- -D$size * ifelse(small, -1 / 96, (1 / (8 * cosh(pmin(c / 2, 300))^2) / c - tanh(c / 2) / (4 * c^2)) / (2 * c))
  } else {
    m <- cavi_first(D, M)
    sign <- ifelse(D$y > 0.5, 1, -1)
    u <- sign * m
    l <- exp(stats::dnorm(u, log = TRUE) - stats::pnorm(u, log.p = TRUE))
    r1 <- sign * l + m
    r2 <- -0.5
    r11 <- 1 - l * (u + l)
  }
  # 參數 j 的平均移動（變異數不變）與變異數變大時，E[f] 與 E[f^2] 的導數
  slope <- function(M, j) {
    s <- cavi_slope(D, M, j)
    list(f = s$c1, a = 2 * (s$cr + M[[j]]$m * s$c2), b = s$c2)
  }
  refs <- which(D$vars %in% names(Q))
  base <- lapply(refs, \(j) slope(M, j))
  slots <- list()
  for (i in seq_along(refs)) {
    id <- S$id[[D$vars[refs[i]]]]
    e <- D$elem[[refs[i]]]
    b <- base[[i]]
    slots <- c(slots, list(list(id = full(cavi_pick(id[, 1], e)), g = full(r1 * b$f + r2 * b$a), f = b$f, s = b$a),
      list(id = full(cavi_pick(id[, 2], e)), g = full(r2 * b$b), f = 0, s = b$b)))
  }
  n_par <- length(slots)
  pairs <- list()
  pair <- function(x, y, value) {
    value <- full(value)
    pairs <<- c(pairs, list(list(x = x, y = y, value = value)), if (x != y) list(list(x = y, y = x, value = value)))
  }
  for (k in seq_along(refs)) {
    # E[f]、E[f^2] 對每個引用的動差都是一次式，所以差分是精確的導數
    j <- refs[k]
    up <- down <- NULL
    if (k > 1) {
      step <- \(m, m2) replace(M, j, list(list(m = M[[j]]$m + m, m2 = M[[j]]$m2 + m2)))
      up <- step(1, 2 * M[[j]]$m)
      down <- step(0, 1)
    }
    for (i in seq_len(k)) for (a in 1:2) for (b in 1:2) {
      x <- 2 * (i - 1) + a
      y <- 2 * (k - 1) + b
      if (i == k && a > b) next
      value <- r11 * slots[[x]]$f * slots[[y]]$f + r22 * slots[[x]]$s * slots[[y]]$s
      if (i < k) {
        new <- slope(if (b == 1) up else down, refs[i])
        value <- value + r1 * (if (a == 1) new$f - base[[i]]$f else 0) + r2 * (if (a == 1) new$a - base[[i]]$a else new$b - base[[i]]$b)
      }
      pair(x, y, value)
    }
  }
  # 變異數：下界對 1 / v 是一次式
  for (t in seq_along(D$scales)) {
    s <- D$scales[[t]]
    id <- S$id[[s$var]]
    e_inv <- cavi_pick(Q[[s$var]]$e_inv, s$elem)
    slots <- c(slots, list(list(id = full(cavi_pick(id[, 1], s$elem)), g = full(-0.5 * w * s2 / e_inv)), list(id = full(cavi_pick(id[, 2], s$elem)), g = full(-0.5))))
    x <- n_par + 2 * t - 1
    for (y in seq_len(n_par)) pair(x, y, -0.5 * w / e_inv * slots[[y]]$s)
    for (o in seq_len(t - 1)) pair(x, n_par + 2 * o - 1, -0.5 * w * s2 / e_inv / cavi_pick(Q[[D$scales[[o]]$var]]$e_inv, D$scales[[o]]$elem))
  }
  list(slots = slots, pairs = pairs)
}

# ---- 線性回應的區間 --------------------------------------------------------------------

# 形式和 q 一樣、平均是 q 的平均、標準差換成 sd 的分配。sd 是 0（固定）或 NA 的元素不用
cavi_widen <- function(q, sd) {
  m <- q$mean
  q$sd <- sd
  on <- which(is.finite(sd) & sd > 0)
  s <- ifelse(is.finite(sd) & sd > 0, sd, 1)
  if (q$form == "normal") {
    q$mu <- m
    q$sigma <- s
    q$shape1 <- q$shape2 <- rep(NA_real_, length(m))
    for (e in on) {
      lo <- is.finite(q$lower[e])
      hi <- is.finite(q$upper[e])
      if (lo && hi) {
        # 兩邊都有界：拉長的 Beta
        w <- q$upper[e] - q$lower[e]
        x <- cavi_beta_of((m[e] - q$lower[e]) / w, s[e] / w)
        q$shape1[e] <- x[1]
        q$shape2[e] <- x[2]
      } else if (lo || hi) {
        side <- if (lo) 1 else -1
        end <- if (lo) q$lower[e] else q$upper[e]
        x <- cavi_trunc_of(side * (m[e] - end), s[e])
        q$mu[e] <- end + side * x[1]
        q$sigma[e] <- x[2]
      }
    }
    return(q)
  }
  if (q$form %in% c("beta", "dirichlet")) {
    x <- cavi_beta_of(m, s)
    n <- length(m)
    return(list(form = "beta", mean = m, sd = sd, shape1 = x[seq_len(n)], shape2 = x[n + seq_len(n)]))
  }
  if (q$form == "precision") {
    q$shape <- (m / s)^2
    q$scale <- q$shape / m
  } else if (q$form == "variance") {
    q$shape <- 2 + (m / s)^2
    q$scale <- m * (q$shape - 1)
  } else {
    # 標準差是 sqrt(IG(a, b))：變異係數決定 a
    size <- \(a) lgamma(a) - lgamma(a - 0.5)
    cv2 <- \(a) expm1(2 * size(a) - log(a - 1))
    a <- vapply(seq_along(m), \(e) {
      if (!e %in% on) return(2)
      exp(stats::uniroot(\(u) log(cv2(1 + exp(u))) - 2 * log(s[e] / m[e]), c(-20, 16), extendInt = "no", tol = 1e-10)$root) + 1
    }, numeric(1))
    q$shape <- a
    q$scale <- (m * exp(size(a)))^2
  }
  q
}

# 平均 m、標準差 s 的 Beta。s 大到沒有這樣的 Beta 時，機率幾乎都在兩端
cavi_beta_of <- function(m, s) {
  nu <- pmax(m * (1 - m) / s^2 - 1, 1e-3)
  c(m * nu, (1 - m) * nu)
}

# 截在 0 以上的常態，平均 m、標準差 s，給 mu 與 sigma。變異係數最多是 1（指數分配），更大的時候用指數分配
cavi_trunc_of <- function(m, s) {
  # alpha 是下界在標準常態上的位置
  parts <- function(a) {
    l <- exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, lower.tail = FALSE, log.p = TRUE))
    c(l - a, sqrt(max(1 + a * l - l^2, 1e-300)))
  }
  f <- \(a) parts(a)[2] / parts(a)[1] - s / m
  low <- -m / s - 1
  a <- if (f(30) <= 0) 30 else stats::uniroot(f, c(low, 30), tol = 1e-10)$root
  sigma <- m / parts(a)[1]
  c(-a * sigma, sigma)
}
