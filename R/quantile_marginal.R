# 分位數模型（asymmetric_laplace()）的邊際對數概似。速度有封閉解，能力用等距的節點：
#   cross 型：lt ~ asymmetric_laplace(... - zeta, s, q)，zeta 是常態：分段的常態面積（src/ald_integral.cpp）
#   latent 型：zeta ~ asymmetric_laplace(m, s, q)，lt 是常態：兩段的封閉式
# 折點都在 zeta 上，積分掉之後對能力只剩高階導數不連續。梯形法的誤差是間距的四次方，Gauss-Hermite 收斂慢得多。

# 模型合不合這個形狀。不用這條路時回傳 NULL；有 ALD 卻不合時停下來說原因
quantile_frame <- function(cm) {
  dist <- vapply(cm$ir$decls, \(d) if (identical(d$type, "stoch")) d$dist else "", "")
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  latent <- cm$latent$quadrature
  if (length(latent) == 0) return(NULL)
  reads <- lapply(seq_along(cm$ir$decls), \(k) if (dist[k] == "") character() else
    intersect(latent, c(all.vars(cm$ir$decls[[k]]$rhs), target[k])))
  ald <- which(dist == "dald" & lengths(reads) > 0)
  if (length(ald) == 0) return(NULL)
  fail <- function(why) {
    stop(sprintf("jaba: the marginal likelihood of this quantile model is not available: %s. cond_fit_indices(type = \"conditional\") works", why),
      call. = FALSE)
  }
  if (length(latent) > 2) fail("it has more than two integrated variables")
  if (length(cm$latent$sum) > 0) fail("it has classes")
  # 折點全部要在同一個變數上，而且它在資料裡只出現在 ALD 的列（先驗自己是 ALD 時只看先驗）
  data_decls <- which(dist != "" & !target %in% cm$est_vars)
  z <- intersect(latent, target[ald])
  if (length(z) == 0) {
    z <- Filter(\(v) all(vapply(ald, \(k) v %in% reads[[k]], TRUE)) && all(dist[Filter(\(k) v %in% reads[[k]], data_decls)] == "dald"), latent)
    z <- z[length(z)]
  }
  if (length(z) == 0) fail("no single integrated variable is in all asymmetric_laplace() declarations")
  other <- setdiff(latent, z)
  prior <- defining_decl(cm, z)
  if (!dist[prior] %in% c("dnorm", "dald")) fail(sprintf("`%s` is neither normal() nor asymmetric_laplace()", z))
  n <- length(cm$values[[z]])
  if (length(other) == 1) {
    if (dist[defining_decl(cm, other)] != "dnorm") fail(sprintf("`%s` is not normal()", other))
    if (length(cm$values[[other]]) != n) fail(sprintf("`%s` and `%s` have different lengths", other, z))
    if (z %in% reads[[defining_decl(cm, other)]]) fail(sprintf("the mean of `%s` depends on `%s`", other, z))
  }
  used <- which(lengths(reads) > 0)
  for (k in used) {
    if (isTRUE(cm$ir$decls[[k]]$truncated) || target[k] %in% names(cm$ordered)) {
      fail(sprintf("`%s` is truncated or ordered", target[k]))
    }
    if (target[k] %in% setdiff(cm$est_vars, c(z, other))) fail(sprintf("the prior of `%s` depends on an integrated variable", target[k]))
  }
  # zeta[i] 的先驗只能讀同一個人的 theta[i]
  if (length(other) == 1) {
    r <- var_reads(cm, other)
    own <- which(cm$ir$row_decl == prior)
    at <- match(own, r$row)
    if (other %in% reads[[prior]] && !identical(as.integer(r$elem[at]), as.integer(cm$elem_of_row[[prior]]))) {
      fail(sprintf("`%s` does not read `%s` of the same person", z, other))
    }
  }
  with_z <- Filter(\(k) z %in% reads[[k]], data_decls)
  for (k in with_z) if (dist[k] != if (dist[prior] == "dald") "dnorm" else "dald") {
    fail(sprintf("`%s` reads `%s`, and it must be %s", target[k], z, if (dist[prior] == "dald") "normal()" else "asymmetric_laplace()"))
  }
  list(z = z, theta = other, prior = prior, type = if (dist[prior] == "dald") "latent" else "cross", n = n, with_z = with_z,
    smooth = Filter(\(k) length(reads[[k]]) > 0 && !k %in% with_z, data_decls), rest = Filter(\(k) length(reads[[k]]) == 0, data_decls),
    cm = cm, fail = fail)
}

# 每列屬於哪個人。兩個積分變數的元素要是同一個人
quantile_units <- function(fr, k) {
  cm <- fr$cm
  rows <- which(cm$ir$row_decl == k)
  unit <- NULL
  for (v in c(fr$z, fr$theta)) {
    r <- var_reads(cm, v)
    at <- match(rows, r$row)
    if (all(is.na(at))) next
    e <- r$elem[at]
    if (anyNA(e) || !is.null(unit) && !identical(as.integer(unit), as.integer(e))) {
      fr$fail(sprintf("a row of `%s` reads different persons in `%s` and `%s`", cm$ir$decls[[k]]$target, fr$z, fr$theta))
    }
    unit <- e
  }
  as.integer(unit)
}

# 先驗正負 8 個標準差之間的等距節點
even_nodes <- function(Q) {
  x <- seq(-8, 8, length.out = Q)
  w <- stats::dnorm(x)
  list(nodes = x, weights = w / sum(w))
}

# 一組參數值的每個人的對數概似。grid：能力的節點（標準常態）
quantile_loglik <- function(fr, values, grid) {
  cm <- fr$cm
  n <- fr$n
  z <- fr$z
  th <- fr$theta
  # 式子 e 在 theta = 0、1、z = 0、1 的值：截距與兩個係數。不是直線時停下來
  linear <- function(k, e, vars) {
    at <- function(tv, zv) {
      if (length(th) == 1) values[[th]][] <- tv
      values[[z]][] <- zv
      rep_len(as.numeric(eval_decl(cm, k, e, values)), cm$ir$decls[[k]]$n_rows)
    }
    c0 <- at(0, 0)
    ct <- if (length(th) == 1) at(1, 0) - c0 else 0 * c0
    cz <- at(0, 1) - c0
    if (any(abs(at(2, -1) - (c0 + (length(th) == 1) * 2 * ct - cz)) > 1e-7 * (1 + abs(c0) + abs(ct) + abs(cz)))) {
      fr$fail(sprintf("the mean of `%s` is not linear in `%s`", cm$ir$decls[[k]]$target, paste(c(th, z), collapse = "` and `")))
    }
    list(c0 = c0, ct = ct, cz = cz)
  }
  constant <- function(k, e) {
    if (any(all.vars(e) %in% c(th, z))) fr$fail(sprintf("the scale of `%s` depends on an integrated variable", cm$ir$decls[[k]]$target))
    rep_len(as.numeric(eval_decl(cm, k, e, values)), cm$ir$decls[[k]]$n_rows)
  }
  # 能力的節點（人 × 節點）與權重
  if (length(th) == 1) {
    p <- defining_decl(cm, th)
    a <- jaba.ir::ir_dist_args(cm$ir$decls[[p]])
    e <- cm$elem_of_row[[p]]
    m <- s <- numeric(n)
    m[e] <- constant(p, a$mean)
    s[e] <- constant(p, a$sd)
    X <- m + outer(s, grid$nodes)
    w <- log(grid$weights)
  } else {
    X <- matrix(0, n, 1)
    w <- 0
  }
  Q <- ncol(X)
  L <- matrix(0, n, Q)
  for (k in fr$smooth) {
    unit <- quantile_units(fr, k)
    for (q in seq_len(Q)) {
      values[[th]][] <- X[, q]
      L[, q] <- L[, q] + sum_by(decl_loglik(cm, k, values), unit, n)
    }
  }
  # 速度的先驗平均（人 × 節點）
  fam <- if (fr$type == "latent") cm$families[[fr$prior]] else {
    a <- jaba.ir::ir_dist_args(cm$ir$decls[[fr$prior]])
    list(eta = a$mean, scale = a$sd)
  }
  e <- cm$elem_of_row[[fr$prior]]
  by_unit <- \(x) replace(numeric(n), e, x)
  mean <- linear(fr$prior, fam$eta)
  M <- by_unit(mean$c0) + by_unit(mean$ct) * X
  scale <- by_unit(constant(fr$prior, fam$scale))
  parts <- lapply(fr$with_z, \(k) {
    f <- cm$families[[k]]
    y <- decl_target(cm, k, values)
    if (isTRUE(f$log_response)) y <- log(y)
    eta <- linear(k, f$eta)
    unit <- quantile_units(fr, k)
    list(unit = unit, resid = y - eta$c0 - eta$ct * X[unit, , drop = FALSE], cz = eta$cz, scale = constant(k, f$scale),
      q = if (identical(f$type, "ald")) constant(k, f$tau), jacobian = if (isTRUE(f$log_response)) -y else 0 * y)
  })
  unit <- unlist(lapply(parts, `[[`, "unit"))
  R <- do.call(rbind, lapply(parts, `[[`, "resid"))
  cz <- unlist(lapply(parts, `[[`, "cz"))
  s <- unlist(lapply(parts, `[[`, "scale"))
  if (fr$type == "latent") {
    # 常態的列合起來是 N(z; S1 / A, 1 / A)，再和 ALD 先驗做摺積
    A <- sum_by(cz^2 / s^2, unit, n)
    S1 <- sum_by_nodes(R * cz / s^2, unit, n)
    S2 <- sum_by_nodes(R^2 / s^2, unit, n)
    cst <- sum_by(-log(s) - 0.5 * log(2 * pi) + unlist(lapply(parts, `[[`, "jacobian")), unit, n)
    q <- by_unit(constant(fr$prior, fam$tau))
    has <- A > 0
    A1 <- ifelse(has, A, 1)
    L <- L + cst - 0.5 * S2 + has * (0.5 * S1^2 / A1 + 0.5 * log(2 * pi / A1) + normal_ald(S1 / A1, 1 / A1, M, scale, q))
  } else {
    q <- unlist(lapply(parts, `[[`, "q"))
    cst <- log(q * (1 - q) / s)
    # 殘差是 r - cz z = (r - cz m) - cz w。係數變成正的 1：負的殘差配 1 - q
    B <- R - cz * M[unit, , drop = FALSE]
    flat <- cz == 0
    if (any(flat)) fr$fail(sprintf("the coefficient of `%s` is 0 in some rows", z))
    flip <- cz > 0
    B <- ifelse(flip, -1, 1) * B / abs(cz)
    q <- ifelse(flip, 1 - q, q)
    order <- order(unit)
    start <- c(0L, cumsum(tabulate(unit, n)))
    L <- L + sum_by(cst + unlist(lapply(parts, `[[`, "jacobian")), unit, n) + .ald_speed_loglik(B, abs(cz) / s, q, order - 1L, as.integer(start), scale^2)
  }
  out <- row_logsumexp(L + rep(w, each = n))
  c(out, unlist(lapply(fr$rest, \(k) decl_loglik(cm, k, values))))
}

# log int N(z; zh, v) ALD(z; m, s, q) dz
normal_ald <- function(zh, v, m, s, q) {
  sd <- sqrt(v)
  d <- zh - m
  a <- q / s
  b <- (1 - q) / s
  up <- -a * d + a^2 * v / 2 + stats::pnorm((d - a * v) / sd, log.p = TRUE)
  down <- b * d + b^2 * v / 2 + stats::pnorm((-d - b * v) / sd, log.p = TRUE)
  top <- pmax(up, down)
  log(q * (1 - q) / s) + top + log(exp(up - top) + exp(down - top))
}

quantile_draws <- function(fit, fr, n_draws, n_nodes, tol = 1e-5) {
  cm <- fit$cm
  index <- draw_index(cm, colnames(fit$draws))
  check_monitored(cm, index, setdiff(cm$est_vars, c(fr$z, fr$theta)))
  rows <- spaced_draws(nrow(fit$draws), n_draws)
  centre <- values_from_draw(cm, draw_mean(fit), 1, index)
  if (!is.null(names(n_nodes))) {
    check_node_names(n_nodes, c(fr$z, fr$theta))
    n_nodes <- if (length(fr$theta) == 1 && fr$theta %in% names(n_nodes)) n_nodes[[fr$theta]]
  }
  Q <- if (length(fr$theta) == 0) 1 else n_nodes[1] %||% 81
  at <- \(values, Q) quantile_loglik(fr, values, even_nodes(Q))
  gap <- \(values, Q) if (length(fr$theta) == 0) 0 else max(abs(at(values, Q) - at(values, 2 * Q - 1)))
  grow <- \(Q) is.null(n_nodes) && Q < 600
  error <- gap(centre, Q)
  while (error > tol && grow(Q)) {
    Q <- 2 * Q - 1
    error <- gap(centre, Q)
  }
  repeat {
    ll <- do.call(rbind, lapply(rows, \(i) at(values_from_draw(cm, fit, i, index), Q)))
    total <- rowSums(ll)
    probe <- unique(c(which.min(total), which.max(total), 1L, length(rows)))
    error <- max(error, vapply(probe, \(i) gap(values_from_draw(cm, fit, rows[i], index), Q), 1))
    if (error <= tol || !grow(Q)) break
    Q <- 2 * Q - 1
    error <- gap(centre, Q)
  }
  if (!is.finite(error) || error > 1e-2) {
    warning(sprintf("jaba: the quadrature is not accurate: with %d nodes for `%s` the log-likelihood of one unit changes by %.2g on a finer grid. Use more `n_nodes`",
      as.integer(Q), fr$theta, error), call. = FALSE)
  }
  mid <- at(centre, Q)
  names <- c(as.character(unit_column(cm, fr$z, fr$n)), unlist(lapply(fr$rest, \(k) {
    v <- cm$ir$decls[[k]]$target
    elem_names(v, length(cm$values[[v]]))[cm$elem_of_row[[k]]]
  })))
  colnames(ll) <- names(mid) <- names
  list(loglik = ll, centre = mid, draw = rows, n_nodes = if (length(fr$theta) == 1) stats::setNames(Q, fr$theta), error = error)
}
