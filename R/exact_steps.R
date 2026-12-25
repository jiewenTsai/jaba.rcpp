# 給定輔助變數就有精確條件分配的區塊 -------------------------------------------------------
#
# 這些區塊沒有直接的共軛分配，cond_plan() 記為 "mh"（ECM 與 jaba.code 照 "mh" 處理），另外記 b$exact：
#   "normal"  潛在變數的先驗是 asymmetric_laplace()：給定指數混合變數 v，先驗是常態
#   "coef"    一列讀到好幾個元素的常態先驗係數（X %*% beta）：給定擴充變數是多變量常態，每個單位一個向量
#   "scale"   ALD 的尺度、half-t 先驗的標準差或變異數：給定 half-t 的輔助變數是逆 Gamma
# cond_gibbs(mh = "newton")（預設）用精確抽樣；mh = "rw" 用隨機漫步。gibbs_plan() 決定用哪一個

exact_update <- function(cm, v, b) {
  d <- cm$ir$decls[[b$prior_decl]]
  types <- vapply(b$children, `[[`, character(1), "type")
  if (b$update != "mh" || length(b$children) == 0 || length(b$mvn_children) > 0 || v %in% names(cm$ordered) ||
    any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1)))) return(NULL)
  linear_ok <- all(types %in% c("logit", "probit", "gauss", "ald"))
  if (!is.null(b$unit)) {
    b <- coef_units(b)
    if (is.null(b) || d$dist != "dnorm" || !linear_ok) return(NULL)
    if (!all(vapply(b$children, \(ch) is_coef_affine(cm, b, ch), logical(1)))) return(NULL)
    return(c(b[c("unit_elems", "n_units", "dim")], exact = "coef"))
  }
  if (d$dist == "dald" && !d$truncated && linear_ok && all(vapply(b$children, \(ch) is_affine(cm, v, ch), logical(1)))) {
    return(list(exact = "normal"))
  }
  if (d$truncated || !d$dist %in% c("dinvgamma", "d_half_t_var", "d_half_t") || !all(types %in% c("gauss", "ald"))) return(NULL)
  # half_t() 的參數是標準差：反應的標準差要和它成正比，ALD 的尺度不行
  sd <- d$dist == "d_half_t"
  if (sd && any(types == "ald")) return(NULL)
  ok <- !any(vapply(b$children, \(ch) v %in% all.vars(cm$families[[ch$decl]]$tau), logical(1))) &&
    all(vapply(b$children, \(ch) is_scale_linear(cm, v, ch, if (ch$type == "ald" || sd) 1 else 2), logical(1)))
  if (ok) list(exact = "scale", sd = sd)
}

# ---- 抽樣器實際用的計畫 ---------------------------------------------------------------

# mh = "newton"：有精確抽樣的區塊改用它，加上自動找到的題目步驟。
# mh = "rw"：只有使用者要求的合併步驟（joint =、marginalize =）
gibbs_plan <- function(plan, mh) {
  groups <- attr(plan, "groups")
  if (mh == "rw") groups <- Filter(\(g) !isTRUE(g$auto), groups)
  asked <- unlist(lapply(groups, \(g) c(g$vars, g$out)))
  for (v in names(plan)) {
    if (!is.null(plan[[v]]$exact) && (mh == "newton" || v %in% asked)) plan[[v]]$update <- plan[[v]]$exact
  }
  attr(plan, "groups") <- groups
  attr(plan, "resolved") <- TRUE
  plan
}

# 這次掃描的合併步驟：計畫要先經過 gibbs_plan()，而且步驟的變數都沒有被使用者的步驟取代
plan_groups <- function(plan, own = plan) {
  if (!isTRUE(attr(plan, "resolved"))) return(list())
  Filter(\(g) all(c(g$vars, g$out) %in% names(own)), attr(plan, "groups"))
}

# ---- 先驗是 ALD 的常態區塊 ---------------------------------------------------------------

# 給定混合變數 v：x ~ N(mu + shift v, k2 sigma v)
prior_ald_part <- function(cm, b, values, aug) {
  k <- b$prior_decl
  v <- aug[[as.character(k)]]
  a <- ald_terms(cm, k, values)
  e <- cm$elem_of_row[[k]]
  w <- 1 / (a$k2 * a$sigma * v)
  prec <- rep(1, b$n_elem)
  num <- numeric(b$n_elem)
  prec[e] <- w
  num[e] <- w * (eval_decl(cm, k, cm$families[[k]]$eta, values) + a$shift * v)
  list(prec = prec, num = num)
}

is_ald_prior <- function(cm, b) b$update == "normal" && cm$ir$decls[[b$prior_decl]]$dist == "dald"

# ---- 係數向量 ------------------------------------------------------------------------

# 單位 × 位置的元素表。單位大小不同時沒有
coef_units <- function(b) {
  D <- max(b$pos)
  if (b$n_elem != D * b$n_unit || D > 200) return(NULL)
  U <- matrix(0L, b$n_unit, D)
  U[cbind(b$unit, b$pos)] <- seq_len(b$n_elem)
  b$unit_elems <- U
  b$n_units <- b$n_unit
  b$dim <- D
  b$children <- lapply(b$children, \(ch) {
    ch$unit <- ch$unit_row
    ch
  })
  b
}

is_coef_affine <- function(cm, b, child) {
  fam <- cm$families[[child$decl]]
  scales <- Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau))
  if (b$var %in% unlist(lapply(scales, all.vars)) || !affine_in(fam$eta, b$var)) return(FALSE)
  rows <- !is.na(child$unit)
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    co <- suppressWarnings(tryCatch(mvn_coef(cm, b, child, values), error = function(e) NULL))
    if (is.null(co)) return(FALSE)
    u <- matrix(stats::rnorm(length(b$unit_elems)), b$n_units)
    values[[b$var]][as.vector(b$unit_elems)] <- as.vector(u)
    eta <- eval_decl(cm, child$decl, fam$eta, values)[rows]
    pred <- co$c0[rows] + rowSums(co$C[rows, , drop = FALSE] * u[child$unit[rows], , drop = FALSE])
    if (!all(is.finite(eta)) || !all(is.finite(pred)) || !same_eta(eta, pred, co$c0[rows])) return(FALSE)
  }
  TRUE
}

# 每個單位的精確度（D × D × 單位）與線性項（單位 × D）
coef_conditional <- function(cm, b, values, aug) {
  b <- coef_units(b)
  p <- prior_normal_part(cm, b, values)
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  for (i in seq_len(D)) Q[i, i, ] <- p$prec[b$unit_elems[, i]]
  num <- matrix(p$num[b$unit_elems], b$n_units)
  for (ch in b$children) {
    r <- child_mvn_part(cm, b, ch, values, aug[[as.character(ch$decl)]])
    Q <- Q + r$Q
    num <- num + r$num
  }
  list(Q = Q, num = num, unit_elems = b$unit_elems)
}

coef_draw <- function(cm, b, values, aug) {
  part <- coef_conditional(cm, b, values, aug)
  U <- part$unit_elems
  lim <- normal_limits(cm, b, values)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  x <- as.vector(values[[b$var]])
  if (all(free) && all(is.infinite(unlist(lim)))) {
    x[as.vector(U)] <- as.vector(matrix(mvn_draw_units(part$Q, part$num), nrow(U)))
  } else {
    for (i in seq_len(nrow(U))) x[U[i, ]] <- draw_given(part$Q[, , i], part$num[i, ], x[U[i, ]], free[U[i, ]], lim$lower[U[i, ]], lim$upper[U[i, ]])
  }
  values[[b$var]][] <- x
  values
}

# 截斷常態先驗的界限，依元素排好
normal_limits <- function(cm, b, values) {
  k <- b$prior_decl
  lower <- rep(-Inf, b$n_elem)
  upper <- rep(Inf, b$n_elem)
  if (cm$ir$decls[[k]]$truncated) {
    bounds <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lower[e] <- bounds$lower
    upper[e] <- bounds$upper
  }
  list(lower = lower, upper = upper)
}

# N(Q^-1 h, Q^-1) 抽一次，給定固定的元素（free 是 FALSE），限制在 [lower, upper]
draw_given <- function(Q, h, x, free, lower, upper) {
  if (!any(free)) return(x)
  Q <- matrix(Q, length(x))
  h <- h - as.vector(Q[, !free, drop = FALSE] %*% x[!free])
  x[free] <- draw_mvn_box(Q[free, free, drop = FALSE], h[free], lower[free], upper[free], x[free])
  x
}

# 截斷的多變量常態：先整個抽，最多 50 次，都落在外面時從現在的值 x 出發逐個元素抽一輪。
# 「50 次都失敗」和 x 無關，所以兩種做法混在一起仍然保持不變分配
draw_mvn_box <- function(Q, h, lower, upper, x) {
  R <- chol(Q)
  m <- backsolve(R, forwardsolve(t(R), h))
  d <- length(h)
  if (all(is.infinite(lower)) && all(is.infinite(upper))) return(m + backsolve(R, stats::rnorm(d)))
  for (i in 1:50) {
    new <- m + backsolve(R, stats::rnorm(d))
    if (all(new >= lower & new <= upper)) return(new)
  }
  if (is.null(x)) return(NULL)
  for (i in seq_len(d)) {
    num <- h[i] - sum(Q[i, -i] * x[-i])
    x[i] <- .draw_tgauss(Q[i, i], num, lower[i], upper[i])
  }
  x
}

# ---- 尺度 ----------------------------------------------------------------------------

# 變異數或 ALD 尺度 s 的概似部分 s^-shape exp(-rate / s)。
# 常態列：shape 1/2、rate r^2 / (2 c)（變異數是 c s）。
# ALD 列（尺度是 c s）：混合變數積分掉之後密度就是 (c s)^-1 exp(-rho(r) / (c s))，rho(r) = r (tau - I(r < 0))，
# 所以 shape 1、rate rho(r) / c，不需要混合變數。給定混合變數的版本（shape 3/2）也共軛，但兩者互相拉住，
# 鏈走得很慢。因此這一步要排在擴充變數之前
scale_part <- function(cm, b, values) {
  shape <- rate <- numeric(b$n_elem)
  for (ch in b$children) {
    k <- ch$decl
    fam <- cm$families[[k]]
    rows <- used_rows(ch$elem)
    y <- decl_target(cm, k, values)
    if (isTRUE(fam$log_response)) y <- log(y)
    r <- y - eval_decl(cm, k, fam$eta, values)
    one <- values
    one[[b$var]][] <- 1
    c1 <- eval_decl(cm, k, fam$scale, one)
    if (ch$type == "ald") {
      s <- 1
      q <- r * (eval_decl(cm, k, fam$tau, values) - (r < 0)) / c1
    } else {
      s <- 0.5
      q <- r^2 / (2 * c1^2)
    }
    e <- pick(ch$elem, rows)
    shape <- shape + sum_by(rep(s, length(e)), e, b$n_elem)
    rate <- rate + sum_by(as.vector(pick(q, rows)), e, b$n_elem)
  }
  list(shape = shape, rate = rate)
}

# 先驗的部分。half-t：s | u ~ IG(df / 2, df / u)，u ~ IG(1 / 2, 1 / A^2)（Huang & Wand, 2013）。
# u 每次從目前的 s 重抽，不必存
scale_prior <- function(cm, b, values, s) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  shape <- rate <- rep(1, b$n_elem)
  if (cm$ir$decls[[k]]$dist == "dinvgamma") {
    shape[e] <- a$shape
    rate[e] <- 1 / a$rate
  } else {
    u <- 1 / stats::rgamma(length(e), (a$df + 1) / 2, rate = a$df / s[e] + 1 / a$scale^2)
    shape[e] <- a$df / 2
    rate[e] <- a$df / u
  }
  list(shape = shape, rate = rate)
}

scale_draw <- function(cm, b, values) {
  x <- as.vector(values[[b$var]])
  prior <- scale_prior(cm, b, values, if (isTRUE(b$sd)) x^2 else x)
  part <- scale_part(cm, b, values)
  new <- 1 / stats::rgamma(b$n_elem, prior$shape + part$shape, rate = prior$rate + part$rate)
  values[[b$var]][] <- if (isTRUE(b$sd)) sqrt(new) else new
  enforce_fixed(cm, values)
}

# ---- 對照檢查（cond_check_conditionals()） -----------------------------------------------

coef_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- coef_conditional(cm, b, values, aug)
  U <- part$unit_elems
  lim <- normal_limits(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- as.vector(random_point_block(cm, b, values))
    values[[b$var]][] <- x
    log_q <- sum(vapply(seq_len(nrow(U)), \(i) {
      xi <- x[U[i, ]]
      sum(xi * part$num[i, ]) - 0.5 * sum(xi * (matrix(part$Q[, , i], ncol(U)) %*% xi))
    }, numeric(1)))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# 給定輔助變數 u：half-t 先驗換成 IG(df / 2, df / u)
scale_spread <- function(cm, b, values, n_points) {
  sd <- isTRUE(b$sd)
  x0 <- as.vector(values[[b$var]])
  prior <- scale_prior(cm, b, values, if (sd) x0^2 else x0)
  part <- scale_part(cm, b, values)
  log_ig <- \(s, shape, rate) sum(-(shape + 1) * log(s) - rate / s)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- as.vector(random_point_block(cm, b, values))
    values[[b$var]][] <- x
    s <- if (sd) x^2 else x
    joint <- full_logjoint(cm, values, b$cut) - sum(decl_loglik(cm, b$prior_decl, values)) +
      log_ig(s, prior$shape, prior$rate)
    log_ig(s, prior$shape + part$shape, prior$rate + part$rate) - joint
  }, numeric(1))
  diff(range(diffs))
}

# ---- 尺度和它的潛在變數一起縮放 ----------------------------------------------------------
#
# z ~ N(mu, v) 或 ALD(mu, v, tau)，v 是 "scale" 區塊，或隨機漫步的標準差（half_normal() 之類的先驗）。給定 z 抽 v 時，v 一次只能走 1 / sqrt(z 的個數) 那麼遠；
# 資料對 z 的資訊不多時（分位數的潛在迴歸）鏈走得很慢。這一步固定標準化的殘差：
#   v -> v c（標準差、ALD 尺度）或 v c^2（變異數），z -> mu + (z - mu) c
# z 的先驗密度乘上 Jacobian 不變，所以沿著 log c 的目標只剩 v 的先驗（加 Jacobian）與讀到 z 的列的概似。
# 用切片抽樣。概似沒有擴充變數，所以放在用到擴充變數的步驟之後（Yu & Meng, 2011 的交錯策略）

rescale_pairs <- function(cm, own) {
  out <- list()
  # 隨機漫步的標準差：反應的標準差要和它成正比
  mh_sd <- \(b) b$update == "mh" && is.null(b$unit) && identical(as.numeric(b$support), c(0, Inf)) && length(b$children) == 1 &&
    b$children[[1]]$type == "gauss" && !isTRUE(b$children[[1]]$dynamic) && !is.null(b$children[[1]]$elem) &&
    isTRUE(tryCatch(is_scale_linear(cm, b$var, b$children[[1]], 1), error = function(e) FALSE))
  for (b in Filter(\(b) b$update == "scale" || mh_sd(b), own)) {
    if (length(b$children) != 1 || b$n_elem > 5 || !all(b$free %||% TRUE)) next
    k <- b$children[[1]]$decl
    z <- own[[cm$ir$decls[[k]]$target]]
    if (is.null(z) || !z$update %in% c("normal", "coef", if (b$update == "mh") "mh") || !is_linear(z) || length(z$children) == 0 || length(z$mvn_children) > 0) next
    if (!all(z$free %||% TRUE) || z$var %in% names(cm$ordered) || cm$ir$decls[[k]]$truncated || !is.null(z$cut) || !is.null(b$cut)) next
    if (any(vapply(z$children, \(ch) isTRUE(ch$dynamic), logical(1)))) next
    if (z$n_elem != cm$ir$decls[[k]]$n_rows) next
    power <- if (b$children[[1]]$type == "ald" || isTRUE(b$sd) || b$update == "mh") 1 else 2
    out <- c(out, list(list(scale = b$var, latent = z$var, decl = k, elem = b$children[[1]]$elem, power = power, block = b,
      children = vapply(z$children, `[[`, integer(1), "decl"), always = b$update == "scale", name = sprintf("(rescale %s, %s)", b$var, z$var))))
  }
  out
}

# 隨機漫步的標準差：資料對 z 的資訊多時（20 題的能力）不需要這一步，它要好幾次求值。燒入期看四次
# 「概似的精確度 / 先驗的精確度」的中位數，最後三次都在 2 以上就不做，之後固定
rescale_learn <- function(cm, plan, state, it, n_burn) {
  if (is.null(state$moves) || n_burn < 40 || !it %in% ((1:4 * n_burn) %/% 4)) return(state)
  for (r in Filter(\(r) !r$always, state$rescale)) {
    z <- plan[[r$latent]]
    sd <- eval_decl(cm, r$decl, cm$families[[r$decl]]$scale, state$values)
    s <- tryCatch(elem_size(cm, z, state$values, stats::median(sd), target = block_likelihood), error = function(e) NA_real_)
    ratio <- stats::median(sd)^2 / stats::median(s, na.rm = TRUE)^2
    seen <- utils::tail(c(state$informed[[r$name]], if (is.finite(ratio)) ratio else 0), 3)
    state$informed[[r$name]] <- seen
  }
  state
}

rescale_skip <- function(state, r) !r$always && length(state$informed[[r$name]]) > 0 && min(state$informed[[r$name]]) > 2

rescale_draw <- function(cm, r, values) {
  fam <- cm$families[[r$decl]]
  k0 <- r$block$prior_decl
  for (j in seq_len(r$block$n_elem)) {
    rows <- which(r$elem == j)
    if (length(rows) == 0) next
    at <- cm$elem_of_row[[r$decl]][rows]
    mu <- rep_len(eval_decl(cm, r$decl, fam$eta, values), length(r$elem))[rows]
    z <- as.vector(values[[r$latent]])[at]
    v <- values[[r$scale]][j]
    put <- function(d) {
      values[[r$scale]][j] <- v * exp(r$power * d)
      values[[r$latent]][at] <- mu + (z - mu) * exp(d)
      values
    }
    target <- function(d) {
      new <- put(d)
      sum(decl_loglik(cm, k0, new)) + r$power * d + sum(vapply(r$children, \(k) sum(decl_loglik(cm, k, new)), numeric(1)))
    }
    values <- put(slice_draw(target, 3 / sqrt(length(rows))))
  }
  values
}
