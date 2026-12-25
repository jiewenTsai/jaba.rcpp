# 題目參數的聯合步驟：同一題的兩個常態區塊（鑑別度與難度）一起提議，擴充變數積分掉 ----------------
#
# 給定 theta，2PL 的 (a, b) 高度相關（容易的題目是一條彎的脊），逐一從 PG 條件分配抽時走得很慢。
# 這一步把每題的兩個參數一起提議：N(x + G(x)^-1 g(x), G(x)^-1)，g 是對數後驗的梯度，G 是 Fisher 資訊
# 加上先驗的部分。提議與位置有關，接受率用到兩個方向的提議密度。目標沒有 PG（或 Albert-Chib）變數，
# 所以要排在擴充變數之前。它是額外的一步：後面的 a、b 仍然從條件分配各抽一次。
#
# eta = e0 + a t + b u + a b w。w = 0 時座標是 (a, b)；u = 0 時座標是 (a, d)，d = a b
# （a (theta - b) 的截距），logit 概似在 (a, d) 上是對數凹的，先驗仍然是 (a, b) 的，多一個 Jacobian 1 / |a|

# 兩個區塊能不能組成一個題目步驟：同樣的宣告、每一列讀到同一個編號、預測式是上面的形式。
# 可以時回傳群組，否則回傳 NULL
item_group <- function(cm, a, b) {
  if (is.null(item_key(a)) || !identical(item_key(a), item_key(b))) return(NULL)
  forms <- unique(unlist(lapply(1:2, \(i) {
    values <- jitter_values(cm, cm$values)
    vapply(a$children, \(ch) item_form(item_parts(cm, a, b, ch, values)), character(1))
  })))
  if (length(forms) != 1 || forms == "none") return(NULL)
  # 哪一項永遠是 0 由式子決定：係數裡有 max(k - 5, 0) 的項，代幾組值都是 0，之後不是
  sure <- vapply(a$children, \(ch) {
    eta <- cm$families[[ch$decl]]$eta
    switch(forms, linear = affine_in(eta, c(a$var, b$var)), first = !b$var %in% offset_reads(eta, a$var),
      second = !a$var %in% offset_reads(eta, b$var))
  }, logical(1))
  if (!all(sure)) return(NULL)
  vars <- c(a$var, b$var)
  if (forms == "second") vars <- rev(vars)
  list(kind = "item", vars = vars, form = if (forms == "linear") "linear" else "product", name = paste(vars, collapse = " + "))
}

# 比對用：讀到區塊的宣告與每一列的編號。不能進題目步驟的區塊給 NULL
item_key <- function(b) {
  ok <- b$update == "normal" && length(b$mvn_children) == 0 && length(b$children) > 0 && is.null(b$cut) &&
    all(vapply(b$children, \(ch) ch$type %in% c("logit", "probit") && !isTRUE(ch$dynamic) && !isTRUE(ch$multi), logical(1)))
  if (ok) c(list(b$n_elem), lapply(b$children, \(ch) list(ch$decl, ch$elem)))
}

# 一個子宣告的預測式拆成 e0、t、u、w（每列一個數，乘上兩個變數的 affine_step()，只用來看哪一項是 0）
item_parts <- function(cm, a, b, child, values) {
  fam <- cm$families[[child$decl]]
  ta <- affine_step(a, values)
  tb <- affine_step(b, values)
  eta <- function(x, y) {
    values[[a$var]][] <- x * ta
    values[[b$var]][] <- y * tb
    eval_decl(cm, child$decl, fam$eta, values)
  }
  e0 <- eta(0, 0)
  t <- eta(1, 0) - e0
  u <- eta(0, 1) - e0
  list(e0 = e0, t = t, u = u, w = eta(1, 1) - e0 - t - u, rows = !is.na(child$elem))
}

item_form <- function(p) {
  zero <- \(x) max(abs(x[p$rows]), 0) <= 1e-10 * max(abs(p$e0[p$rows]), abs(p$t[p$rows]), abs(p$u[p$rows]), abs(p$w[p$rows]), 0)
  if (zero(p$w)) return("linear")
  if (zero(p$u)) return("first")
  if (zero(p$t)) return("second")
  "none"
}

# 自動找：每兩個（剛好兩個）讀法完全相同的常態區塊
find_item_groups <- function(cm, blocks) {
  keys <- Filter(Negate(is.null), lapply(blocks, item_key))
  used <- character()
  out <- list()
  for (v in names(keys)) {
    if (v %in% used) next
    same <- names(keys)[vapply(keys, identical, logical(1), y = keys[[v]])]
    used <- c(used, same)
    if (length(same) != 2) next
    g <- item_group(cm, blocks[[same[1]]], blocks[[same[2]]])
    if (!is.null(g)) out <- c(out, list(c(g, auto = TRUE)))
  }
  out
}

# 一次掃描裡不變的部分：預測式的係數、先驗、界限
item_target <- function(cm, plan, g, values) {
  a <- plan[[g$vars[1]]]
  b <- plan[[g$vars[2]]]
  n <- a$n_elem
  ta <- affine_step(a, values)
  tb <- affine_step(b, values)
  rows <- lapply(a$children, \(ch) {
    k <- ch$decl
    fam <- cm$families[[k]]
    # w 與 u 有一個是 0，只要求三次值
    eta <- function(x, y) {
      values[[a$var]][] <- x * ta
      values[[b$var]][] <- y * tb
      eval_decl(cm, k, fam$eta, values)
    }
    e0 <- eta(0, 0)
    e1 <- eta(1, 0)
    s <- if (g$form == "linear") (eta(0, 1) - e0) / tb else (eta(1, 1) - e1) / (ta * tb)
    list(link = as.integer(fam$type == "probit"), y = dbl(decl_target(cm, k, values)),
      size = if (fam$type == "logit") dbl(eval_decl_short(cm, k, fam$size, values)) else 1,
      e0 = e0, t = (e1 - e0) / ta, s = s, elem = as.integer(ch$elem))
  })
  prior <- lapply(list(a, b), \(x) {
    k <- x$prior_decl
    e <- cm$elem_of_row[[k]]
    p <- decl_args(cm, k, values)
    put <- function(z, fill) replace(rep(fill, n), e, z)
    bounds <- if (cm$ir$decls[[k]]$truncated) decl_bounds(cm, k, values) else list(lower = -Inf, upper = Inf)
    list(mean = put(p$mean, 0), prec = put(1 / p$sd^2, 1), lower = put(bounds$lower, -Inf), upper = put(bounds$upper, Inf))
  })
  product <- g$form == "product"
  # x 是 n × 2 的座標 (a, d)。回傳對數目標、梯度、G（每題一列）
  function(x) {
    y1 <- x[, 1]
    y2 <- if (product) x[, 2] / x[, 1] else x[, 2]
    s <- 0
    for (r in rows) s <- s + .item_terms(r$link, r$y, r$size, r$e0, r$t, r$s, x[, 1], x[, 2], r$elem)
    ea <- (y1 - prior[[1]]$mean) * prior[[1]]$prec
    eb <- (y2 - prior[[2]]$mean) * prior[[2]]$prec
    f <- s[, 1] - 0.5 * (y1 - prior[[1]]$mean) * ea - 0.5 * (y2 - prior[[2]]$mean) * eb
    da <- if (product) -y2 / y1 else 0
    dd <- if (product) 1 / y1 else 1
    if (product) f <- f - log(abs(y1))
    f[!(y1 >= prior[[1]]$lower & y1 <= prior[[1]]$upper & y2 >= prior[[2]]$lower & y2 <= prior[[2]]$upper)] <- -Inf
    pb <- prior[[2]]$prec
    list(f = f, g1 = s[, 2] - ea - eb * da - (if (product) 1 / y1 else 0), g2 = s[, 3] - eb * dd,
      G11 = s[, 4] + prior[[1]]$prec + pb * da^2, G12 = s[, 5] + pb * da * dd, G22 = s[, 6] + pb * dd^2)
  }
}

# Fisher 計分的一步：x + G^-1 g，以及 G 的行列式
item_center <- function(x, p) {
  det <- p$G11 * p$G22 - p$G12^2
  list(m = cbind(x[, 1] + (p$G22 * p$g1 - p$G12 * p$g2) / det, x[, 2] + (p$G11 * p$g2 - p$G12 * p$g1) / det), det = det)
}

item_logq <- function(x, m, p, det) {
  r1 <- x[, 1] - m[, 1]
  r2 <- x[, 2] - m[, 2]
  0.5 * log(det) - 0.5 * (p$G11 * r1^2 + 2 * p$G12 * r1 * r2 + p$G22 * r2^2)
}

item_step <- function(cm, plan, g, state) {
  values <- state$values
  va <- g$vars[1]
  vb <- g$vars[2]
  n <- length(values[[va]])
  free <- free_mask(cm, va, n) & free_mask(cm, vb, n)
  a <- as.vector(values[[va]])
  b <- as.vector(values[[vb]])
  product <- g$form == "product"
  target <- item_target(cm, plan, g, values)
  x <- cbind(a, if (product) a * b else b)
  now <- target(x)
  c0 <- item_center(x, now)
  # G = U'U，U^-1 z ~ N(0, G^-1)
  z <- matrix(stats::rnorm(2 * n), n)
  u11 <- sqrt(now$G11)
  z2 <- z[, 2] / sqrt(c0$det / now$G11)
  x_new <- c0$m + cbind((z[, 1] - now$G12 / u11 * z2) / u11, z2)
  bad <- !is.finite(rowSums(x_new)) | x_new[, 1] == 0
  x_new[bad, ] <- x[bad, ]
  new <- target(x_new)
  c1 <- item_center(x_new, new)
  log_ratio <- suppressWarnings(new$f - now$f + item_logq(x, c1$m, new, c1$det) - item_logq(x_new, c0$m, now, c0$det))
  accept <- log(stats::runif(n)) < log_ratio
  accept <- accept & !is.na(accept) & !bad & free
  values[[va]][accept] <- x_new[accept, 1]
  values[[vb]][accept] <- if (product) x_new[accept, 2] / x_new[accept, 1] else x_new[accept, 2]
  state$values <- values
  old <- state$together[[g$name]] %||% c(0, 0)
  state$together[[g$name]] <- old + c(sum(accept), sum(free))
  state
}

# 對照整個模型的對數聯合密度：只動一部分題目，目標的變化（扣掉 Jacobian）要等於聯合密度的變化
item_spread <- function(cm, plan, g, values, n_points = 6) {
  target <- item_target(cm, plan, g, values)
  a <- as.vector(values[[g$vars[1]]])
  b <- as.vector(values[[g$vars[2]]])
  product <- g$form == "product"
  f_at <- function(a, b) target(cbind(a, if (product) a * b else b))$f + (if (product) log(abs(a)) else 0)
  f0 <- f_at(a, b)
  l0 <- full_logjoint(cm, values)
  max(vapply(seq_len(n_points), \(i) {
    on <- stats::runif(length(a)) < 0.5
    on[sample.int(length(a), 1)] <- TRUE
    new <- values
    for (v in g$vars) {
      on_v <- on & free_mask(cm, v, length(a))
      new[[v]][on_v] <- random_point_block(cm, plan[[v]], values)[on_v]
    }
    d <- f_at(as.vector(new[[g$vars[1]]]), as.vector(new[[g$vars[2]]])) - f0
    max(abs(sum(d) - (full_logjoint(cm, new) - l0)), abs(d[!on]), 0)
  }, numeric(1)))
}
