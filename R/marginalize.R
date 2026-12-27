# 幾個常態區塊一起抽，或把一個潛在變數積分掉再抽 --------------------------------------------
#
# 給定擴充變數，常態類區塊的聯合條件分配是多變量常態。每個相關的宣告的一列寫成
#   -w/2 (r0 - sum_j c_j x_j)^2，x_j 是群組裡的元素
# （先驗也是一列：自己的係數是 -1）。加總得到 Q 與 h。把 z（out）積分掉：z 的元素給定其他的互相獨立，
# Q_zz 是對角的，所以 x 的邊際精確度是 Q_xx - Q_xz Q_zz^-1 Q_zx，
# 接著在同一步從條件分配抽 z。x 與 z 一對一時（每人的能力與速度）全部是純量運算。

joint_max_dim <- 1000

# 使用者要求的一組：vars 一起抽，out 積分掉（NULL 是沒有）
normal_group <- function(cm, blocks, vars, out = NULL) {
  all_vars <- c(vars, out)
  what <- if (is.null(out)) sprintf("joint = %s", paste(vars, collapse = " + ")) else sprintf("marginalize: `%s` out of %s", out, paste0("`", vars, "`", collapse = ", "))
  fail <- function(msg) stop(sprintf("jaba: %s is not possible: %s", what, msg), call. = FALSE)
  members <- lapply(all_vars, \(v) {
    b <- blocks[[v]]
    if (length(b$mvn_children) > 0) fail(sprintf("`%s` is read by the mean of a multi_normal()", v))
    if (!is.null(b$cut)) fail(sprintf("`%s` has a cut", v))
    kind <- b$exact %||% b$update
    if (!kind %in% c("normal", "coef")) {
      fail(sprintf("`%s` is a %s block; only blocks with a normal draw can be drawn together", v, b$update))
    }
    b$update <- kind
    b
  })
  names(members) <- all_vars
  if (!is.null(out)) {
    z <- members[[out]]
    if (z$update != "normal" || cm$ir$decls[[z$prior_decl]]$truncated) {
      fail(sprintf("`%s` needs an untruncated normal prior with one element per row to be summed out", out))
    }
  }
  prior <- vapply(members, `[[`, integer(1), "prior_decl")
  reads <- lapply(members, \(b) stats::setNames(b$children, vapply(b$children, `[[`, integer(1), "decl")))
  decls <- sort(unique(c(prior, unlist(lapply(members, \(b) vapply(b$children, `[[`, integer(1), "decl"))))))
  size <- vapply(members[vars], `[[`, numeric(1), "n_elem")
  g <- list(kind = "normal", vars = vars, out = out, name = paste(vars, collapse = " + "), decls = decls,
    offset = stats::setNames(cumsum(c(0, size))[seq_along(size)], vars), p = sum(size))
  for (k in decls) {
    fam <- cm$families[[k]]
    scales <- unlist(lapply(Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau)), all.vars))
    d <- cm$ir$decls[[k]]
    if (d$truncated && any(all_vars %in% all.vars(d$rhs))) {
      fail(sprintf("the truncated prior of `%s` reads `%s`", d$target, intersect(all_vars, all.vars(d$rhs))[1]))
    }
    if (any(all_vars %in% scales)) fail(sprintf("the spread of `%s` reads `%s`", d$target, intersect(all_vars, scales)[1]))
  }
  check_additive(cm, g, members, fail)
  g$match <- if (!is.null(out) && length(vars) == 1 && members[[1]]$update == "normal") paired_elems(cm, g, members)
  if (is.null(g$match) && g$p > joint_max_dim) {
    fail(sprintf("%d elements depend on each other (the limit is %d)", as.integer(g$p), as.integer(joint_max_dim)))
  }
  g
}

# 自動找：沒有置中的共變數讓截距與斜率高度相關，逐一抽時鏈幾乎不動。一個係數（或一個係數向量）的欄位
# 有一大半落在另一個區塊的欄位張成的空間裡時（長度的 0.8 倍以上），兩個區塊合成一次抽
find_line_groups <- function(cm, blocks, max_elem = 50, max_dim = 100, limit = 0.8) {
  ok <- Filter(\(b) (b$exact %||% b$update) %in% c("normal", "coef") && b$n_elem <= max_elem && length(b$children) > 0 &&
    length(b$mvn_children) == 0 && is.null(b$cut) && !b$var %in% names(cm$ordered) &&
    !any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1))), blocks)
  if (length(ok) < 2) return(list())
  ok <- lapply(ok, \(b) {
    b$update <- b$exact %||% b$update
    b
  })
  whole <- \(b) b$n_elem == 1 || b$update == "coef" && identical(as.numeric(b$n_units), 1)
  basis <- function(b, k) {
    rows <- group_rows(cm, NULL, stats::setNames(list(b), b$var), k, cm$values, NULL)
    X <- matrix(0, length(rows$c0), b$n_elem)
    for (col in rows$cols) {
      at <- which(!is.na(col$elem))
      X[cbind(at, col$elem[at])] <- col$coef[at]
    }
    X <- X / rep(pmax(apply(abs(X), 2, max), 1e-300), each = nrow(X))
    q <- qr(X)
    qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  }
  link <- diag(length(ok)) > 0
  for (i in seq_along(ok)) for (j in seq_len(i - 1)) {
    if (!whole(ok[[i]]) && !whole(ok[[j]])) next
    for (k in intersect(vapply(ok[[i]]$children, `[[`, 1L, "decl"), vapply(ok[[j]]$children, `[[`, 1L, "decl"))) {
      S <- tryCatch(crossprod(basis(ok[[i]], k), basis(ok[[j]], k)), error = function(e) matrix(0))
      if (length(S) > 0 && all(is.finite(S)) && svd(S, 0, 0)$d[1] > limit) link[i, j] <- link[j, i] <- TRUE
    }
  }
  # 連在一起的合成一組
  for (i in seq_along(ok)) link <- link %*% link > 0
  size <- vapply(ok, `[[`, numeric(1), "n_elem")
  out <- list()
  for (at in unique(lapply(seq_along(ok), \(i) which(link[i, ])))) {
    if (length(at) < 2 || sum(size[at]) > max_dim) next
    # 先驗的平均是另一個係數時（u ~ normal(mu, su)），那個係數也要一起動
    prior <- vapply(ok[at], `[[`, integer(1), "prior_decl")
    up <- which(vapply(ok, \(b) any(vapply(b$children, `[[`, 1L, "decl") %in% prior), logical(1)))
    more <- union(at, up)
    g <- if (sum(size[more]) <= max_dim) tryCatch(normal_group(cm, blocks, names(ok)[more]), error = function(e) NULL)
    if (is.null(g)) g <- tryCatch(normal_group(cm, blocks, names(ok)[at]), error = function(e) NULL)
    if (!is.null(g)) out <- c(out, list(c(g, auto = TRUE)))
  }
  out
}

# 預測式對這一組要是相加的：a * theta 的 a 與 theta 不能一起抽
check_additive <- function(cm, g, members, fail) {
  vars <- names(members)
  for (k in g$decls) {
    use <- Filter(\(v) !is.null(member_child(members[[v]], k)), vars)
    if (length(use) < 2) next
    fam <- cm$families[[k]]
    if (!affine_in(fam$eta, use)) fail(sprintf("in `%s` they multiply each other", cm$ir$decls[[k]]$target))
    for (state in 1:2) {
      values <- jitter_values(cm, cm$values)
      rows <- group_rows(cm, g, members, k, values, NULL)
      eta <- eval_decl(cm, k, fam$eta, values)
      pred <- rows$c0
      for (col in rows$cols) if (!col$own) {
        x <- as.vector(values[[col$var]])[col$elem]
        pred <- pred + ifelse(is.na(col$elem), 0, col$coef * x)
      }
      if (!same_eta(eta, pred, rows$c0)) {
        fail(sprintf("in `%s` they multiply each other", cm$ir$decls[[k]]$target))
      }
    }
  }
}

member_child <- function(b, k) {
  hit <- Filter(\(ch) ch$decl == k, b$children)
  if (length(hit) == 1) hit[[1]]
}

# 宣告 k 的每一列：c0（群組全是 0 時的預測值）與群組元素的係數。own 是這個宣告自己的左邊（先驗）
group_rows <- function(cm, g, members, k, values, aug) {
  fam <- cm$families[[k]]
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  cols <- list()
  put <- function(var, elem, coef, own = FALSE) cols[[length(cols) + 1]] <<- list(var = var, elem = elem, coef = coef, own = own)
  zero <- values
  for (v in names(members)) zero[[v]][] <- 0
  own <- d$target %in% names(members)
  eta <- function(vals) if (is.null(fam$eta)) rep_len(decl_args(cm, k, vals)$mean, n) else eval_decl(cm, k, fam$eta, vals)
  c0 <- eta(zero)
  if (own) put(d$target, cm$elem_of_row[[k]], rep(-1, n), TRUE)
  for (v in names(members)) {
    ch <- member_child(members[[v]], k)
    if (is.null(ch)) next
    t <- affine_step(members[[v]], values)
    if (members[[v]]$update == "coef") {
      b <- coef_units(members[[v]])
      for (j in seq_len(b$dim)) {
        one <- zero
        one[[v]][b$unit_elems[, j]] <- t
        put(v, b$unit_elems[, j][ch$unit_row], (eta(one) - c0) / t)
      }
    } else {
      one <- zero
      one[[v]][] <- t
      put(v, ch$elem, (eta(one) - c0) / t)
    }
  }
  list(c0 = c0, cols = cols, own = own)
}

# 每一列的精確度 w 與 w * r0
group_weights <- function(cm, k, rows, values, aug) {
  fam <- cm$families[[k]]
  n <- cm$ir$decls[[k]]$n_rows
  y <- if (rows$own) 0 else decl_target(cm, k, values)
  if (fam$type == "logit") {
    w <- aug[[as.character(k)]]
    return(list(w = w, wr = y - eval_decl(cm, k, fam$size, values) / 2 - w * rows$c0))
  }
  if (fam$type == "probit") return(list(w = rep(1, n), wr = aug[[as.character(k)]] - rows$c0))
  if (fam$type == "ald") {
    a <- ald_terms(cm, k, values)
    v <- aug[[as.character(k)]]
    w <- 1 / (a$k2 * a$sigma * v)
    return(list(w = w, wr = w * (y - a$shift * v - rows$c0)))
  }
  sd <- if (is.null(fam$scale)) decl_args(cm, k, values)$sd else eval_decl(cm, k, fam$scale, values)
  if (isTRUE(fam$log_response)) y <- log(y)
  w <- rep_len(1 / sd^2, n)
  list(w = w, wr = w * (y - rows$c0))
}

# 聯合的精確度與線性項。z 已經分開：qz、hz、Q_xz（一對一時是向量，否則是 p × n_z）
group_system <- function(cm, plan, g, values, aug) {
  members <- plan[c(g$vars, g$out)]
  p <- g$p
  nz <- if (is.null(g$out)) 0 else members[[g$out]]$n_elem
  paired <- !is.null(g$match)
  s <- list(qx = if (paired) numeric(p) else matrix(0, p, p), hx = numeric(p), qz = numeric(nz), hz = numeric(nz),
    qxz = if (paired) numeric(p) else matrix(0, p, nz))
  add <- function(x, at, len) {
    ok <- which(!is.na(at))
    sum_by(as.double(x[ok]), as.integer(at[ok]), as.integer(len))
  }
  for (k in g$decls) {
    rows <- group_rows(cm, g, members, k, values, aug)
    u <- group_weights(cm, k, rows, values, aug)
    is_z <- vapply(rows$cols, \(col) identical(col$var, g$out), logical(1))
    at <- lapply(rows$cols, \(col) if (identical(col$var, g$out)) col$elem else g$offset[[col$var]] + col$elem)
    for (i in seq_along(rows$cols)) {
      ci <- rows$cols[[i]]$coef
      if (is_z[i]) s$hz <- s$hz + add(u$wr * ci, at[[i]], nz) else s$hx <- s$hx + add(u$wr * ci, at[[i]], p)
      for (j in seq_along(rows$cols)) {
        x <- u$w * ci * rows$cols[[j]]$coef
        if (is_z[i] && is_z[j]) {
          s$qz <- s$qz + add(x, at[[i]], nz)
        } else if (!is_z[i] && !is_z[j]) {
          if (paired) s$qx <- s$qx + add(x, at[[i]], p) else s$qx[] <- s$qx + add(x, at[[i]] + (at[[j]] - 1) * p, p * p)
        } else if (!is_z[i]) {
          if (paired) s$qxz <- s$qxz + add(x, at[[i]], p) else s$qxz[] <- s$qxz + add(x, at[[i]] + (at[[j]] - 1) * p, p * nz)
        }
      }
    }
  }
  s
}

# x 的每個元素最多和一個 z 的元素有關，反過來也是：回傳每個 x 對到的 z（沒有的是 NA）
paired_elems <- function(cm, g, members) {
  out <- rep(NA_integer_, g$p)
  back <- rep(NA_integer_, members[[g$out]]$n_elem)
  for (k in g$decls) {
    rows <- group_rows(cm, g, members, k, cm$values, NULL)
    who <- vapply(rows$cols, `[[`, character(1), "var")
    ix <- which(who != g$out)
    iz <- which(who == g$out)
    if (length(ix) == 0 || length(iz) == 0) next
    if (length(ix) > 1 || length(iz) > 1) return(NULL)
    pairs <- unique(cbind(rows$cols[[ix]]$elem, rows$cols[[iz]]$elem))
    pairs <- pairs[stats::complete.cases(pairs), , drop = FALSE]
    if (anyDuplicated(pairs[, 1]) || anyDuplicated(pairs[, 2])) return(NULL)
    old_x <- out[pairs[, 1]]
    old_z <- back[pairs[, 2]]
    if (any(!is.na(old_x) & old_x != pairs[, 2]) || any(!is.na(old_z) & old_z != pairs[, 1])) return(NULL)
    out[pairs[, 1]] <- pairs[, 2]
    back[pairs[, 2]] <- pairs[, 1]
  }
  if (all(is.na(out))) NULL else out
}

# z 積分掉之後 x 的精確度與線性項。fix() 固定的 z 不積分，當成已知
group_marginal <- function(g, s, z = NULL, z_free = TRUE) {
  if (is.null(g$out)) return(list(prec = s$qx, num = s$hx))
  z_free <- rep_len(z_free, length(s$qz))
  inv <- ifelse(z_free, 1 / s$qz, 0)
  mean_z <- ifelse(z_free, s$hz / s$qz, z)
  if (is.null(g$match)) {
    return(list(prec = s$qx - tcrossprod(s$qxz * rep(inv, each = g$p), s$qxz), num = s$hx - as.vector(s$qxz %*% mean_z)))
  }
  m <- g$match
  put <- \(x) ifelse(is.na(m), 0, x[m])
  list(prec = s$qx - s$qxz^2 * put(inv), num = s$hx - s$qxz * put(mean_z))
}

# 給定 x，z 的線性項
group_given <- function(g, s, x) {
  if (is.null(g$match)) return(s$hz - as.vector(crossprod(s$qxz, x)))
  ok <- which(!is.na(g$match))
  s$hz - sum_by((s$qxz * x)[ok], g$match[ok], length(s$hz))
}

group_get <- function(g, values) unlist(lapply(g$vars, \(v) as.vector(values[[v]])), use.names = FALSE)

group_put <- function(g, values, x) {
  for (v in g$vars) values[[v]][] <- x[g$offset[[v]] + seq_along(values[[v]])]
  values
}

group_draw <- function(cm, plan, g, values, aug) {
  s <- group_system(cm, plan, g, values, aug)
  z <- if (!is.null(g$out)) as.vector(values[[g$out]])
  part <- group_marginal(g, s, z, if (!is.null(g$out)) free_mask(cm, g$out, length(z)))
  lim <- lapply(g$vars, \(v) normal_limits(cm, plan[[v]], values))
  lower <- unlist(lapply(lim, `[[`, "lower"))
  upper <- unlist(lapply(lim, `[[`, "upper"))
  if (is.null(g$match)) {
    free <- unlist(lapply(g$vars, \(v) free_mask(cm, v, plan[[v]]$n_elem)))
    x <- draw_given(part$prec, part$num, group_get(g, values), free, lower, upper)
  } else {
    # 固定的元素可能沒有先驗也沒有資料：精確度放 1，抽完由 enforce_fixed() 放回原值
    free <- unlist(lapply(g$vars, \(v) free_mask(cm, v, plan[[v]]$n_elem)))
    part$prec[!free & !(part$prec > 0)] <- 1
    x <- if (all(is.infinite(lower)) && all(is.infinite(upper))) .draw_gauss(part$prec, part$num) else .draw_tgauss(part$prec, part$num, lower, upper)
  }
  values <- enforce_fixed(cm, group_put(g, values, x))
  if (!is.null(g$out)) {
    qz <- replace(s$qz, !free_mask(cm, g$out, length(z)) & !(s$qz > 0), 1)
    values[[g$out]][] <- .draw_gauss(qz, group_given(g, s, group_get(g, values)))
    values <- enforce_fixed(cm, values)
  }
  values
}

# 對照整個模型的擴充對數聯合密度：log p(x) + log p(z | x) 減掉它要是常數
group_draw_spread <- function(cm, plan, g, values, aug, aug_decls, n_points = 6) {
  s <- group_system(cm, plan, g, values, aug)
  z_free <- if (!is.null(g$out)) free_mask(cm, g$out, length(values[[g$out]]))
  part <- group_marginal(g, s, if (!is.null(g$out)) as.vector(values[[g$out]]), z_free)
  diffs <- vapply(seq_len(n_points), \(i) {
    for (v in c(g$vars, g$out)) values[[v]][] <- random_point_block(cm, plan[[v]], values)
    values <- enforce_fixed(cm, values)
    x <- group_get(g, values)
    log_q <- sum(x * part$num) - 0.5 * (if (is.matrix(part$prec)) sum(x * (part$prec %*% x)) else sum(part$prec * x^2))
    if (!is.null(g$out)) {
      z <- as.vector(values[[g$out]])
      m <- group_given(g, s, x) / s$qz
      log_q <- log_q - 0.5 * sum((s$qz * (z - m)^2)[z_free])
    }
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls)
  }, numeric(1))
  diff(range(diffs))
}
