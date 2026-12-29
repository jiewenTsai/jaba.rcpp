# 每個參數自己的單位 ----------------------------------------------------------------------
#
# 資料換單位（y 乘上 1e6、x 乘上 1e-6）時，參數跟著換。差分的步長、步長的上限、外插的長度與停止的條件都要跟著
# 換，結果才一樣。param_sizes() 從資料與式子推出每個元素的典型大小：常態列的平均式裡，相加的每一項和 y 的標準差
# 一樣大，連結函數裡的每一項大約是 1；係數的大小是那一項的大小除以它乘上的東西。先驗只在式子推不出來時用。
# ECM 裡沒有範圍的參數用 x / size 當無界尺度（with_units()）。有範圍的參數在 log 或 logit 尺度上，本來就沒有單位。
# size 取 2 的次方：乘除都是精確的，大小約為 1 的參數和不換單位時完全一樣。

location_scale <- list(dnorm = c("mean", "sd"), dlnorm = c("meanlog", "sdlog"), dt = c("mu", "sigma"), dlogis = c("location", "scale"),
  dald = c("mu", "sigma"), dshash = c("mu", "sigma"))

# 引數裡的大小是 1（log 或 logit 尺度）的函數
unit_free_funs <- c("exp", "ilogit", "expit", "plogis", "phi", "iprobit", "pnorm", "tanh", "log1p", "expm1", "sin", "cos", "atan", "logit",
  "probit", "qlogis", "qnorm", "log1mexp", "inv_cloglog", "icloglog")
# 其中在 0 的值是 0 的
zero_at_zero <- c("tanh", "sin", "atan", "log1p", "expm1")

# 回傳 size（每個變數一條向量，推不出來的是 NA）、loads（係數乘上另一個要估的變數）、saddle（是 0 時整個係數就是 0 的那些）、
# alive（(a + d * x) * theta 的 d：a 不是 0，所以 d 從 0 出發也走得開）、start（標準差與寫成式子的係數，例如 exp(lu) * z 的 exp(lu)，從哪裡開始）
param_sizes <- function(cm) {
  hit <- cm$memo$sizes
  if (!is.null(hit) && identical(hit$values, cm$values)) return(hit$out)
  # 走不完的式子：用起始值自己的大小，擬合照樣能跑
  out <- tryCatch(keep_seed(param_sizes_impl(cm)), error = function(e) {
    if (isTRUE(getOption("jaba.debug"))) stop(e)
    list(size = lapply(cm$values[cm$est_vars], \(x) pmax(1, abs(as.numeric(x)))), loads = lapply(cm$values[cm$est_vars], \(x) logical(length(x))),
      saddle = lapply(cm$values[cm$est_vars], \(x) logical(length(x))), alive = lapply(cm$values[cm$est_vars], \(x) logical(length(x))), start = list())
  })
  if (!is.null(cm$memo)) cm$memo$sizes <- list(values = cm$values, out = out)
  out
}

param_sizes_impl <- function(cm) {
  est <- cm$est_vars
  values <- cm$values
  length_of <- vapply(values[est], length, integer(1))
  size <- lapply(length_of, \(n) rep(NA_real_, n))
  loads <- saddle <- alive <- dead <- lapply(length_of, logical)
  start <- list()
  latent <- cm$latent$quadrature
  classes <- cm$latent$sum
  fixed_size <- character()
  # 被積分的變數：先驗的標準差是常數時就用它
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% latent) next
    s <- if (d$dist == "dmnorm") {
      tryCatch(sqrt(diag(solve(mvn_prior(cm, k, values)$prec[[1]]))), error = function(e) NULL)
    } else if (d$dist %in% names(location_scale)) {
      a <- jaba.graph::ir_dist_args(d)[[location_scale[[d$dist]][2]]]
      if (!any(all.vars(a) %in% est)) eval_decl(cm, k, a, values)
    }
    reads <- any(all.vars(d$rhs) %in% est)
    if (is.null(s) || !all(is.finite(s) & s > 0)) next
    n <- length_of[[d$target]]
    # 合併相同的人之後，s 是一類一個，不一定是 n 的因數
    size[[d$target]][] <- rep_len(if (d$dist == "dmnorm") rep(s, each = n / length(s)) else s, n)
    if (!reads || d$dist != "dmnorm") fixed_size <- c(fixed_size, d$target)
  }
  value_of <- function(k, e) tryCatch(eval_decl_mat(cm, k, e, values), error = function(e) NULL)
  has_est <- function(e) any(all.vars(e) %in% est)
  is_leaf <- function(e) is.name(e) || (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% est)
  leaf_ids <- function(k, e) {
    v <- as.character(if (is.name(e)) e else e[[2]])
    # 類別變數當索引：每一列可能讀任何一個元素
    if (!is.name(e) && any(all.vars(as.call(as.list(e)[-2])) %in% est)) return(list(var = v, ids = NULL))
    vals <- values
    vals[[v]][] <- seq_along(vals[[v]])
    list(var = v, ids = tryCatch(eval_decl_mat(cm, k, e, vals), error = function(e) NULL))
  }
  # 一個式子的典型大小（每列一個，或列 × 欄）
  typical <- function(k, e) {
    if (!has_est(e)) return(abs(value_of(k, e) %||% NA_real_))
    if (is_leaf(e)) {
      l <- leaf_ids(k, e)
      s <- size[[l$var]]
      x <- abs(as.numeric(values[[l$var]]))
      s <- ifelse(is.na(s) & x > 0, x, s)
      if (is.null(l$ids)) return(matrix(stats::median(s)))
      return(matrix(s[l$ids], nrow(l$ids)))
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    a <- as.list(e)[-1]
    if (fn == "(") return(typical(k, a[[1]]))
    if (fn == "inprod" && length(a) == 2) return(row_norm(times(typical(k, a[[1]]), typical(k, a[[2]]))))
    if (fn == "sum" && length(a) == 1) return(row_norm(typical(k, a[[1]])))
    if (fn %in% c("+", "-") && length(a) == 1) return(typical(k, a[[1]]))
    if (fn %in% c("+", "-")) {
      x <- typical(k, a[[1]])
      y <- typical(k, a[[2]])
      if (all(is.na(x))) return(y)
      if (all(is.na(y))) return(x)
      one <- 0 * times(x, y) + 1
      return(sqrt(times(one, x)^2 + times(one, y)^2))
    }
    if (fn == "*") return(times(typical(k, a[[1]]), typical(k, a[[2]])))
    if (fn == "/") return(times(typical(k, a[[1]]), 1 / typical(k, a[[2]])))
    if (fn == "sqrt") return(sqrt(typical(k, a[[1]])))
    if (fn %in% c("^", "pow") && length(a) == 2 && !has_est(a[[2]])) {
      x <- typical(k, a[[1]])
      p <- value_of(k, a[[2]])
      one <- 0 * times(x, p) + 1
      return(times(one, x)^times(one, p))
    }
    out <- abs(value_of(k, e) %||% NA_real_)
    ifelse(is.finite(out) & out > 0, out, NA_real_)
  }
  # 列 × 欄和每列一個相乘：短的一邊逐列循環（欄優先存放，直接循環就是逐列）
  times <- function(x, y) {
    if (length(x) < length(y)) return(times(y, x))
    if (length(y) == 1 || length(x) == length(y)) {
      if (!is.matrix(x) && is.matrix(y) && length(y) > 1) dim(x) <- dim(y)
      return(x * as.numeric(y))
    }
    if (is.matrix(x) && is.matrix(y) && nrow(y) == 1 && ncol(y) == ncol(x)) y <- rep(as.numeric(y), each = nrow(x))
    x * rep_len(as.numeric(y), length(x))
  }
  row_norm <- function(x) if (is.matrix(x) && ncol(x) > 1) matrix(sqrt(rowSums(x^2, na.rm = TRUE)), nrow(x)) else x
  # 走過式子，記下每個葉子的大小。S 是這個式子的大小；load：這一段乘上別的要估的變數；plain：從根到這裡只有加減；
  # zero：從乘號到這裡的函數在 0 的值都是 0（exp() 不是）
  notes <- list()
  bare <- function(e) if (is.call(e) && identical(e[[1]], as.name("("))) bare(e[[2]]) else e
  factors <- list()
  # 相乘的每一項都假設別的項不動，一起換就會換過頭：a * b * d 和 a^3 每一輪離得更遠。
  # with 是和這個葉子相乘的那些項的總次數（自己是 1 次），在 log 尺度上只走 1 / (1 + with) 步，一輪就到。
  # 兩個不同的變數相乘（a * b）不會離得更遠，照原來的走；by 是相乘的那些項讀到的變數
  degree <- function(k, e) {
    if (!has_est(e)) return(0)
    if (is_leaf(e)) return(if (as.character(if (is.name(e)) e else e[[2]]) %in% fixed_size) 0 else 1)
    a <- as.list(e)[-1]
    switch(if (is.name(e[[1]])) as.character(e[[1]]) else "", "(" = , "+" = , "-" = , sum = max(vapply(a, \(x) degree(k, x), numeric(1))),
      "*" = , "/" = , inprod = sum(vapply(a, \(x) degree(k, x), numeric(1))), sqrt = degree(k, a[[1]]) / 2,
      "^" = , pow = if (has_est(a[[2]])) 0 else degree(k, a[[1]]) * power_of(k, a[[2]]), 0)
  }
  power_of <- function(k, e) {
    p <- mean(abs(value_of(k, e) %||% 1))
    if (is.finite(p)) p else 1
  }
  damp <- function(S, old, with) {
    if (with == 0) return(S)
    ok <- is.finite(old) & old > 0
    S[ok] <- (S^(1 / (1 + with)) * old^(with / (1 + with)))[ok]
    S
  }
  own_size <- function(v) {
    x <- abs(as.numeric(values[[v]]))
    ifelse(is.na(size[[v]]) & x > 0, x, size[[v]])
  }
  moves <- FALSE
  walk <- function(k, e, S, load = FALSE, plain = TRUE, zero = TRUE, with = 0, by = character()) {
    if (!has_est(e)) return(invisible())
    if (is_leaf(e)) {
      l <- leaf_ids(k, e)
      if (with <= 1 && !l$var %in% by) with <- 0
      n <- length_of[[l$var]]
      if (is.null(l$ids)) {
        w <- 1 / damp(as.numeric(S), rep_len(stats::median(own_size(l$var)), length(S)), with)^2
        w <- w[is.finite(w) & w >= 0]
        note <- list(var = l$var, sum = rep(mean(w), n), n = rep(1, n))
      } else {
        w <- as.numeric(times(l$ids * 0 + 1, S))
        ids <- rep_len(as.numeric(l$ids), length(w))
        w <- 1 / damp(w, own_size(l$var)[ids], with)^2
        ok <- is.finite(w) & !is.na(ids)
        note <- list(var = l$var, sum = sum_by(w[ok], ids[ok], n), n = tabulate(ids[ok], n))
      }
      notes[[length(notes) + 1]] <<- c(note, load = load, plain = plain, zero = zero, alive = moves)
      return(invisible())
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    a <- as.list(e)[-1]
    # 索引裡的變數沒有單位
    if (fn == "[") return(invisible())
    if (fn == "(") return(walk(k, a[[1]], S, load, plain, zero, with, by))
    if (fn %in% c("+", "-", "sum")) return(for (x in a) walk(k, x, S, load, plain && fn != "sum", zero, with, by))
    if (fn == "inprod" && length(a) == 2) {
      fn <- "*"
      plain <- FALSE
    }
    if (fn == "*") {
      for (i in 1:2) {
        other <- a[[3 - i]]
        to <- times(S, 1 / typical(k, other))
        now <- is_load(a[[i]], other)
        # 係數寫成式子：大小由整個式子決定
        if (now && any(all.vars(other) %in% latent) && !is_leaf(bare(a[[i]])) && NCOL(to) == 1) {
          factors[[paste(k, paste(deparse(a[[i]]), collapse = ""))]] <<- list(decl = k, arg = a[[i]], latent = TRUE, factor = TRUE, to = as.numeric(to))
          x <- value_of(k, a[[i]])
          moves <<- !is.null(x) && isTRUE(mean(abs(x) > 1e-6 * as.numeric(to)) > 0.5)
        }
        walk(k, a[[i]], to, load || now, FALSE, zero, with + degree(k, other), c(by, all.vars(other)))
        moves <<- FALSE
      }
      return(invisible())
    }
    if (fn == "/") {
      # 分母的大小是「分子 / 這一段的大小」
      walk(k, a[[1]], times(S, typical(k, a[[2]])), load, FALSE, zero, with + degree(k, a[[2]]), c(by, all.vars(a[[2]])))
      return(walk(k, a[[2]], times(typical(k, a[[1]]), 1 / S), load, FALSE, FALSE, with + degree(k, a[[1]]), c(by, all.vars(a[[1]]))))
    }
    if (fn == "sqrt") return(walk(k, a[[1]], times(2 * S, typical(k, e)), load, FALSE, zero, with, by))
    if (fn %in% c("^", "pow") && length(a) == 2 && !has_est(a[[2]])) {
      # x^p 的大小是 S：x 是 S^(1 / p)
      p <- value_of(k, a[[2]])
      if (is.null(p) || !all(is.finite(p) & p != 0)) return(invisible())
      base <- times(0 * S + 1, 0 * p + 1)
      return(walk(k, a[[1]], times(base, S)^times(base, 1 / p), load, FALSE, zero && all(p > 0), with / power_of(k, a[[2]]), by))
    }
    if (fn == "log") return(walk(k, a[[1]], typical(k, a[[1]]), load, FALSE, FALSE))
    if (fn %in% unit_free_funs) return(walk(k, a[[1]], 1, load, plain, zero && fn %in% zero_at_zero))
    invisible()
  }
  # 兩個要估的變數相乘時，元素少的那一邊是係數。被積分的變數不是係數
  is_load <- function(e, other) {
    mine <- setdiff(intersect(all.vars(e), est), classes)
    yours <- setdiff(intersect(all.vars(other), est), classes)
    if (length(mine) == 0 || length(yours) == 0 || any(mine %in% latent)) return(FALSE)
    any(yours %in% latent) || max(length_of[mine]) < max(length_of[yours])
  }
  collect <- function(notes) {
    new <- lapply(length_of, \(n) list(sum = numeric(n), n = numeric(n)))
    for (x in notes) {
      new[[x$var]]$sum <- new[[x$var]]$sum + x$sum
      new[[x$var]]$n <- new[[x$var]]$n + x$n
      if (isTRUE(x$load)) loads[[x$var]][x$n > 0] <<- TRUE
      if (isTRUE(x$load) && isTRUE(x$zero)) saddle[[x$var]][x$n > 0] <<- TRUE
      if (isTRUE(x$alive)) alive[[x$var]][x$n > 0] <<- TRUE else if (isTRUE(x$load)) dead[[x$var]][x$n > 0] <<- TRUE
    }
    old <- size
    for (v in setdiff(est, fixed_size)) {
      s <- 1 / sqrt(new[[v]]$sum / new[[v]]$n)
      ok <- is.finite(s) & s > 0
      size[[v]][ok] <<- s[ok]
    }
    !identical(is.na(unlist(old)), is.na(unlist(size))) || any(abs(log(unlist(size) / unlist(old))) > 0.1, na.rm = TRUE)
  }
  y_size <- list()
  for (pass in 1:8) {
    notes <- list()
    for (k in rev(cm$decl_order)) {
      d <- cm$ir$decls[[k]]
      if (d$type != "stoch" || !has_est(d$rhs)) next
      args <- jaba.graph::ir_dist_args(d)
      dist <- sub("^d_cens_", "", d$dist)
      is_y <- !d$target %in% est
      e <- cm$elem_of_row[[k]]
      own <- if (is_y) {
        y <- decl_target(cm, k, values)
        y_size[[as.character(k)]] <- y_size[[as.character(k)]] %||% row_sizes(cm, k, if (dist == "dlnorm") log(y) else y, est, latent, classes)
      } else size[[d$target]][e]
      fam <- cm$families[[k]]
      if (fam$type %in% c("logit", "probit")) {
        walk(k, fam$eta, 1)
      } else if (!is.null(location_scale[[dist]])) {
        nm <- location_scale[[dist]]
        if (!all(is.na(own))) {
          walk(k, args[[nm[1]]], own)
          if (has_est(args[[nm[2]]])) {
            walk(k, args[[nm[2]]], own)
            if (pass == 1 || is.null(start[[as.character(k)]])) start[[as.character(k)]] <- list(decl = k, arg = args[[nm[2]]], latent = d$target %in% latent)
            start[[as.character(k)]]$to <- own
          }
        }
        for (a in args[setdiff(names(args), nm)]) walk(k, a, 1)
      } else if (is_y) {
        avg <- mean(abs(decl_target(cm, k, values)))
        for (i in seq_along(args)) {
          a <- args[[i]]
          s <- switch(names(args)[i], lambda = avg, rate = 1 / avg, scale = avg, shape1 = , shape2 = typical(k, a), 1)
          walk(k, a, s)
        }
      }
    }
    if (!collect(notes) && pass > 2) break
  }
  # 剩下的：先驗的標準差，再不行是起始值的大小
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% est || d$dist %in% c("dmnorm", "ddirch", mat_dists)) next
    e <- cm$elem_of_row[[k]]
    miss <- is.na(size[[d$target]][e])
    if (!any(miss)) next
    nm <- location_scale[[d$dist]][2]
    s <- if (length(nm) == 1 && !is.na(nm)) tryCatch(eval_decl(cm, k, jaba.graph::ir_dist_args(d)[[nm]], values), error = function(e) NULL)
    s <- if (is.null(s)) rep(NA_real_, length(e)) else rep_len(s, length(e))
    # 很寬的先驗沒有說出大小
    s[!is.finite(s) | s <= 0 | s > 100] <- 1
    size[[d$target]][e[miss]] <- pmax(s, abs(values[[d$target]][e]))[miss]
  }
  size <- lapply(size, \(s) ifelse(is.finite(s) & s > 0, s, 1))
  list(size = size, loads = loads, saddle = saddle, alive = Map(\(a, d) a & !d, alive, dead), start = c(start, factors))
}

# 每一列的 y 有多大：標準差。標準差參數有好幾個元素時（每題一個），各題的單位可以不同，所以一題一題算
row_sizes <- function(cm, k, y, est, latent, classes) {
  d <- cm$ir$decls[[k]]
  nm <- location_scale[[sub("^d_cens_", "", d$dist)]]
  # t、logistic、非對稱 Laplace 容得下離群值，標準差卻全由離群值決定：兩者差很多時看中間一半的資料
  tails <- isTRUE(sub("^d_cens_", "", d$dist) %in% c("dt", "dlogis", "dald"))
  spread <- function(x) {
    x <- x[is.finite(x)]
    s <- if (length(x) > 1) stats::sd(x) else NA_real_
    mid <- if (tails && length(x) > 1) stats::IQR(x) / 1.35 else 0
    if (isTRUE(mid > 1e-14 * max(abs(stats::median(x)), 0) && s > 5 * mid)) return(mid)
    if (is.finite(s) && s > 1e-14 * max(abs(x))) s else NA_real_
  }
  all_of <- spread(y)
  if (is.na(all_of)) all_of <- max(abs(y[is.finite(y)]), 0)
  if (!isTRUE(all_of > 0)) all_of <- 1
  out <- rep(all_of, length(y))
  if (is.null(nm)) return(out)
  arg <- jaba.graph::ir_dist_args(d)[[nm[2]]]
  vars <- setdiff(intersect(all.vars(arg), est), c(latent, classes))
  if (length(vars) == 0 || any(all.vars(arg) %in% c(latent, classes))) return(out)
  key <- NULL
  for (v in vars) {
    # 每個元素換成不同的數，式子的值就說出這一列讀哪幾個元素
    vals <- cm$values
    vals[[v]][] <- 1 + seq_along(vals[[v]]) / length(vals[[v]])
    a <- tryCatch(eval_decl_short(cm, k, arg, vals), error = function(e) 1)
    vals[[v]][] <- 1
    b <- tryCatch(eval_decl_short(cm, k, arg, vals), error = function(e) 1)
    key <- cbind(key, rep_len(signif(a / b, 10), length(y)))
  }
  g <- match(do.call(paste, as.data.frame(key)), unique(do.call(paste, as.data.frame(key))))
  # 組太多時（每列一個標準差）分不出單位
  if (max(g) == 1 || max(g) > length(y) / 3) return(out)
  s <- vapply(split(y, g), spread, numeric(1))
  s[is.na(s)] <- all_of
  unname(s[g])
}

# 起始值：離資料的單位很遠的才換。係數不從 0 出發（隨機效應的係數或標準差是 0 時，0 是鞍點）
start_scale <- function(cm, plan, values = cm$values) {
  p <- param_sizes(cm)
  skip <- c(cm$latent$quadrature, cm$latent$sum, names(cm$ordered), names(cm$source$inits))
  far <- function(x, to, by = 30) !(x / to > 1 / by & x / to < by)
  for (v in setdiff(cm$est_vars, skip)) {
    x <- as.numeric(values[[v]])
    s <- p$size[[v]]
    on <- p$saddle[[v]]
    if (!any(on) || length(x) != length(s)) next
    # 兩邊都有界的（相關係數）：不超過範圍的四分之一
    range <- plan[[v]]$support %||% c(-Inf, Inf)
    s <- pmin(s, (sup_side(range, 2) - sup_side(range, 1)) / 4)
    none <- on & abs(x) < 1e-6 * s
    zero <- none & !p$alive[[v]]
    out <- on & !none & far(abs(x), s)
    # 大小各差一點，兩個一起被估的係數才不會永遠相同
    x[zero] <- (s * (0.7 + 0.1 * cos(2.4 * seq_along(x))))[zero]
    x[out] <- (sign(x) * s / 2)[out]
    if (any(zero | out)) values[[v]][] <- back_inside(x, plan[[v]]$support, s)
  }
  for (a in p$start) {
    if (all(is.na(a$to))) next
    now <- tryCatch(eval_decl(cm, a$decl, a$arg, values), error = function(e) NULL)
    if (is.null(now)) next
    to <- a$to * if (isTRUE(a$latent)) 0.5 else 1
    v <- scale_leaf(cm, a$arg, skip)
    if (is.null(v)) next
    # 起始值在平的一段上（pmax(s, 20) 的 s = 1）：s 動一動沒有作用，ECM 也離不開，所以差得不多也要換
    stuck <- bends(a$arg, v) && flat_at(cm, a$decl, a$arg, plan[[v]], now, values)
    # 係數的式子可以變號（a + d * x），少數幾列靠近 0 不算太小：看一半以上的列
    off_size <- if (isTRUE(a$factor)) mean(far(abs(now), to, 8)) > 0.5 else any(far(abs(now), to, 30))
    if (!stuck && !isTRUE(off_size)) next
    new <- solve_scale(cm, a$decl, a$arg, plan[[v]], to, values)
    if (is.null(new)) next
    if (stuck) {
      # 式子到不了更接近資料的大小（資料的標準差比 20 小）時不換
      then <- tryCatch(eval_decl(cm, a$decl, a$arg, new), error = function(e) NULL)
      off <- \(x) stats::median(abs(log(abs(x) / to)), na.rm = TRUE)
      if (is.null(then) || !isTRUE(off(then) < off(now) - 0.05)) next
    }
    new[[v]][] <- back_inside(as.numeric(new[[v]]), plan[[v]]$support, p$size[[v]])
    values <- new
  }
  values <- enforce_fixed(cm, values)
  if (all(is.finite(unlist(values[cm$est_vars])))) values else cm$values
}

# 起始值在平的一段上：變數動一點點（1%），式子的值都不變
flat_at <- function(cm, k, arg, b, now, values) {
  if (is.null(b)) return(FALSE)
  x <- values[[b$var]]
  move <- function(sign) {
    values[[b$var]][] <- if (all(sup_open(b$support))) x + sign * 0.01 * pmax(1, abs(x)) else from_free(to_free(x, b$support) + sign * 0.01, b$support)
    enforce_fixed(cm, values)
  }
  all(vapply(c(-1, 1), \(s) isTRUE(all.equal(tryCatch(eval_decl(cm, k, arg, move(s)), error = function(e) NULL), now, tolerance = 1e-12)), logical(1)))
}

# 跑出範圍的元素（相關係數在 (-1, 1)）放回範圍裡面，離那一邊十分之一寬（另一邊沒有界時是元素大小的十分之一）。
# 不換回原來的值：係數是 0 可能是鞍點。edge = TRUE：停在界上也可以
back_inside <- function(x, support, size = 1, edge = FALSE) {
  if (is.null(support)) return(x)
  lo <- rep_len(sup_side(support, 1), length(x))
  hi <- rep_len(sup_side(support, 2), length(x))
  size <- if (length(size) == length(x)) size else rep(1, length(x))
  gap <- if (edge) 0 else ifelse(is.finite(hi - lo), hi - lo, size) / 10
  ifelse(if (edge) x < lo else x <= lo, lo + gap, ifelse(if (edge) x > hi else x >= hi, hi - gap, x))
}

# 標準差的式子裡可以調整大小的變數：唯一的那個，或只以加法進入的（exp(l0 + l1 * x) 的 l0）
scale_leaf <- function(cm, arg, skip) {
  vars <- setdiff(intersect(all.vars(arg), cm$est_vars), skip)
  if (length(vars) == 0) return(NULL)
  if (length(vars) == 1) return(vars)
  add <- character()
  walk <- function(e) {
    if (is.name(e)) return(add <<- c(add, as.character(e)))
    if (!is.call(e) || !is.name(e[[1]])) return(NULL)
    fn <- as.character(e[[1]])
    if (fn == "[") return(add <<- c(add, as.character(e[[2]])))
    if (fn %in% c("+", "(", "exp", "sqrt")) for (a in as.list(e)[-1]) walk(a)
  }
  walk(arg)
  hit <- intersect(vars, add)
  if (length(hit) > 0) hit[1]
}

# 宣告 k 的每一列讀區塊的哪一個元素
scale_rows <- function(b, k, x, to) {
  child <- Filter(\(c) c$decl == k && length(c$elem) == length(to), b$children)
  if (length(x) > 1 && length(child) > 0) child[[1]]$elem else rep(1, length(to))
}

# 把變數 v 的每個元素設成讓式子最接近 to 的值（在 log 或原尺度的格點上找，再內插一次）
solve_scale <- function(cm, k, arg, b, to, values) {
  if (is.null(b) || !any(is.infinite(b$support))) return(NULL)
  v <- b$var
  low <- rep_len(sup_side(b$support, 1), length(values[[v]]))
  positive <- is.finite(low)
  t <- seq(-60, 60)
  put <- function(t) {
    values[[v]][] <- ifelse(positive, low + exp(t), t)
    enforce_fixed(cm, values)
  }
  ids <- scale_rows(b, k, values[[v]], to)
  gap <- vapply(t, \(x) {
    # 式子可以是負的（線性的標準差）：log 給 NaN，那個值不算
    r <- suppressWarnings(log(tryCatch(eval_decl(cm, k, arg, put(x)), error = function(e) NA_real_) / to))
    as.numeric(tapply(rep_len(r, length(to)), factor(ids, seq_len(max(ids, na.rm = TRUE))), stats::median, na.rm = TRUE))
  }, numeric(max(ids, na.rm = TRUE)))
  gap <- matrix(gap, ncol = length(t))
  x <- as.numeric(values[[v]])
  best <- apply(gap, 1, \(g) {
    i <- which.min(abs(g))
    # 這個式子到不了 to（tanh 最大是 1）
    if (length(i) == 0 || abs(g[i]) > 1.5) return(NA_real_)
    j <- if (i < length(t) && isTRUE(g[i] * g[i + 1] < 0)) i + 1 else if (i > 1 && isTRUE(g[i] * g[i - 1] < 0)) i - 1 else i
    if (i == j) t[i] else t[i] - g[i] * (t[j] - t[i]) / (g[j] - g[i])
  })
  if (length(best) == 1) best <- rep(best, length(x))
  length(best) <- length(x)
  ok <- is.finite(best)
  x[ok] <- ifelse(positive, low + exp(best), best)[ok]
  values[[v]][] <- x
  values
}

# 區塊加上 size。只有沒有範圍的元素（有範圍的是 1）、共變數矩陣 Cholesky 因子的非對角需要
param_units <- function(cm, plan, values) {
  p <- param_sizes(cm)
  out <- list()
  for (b in plan[cm$est_vars]) {
    if (is.null(b)) next
    if (b$update %in% c("invwishart", "wishart")) {
      l <- tryCatch(diag(t(chol(matrix(values[[b$var]], b$dim)))), error = function(e) rep(1, b$dim))
      at <- which(lower.tri(diag(b$dim), diag = TRUE), arr.ind = TRUE)
      out[[b$var]] <- ifelse(at[, 1] == at[, 2], 1, two_power(l[at[, 1]]))
    } else if (b$update %in% c("mh", "normal", "lasso", "mvnormal") && any(sup_open(b$support)) &&
      !b$var %in% names(cm$ordered)) {
      s <- two_power(p$size[[b$var]])
      out[[b$var]] <- ifelse(rep_len(sup_open(b$support), length(s)), s, 1)
    }
  }
  out
}

two_power <- function(x) 2^round(log2(x))

with_units <- function(blocks, unit) {
  lapply(blocks, \(b) {
    b$size <- unit[[b$var]]
    b
  })
}

# 一個區塊的無界尺度與原來的尺度
elem_to_free <- function(b, x) {
  u <- to_free(x, b$support)
  if (is.null(b$size)) u else u / b$size
}

elem_from_free <- function(b, u) from_free(if (is.null(b$size)) u else u * b$size, b$support)

# ---- 一維的牛頓步 -------------------------------------------------------------------

# 兩邊的差分（在無界尺度上，步長 h）。差比捨入誤差小就當成 0：二階差分量不到時把步長放大 100 倍再試一次。
# f 回傳每個元素（或每個單位，unit 是元素的單位）的目標，sel 是一起動的元素。
# cache 記住怎麼走都不變的元素（遮掉的負荷），每 20 次才再放大一次
diff_pair <- function(f, u, f0, h, cache = NULL, key = "", sel = rep(TRUE, length(u)), unit = seq_along(u)) {
  noise <- 32 * .Machine$double.eps * (1 + abs(f0[unit]))
  old <- cache[[key]] %||% list(flat = logical(length(u)), n = 0)
  step <- rep(h, length(u))
  pair <- function() {
    fp <<- f(u + step * sel)[unit]
    fm <<- f(u - step * sel)[unit]
    d <<- fp - 2 * f0[unit] + fm
  }
  fp <- fm <- d <- NULL
  pair()
  small <- sel & is.finite(d) & abs(d) <= noise & (!old$flat | old$n %% 20 == 0)
  bad <- sel & !is.finite(d) & is.finite(f0[unit])
  if (any(small | bad)) {
    step[small] <- 100 * h
    step[bad] <- h / 100
    pair()
  }
  if (!is.null(cache)) {
    if (length(old$flat) != length(u)) old$flat <- logical(length(u))
    old$flat[sel] <- (is.finite(d) & abs(d) <= noise & abs(fp - fm) <= noise)[sel]
    old$n <- old$n + 1
    cache[[key]] <- old
  }
  grad <- ifelse(abs(fp - fm) <= noise, 0, (fp - fm) / (2 * step))
  hess <- ifelse(abs(d) <= noise, 0, d / step^2)
  list(step = step, fp = fp, fm = fm, grad = grad, hess = hess)
}

# 預期的增量比捨入誤差還小的步不走，也就不必一直減半
# 斜率算不出來（標準差到了 0，密度是 Inf）時也不走
worth_step <- function(step, grad, f0) {
  worth <- abs(step * grad) > 1e-14 * (1 + abs(f0))
  ifelse(is.na(worth) | !worth, 0, step)
}

# 一步最多走多遠：log 與 logit 尺度 5，沒有範圍的元素是自己大小的 5 倍（離得遠時相對於目前的值）
step_limit <- function(u, support, cap = 5) ifelse(rep_len(sup_open(support), length(u)), cap * pmax(1, abs(u)), cap)

# 一維牛頓步 grad / |hess|。往上彎時仍然往上坡走；曲率量不到時走到上限。之後由呼叫端把不上升的步減半
newton_move <- function(grad, hess, u, support, cap = 5) {
  limit <- step_limit(u, support, cap)
  step <- ifelse(is.finite(hess) & hess != 0, grad / abs(hess), sign(grad) * limit)
  step[!is.finite(step)] <- 0
  pmax(pmin(step, limit), -limit)
}
