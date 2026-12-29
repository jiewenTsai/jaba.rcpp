# 斜率往無限大跑、卻停在格點的起伏上 --------------------------------------------------------
#
# 斜率很大時作答函數變成階梯，機率在兩個節點之間從 0 跳到 1。格點上的目標函數就跟著節點的位置起伏，斜率會停在
# 其中一個起伏上：那裡有曲率，ecm_downhill() 看不出它還在往無限大跑。所以另外做一次：
#   1. 找機率在前後兩個節點之間從幾乎 0 跳到幾乎 1 的觀測列（反應是離散的）。沒有的話就結束，平常的模型只花這一步
#   2. 這些列的斜率（係數乘在積分變數上的參數，看式子）放大 3 倍、9 倍，同一批列讀到的其他參數重新取最大，
#      用很密的等距格點比目標函數
#   3. 一直沒有變低：沒有有限的極大點。和其他往無限大跑的元素用同一個警告
# 只看一維的積分變數。更多維的格點沒辦法這麼密

step_dists <- c("dbern", "dbin", "dcat", "dcatlogit", ordinal_dists)

# 回傳沒有有限極大點的元素名稱
steep_away <- function(fit, jump = 0.9, slack = 1e-3, max_tried = 5, max_others = 8) {
  cm <- fit$cm
  setup <- fit$setup
  if (is.null(setup$latent) || length(setup$latent) != 1 || isTRUE(setup$discrete) || length(setup$disc_cols) > 0 ||
    !is.null(setup$bifactor) || !is.null(setup$laplace) || ncol(setup$nodes) != 1 || !is.finite(utils::tail(fit$objective, 1))) return(character())
  rows <- steep_rows(cm, setup, fit$values, jump)
  if (length(rows) == 0) return(character())
  reads <- lapply(stats::setNames(nm = setup$params), \(v) {
    r <- var_reads(cm, v)
    r <- r[r$row %in% rows, , drop = FALSE]
    r[free_mask(cm, v, length(fit$values[[v]]))[r$elem], , drop = FALSE]
  })
  reads <- Filter(\(r) nrow(r) > 0, reads)
  reads <- reads[vapply(names(reads), \(v) !is.null(fit$plan[[v]]) && fit$plan[[v]]$update %in% grid_updates, logical(1))]
  exprs <- unlist(lapply(unique(cm$ir$row_decl[rows]), \(k) {
    eta <- cm$families[[k]]$eta
    if (is.null(eta)) jaba.graph::ir_dist_args(cm$ir$decls[[k]]) else list(eta)
  }), recursive = FALSE)
  exprs <- Filter(\(e) is.language(e) && reads_any(e, setup$latent), exprs)
  slopes <- setdiff(intersect(names(reads), unlist(lapply(exprs, slope_reads, vars = setup$latent))), names(cm$ordered))
  times <- \(v) all(vapply(exprs, affine_in, logical(1), vars = v))
  at <- unlist(lapply(slopes, \(v) lapply(unique(reads[[v]]$elem), \(e) list(var = v, elem = e, name = elem_names(v, length(fit$values[[v]]), cm)[e]))), recursive = FALSE)
  at <- Filter(\(a) !a$name %in% fit$running_away, at)
  if (length(at) == 0) return(character())
  # 斜率最大的先看
  at <- utils::head(at[order(-vapply(at, \(a) abs(as.numeric(fit$values[[a$var]])[a$elem]), numeric(1)))], max_tried)
  dense <- dense_grid(fit)
  if (is.null(dense)) stop("the dense grid would be too large", call. = FALSE)
  value <- \(v) tryCatch(ecm_objective(dense$cm, dense$setup, v)$value, error = function(e) -Inf)
  runs <- vapply(at, \(a) {
    mine <- reads[[a$var]]$row[reads[[a$var]]$elem == a$elem]
    others <- unlist(lapply(names(reads), \(v) {
      e <- unique(reads[[v]]$elem[reads[[v]]$row %in% mine])
      if (v == a$var) e <- setdiff(e, a$elem)
      lapply(e, \(i) list(var = v, elem = i, support = elem_side(fit$plan[[v]]$support, i), scales = !v %in% slopes && times(v)))
    }), recursive = FALSE)
    s <- elem_side(fit$plan[[a$var]]$support, a$elem)
    grow <- \(x, t) if (identical(s, c(0, Inf)) || times(a$var)) x * t else x + log(t)
    # 其他參數從原來的值、從一起放大的值（a * theta + b 的 b：階梯留在原地）各開始一次
    out <- function(values, t) {
      moved <- values
      moved[[a$var]][a$elem] <- grow(values[[a$var]][a$elem], t)
      if (!all(moved[[a$var]][a$elem] > s[1], moved[[a$var]][a$elem] < s[2])) return(NULL)
      wide <- moved
      for (o in Filter(\(o) o$scales, others)) wide[[o$var]][o$elem] <- wide[[o$var]][o$elem] * t
      best <- if (isTRUE(value(wide) > value(moved))) wide else moved
      best_others(best, others, value, max_others)
    }
    now <- best_others(fit$values, others, value, max_others)
    for (t in c(3, 3)) {
      new <- out(now$values, t)
      if (is.null(new) || !isTRUE(new$value > now$value - slack)) return(FALSE)
      now <- new
    }
    TRUE
  }, logical(1))
  vapply(at[runs], `[[`, "", "name")
}

elem_side <- function(support, i) as.numeric(if (is.matrix(support)) support[i, ] else support)

# 機率在前後兩個節點之間差超過 jump 的觀測列（整個模型的列號）。不看相鄰的兩個：階梯剛好在節點上時，兩邊各只差一半
steep_rows <- function(cm, setup, values, jump) {
  decls <- Filter(\(k) {
    d <- cm$ir$decls[[k]]
    d$dist %in% step_dists && !d$target %in% cm$est_vars
  }, unique(setup$latent_decls))
  if (length(decls) == 0) return(integer())
  at <- order(setup$nodes[, 1])
  unlist(lapply(decls, \(k) {
    hit <- logical(cm$ir$decls[[k]]$n_rows)
    last <- list()
    for (q in at) {
      p <- exp(decl_loglik(cm, k, set_node(setup, values, q)))
      if (length(last) == 2) hit <- hit | (abs(p - last[[1]]) > jump) %in% TRUE
      last <- c(utils::tail(last, 1), list(p))
    }
    which(hit) + which(cm$ir$row_decl == k)[1] - 1L
  }))
}

# 目標函數的設定換成很密的等距格點，蓋住每個人先驗的 6 個標準差
dense_grid <- function(fit, spacing = 0.005, reach = 6) {
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  n <- affine_n_units(setup, fit$values)
  k <- if (isTRUE(setup$joint)) setup$prior_list[[1]]$decl else fit$plan[[setup$latent]]$prior_decl
  a <- decl_args(cm, k, fit$values)
  from <- min(a$mean - reach * a$sd)
  to <- max(a$mean + reach * a$sd)
  n_rows <- sum(vapply(setup$latent_decls, \(k) as.numeric(cm$ir$decls[[k]]$n_rows), numeric(1)))
  Q <- min(ceiling((to - from) / (spacing * min(a$sd))) + 1, max(3e7 / n, 100), max(1e8 / n_rows, 1000))
  # 太疏就看不出差別
  if (!is.finite(Q) || (to - from) / Q > 10 * spacing * min(a$sd)) return(NULL)
  x <- seq(from, to, length.out = Q)
  h <- x[2] - x[1]
  setup$nodes <- setup$grid_z <- matrix(x)
  setup$adaptive <- FALSE
  if (isTRUE(setup$joint)) {
    # 先驗的密度由目標函數自己加
    setup$node_array <- array(rep(x, each = n), c(n, length(x), 1))
    setup$log_prior_nodes <- rep(log(h), length(x))
  } else {
    setup$log_prior_nodes <- stats::dnorm(x, a$mean[1], a$sd[1], log = TRUE) + log(h)
  }
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  list(cm = cm, setup = setup)
}

# others 列的元素（在自由尺度上）重新取最大。太多個時不動，只是比較保守
best_others <- function(values, others, value, max_others) {
  if (length(others) == 0 || length(others) > max_others) return(list(values = values, value = value(values)))
  x <- vapply(others, \(o) as.numeric(values[[o$var]])[o$elem], numeric(1))
  u <- unname(mapply(\(o, x) to_free(x, o$support), others, x))
  put <- function(u) {
    for (i in seq_along(others)) values[[others[[i]]$var]][others[[i]]$elem] <- from_free(u[i], others[[i]]$support)
    values
  }
  if (!all(is.finite(u))) return(list(values = values, value = value(values)))
  # 大的截距（a * theta + b 的 b 跟著 a 變大）用自己的大小當單位
  o <- tryCatch(stats::optim(u, \(u) {
    f <- -value(put(u))
    if (is.finite(f)) f else 1e10
  }, method = "BFGS", control = list(parscale = pmax(1, abs(u)), maxit = 50, reltol = 1e-9)), error = function(e) NULL)
  if (is.null(o) || o$value >= 1e10) list(values = values, value = value(values)) else list(values = put(o$par), value = -o$value)
}
