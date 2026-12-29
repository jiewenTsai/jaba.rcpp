# 看式子的結構判斷仿射與轉折 ----------------------------------------------------------------
#
# 只代幾個點看不出別處的轉折：min(theta - b, 1.5) 在 0、1、-2.3 都是直線。所以「是不是直線」由式子的
# 結構決定，代點只用來求係數。不認得的函數一律當成不是直線：慢一點，但答案是對的。

reads_any <- function(e, vars) any(all.vars(e) %in% vars)

call_name <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""

# 式子的引數（去掉空的索引，例如 x[i, ]）
call_args <- function(e) Filter(\(a) !identical(a, quote(expr = )), as.list(e)[-1L])

# 式子對 vars（一起看）是不是仿射。兩個因子都讀到 vars 的乘積不是
affine_in <- function(e, vars) {
  if (is.null(e) || !reads_any(e, vars) || is.name(e)) return(TRUE)
  if (!is.call(e)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  hit <- vapply(a, reads_any, logical(1), vars = vars)
  ok <- function(x) all(vapply(x, affine_in, logical(1), vars = vars))
  if (fn %in% c("(", "+", "-", "c", "sum", "mean", ".jc_cbind", ".jc_rows")) return(ok(a))
  if (fn %in% c("*", "%*%", "inprod")) return(sum(hit) == 1L && ok(a[hit]))
  if (fn %in% c("/", "[", ".jc_slice")) return(!any(hit[-1L]) && ok(a[1L]))
  if (fn == "ifelse") return(!hit[1L] && ok(a[-1L]))
  if (fn == ".jc_rowreduce") return(as.character(a[[1L]]) %in% c("sum", "mean") && ok(a[2L]))
  if (fn %in% c("^", "pow")) return(length(a) == 2L && is.numeric(a[[2L]]) && a[[2L]] == 1 && ok(a[1L]))
  FALSE
}

# 有轉折（導數不連續）或跳躍的函數
jump_funs <- c("step", "equals", "<", ">", "<=", ">=", "==", "!=", "!", "&", "|", "&&", "||", "floor", "ceiling", "round", "trunc",
  "sign", "%%", "%/%", "any", "all")
bend_funs <- c("max", "min", "pmax", "pmin", "abs", jump_funs)

# 式子在 vars 上有轉折的函數名稱，沒有就是 character()。使用者的函數看它的內容
bend_heads <- function(e, vars, funs = bend_funs) {
  if (is.null(e) || !is.call(e) || !reads_any(e, vars)) return(character())
  fn <- call_name(e)
  a <- call_args(e)
  hit <- vapply(a, reads_any, logical(1), vars = vars)
  mine <- if (fn %in% funs) {
    fn
  } else if (fn == "ifelse" && hit[1L]) {
    "ifelse"
  } else if (fn == ".jc_rowreduce" && as.character(a[[1L]]) %in% funs) {
    as.character(a[[1L]])
  } else if (fn == "[" && any(hit[-1L])) {
    "["
  } else if (!fn %in% c(smooth_funs, bend_funs) && user_fun_bends(fn, funs)) {
    fn
  }
  unique(c(mine, unlist(lapply(a, bend_heads, vars = vars, funs = funs))))
}

bends <- function(e, vars) length(bend_heads(e, vars)) > 0

smooth_funs <- c("(", "+", "-", "*", "/", "^", "pow", "c", "sum", "prod", "mean", "inprod", "%*%", "[", "ifelse", "exp", "log", "log1p",
  "expm1", "sqrt", "sin", "cos", "tan", "tanh", "ilogit", "inv_logit", "expit", "plogis", "logit", "qlogis", "phi", "Phi", "iprobit",
  "pnorm", "probit", "qnorm", "icloglog", "cloglog", ".jc_cbind", ".jc_rows", ".jc_slice", ".jc_rowreduce", ".jc_each")

# 使用者的函數裡有沒有會轉折的函數。它呼叫的函數也是使用者寫的時候，一起看
user_fun_bends <- function(fn, funs = bend_funs, env = cond_fun_env(), seen = list()) {
  f <- get0(fn, envir = env, mode = "function")
  if (is.null(f) || is.primitive(f) || any(vapply(seen, identical, logical(1), f))) return(FALSE)
  used <- all.names(body(f))
  if (any(used %in% c(funs, "if", "ifelse", "switch"))) return(TRUE)
  own <- Filter(\(g) is_own_fun(g, environment(f)), unique(used))
  any(vapply(own, user_fun_bends, logical(1), funs = funs, env = environment(f), seen = c(seen, f)))
}

# 名稱 fn 是不是使用者寫的函數（不在任何套件裡）
is_own_fun <- function(fn, env) {
  f <- get0(fn, envir = env, mode = "function")
  !is.null(f) && !is.primitive(f) && !isNamespace(environment(f))
}

# 寫函數時的語法與排列資料的函數：本身不會讓結果轉折
plain_funs <- c("{", "<-", "=", "return", ":", "[[", "$", "length", "nrow", "ncol", "NROW", "NCOL", "dim", "seq_len", "seq_along",
  "rep", "rep_len", "matrix", "array", "numeric", "cbind", "rbind", "t", "outer", "crossprod", "tcrossprod", "%o%", "drop", "unname",
  "as.numeric", "as.vector", "as.matrix", "rowSums", "colSums", "rowMeans", "colMeans", "cumsum", "exp", "sinh", "cosh", "atan")

# 式子在 vars 上可能有轉折，比 bend_heads() 寬：除了名稱就看得出來的，還有 sqrt((a - 1)^2)、不認得的函數、
# 內容不全是平滑函數的使用者函數。只用在參數上，真的有沒有由 on_crease() 代值決定；多列的只多花一點時間
may_bend <- function(e, vars) length(bend_heads(e, vars)) > 0 || not_surely_smooth(e, vars)

not_surely_smooth <- function(e, vars) {
  if (is.null(e) || !is.call(e) || !reads_any(e, vars)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  if (any(vapply(a, not_surely_smooth, logical(1), vars = vars))) return(TRUE)
  # 開根號的底碰到 0 又回頭時有尖點。底是仿射的（sqrt(v)）只在範圍的邊上到 0
  if (fn == "sqrt") return(!affine_in(a[[1L]], vars))
  if (fn %in% c("^", "pow")) return(!whole_power(a[[2L]]) && !affine_in(a[[1L]], vars))
  if (fn %in% smooth_funs) return(FALSE)
  !user_fun_smooth(fn)
}

whole_power <- function(e) {
  while (is.call(e) && call_name(e) == "(") e <- e[[2L]]
  is.numeric(e) && length(e) == 1L && e == round(e)
}

user_fun_smooth <- function(fn, env = cond_fun_env(), seen = list()) {
  # 沒有名稱的（stats::approx()、當場寫的函數）：不認得
  if (!nzchar(fn)) return(FALSE)
  f <- get0(fn, envir = env, mode = "function")
  if (is.null(f) || is.primitive(f) || isNamespace(environment(f))) return(FALSE)
  if (any(vapply(seen, identical, logical(1), f))) return(TRUE)
  powers_ok <- function(e) {
    if (!is.call(e)) return(TRUE)
    if (call_name(e) %in% c("^", "pow") && !whole_power(e[[3L]])) return(FALSE)
    all(vapply(as.list(e)[-1L], powers_ok, logical(1)))
  }
  # 引數可以是任何式子，所以開根號一律不算平滑
  known <- setdiff(c(smooth_funs, plain_funs), c("sqrt", "ifelse"))
  powers_ok(body(f)) && all(vapply(setdiff(expr_call_heads(body(f)), known), user_fun_smooth, logical(1), env = environment(f), seen = c(seen, f)))
}

# ---- 係數與常數項讀到哪些變數 --------------------------------------------------------------
#
# 快取靠這幾個函數決定「換了哪個變數要重算」。不能代值去試：pmin(a, 1) 在 a = 3、tanh(a) 在 a = 25 附近動一動，
# 值都不變。這裡只看式子，寧可多列，不會漏掉。

# 式子對 vars 仿射（affine_in()）時，vars 的係數讀到的變數。不是仿射時是全部
slope_reads <- function(e, vars) {
  if (is.null(e) || !is.call(e) || !reads_any(e, vars)) return(character())
  if (!affine_in(e, vars)) return(setdiff(all.vars(e), vars))
  a <- call_args(e)
  hit <- vapply(a, reads_any, logical(1), vars = vars)
  inner <- unlist(lapply(a[hit], slope_reads, vars = vars))
  # 相加的項與係數無關，其餘的（乘數、除數、索引、條件）都算
  other <- if (!call_name(e) %in% c("(", "+", "-", "c", ".jc_cbind")) unlist(lapply(a[!hit], all.vars))
  unique(as.character(c(inner, other)))
}

# vars 是 0 時式子一定是 0：a * theta、x[i] * (theta[i] / s)
zero_with <- function(e, vars) {
  if (is.name(e)) return(as.character(e) %in% vars)
  if (!is.call(e) || !reads_any(e, vars)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  if (fn %in% c("(", "+", "-", "c", "sum", "mean")) return(all(vapply(a, zero_with, logical(1), vars = vars)))
  if (fn %in% c("*", "%*%", "inprod")) return(any(vapply(a, zero_with, logical(1), vars = vars)))
  if (fn == "ifelse") return(!reads_any(a[[1L]], vars) && all(vapply(a[-1L], zero_with, logical(1), vars = vars)))
  if (fn %in% c("/", "[", ".jc_slice")) return(!any(vapply(a[-1L], reads_any, logical(1), vars = vars)) && zero_with(a[[1L]], vars))
  FALSE
}

# vars 是 0 時式子的值讀到的變數
offset_reads <- function(e, vars) {
  if (is.null(e) || zero_with(e, vars)) return(character())
  if (!reads_any(e, vars)) return(all.vars(e))
  if (call_name(e) %in% c("(", "+", "-", "c")) return(unique(as.character(unlist(lapply(call_args(e), offset_reads, vars = vars)))))
  setdiff(all.vars(e), vars)
}

# 式子的值直接是 v 的一個元素：v、v[i]、v[i, z[i]]、ifelse(條件, v[1], v[2])。索引與條件可以讀別的變數，不能讀 v 自己
only_reads <- function(e, v) {
  if (is.name(e)) return(as.character(e) == v)
  if (!is.call(e)) return(FALSE)
  a <- call_args(e)
  if (call_name(e) != "(" && any(vapply(if (call_name(e) == "ifelse") a[1L] else a[-1L], reads_any, logical(1), vars = v))) return(FALSE)
  switch(call_name(e), "(" = , "[" = , .jc_slice = , .jc_rows = only_reads(a[[1L]], v),
    ifelse = all(vapply(a[-1L], only_reads, logical(1), v = v)), FALSE)
}

# 式子裡當成數值用的變數（索引與 ifelse() 的條件不算）
value_reads <- function(e) {
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(character())
  a <- call_args(e)
  if (length(a) == 0) return(character())
  fn <- call_name(e)
  unique(as.character(unlist(lapply(if (fn %in% c("[", ".jc_slice")) a[1L] else if (fn == "ifelse") a[-1L] else a, value_reads))))
}

# 會讓別的變數「看起來沒有作用」的函數：有轉折的，和走到底就平的
flat_funs <- c(bend_funs, "ifelse", "tanh", "ilogit", "inv_logit", "expit", "plogis", "phi", "Phi", "iprobit", "pnorm", "icloglog", "inv_cloglog")

# 使用者的函數裡有這些時，整欄一起算可能和逐列算不同：max(x, 1) 把整欄變成一個數
column_funs <- c("sum", "prod", "mean", "max", "min", "range", "any", "all", "if", "while", "switch", "sd", "var", "median",
  "cumsum", "cumprod", "rev", "sort", "order", "which", "which.max", "which.min", "&&", "||", "isTRUE", "isFALSE", "Reduce", "do.call")

# idx 是迴圈變數，est 是要估的變數
mixes_rows <- function(e, idx = character(), est = character()) {
  if (!is.call(e)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  if (!fn %in% c(smooth_funs, bend_funs, "", ":") && fn %in% names(getOption("jaba.graph.custom_funs", list()))) {
    if (user_fun_mixes(fn) || one_condition(e, idx, est)) return(TRUE)
  }
  any(vapply(a, mixes_rows, logical(1), idx = idx, est = est))
}

# 使用者的函數裡 ifelse() 的條件不隨列變，而且讀到參數（f(k, x[i]) 裡的 ifelse(k > 0.7, x, 0)）：條件只有一個值，
# ifelse() 就只給第一列的值，抽幾列比對時可能剛好在另一邊。條件只讀資料時，比對一定看得到
one_condition <- function(e, idx, est, seen = list()) {
  f <- get0(call_name(e), envir = cond_fun_env(), mode = "function")
  if (is.null(f) || is.primitive(f) || !"ifelse" %in% user_fun_heads(call_name(e))) return(FALSE)
  args <- tryCatch(as.list(match.call(f, e))[-1L], error = function(err) NULL)
  if (is.null(args)) return(TRUE)
  by_row <- names(args)[vapply(args, reads_any, logical(1), vars = idx)]
  moving <- setdiff(names(args)[vapply(args, reads_any, logical(1), vars = est)], by_row)
  if (length(moving) == 0L) return(FALSE)
  calls_to <- function(x, fns) {
    if (!is.call(x)) return(list())
    c(if (call_name(x) %in% fns) list(x), unlist(lapply(call_args(x), calls_to, fns = fns), recursive = FALSE))
  }
  # 函數裡面算出來的變數：每一次放的值都讀到隨列變的，自己才隨列變。放過參數的（z <- x; z <- k）不算。
  # 第二次起可以讀自己（z <- z * 2）。本來不隨列變的引數，另一個分支可能沒有重放，也不算
  sets <- calls_to(body(f), c("<-", "=", "<<-"))
  into <- vapply(sets, \(s) all.vars(s[[2L]])[1L], "")
  again <- intersect(by_row, into)
  by_row <- setdiff(by_row, into)
  for (round in seq_along(sets)) for (v in setdiff(into, c(by_row, setdiff(names(args), again)))) {
    mine <- sets[into == v]
    ok <- vapply(seq_along(mine), \(j) reads_any(mine[[j]][[3L]], c(by_row, if (j > 1L || v %in% again) v)), logical(1))
    if (all(ok)) by_row <- union(by_row, v)
  }
  moving <- setdiff(union(moving, into), by_row)
  tests <- calls_to(body(f), "ifelse")
  if (!all(vapply(tests, \(x) reads_any(x[[2L]], by_row), logical(1)))) return(TRUE)
  # 它呼叫的使用者函數也一樣看
  inner <- setdiff(calls_to(body(f), names(getOption("jaba.graph.custom_funs", list()))), seen)
  any(vapply(inner, one_condition, logical(1), idx = by_row, est = moving, seen = c(seen, inner)))
}

# 使用者的函數（和它呼叫的使用者函數）裡用到的名稱
user_fun_heads <- function(fn, seen = character()) {
  used <- all.names(body(get0(fn, envir = cond_fun_env(), mode = "function")))
  own <- setdiff(intersect(used, names(getOption("jaba.graph.custom_funs", list()))), c(seen, fn))
  unique(c(used, unlist(lapply(own, user_fun_heads, seen = c(seen, fn)))))
}

user_fun_mixes <- function(fn, seen = character()) {
  f <- get0(fn, envir = cond_fun_env(), mode = "function")
  if (is.null(f) || is.primitive(f)) return(FALSE)
  used <- all.names(body(f))
  if (any(used %in% column_funs)) return(TRUE)
  own <- setdiff(intersect(used, names(getOption("jaba.graph.custom_funs", list()))), c(seen, fn))
  any(vapply(own, user_fun_mixes, logical(1), seen = c(seen, fn)))
}

# 還有自由元素的連續估計變數（不含 except）
moving_vars <- function(cm, except = character()) {
  Filter(\(w) !is_discrete_var(cm, w) && any(free_mask(cm, w, length(cm$values[[w]]))), setdiff(cm$est_vars, except))
}

# ---- 被積分的變數上的轉折與跳躍 ----------------------------------------------------------

# 宣告 k 的每個引數（含截斷的界）
decl_exprs <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  rhs <- as.list(d$rhs)
  Filter(Negate(is.null), c(jaba.graph::ir_dist_args(d), list(rhs$lower_, rhs$upper_)))
}

# decls 在積分變數上有折點的函數名稱（給訊息用），沒有就是 character()。有折點時適應式格點不準，要用密的固定格點
kink_names <- function(cm, decls, latent) {
  out <- lapply(decls, \(k) c(
    if (identical(cm$families[[k]]$type, "ald")) "asymmetric_laplace",
    lapply(decl_exprs(cm, k), bend_heads, vars = latent)))
  out <- unique(unlist(out))
  # 使用者寫的是 max()、min()
  out <- unique(ifelse(out %in% c("pmax", "pmin"), sub("^p", "", out), out))
  if (length(setdiff(out, jump_funs)) > 0) setdiff(out, jump_funs) else out
}

# 被積分的函數在積分變數上有跳躍時，Gauss–Hermite 的誤差不隨節點數穩定變小，估計值還會去遷就節點的位置：停下來。
# ifelse(theta > 1, 1, theta) 這種接得起來的只是折點，用代值二分法分辨
check_jumps <- function(cm, decls, latent) {
  latent <- setdiff(latent, cm$latent$sum)
  # ifelse(theta > 0.5, a, 1) 在 a = 1 的時候剛好接得起來，所以不能只看起始值：另外看兩組離得遠的參數值
  states <- NULL
  for (k in decls) {
    d <- cm$ir$decls[[k]]
    rhs <- as.list(d$rhs)
    ends <- c(list(rhs$lower_, rhs$upper_), if (d$dist == "dunif") jaba.graph::ir_dist_args(d))
    edge <- intersect(latent, unlist(lapply(ends, all.vars)))
    if (length(edge) > 0) {
      stop(sprintf("jaba: the range of `%s` depends on `%s`, so its density jumps to 0 where `%s` changes. ", d$target, edge[1], edge[1]),
        "Quadrature is not reliable there. Use cond_gibbs()", call. = FALSE)
    }
    for (e in decl_exprs(cm, k)) for (v in intersect(latent, all.vars(e))) {
      how <- bend_heads(e, v, jump_funs)
      if (length(how) == 0) next
      # 多變量的積分變數一次動一個維度（theta[i, 1] > theta[i, 2] 一起動時看不出跳躍）
      n <- length(cm$values[[v]])
      D <- if (cm$ir$decls[[defining_decl(cm, v)]]$dist == "dmnorm") utils::tail(dim(cm$values[[v]]) %||% n, 1) else 1
      states <- states %||% Filter(Negate(is.null), c(list(cm$values), lapply(c(0.7, -0.7), far_values, cm = cm, values = cm$values, moved = latent)))
      dims <- split(seq_len(n), (seq_len(n) - 1) %/% (n / D))
      if (!any(vapply(states, \(x) any(vapply(dims, \(el) jumps_at(cm, k, e, v, el, x), logical(1))), logical(1)))) next
      shown <- sprintf(if (grepl("^[A-Za-z]", how[1])) "%s()" else "a comparison (%s)", how[1])
      stop(sprintf(paste0("jaba: the model of `%s` jumps at some value of `%s`, through %s. ",
        "Gauss-Hermite quadrature is not reliable for a function with a jump. Use cond_gibbs(), or write a smooth function of `%s`, ",
        "like ilogit(10 * (%s - cut))"), d$target, v, shown, v, v), call. = FALSE)
    }
  }
  invisible()
}

# 式子 e 對 v 有沒有跳躍：v 的元素 el 一起走過 [-6, 6]（先驗標準差的單位），找相鄰的差最突出的區間，
# 每次切一半、留下差比較大的那一半。連續的函數差會趨近 0，跳躍的不會
jumps_at <- function(cm, k, e, v, el = seq_along(cm$values[[v]]), values = cm$values) {
  prior <- defining_decl(cm, v)
  a <- if (cm$ir$decls[[prior]]$dist == "dnorm") decl_args(cm, prior, values) else list(mean = 0, sd = 1)
  m <- mean(a$mean)
  s <- max(a$sd)
  if (!is.finite(m) || !is.finite(s) || s <= 0) return(TRUE)
  at <- function(t) {
    values[[v]][el] <- m + s * t
    as.vector(suppressWarnings(eval_decl_mat(cm, k, e, values)))
  }
  t <- seq(-6, 6, length.out = 241) + 0.0137
  M <- tryCatch(vapply(t, at, numeric(length(at(0)))), error = function(err) NULL)
  if (is.null(M)) return(TRUE)
  M <- matrix(M, ncol = length(t))
  D <- abs(M[, -1, drop = FALSE] - M[, -ncol(M), drop = FALSE])
  D[!is.finite(D)] <- 0
  # 和左右兩個區間比：直線的斜率再大也不突出
  n <- ncol(D)
  out <- D - (D[, c(1, seq_len(n - 1)), drop = FALSE] + D[, c(seq_len(n)[-1], n), drop = FALSE]) / 2
  top <- utils::head(order(-out), 200)
  top <- top[out[top] > 1e-9 * (1 + max(abs(M[is.finite(M)])))]
  # 同一個區間、同樣的差只看一次
  key <- cbind((top - 1) %/% nrow(D) + 1, signif(out[top], 6))
  top <- utils::head(top[!duplicated(key)], 12)
  for (i in top) {
    r <- (i - 1) %% nrow(D) + 1
    j <- (i - 1) %/% nrow(D) + 1
    lo <- t[j]
    hi <- t[j + 1]
    f_lo <- M[r, j]
    f_hi <- M[r, j + 1]
    first <- abs(f_hi - f_lo)
    for (h in 1:30) {
      mid <- (lo + hi) / 2
      f <- at(mid)[r]
      if (!is.finite(f)) break
      if (abs(f - f_lo) >= abs(f_hi - f)) {
        hi <- mid
        f_hi <- f
      } else {
        lo <- mid
        f_lo <- f
      }
    }
    if (abs(f_hi - f_lo) > 1e-4 * first) return(TRUE)
  }
  FALSE
}

# 積分變數的先驗有 lower / upper：節點是常態的，不能用
stop_truncated_latent <- function(cm, v, k) {
  d <- cm$ir$decls[[k]]
  if (!isTRUE(d$truncated)) return(invisible())
  rhs <- as.list(d$rhs)
  a <- jaba.graph::ir_dist_args(d)
  has <- c(lower = !is.null(rhs$lower_), upper = !is.null(rhs$upper_))
  txt <- \(e) paste(deparse(e), collapse = "")
  msg <- sprintf("jaba: `%s` is integrated by quadrature and its prior has %s. cond_ecm() can only integrate a normal prior without bounds. Use cond_gibbs()",
    v, paste(names(has)[has], collapse = " and "))
  known <- !any(unlist(lapply(c(a, list(rhs$lower_, rhs$upper_)), all.vars)) %in% c(cm$est_vars, d$index_names))
  if (d$dist == "dnorm" && known) {
    b <- decl_bounds(cm, k, cm$values)
    p <- decl_args(cm, k, cm$values)
    lo <- signif((max(b$lower) - p$mean[1]) / p$sd[1], 6)
    hi <- signif((min(b$upper) - p$mean[1]) / p$sd[1], 6)
    msg <- sprintf(paste0("%s, or integrate a standard normal and transform it: z ~ normal(0, 1, dim = N) |> quadrature(); ",
      "%s <- %g + %g * qnorm(pnorm(%g) + (pnorm(%g) - pnorm(%g)) * pnorm(z))"), msg, v, p$mean[1], p$sd[1], lo, hi, lo)
  }
  stop(msg, call. = FALSE)
}

# 模型裡 quadrature(points = ) 寫的節點數，有名字的向量
model_points <- function(cm, latent) {
  out <- lapply(stats::setNames(latent, latent), \(v) cm$rules[[v]]$points)
  unlist(Filter(\(p) is.numeric(p) && length(p) == 1 && p >= 2, out))
}
