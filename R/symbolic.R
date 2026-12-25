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
  if (fn %in% c("^", "pow")) return(identical(as.numeric(tryCatch(a[[2L]], error = \(e) 0))[1L], 1) && ok(a[1L]))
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
  "pnorm", "probit", "qnorm", "icloglog", "cloglog", ".jc_cbind", ".jc_rows", ".jc_slice", ".jc_rowreduce")

user_fun_bends <- function(fn, funs = bend_funs) {
  f <- get0(fn, envir = cond_fun_env(), mode = "function")
  if (is.null(f) || is.primitive(f)) return(FALSE)
  any(all.names(body(f)) %in% c(funs, "if", "ifelse", "switch"))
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
  Filter(Negate(is.null), c(jaba.ir::ir_dist_args(d), list(rhs$lower_, rhs$upper_)))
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
  for (k in decls) {
    d <- cm$ir$decls[[k]]
    rhs <- as.list(d$rhs)
    ends <- c(list(rhs$lower_, rhs$upper_), if (d$dist == "dunif") jaba.ir::ir_dist_args(d))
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
      if (!any(vapply(split(seq_len(n), (seq_len(n) - 1) %/% (n / D)), \(el) jumps_at(cm, k, e, v, el), logical(1)))) next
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
jumps_at <- function(cm, k, e, v, el = seq_along(cm$values[[v]])) {
  prior <- defining_decl(cm, v)
  a <- if (cm$ir$decls[[prior]]$dist == "dnorm") decl_args(cm, prior, cm$values) else list(mean = 0, sd = 1)
  m <- mean(a$mean)
  s <- max(a$sd)
  if (!is.finite(m) || !is.finite(s) || s <= 0) return(TRUE)
  values <- cm$values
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
  a <- jaba.ir::ir_dist_args(d)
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
