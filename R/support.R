# 引擎支援什麼：一張表，cond_model() 在規劃之前照它檢查 ---------------------------------------
#
# 表的每一列是模型語言的一種寫法，兩個用途：observed（有資料的敘述）與 unknown（要估的變數）。
# 值是 "yes"、"no"，或 "gibbs"（只有抽樣器可以）。表外的寫法一律停下來，不交給區塊去猜。
# cond_support() 與說明頁（man/cond_support.Rd）都從這張表產生

support_table <- local({
  row <- function(name, ir, observed, unknown, note = "") {
    data.frame(name = name, ir = ir, observed = observed, unknown = unknown, note = note)
  }
  other <- "use jaba.torch or jaba.rtmb"
  rbind(
    row("normal", "dnorm", "yes", "yes"),
    row("half_normal", "dnorm", "yes", "yes"),
    row("half_t", "d_half_t", "yes", "yes"),
    row("half_t_var", "d_half_t_var", "yes", "yes", "a half_t() prior written for the variance"),
    row("lognormal", "dlnorm", "yes", "yes"),
    row("student_t", "dt", "yes", "yes"),
    row("logistic", "dlogis", "yes", "yes"),
    row("double_exponential", "dald", "yes", "yes"),
    row("asymmetric_laplace", "dald", "yes", "yes"),
    row("shash", "dshash", "yes", "yes"),
    row("exponential", "dexp", "yes", "yes"),
    row("gamma", "dgamma", "yes", "yes"),
    row("inv_gamma", "dinvgamma", "yes", "yes"),
    row("weibull", "dweib", "yes", "yes"),
    row("beta", "dbeta", "yes", "yes"),
    row("beta_proportion", "dbeta", "yes", "yes"),
    row("uniform", "dunif", "yes", "yes"),
    row("pc_sd", "dpc_sd", "yes", "yes"),
    row("pc_prec", "dpc_prec", "yes", "yes"),
    row("flat", "dflat", "no", "yes", "a prior only"),
    row("half_flat", "dhalfflat", "no", "yes", "a prior only"),
    row("bernoulli", "dbern", "yes", "yes", "an unknown needs |> enumerate() in cond_ecm()"),
    row("categorical", "dcat", "yes", "yes", "an unknown needs |> enumerate() in cond_ecm()"),
    row("binomial", "dbin", "yes", "no", "write an unknown count as categorical() with one class per value"),
    row("poisson", "dpois", "yes", "no", "an unknown count has no upper limit: write it as categorical() over 0, 1, ..., K"),
    row("negative_binomial", "dnegbin", "yes", "no", "an unknown count has no upper limit: write it as categorical() over 0, 1, ..., K"),
    row("zero_inflated_poisson", "dzipois", "yes", "no", "an unknown count has no upper limit: write it as categorical() over 0, 1, ..., K"),
    row("ordered_logistic", "dordlogit", "yes", "no", "write the unknown class with categorical()"),
    row("ordered_probit", "dordprobit", "yes", "no", "write the unknown class with categorical()"),
    row("partial_credit", "dpcm", "yes", "no", "write the unknown class with categorical()"),
    row("dirichlet", "ddirch", "yes", "yes"),
    row("multi_normal", "dmnorm", "yes", "yes"),
    row("wishart", "dwish", "no", "yes", "a prior only"),
    row("inv_wishart", "dinvwish", "no", "yes", "a prior only"),
    row("lkj_corr", "", "no", "no", paste0("give the covariance matrix an inv_wishart() prior, or ", other)),
    row("ar1", "", "no", "no", other),
    row("random_walk", "", "no", "no", other),
    row("markov", "", "no", "no", "write `z[t]` given `z[t - 1]` on its own line for each step, or use jaba.rtmb::jaba()"),
    row("mixture", "", "no", "no", paste0("write the class of each unit as z ~ categorical(p) |> enumerate() and index by z, or ", other)),
    row("loglik", "dloglik", "no", "no", paste0("register the density with cond_distribution(), or ", other))
  )
})

# IR 的分配名稱換回模型裡的寫法，給訊息用
dist_label <- function(dist) {
  base <- sub("^d_cens_", "", dist)
  base <- switch(base, dtppcm = "dpcm", dcatlogit = "dcat", base)
  name <- support_table$name[match(base, support_table$ir)]
  paste0(if (is.na(name)) dist else name, "()")
}

support_modifiers <- local({
  row <- function(name, gibbs, ecm, note = "") data.frame(name = name, gibbs = gibbs, ecm = ecm, note = note)
  other <- "use jaba.torch or jaba.rtmb"
  rbind(
    row("fix()", "yes", "yes", paste("the fixed values are not data for the unknowns of the prior, unless you write as_data = TRUE;",
      "not with quadrature(), enumerate() or laplace(). A simplex or a matrix is fixed as a whole")),
    row("ordered()", "yes", "yes", "the density is not divided by the probability of the order; see `?cond_model`"),
    row("lower =, upper = (numbers or data)", "yes", "yes"),
    row("lower =, upper = (with unknowns)", "yes", "no", "write the unknown bound as a difference, or use cond_gibbs()"),
    row("censor()", "yes", "yes", paste("observed normal, lognormal, student_t, logistic, exponential, gamma, inv_gamma,",
      "weibull and beta, without lower = or upper =")),
    row("quadrature()", "yes", "yes", "cond_gibbs() draws the variable, or sums it out with collapse = TRUE"),
    row("enumerate()", "yes", "yes", "cond_gibbs() draws the variable"),
    row("laplace()", "yes", "yes", paste("cond_ecm(): for a vector with a normal prior that normal, logit or probit rows read",
      "as a sum (a matrix product) or through an index; cond_gibbs() draws the variable")),
    row("variational()", "yes", "no", "cond_gibbs() draws the variable; for cond_ecm() write |> quadrature(); variational inference is in jaba.torch"),
    row("tie()", "no", "no", paste0("give the shared element one index in `data`, or ", other)),
    row("cut()", "no", "no", paste0("leave it out and use cond_plan(cm, cut = list(theta = \"lt\")) with cond_gibbs(), or ", other)),
    row("missing responses", "yes", "yes", "the rows are dropped, with a message"),
    row("missing covariates with a distribution", "yes", "no", "cond_gibbs() draws them; continuous univariate distributions only"),
    row("missing values elsewhere", "no", "no", "drop the rows, or give the variable a distribution")
  )
})

#' What the engines can compute
#'
#' [cond_model()] checks a model against this table before anything is
#' planned. A model with a part that is not in it stops there, with the names
#' of your variables and what to write or which package to use instead.
#'
#' @param what `"distributions"` for the distributions of the model language,
#'   `"modifiers"` for what can be added to a statement (`|> fix()`,
#'   `lower =`, missing values).
#' @return A data frame. For distributions: `name`; `gibbs_observed`,
#'   `ecm_observed` (as the distribution of data) and `gibbs_unknown`,
#'   `ecm_unknown` (as the distribution of a variable to estimate), each
#'   `"yes"` or `"no"`; and `note`, which says what to do otherwise. For
#'   modifiers: `name`, `gibbs`, `ecm` and `note`. `gibbs` is [cond_gibbs()],
#'   `ecm` is [cond_ecm()].
#' @eval support_sections()
#' @examples
#' cond_support()
#' subset(cond_support(), gibbs_unknown == "no")
#' cond_support("modifiers")
#' @export
cond_support <- function(what = c("distributions", "modifiers")) {
  what <- match.arg(what)
  if (what == "modifiers") return(support_modifiers)
  s <- support_table
  data.frame(name = s$name, gibbs_observed = s$observed, ecm_observed = s$observed, gibbs_unknown = s$unknown,
    ecm_unknown = s$unknown, note = s$note)
}

# 說明頁裡的表。man/cond_support.Rd 的這兩段要和這裡的輸出相同（tests/testthat/test-support.R 比對）
support_rd <- function(what) {
  tab <- cond_support(what)
  if (what == "distributions") tab <- data.frame(name = tab$name, data = tab$gibbs_observed, unknown = tab$gibbs_unknown, note = tab$note)
  head <- if (what == "distributions") c("Distribution", "Data", "Unknown", "Note") else c("Modifier", "Gibbs", "ECM", "Note")
  esc <- function(x) gsub("%", "\\\\%", gsub("`([^`]*)`", "\\\\code{\\1}", x))
  rows <- do.call(paste, c(lapply(tab, esc), sep = " \\tab "))
  c("\\tabular{llll}{", paste0("  ", paste(sprintf("\\strong{%s}", head), collapse = " \\tab "), " \\cr"),
    paste0("  ", rows, " \\cr"), "}")
}

support_sections <- function() {
  c("@section Distributions:", support_rd("distributions"), "",
    "Distributions registered with [cond_distribution()] can be used for data and for unknowns.",
    "@section Modifiers:", support_rd("modifiers"))
}

# ---- 模型敘述的檢查（翻譯之前，看得到使用者寫的名稱）---------------------------------------------

pipe_verbs <- c("fix", "tie", "ordered", "cut", "censor", "manifest", "quadrature", "laplace", "enumerate", "grid", "latent",
  "variational", "vi", "integrate")

# 一個敘述右邊拆成 list(call = 分配的呼叫, verbs = 修飾子的名稱)
peel_statement <- function(rhs) {
  verbs <- character()
  while (is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% pipe_verbs && length(rhs) >= 2) {
    verbs <- c(verbs, as.character(rhs[[1]]))
    rhs <- rhs[[2]]
  }
  list(call = rhs, verbs = verbs)
}

model_statements <- function(model) {
  e <- if (is.call(model)) model else model$expr
  if (!is.call(e)) return(list())
  walk <- function(e) {
    if (!is.call(e)) return(list())
    if (identical(e[[1]], as.name("{"))) return(unlist(lapply(as.list(e)[-1], walk), recursive = FALSE))
    if (identical(e[[1]], as.name("for"))) return(walk(e[[4]]))
    list(e)
  }
  walk(e)
}

# 模型裡標了某個修飾子的變數
marked_variables <- function(model, verbs) {
  marked <- Filter(\(s) length(s) == 3 && identical(s[[1]], as.name("~")) && any(peel_statement(s[[3]])$verbs %in% verbs), model_statements(model))
  unique(vapply(marked, \(s) all.vars(s[[2]])[1], ""))
}

# variational() 只有 jaba.torch 會算
no_variational <- function(cm) {
  if (length(cm$variational) == 0) return(invisible())
  stop(sprintf(paste0("jaba: `%s` is marked variational(), and jaba has no variational inference: use the package jaba.torch. ",
    "For cond_ecm() write |> quadrature() or |> laplace(); cond_gibbs() draws the variable"), cm$variational[1]), call. = FALSE)
}

check_support <- function(model, data) {
  stmts <- model_statements(model)
  known <- names(data)
  has_cut <- function(e) is.call(e) && (identical(e[[1]], as.name("cut")) || any(vapply(as.list(e)[-1], has_cut, logical(1))))
  refuse <- function(v, what, note) {
    stop(sprintf("jaba: `%s`: %s is not available in cond_gibbs() or cond_ecm(); %s. cond_support() lists what is", v, what, note),
      call. = FALSE)
  }
  mod_note <- function(name) support_modifiers$note[support_modifiers$name == name]
  for (s in stmts) {
    if (is.call(s) && is.name(s[[1]]) && as.character(s[[1]]) %in% c("mixture", "loglik")) {
      fn <- as.character(s[[1]])
      refuse(deparse1(s), sprintf("%s()", fn), support_table$note[support_table$name == fn])
    }
    if (length(s) != 3) next
    v <- deparse1(s[[2]])
    if (has_cut(s[[3]])) refuse(v, "cut()", mod_note("cut()"))
    if (!identical(s[[1]], as.name("~"))) next
    p <- peel_statement(s[[3]])
    if ("tie" %in% p$verbs) refuse(v, "tie()", mod_note("tie()"))
    if (!is.call(p$call) || !is.name(p$call[[1]])) next
    fn <- as.character(p$call[[1]])
    r <- match(fn, support_table$name)
    if (is.na(r)) next
    observed <- all(all.vars(s[[2]]) %in% known)
    ok <- if (observed) support_table$observed[r] else support_table$unknown[r]
    if (ok == "no") {
      both <- support_table$observed[r] == "no" && support_table$unknown[r] == "no"
      refuse(v, sprintf("%s()%s", fn, if (both) "" else if (observed) " for data" else " for an unknown"), support_table$note[r])
    }
    if ("censor" %in% p$verbs) {
      check_censor(v, fn, support_table$ir[r], names(p$call))
      na <- Filter(\(w) anyNA(data[[w]]), censor_bounds(s[[3]]))
      if (length(na) > 0) {
        stop(sprintf("jaba: `%s` has missing values, and censor() reads it for `%s`. For a row without a limit write Inf (upper) or -Inf (lower)",
          na[1], v), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

# ---- 設限資料 --------------------------------------------------------------------------------

# 可以設限的分配：累積機率在兩尾都有對數尺度的算法
censor_dists <- c("dnorm", "dlnorm", "dt", "dlogis", "dexp", "dgamma", "dinvgamma", "dweib", "dbeta")

# censor() 的上下限讀到的變數
censor_bounds <- function(e) {
  if (!is.call(e)) return(character())
  own <- if (identical(e[[1]], as.name("censor"))) unlist(lapply(as.list(e)[-1][names(e)[-1] %in% c("lower", "upper")], all.vars))
  unique(c(own, unlist(lapply(as.list(e)[-1], censor_bounds))))
}

# jaba.graph 不收有缺失值的設限反應，也不收缺失的索引，即使那一列的反應缺失、之後會拿掉。翻譯時先把這些列
# 填成同一個變數的其他值；join_censored() 與 drop_missing() 用的是原來的資料。別的敘述也讀的變數不填
fill_missing <- function(model, data) {
  stmts <- model_statements(model)
  for (k in seq_along(stmts)) {
    s <- stmts[[k]]
    if (length(s) != 3 || !identical(s[[1]], as.name("~")) || !is.name(s[[2]])) next
    v <- as.character(s[[2]])
    y <- data[[v]]
    na <- is.na(y)
    if (!any(na) || all(na)) next
    if (is.numeric(y) && "censor" %in% peel_statement(s[[3]])$verbs) data[[v]][na] <- y[!na][1]
    for (w in setdiff(all.vars(s[[3]]), c(v, unlist(lapply(stmts[-k], all.vars))))) {
      x <- data[[w]]
      gone <- is.na(x)
      if (length(x) == length(y) && any(gone) && !any(gone & !na)) data[[w]][gone] <- x[!gone][1]
    }
  }
  data
}

check_censor <- function(v, fn, ir, arg_names) {
  if (!ir %in% censor_dists || fn == "half_normal" || any(c("lower", "upper") %in% arg_names)) {
    stop(sprintf("jaba: `%s`: censor() is available for observed %s, without lower = or upper =; use jaba.torch or jaba.rtmb",
      v, paste(unique(support_table$name[support_table$ir %in% censor_dists & support_table$name != "half_normal"]), collapse = ", ")),
      call. = FALSE)
  }
}

# jaba.graph 把設限寫成兩個宣告：y（設限的值換成 NA）與 y_cens[i] ~ dinterval(y[i], y_limits[i, 1:2])。
# 這裡合成一個：y[i] ~ d_cens_dnorm(..., cens_lo = , cens_hi = )，y 是原來的資料。
# 在界上或界外的列，密度換成 P(Y <= lo) 或 P(Y >= hi)
join_censored <- function(code, data, ir_data) {
  stmts <- as.list(code)[-1]
  inner <- function(s) {
    while (is.call(s) && identical(s[[1]], as.name("for"))) s <- s[[4]]
    s
  }
  put_inner <- function(s, new) {
    if (is.call(s) && identical(s[[1]], as.name("for"))) {
      s[[4]] <- put_inner(s[[4]], new)
      return(s)
    }
    new
  }
  dists <- list()
  drop <- integer()
  for (k in seq_along(stmts)) {
    s <- inner(stmts[[k]])
    if (!identical(s[[1]], as.name("~")) || !identical(s[[3]][[1]], as.name("dinterval"))) next
    y <- s[[3]]$t
    v <- as.character(y[[2]])
    limits <- as.character(s[[3]]$c[[2]])
    j <- which(vapply(stmts, \(o) {
      o <- inner(o)
      identical(o[[1]], as.name("~")) && identical(o[[2]], y)
    }, logical(1)))
    if (length(j) != 1) stop(sprintf("jaba: `%s` with censor() must have one statement of its own", v), call. = FALSE)
    o <- inner(stmts[[j]])
    base <- as.character(o[[3]][[1]])
    if (!base %in% censor_dists) check_censor(v, base, base, character())
    o[[3]][[1]] <- as.name(paste0("d_cens_", base))
    at <- \(b) call("[", as.name(limits), y[[3]], b)
    o[[3]]$cens_lo <- at(1L)
    o[[3]]$cens_hi <- at(2L)
    stmts[[j]] <- put_inner(stmts[[j]], o)
    dists[[paste0("cens_", base)]] <- setdiff(names(as.list(o[[3]])), "")
    ir_data[[v]] <- data[[v]]
    ir_data[[as.character(s[[2]][[2]])]] <- NULL
    drop <- c(drop, k)
  }
  if (length(drop) > 0) code <- as.call(c(as.name("{"), stmts[-drop]))
  list(code = code, data = ir_data, dists = dists)
}

# 在 jaba.graph 認得這些名稱的情況下執行 expr
with_censored <- function(dists, expr) {
  if (length(dists) == 0) return(expr)
  sup <- lapply(dists, \(a) NULL)
  for (nm in names(dists)) sup[[nm]] <- dist_table[[sub("^cens_", "", nm)]]$support
  old <- options(jaba.graph.custom_dists = c(getOption("jaba.graph.custom_dists", list()), dists),
    jaba.graph.custom_dists_support = c(getOption("jaba.graph.custom_dists_support", list()), sup))
  on.exit(options(old))
  expr
}

censored_entry <- function(dist) {
  base <- dist_table[[sub("^d_cens_", "", dist)]]
  own <- \(a) a[setdiff(names(a), c("cens_lo", "cens_hi"))]
  list(
    logd = \(x, a) {
      p <- own(a)
      out <- base$logd(x, p)
      low <- x <= a$cens_lo
      high <- x >= a$cens_hi
      if (any(low)) out[low] <- base$cdf_log(pmax(a$cens_lo, base$support[1]), p, TRUE)[low]
      if (any(high)) out[high] <- base$cdf_log(pmin(a$cens_hi, base$support[2]), p, FALSE)[high]
      out
    },
    # 重抽的資料照同樣的界限記錄
    rand = \(n, a) pmin(pmax(base$rand(n, own(a)), a$cens_lo), a$cens_hi),
    support = base$support,
    center = \(a) base$center(own(a))
  )
}

# ---- 缺失值與索引（翻譯之後、編譯之前）----------------------------------------------------------

# 敘述的迴圈：list(vars, ranges, stmt)
unloop <- function(s) {
  vars <- character()
  ranges <- list()
  while (is.call(s) && identical(s[[1]], as.name("for"))) {
    vars <- c(vars, as.character(s[[2]]))
    ranges <- c(ranges, list(s[[3]]))
    s <- s[[4]]
    while (is.call(s) && identical(s[[1]], as.name("{")) && length(s) == 2) s <- s[[2]]
  }
  list(vars = vars, ranges = ranges, stmt = s)
}

# 迴圈變數在每一列的值（內層範圍可以依外層而定）。範圍算不出來時回傳 NULL
loop_values <- function(u, env) {
  cols <- list()
  n <- 1L
  for (j in seq_along(u$vars)) {
    vals <- tryCatch(if (any(all.vars(u$ranges[[j]]) %in% u$vars)) {
      lapply(seq_len(n), \(r) eval(u$ranges[[j]], lapply(cols, `[`, r), env))
    } else {
      eval(u$ranges[[j]], env)
    }, error = function(e) NULL)
    if (is.null(vals)) return(NULL)
    if (is.list(vals)) {
      cols <- lapply(cols, rep, times = lengths(vals))
      cols[[u$vars[j]]] <- unlist(vals)
    } else {
      cols <- lapply(cols, rep, each = length(vals))
      cols[[u$vars[j]]] <- rep(vals, times = n)
    }
    n <- length(cols[[u$vars[j]]])
  }
  cols
}

lhs_name <- function(e) as.character(if (is.name(e)) e else e[[2]])

# 有 NA 的資料：
# - 只當反應的（自己的敘述，沒有別的式子讀它）：缺的列從迴圈拿掉，之後的一切都和先刪掉那些列相同
# - 有自己的敘述、又被別的式子讀的（有分配的共變數）：缺的元素是未知數，Gibbs 抽它。回傳在 partial
# - 其他的：read_checks() 停下來
drop_missing <- function(code, ir_data) {
  has_na <- names(Filter(\(x) (is.numeric(x) || is.logical(x)) && anyNA(x), ir_data))
  stmts <- as.list(code)[-1]
  parts <- lapply(stmts, unloop)
  tilde <- vapply(parts, \(u) identical(u$stmt[[1]], as.name("~")), logical(1))
  target <- vapply(parts, \(u) lhs_name(u$stmt[[2]]), character(1))
  env <- list2env(ir_data, parent = jaba.graph::ir_fun_env())
  partial <- character()
  dropped <- list()
  for (v in intersect(has_na, target[tilde])) {
    at <- which(tilde & target == v)
    read <- any(vapply(parts, \(u) v %in% all.vars(u$stmt[[3]]) || v %in% unlist(lapply(u$ranges, all.vars)), logical(1)))
    if (read) {
      partial <- c(partial, v)
      next
    }
    total <- lost <- 0
    for (k in at) {
      u <- parts[[k]]
      lhs <- u$stmt[[2]]
      if (length(u$vars) == 0) {
        # 一個數、或整個向量
        x <- eval(lhs, env)
        total <- total + 1
        if (anyNA(x)) {
          if (!all(is.na(x))) stop_partly(v, 1, sum(is.na(x)), length(x))
          lost <- lost + 1
          stmts[k] <- list(NULL)
        }
        next
      }
      if (length(u$vars) > 1) {
        stop(sprintf("jaba: `%s` has missing values; give the data in long format (one row per value) and leave these rows out", v),
          call. = FALSE)
      }
      vals <- eval(u$ranges[[1]], env)
      n_na <- if (length(lhs) == 3 && identical(lhs[[3]], as.name(u$vars))) {
        rbind(as.numeric(is.na(ir_data[[v]][vals])), 1)
      } else {
        vapply(vals, \(i) {
          x <- eval(lhs, stats::setNames(list(i), u$vars), env)
          c(sum(is.na(x)), length(x))
        }, numeric(2))
      }
      part <- which(n_na[1, ] > 0 & n_na[1, ] < n_na[2, ])
      if (length(part) > 0) stop_partly(v, vals[part[1]], n_na[1, part[1]], n_na[2, part[1]])
      total <- total + length(vals)
      gone <- n_na[1, ] > 0
      if (!any(gone)) next
      lost <- lost + sum(gone)
      if (all(gone)) {
        stmts[k] <- list(NULL)
        next
      }
      nm <- make.unique(c(names(ir_data), all.names(code), paste0(v, "_rows")))
      nm <- nm[length(nm)]
      ir_data[[nm]] <- as.integer(vals[!gone])
      s <- stmts[[k]]
      s[[3]] <- as.name(nm)
      stmts[[k]] <- s
    }
    if (lost == total) stop(sprintf("jaba: all values of `%s` are missing", v), call. = FALSE)
    message(sprintf("jaba: `%s` has missing values: %d of %d rows are left out", v, lost, total))
    dropped[[v]] <- lost
  }
  stmts <- Filter(Negate(is.null), stmts)
  list(code = as.call(c(as.name("{"), stmts)), data = ir_data, partial = partial, dropped = dropped)
}

stop_partly <- function(v, row, n_na, n) {
  stop(sprintf(paste("jaba: row %d of `%s` has %d of its %d values missing. Leave the whole row out, or write one statement",
    "per value (long format)"), as.integer(row), v, as.integer(n_na), as.integer(n)), call. = FALSE)
}

# 式子裡每個 x[...] 在每一列讀到哪裡：索引要是 1..維度的整數，讀到的資料不能是 NA。
# partial：有自己的敘述的缺失變數（缺的元素是未知數，可以讀）
# fixed：fix() 固定了一部分的變數，自己的敘述只有自由的元素，維度照固定值的形狀
check_reads <- function(code, ir_data, partial = character(), fixed = list()) {
  parts <- lapply(as.list(code)[-1], unloop)
  env <- list2env(ir_data, parent = jaba.graph::ir_fun_env())
  grids <- lapply(parts, loop_values, env = env)
  target <- vapply(parts, \(u) lhs_name(u$stmt[[2]]), character(1))
  # 變數的維度：自己的敘述定義到的最大索引；資料照資料
  dims <- list()
  for (k in seq_along(parts)) {
    lhs <- parts[[k]]$stmt[[2]]
    v <- target[k]
    if (v %in% names(ir_data) || is.null(grids[[k]])) next
    top <- if (is.name(lhs)) 1L else vapply(as.list(lhs)[-(1:2)], \(a) {
      x <- tryCatch(max(eval(a, grids[[k]], env)), error = function(e) NA_real_, warning = function(w) NA_real_)
      as.numeric(x)
    }, numeric(1))
    dims[[v]] <- if (is.null(dims[[v]])) top else pmax(dims[[v]], top)
  }
  for (v in names(ir_data)) dims[[v]] <- dim(ir_data[[v]]) %||% length(ir_data[[v]])
  for (v in names(fixed)) dims[[v]] <- dim(fixed[[v]]) %||% length(fixed[[v]])
  unknown <- setdiff(target, names(ir_data))
  for (k in seq_along(parts)) {
    idx <- grids[[k]]
    if (is.null(idx)) next
    u <- parts[[k]]
    fail <- function(...) stop("jaba: ", sprintf(...), call. = FALSE)
    row_text <- function(r) if (length(u$vars) == 0) "" else sprintf(" (row %d of `%s`)", as.integer(r), target[k])
    static <- function(a) !any(all.vars(a) %in% c(unknown, partial))
    how <- function(v, in_index) {
      if (in_index) "Drop these rows" else sprintf("Drop these rows, or give `%s` a distribution with observed = TRUE", v)
    }
    walk <- function(e, in_index = FALSE) {
      if (is.name(e)) {
        v <- as.character(e)
        if (nzchar(v) && v %in% names(ir_data) && !v %in% partial && is.numeric(ir_data[[v]]) && anyNA(ir_data[[v]])) {
          fail("`%s` has missing values and the distribution of `%s` reads it. %s", v, target[k], how(v, in_index))
        }
        return(invisible())
      }
      if (!is.call(e)) return(invisible())
      if (!identical(e[[1]], as.name("[")) || !is.name(e[[2]])) {
        for (a in as.list(e)[-1]) if (!identical(a, quote(expr = ))) walk(a, in_index)
        return(invisible())
      }
      v <- as.character(e[[2]])
      args <- as.list(e)[-(1:2)]
      empty <- vapply(args, \(a) identical(a, quote(expr = )), logical(1))
      for (a in args[!empty]) walk(a, TRUE)
      size <- dims[[v]]
      if (is.null(size) || length(size) != length(args)) return(invisible())
      at <- vector("list", length(args))
      for (j in seq_along(args)) {
        a <- args[[j]]
        if (empty[j] || !static(a)) next
        # 範圍：看兩端
        ends <- if (is.call(a) && identical(a[[1]], as.name(":"))) as.list(a)[-1] else list(a)
        for (en in ends) {
          x <- tryCatch(eval(en, idx, env), error = function(err) NULL)
          if (!is.numeric(x)) next
          bad <- which(is.na(x))
          if (length(bad) > 0) fail("the index `%s` of `%s` is missing%s. Drop these rows", deparse1(en), v, row_text(bad[1]))
          bad <- which(x != round(x) | x < 1)
          if (length(bad) > 0) {
            fail("the index `%s` of `%s` is %s%s; indices are the whole numbers 1, 2, ...", deparse1(en), v, format(x[bad[1]]), row_text(bad[1]))
          }
          bad <- which(x > size[j])
          if (is.finite(size[j]) && length(bad) > 0) {
            fail("the index `%s` of `%s` is %s%s, but `%s` has %s%s", deparse1(en), v, format(x[bad[1]]), row_text(bad[1]), v,
              format(size[j]), if (length(size) == 1) " element(s)" else sprintf(" element(s) along dimension %d", j))
          }
          if (length(ends) == 1) at[[j]] <- x
        }
      }
      x <- ir_data[[v]]
      if (v %in% partial || is.null(x) || !is.numeric(x) || !anyNA(x)) return(invisible())
      # 資料有 NA：只有讀到的元素要緊
      got <- if (length(args) == 1 && !is.null(at[[1]])) {
        x[at[[1]]]
      } else if (length(args) > 1 && !any(vapply(at, is.null, logical(1)))) {
        x[do.call(cbind, at)]
      } else if (all(vapply(args[!empty], static, logical(1)))) {
        n <- max(1L, lengths(idx))
        vapply(seq_len(n), \(r) sum(eval(e, lapply(idx, `[`, r), env)), numeric(1))
      } else {
        NA_real_
      }
      bad <- which(is.na(got))
      if (length(bad) > 0) {
        fail("`%s` has missing values and the distribution of `%s` reads them%s. %s", v, target[k], row_text(bad[1]), how(v, in_index))
      }
    }
    walk(u$stmt[[3]])
  }
  invisible(TRUE)
}

# 有分配的共變數，部分元素缺失：缺的元素是未知數，觀測到的元素固定在資料上（和 fix() 相同的機制）。
# 只有單變量連續的分配可以；它要不要緊看規劃的區塊能不能固定元素
check_partial <- function(ir, partial) {
  for (v in partial) {
    ds <- Filter(\(d) d$type == "stoch" && d$target == v, ir$decls)
    dist <- unique(vapply(ds, `[[`, character(1), "dist"))
    if (length(ds) != 1 || !dist %in% c(censor_dists, "dald", "dunif", "dshash", names(as.list(custom_dists)))) {
      stop(sprintf(paste("jaba: `%s` has missing values that other statements read. cond_gibbs() can draw them only when `%s` has",
        "one continuous univariate distribution, such as normal(). Drop these rows"), v, v), call. = FALSE)
    }
  }
}

# 區塊能不能固定觀測到的元素：和 cond_plan() 對 fix() 的條件相同，但訊息說的是缺失的共變數
check_partial_block <- function(cm, v) {
  b <- tryCatch(plan_block(cm, v), error = function(e) NULL)
  ok <- !is.null(b) && b$update %in% c("mh", "curve", "normal", "lasso", "gamma", "invgamma", "beta") && length(b$mvn_children) == 0
  if (!ok) {
    stop(sprintf("jaba: `%s` has missing values, and cond_gibbs() cannot draw them in this model. Drop these rows", v), call. = FALSE)
  }
}

# ---- 編譯之後的檢查 --------------------------------------------------------------------------

# 表外的分配與用途（直接給 IR 的模型、strict = FALSE 的寫法也走這裡）
check_ir_support <- function(ir, est_vars) {
  for (d in ir$decls) {
    if (d$type != "stoch") next
    known <- d$dist %in% c(names(dist_table), "dcat", "dcatlogit", "dtppcm", "ddirch", "dmnorm", mat_dists, ordinal_dists) ||
      startsWith(d$dist, "d_cens_") || !is.null(custom_dists[[d$dist]])
    if (!known) {
      stop(sprintf("jaba: the distribution %s of `%s` is not available; cond_support() lists the distributions", dist_label(d$dist), d$target),
        call. = FALSE)
    }
    if (d$target %in% est_vars && d$dist %in% c("dbin", "dpois", "dnegbin", "dzipois", ordinal_dists)) {
      stop(sprintf("jaba: `%s` is an unknown with the distribution %s; %s", d$target, dist_label(d$dist),
        support_table$note[match(sub("dtppcm", "dpcm", d$dist), support_table$ir)]), call. = FALSE)
    }
  }
  series <- vapply(Filter(\(d) d$type == "stoch", ir$decls), `[[`, character(1), "target")
  twice <- intersect(series[duplicated(series)], est_vars)
  if (length(twice) > 0) {
    stop(sprintf("jaba: `%s` must be defined by exactly one declaration", twice[1]), call. = FALSE)
  }
  invisible(TRUE)
}

# 只有抽樣器可以算的部分：cond_ecm() 要停下來的理由
gibbs_only_reasons <- function(cm, partial) {
  out <- character()
  if (length(partial) > 0) {
    out <- c(out, sprintf("`%s` has missing values, and cond_ecm() does not integrate them out", partial))
  }
  for (d in cm$ir$decls) {
    if (d$type != "stoch" || !isTRUE(d$truncated)) next
    rhs <- as.list(d$rhs)
    if (any(c(all.vars(rhs$lower_), all.vars(rhs$upper_)) %in% cm$est_vars)) {
      out <- c(out, sprintf("the bound of `%s` depends on an unknown", d$target))
    }
  }
  # uniform() 的兩端是未知數：目標函數在參數上有跳躍，極大點在邊緣，或根本沒有上界
  for (d in cm$ir$decls) {
    if (d$type != "stoch" || d$dist != "dunif") next
    args <- jaba.graph::ir_dist_args(d)
    end <- intersect(c(all.vars(args$min), all.vars(args$max)), cm$est_vars)
    if (length(end) > 0) {
      out <- c(out, sprintf("the ends of the uniform() of `%s` depend on the unknown `%s`, so the objective jumps", d$target, end[1]))
    }
  }
  for (how in setdiff(names(cm$latent), c("quadrature", "sum", "laplace"))) {
    v <- cm$latent[[how]]
    if (is.character(v)) out <- c(out, sprintf("cond_ecm() cannot integrate `%s` with %s(); write |> quadrature()", v, how))
  }
  unique(out)
}

# 引擎開始之前問：這個模型它算得對嗎
check_engine <- function(cm, engine = c("gibbs", "ecm")) {
  engine <- match.arg(engine)
  if (!inherits(cm, "jaba_cond")) {
    stop(sprintf("jaba: the first argument must be a model with its data, from cond_model()%s",
      if (inherits(cm, "jaba_dsl")) sprintf(". Write cm <- cond_model(model, data), then cond_%s(cm)", engine) else ""), call. = FALSE)
  }
  if (engine == "ecm" && length(cm$gibbs_only) > 0) {
    stop(sprintf("jaba: %s. Use cond_gibbs()", cm$gibbs_only[1]), call. = FALSE)
  }
  invisible(TRUE)
}

# 第二個位置給了別的東西，例如 cond_ecm(cm, "ml")
check_plan <- function(plan, what) {
  if (is.list(plan)) return(invisible())
  stop(sprintf("jaba: the second argument of %s is the plan, from cond_plan(cm). Write the others with their names%s", what,
    if (is.character(plan) && length(plan) == 1) sprintf(", for example prior = \"%s\"", if (plan %in% c("ml", "map")) plan else "ml") else ""),
    call. = FALSE)
}

# 沒有任何資料列讀到的元素（N 或 J 比資料大）：只有先驗，結果是對的，但多半是打錯
note_unread <- function(ir, est_vars, fixed) {
  row_target <- vapply(ir$decls, `[[`, character(1), "target")[ir$row_decl]
  for (v in est_vars) {
    n <- prod(ir$vars[[v]]$dims)
    if (n < 2) next
    mine <- ir$reads$var == v & row_target[ir$reads$row] != v
    got <- unique(ir$reads$elem[mine])
    unread <- setdiff(which(!is.na(ir$def[[v]])), got)
    if (!is.null(fixed[[v]])) unread <- setdiff(unread, which(!is.na(fixed[[v]])))
    if (length(got) == 0 || length(unread) == 0) next
    message(sprintf("jaba: no row reads %d of the %d elements of `%s` (first: %d); they keep their prior. Is the size too large?",
      length(unread), as.integer(n), v, unread[1]))
  }
}

# ifelse() 每列只有一個條件，值卻是一段（b[1:2] * X[i, 1:2]）：和 R 一樣只取第一個元素，多半不是使用者要的
note_first_only <- function(cm) {
  for (k in which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch"), logical(1)))) {
    env <- eval_env(cm, cm$values)
    size <- \(e) tryCatch(length(eval(e, grid_row(cm, k, 1L), env)), error = function(e) 1L)
    walk <- function(e) {
      if (!is.call(e)) return(invisible())
      a <- call_args(e)
      if (call_name(e) == "ifelse" && length(a) == 3 && size(a[[1]]) == 1 && (size(a[[2]]) > 1 || size(a[[3]]) > 1)) {
        warning(sprintf(paste("jaba: `%s`: %s has one condition per row, so it gives only the first element, as in R.",
          "To switch a whole sum, put sum() inside: ifelse(condition, sum(...), 0)"), cm$ir$decls[[k]]$target, deparse1(e)), call. = FALSE)
      }
      for (x in a) walk(x)
    }
    for (e in decl_exprs(cm, k)) if ("ifelse" %in% all.names(e)) walk(e)
  }
}

# 沒有變異的反應（一題的對數時間全部相同）：殘差的標準差趨近 0 時密度沒有上界，沒有最大值也沒有後驗。
# 條件：標準差是一個要估的變數、先驗在 0 附近不趨近 0，而且平均可以整組平移到那個值
check_variation <- function(cm) {
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    fam <- cm$families[[k]]
    if (d$type != "stoch" || d$target %in% cm$est_vars || fam$type != "gauss") next
    v <- intersect(all.vars(fam$scale), cm$est_vars)
    if (length(v) != 1) next
    pk <- which(vapply(cm$ir$decls, \(p) p$type == "stoch" && p$target == v, logical(1)))
    prior <- cm$ir$decls[[pk[1]]]
    if (length(pk) != 1 || prior$dist %in% c("dlnorm", "dinvgamma", "dpc_prec", mat_dists)) next
    y <- decl_target(cm, k, cm$values)
    s <- tryCatch(eval_decl(cm, k, fam$scale, distinct_values(cm, v)), error = function(e) NULL)
    if (is.null(s) || anyNA(y)) next
    same <- vapply(split(y, s), \(x) length(x) > 1 && min(x) == max(x), logical(1))
    if (!any(same)) next
    rows <- split(seq_along(y), s)[[which(same)[1]]]
    if (!is.null(cm$fixed[[v]]) && !anyNA(cm$fixed[[v]])) next
    if (prior$truncated && isTRUE(min(decl_bounds(cm, pk, cm$values)$lower) > 0)) next
    eta <- eval_decl(cm, k, fam$eta, cm$values)[rows]
    shifts <- vapply(intersect(all.vars(fam$eta), cm$est_vars), \(w) {
      up <- cm$values
      up[[w]][] <- up[[w]] + 1
      diff <- tryCatch(eval_decl(cm, k, fam$eta, up)[rows] - eta, error = function(e) NA)
      !anyNA(diff) && abs(diff[1]) > 1e-8 && max(abs(diff - diff[1])) < 1e-8
    }, logical(1))
    if (!any(shifts)) next
    stop(sprintf(paste("jaba: `%s` has the same value (%s) in all %d rows that share one element of `%s`, so `%s` goes to 0",
      "and the density has no upper limit. Remove these rows, or give `%s` a prior that keeps it away from 0, such as lognormal()"),
      d$target, format(y[rows[1]]), length(rows), v, v, v), call. = FALSE)
  }
}

# 變數 v 的每個元素換成不同的值（分組用）
distinct_values <- function(cm, v) {
  values <- cm$values
  values[[v]][] <- seq_along(values[[v]]) + 0.5
  values
}
