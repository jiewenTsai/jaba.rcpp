# 把模型寫成式子：Unicode（主控台）或 LaTeX（論文）。讀的是 jaba_model() 的程式碼，擬合之前就能用。
#
# 下標：索引同一個變數、同一軸的向量是同一個下標。a[item]、b[item]、lambda[item_t] 都是 i，
# theta[person] 是 j，y 的一列由這一句讀到的索引決定，所以是 y_ij。

#' Write a model as equations
#'
#' Writes every statement of a model as an equation, as text for the console or
#' as LaTeX for a paper. It reads the model code, so it works before a fit, and it
#' covers your own models as well as those of [rt_model()].
#'
#' Persons get the index j and items the index i. Another index gets the first
#' free letter of its name. The last lines say what each index is. Normal
#' distributions are written with the variance. A half-t prior on a variance is
#' written for its square root. A distribution without a notation of its own is
#' written as `name(argument, argument)`.
#'
#' @param x A model from [jaba.graph::jaba_model()] or [rt_model()], a compiled model
#'   from [cond_model()], or a fit.
#' @param format `"unicode"` or `"latex"`. LaTeX gives an `aligned` block, to be put
#'   in display math; it needs the amsmath package.
#' @param priors `FALSE` leaves out the priors.
#' @param data The data, when `x` is not compiled yet. They only serve to tell
#'   constants from vectors and to name the items.
#' @return A character vector of class `jaba_cond_equations`, one element per line.
#'   In a knitr document it prints as an equation.
#' @examples
#' cond_equations(rt_model("cross"))
#' cond_equations(rt_model("latent", cov = "x1", quantile = 0.25), format = "latex")
#' # writeLines(cond_equations(fit, "latex"), "model.tex")
#' @export
cond_equations <- function(x, format = c("unicode", "latex"), priors = TRUE, data = NULL) {
  format <- match.arg(format)
  cm <- if (inherits(x, "jaba_cond")) x else if (is.list(x) && inherits(x$cm, "jaba_cond")) x$cm
  model <- if (inherits(x, "jaba_dsl")) x else cm$source$model
  if (is.null(model)) stop("jaba: cond_equations() needs a model, a compiled model or a fit", call. = FALSE)
  if (is.null(data)) data <- cm$source$data
  eq <- eq_context(model, data, attr(data, "coords") %||% cm$source$coords, cm$labels, eq_format(format))
  eq$held <- cm$held
  sections <- list(Model = list(), "Latent variables" = list(), Priors = list())
  for (s in eq$statements) {
    part <- if (s$observed || !s$random) "Model" else if (s$latent) "Latent variables" else "Priors"
    sections[[part]] <- c(sections[[part]], eq_statement(s, eq))
  }
  if (!isTRUE(priors)) sections$Priors <- NULL
  derived <- attr(model, "derived")
  sections$Derived <- lapply(names(derived), \(n) eq_line(eq$F$name(n), "=", eq_text(derived[[n]], eq, "")))
  sections$Indices <- eq_legend(eq)
  sections <- Filter(\(s) length(s) > 0, sections)
  structure(if (format == "latex") eq_latex(sections) else eq_unicode(sections), class = "jaba_cond_equations", format = format)
}

#' @rdname cond_equations
#' @param ... Not used.
#' @export
print.jaba_cond_equations <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}

# ---- 排版 --------------------------------------------------------------------------

eq_line <- function(lhs, rel, rhs, note = "") list(lhs = lhs, rel = rel, rhs = rhs, note = note)

eq_unicode <- function(sections) {
  out <- character()
  for (title in names(sections)) {
    lines <- sections[[title]]
    width <- max(nchar(vapply(lines, `[[`, "", "lhs"), "width"))
    out <- c(out, if (length(out) > 0) "", paste0(title, ":"), vapply(lines, \(l) {
      sub("\\s+$", "", sprintf("  %s%s %s %s%s", strrep(" ", width - nchar(l$lhs, "width")), l$lhs, l$rel, l$rhs,
        if (nzchar(l$note)) paste0("    ", l$note) else ""))
    }, ""))
  }
  out
}

eq_latex <- function(sections) {
  body <- unlist(lapply(names(sections), \(title) c(sprintf("  & \\text{%s:} \\\\", title), vapply(sections[[title]], \(l) {
    sprintf("  %s &%s %s%s \\\\", l$lhs, l$rel, l$rhs, if (nzchar(l$note)) sprintf(" \\quad \\text{%s}", tex_escape(l$note)) else "")
  }, ""))))
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  c("\\begin{aligned}", body, "\\end{aligned}")
}

# LaTeX 的特殊字元。反斜線先換成記號，免得後面又被跳脫一次
tex_escape <- function(x) {
  x <- gsub("\\", "\001", x, fixed = TRUE)
  x <- gsub("([&%#$_{}])", "\\\\\\1", x)
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  gsub("\001", "\\textbackslash{}", x, fixed = TRUE)
}

eq_greek <- c(alpha = "\u03b1", beta = "\u03b2", gamma = "\u03b3", delta = "\u03b4", epsilon = "\u03b5", zeta = "\u03b6",
  eta = "\u03b7", theta = "\u03b8", iota = "\u03b9", kappa = "\u03ba", lambda = "\u03bb", mu = "\u03bc", nu = "\u03bd", xi = "\u03be",
  pi = "\u03c0", rho = "\u03c1", sigma = "\u03c3", tau = "\u03c4", upsilon = "\u03c5", phi = "\u03c6", chi = "\u03c7", psi = "\u03c8",
  omega = "\u03c9", Gamma = "\u0393", Delta = "\u0394", Theta = "\u0398", Lambda = "\u039b", Xi = "\u039e", Pi = "\u03a0",
  Sigma = "\u03a3", Phi = "\u03a6", Psi = "\u03a8", Omega = "\u03a9")

eq_subscripts <- c(a = "\u2090", e = "\u2091", h = "\u2095", i = "\u1d62", j = "\u2c7c", k = "\u2096", l = "\u2097", m = "\u2098",
  n = "\u2099", o = "\u2092", p = "\u209a", r = "\u1d63", s = "\u209b", t = "\u209c", u = "\u1d64", v = "\u1d65", x = "\u2093",
  "0" = "\u2080", "1" = "\u2081", "2" = "\u2082", "3" = "\u2083", "4" = "\u2084", "5" = "\u2085", "6" = "\u2086", "7" = "\u2087",
  "8" = "\u2088", "9" = "\u2089", "-" = "\u208b", "+" = "\u208a", "," = ",")

eq_format <- function(format) {
  u <- format == "unicode"
  # 一段名稱：希臘字母換成符號，一個字母照寫，其他是直立的字
  piece <- function(s) {
    if (s %in% names(eq_greek)) return(if (u) eq_greek[[s]] else paste0("\\", s))
    if (u || grepl("^[A-Za-z0-9]$", s)) s else sprintf("\\mathrm{%s}", tex_escape(s))
  }
  # sigma2 是變異數，寫成平方；beta1、b2 的數字是下標；beta_theta_x1 的其餘部分是下標。
  # 回傳符號、下標與是不是平方
  split_name <- function(n) {
    if (n %in% c("sigma2", "tau2", "omega2", "psi2", "phi2")) return(list(base = piece(sub("2$", "", n)), sub = character(), square = TRUE))
    parts <- strsplit(n, "[_.]")[[1]]
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0) return(list(base = piece(n), sub = character(), square = FALSE))
    head <- regmatches(parts[1], regexec("^([A-Za-z]+?)([0-9]+)$", parts[1], perl = TRUE))[[1]]
    numbered <- length(head) == 3 && (nchar(head[2]) == 1 || head[2] %in% names(eq_greek))
    list(base = piece(if (numbered) head[2] else parts[1]), sub = c(if (numbered) head[3], parts[-1]), square = FALSE)
  }
  sup2 <- if (u) "\u00b2" else "^{2}"
  symbol <- function(n, index = "", root = FALSE) {
    s <- split_name(n)
    own <- vapply(s$sub, piece, "")
    text <- if (u) {
      digits <- grepl("^[0-9]+$", s$sub)
      one <- length(own) == 1 && digits[1]
      paste0(s$base, if (one) eq_sub_text(own) else if (length(own) > 0) paste0("_", paste(own, collapse = "_")),
        if (nzchar(index)) eq_sub_text(index))
    } else {
      all <- c(own, if (nzchar(index)) index)
      paste0(s$base, if (length(all) > 0) sprintf("_{%s}", paste(all, collapse = ",")))
    }
    if (s$square && !root) paste0(text, sup2) else text
  }
  list(u = u, symbol = symbol, name = \(n) symbol(n), piece = piece, squared = \(n) split_name(n)$square,
    minus = if (u) "\u2212" else "-", dot = if (u) "\u00b7" else " \\, ", sim = if (u) "\u223c" else "\\sim",
    prop = if (u) "\u221d" else "\\propto", le = if (u) "\u2264" else "\\le", sup2 = sup2,
    root = \(x, simple) if (!u) sprintf("\\sqrt{%s}", x) else if (simple) paste0("\u221a", x) else sprintf("\u221a(%s)", x),
    paren = \(x) if (u) sprintf("(%s)", x) else sprintf("\\left(%s\\right)", x),
    fun = \(f, x) if (u) sprintf("%s(%s)", f, x) else sprintf("%s\\left(%s\\right)", if (f %in% c("log", "exp")) paste0("\\", f) else sprintf("\\operatorname{%s}", tex_escape(f)), x),
    dist = \(f, x) sprintf("%s(%s)", if (u) f else if (startsWith(f, "\\")) f else sprintf("\\operatorname{%s}", tex_escape(f)), x),
    code = \(x) if (u) x else sprintf("\\texttt{%s}", tex_escape(x)))
}

# 下標：每個字元都有 Unicode 下標時用它，否則寫 [..]
eq_sub_text <- function(s) {
  ch <- strsplit(s, "")[[1]]
  if (all(ch %in% names(eq_subscripts))) paste(eq_subscripts[ch], collapse = "") else paste0("[", s, "]")
}

# ---- 讀模型 -------------------------------------------------------------------------

latent_verbs <- c("quadrature", "grid", "laplace", "enumerate", "latent", "variational", "vi", "integrate")

eq_context <- function(model, data, coords, labels, F) {
  st <- lapply(Filter(\(s) is.call(s) && length(s) == 3, model_statements(model)), \(s) {
    random <- identical(s[[1]], as.name("~"))
    p <- if (random) peel_statement(s[[3]]) else list(call = s[[3]], verbs = character())
    target <- if (is.name(s[[2]])) as.character(s[[2]]) else if (is.call(s[[2]]) && identical(s[[2]][[1]], as.name("["))) as.character(s[[2]][[2]]) else deparse1(s[[2]])
    list(target = target, lhs = s[[2]], random = random, call = p$call, verbs = p$verbs, dim = if (is.call(p$call)) p$call$dim,
      observed = random && ((is.call(p$call) && isTRUE(p$call$observed)) || "manifest" %in% p$verbs), latent = any(p$verbs %in% latent_verbs))
  })
  names(st) <- vapply(st, `[[`, "", "target")
  # 每一軸一個鍵；同一軸的鍵併成一組（union-find）
  root <- new.env(parent = emptyenv())
  find <- function(k) {
    while (!identical(p <- root[[k]] %||% k, k)) k <- p
    k
  }
  join <- function(a, b) {
    a <- find(a)
    b <- find(b)
    if (a != b) assign(b, a, root)
  }
  axis <- axis_key
  dims_of <- function(s) {
    d <- s$dim
    if (is.null(d)) return(list())
    if (is.call(d) && identical(d[[1]], as.name("c"))) as.list(d)[-1] else if (is.character(d)) as.list(d) else list(d)
  }
  n_dims <- lapply(st, \(s) max(length(dims_of(s)), if (is.call(s$lhs) && identical(s$lhs[[1]], as.name("["))) length(s$lhs) - 2L else 0L))
  for (s in st) {
    d <- dims_of(s)
    for (k in seq_along(d)) if (is.name(d[[k]]) || is.character(d[[k]])) join(axis(s$target, k), paste("size", as.character(d[[k]])))
  }
  index_names <- character()
  walk <- function(e) {
    if (!is.call(e)) return()
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
      for (k in seq_along(e)[-(1:2)]) if (is.name(e[[k]]) && !is_empty_arg(e, k)) {
        join(axis(as.character(e[[2]]), k - 2L), paste("index", as.character(e[[k]])))
        index_names <<- union(index_names, as.character(e[[k]]))
      }
    }
    # sum(L[item, ] * F[person, ])：空的索引一起走，是同一個下標
    if (identical(e[[1]], as.name("sum"))) for (k in slice_axes(e)[-1]) join(slice_axes(e)[1], k)
    for (p in call_parts(e)) walk(p)
  }
  for (s in st) {
    walk(s$lhs)
    walk(s$call)
  }
  eq <- list(statements = st, n_dims = n_dims, data = data, coords = coords, labels = labels, F = F, find = find, axis = axis,
    index_names = index_names, letters = new.env(parent = emptyenv()), all_names = unique(unlist(lapply(st, \(s) c(s$target, all.vars(s$call))))))
  # 類別反應的 k：切點、步驟、機率裡空的那個索引
  for (s in st) {
    if (!s$random || !is.call(s$call) || !as.character(s$call[[1]])[1] %in% c("ordered_logistic", "ordered_probit", "partial_credit", "categorical")) next
    a <- eq_args(s$call, as.character(s$call[[1]]))
    k <- unlist(lapply(a[intersect(names(a), c("cutpoints", "steps", "disc", "p", "logit"))], \(e) slice_axes(eq_cut(e))))
    for (j in k[-1]) join(k[1], j)
    assign(if (length(k) > 0) find(k[1]) else "category", "k", eq$letters)
  }
  eq$rows <- lapply(st, eq_rows, eq = eq)
  eq
}

axis_key <- function(v, k) sprintf("axis %s %d", v, k)

# 式子裡空的索引是哪些變數的哪一軸
slice_axes <- function(e) {
  if (!is.call(e)) return(character())
  own <- if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    empty <- which(vapply(seq_along(e), \(k) k > 2 && is_empty_arg(e, k), TRUE))
    axis_key(as.character(e[[2]]), empty - 2L)
  }
  c(own, unlist(lapply(call_parts(e), slice_axes)))
}

# 一個軸的下標字母。人是 j，題目是 i，其他取名稱裡第一個還沒用的字母
eq_letter <- function(eq, key) {
  key <- eq$find(key)
  if (!is.null(eq$letters[[key]])) return(eq$letters[[key]])
  used <- unlist(as.list(eq$letters))
  own <- Filter(\(n) identical(eq$find(paste("index", n)), key), eq$index_names)
  size <- Filter(\(n) identical(eq$find(paste("size", n)), key), unique(unlist(lapply(eq$statements, \(s) if (!is.null(s$dim)) c(all.vars(s$dim), if (is.character(s$dim)) s$dim)))))
  words <- c(own, size)
  want <- if (any(grepl("^(person|subject|student|examinee|pupil|id$)", tolower(words)))) "j" else if (any(grepl("^(item|task|question)", tolower(words)))) "i"
  if (startsWith(key, "rows ")) want <- "i"
  spare <- unique(c(want, if (length(own) == 0 && "N" %in% size) "j", if (length(own) == 0 && "J" %in% size) "i",
    strsplit(gsub("[^a-z]", "", tolower(paste(own, collapse = ""))), "")[[1]], "k", "l", "m", "n", "r", "s", "t", "u", "v", "h", "p"))
  free <- spare[!spare %in% c(used, setdiff(eq$all_names, eq$index_names)) & spare %in% names(eq_subscripts)]
  assign(key, c(free, setdiff(letters, used))[1], eq$letters)
  eq$letters[[key]]
}

# 一句的下標：有 dim 的是每一軸的字母，有資料的是這一句讀到的索引的字母
eq_rows <- function(s, eq) {
  if (is.call(s$lhs) && identical(s$lhs[[1]], as.name("["))) return(paste(eq_indices(s$lhs, eq), collapse = ""))
  n <- eq$n_dims[[s$target]]
  if (n > 0) return(paste(vapply(seq_len(n), \(k) eq_letter(eq, eq$axis(s$target, k)), ""), collapse = ""))
  if (!s$random || s$observed) {
    used <- eq_index_letters(s$call, eq)
    if (length(used) > 0) return(paste(sort(used), collapse = ""))
    if (s$observed) return(eq_letter(eq, paste("rows", s$target)))
  }
  ""
}

eq_index_letters <- function(e, eq) {
  if (!is.call(e)) return(character())
  own <- character()
  if (identical(e[[1]], as.name("["))) {
    for (p in call_parts(e)[-1]) {
      if (is.name(p)) own <- c(own, eq_letter(eq, paste("index", as.character(p)))) else if (is.call(p)) own <- c(own, eq_index_letters(p, eq))
    }
    return(unique(own))
  }
  unique(c(own, unlist(lapply(call_parts(e), eq_index_letters, eq = eq))))
}

# 第 k 個參數是空的（x[i, ] 的第二個索引）；call_parts() 是不空的那些參數
is_empty_arg <- function(e, k) identical(e[[k]], quote(expr = ))
call_parts <- function(e) as.list(e)[vapply(seq_along(e), \(k) k > 1 && !is_empty_arg(e, k), TRUE)]

# 一個 [ 呼叫的所有索引。空的是那一軸的字母
eq_indices <- function(e, eq) {
  vapply(seq_along(e)[-(1:2)], \(k) {
    if (is_empty_arg(e, k)) eq_letter(eq, axis_key(as.character(e[[2]]), k - 2L)) else eq_index(e[[k]], eq)
  }, "")
}

# 索引的寫法：item 是 i，testlet[item] 是 testlet(i)，數字照寫
eq_index <- function(p, eq) {
  if (is.numeric(p)) return(format(p))
  if (is.name(p)) return(eq_letter(eq, paste("index", as.character(p))))
  if (identical(p[[1]], as.name("[")) && is.name(p[[2]])) {
    inner <- paste(eq_indices(p, eq), collapse = ",")
    return(sprintf("%s(%s)", if (eq$F$u) as.character(p[[2]]) else eq$F$piece(as.character(p[[2]])), inner))
  }
  if (eq$F$u) deparse1(p) else eq$F$code(deparse1(p))
}

# ---- 式子 --------------------------------------------------------------------------

# 結合強度：1 加減、2 乘除、3 次方、4 原子
eq_text <- function(e, eq, row, level = 0) {
  F <- eq$F
  go <- \(x, l = 0) eq_text(x, eq, row, l)
  wrap <- \(text, own) if (own < level) F$paren(text) else text
  if (is.numeric(e) || is.logical(e)) {
    text <- eq_number(e, F)
    return(if (is.numeric(e) && e < 0) wrap(text, 1) else text)
  }
  if (is.character(e)) return(F$code(e))
  if (is.name(e)) return(F$symbol(as.character(e), eq_own_row(as.character(e), eq, row)))
  if (!is.call(e)) return(F$code(deparse1(e)))
  f <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
  if (f == "(") return(go(e[[2]], level))
  if (f == "[" && is.name(e[[2]])) {
    index <- eq_indices(e, eq)
    return(F$symbol(as.character(e[[2]]), paste(index, collapse = if (all(grepl("^[a-z]$", index))) "" else ",")))
  }
  if (f %in% c("+", "-") && length(e) == 3) return(wrap(paste(go(e[[2]], 1), if (f == "+") "+" else F$minus, go(e[[3]], if (f == "-") 2 else 1)), 1))
  if (f == "-" && length(e) == 2) return(wrap(paste0(F$minus, go(e[[2]], 2)), 1))
  if (f == "*") {
    left <- go(e[[2]], 2)
    right <- go(e[[3]], 2)
    # a(theta - b)：右邊是括號時不寫乘號
    joined <- grepl(if (F$u) "^\\(" else "^\\\\left\\(", right) || (F$u && grepl("^\u221a", right))
    return(wrap(paste0(left, if (joined) (if (F$u) " " else " ") else F$dot, right), 2))
  }
  if (f == "/") {
    if (!F$u) return(sprintf("\\frac{%s}{%s}", go(e[[2]]), go(e[[3]])))
    return(wrap(paste(go(e[[2]], 2), "/", go(e[[3]], 3)), 2))
  }
  if (f == "^") {
    base <- go(e[[2]], 4)
    # sigma2^2 之類已經有上標的底數要加括號
    if (is.name(e[[2]]) && F$squared(as.character(e[[2]]))) base <- F$paren(base)
    power <- if (identical(as.numeric(tryCatch(eval(e[[3]], baseenv()), error = \(x) NA)), 2)) F$sup2 else if (F$u) paste0("^", go(e[[3]], 4)) else sprintf("^{%s}", go(e[[3]]))
    return(wrap(paste0(base, power), 3))
  }
  if (f == "%*%") return(wrap(paste0(go(e[[2]], 2), F$dot, eq_text(e[[3]], eq, "", 2)), 2))
  if (f == "sqrt") return(F$root(go(e[[2]]), is.name(e[[2]]) || (is.call(e[[2]]) && identical(e[[2]][[1]], as.name("[")))))
  if (f == "sum") {
    over <- unique(vapply(slice_axes(e), \(k) eq_letter(eq, k), ""))
    return(if (F$u) sprintf("\u03a3%s(%s)", if (length(over) > 0) eq_sub_text(paste(over, collapse = "")) else "", go(e[[2]])) else
      sprintf("\\sum%s\\left(%s\\right)", if (length(over) > 0) sprintf("_{%s}", paste(over, collapse = ",")) else "", go(e[[2]])))
  }
  if (nzchar(f)) return(F$fun(f, paste(vapply(as.list(e)[-1], go, ""), collapse = ", ")))
  F$code(deparse1(e))
}

# 沒有寫索引的名稱在這一列的下標：純量沒有，向量用這一句的下標
eq_own_row <- function(v, eq, row) {
  if (!nzchar(row)) return("")
  s <- eq$statements[[v]]
  if (!is.null(s)) return(if (eq$n_dims[[v]] > 0 || s$observed || !s$random) (if (nzchar(eq$rows[[v]] %||% "")) eq$rows[[v]] else "") else "")
  x <- eq$data[[v]]
  if (!is.null(x)) return(if (length(x) > 1) row else "")
  sizes <- unlist(lapply(eq$statements, \(s) if (!is.null(s$dim)) all.vars(s$dim)))
  if (v %in% c(sizes, "lt_mean", "lt_sd") || length(eq$data) > 0) "" else row
}

eq_number <- function(x, F) {
  if (is.logical(x)) return(F$code(as.character(x)))
  if (is.infinite(x)) return(paste0(if (x < 0) F$minus, if (F$u) "\u221e" else "\\infty"))
  text <- format(signif(abs(x), 6), trim = TRUE, drop0trailing = TRUE, digits = 6)
  paste0(if (x < 0) F$minus, text)
}

# 標準差的平方：sqrt(v) 是 v，1 是 1，3 是 3²
eq_variance <- function(e, eq, row) {
  F <- eq$F
  while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
  if (is.call(e) && identical(e[[1]], as.name("sqrt"))) return(eq_text(e[[2]], eq, row))
  if (is.numeric(e)) return(if (e == 1) "1" else if (e == 0) "0" else paste0(eq_number(e, F), F$sup2))
  if (is.name(e) || (is.call(e) && identical(e[[1]], as.name("[")))) {
    text <- eq_text(e, eq, row)
    name <- as.character(if (is.name(e)) e else e[[2]])
    return(paste0(if (F$squared(name)) F$paren(text) else text, F$sup2))
  }
  paste0(F$paren(eq_text(e, eq, row)), F$sup2)
}

eq_notes <- c(quadrature = "integrated out", grid = "integrated out", laplace = "integrated out", integrate = "integrated out",
  variational = "integrated out", vi = "integrated out", latent = "", enumerate = "summed out", fix = "some elements fixed",
  ordered = "increasing", censor = "censored", tie = "some elements equal", cut = "no feedback")

# 有資料時知道固定了幾個、算不算先驗的資料
eq_fixed_note <- function(h) {
  if (is.null(h)) return(eq_notes[["fix"]])
  all <- !anyNA(h$values)
  if (h$as_data) return(if (all) "fixed, as data for its prior" else "some elements fixed, as data for the prior")
  if (all) "fixed, so the prior is not used" else eq_notes[["fix"]]
}

# 一句變成一行
eq_statement <- function(s, eq) {
  F <- eq$F
  row <- eq$rows[[s$target]] %||% ""
  lhs <- F$symbol(s$target, row)
  note <- eq_notes[s$verbs]
  note[s$verbs == "fix"] <- eq_fixed_note(eq$held[[s$target]])
  note <- unique(note)
  note <- paste(note[!is.na(note) & nzchar(note)], collapse = ", ")
  line <- function(rhs, rel = F$sim, left = lhs, extra = NULL) list(eq_line(left, rel, rhs, paste(c(extra, if (nzchar(note)) note), collapse = ", ")))
  if (!s$random) return(line(eq_text(s$call, eq, row), "="))
  if (!is.call(s$call)) return(line(F$code(deparse1(s$call))))
  d <- as.character(s$call[[1]])
  a <- eq_args(s$call, d)
  t <- \(x, level = 0) eq_text(x, eq, row, level)
  has <- \(n) !is.null(a[[n]])
  all_args <- \(...) paste(c(...), collapse = ", ")
  N <- if (F$u) "N" else "\\mathcal{N}"
  plus <- if (F$u) "\u207a" else "^{+}"
  low <- s$call$lower
  up <- s$call$upper
  positive <- identical(low, 0) && is.null(up)
  bounds <- if ((is.null(low) && is.null(up)) || positive) "" else sprintf(if (F$u) " T(%s, %s)" else " \\, T(%s, %s)", if (is.null(low)) paste0(F$minus, if (F$u) "\u221e" else "\\infty") else t(low),
    if (is.null(up)) (if (F$u) "\u221e" else "\\infty") else t(up))
  # 其他分配取正數的部分時，用文字說
  other_note <- if (positive) "positive"
  prob <- \(rel) if (F$u) sprintf("P(%s %s)", lhs, rel) else sprintf("P(%s %s)", lhs, rel)
  link <- \(f, p) if (f == "logit") (if (F$u) paste("logit", p) else paste("\\operatorname{logit}", p)) else if (f == "probit") (if (F$u) sprintf("\u03a6\u207b\u00b9(%s)", p) else sprintf("\\Phi^{-1}(%s)", p))
  inverse <- function() {
    if (has("logit")) return(F$fun("inv_logit", t(a$logit)))
    if (has("probit")) return(if (F$u) sprintf("\u03a6(%s)", t(a$probit)) else sprintf("\\Phi\\left(%s\\right)", t(a$probit)))
    t(a$p)
  }
  rate <- \() if (has("log")) F$fun("exp", t(a$log)) else t(a$mu)
  root_of <- function() if (F$squared(s$target)) F$symbol(s$target, row, root = TRUE) else F$root(lhs, TRUE)
  known <- switch(d,
    normal = line(paste0(N, if (positive) plus, sprintf("(%s, %s)", t(a$mu), eq_variance(a$sigma, eq, row)), bounds)),
    half_normal = line(sprintf("%s%s(0, %s)", N, plus, eq_variance(a$sigma, eq, row))),
    lognormal = line(paste0(F$dist("LogNormal", all_args(t(a$mu), eq_variance(a$sigma, eq, row))), bounds), extra = other_note),
    student_t = line(paste0(if (F$u) sprintf("t[%s]", t(a$nu)) else sprintf("t_{%s}", t(a$nu)), sprintf("(%s, %s)", t(a$mu), eq_variance(a$sigma, eq, row)), bounds), extra = other_note),
    half_t = line(F$dist("half-t", all_args(t(a$df), t(a$scale)))),
    half_t_var = line(F$dist("half-t", all_args(t(a$df), t(a$scale))), left = root_of()),
    flat = , half_flat = line("1", F$prop, left = sprintf("p(%s)", lhs), extra = if (d == "half_flat") "positive"),
    bernoulli = if (has("logit")) line(t(a$logit), "=", link("logit", prob("= 1"))) else if (has("probit")) line(t(a$probit), "=", link("probit", prob("= 1"))) else line(t(a$p), "=", prob("= 1")),
    binomial = line(F$dist("Binomial", all_args(t(a$n), inverse()))),
    poisson = line(F$dist("Poisson", rate())),
    negative_binomial = line(F$dist("NegBin", all_args(rate(), t(a$phi))), extra = "mean and size"),
    zero_inflated_poisson = line(F$dist("ZIP", all_args(rate(), t(a$zi))), extra = "mean and share of extra zeros"),
    exponential = line(paste0(F$dist("Exponential", t(a$lam)), bounds), extra = "rate"),
    gamma = line(paste0(F$dist("Gamma", all_args(t(a$alpha), t(a$beta))), bounds), extra = "shape and rate"),
    inv_gamma = line(F$dist("IG", all_args(t(a$alpha), t(a$beta))), extra = "shape and scale"),
    beta = line(paste0(F$dist("Beta", all_args(t(a$alpha), t(a$beta))), bounds)),
    beta_proportion = line(F$dist("Beta", all_args(t(call("*", a$mu, a$phi)), t(call("*", call("-", 1, a$mu), a$phi))))),
    uniform = line(F$dist("Uniform", all_args(t(a$lower), t(a$upper)))),
    weibull = line(F$dist("Weibull", all_args(t(a$shape), t(a$scale))), extra = "shape and scale"),
    logistic = line(F$dist("Logistic", all_args(t(a$mu), t(a$s)))),
    double_exponential = line(F$dist("Laplace", all_args(t(a$mu), t(a$sigma)))),
    asymmetric_laplace = line(F$dist("ALD", all_args(t(a$mu), t(a$sigma), t(a$p))),
      extra = if (is.numeric(a$p)) sprintf("the %s quantile is linear", format(a$p)) else "a quantile is linear"),
    categorical = if (has("logit")) line(F$fun("exp", t(eq_cut(a$logit))), F$prop, prob("= k")) else line(t(eq_cut(a$p)), "=", prob("= k")),
    ordered_logistic = , ordered_probit = {
      eta <- call("-", eq_cut(a$cutpoints), a$eta)
      line(t(if (has("scale")) call("/", call("(", eta), a$scale) else eta), "=",
        link(if (d == "ordered_logistic") "logit" else "probit", prob(paste(F$le, "k"))))
    },
    partial_credit = {
      eta <- call("-", a$eta, eq_cut(a$steps))
      line(t(if (has("disc")) call("*", a$disc, call("(", eta)) else eta), "=",
        F$fun("log", paste(prob("= k + 1"), "/", prob("= k"))))
    },
    multi_normal = line(sprintf("%s(%s, %s)", if (F$u) "MVN" else "\\mathcal{N}", t(a$mu), if (has("cov")) t(a$cov) else if (has("prec")) paste0(t(a$prec), if (F$u) "\u207b\u00b9" else "^{-1}") else
      paste(F$dist("diag", t(a$sd)), t(a$corr), F$dist("diag", t(a$sd))))),
    dirichlet = line(F$dist("Dirichlet", t(a$alpha))),
    wishart = line(F$dist("Wishart", all_args(t(a$nu), t(a$Sigma)))),
    inv_wishart = line(F$dist("InvWishart", all_args(t(a$nu), t(a$Sigma)))),
    NULL)
  if (!is.null(known)) return(known)
  # 沒有專門寫法的分配：名稱(參數, 參數)
  text <- vapply(seq_along(a), \(k) t(a[[k]]), "")
  line(paste0(F$dist(d, all_args(text)), bounds), extra = other_note)
}

# 切點：cut[item, ] 換成第 k 個；整個向量 cut 是 cut_k
eq_cut <- function(e) if (is.name(e)) call("[", e, quote(expr = )) else e

# 分配的參數，照 jaba.graph 的名稱
eq_args <- function(e, d) {
  a <- as.list(e)[-1]
  nm <- names(a) %||% rep("", length(a))
  drop <- nm %in% c("dim", "observed") | (nm %in% c("lower", "upper") & d != "uniform")
  a <- a[!drop]
  nm <- nm[!drop]
  want <- jaba.graph::dsl_dist_table()[[d]]$args
  free <- setdiff(want, nm)
  open <- which(nm == "")
  k <- seq_len(min(length(open), length(free)))
  nm[open[k]] <- free[k]
  names(a) <- nm
  a
}

# 最後幾行：每個下標是什麼
eq_legend <- function(eq) {
  F <- eq$F
  keys <- ls(eq$letters)
  if (length(keys) == 0) return(list())
  keys <- keys[order(vapply(keys, \(k) eq$letters[[k]], ""))]
  Filter(Negate(is.null), lapply(keys, \(k) {
    is_here <- \(kind, n) identical(eq$find(paste(kind, n)), k)
    index <- Filter(\(n) is_here("index", n), eq$index_names)
    size <- unique(unlist(lapply(eq$statements, \(s) if (!is.null(s$dim)) c(all.vars(s$dim), if (is.character(s$dim)) s$dim))))
    size <- Filter(\(n) is_here("size", n), size)
    labels <- NULL
    for (n in c(index, size)) labels <- labels %||% eq$coords[[n]] %||% (if (is.factor(eq$data[[n]])) levels(eq$data[[n]]))
    # dim = c(J, 3) 的 3，或沒有索引的反應有幾列
    fixed <- unlist(lapply(eq$statements, \(s) {
      d <- if (is.call(s$dim)) as.list(s$dim)[-1] else if (!is.null(s$dim)) list(s$dim)
      lapply(which(vapply(d, is.numeric, TRUE)), \(j) if (identical(eq$find(axis_key(s$target, j)), k)) d[[j]])
    }))
    of <- if (startsWith(k, "rows ")) sub("rows ", "", k)
    n <- if (length(fixed) > 0) fixed[1] else if (!is.null(eq$data[[of %||% ""]])) NROW(eq$data[[of]]) else if (length(size) > 0 && is.numeric(eq$data[[size[1]]])) eq$data[[size[1]]] else if (length(labels) > 0) length(labels)
    last <- if (!is.null(n)) format(n) else if (length(size) > 0) F$name(size[1])
    upto <- if (is.null(last)) "" else sprintf(if (F$u) "1, \u2026, %s" else "1, \\ldots, %s", last)
    what <- if (length(index) > 0) index[1] else if (!is.null(of)) paste("row of", of) else if (eq$letters[[k]] == "k" && k != "category" && length(size) == 0) "category step" else ""
    # 標籤：最多四個。人的標籤不列
    named <- length(labels) > 0 && eq$letters[[k]] != "j" && !identical(as.character(labels), as.character(seq_along(labels)))
    list_of <- if (named) paste0(" (", paste(if (length(labels) > 4) c(labels[1:2], "...", labels[length(labels)]) else labels, collapse = ", "), ")") else ""
    if (!nzchar(upto) && !nzchar(what)) return(NULL)
    if (nzchar(upto)) eq_line(eq$letters[[k]], "=", upto, paste0(what, list_of)) else {
      text <- paste0(what, list_of)
      eq_line(eq$letters[[k]], ":", if (F$u) text else sprintf("\\text{%s}", tex_escape(text)))
    }
  }))
}
