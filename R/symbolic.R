# Decide affinity and bends from the structure of an expression ------------------------------
#
# Plugging in a few points does not show bends elsewhere: min(theta - b, 1.5) is a straight line at 0, 1 and -2.3. So
# the structure of the expression decides "is it a straight line", and points are plugged in only to get the
# coefficients. Functions that are not known are always taken as not straight: a little slower, but the answer is right.

reads_any <- function(e, vars) any(all.vars(e) %in% vars)

call_name <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""

# The arguments of an expression (without empty indices, as in x[i, ])
call_args <- function(e) Filter(\(a) !identical(a, quote(expr = )), as.list(e)[-1L])

# Whether an expression is affine in vars (taken together). Only the expression is read; the rules are in
# jaba.graph::ir_linear_form()
affine_in <- function(e, vars) is.null(e) || jaba.graph::ir_linear_form(e, vars)$linear

# Functions with a bend (discontinuous derivative) or a jump
jump_funs <- c("step", "equals", "<", ">", "<=", ">=", "==", "!=", "!", "&", "|", "&&", "||", "floor", "ceiling", "round", "trunc",
  "sign", "%%", "%/%", "any", "all")
bend_funs <- c("max", "min", "pmax", "pmin", "abs", jump_funs)

# The names of the functions with a bend in vars in an expression, character() when there are none. For user functions
# their content is looked at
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

# Whether a user function contains a function that bends. When the functions it calls are also written by the user,
# they are looked at too
user_fun_bends <- function(fn, funs = bend_funs, env = cond_fun_env(), seen = list()) {
  f <- get0(fn, envir = env, mode = "function")
  if (is.null(f) || is.primitive(f) || any(vapply(seen, identical, logical(1), f))) return(FALSE)
  used <- all.names(body(f))
  if (any(used %in% c(funs, "if", "ifelse", "switch"))) return(TRUE)
  own <- Filter(\(g) is_own_fun(g, environment(f)), unique(used))
  any(vapply(own, user_fun_bends, logical(1), funs = funs, env = environment(f), seen = c(seen, f)))
}

# Whether the name fn is a function written by the user (not in any package)
is_own_fun <- function(fn, env) {
  f <- get0(fn, envir = env, mode = "function")
  !is.null(f) && !is.primitive(f) && !isNamespace(environment(f))
}

# Syntax used to write functions, and functions that arrange data: they do not bend the result by themselves
plain_funs <- c("{", "<-", "=", "return", ":", "[[", "$", "length", "nrow", "ncol", "NROW", "NCOL", "dim", "seq_len", "seq_along",
  "rep", "rep_len", "matrix", "array", "numeric", "cbind", "rbind", "t", "outer", "crossprod", "tcrossprod", "%o%", "drop", "unname",
  "as.numeric", "as.vector", "as.matrix", "rowSums", "colSums", "rowMeans", "colMeans", "cumsum", "exp", "sinh", "cosh", "atan")

# An expression may have a bend in vars; wider than bend_heads(): besides those visible from the name, also
# sqrt((a - 1)^2), unknown functions, and user functions whose content is not entirely smooth functions. Used only for
# parameters; on_crease() decides by plugging in values whether there really is one; listing too many costs only a
# little time
may_bend <- function(e, vars) length(bend_heads(e, vars)) > 0 || not_surely_smooth(e, vars)

not_surely_smooth <- function(e, vars) {
  if (is.null(e) || !is.call(e) || !reads_any(e, vars)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  if (any(vapply(a, not_surely_smooth, logical(1), vars = vars))) return(TRUE)
  # There is a kink where the base of a square root touches 0 and turns back. An affine base (sqrt(v)) reaches 0 only at
  # the edge of the range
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
  # Those without a name (stats::approx(), a function written on the spot): not known
  if (!nzchar(fn)) return(FALSE)
  f <- get0(fn, envir = env, mode = "function")
  if (is.null(f) || is.primitive(f) || isNamespace(environment(f))) return(FALSE)
  if (any(vapply(seen, identical, logical(1), f))) return(TRUE)
  powers_ok <- function(e) {
    if (!is.call(e)) return(TRUE)
    if (call_name(e) %in% c("^", "pow") && !whole_power(e[[3L]])) return(FALSE)
    all(vapply(as.list(e)[-1L], powers_ok, logical(1)))
  }
  # The argument can be any expression, so a square root never counts as smooth
  known <- setdiff(c(smooth_funs, plain_funs), c("sqrt", "ifelse"))
  powers_ok(body(f)) && all(vapply(setdiff(expr_call_heads(body(f)), known), user_fun_smooth, logical(1), env = environment(f), seen = c(seen, f)))
}

# ---- Which variables the coefficient and the constant term read ------------------------------
#
# The cache relies on these functions to decide "which variable, when changed, needs a new computation". Plugging in
# values to try it does not work: pmin(a, 1) near a = 3 and tanh(a) near a = 25 do not change when a moves a little.
# Only the expressions are looked at here; it may list too many, but it misses none.

# The variables read by the coefficient of vars when the expression is affine in vars (affine_in()). All of them when
# it is not affine
slope_reads <- function(e, vars) {
  if (is.null(e) || !is.call(e) || !reads_any(e, vars)) return(character())
  if (!affine_in(e, vars)) return(setdiff(all.vars(e), vars))
  a <- call_args(e)
  hit <- vapply(a, reads_any, logical(1), vars = vars)
  inner <- unlist(lapply(a[hit], slope_reads, vars = vars))
  # Added terms have nothing to do with the coefficient; the others (multipliers, divisors, indices, conditions) all count
  other <- if (!call_name(e) %in% c("(", "+", "-", "c", ".jc_cbind")) unlist(lapply(a[!hit], all.vars))
  unique(as.character(c(inner, other)))
}

# The expression is always 0 when vars is 0: a * theta, x[i] * (theta[i] / s)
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

# The variables read by the value of the expression when vars is 0
offset_reads <- function(e, vars) {
  if (is.null(e) || zero_with(e, vars)) return(character())
  if (!reads_any(e, vars)) return(all.vars(e))
  if (call_name(e) %in% c("(", "+", "-", "c")) return(unique(as.character(unlist(lapply(call_args(e), offset_reads, vars = vars)))))
  setdiff(all.vars(e), vars)
}

# The value of the expression is directly one element of v: v, v[i], v[i, z[i]], ifelse(condition, v[1], v[2]).
# Indices and conditions may read other variables but not v itself
only_reads <- function(e, v) {
  if (is.name(e)) return(as.character(e) == v)
  if (!is.call(e)) return(FALSE)
  a <- call_args(e)
  if (call_name(e) != "(" && any(vapply(if (call_name(e) == "ifelse") a[1L] else a[-1L], reads_any, logical(1), vars = v))) return(FALSE)
  switch(call_name(e), "(" = , "[" = , .jc_slice = , .jc_rows = only_reads(a[[1L]], v),
    ifelse = all(vapply(a[-1L], only_reads, logical(1), v = v)), FALSE)
}

# The variables used as numbers in an expression (indices and the condition of ifelse() do not count)
value_reads <- function(e) {
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(character())
  a <- call_args(e)
  if (length(a) == 0) return(character())
  fn <- call_name(e)
  unique(as.character(unlist(lapply(if (fn %in% c("[", ".jc_slice")) a[1L] else if (fn == "ifelse") a[-1L] else a, value_reads))))
}

# Functions that can make another variable "look as if it had no effect": those with a bend, and those that are flat
# far out
flat_funs <- c(bend_funs, "ifelse", "tanh", "ilogit", "inv_logit", "expit", "plogis", "phi", "Phi", "iprobit", "pnorm", "icloglog", "inv_cloglog")

# When a user function contains one of these, computing a whole column at once may differ from computing row by row:
# max(x, 1) turns the whole column into one number
column_funs <- c("sum", "prod", "mean", "max", "min", "range", "any", "all", "if", "while", "switch", "sd", "var", "median",
  "cumsum", "cumprod", "rev", "sort", "order", "which", "which.max", "which.min", "&&", "||", "isTRUE", "isFALSE", "Reduce", "do.call")

# idx holds the loop variables, est the variables to be estimated
mixes_rows <- function(e, idx = character(), est = character()) {
  if (!is.call(e)) return(FALSE)
  fn <- call_name(e)
  a <- call_args(e)
  if (!fn %in% c(smooth_funs, bend_funs, "", ":") && fn %in% names(getOption("jaba.graph.custom_funs", list()))) {
    if (user_fun_mixes(fn) || one_condition(e, idx, est)) return(TRUE)
  }
  any(vapply(a, mixes_rows, logical(1), idx = idx, est = est))
}

# In a user function the condition of ifelse() does not change with the row and reads a parameter (the
# ifelse(k > 0.7, x, 0) inside f(k, x[i])): the condition has only one value, so ifelse() gives only the value of the
# first row, and a comparison on a few sampled rows may happen to be on the other side. When the condition reads only
# data, the comparison always sees it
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
  # Variables computed inside the function: they change with the row only when every value assigned to them reads
  # something that changes with the row. Those that were ever assigned a parameter (z <- x; z <- k) do not count.
  # From the second assignment on they may read themselves (z <- z * 2). Arguments that do not change with the row to
  # begin with do not count either, because another branch may not have assigned them again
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
  # The user functions that it calls are looked at in the same way
  inner <- setdiff(calls_to(body(f), names(getOption("jaba.graph.custom_funs", list()))), seen)
  any(vapply(inner, one_condition, logical(1), idx = by_row, est = moving, seen = c(seen, inner)))
}

# The names used in a user function (and in the user functions that it calls)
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

# ---- Bends and jumps in the integrated variables ---------------------------------------------

# Every argument of declaration k (truncation bounds included)
decl_exprs <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  rhs <- as.list(d$rhs)
  Filter(Negate(is.null), c(jaba.graph::ir_dist_args(d), list(rhs$lower_, rhs$upper_)))
}

# The names of the functions with which decls have a kink in an integrated variable (for messages), character() when
# there are none. With kinks the adaptive grid is not accurate, and a dense fixed grid is needed
kink_names <- function(cm, decls, latent) {
  out <- lapply(decls, \(k) c(
    if (identical(cm$families[[k]]$type, "ald")) "asymmetric_laplace",
    lapply(decl_exprs(cm, k), bend_heads, vars = latent)))
  out <- unique(unlist(out))
  # What the user wrote is max(), min()
  out <- unique(ifelse(out %in% c("pmax", "pmin"), sub("^p", "", out), out))
  if (length(setdiff(out, jump_funs)) > 0) setdiff(out, jump_funs) else out
}

# When the integrand has a jump in the integrated variable, the error of Gauss–Hermite does not get steadily smaller
# with the number of nodes, and the estimates also adapt to the positions of the nodes: stop.
# Something whose pieces meet, such as ifelse(theta > 1, 1, theta), is only a kink. Only the expressions are looked at
# (jumps())
check_jumps <- function(cm, decls, latent) {
  latent <- setdiff(latent, cm$latent$sum)
  for (k in decls) {
    d <- cm$ir$decls[[k]]
    rhs <- as.list(d$rhs)
    ends <- c(list(rhs$lower_, rhs$upper_), if (d$dist == "dunif") jaba.graph::ir_dist_args(d))
    edge <- intersect(latent, unlist(lapply(ends, all.vars)))
    if (length(edge) > 0) {
      stop(sprintf("jaba: the range of `%s` depends on `%s`, so its density jumps to 0 where `%s` changes. ", d$target, edge[1], edge[1]),
        "Quadrature is not reliable there. Use gibbs()", call. = FALSE)
    }
    for (e in decl_exprs(cm, k)) for (v in intersect(latent, all.vars(e))) {
      if (!jumps(cm, e, v)) next
      how <- bend_heads(e, v, jump_funs)
      shown <- sprintf(if (grepl("^[A-Za-z]", how[1])) "%s()" else "a comparison (%s)", how[1])
      stop(sprintf(paste0("jaba: the model of `%s` jumps at some value of `%s`, through %s. ",
        "Gauss-Hermite quadrature is not reliable for a function with a jump. Use gibbs(), or write a smooth function of `%s`, ",
        "like ilogit(10 * (%s - cut)). A bend without a jump can be written with pmax() or pmin()"), d$target, v, shown, v, v), call. = FALSE)
    }
  }
  invisible()
}

# Whether expression e has a jump in v. Every function that can jump counts, except an ifelse() whose two sides meet
jumps <- function(cm, e, v) {
  if (is.null(e) || !is.call(e) || length(bend_heads(e, v, jump_funs)) == 0) return(FALSE)
  a <- call_args(e)
  inside <- \(x) any(vapply(x, \(b) jumps(cm, b, v), logical(1)))
  if (call_name(e) == "ifelse" && reads_any(a[[1L]], v)) {
    test <- a[[1L]]
    while (call_name(test) == "(") test <- test[[2L]]
    return(!call_name(test) %in% c("<", "<=", ">", ">=") || !meets(cm, test[[2L]], test[[3L]], a[[2L]], a[[3L]], v) || inside(c(call_args(test), a[-1L])))
  }
  if (length(bend_heads(as.call(c(e[[1L]], lapply(a, \(x) if (is.call(x) && !call_name(x) %in% c("[", ".jc_slice")) quote(.) else x))), v, jump_funs)) > 0 ||
    call_name(e) %in% jump_funs || (!call_name(e) %in% c(smooth_funs, bend_funs) && user_fun_bends(call_name(e), jump_funs))) return(TRUE)
  inside(a)
}

# yes and no have the same value where left = right. When left - right is of first degree in one element t of v,
# q1 t + q0, plug the root into yes - no = p1 t + p0:
# p1 q0 = p0 q1. Compared as polynomials (R/invariance.R), without plugging in numbers
meets <- function(cm, left, right, yes, no, v) {
  tryCatch({
    q <- poly_add(expr_poly(cm, left), expr_poly(cm, right), -1)
    p <- poly_add(expr_poly(cm, yes), expr_poly(cm, no), -1)
    if (length(p) == 0) return(TRUE)
    t <- Filter(\(key) v %in% all.vars(str2lang(key)), unique(unlist(lapply(q, \(m) names(m$p)))))
    if (length(t) == 0 || !is_ref(str2lang(t[1L]))) return(FALSE)
    part <- function(x, power) lapply(Filter(\(m) (if (t[1L] %in% names(m$p)) m$p[[t[1L]]] else 0) == power, x), \(m) list(k = m$k, p = m$p[names(m$p) != t[1L]]))
    linear <- \(x) length(part(x, 0)) + length(part(x, 1)) == length(x)
    linear(q) && linear(p) && poly_same(poly_times(part(p, 1), part(q, 0)), poly_times(part(p, 0), part(q, 1)))
  }, jaba_cannot_prove = function(e) FALSE)
}
is_ref <- function(e) is.name(e) || call_name(e) %in% c("[", ".jc_slice")

# The prior of an integrated variable has lower / upper: the nodes are for a normal and cannot be used
stop_truncated_latent <- function(cm, v, k) {
  d <- cm$ir$decls[[k]]
  if (!isTRUE(d$truncated)) return(invisible())
  rhs <- as.list(d$rhs)
  a <- jaba.graph::ir_dist_args(d)
  has <- c(lower = !is.null(rhs$lower_), upper = !is.null(rhs$upper_))
  txt <- \(e) paste(deparse(e), collapse = "")
  msg <- sprintf("jaba: `%s` is integrated by quadrature and its prior has %s. ecm() can only integrate a normal prior without bounds. Use gibbs()",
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

# The numbers of nodes written in the model with quadrature(n_points = ), a named vector
model_points <- function(cm, latent) {
  out <- lapply(stats::setNames(latent, latent), \(v) cm$rules[[v]]$n_points)
  unlist(Filter(\(p) is.numeric(p) && length(p) == 1 && p >= 2, out))
}
