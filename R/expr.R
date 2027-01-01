# Compiles the expressions of a declaration to a program that runs in C++ (src/expr.cpp) ------
#
# Most of the time of vectorised evaluation goes into taking elements (theta[person], d[item, 1:3]) and
# allocating temporary vectors. The indices are decided only by the data, so they are computed once at compile
# time; after that C++ takes the values by number and computes piece by piece.
# The way to compute an expression is chosen at the first use of a (declaration, expression) and stored in cm$prog
# (see expr_entry()). It depends on the expression, the variables that are estimated and the dimensions; no trial
# values are used. An expression that reads only data is computed once and kept, unless it must be computed row by
# row. With a function that cannot be compiled, or an index that goes through a class variable, R evaluates it.

expr_ops <- c("+" = 3L, "-" = 4L, "*" = 5L, "/" = 6L, "^" = 7L, pow = 7L)
expr_funs <- c(exp = 9L, log = 10L, sqrt = 11L, ilogit = 12L, expit = 12L, phi = 13L, iprobit = 13L, abs = 14L,
  log1p = 15L, expm1 = 16L)

# Returns the value of the expression of declaration k in all rows: a vector of length n or an n × L matrix.
# r_eval() is the vectorised evaluation of R; the caller puts the value into shape
eval_rows <- function(cm, k, expr, values, r_eval) {
  if (is.null(cm$prog)) return(r_eval(values))
  hit <- row_entry(cm, k, expr, r_eval)
  switch(hit$kind,
    const = hit$x,
    vm = .expr_eval(hit$prog, values, cm$ir$decls[[k]]$n_rows),
    r = vector_eval(cm, k, expr, hit$call)(values),
    rows = eval_rows_vec(cm, k, expr, values))
}

# Full-column evaluation in R. call is the rewritten expression: the rewriting looks only at the expression, so
# one stored in cm$prog need not be rewritten every time
vector_eval <- function(cm, k, expr, call = matrix_index(expr, d$index_names)) {
  d <- cm$ir$decls[[k]]
  \(values) eval(call, cm$grid_cols[[k]] %||% as.list(as.data.frame(d$grid)), eval_env(cm, values))
}

row_entry <- function(cm, k, expr, r_eval) {
  key <- as.character(k)
  # The index table must be the same too: a model with other rows (collapse of response patterns, one row per item
  # in CML) cannot use the program of the original model
  grid <- cm$grid_cols[[k]]
  for (p in cm$prog[[key]]) if (identical(p$expr, expr) && identical(p$grid, grid)) return(p)
  hit <- c(list(expr = expr, grid = grid, call = matrix_index(expr, cm$ir$decls[[k]]$index_names)), keep_seed(expr_entry(cm, k, expr, r_eval)))
  cm$prog[[key]] <- c(cm$prog[[key]], list(hit))
  hit
}

# One argument of a fused loop: a compiled one gives its program, the others are evaluated first. With vector =
# TRUE each row is a piece of a vector (cutpoints)
row_arg <- function(cm, k, expr, values, vector = FALSE) {
  n <- cm$ir$decls[[k]]$n_rows
  if (is.null(expr)) return(list(x = 1, rows = 1L, cols = 1L))
  # One number shared by every row (size = 1 of bernoulli): C++ repeats it itself, it need not be expanded to n
  # numbers
  if (is.numeric(expr) && length(expr) == 1L) return(list(x = dbl(expr), rows = 1L, cols = 1L))
  if (!is.null(cm$prog)) {
    hit <- row_entry(cm, k, expr, vector_eval(cm, k, expr))
    if (hit$kind == "vm") return(list(prog = hit$prog))
  }
  x <- if (vector) eval_decl_mat(cm, k, expr, values) else eval_decl(cm, k, expr, values)
  list(x = dbl(as.vector(x)), rows = n, cols = if (vector) ncol(x) else 1L)
}

# Log probability of declaration k summed by group: equal to sum_by(decl_loglik(cm, k, values), group, n);
# the common likelihoods are done in one go in C++
loglik_by <- function(cm, k, values, group, n) {
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  if (d$truncated || is.null(cm$prog) || length(group) != d$n_rows) return(sum_by(decl_loglik(cm, k, values), group, n))
  kind <- switch(fam$type, logit = 0L, probit = 1L, gauss = 2L,
    if (is_ordinal_dist(d$dist)) 3L else if (d$dist == "dcatlogit") 4L else -1L)
  if (kind < 0) return(sum_by(decl_loglik(cm, k, values), group, n))
  arg <- \(e, vector = FALSE) row_arg(cm, k, e, values, vector)
  otype <- 0L
  args <- if (kind == 0) {
    list(arg(fam$eta), arg(fam$size))
  } else if (kind == 1) {
    list(arg(fam$eta))
  } else if (kind == 2) {
    # The log-normal has an extra -log(y) and takes the original path
    if (fam$log_response) return(sum_by(decl_loglik(cm, k, values), group, n))
    list(arg(fam$eta), arg(fam$scale))
  } else {
    a <- jaba.graph::ir_dist_args(d)
    if (kind == 4) {
      list(arg(a$z, TRUE))
    } else {
      otype <- ordinal_type(d$dist)
      list(arg(a$eta), arg(a$cut, TRUE), if (is.null(a$disc)) arg(NULL) else arg(a$disc, TRUE))
    }
  }
  .loglik_by(kind, otype, args, values, dbl(decl_target(cm, k, values)), as.integer(group), as.integer(n))
}

# How an expression is computed: "const" reads only data, computed once; "vm" a compiled program; "r" the whole
# column together; "rows" row by row. The last three give the same values and differ in speed.
# Computing the whole column together requires every function to be elementwise, which is decided by the names
# of the functions. With an unknown function it is computed row by row
expr_entry <- function(cm, k, expr, r_eval) {
  d <- cm$ir$decls[[k]]
  used <- all.vars(expr)
  by_row <- any(used %in% d$index_names)
  const <- !any(used %in% changing_vars(cm))
  if (by_row && (!by_element(expr) || (!const && mixes_rows(expr, d$index_names, cm$est_vars)))) return(list(kind = "rows"))
  if (const) return(list(kind = "const", x = r_eval(cm$values)))
  prog <- if (by_row) tryCatch(expr_compile(cm, k, expr, cm$values), error = function(e) NULL)
  if (is.null(prog)) list(kind = "r") else list(kind = "vm", prog = prog)
}

# Every function is elementwise, or one that matrix_index() changes to work row by row (sum(), max(), c()). For
# a function of the user its body is looked at; it must not contain a function that turns a whole column into
# one number
by_element <- function(e, inside = character()) {
  known <- c(elementwise_funs, smooth_funs, bend_funs, "sinh", "cosh", "asin", "acos", "asinh", "acosh", "atanh", "trigamma", "log2", "log10",
    "lbeta", "lchoose", "choose", "")
  if (length(inside) > 0) known <- c(setdiff(known, column_funs), "{", "<-", "=", "return")
  own <- names(getOption("jaba.graph.custom_funs", list()))
  all(vapply(setdiff(expr_call_heads(e), known), \(f) {
    fun <- if (f %in% own) get0(f, envir = cond_fun_env(), mode = "function")
    !is.null(fun) && !is.primitive(fun) && (f %in% inside || by_element(body(fun), c(inside, f)))
  }, logical(1)))
}

# What changes are the estimated variables and the variables on the left of the declarations (response data are
# drawn again in the Geweke check). The rest is data and computed only once
changing_vars <- function(cm) c(cm$est_vars, vapply(cm$ir$decls, `[[`, character(1), "target"))

# Compile: leaves with stop() when something is not supported, and the caller uses R instead
expr_compile <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  expr_program(matrix_index(expr, d$index_names), intersect(names(values), changing_vars(cm)), values, cm$grid_cols[[k]], eval_env(cm, values), d$n_rows)
}

expr_program <- function(e, vars, values, index, env, n) {
  op <- arg <- integer()
  leaf <- cons <- sub <- list()
  L <- 1L
  depth <- now <- 0L
  emit <- function(o, a = 0L, change = 0L) {
    op <<- c(op, o)
    arg <<- c(arg, a)
    now <<- now + change
    depth <<- max(depth, now)
  }
  # Shape of a value: 1 or n rows, 1 or L columns
  shape <- function(x) {
    dims <- if (is.matrix(x)) dim(x) else c(length(x), 1L)
    if (!dims[1] %in% c(1L, n) || (is.matrix(x) && dims[1] != n)) stop("shape")
    if (dims[2] > 1L) {
      if (L > 1L && L != dims[2]) stop("shape")
      L <<- dims[2]
    }
    as.integer(dims)
  }
  reads <- function(e) any(all.vars(e) %in% vars)
  # An expression that only takes values from one variable: the variable is replaced by the element numbers and
  # evaluated, which gives the number that each row reads
  is_leaf <- function(e) {
    if (is.name(e)) return(TRUE)
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (fn %in% c("[", ".jc_slice")) return(is.name(e[[2]]) && !any(vapply(as.list(e)[-(1:2)], reads, logical(1))))
    fn == ".jc_rows" && is_leaf(e[[2]])
  }
  walk <- function(e) {
    if (!reads(e)) {
      x <- eval(e, index, env)
      if (!is.numeric(x) && !is.logical(x)) stop("type")
      s <- shape(x)
      cons <<- c(cons, list(list(x = as.numeric(x), rows = s[1], cols = s[2])))
      return(emit(1L, length(cons) - 1L, 1L))
    }
    if (is_leaf(e)) {
      v <- intersect(all.vars(e), vars)
      if (length(v) != 1) stop("leaf")
      x <- values[[v]]
      id <- seq_along(x)
      dim(id) <- dim(x)
      where <- list2env(stats::setNames(list(id), v), parent = env)
      i <- eval(e, index, where)
      if (anyNA(i)) stop("index")
      s <- shape(i)
      leaf <<- c(leaf, list(list(var = v, idx = as.integer(i) - 1L, size = length(x), rows = s[1], cols = s[2])))
      return(emit(0L, length(leaf) - 1L, 1L))
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else stop("call")
    if (fn == "(") return(walk(e[[2]]))
    if (fn == ".jc_rowreduce") {
      f <- as.character(e[[2]])
      if (!f %in% c("sum", "prod")) stop("reduce")
      inner <- expr_program(e[[3]], vars, values, index, env, n)
      if (inner$L < 2L) stop("reduce")
      sub <<- c(sub, list(list(prog = inner, prod = as.integer(f == "prod"))))
      return(emit(2L, length(sub) - 1L, 1L))
    }
    if (length(e) == 2 && fn == "-") {
      walk(e[[2]])
      return(emit(8L))
    }
    if (length(e) == 3 && fn %in% names(expr_ops)) {
      walk(e[[2]])
      walk(e[[3]])
      return(emit(expr_ops[[fn]], 0L, -1L))
    }
    if (length(e) == 2 && fn %in% names(expr_funs) && is.null(names(e))) {
      walk(e[[2]])
      return(emit(expr_funs[[fn]]))
    }
    stop("function")
  }
  walk(e)
  list(op = op, arg = arg, leaf = leaf, cons = cons, sub = sub, L = as.integer(L), depth = as.integer(depth))
}

# Categorical declarations whose gradient can be computed together with the likelihood: partial credit (PCM,
# GPCM, TPPCM), nominal logit, cumulative logit and probit (GRM)
has_score <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  !d$truncated && (d$dist == "dcatlogit" || is_ordinal_dist(d$dist))
}

# Codes of the C++ core: 3 partial credit, 4 nominal logit, 5 cumulative logit, 6 cumulative probit
score_kind <- function(dist) if (dist == "dcatlogit") 4L else c(3L, 5L, 6L)[ordinal_type(dist) + 1L]

# Log-likelihood of declaration k and its derivatives in the directions, summed by group (n × (1 + number of
# directions)). moved holds the values after a move of h in each direction;
# arguments that do not read a moved variable are not recomputed
score_by <- function(cm, k, values, moved, h, group, n) {
  d <- cm$ir$decls[[k]]
  if (length(group) != d$n_rows) return(NULL)
  a <- jaba.graph::ir_dist_args(d)
  exprs <- if (d$dist == "dcatlogit") list(a$z) else list(a$eta, a$cut, a$disc)
  vector <- if (d$dist == "dcatlogit") TRUE else c(FALSE, TRUE, TRUE)
  if (d$dist != "dcatlogit" && length(exprs) < 3) exprs[3] <- list(NULL)
  arg <- function(i, v) row_arg(cm, k, exprs[[i]], v, vector[i] && !is.null(exprs[[i]]))
  base <- lapply(seq_along(exprs), \(i) arg(i, values))
  reads <- lapply(exprs, all.vars)
  moved_args <- lapply(moved, \(v) {
    changed <- names(v)[!mapply(identical, v, values[names(v)])]
    lapply(seq_along(exprs), \(i) if (any(reads[[i]] %in% changed)) arg(i, v))
  })
  .score_by(score_kind(d$dist), base, values, moved_args, moved, h, dbl(decl_target(cm, k, values)),
    as.integer(group), as.integer(n))
}
