# Build the jaba model object from the IR of jaba.graph ------------------------------

# Turns the blueprint of jaba_model() and the data into the IR, and notes for every stochastic declaration how its
# likelihood depends on the linear predictor (the family); cond_plan() reads this object to choose the updates.
# Checks come before the plan (R/support.R): distributions and modifiers that the engines cannot compute and indices
# that are missing or out of range stop here; rows whose response is NA are dropped, with a message.
# cml: the person variable that is conditioned out (Rasch family: one observed partial_credit() (without disc) or
# bernoulli(logit = ) reads it with slope 1). It and its hyperparameters are not estimated; the conditional
# likelihood gives only the differences of the item parameters, so one of them must be fixed with fix(). coords has
# the labels of the dimensions; those of jaba_data() are used when it is not given.
# By default the values of fix() are not data for the unknowns of the prior (as_data = TRUE makes them data: they
# enter the objective of ml and map and logLik(), but nobs() does not count them). When only a part of a row of
# multi_normal() is fixed, the free elements get their own marginal normal, not the conditional distribution given
# the fixed ones
cond_model <- function(model, data, inits = list(), strict = TRUE, cml = NULL, coords = NULL) {
  # The labels of jaba_data() go along with the data
  keep_seed(cond_model_impl(model, data, inits, strict, cml, coords %||% attr(data, "coords")))
}

cond_model_impl <- function(model, data, inits, strict, cml, coords = NULL) {
  # Before planning: forms that the engine cannot compute, missing values and indices out of range are all handled here
  # (R/support.R)
  filled <- fill_missing(model, data)
  check_support(model, filled)
  translated <- translate_held(model, filled, coords, strict)
  if (length(translated$tie) > 0) check_support(call("~", as.name(names(translated$tie)[1]), quote(tie(x, y))), data)
  censored <- join_censored(translated$code, data, utils::modifyList(data, c(translated$constants, translated$data)))
  translated$code <- inline_determ(censored$code, censored$data)
  missing <- drop_missing(translated$code, censored$data)
  check_reads(missing$code, missing$data, missing$partial, translated$fixed)
  ir_data <- missing$data
  sw <- switch_links(missing$code, names(ir_data))
  translated$code <- sw$code
  register_censored(censored$dists)
  ir <- jaba.graph::ir_compile(translated$code, ir_data, inits = held_inits(translated$fixed, inits))
  est_vars <- estimated_vars(ir, missing$partial)
  check_ir_support(ir, est_vars)
  check_partial(ir, missing$partial)
  cm <- list(
    ir = ir,
    code = translated$code,
    latent = translated$latent,
    variational = marked_variables(model, c("variational", "vi")),
    rules = translated$rules %||% list(),
    fun_env = cond_fun_env(),
    # Labels: the names in coef() and of the draws (R/labels.R)
    labels = translated$labels,
    # The model and data as received
    source = list(model = model, data = data, inits = inits, strict = strict, cml = cml, coords = coords)
  )
  cm$input_env <- list2env(ir$inputs, parent = cm$fun_env)
  cm$decl_order <- decl_topo_order(ir)
  cm$families <- lapply(ir$decls, decl_family)
  cm$elem_of_row <- lapply(seq_along(ir$decls), \(k) decl_elems(ir, k))
  # The index columns of each declaration (eval_decl() needs them every time; converted beforehand, so that
  # as.data.frame() is not called each time)
  cm$grid_cols <- lapply(ir$decls, \(d) as.list(as.data.frame(d$grid)))
  cm$row_elems <- lapply(seq_along(ir$decls), \(k) decl_row_elems(ir, k))
  cm$def_elems <- lapply(seq_along(ir$decls), \(k) decl_def_elems(ir, k))
  cm$est_vars <- est_vars
  # Fixed elements (R/held.R): fixed holds the partly fixed variables (NA is free), constants the wholly fixed ones, and
  # held_data the names of the observed values of fix(as_data = TRUE)
  cm$held <- translated$held
  cm$fixed <- translated$fixed
  cm$constants <- translated$whole
  cm$held_data <- translated$held_data
  # Partly missing covariates: the observed elements are fixed at the data, the missing elements are drawn by Gibbs
  cm$fixed[missing$partial] <- lapply(ir_data[missing$partial], as.numeric)
  cm$dropped <- missing$dropped
  cm$partial <- missing$partial
  ord_raw <- translated$ordered[intersect(names(translated$ordered), cm$est_vars)]
  cm$ordered <- ord_raw
  # The support and the unbounded scale of each unknown, and the small table for drawing the graph (the IR is slimmed
  # later, so they must be computed first)
  cm$transforms <- lapply(stats::setNames(nm = est_vars), \(v) {
    jaba.graph::ir_var_transform(ir, v, fix = cm$fixed[[v]], ordered = ord_raw[[v]], est_vars = est_vars)
  })
  cm$outline <- jaba.graph::ir_outline(ir, cm$rules)
  cm$values <- enforce_fixed(cm, initial_values(cm, ir$values, inits))
  check_quantiles(cm)
  for (v in names(cm$ordered)) cm$ordered[[v]] <- order_pairs(cm$values[[v]], cm$ordered[[v]])
  cm$values <- start_ordered(cm, cm$values, inits)
  cm$values <- enforce_fixed(cm, cm$values)
  check_start(cm, cm$values, names(inits))
  # Convert integer responses to double first, so that the C++ core need not do it every time
  for (v in setdiff(vapply(ir$decls, `[[`, character(1), "target"), cm$est_vars)) {
    if (is.integer(cm$values[[v]])) storage.mode(cm$values[[v]]) <- "double"
  }
  cm$elem_same <- vapply(seq_along(ir$decls), \(k) {
    identical(as.integer(cm$elem_of_row[[k]]), seq_along(cm$values[[ir$decls[[k]]$target]]))
  }, logical(1))
  # Compiled expressions (R/expr.R)
  cm$prog <- new.env(parent = emptyenv())
  # Results that do not depend on the parameter values and need computing only once (the patterns of R/collapse.R)
  cm$memo <- new.env(parent = emptyenv())
  cm$values <- enforce_fixed(cm, cm$values)
  cm$switches <- sw$switches
  check_switches(cm)
  check_observed(cm)
  check_variation(cm)
  warn_ordered(cm)
  note_unread(ir, cm$est_vars, cm$fixed)
  check_covariates(cm)
  note_first_only(cm)
  cm$gibbs_only <- gibbs_only_reasons(cm, missing$partial)
  cm$ir <- slim_ir(cm$ir, cm$est_vars)
  if (!is.null(cml)) cm$cml <- cml_setup(cm, cml)
  for (v in cm$partial) check_partial_block(cm, v)
  structure(cm, class = "jaba_cond")
}

# After the model is built, keep only what planning and estimation need; with large data this saves more than half of
# the memory:
# - the row-to-row edges, the row-wise index of each reference (refs), the definition table and the observation mask are
#   needed only to build the graph
# - values, inputs: already in cm$values and cm$input_env; after integer responses are converted to double there would be
#   one more copy
# - reads: one table per variable to be estimated (row, element, duplicates removed), so the variable name need not be
#   stored again in every row
slim_ir <- function(ir, est_vars) {
  reads <- split(seq_along(ir$reads$row), factor(ir$reads$var, est_vars))
  ir$reads <- lapply(reads, \(i) {
    row <- ir$reads$row[i]
    elem <- ir$reads$elem[i]
    new <- !duplicated(row * (max(elem, 0) + 1) + elem)
    list2DF(list(row = row[new], elem = elem[new]))
  })
  ir$decls <- lapply(ir$decls, \(d) {
    d$refs <- NULL
    d
  })
  ir[c("edges", "def", "observed", "row_obs", "row_stoch", "order", "values", "inputs", "cache")] <- NULL
  ir
}

# The rows that read variable v and the elements of v they read (data.frame: row is the global row number, elem is the
# element of v)
var_reads <- function(cm, v) cm$ir$reads[[v]]

# The number of categories of a declaration with several categories. NA when it cannot be computed at the starting values
n_categories <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  tryCatch(if (is_cat_dist(d$dist)) ncol(cat_prob_matrix(cm, k, cm$values)) else ncol(ordinal_args(cm, k, cm$values)$cut) + 1,
    error = function(e) NA_real_)
}

# asymmetric_laplace(mu, sigma, q): when q is data it must lie between 0 and 1
check_quantiles <- function(cm) {
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dald") next
    tau <- jaba.graph::ir_dist_args(d)$tau
    if (any(all.vars(tau) %in% cm$est_vars)) next
    q <- eval_decl(cm, k, tau, cm$values)
    bad <- q[!is.finite(q) | q <= 0 | q >= 1]
    if (length(bad) > 0) {
      stop(sprintf("jaba: the quantile of `%s` in asymmetric_laplace() must be between 0 and 1, and it is %s", d$target, format(bad[1])), call. = FALSE)
    }
  }
}

# Where the response of a row can lie: the range of the distribution plus lower = and upper =. NULL when a bound contains
# an unknown
answer_range <- function(cm, k, dist, rows) {
  d <- cm$ir$decls[[k]]
  d$dist <- dist
  bounds <- c(if (d$truncated) as.list(d$rhs)[c("lower_", "upper_")], if (dist == "dunif") jaba.graph::ir_dist_args(d))
  if (any(unlist(lapply(bounds, all.vars)) %in% cm$est_vars)) return(NULL)
  lapply(decl_range(cm, k, cm$values), \(v) rep_len(v, d$n_rows)[rows])
}

# Domain check of the observed data: what is wrong is an error; data out of range must not silently become -Inf or be
# taken as another value (for example y = 2 for bernoulli, negative or fractional numbers for poisson, an observed NA)
check_observed <- function(cm) {
  int_dists <- c("dbern", "dbin", "dpois", "dnegbin", "dzipois", "dcat", "dcatlogit", ordinal_dists)
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch") next
    obs <- cm$ir$observed[[d$target]]
    if (is.null(obs)) next
    e <- cm$elem_of_row[[k]]
    rows <- which(as.logical(obs[e]))
    if (length(rows) == 0) next
    x <- decl_target(cm, k, cm$values)[rows]
    bad <- function(what, i) {
      stop(sprintf("jaba: observed %s has %s (first at element %d: %s)", d$target, what,
        e[rows][i[1]], format(x[i[1]])), call. = FALSE)
    }
    # A factor becomes 1, 2, ...: 0/1 responses become 1/2, and counts become the number of the level
    if (is.factor(cm$source$data[[d$target]]) && !d$dist %in% c("dcat", "dcatlogit", ordinal_dists)) {
      lv <- levels(cm$source$data[[d$target]])
      numbers <- !anyNA(suppressWarnings(as.numeric(lv)))
      stop(sprintf("jaba: `%s` is a factor (levels %s), and its codes are 1, 2, ..., not the numbers that this distribution needs. Use %s", d$target,
        paste(c(utils::head(lv, 4), if (length(lv) > 4) "..."), collapse = ", "),
        if (numbers) sprintf("%s = as.numeric(as.character(%s))", d$target, d$target) else
          sprintf("a number for each level, for example %s = as.numeric(%s == \"%s\")", d$target, d$target, utils::tail(lv, 1))), call. = FALSE)
    }
    if (anyNA(x)) bad("missing values; drop those rows or leave them unobserved", which(is.na(x)))
    if (d$dist %in% int_dists && any(x != round(x))) bad("non-integer values", which(x != round(x)))
    dist <- sub("^d_cens_", "", d$dist)
    lo <- hi <- NA
    if (d$dist %in% c("dcat", "dcatlogit", ordinal_dists)) {
      lo <- 1
      hi <- n_categories(cm, k)
      if (isTRUE(hi == 1)) {
        stop(sprintf("jaba: the probabilities of `%s` are one number per row; %s() needs a vector with one element per category",
          d$target, if (is_cat_dist(d$dist)) "categorical" else support_table$name[match(d$dist, support_table$ir)]), call. = FALSE)
      }
      if (!is.na(hi) && any(x > hi)) bad(sprintf("values above %d, the number of categories", as.integer(hi)), which(x > hi))
    }
    if (is.na(lo)) {
      if (dist %in% c(vec_dists, "dloglik")) next
      range <- answer_range(cm, k, dist, rows)
      if (is.null(range)) next
      lo <- range$lo
      hi <- range$hi
    }
    low <- which(x < lo)
    if (length(low) > 0) bad(sprintf("values below %g", rep_len(lo, length(x))[low[1]]), low)
    # For distributions whose density at 0 is 0, the value 0 is not allowed either
    if (dist %in% c("dlnorm", "dinvgamma", "dweib", "dpc_prec") && any(x <= 0)) bad("values not above 0", which(x <= 0))
    high <- which(x > hi)
    if (length(high) > 0) bad(sprintf("values above %g", rep_len(hi, length(x))[high[1]]), high)
  }
  invisible(TRUE)
}

# Which element of the left-hand variable each row of declaration k defines
decl_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  rows <- jaba.graph::ir_decl_rows(ir, k)
  match(rows, ir$def[[d$target]])
}

# All elements defined by declaration k (in row order). Ordinary declarations have one element per row, so this equals
# decl_elems(); in a vector-valued declaration (w[1:K] ~ ddirch(...)) one row defines several elements
decl_def_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  if (d$type == "stoch" && d$dist %in% vec_dists) return(unlist(decl_row_elems(ir, k)))
  match(jaba.graph::ir_decl_rows(ir, k), ir$def[[d$target]])
}

# The elements defined by each row of a vector-valued declaration (one vector per row). NULL for other declarations
decl_row_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  if (d$type != "stoch" || !d$dist %in% vec_dists) return(NULL)
  rows <- jaba.graph::ir_decl_rows(ir, k)
  def <- ir$def[[d$target]]
  lapply(rows, \(r) which(def == r))
}

# The variables to be estimated: defined by a stochastic declaration and not observed. partial: covariates with some
# elements missing, to be drawn
estimated_vars <- function(ir, partial = character()) {
  stoch <- Filter(\(d) d$type == "stoch", ir$decls)
  targets <- unique(vapply(stoch, `[[`, character(1), "target"))
  observed <- vapply(targets, \(v) any(ir$observed[[v]]), logical(1))
  targets[!observed | targets %in% partial]
}

# Topological order of the declarations: a declaration comes after the declarations that define the variables it reads
decl_topo_order <- function(ir) {
  n <- length(ir$decls)
  target <- vapply(ir$decls, `[[`, character(1), "target")
  reads_decl <- ir$row_decl[ir$reads$row]
  parents <- lapply(seq_len(n), \(k) {
    vars <- unique(ir$reads$var[reads_decl == k])
    setdiff(which(target %in% vars), k)
  })
  done <- logical(n)
  out <- integer()
  while (length(out) < n) {
    ready <- which(!done & vapply(parents, \(p) all(done[p]), logical(1)))
    if (length(ready) == 0) stop("jaba: the declarations have a cycle", call. = FALSE)
    out <- c(out, ready)
    done[ready] <- TRUE
  }
  out
}

# ---- Evaluation of whole columns ---------------------------------------------

# The values of an expression of declaration k on all rows (the index columns are put in at once, vectorised)
eval_decl <- function(cm, k, expr, values) {
  out <- eval_decl_short(cm, k, expr, values)
  if (length(out) == 1) rep(out, cm$ir$decls[[k]]$n_rows) else out
}

# Like eval_decl(), but gives only one number when all rows are the same (sqrt(s2)); later operations rely on the
# recycling rule of R
eval_decl_short <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  out <- as.numeric(eval_rows(cm, k, expr, values, vector_eval(cm, k, expr)))
  if (length(out) == 1) return(out)
  if (length(out) != d$n_rows) {
    stop(sprintf("jaba: `%s` does not evaluate row by row in a vector", deparse1(expr)), call. = FALSE)
  }
  out
}

# In vectorised evaluation a multi-dimensional index x[i, j] must be paired row by row: rewritten as x[cbind(i, j)].
# With a slice (a range without loop variables, such as alpha[person[i], 1:3]) it is rewritten as .jc_slice(), which
# takes the whole stretch for each row and gives a matrix of "number of rows × slice length". When the argument of a
# reducing function such as sum() or prod() contains a slice, it is reduced row by row (in the DINA,
# prod(alpha[person[i], ]^Q[item[i], ])).
# When a slice of a vector, g[1:L], is multiplied by a quantity that changes by row, R recycles along the rows and each
# row gets the wrong element. So when the expression contains a loop variable it is rewritten as .jc_rows(): each row is
# the whole stretch g[1:L] (row is a loop variable, used to get the number of rows)
matrix_index <- function(e, idx = character(), row = intersect(idx, all.vars(e))) {
  if (!is.call(e)) return(e)
  # inprod(a, b) (X %*% b is translated to it too) is sum(a * b) and must be summed row by row
  if (identical(e[[1]], as.name("inprod")) && length(e) == 3) e <- call("sum", call("*", e[[2]], e[[3]]))
  # c(a, b, d): one vector per row, each term is one column (or several columns)
  if (length(row) > 0 && identical(e[[1]], as.name("c"))) {
    return(as.call(c(as.name(".jc_cbind"), as.name(row[1]), lapply(unname(as.list(e)[-1]), matrix_index, idx = idx, row = row))))
  }
  if (length(row) > 0 && identical(e[[1]], as.name("[")) && length(e) == 3 && is_slice_arg(e[[3]], idx)) {
    return(call(".jc_rows", e, as.name(row[1])))
  }
  if (identical(e[[1]], as.name("[")) && length(e) > 3) {
    args <- as.list(e)[-(1:2)]
    if (!any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
      args <- lapply(args, matrix_index, idx = idx, row = row)
      slice <- vapply(args, \(a) is_slice_arg(a, idx), logical(1))
      # No index changes with the row (X[2, 1:3]), but the expression has quantities that change by row: every row takes the
      # same stretch
      if (any(slice) && !all(slice) && length(row) > 0 && !any(unlist(lapply(args, all.vars)) %in% idx)) {
        i <- which(!slice)[1]
        args[[i]] <- call("rep_len", args[[i]], call("length", as.name(row[1])))
      }
      if (any(slice) && !all(slice)) return(as.call(c(as.name(".jc_slice"), e[[2]], list(slice), args)))
      if (!any(slice)) return(call("[", e[[2]], as.call(c(as.name("cbind"), args))))
    }
  }
  for (i in seq_along(e)[-1]) {
    if (!identical(e[[i]], quote(expr = ))) e[[i]] <- matrix_index(e[[i]], idx, row)
  }
  fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
  # The condition does not change with the row (a data switch flag == 1, a parameter k > 0.7): the length of ifelse()
  # follows the condition, so it would give only the value of the first row. Repeat the condition once per row
  if (length(row) > 0 && fn == "ifelse" && length(e) == 4 && !any(all.vars(e[[2]]) %in% idx)) {
    e[[2]] <- call(".jc_each", e[[2]], as.name(row[1]))
  }
  if (fn %in% c("sum", "prod", "max", "min", "mean") && length(e) == 2 && has_slice(e[[2]])) {
    return(row_reduce(e[[1]], e[[2]], row))
  }
  # Several arguments (max(theta[person] - b[item], 0)): each row is reduced by itself, not the whole column to one number
  if (length(row) > 0 && fn %in% names(row_combine) && length(e) > 2 && is.null(names(e))) {
    args <- lapply(as.list(e)[-1], \(a) if (has_slice(a)) row_reduce(e[[1]], a, row) else a)
    if (fn %in% c("max", "min")) return(as.call(c(as.name(row_combine[[fn]]), args)))
    return(Reduce(\(a, b) call(row_combine[[fn]], a, b), args))
  }
  e
}

# Reduce row by row. row is a loop variable and is not given when the expression has none
row_reduce <- function(f, x, row) as.call(c(as.name(".jc_rowreduce"), f, x, if (length(row) > 0) as.name(row[1])))

row_combine <- c(max = "pmax", min = "pmin", sum = "+", prod = "*")

is_slice_arg <- function(a, idx) {
  is.call(a) && identical(a[[1]], as.name(":")) && !any(all.vars(a) %in% idx)
}

has_slice <- function(e) {
  if (!is.call(e) || identical(e[[1]], as.name(".jc_rowreduce"))) return(FALSE)
  if (is.name(e[[1]]) && as.character(e[[1]]) %in% c(".jc_slice", ".jc_rows", ".jc_cbind")) return(TRUE)
  any(vapply(as.list(e)[-1], has_slice, logical(1)))
}

# Evaluation environment: the functions of jaba.graph, plus slices and row-wise reduction
cond_fun_env <- function() {
  env <- new.env(parent = jaba.graph::ir_fun_env())
  env$.jc_each <- function(x, row) if (length(x) == 1) rep_len(x, length(row)) else x
  env$.jc_rows <- function(x, row) matrix(x, length(row), length(x), byrow = TRUE)
  env$.jc_cbind <- function(row, ...) {
    n <- length(row)
    unname(do.call(cbind, lapply(list(...), \(x) if (is.matrix(x) && nrow(x) == n) x else {
      if (!length(x) %in% c(1L, n)) stop("jaba: c() does not evaluate row by row")
      rep_len(as.vector(x), n)
    })))
  }
  env$.jc_slice <- function(x, slice, ...) {
    a <- list(...)
    n <- max(lengths(a[!slice]))
    grid <- expand.grid(a[slice])
    L <- nrow(grid)
    cols <- vector("list", length(a))
    cols[!slice] <- lapply(a[!slice], \(v) rep(rep_len(v, n), times = L))
    cols[slice] <- lapply(seq_len(ncol(grid)), \(j) rep(grid[[j]], each = n))
    out <- x[do.call(cbind, cols)]
    dim(out) <- c(n, L)
    out
  }
  # The result of a row-wise reduction is a pure function of the variables it reads: cached with the values of these
  # variables as the key (compared with identical, so it cannot be wrong).
  # mastery in the DINA changes only with the attribute profile, so most repeated evaluations at the ECM nodes and in
  # affine_coef hit the cache
  cache <- new.env(parent = emptyenv())
  env$.jc_rowreduce <- function(f, x, row = NULL) {
    expr <- substitute(x)
    where <- parent.frame()
    vars <- all.vars(expr)
    key_vals <- mget(vars, envir = where, inherits = TRUE)
    site <- deparse1(expr)
    hits <- cache[[site]]
    for (h in hits) {
      if (identical(h$fun, f) && identical(h$key, key_vals)) return(h$value)
    }
    x <- eval(expr, where)
    out <- if (!is.matrix(x)) {
      # One number per row: when ifelse() has only one condition per row, R takes only the first element of the slice
      if (length(x) > 1 && length(x) == length(row)) x else f(x)
    } else if (identical(f, sum)) {
      rowSums(x)
    } else if (identical(f, prod)) {
      Reduce(`*`, lapply(seq_len(ncol(x)), \(j) x[, j]))
    } else {
      apply(x, 1, f)
    }
    cache[[site]] <- c(list(list(fun = f, key = key_vals, value = out)), utils::head(hits, 31))
    out
  }
  env
}

# The distribution arguments of declaration k, one vector per argument
decl_args <- function(cm, k, values) {
  args <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])
  lapply(args, \(e) eval_decl(cm, k, e, values))
}

# Truncation bounds (-Inf and Inf without truncation)
decl_bounds <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  rhs <- as.list(d$rhs)
  lower <- if (is.null(rhs$lower_)) -Inf else eval_decl(cm, k, rhs$lower_, values)
  upper <- if (is.null(rhs$upper_)) Inf else eval_decl(cm, k, rhs$upper_, values)
  list(lower = rep_len(lower, d$n_rows), upper = rep_len(upper, d$n_rows))
}

# The values of the left-hand variable of declaration k on its rows
decl_target <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  x <- values[[d$target]]
  # In most declarations row i is element i, so there is no need to index again
  if (isTRUE(cm$elem_same[k])) return(if (is.null(attributes(x))) x else as.vector(x))
  x[cm$elem_of_row[[k]]]
}

# ---- Families: how the likelihood depends on the parameters through the linear predictor ----

# logit: dbern / dbin with prob = ilogit(eta), uses Pólya–Gamma augmentation
# probit: dbern with prob = phi(eta), uses Albert–Chib augmentation
# gauss: dnorm(mean = eta, sd = s), or dlnorm (log of the response)
# prob: dbern / dbin without a link function, prob is the probability itself
# general: the rest, only MH can be used
decl_family <- function(d) {
  args <- jaba.graph::ir_dist_args(d)
  link_of <- function(e) {
    if (!is.call(e)) return(NULL)
    fn <- as.character(e[[1]])
    if (fn %in% c("ilogit", "expit")) return(list(link = "logit", eta = e[[2]]))
    if (fn %in% c("phi", "iprobit")) return(list(link = "probit", eta = e[[2]]))
    NULL
  }
  if (d$dist %in% c("dbern", "dbin") && !d$truncated) {
    link <- link_of(args$prob)
    size <- if (d$dist == "dbin") args$size else 1
    # No link function: prob is the probability itself (a candidate for Beta conjugacy)
    if (is.null(link)) return(list(type = "prob", prob = args$prob, size = size))
    if (link$link == "probit" && d$dist == "dbin") return(list(type = "general"))
    return(list(type = link$link, eta = link$eta, size = size))
  }
  if (d$dist == "dnorm" && !d$truncated) {
    return(list(type = "gauss", eta = args$mean, scale = args$sd, log_response = FALSE))
  }
  if (d$dist == "dlnorm" && !d$truncated) {
    return(list(type = "gauss", eta = args$meanlog, scale = args$sdlog, log_response = TRUE))
  }
  # Asymmetric Laplace: Gibbs uses a mixture of normals (Kozumi & Kobayashi, 2011), so a block can be conjugate when the
  # mean is affine
  if (d$dist == "dald" && !d$truncated) {
    return(list(type = "ald", eta = args$mu, scale = args$sigma, tau = args$tau))
  }
  list(type = "general")
}

# ---- Log densities and draws (vectorised) ---------------------------------------

# |u|. Inside with_soft_kinks() it becomes sqrt(u^2 + w^2): the kink is rounded and Newton steps are possible (see
# kink_climb())
kink_env <- new.env(parent = emptyenv())
kink_env$width <- 0
soft_abs <- function(u) if (kink_env$width > 0) sqrt(u * u + kink_env$width^2) else abs(u)
with_soft_kinks <- function(width, expr) {
  old <- kink_env$width
  on.exit(kink_env$width <- old)
  kink_env$width <- width
  force(expr)
}

dist_table <- list(
  dnorm = list(
    logd = \(x, a) stats::dnorm(x, a$mean, a$sd, log = TRUE),
    cdf_log = \(x, a, lower) stats::pnorm(x, a$mean, a$sd, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rnorm(n, a$mean, a$sd),
    support = c(-Inf, Inf),
    center = \(a) a$mean
  ),
  dlnorm = list(
    logd = \(x, a) stats::dlnorm(x, a$meanlog, a$sdlog, log = TRUE),
    cdf_log = \(x, a, lower) stats::plnorm(x, a$meanlog, a$sdlog, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rlnorm(n, a$meanlog, a$sdlog),
    support = c(0, Inf),
    center = \(a) exp(a$meanlog)
  ),
  dgamma = list(
    logd = \(x, a) stats::dgamma(x, shape = a$shape, scale = a$scale, log = TRUE),
    cdf_log = \(x, a, lower) stats::pgamma(x, shape = a$shape, scale = a$scale, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rgamma(n, shape = a$shape, scale = a$scale),
    support = c(0, Inf),
    center = \(a) a$shape * a$scale
  ),
  # Inverse gamma: dinvgamma(shape, rate) of the IR; the scale in the density is 1 / rate (as in dist_spec of jaba.graph), that
  # is, 1 / x ~ Gamma(shape, rate = 1 / rate). The centre is the mode; the mean does not exist when shape <= 1
  dinvgamma = list(
    logd = \(x, a) {
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, stats::dgamma(1 / xp, shape = a$shape, rate = 1 / a$rate, log = TRUE) - 2 * log(xp), -Inf)
    },
    cdf_log = \(x, a, lower) {
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, stats::pgamma(1 / xp, shape = a$shape, rate = 1 / a$rate, lower.tail = !lower, log.p = TRUE),
        if (lower) -Inf else 0)
    },
    rand = \(n, a) 1 / stats::rgamma(n, shape = a$shape, rate = 1 / a$rate),
    support = c(0, Inf),
    center = \(a) (1 / a$rate) / (a$shape + 1)
  ),
  # Asymmetric Laplace (dald(mu, sigma, tau) of the IR, same as the Stan code of jaba.graph):
  # log tau (1 - tau) / sigma - rho_tau(u), u = (x - mu) / sigma, rho_tau(u) = (|u| + (2 tau - 1) u) / 2.
  # tau = 0.5 is Laplace(mu, 2 sigma), and this is what double_exponential() is
  dald = list(
    logd = \(x, a) {
      u <- (x - a$mu) / a$sigma
      log(a$tau) + log1p(-a$tau) - log(a$sigma) - 0.5 * (soft_abs(u) + (2 * a$tau - 1) * u)
    },
    cdf = \(x, a) {
      u <- (x - a$mu) / a$sigma
      ifelse(u <= 0, a$tau * exp((1 - a$tau) * u), 1 - (1 - a$tau) * exp(-a$tau * u))
    },
    rand = \(n, a) {
      p <- stats::runif(n)
      u <- ifelse(p <= a$tau, log(p / a$tau) / (1 - a$tau), -log((1 - p) / (1 - a$tau)) / a$tau)
      a$mu + a$sigma * u
    },
    support = c(-Inf, Inf),
    center = \(a) a$mu
  ),
  dexp = list(
    logd = \(x, a) stats::dexp(x, a$rate, log = TRUE),
    cdf_log = \(x, a, lower) stats::pexp(x, a$rate, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rexp(n, a$rate),
    support = c(0, Inf),
    center = \(a) 1 / a$rate
  ),
  dbeta = list(
    logd = \(x, a) stats::dbeta(x, a$shape1, a$shape2, log = TRUE),
    cdf_log = \(x, a, lower) stats::pbeta(x, a$shape1, a$shape2, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rbeta(n, a$shape1, a$shape2),
    support = c(0, 1),
    center = \(a) a$shape1 / (a$shape1 + a$shape2)
  ),
  dunif = list(
    logd = \(x, a) stats::dunif(x, a$min, a$max, log = TRUE),
    cdf = \(x, a) stats::punif(x, a$min, a$max),
    rand = \(n, a) stats::runif(n, a$min, a$max),
    support = c(NA, NA),
    center = \(a) (a$min + a$max) / 2
  ),
  dt = list(
    logd = \(x, a) stats::dt((x - a$mu) / a$sigma, a$df, log = TRUE) - log(a$sigma),
    cdf_log = \(x, a, lower) stats::pt((x - a$mu) / a$sigma, a$df, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) a$mu + a$sigma * stats::rt(n, a$df),
    support = c(-Inf, Inf),
    center = \(a) a$mu
  ),
  dlogis = list(
    logd = \(x, a) stats::dlogis(x, a$location, a$scale, log = TRUE),
    cdf_log = \(x, a, lower) stats::plogis(x, a$location, a$scale, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rlogis(n, a$location, a$scale),
    support = c(-Inf, Inf),
    center = \(a) a$location
  ),
  dbern = list(
    logd = \(x, a) stats::dbinom(x, 1, clamp_prob(a$prob), log = TRUE),
    rand = \(n, a) stats::rbinom(n, 1, a$prob),
    support = c(0, 1)
  ),
  dbin = list(
    logd = \(x, a) stats::dbinom(x, a$size, clamp_prob(a$prob), log = TRUE),
    rand = \(n, a) stats::rbinom(n, a$size, a$prob),
    support = c(0, Inf)
  ),
  dpois = list(
    logd = \(x, a) stats::dpois(x, a$lambda, log = TRUE),
    rand = \(n, a) stats::rpois(n, a$lambda),
    support = c(0, Inf)
  ),
  # Negative binomial (prob = phi / (phi + mu) and size = phi in the IR)
  dnegbin = list(
    logd = \(x, a) stats::dnbinom(x, size = a$size, prob = a$prob, log = TRUE),
    rand = \(n, a) stats::rnbinom(n, size = a$size, prob = a$prob),
    support = c(0, Inf)
  ),
  # Zero-inflated Poisson: a structural zero with probability zi
  dzipois = list(
    logd = \(x, a) {
      pois <- log1p(-a$zi) + stats::dpois(x, a$lambda, log = TRUE)
      ifelse(x == 0, log(a$zi + (1 - a$zi) * exp(-a$lambda)), pois)
    },
    rand = \(n, a) ifelse(stats::runif(n) < a$zi, 0, stats::rpois(n, a$lambda)),
    support = c(0, Inf)
  ),
  dweib = list(
    # stats::dweibull(log = TRUE) is -Inf + Inf when the shape is very large, so compute directly on the log scale
    logd = \(x, a) {
      z <- a$shape * (log(ifelse(x > 0, x, 1)) - log(a$scale))
      ifelse(x > 0, log(a$shape) - log(ifelse(x > 0, x, 1)) + z - exp(z), stats::dweibull(x, a$shape, a$scale, log = TRUE))
    },
    cdf_log = \(x, a, lower) stats::pweibull(x, a$shape, a$scale, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rweibull(n, a$shape, a$scale),
    support = c(0, Inf),
    center = \(a) a$scale * log(2)^(1 / a$shape)
  ),
  # sinh-arcsinh (Jones & Pewsey 2009)
  dshash = list(
    logd = \(x, a) {
      z <- (x - a$mu) / a$sigma
      u <- a$tau * asinh(z) - a$nu
      log(a$tau) - log(a$sigma) - 0.5 * log(2 * pi) + abs(u) + log1p(exp(-2 * abs(u))) - log(2) - 0.5 * log1p(z^2) - 0.5 * sinh(u)^2
    },
    cdf = \(x, a) stats::pnorm(sinh(a$tau * asinh((x - a$mu) / a$sigma) - a$nu)),
    rand = \(n, a) a$mu + a$sigma * sinh((asinh(stats::rnorm(n)) + a$nu) / a$tau),
    support = c(-Inf, Inf),
    center = \(a) a$mu + a$sigma * sinh(a$nu / a$tau)
  ),
  # PC prior (Simpson et al. 2017): P(sd > u) = alpha. dpc_prec is the density of the precision 1 / sd^2
  dpc_sd = list(
    logd = \(x, a) stats::dexp(x, -log(a$alpha) / a$u, log = TRUE),
    cdf_log = \(x, a, lower) stats::pexp(x, -log(a$alpha) / a$u, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rexp(n, -log(a$alpha) / a$u),
    support = c(0, Inf),
    center = \(a) a$u / -log(a$alpha)
  ),
  dpc_prec = list(
    logd = \(x, a) {
      lambda <- -log(a$alpha) / a$u
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, log(lambda / 2) - 1.5 * log(xp) - lambda / sqrt(xp), -Inf)
    },
    cdf = \(x, a) ifelse(x > 0, exp(log(a$alpha) / a$u / sqrt(pmax(x, 0))), 0),
    rand = \(n, a) stats::rexp(n, -log(a$alpha) / a$u)^-2,
    support = c(0, Inf),
    center = \(a) (log(a$alpha) / a$u)^2
  ),
  dflat = list(
    logd = \(x, a) rep(0, length(x)),
    support = c(-Inf, Inf),
    center = \(a) 0
  ),
  dhalfflat = list(
    logd = \(x, a) ifelse(x > 0, 0, -Inf),
    support = c(0, Inf),
    center = \(a) 1
  )
)

# A probability written as a general expression (not logit = or probit =) can be numerically exactly 0 or 1, for example
# 1 - exp(-exp(eta)).
# The log-likelihood is then -Inf, numerical derivatives give NaN, and the Newton steps of ECM and the proposals of MH
# stay where they are.
# Probabilities within [0, 1] are brought into [eps, 1 - eps] (eps is 2.2e-16, as GDINA and mirt do); those outside
# [0, 1] are still errors
clamp_prob <- function(p) {
  eps <- .Machine$double.eps
  # Almost never needed: first decide by the minimum and maximum (with NA, go on below)
  if (length(p) > 0L && !anyNA(p) && min(p) >= eps && max(p) <= 1 - eps) return(p)
  low <- !is.na(p) & p >= 0 & p < eps
  high <- !is.na(p) & p <= 1 & p > 1 - eps
  if (any(low)) p[low] <- eps
  if (any(high)) p[high] <- 1 - eps
  p
}

dist_entry <- function(dist) {
  entry <- dist_table[[dist]] %||% jaba.graph::registered_distributions()[[dist]]
  if (is.null(entry)) stop(sprintf("jaba: the distribution %s() is not available; `?jaba.rcpp::ecm` lists the distributions", dist), call. = FALSE)
  entry
}

# The log density of each row of declaration k. The logit / probit families are computed directly from eta, which is
# numerically more stable than from prob.
# For a truncated declaration the probability of the truncation interval is subtracted (the parameters may be estimated,
# so this term cannot be left out)
decl_loglik <- function(cm, k, values) {
  vec <- vec_decl_loglik(cm, k, values)
  if (!is.null(vec)) return(vec)
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  x <- decl_target(cm, k, values)
  if (fam$type == "logit") {
    eta <- eval_decl(cm, k, fam$eta, values)
    size <- eval_decl(cm, k, fam$size, values)
    softplus <- pmax(eta, 0) + log1p(exp(-abs(eta)))
    return(lchoose(size, x) + x * eta - size * softplus)
  }
  if (fam$type == "probit") {
    eta <- eval_decl(cm, k, fam$eta, values)
    return(stats::pnorm(ifelse(x > 0.5, eta, -eta), log.p = TRUE))
  }
  args <- decl_args(cm, k, values)
  entry <- dist_entry(d$dist)
  out <- entry$logd(x, args)
  if (d$truncated) {
    b <- decl_bounds(cm, k, values)
    inside <- x >= b$lower & x <= b$upper
    out <- ifelse(inside, out - log_trunc_mass(entry, b, args), -Inf)
  }
  out
}

# Draws the rows of declaration k from the distribution (with truncation, by the inverse function or by rejection)
decl_simulate <- function(cm, k, values) {
  vec <- vec_decl_simulate(cm, k, values)
  if (!is.null(vec)) return(vec)
  d <- cm$ir$decls[[k]]
  if (d$target %in% names(cm$ordered) && !ordered_exchangeable(cm, k, values)) return(ordered_simulate(cm, k, values))
  decl_draw(cm, k, values)
}

# Draws each row independently, without looking at ordered()
decl_draw <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- decl_args(cm, k, values)
  n <- d$n_rows
  if (!d$truncated) return(dist_entry(d$dist)$rand(n, args))
  b <- decl_bounds(cm, k, values)
  if (d$dist == "dnorm") {
    return(.draw_tgauss(1 / args$sd^2, args$mean / args$sd^2, b$lower, b$upper))
  }
  out <- rep(NA_real_, n)
  for (tries in 1:10000) {
    todo <- which(is.na(out))
    if (length(todo) == 0) break
    sub_args <- lapply(args, \(a) a[todo])
    x <- dist_entry(d$dist)$rand(length(todo), sub_args)
    ok <- x >= b$lower[todo] & x <= b$upper[todo]
    out[todo[ok]] <- x[ok]
  }
  out
}

# Writes back to the variable: the values of the rows of declaration k go into the left-hand variable
put_decl <- function(cm, k, values, x) {
  target <- cm$ir$decls[[k]]$target
  values[[target]][cm$def_elems[[k]]] <- x
  values
}

# Starting values: in the order of the declarations, use the centre of the prior (moved into the truncation interval when
# truncated); without a centre, draw once from the prior
initial_values <- function(cm, values, inits) {
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% cm$est_vars) next
    if (!is.null(inits[[d$target]])) next
    # Dirichlet starts from the prior mean, class variables are drawn once from the prior
    if (d$dist == "ddirch") {
      a <- ddirch_alpha(cm, k, values)
      for (e in ddirch_rows(cm, k)) values[[d$target]][e] <- a[e] / sum(a[e])
      next
    }
    if (d$dist %in% c("dmnorm", mat_dists)) {
      values <- put_decl(cm, k, values, mvn_initial(cm, k, values))
      next
    }
    if (is_cat_dist(d$dist)) {
      values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
      next
    }
    args <- decl_args(cm, k, values)
    entry <- dist_entry(d$dist)
    x <- if (is.null(entry$center)) decl_simulate(cm, k, values) else rep_len(entry$center(args), d$n_rows)
    # The 0, 1 and K of discrete variables lie at the ends of the range and are not moved
    if (is_discrete_var(cm, d$target)) {
      values <- put_decl(cm, k, values, x)
      next
    }
    r <- decl_range(cm, k, values, args)
    width <- pmax(pmin(r$hi - r$lo, 2), 0)
    x <- ifelse(x <= r$lo, r$lo + width / 2, x)
    x <- ifelse(x >= r$hi, r$hi - width / 2, x)
    values <- put_decl(cm, k, values, x)
  }
  values
}

# The range of possible values of each row: the intersection of the distribution's own range, the two ends of uniform()
# and lower / upper.
# Stop when the bounds are known numbers and the range is empty
decl_range <- function(cm, k, values, args = decl_args(cm, k, values)) {
  d <- cm$ir$decls[[k]]
  s <- dist_entry(d$dist)$support
  lo0 <- rep(if (is.na(s[1])) -Inf else s[1], d$n_rows)
  hi0 <- rep(if (is.na(s[2])) Inf else s[2], d$n_rows)
  if (d$dist == "dunif") {
    lo0 <- args$min
    hi0 <- args$max
  }
  b <- if (d$truncated) decl_bounds(cm, k, values) else list(lower = -Inf, upper = Inf)
  lo <- pmax(lo0, b$lower)
  hi <- pmin(hi0, b$upper)
  rhs <- as.list(d$rhs)
  read <- unlist(lapply(c(list(rhs$lower_, rhs$upper_), if (d$dist == "dunif") jaba.graph::ir_dist_args(d)), all.vars))
  bad <- which(!(lo < hi))
  if (length(bad) > 0 && !any(read %in% cm$est_vars)) {
    i <- bad[1]
    e <- cm$elem_of_row[[k]][i]
    own <- if (d$dist == "dunif") sprintf("uniform(%g, %g)", lo0[i], hi0[i]) else sprintf("%s allows values from %g to %g", dist_label(d$dist), lo0[i], hi0[i])
    stop(sprintf("jaba: `%s` has no possible value at element %d: %s%s. The lower bound must be below the upper bound", d$target, e, own,
      if (d$truncated) sprintf(", and the bounds are %g and %g", rep_len(b$lower, d$n_rows)[i], rep_len(b$upper, d$n_rows)[i]) else ""),
      call. = FALSE)
  }
  list(lo = lo, hi = hi)
}

# Starting values given by the user must lie within the range of each element (on the bound is allowed; elements fixed by
# fix() are not looked at)
check_start <- function(cm, values, vars = cm$est_vars, what = "starting value") {
  for (v in intersect(vars, cm$est_vars)) {
    k <- defining_decl(cm, v)[1]
    d <- cm$ir$decls[[k]]
    if (!d$dist %in% names(dist_table) || is_discrete_var(cm, v)) next
    s <- elem_support(cm, k)
    x <- as.numeric(values[[v]])
    lo <- rep_len(sup_side(s, 1), length(x))
    hi <- rep_len(sup_side(s, 2), length(x))
    tol <- 1e-8 * pmax(1, abs(x))
    bad <- which(free_mask(cm, v, length(x)) & (x < lo - tol | x > hi + tol))
    if (length(bad) == 0) next
    i <- bad[1]
    stop(sprintf("jaba: the %s of %s is %g, outside its range from %g to %g. Give a value inside the range", what,
      sprintf("`%s`", elem_names(v, length(x), cm)[i]), x[i], lo[i], hi[i]), call. = FALSE)
  }
  invisible(TRUE)
}


# ---- Substitution of deterministic declarations --------------------------------------

# Elementwise functions: when an argument becomes a stretch, the result is that of each element computed by itself and
# joined together
elementwise_funs <- c("+", "-", "*", "/", "^", "pow", "(", "[", ":", "exp", "log", "sqrt", "abs", "log1p", "expm1",
  "ilogit", "expit", "logit", "phi", "iprobit", "probit", "ifelse", "==", "!=", "<", ">", "<=", ">=", "&", "|", "!",
  "sin", "cos", "tan", "tanh", "atan", "floor", "round", "step", "lgamma", "gamma", "digamma", "plogis", "qlogis",
  "pnorm", "qnorm")

call_heads <- function(e) {
  if (!is.call(e)) return(character())
  c(if (is.name(e[[1]])) as.character(e[[1]]) else "", unlist(lapply(as.list(e)[-1], \(a) {
    if (identical(a, quote(expr = ))) character() else call_heads(a)
  })))
}

# Removes deterministic declarations such as `for (i ...) for (j ...) x[i, j] <- rhs` from the code and substitutes them
# into the later expressions that read them: x[e1, e2] becomes rhs (with i, j replaced by e1, e2). The planner then sees
# only stochastic declarations; for example, after
# mastery <- prod(alpha[person, ]^Q[item, ]) of the DINA is substituted into y, one row of y directly reads several
# attributes of the same person
# When a stretch is read (lw[1:3]), an elementwise expression can be substituted for the whole stretch. An expression
# with a function such as a sum (the inprod(X[k, ], g) of X %*% g) cannot: substituting the whole stretch would add the K
# elements into one number. Then it is substituted element by element and joined with c()
inline_determ <- function(code, data = list()) {
  stmts <- as.list(code)[-1]
  defs <- list()
  loops <- character()
  data_env <- list2env(as.list(data), parent = baseenv())
  slice_values <- function(a) {
    if (any(all.vars(a) %in% loops)) return(NULL)
    x <- tryCatch(eval(a, data_env), error = function(e) NULL)
    if (is.numeric(x) && length(x) > 1) as.integer(x) else NULL
  }
  subst_slices <- function(name, d, args) {
    ragged <- vapply(args, \(a) ":" %in% all.names(a) && any(all.vars(a) %in% loops), logical(1))
    slices <- lapply(args, slice_values)
    is_slice <- !vapply(slices, is.null, logical(1))
    whole <- all(call_heads(d$rhs) %in% elementwise_funs)
    if (any(ragged) && (!whole || sum(ragged | is_slice) > 1)) {
      stop(sprintf("jaba: `%s` is read over a range that changes from row to row, and it sums over other variables. Read a range of fixed length",
        name), call. = FALSE)
    }
    if (!any(is_slice) || (whole && sum(is_slice) == 1)) return(NULL)
    grid <- expand.grid(slices[is_slice])
    parts <- lapply(seq_len(nrow(grid)), \(r) {
      args[is_slice] <- as.list(as.integer(grid[r, ]))
      replace_vars(d$rhs, stats::setNames(args, d$idx))
    })
    as.call(c(as.name("c"), parts))
  }
  replace_vars <- function(e, env) {
    if (is.name(e)) {
      nm <- as.character(e)
      return(if (nm %in% names(env)) env[[nm]] else e)
    }
    if (!is.call(e)) return(e)
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- replace_vars(e[[i]], env)
    }
    e
  }
  subst_expr <- function(e) {
    if (is.name(e)) {
      nm <- as.character(e)
      if (!is.null(defs[[nm]]) && length(defs[[nm]]$idx) == 0) return(defs[[nm]]$rhs)
      return(e)
    }
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && !is.null(defs[[as.character(e[[2]])]])) {
      d <- defs[[as.character(e[[2]])]]
      args <- lapply(as.list(e)[-(1:2)], subst_expr)
      if (any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
        stop(sprintf("jaba: empty slice on deterministic declaration `%s` is not supported", as.character(e[[2]])),
          call. = FALSE)
      }
      if (length(args) != length(d$idx)) {
        stop(sprintf("jaba: `%s` is a deterministic declaration read with a different number of indices",
          as.character(e[[2]])), call. = FALSE)
      }
      parts <- subst_slices(as.character(e[[2]]), d, args)
      if (!is.null(parts)) return(parts)
      env <- stats::setNames(args, d$idx)
      return(replace_vars(d$rhs, env))
    }
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- subst_expr(e[[i]])
    }
    e
  }
  out <- list()
  for (st in stmts) {
    body <- st
    loops <- character()
    repeat {
      while (is.call(body) && identical(body[[1]], as.name("{")) && length(body) == 2) body <- body[[2]]
      if (is.call(body) && identical(body[[1]], as.name("for"))) {
        loops <- c(loops, as.character(body[[2]]))
        body <- body[[4]]
      } else {
        break
      }
    }
    if (is.call(body) && identical(body[[1]], as.name("<-"))) {
      lhs <- body[[2]]
      if (is.name(lhs)) {
        defs[[as.character(lhs)]] <- list(idx = character(), rhs = subst_expr(body[[3]]))
        next
      }
      idx <- as.list(lhs)[-(1:2)]
      if (identical(lhs[[1]], as.name("[")) && all(vapply(idx, is.name, logical(1))) &&
        setequal(vapply(idx, as.character, ""), loops) && length(idx) == length(loops)) {
        defs[[as.character(lhs[[2]])]] <- list(idx = vapply(idx, as.character, ""), rhs = subst_expr(body[[3]]))
        next
      }
      stop(sprintf("jaba: deterministic declaration of `%s` must index its loop variables directly",
        deparse1(lhs)), call. = FALSE)
    }
    out[[length(out) + 1]] <- subst_expr(st)
  }
  as.call(c(as.name("{"), out))
}


# ---- Link functions that switch by class ----------------------------------------------

# prob = m * ilogit(a) + (1 - m) * ilogit(b) of a Bernoulli or binomial, where m consists only of discrete variables and
# data, is rewritten as ilogit(m * a + (1 - m) * b). When m is 0 or 1 the two are exactly equal (DINA, DINO, mixture
# Rasch); after rewriting, a and b are logit-affine given the class, and normal blocks can use Pólya–Gamma conjugacy.
# Whether m really takes only 0 or 1 is checked numerically by check_switches() after compilation
switch_links <- function(code, data_names) {
  stmts <- as.list(code)[-1]
  discrete <- character()
  for (st in stmts) {
    body <- st
    while (is.call(body) && identical(body[[1]], as.name("for"))) body <- body[[4]]
    if (is.call(body) && identical(body[[1]], as.name("~")) && is.call(body[[3]]) &&
      as.character(body[[3]][[1]]) %in% c("dbern", "dcat", "dcatlogit")) {
      lhs <- body[[2]]
      discrete <- c(discrete, as.character(if (is.name(lhs)) lhs else lhs[[2]]))
    }
  }
  strip <- function(e) {
    while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
    e
  }
  link_name <- function(e) {
    e <- strip(e)
    if (is.call(e) && as.character(e[[1]]) %in% c("ilogit", "expit", "phi", "iprobit")) as.character(e[[1]]) else NULL
  }
  # One term w * L(x): returns list(w, link, x)
  term <- function(e) {
    e <- strip(e)
    if (!is.call(e) || !identical(e[[1]], as.name("*"))) return(NULL)
    for (o in list(c(2, 3), c(3, 2))) {
      ln <- link_name(e[[o[2]]])
      if (!is.null(ln)) return(list(w = strip(e[[o[1]]]), link = ln, x = strip(e[[o[2]]])[[2]]))
    }
    NULL
  }
  one_minus <- function(e, w) {
    e <- strip(e)
    is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 3 && identical(e[[2]], 1) &&
      identical(strip(e[[3]]), w)
  }
  switches <- list()
  rewrite <- function(st, loops = character()) {
    if (!is.call(st)) return(st)
    if (identical(st[[1]], as.name("for"))) {
      st[[4]] <- rewrite(st[[4]], c(loops, as.character(st[[2]])))
      return(st)
    }
    if (!identical(st[[1]], as.name("~")) || !is.call(st[[3]]) ||
      !as.character(st[[3]][[1]]) %in% c("dbern", "dbin")) {
      return(st)
    }
    dist <- st[[3]]
    pr <- strip(dist$prob)
    if (is.null(pr) || !is.call(pr) || !identical(pr[[1]], as.name("+")) || length(pr) != 3) return(st)
    t1 <- term(pr[[2]])
    t2 <- term(pr[[3]])
    if (is.null(t1) || is.null(t2) || t1$link != t2$link) return(st)
    if (one_minus(t2$w, t1$w)) {
      w <- t1$w; a <- t1$x; b <- t2$x
    } else if (one_minus(t1$w, t2$w)) {
      w <- t2$w; a <- t2$x; b <- t1$x
    } else {
      return(st)
    }
    if (length(setdiff(all.vars(w), c(data_names, discrete, loops))) > 0) return(st)
    # The switching weight must read at least one discrete variable or 0/1 data variable (constant weights, as in
    # 0.3 * ilogit(a) + (1 - 0.3) * ilogit(b), are not rewritten)
    if (length(intersect(all.vars(w), c(data_names, discrete))) == 0) return(st)
    dist$prob <- call(t1$link, call("+", call("*", w, a), call("*", call("-", 1, w), b)))
    st[[3]] <- dist
    lhs <- st[[2]]
    switches[[length(switches) + 1]] <<- list(target = as.character(if (is.name(lhs)) lhs else lhs[[2]]), w = w)
    st
  }
  out <- lapply(stmts, rewrite)
  list(code = as.call(c(as.name("{"), out)), switches = switches)
}

# The switching weight m must be 0 or 1 at the starting values and at a few sets of random discrete values; otherwise the
# rewriting does not hold
check_switches <- function(cm) {
  if (length(cm$switches) == 0) return(invisible())
  disc <- Filter(\(k) cm$ir$decls[[k]]$type == "stoch" && cm$ir$decls[[k]]$dist %in% c("dbern", "dcat", "dcatlogit"),
    seq_along(cm$ir$decls))
  states <- list(cm$values)
  for (r in 1:3) {
    v <- cm$values
    for (k in disc) {
      d <- cm$ir$decls[[k]]
      x <- v[[d$target]]
      n_lv <- if (d$dist == "dbern") 2L else ncol(cat_prob_matrix(cm, k, cm$values))
      x[] <- if (d$dist == "dbern") stats::rbinom(length(x), 1, 0.5) else sample.int(max(2L, n_lv), length(x), TRUE)
      v[[d$target]] <- x
    }
    states[[length(states) + 1]] <- v
  }
  for (sw in cm$switches) {
    k <- which(vapply(cm$ir$decls, \(d) d$target == sw$target && d$type == "stoch", logical(1)))
    for (v in states) {
      m <- eval_decl(cm, k, sw$w, v)
      if (any(abs(m) > 1e-12 & abs(m - 1) > 1e-12)) {
        stop(sprintf("jaba: the mixing weight `%s` in `%s` is not always 0 or 1", deparse1(sw$w), sw$target),
          call. = FALSE)
      }
    }
  }
  invisible()
}


# Evaluation environment: the parameter values go into a child environment, the data into the parent environment made when
# the model was built (so the data need not be copied each time)
eval_env <- function(cm, values) {
  list2env(values, parent = cm$input_env)
}


# ---- The graph of the declarations -------------------------------------------------

#' @export
print.jaba_cond <- function(x, ...) {
  n <- lengths(x$values[x$est_vars])
  held <- vapply(names(n), \(v) sum(!is.na(x$held[[v]]$values)), numeric(1))
  cat(sprintf("jaba model: %d unknown variables (%d elements)\n", length(n), as.integer(sum(n) - sum(held))))
  if (length(n) > 0) cat(paste0("  ", names(n), ": ", n, ifelse(held > 0, sprintf(" (%d fixed)", as.integer(held)), ""), collapse = "\n"), "\n", sep = "")
  whole <- held_whole(x)
  if (length(whole) > 0) cat(paste0("  ", names(whole), ": ", lengths(whole), " (all fixed)", collapse = "\n"), "\n", sep = "")
  print_held(x)
  if (!is.null(x$cml)) cat(sprintf("  conditioned out: %s\n", paste(x$cml$excluded, collapse = ", ")))
  invisible(x)
}

# ---- fix() and ordered() ---------------------------------------------------------------

# fix(): the values of partly fixed variables are in cm$fixed (NA is free, see R/held.R). Fixed elements always keep their
# original value: MH does not propose them, the CM steps do not move them, and after an exact draw they are put back
# (allowed only for blocks whose elements are conditionally independent of each other)
enforce_fixed <- function(cm, values) {
  for (v in names(cm$fixed)) {
    fx <- cm$fixed[[v]]
    hit <- !is.na(fx)
    values[[v]][hit] <- fx[hit]
  }
  values
}

# The density of ordered() is the prior of each element times the condition "increasing"; it is not divided by the
# probability of being increasing. When the elements of the same stretch have the same prior, this probability is 1 / K!
# and does not depend on the hyperparameters; when the priors differ it changes with the hyperparameters, and their
# posterior then differs from that of the normalised form.
# ordered_exchangeable(): the elements of the same stretch have the same prior
ordered_exchangeable <- function(cm, k, values = distinct_hypers(cm, k)) {
  d <- cm$ir$decls[[k]]
  slice <- cm$ordered[[d$target]]$slice
  if (is.null(slice)) return(TRUE)
  g <- slice[cm$elem_of_row[[k]]]
  exprs <- c(jaba.graph::ir_dist_args(d), Filter(Negate(is.null), as.list(d$rhs)[c("lower_", "upper_")]))
  all(vapply(exprs, \(e) {
    x <- eval_decl(cm, k, e, values)
    all(vapply(split(x, g), \(z) all(is.finite(z) | z == z[1]) && (max(z) == min(z) || max(z) - min(z) < 1e-12), logical(1)))
  }, logical(1)))
}

# Replace the hyperparameters read by the prior with generic values (starting values are often 0, and mu * x[i] would
# show no difference)
distinct_hypers <- function(cm, k) {
  values <- cm$values
  d <- cm$ir$decls[[k]]
  for (v in intersect(setdiff(all.vars(d$rhs), d$target), cm$est_vars)) {
    if (!is_discrete_var(cm, v)) values[[v]][] <- values[[v]] + 0.3 + 0.1 * seq_along(values[[v]])
  }
  values
}

ordered_reads_unknown <- function(cm, k) {
  expr_reads_free_est(cm, c(jaba.graph::ir_dist_args(cm$ir$decls[[k]]), as.list(cm$ir$decls[[k]]$rhs)[c("lower_", "upper_")]))
}

ordered_simulate <- function(cm, k, values) {
  v <- cm$ir$decls[[k]]$target
  if (ordered_reads_unknown(cm, k)) {
    stop(sprintf(paste("jaba: `%s` cannot be simulated from its prior: its elements have different priors with unknown parameters,",
      "and the ordered() density is not divided by the probability of the order"), v), call. = FALSE)
  }
  e <- cm$elem_of_row[[k]]
  slice <- cm$ordered[[v]]$slice[e]
  out <- decl_draw(cm, k, values)
  for (tries in 1:10000) {
    o <- order(slice, e)
    bad <- unique(slice[o][-1][diff(slice[o]) == 0 & diff(out[o]) <= 0])
    if (length(bad) == 0) return(out)
    new <- decl_draw(cm, k, values)
    out[slice %in% bad] <- new[slice %in% bad]
  }
  stop(sprintf("jaba: draws of `%s` from its prior are almost never in increasing order", v), call. = FALSE)
}

warn_ordered <- function(cm) {
  for (v in names(cm$ordered)) {
    k <- defining_decl(cm, v)
    if (!ordered_reads_unknown(cm, k) || ordered_exchangeable(cm, k)) next
    warning(sprintf(paste("jaba: the elements of `%s` have different priors with unknown parameters. The ordered() density is not divided",
      "by the probability of the order, so these parameters are pulled towards values that make the order likely"), v),
      call. = FALSE)
  }
}

free_mask <- function(cm, v, n) {
  fx <- cm$fixed[[v]]
  if (is.null(fx)) return(rep(TRUE, n))
  is.na(as.vector(fx))
}

# ordered(): strictly increasing along axis. Supports 1D vectors, bounded (positive) priors and fix() anchors
start_ordered <- function(cm, values, inits) {
  for (v in names(cm$ordered)) {
    if (!is.null(inits[[v]])) next
    x <- values[[v]]
    ord <- cm$ordered[[v]]
    k <- defining_decl(cm, v)
    s <- block_support(cm, k)
    fx <- cm$fixed[[v]]
    slices <- split(seq_along(x), ord$slice)
    for (idx in slices) {
      sv <- x[idx]
      in_sup <- all(sv > s[1] & sv < s[2])
      if (in_sup && (length(sv) <= 1 || all(diff(sv) > 0))) next
      L <- length(sv)
      fslice <- if (is.null(fx)) rep(NA_real_, L) else as.vector(fx)[idx]
      base_grid <- if (is.finite(s[1]) && is.finite(s[2])) {
        s[1] + (s[2] - s[1]) * seq_len(L) / (L + 1)
      } else if (is.finite(s[1])) {
        s[1] + seq(0.5, by = 0.5, length.out = L)
      } else if (is.finite(s[2])) {
        s[2] - rev(seq(0.5, by = 0.5, length.out = L))
      } else {
        seq(-1, 1, length.out = L)
      }
      anch <- which(!is.na(fslice))
      if (length(anch) == 1) {
        pos <- anch[1]
        step <- 0.5
        cand <- fslice[pos] + (seq_len(L) - pos) * step
        if (all(cand > s[1] & cand < s[2])) base_grid <- cand
      } else if (length(anch) > 1) {
        base_grid[anch] <- fslice[anch]
        if (anch[1] > 1) base_grid[seq_len(anch[1] - 1)] <- fslice[anch[1]] - rev(seq_len(anch[1] - 1)) * 0.5
        if (anch[length(anch)] < L) {
          tail_n <- L - anch[length(anch)]
          base_grid[(anch[length(anch)] + 1):L] <- fslice[anch[length(anch)]] + seq_len(tail_n) * 0.5
        }
        for (m in seq_len(length(anch) - 1)) {
          i1 <- anch[m]; i2 <- anch[m + 1]
          if (i2 > i1 + 1) base_grid[(i1 + 1):(i2 - 1)] <- seq(fslice[i1], fslice[i2], length.out = i2 - i1 + 1)[-c(1, i2 - i1 + 1)]
        }
      }
      x[idx] <- base_grid
    }
    # The bounds differ between elements: take increasing points between the increasing lower and upper bounds
    box <- elem_support(cm, k)
    if (is.matrix(box)) {
      for (idx in slices) {
        if (all(x[idx] > box[idx, 1] & x[idx] < box[idx, 2])) next
        L <- length(idx)
        lo <- cummax(box[idx, 1])
        hi <- rev(cummin(rev(box[idx, 2])))
        if (any(lo >= hi)) {
          stop(sprintf("jaba: no increasing values of `%s` lie inside the bounds of all its elements", v), call. = FALSE)
        }
        at <- c(0, lo[is.finite(lo)], hi[is.finite(hi)])
        lo[lo == -Inf] <- min(at) - L / 2
        hi[hi == Inf] <- max(at) + L / 2
        x[idx] <- lo + (hi - lo) * seq_len(L) / (L + 1)
      }
    }
    values[[v]] <- x
  }
  values
}

# Whether each unit violates ordered(): the target of a unit that does is -Inf
order_penalty <- function(cm, b, x) {
  ord <- cm$ordered[[b$var]]
  out <- numeric(b$n_unit %||% b$n_elem)
  if (is.null(ord)) return(out)
  bad <- !(x[ord$hi] > x[ord$lo])
  bad[is.na(bad)] <- TRUE
  if (any(bad)) {
    e <- which(ord$slice %in% ord$slice[ord$lo[bad]])
    out[if (is.null(b$unit)) e else unique(b$unit[e])] <- -Inf
  }
  out
}

# The pairs of elements of ordered() that are adjacent along axis (lo < hi) and the stretch each element belongs to,
# computed only once
order_pairs <- function(x, ord) {
  dims <- dim(x) %||% length(x)
  axis <- ord$axis %||% length(dims)
  at <- arrayInd(seq_along(x), dims)
  key <- if (length(dims) == 1) rep("", length(x)) else apply(at[, -axis, drop = FALSE], 1, paste, collapse = ",")
  slice <- match(key, unique(key))
  step <- prod(dims[seq_len(axis - 1)])
  lo <- which(at[, axis] < dims[axis])
  utils::modifyList(as.list(ord), list(lo = lo, hi = lo + step, slice = slice))
}

# log(F(upper) - F(lower)) without underflow in either tail: for an interval above the median the upper tails 1 - F are
# subtracted instead. Uses cdf_log of the table of distributions when there is one (lower.tail / log.p of R); with
# cdf only, the plain difference. [["cdf"]]: $cdf would partially match cdf_log
log_trunc_mass <- function(entry, b, args) {
  if (is.null(entry$cdf_log)) {
    if (is.null(entry[["cdf"]])) stop("jaba: truncation (lower / upper) is not supported for custom distributions without a CDF", call. = FALSE)
    return(log(entry[["cdf"]](b$upper, args) - entry[["cdf"]](b$lower, args)))
  }
  lu <- entry$cdf_log(b$upper, args, TRUE)
  ll <- entry$cdf_log(b$lower, args, TRUE)
  uu <- entry$cdf_log(b$lower, args, FALSE)
  ul <- entry$cdf_log(b$upper, args, FALSE)
  # Lower tail: log(F(u) - F(l)) = lu + log1mexp(ll - lu); upper tail: log(S(l) - S(u)) = uu + log1mexp(ul - uu)
  log1mexp <- function(a) ifelse(a > -0.693, log(-expm1(a)), log1p(-exp(a)))
  low <- lu + log1mexp(ll - lu)
  up <- uu + log1mexp(ul - uu)
  ifelse(lu < uu, low, up)
}

# log-sum-exp of each row (when the whole row is -Inf, returns -Inf and not NaN)
row_logsumexp <- function(M) .node_posterior(dbl(M), FALSE)$log_marginal
