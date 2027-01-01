# Discrete class blocks: categorical latent variables, Dirichlet weights, Beta probabilities ----
#
# Three new blocks (shared by LCA, GMM and CDMs with binary attributes):
# - discrete: variables with a dcat, dcatlogit or dbern prior. The conditional distribution enumerates every
#   possible value (prior plus the log-likelihood of all child declarations) and is sampled exactly.
# - dirichlet: the prior is ddirch, and every declaration that reads it is dcat(prob = w) or
#   dcat(prob = p[item, ]). The conditional distribution of each probability vector (one entry of b$rows) is
#   Dirichlet(alpha + category counts), independent of one another.
# - beta: the prior is dbeta without truncation, and every declaration that reads it is dbern / dbin without a
#   link function, whose prob is this element itself. The conditional distribution is
#   Beta(a + Σy, b + Σ(n - y)).
#
# When a categorical variable appears in an index (p[item, cls[person]], mu[z[i]]), the element that a row reads
# depends on the current class. Such a child declaration is called a dynamic child declaration: child$elem is
# recomputed by child_at() at the current values.

# ---- Vector-valued distribution arguments (prob of dcat, alpha of ddirch) ----------------

# Expression expr of declaration k, one vector per row: returns an n_rows × K matrix.
# Computed only once when the expression contains no index variable
eval_rows_vec <- function(cm, k, expr, values, rows = seq_len(cm$ir$decls[[k]]$n_rows)) {
  d <- cm$ir$decls[[k]]
  env <- eval_env(cm, values)
  if (!any(all.vars(expr) %in% d$index_names)) {
    v <- as.numeric(eval(expr, list(), env))
    return(matrix(v, length(rows), length(v), byrow = TRUE))
  }
  rows <- lapply(rows, \(i) as.numeric(eval(expr, grid_row(cm, k, i), env)))
  do.call(rbind, rows)
}

# Loop variables of row i (a named list; grid is a matrix, and as.list() on it directly would lose the names)
grid_row <- function(cm, k, i) lapply(cm$grid_cols[[k]] %||% as.list(as.data.frame(cm$ir$decls[[k]]$grid)), `[`, i)

# Category probabilities of each row of dcat / dcatlogit (n_rows × K)
cat_prob_matrix <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.graph::ir_dist_args(d)
  if (d$dist == "dcat") {
    p <- eval_decl_mat(cm, k, args$prob, values)
    return(p / rowSums(p))
  }
  z <- eval_decl_mat(cm, k, args$z, values)
  z <- z - apply(z, 1, max)
  exp(z) / rowSums(exp(z))
}

# Probability vector defined by each row of declaration k (linear indices of the elements, ordered by category)
ddirch_rows <- function(cm, k) cm$row_elems[[k]] %||% list(cm$def_elems[[k]])

# alpha of each element, in the order of the elements (p[j, ] ~ dirichlet(...) has one alpha vector per row)
ddirch_alpha <- function(cm, k, values) {
  a <- eval_decl_mat(cm, k, jaba.graph::ir_dist_args(cm$ir$decls[[k]])$alpha, values)
  by_elem(a, ddirch_rows(cm, k), length(values[[cm$ir$decls[[k]]$target]]))
}

# Turns a rows × categories matrix into a vector in the order of the elements
by_elem <- function(a, rows, n) {
  out <- numeric(n)
  for (r in seq_along(rows)) out[rows[[r]]] <- a[r, ]
  out
}

# Probability vectors in the block. A block with only one vector may have no rows
simplex_rows <- function(b) b$rows %||% list(seq_len(b$n_elem))

# The variable has several probability vectors (rows lists only those that are not fixed)
many_simplex <- function(b) length(simplex_rows(b)) > 1 || length(simplex_rows(b)[[1]]) < b$n_elem

# Divides each probability vector by its own sum. Those with sum 0 (items without data under ml) keep their
# value in old
simplex_normalize <- function(b, num, old) {
  out <- as.numeric(old)
  for (e in simplex_rows(b)) if (sum(num[e]) > 0) out[e] <- num[e] / sum(num[e])
  out
}

is_cat_dist <- function(dist) dist %in% c("dcat", "dcatlogit")

# Log density and sampling of declaration k: the special cases of vector-valued distributions (decl_loglik() and
# decl_simulate() ask here first)
vec_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist %in% c("dmnorm", mat_dists)) return(mvn_decl_loglik(cm, k, values))
  if (is_ordinal_dist(d$dist)) return(ordinal_decl_loglik(cm, k, values))
  if (d$dist == "dcatlogit") {
    z <- eval_decl_mat(cm, k, jaba.graph::ir_dist_args(d)$z, values)
    return(.cat_loglik(z, dbl(decl_target(cm, k, values))))
  }
  if (is_cat_dist(d$dist)) {
    p <- cat_prob_matrix(cm, k, values)
    x <- decl_target(cm, k, values)
    ok <- !is.na(x) & x >= 1 & x <= ncol(p) & x == round(x)
    out <- rep(-Inf, d$n_rows)
    out[ok] <- log(p[cbind(which(ok), x[ok])])
    return(out)
  }
  if (d$dist == "ddirch") {
    a_mat <- eval_rows_vec(cm, k, jaba.graph::ir_dist_args(d)$alpha, values)
    rows <- ddirch_rows(cm, k)
    return(vapply(seq_along(rows), \(r) {
      a <- as.numeric(a_mat[r, ])
      x <- values[[d$target]][rows[[r]]]
      if (any(is.na(x)) || any(x < 0) || any(x == 0 & a < 1) || abs(sum(x) - 1) > 1e-8) return(-Inf)
      if (any(x == 0 & a > 1)) return(-Inf)
      lgamma(sum(a)) - sum(lgamma(a)) + sum(ifelse(a == 1, 0, (a - 1) * log(pmax(x, .Machine$double.xmin))))
    }, numeric(1)))
  }
  NULL
}

vec_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist %in% c("dmnorm", mat_dists)) return(mvn_decl_simulate(cm, k, values))
  if (is_ordinal_dist(d$dist)) return(ordinal_decl_simulate(cm, k, values))
  if (is_cat_dist(d$dist)) return(draw_rows_cat(log(cat_prob_matrix(cm, k, values))))
  if (d$dist == "ddirch") {
    a_mat <- eval_rows_vec(cm, k, jaba.graph::ir_dist_args(d)$alpha, values)
    rows <- ddirch_rows(cm, k)
    x <- lapply(seq_along(rows), \(r) rdirichlet_safe(as.numeric(a_mat[r, ])))
    # In the order of def_elems, otherwise put_decl() does not put them in the right places
    return(by_elem(do.call(rbind, x), rows, length(values[[d$target]]))[cm$def_elems[[k]]])
  }
  NULL
}

# Numerically stable sampling from the simplex (for very small alpha it goes to the log scale, so that rgamma
# does not underflow to 0 everywhere and give 0/0 = NaN)
rdirichlet_safe <- function(alpha) {
  g <- stats::rgamma(length(alpha), alpha)
  s <- sum(g)
  if (is.finite(s) && s > 0) return(g / s)
  lw <- log(stats::runif(length(alpha))) / pmax(alpha, .Machine$double.xmin)
  lw <- lw - max(lw)
  e <- exp(lw)
  e / sum(e)
}

# Draws one category 1..K for each row from log weights (n × K) (a row that is all -Inf or not finite gives a
# safe error; NA is not put in silently)
draw_rows_cat <- function(logw) {
  top <- if (ncol(logw) == 1) logw[, 1] else do.call(pmax, lapply(seq_len(ncol(logw)), \(j) logw[, j]))
  if (any(!is.finite(top))) stop("jaba: discrete conditional probabilities are all zero (-Inf) or NaN", call. = FALSE)
  logw <- logw - top
  p <- exp(logw)
  cum <- p
  if (ncol(p) > 1) for (j in 2:ncol(p)) cum[, j] <- cum[, j - 1] + p[, j]
  u <- stats::runif(nrow(p)) * cum[, ncol(p)]
  pmin(ncol(p), 1L + rowSums(cum < u))
}

# Possible values of a discrete variable
discrete_levels <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dbern") return(c(0, 1))
  seq_len(ncol(cat_prob_matrix(cm, k, values)))
}

# ---- Dynamic child declarations: a class variable decides which element a row reads -------

# All calls of v[...] in the expression
index_calls <- function(expr, v) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && identical(e[[2]], as.name(v))) out[[length(out) + 1]] <<- e
    for (i in seq_along(e)[-1]) {
      if (identical(e[[i]], quote(expr = ))) next
      walk(e[[i]])
    }
  }
  walk(expr)
  out
}

# The v element that each row of declaration k reads (linear index), found by evaluating the indices in the
# expression at values.
# Returned only when every row reads exactly one element, otherwise NULL
index_elem <- function(cm, k, v, values) {
  calls <- index_calls(cm$ir$decls[[k]]$rhs, v)
  if (length(calls) == 0) return(NULL)
  x <- values[[v]]
  dims <- if (is.null(dim(x))) length(x) else dim(x)
  out <- NULL
  for (cl in calls) {
    idx <- as.list(cl)[-(1:2)]
    if (length(idx) != length(dims) || any(vapply(idx, \(a) identical(a, quote(expr = )), logical(1)))) return(NULL)
    if (any(vapply(idx, \(a) is_slice_arg(a, cm$ir$decls[[k]]$index_names), logical(1)))) return(NULL)
    vals <- lapply(idx, \(a) eval_decl(cm, k, a, values))
    if (any(vapply(vals, \(a) any(is.na(a) | a != round(a)), logical(1)))) return(NULL)
    lin <- vals[[1]]
    stride <- 1
    for (j in seq_along(vals)[-1]) {
      stride <- stride * dims[j - 1]
      lin <- lin + (vals[[j]] - 1) * stride
    }
    if (!is.null(out) && !identical(out, lin)) return(NULL)
    out <- lin
  }
  as.integer(out)
}

# Element mapping of a child declaration at values (a static child declaration is returned as it is)
child_at <- function(cm, child, values) {
  if (!isTRUE(child$dynamic)) return(child)
  child$elem <- index_elem(cm, child$decl, child$var, values)
  child
}

# ---- Choosing the block type ------------------------------------------------------

# Child declarations of a Dirichlet block: every declaration that reads v must be dcat(prob = one of the
# probability vectors).
# Which vector is decided by the index (p[item, ], p[item, z[person], ]). Whether v is read directly is decided
# only from the expression (only_reads()), not by putting in probabilities and comparing: pmax(p, 0.2) is the
# same as p when all p are above 0.2. Once it is known that the read is direct, the expression only moves
# elements, so putting the numbers of the elements into v shows which ones each row reads
dirichlet_children <- function(cm, v, prior_rows) {
  ir <- cm$ir
  decls <- sort(unique(ir$row_decl[var_reads(cm, v)$row]))
  decls <- setdiff(decls, which(vapply(ir$decls, \(d) d$target == v, logical(1))))
  one <- length(prior_rows) == 1
  fail <- function(target) {
    stop(sprintf(paste0("jaba: `%s` has a dirichlet prior; every declaration that reads it must be categorical(%s). ",
      "`%s` reads it in another way"), v, if (one) v else sprintf("%s[row, ]", v), target), call. = FALSE)
  }
  sets <- vapply(prior_rows, \(e) paste(sort(e), collapse = " "), character(1))
  lapply(decls, \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dcat" || d$truncated) fail(d$target)
    child <- list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows), type = "cat")
    e <- jaba.graph::ir_dist_args(d)$prob
    if (!only_reads(e, v)) fail(d$target)
    child$dynamic <- any(vapply(all.vars(e), \(w) w != v && w %in% cm$est_vars, logical(1)))
    # When an index reads a class that is to be estimated, the row changes during sampling: it may only "choose a
    # row and take all of it", the position within the row must not change as well
    if (child$dynamic && !picks_whole_rows(e, v, cm$est_vars)) fail(d$target)
    ids <- simplex_ids(cm, child, cm$values)
    # Each row must read one whole vector, not a part of it, and not a little from each of several vectors
    if (is.null(ids) || !all(apply(unique(ids), 1, \(e) paste(sort(e), collapse = " ")) %in% sets)) fail(d$target)
    child
  })
}

# The variables to be estimated decide only which row is read: the condition of ifelse(), or the index in
# p[z[i], 1:K] that is not the whole range
picks_whole_rows <- function(e, v, est) {
  if (!any(all.vars(e) %in% setdiff(est, v))) return(TRUE)
  a <- call_args(e)
  if (call_name(e) == "(") return(picks_whole_rows(a[[1L]], v, est))
  if (call_name(e) == "ifelse") return(all(vapply(a[-1L], picks_whole_rows, logical(1), v = v, est = est)))
  whole <- vapply(a[-1L], \(i) call_name(i) == ":", logical(1))
  call_name(e) == "[" && any(whole) && !any(vapply(a[-1L][whole], reads_any, logical(1), vars = est))
}

# Which element of v each row and each category of the child declaration reads (linear indices, n_rows × K).
# Returns NULL when it is not a plain read
simplex_ids <- function(cm, child, values) {
  v <- child$var
  values[[v]][] <- as.numeric(seq_along(values[[v]]))
  ids <- eval_decl_mat(cm, child$decl, jaba.graph::ir_dist_args(cm$ir$decls[[child$decl]])$prob, values)
  if (anyNA(ids) || any(ids != round(ids)) || any(ids < 1) || any(ids > length(values[[v]]))) return(NULL)
  storage.mode(ids) <- "integer"
  ids
}

# Beta block: the child declaration is dbern / dbin without a link, prob is the element itself, and size does
# not depend on v
is_prob_identity <- function(cm, v, child) {
  fam <- cm$families[[child$decl]]
  if (fam$type != "prob" || reads_any(fam$size, v) || any(value_reads(fam$prob) %in% setdiff(cm$est_vars, v))) return(FALSE)
  lf <- jaba.graph::ir_linear_form(fam$prob, v, env = cm$input_env)
  lf$single_elem && identical(lf$degree, 1L) && identical(as.numeric(lf$c0), 0) && identical(as.numeric(lf$c1), 1)
}

# Whether the prior of variable v is discrete (then it is not perturbed and does not go through MH)
is_discrete_var <- function(cm, v) {
  k <- defining_decl(cm, v)
  d <- cm$ir$decls[[k]]
  is_cat_dist(d$dist) || d$dist == "dbern"
}

defining_decl <- function(cm, v) {
  which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
}

# ---- Gibbs: drawing discrete, Dirichlet and Beta blocks ----------------------------------

# Log conditional density of each element of a discrete block at each possible value (n_elem × number of
# values). When one row reads several elements of the same discrete block (isTRUE(b$coupled)), the exact log
# conditional density is computed element by element with the other elements held fixed
discrete_logtarget <- function(cm, b, values) {
  if (isTRUE(b$coupled)) return(discrete_coupled_logtarget(cm, b, values))
  sapply(b$levels, \(lv) {
    values[[b$var]][] <- lv
    block_logtarget(cm, b, values)
  })
}

discrete_coupled_logtarget <- function(cm, b, values) {
  out <- matrix(0, b$n_elem, length(b$levels))
  e_prior <- cm$elem_of_row[[b$prior_decl]]
  for (j in seq_len(b$n_elem)) {
    out[j, ] <- vapply(b$levels, \(lv) {
      vj <- values
      vj[[b$var]][j] <- lv
      lp <- sum(decl_loglik(cm, b$prior_decl, vj)[e_prior == j])
      for (ch in b$children) {
        ll <- decl_loglik(cm, ch$decl, vj)
        rows <- if (isTRUE(ch$multi)) unique(ch$row[ch$row_elem == j]) else which(child_at(cm, ch, vj)$elem == j)
        lp <- lp + sum(ll[rows])
      }
      lp
    }, numeric(1))
  }
  out
}

discrete_draw <- function(cm, b, values) {
  if (isTRUE(b$coupled)) {
    e_prior <- cm$elem_of_row[[b$prior_decl]]
    for (j in which(rep_len(b$free %||% TRUE, b$n_elem))) {
      lw <- vapply(b$levels, \(lv) {
        values[[b$var]][j] <- lv
        lp <- sum(decl_loglik(cm, b$prior_decl, values)[e_prior == j])
        for (ch in b$children) {
          ll <- decl_loglik(cm, ch$decl, values)
          rows <- if (isTRUE(ch$multi)) unique(ch$row[ch$row_elem == j]) else which(child_at(cm, ch, values)$elem == j)
          lp <- lp + sum(ll[rows])
        }
        lp
      }, numeric(1))
      values[[b$var]][j] <- b$levels[draw_rows_cat(matrix(lw, nrow = 1))]
    }
    return(values)
  }
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  values[[b$var]][] <- b$levels[draw_rows_cat(lt)]
  enforce_fixed(cm, values)
}

# Category counts of a Dirichlet block (weight: weight of each row, for ECM the posterior weights)
child_dirichlet_part <- function(cm, b, child, values, weight = 1) {
  x <- decl_target(cm, child$decl, values)
  w <- rep_len(weight, length(x))
  if (many_simplex(b)) x <- simplex_ids(cm, child, values)[cbind(seq_along(x), x)]
  sum_by(w, x, b$n_elem)
}

dirichlet_conditional <- function(cm, b, values) {
  a <- ddirch_alpha(cm, b$prior_decl, values)
  for (child in b$children) a <- a + child_dirichlet_part(cm, b, child, values)
  a
}

dirichlet_draw <- function(cm, b, values) {
  a <- dirichlet_conditional(cm, b, values)
  for (e in simplex_rows(b)) values[[b$var]][e] <- rdirichlet_safe(a[e])
  values
}

# Numbers of successes and failures of a Beta block, summed by element
child_beta_part <- function(cm, b, child, values, weight = 1) {
  child <- child_at(cm, child, values)
  if (is.null(child$elem)) stop(sprintf("jaba: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  n <- length(child$elem)
  w <- pick(rep_len(weight, n), rows)
  y <- pick(decl_target(cm, child$decl, values), rows)
  size <- pick(rep_len(eval_decl(cm, child$decl, fam$size, values), n), rows)
  e <- pick(child$elem, rows)
  list(a = sum_by(w * y, e, b$n_elem), b = sum_by(w * (size - y), e, b$n_elem))
}

prior_beta_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  out <- list(a = rep(1, b$n_elem), b = rep(1, b$n_elem))
  out$a[e] <- a$shape1
  out$b[e] <- a$shape2
  out
}

beta_conditional <- function(cm, b, values) {
  part <- prior_beta_part(cm, b, values)
  for (child in b$children) {
    p <- child_beta_part(cm, b, child, values)
    part$a <- part$a + p$a
    part$b <- part$b + p$b
  }
  part
}

beta_draw <- function(cm, b, values) {
  part <- beta_conditional(cm, b, values)
  values[[b$var]][] <- stats::rbeta(b$n_elem, part$a, part$b)
  enforce_fixed(cm, values)
}

# ---- Unbounded scale (SQUAREM, cond_check_ecm()) ----------------------------------------

# Unconstrained bijection for ordered() (keeps the same linear positions as the original variable, so that
# coordinate h of each unit still belongs to the same group of positions)
ordered_to_free <- function(x, ord_tr) {
  u <- as.numeric(x)
  lo <- ord_tr$lower
  for (pos_b in ord_tr$blocks) {
    vals <- u[pos_b]
    u[pos_b[1L]] <- if (is.finite(lo)) log(pmax(vals[1L] - lo, 0)) else vals[1L]
    if (length(pos_b) > 1L) u[pos_b[-1L]] <- log(pmax(diff(vals), 0))
  }
  u
}

ordered_from_free <- function(u, ord_tr) {
  x <- as.numeric(u)
  lo <- ord_tr$lower
  for (pos_b in ord_tr$blocks) {
    ub <- x[pos_b]
    first_x <- if (is.finite(lo)) lo + exp(pmin(ub[1L], 700)) else ub[1L]
    x[pos_b] <- if (length(pos_b) == 1L) first_x else cumsum(c(first_x, exp(pmin(ub[-1L], 700))))
  }
  x
}

# Each probability vector of a Dirichlet block uses the additive log-ratio log(w_k / w_K), one dimension less
# each (clamped inside the positive values, so that x[K] = 0 does not give 0/0 = NaN and ±Inf does not spread)
# With ordered_free = TRUE (cond_se, marginal_frame, cond_check_ecm) ordered() uses the unconstrained bijection
# of log differences;
# the SQUAREM extrapolation keeps the original parameterisation (ordered_free = FALSE), so that the existing
# cond_ecm paths stay identical bit by bit
block_to_free <- function(b, x, ordered_free = FALSE) {
  if (b$update == "held") return(numeric())
  if (ordered_free && !is.null(b$ordered_tr)) return(ordered_to_free(x, b$ordered_tr))
  if (b$update == "dirichlet") {
    return(unlist(lapply(simplex_rows(b), \(el) {
      xc <- pmax(as.numeric(x)[el], .Machine$double.xmin)
      xc <- xc / sum(xc)
      log(xc[-length(xc)] / xc[length(xc)])
    })))
  }
  if (b$update %in% c("invwishart", "wishart")) return(chol_to_free(matrix(x, b$dim)) / (b$size %||% 1))
  elem_to_free(b, x)
}

block_from_free <- function(b, u, ordered_free = FALSE) {
  if (ordered_free && !is.null(b$ordered_tr)) return(ordered_from_free(u, b$ordered_tr))
  if (b$update %in% c("invwishart", "wishart")) return(as.numeric(chol_from_free(u * (b$size %||% 1), b$dim)))
  if (b$update == "dirichlet") {
    # Fixed probability vectors are not in rows and keep their original values
    out <- b$hold %||% numeric(b$n_elem)
    pos <- 0
    for (el in simplex_rows(b)) {
      uc <- pmin(pmax(u[pos + seq_len(length(el) - 1)], -700), 700)
      z <- c(uc, 0)
      e <- exp(z - max(z))
      out[el] <- e / sum(e)
      pos <- pos + length(el) - 1
    }
    return(out)
  }
  elem_from_free(b, u)
}

block_n_free <- function(b) {
  if (b$update == "held") return(0L)
  if (b$update == "dirichlet") return(sum(lengths(simplex_rows(b)) - 1L))
  if (b$update %in% c("invwishart", "wishart")) return(as.integer(b$dim * (b$dim + 1) / 2))
  b$n_elem
}

# Names of the free parameters (with several probability vectors, the last element of each vector is not a free
# parameter)
block_free_names <- function(b) {
  rows <- simplex_rows(b)
  if (b$update != "dirichlet" || !many_simplex(b)) return(block_names(b, block_n_free(b)))
  block_names(b)[unlist(lapply(rows, \(e) e[-length(e)]))]
}


# ---- Joint discrete block: several attributes of one person drawn together (alpha[person, 1:K] of DINA) ----

# A discrete variable in matrix form, where some row of a declaration reads several elements of the same row
# (the same person)
reads_several_in_row <- function(cm, v, prior_decl) {
  x <- cm$values[[v]]
  if (length(dim(x)) != 2) return(FALSE)
  ir <- cm$ir
  reads <- var_reads(cm, v)
  reads <- reads[ir$row_decl[reads$row] != prior_decl, ]
  any(duplicated(reads$row))
}

# The units are the rows of the matrix (first dimension). In every declaration that reads it, each row may read
# only elements of one and the same person
plan_discrete_joint <- function(cm, v, prior_decl) {
  x <- cm$values[[v]]
  n <- nrow(x)
  D <- ncol(x)
  unit_of <- rep(seq_len(n), D)
  children <- unit_children(cm, v, unit_of, skip = prior_decl)
  levels <- discrete_levels(cm, prior_decl, cm$values)
  list(var = v, prior_decl = prior_decl, n_elem = n * D, children = children, update = "discrete_joint",
    levels = levels, support = range(levels), unit_elems = matrix(seq_len(n * D), n, D), n_units = n, dim = D,
    prior_unit = unit_of[cm$elem_of_row[[prior_decl]]],
    profiles = as.matrix(expand.grid(rep(list(levels), D))))
}

# Log conditional density of each person at each profile (persons × profiles): all persons are set to the same
# profile at the same time, and the terms are summed by person
joint_discrete_logtarget <- function(cm, b, values) {
  P <- b$profiles
  n <- b$n_units
  out <- matrix(0, n, nrow(P))
  for (p in seq_len(nrow(P))) {
    values[[b$var]][as.vector(b$unit_elems)] <- rep(P[p, ], each = n)
    out[, p] <- sum_by(decl_loglik(cm, b$prior_decl, values), b$prior_unit, n)
    for (ch in b$children) {
      rows <- !is.na(ch$unit)
      out[, p] <- out[, p] + sum_by(decl_loglik(cm, ch$decl, values)[rows], ch$unit[rows], n)
    }
  }
  # Profiles that differ from the fixed elements are impossible
  fx <- cm$fixed[[b$var]]
  if (!is.null(fx)) {
    fx <- matrix(as.vector(fx)[b$unit_elems], n)
    for (p in seq_len(nrow(P))) out[rowSums(fx != rep(P[p, ], each = n), na.rm = TRUE) > 0, p] <- -Inf
  }
  out
}

discrete_joint_draw <- function(cm, b, values) {
  idx <- draw_rows_cat(joint_discrete_logtarget(cm, b, values))
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(b$profiles[idx, , drop = FALSE])
  values
}
