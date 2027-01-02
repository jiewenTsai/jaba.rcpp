# Evaluate all nodes at once -----------------------------------------------------------
#
# The E step of ECM computes the log-likelihood of the child declarations at every integration node. A loop over the
# nodes is slow in R (a higher-order DINA has 168 nodes), so here the integrated variables become arrays with one more
# dimension, "node": v[a, b] in the expression is rewritten as
# v[a, b, .q], each column of the index grid is repeated Q times, and .q is the node number. One eval gives a matrix of
# "rows × nodes".
# The result is exactly the same as that of the loop over the nodes (the same expression, only computed in one go). Cases
# that are not supported return NULL, and the caller falls back to the loop over the nodes.

# The values of each integrated variable at all nodes: the original shape plus a last dimension for the nodes
node_stack <- function(setup, values) {
  Q <- nrow(setup$nodes)
  vars <- setup$latent
  out <- stats::setNames(lapply(vars, \(v) {
    x <- values[[v]]
    d <- if (is.null(dim(x))) length(x) else dim(x)
    array(0, c(d, Q))
  }), vars)
  for (q in seq_len(Q)) {
    vq <- set_node(setup, values, q)
    for (v in vars) {
      n <- length(vq[[v]])
      out[[v]][(q - 1) * n + seq_len(n)] <- vq[[v]]
    }
  }
  out
}

# Rewrites v[...] as v[..., .q]. An integrated variable that appears without an index is not supported, and NULL is
# returned
stack_expr <- function(e, vars) {
  bad <- FALSE
  walk <- function(e) {
    if (is.name(e)) {
      if (as.character(e) %in% vars) bad <<- TRUE
      return(e)
    }
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% vars) {
      args <- as.list(e)[-(1:2)]
      if (any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
        bad <<- TRUE
        return(e)
      }
      args <- lapply(args, walk)
      return(as.call(c(as.name("["), e[[2]], args, as.name(".q"))))
    }
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
    }
    e
  }
  out <- walk(e)
  if (bad) NULL else out
}

# The values of an expression of declaration k at all nodes (n_rows × Q). NULL when not supported
eval_decl_nodes <- function(cm, setup, k, expr, values, stacked) {
  d <- cm$ir$decls[[k]]
  Q <- nrow(setup$nodes)
  vars <- names(stacked)
  if (!any(all.vars(expr) %in% vars)) {
    out <- eval_decl(cm, k, expr, values)
    return(matrix(out, d$n_rows, Q))
  }
  e <- stack_expr(expr, vars)
  if (is.null(e)) return(NULL)
  # For expressions whose evaluation as a whole column differs from row by row (for example a sum inside a user function),
  # evaluating the whole node matrix at once would be wrong too
  if (!is.null(cm$prog) && identical(row_entry(cm, k, expr, vector_eval(cm, k, expr))$kind, "rows")) return(NULL)
  key <- as.character(k)
  cache <- setup$stack_cache
  index <- if (!is.null(cache)) cache[[key]]
  if (is.null(index)) {
    index <- lapply(as.data.frame(d$grid), \(col) rep(col, times = Q))
    index$.q <- rep(seq_len(Q), each = d$n_rows)
    if (!is.null(cache)) cache[[key]] <- index
  }
  env <- eval_env(cm, values)
  for (v in vars) assign(v, stacked[[v]], envir = env)
  out <- eval(matrix_index(e, c(d$index_names, ".q")), index, env)
  # An expression that reads integrated variables must have one value per row and node. When the length is wrong (reduced to
  # one number) it is not recycled
  if (length(out) != d$n_rows * Q) return(NULL)
  attributes(out) <- NULL
  storage.mode(out) <- "double"
  dim(out) <- c(d$n_rows, Q)
  out
}

# The left-hand side of declaration k at all nodes (n_rows × Q)
decl_target_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  Q <- nrow(setup$nodes)
  e <- cm$elem_of_row[[k]]
  if (!d$target %in% names(stacked)) return(matrix(values[[d$target]][e], d$n_rows, Q))
  x <- matrix(stacked[[d$target]], length(values[[d$target]]), Q)
  x[e, , drop = FALSE]
}

# The nodes that differ for declaration k. A declaration reads only some of the integrated variables (the answers of a DINA
# read the attributes, not the ability behind them), so many nodes are the same for it. Returns NULL when all differ, else
# list(map = for each node the one that stands for it, setup and stacked with those nodes only)
nodes_of_decl <- function(cm, setup, k, stacked) {
  cache <- setup$stack_cache
  key <- paste0("same:", k)
  if (is.null(cache)) return(NULL)
  if (!exists(key, envir = cache, inherits = FALSE)) {
    d <- cm$ir$decls[[k]]
    Q <- nrow(setup$nodes)
    reads <- intersect(c(d$target, unlist(lapply(jaba.graph::ir_dist_args(d), all.vars))), names(stacked))
    at <- rep(1L, Q)
    for (v in reads) {
      M <- matrix(stacked[[v]], ncol = Q)
      id <- match(sum_key <- drop(cos(seq_len(nrow(M))) %*% M), sum_key)  # equal columns have equal sums; the reverse is checked
      if (!identical(M, M[, id, drop = FALSE])) id <- seq_len(Q)
      at <- as.integer(interaction(at, id, drop = TRUE))
    }
    first <- which(!duplicated(at))
    out <- NULL
    if (length(first) < Q) {
      few <- setup
      few$nodes <- setup$nodes[first, , drop = FALSE]
      few$stack_cache <- new.env(parent = emptyenv())
      out <- list(map = match(at, at[first]), setup = few, stacked = lapply(stacked, \(x) {
        n <- length(x) / Q
        array(x[rep((first - 1) * n, each = n) + seq_len(n)], c(if (length(dim(x)) > 1) dim(x)[-length(dim(x))] else n, length(first)))
      }))
    }
    assign(key, out, envir = cache)
  }
  get(key, envir = cache, inherits = FALSE)
}

# The log-likelihood of declaration k at all nodes (n_rows × Q). Same formulas as decl_loglik()
decl_loglik_nodes <- function(cm, setup, k, values, stacked) {
  few <- nodes_of_decl(cm, setup, k, stacked)
  if (!is.null(few)) {
    out <- decl_loglik_nodes_at(cm, few$setup, k, values, few$stacked)
    return(if (is.null(out)) NULL else out[, few$map, drop = FALSE])
  }
  decl_loglik_nodes_at(cm, setup, k, values, stacked)
}

decl_loglik_nodes_at <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  if (is_ordinal_dist(d$dist) && !d$truncated) return(ordinal_loglik_nodes(cm, setup, k, values, stacked))
  if (d$truncated || d$dist %in% c("dmnorm", "ddirch", mat_dists) || is_cat_dist(d$dist)) return(NULL)
  fam <- cm$families[[k]]
  ev <- \(e) eval_decl_nodes(cm, setup, k, e, values, stacked)
  x <- decl_target_nodes(cm, setup, k, values, stacked)
  if (fam$type == "logit") {
    eta <- ev(fam$eta)
    size <- ev(fam$size)
    if (is.null(eta) || is.null(size)) return(NULL)
    return(.logit_loglik_nodes(dbl(x), eta, dbl(size)))
  }
  if (fam$type == "probit") {
    eta <- ev(fam$eta)
    if (is.null(eta)) return(NULL)
    return(matrix(stats::pnorm(ifelse(x > 0.5, eta, -eta), log.p = TRUE), nrow(x)))
  }
  exprs <- jaba.graph::ir_dist_args(d)
  args <- lapply(exprs, ev)
  if (any(vapply(args, is.null, logical(1)))) return(NULL)
  out <- dist_entry(d$dist)$logd(as.vector(x), lapply(args, as.vector))
  matrix(out, nrow(x))
}

# Sums a "rows × nodes" matrix by group (the unit of each row) and returns n × Q
sum_by_nodes <- function(M, group, n) {
  out <- matrix(0, n, ncol(M))
  s <- rowsum(M, group, reorder = FALSE)
  out[as.integer(rownames(s)), ] <- s
  out
}

# The expected contribution of one child declaration to a normal block at all nodes (same as the loop over the nodes in
# cm_normal()).
# The affine coefficients c0 and c1 are evaluated once each, and eta at the current value is c0 + c1 x, so the expected
# augmentation variables need no further evaluation
child_normal_part_nodes <- function(cm, setup, b, child, values, weights) {
  fam <- cm$families[[child$decl]]
  if (!fam$type %in% c("logit", "probit", "gauss")) return(NULL)
  rows <- !is.na(child$elem)
  st <- stacked_of(setup)
  v0 <- values
  v0[[b$var]][] <- 0
  v1 <- values
  t <- affine_step(b, values)
  v1[[b$var]][] <- t
  if (b$var %in% names(st)) return(NULL)
  eta0 <- eval_decl_nodes(cm, setup, child$decl, fam$eta, v0, st)
  eta1 <- eval_decl_nodes(cm, setup, child$decl, fam$eta, v1, st)
  if (is.null(eta0) || is.null(eta1)) return(NULL)
  all_rows <- all(rows)
  c0 <- if (all_rows) eta0 else eta0[rows, , drop = FALSE]
  c1 <- ((if (all_rows) eta1 else eta1[rows, , drop = FALSE]) - c0) / t
  e <- child$elem[rows]
  eta <- if (fam$type == "logit") NULL else c0 + c1 * values[[b$var]][e]
  W <- weights[latent_elem(setup, child$decl)[rows], , drop = FALSE]
  f <- row_freq(setup, child$decl)
  if (!is.null(f)) W <- W * f[rows]
  y <- decl_target_nodes(cm, setup, child$decl, values, st)[rows, , drop = FALSE]
  if (fam$type == "logit") {
    size <- eval_decl_nodes(cm, setup, child$decl, fam$size, values, st)
    if (is.null(size)) return(NULL)
    p <- .pg_normal_nodes(c0, c1, values[[b$var]][e], dbl(W), dbl(y), dbl(size[rows, , drop = FALSE]))
    return(list(prec = sum_by(as.vector(p$prec), e, b$n_elem), num = sum_by(as.vector(p$num), e, b$n_elem)))
  } else if (fam$type == "probit") {
    z <- probit_latent_mean(y, eta)
    prec_row <- W * c1^2
    num_row <- W * c1 * (z - c0)
  } else {
    resp <- if (fam$log_response) log(y) else y
    sc <- eval_decl_nodes(cm, setup, child$decl, fam$scale, values, st)
    if (is.null(sc)) return(NULL)
    s2 <- sc[rows, , drop = FALSE]^2
    prec_row <- W * c1^2 / s2
    num_row <- W * c1 * (resp - c0) / s2
  }
  list(prec = sum_by(rowSums(prec_row), e, b$n_elem), num = sum_by(rowSums(num_row), e, b$n_elem))
}

dbl <- function(x) {
  if (is.double(x)) return(x)
  storage.mode(x) <- "double"
  x
}

# Lazy construction of the node stack (node_stack()): built at first use and kept in the stack_cache of this ECM stage
stacked_of <- function(setup) {
  cache <- setup$stack_cache
  if (is.null(cache)) return(NULL)
  if (!exists(".stacked", envir = cache, inherits = FALSE)) {
    assign(".stacked", tryCatch(node_stack(setup, setup$stack_init), error = function(e) NULL), envir = cache)
  }
  get(".stacked", envir = cache, inherits = FALSE)
}

# Variables integrated together have different numbers of units. Mostly one of them is written as a persons × groups
# matrix (the g[person, ts[item]] of a testlet model). A matrix whose rows are not the units of the other variable is a variable of
# larger units (schools with a slope) when a statement connects the two, and otherwise one block of each group of persons
stop_unit_mismatch <- function(cm, v1, n1, v2, n2, latent = c(v1, v2)) {
  reads <- lapply(cm$ir$decls, \(d) intersect(all.vars(d$code), latent))
  block <- v1
  for (k in latent) block <- union(block, unlist(Filter(\(r) any(r %in% block), reads)))
  m <- Filter(\(v) length(dim(cm$values[[v]])) == 2, c(v2, v1))
  other <- length(m) > 0 && nrow(cm$values[[m[1]]]) != (if (m[1] == v1) n2 else n1)
  tip <- if (other && v2 %in% block) {
    ". The model connects them, and ecm() cannot integrate the two together: use gibbs(), nuts() or variational()"
  } else if (other) {
    paste0(". Groups of persons: write one latent variable for all persons, with parameters read by the group: theta ~ normal(mu[grp], sd[grp], dim = N). ",
      "With a covariance matrix per group: COMING_FROM.md of jaba.graph, 'Two groups'")
  } else if (length(m) > 0) sprintf(paste0(". `%s` is a matrix: write each column as its own variable with one value per person ",
    "(%s1, %s2), and choose between them in the formula, like (k[item] == 1) * %s1[person] + (k[item] == 2) * %s2[person]"),
    m[1], m[1], m[1], m[1], m[1])
  stop(sprintf("jaba: variables integrated together need the same number of units (persons), but `%s` has %d and `%s` has %d",
    v1, n1, v2, n2), tip, call. = FALSE)
}
