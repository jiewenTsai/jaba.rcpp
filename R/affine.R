# Fast path for affine integration variables ---------------------------------------------------
#
# The E step and the CM steps of ECM need the likelihood of the child declarations at every quadrature node.
# R/nodes.R evaluates the whole expression on "rows x nodes": with N = 1000, J = 20 and 21 nodes every
# expression allocates 420,000 elements, and every iteration allocates hundreds of MB. In most models the
# linear predictor is affine in the integration variable:
#   eta(r, q) = g0[r] + sum_d G[r, d] * t(u_r, q, d)
# So 1 + D evaluations by row are enough to get g0 and G, and the rest (expanding to the nodes, computing the
# likelihood, multiplying by the node weights) is done in fused loops in C++ (.affine_loglik and
# .affine_normal_part in src/nodes.cpp), with the log densities from libjaba/dist.hpp.
#
# Whether it is affine is decided only by the structure of the expression (affine_in()).
# If it is not (for example the product in DINA, mu[z] in LCA), NULL is returned and the caller goes back to
# the original path.

affine_available <- function(setup) {
  # Joint integration is taken only when all variables are continuous (bifactor, eta1 and eta2 in SEM);
  # enumerated discrete variables take the original path
  !is.null(setup$latent) && !isTRUE(setup$discrete) && !is.null(setup$stack_cache) &&
    (!isTRUE(setup$joint) || length(setup$disc_cols) == 0)
}

affine_n_units <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# Set the integration variable to one value per unit (Tm is units x dimensions)
set_latent_units <- function(setup, values, Tm) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, Tm))
  v <- setup$latent
  if (!is.null(setup$scatter)) {
    values[[v]][setup$scatter$elem] <- Tm[setup$scatter$unit, 1]
  } else if (is.null(setup$unit_elems)) {
    values[[v]][] <- Tm[, 1]
  } else {
    for (d in seq_len(ncol(Tm))) values[[v]][setup$unit_elems[, d]] <- Tm[, d]
  }
  values
}

# Node values (units x nodes x dimensions), computed once per ECM stage. When all units share the same grid
# (no adaptation, bifactor) only 1 x Q x D is passed and the C++ core reads it as a shared grid: no N copies,
# and the grid stays in the cache
affine_nodes <- function(setup, values) {
  cache <- setup$stack_cache
  if (is.null(cache$T)) {
    cache$T <- if (is.null(setup$node_array) || isTRUE(setup$shared_grid)) {
      dbl(array(setup$nodes, c(1L, dim(setup$nodes))))
    } else {
      dbl(node_values(setup, affine_n_units(setup, values)))
    }
  }
  cache$T
}

# Leaves the user's random number state untouched
keep_seed <- function(expr) {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env)
  on.exit(if (had) assign(".Random.seed", old, envir = env) else if (exists(".Random.seed", envir = env)) rm(".Random.seed", envir = env))
  expr
}

# Affine coefficients of the expression in the integration variable: list(g0 = length n_rows, G = n_rows x D).
# Returns NULL when the evaluation fails
# dims: compute only these dimensions (NULL is every dimension that the expression reads)
latent_affine_coef <- function(cm, setup, k, expr, values, dims = NULL) {
  n_rows <- cm$ir$decls[[k]]$n_rows
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  f <- function(Tm) eta_rows(cm, setup, k, expr, set_latent_units(setup, values, Tm))
  tryCatch({
    z <- matrix(0, n, D)
    g0 <- f(z)
    G <- matrix(0, n_rows, D)
    for (d in dims %||% read_by(cm, setup, k, expr, D)) {
      e <- z
      e[, d] <- 1
      G[, d] <- f(e) - g0
    }
    list(g0 = dbl(g0), G = G)
  }, error = function(e) NULL)
}

# Which dimensions of the integration variable the expression reads (also counted when the response is an
# integration variable). The coefficients of the other dimensions are 0
read_by <- function(cm, setup, k, expr, D) {
  if (!isTRUE(setup$joint)) return(seq_len(D))
  vars <- c(all.vars(expr), cm$ir$decls[[k]]$target)
  as.integer(unlist(lapply(setup$parts, \(p) if (p$var %in% vars) p$cols)))
}

# Value of the predictor in each row. When the response is an integration variable, the response is subtracted
eta_rows <- function(cm, setup, k, expr, values) {
  out <- eval_decl(cm, k, expr, values)
  if (cm$ir$decls[[k]]$target %in% setup$latent) out <- out - decl_target(cm, k, values)
  rep_len(out, cm$ir$decls[[k]]$n_rows)
}

# The shape of the expression (whether it is affine, which parameters the slope reads) depends only on the
# model: when it holds it is stored in setup$shape_cache and reused after a change of grid or stage.
# When it does not hold, the reason may only be that some parameter values are not finite numbers, so it is
# recorded only in the stack_cache of this stage
shape_memo <- function(setup, key, compute) {
  hit <- setup$stack_cache[[key]]
  if (!is.null(hit)) return(hit)
  val <- setup$shape_cache[[key]] %||% compute()
  if (!isFALSE(val) && !is.null(setup$shape_cache)) assign(key, val, envir = setup$shape_cache)
  assign(key, val, envir = setup$stack_cache)
  val
}


# Distribution information of a child declaration: kind (as in .affine_loglik), the linear predictor, and the
# other parameters, which do not read the integration variable
affine_family <- function(cm, setup, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$truncated) return(NULL)
  lat <- setup$latent
  # The response itself is an integration variable (zeta ~ normal(cc * theta, s)): for a normal it is moved to
  # the right-hand side, the predictor is the mean minus the response, and the data are 0
  own <- d$target %in% lat
  if (own && !(cm$families[[k]]$type == "gauss" && !cm$families[[k]]$log_response && length(setup$disc_cols) == 0)) return(NULL)
  free_of_latent <- function(...) !any(unlist(lapply(list(...), all.vars)) %in% lat)
  y <- if (own) numeric(d$n_rows) else decl_target(cm, k, values)
  none <- numeric(0)
  one <- matrix(0, 0, 0)
  if (is_ordinal_dist(d$dist)) {
    a <- jaba.graph::ir_dist_args(d)
    if (!free_of_latent(a$cut, a$disc)) return(NULL)
    cut <- eval_decl_mat(cm, k, a$cut, values)
    disc <- if (is.null(a$disc)) matrix(1, 1, 1) else eval_decl_mat(cm, k, a$disc, values)
    return(list(kind = 3L, eta = a$eta, y = dbl(y), a1 = none, a2 = none, otype = ordinal_type(d$dist),
      cut = dbl(cut), disc = dbl(disc)))
  }
  fam <- cm$families[[k]]
  if (fam$type == "logit") {
    if (!free_of_latent(fam$size)) return(NULL)
    return(list(kind = 0L, eta = fam$eta, y = dbl(y), a1 = dbl(rep_len(eval_decl(cm, k, fam$size, values), d$n_rows)),
      a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "probit") {
    return(list(kind = 1L, eta = fam$eta, y = dbl(y), a1 = none, a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "gauss") {
    if (!free_of_latent(fam$scale)) return(NULL)
    sd <- rep_len(eval_decl(cm, k, fam$scale, values), d$n_rows)
    resp <- if (fam$log_response) log(y) else y
    jac <- if (fam$log_response) -resp else none
    return(list(kind = 2L, eta = fam$eta, y = dbl(resp), a1 = dbl(sd), a2 = dbl(jac), otype = 0L, cut = one, disc = one))
  }
  NULL
}

# NRM: z = Z0 + Z1 t (one-dimensional integration variable); returns the distribution information of kind 4.
# The linearity check and "which parameters Z0 and Z1 each depend on" are done only once per ECM stage
# (cat_affine_deps()); after that Z0 and Z1 are each cached by the parameters they read: an update of the
# slopes does not recompute Z0, an update of the intercepts does not recompute Z1
affine_cat_family <- function(cm, setup, k, values, unit) {
  d <- cm$ir$decls[[k]]
  if (d$dist != "dcatlogit" || d$truncated || ncol(setup$nodes) != 1 || anyNA(unit)) return(NULL)
  z <- jaba.graph::ir_dist_args(d)$z
  n_units <- affine_n_units(setup, values)
  at <- function(v, t) eval_decl_mat(cm, k, z, set_latent_units(setup, v, matrix(t, n_units, 1)))
  cache <- setup$stack_cache
  key <- paste0("catdep:", k)
  dep <- if (is.null(cache)) NULL else cache[[key]]
  if (is.null(dep)) {
    dep <- cat_affine_deps(cm, setup, z, values)
    if (!is.null(cache)) cache[[key]] <- dep
  }
  if (isFALSE(dep)) return(NULL)
  Z0 <- memo_by_vars(setup, paste0("catZ0:", k), dep$z0, values, \() at(values, 0))
  Z1 <- memo_by_vars(setup, paste0("catZ1:", k), dep$z1, values, \() at(values, 1) - Z0)
  none <- numeric(0)
  list(kind = 4L, y = dbl(decl_target(cm, k, values)), a1 = none, a2 = none, otype = 0L,
    cut = dbl(Z0), disc = dbl(Z1), g0 = numeric(d$n_rows), G = matrix(0, d$n_rows, 1))
}

# Whether z is affine in the integration variable (FALSE when it is not), and which variables Z0 and Z1 each
# depend on. Looks only at the expression, so nothing is missed when the starting values of the slopes are all 0
cat_affine_deps <- function(cm, setup, z, values) {
  if (!affine_in(z, setup$latent)) return(FALSE)
  vars <- expr_vars(z, values, setup)
  list(z0 = intersect(vars, offset_reads(z, setup$latent)), z1 = intersect(vars, slope_reads(z, setup$latent)))
}

# Log-likelihood of child declaration k. When W is NULL returns the sums by units x nodes, otherwise returns
# sum_q W ll for each row (length n_rows).
# unit is the unit that each row reads (from 1). Returns NULL when not applicable
affine_loglik <- function(cm, setup, k, values, unit, W = NULL) {
  unit <- as.integer(unit)
  fa <- affine_parts(cm, setup, k, values, unit)
  if (is.null(fa)) return(NULL)
  fast <- if (is.null(W)) fast_unit_loglik(cm, setup, k, values, unit, fa) else fast_row_loglik(cm, setup, k, values, unit, fa, W)
  if (!is.null(fast)) return(fast)
  out <- affine_direct(cm, setup, k, values, unit, fa, W)
  if (is.null(W)) out else as.vector(out)
}

# Computes row by row and node by node. rows: only these rows
affine_direct <- function(cm, setup, k, values, unit, fa, W = NULL, rows = NULL) {
  freq <- row_freq(setup, k) %||% numeric(0)
  if (!is.null(rows)) {
    n <- length(unit)
    pick <- \(x) if (is.matrix(x) && nrow(x) == n) x[rows, , drop = FALSE] else if (!is.matrix(x) && length(x) == n && n > 1) x[rows] else x
    fa[c("y", "g0", "G", "a1", "a2", "cut", "disc")] <- lapply(fa[c("y", "g0", "G", "a1", "a2", "cut", "disc")], pick)
    freq <- pick(freq)
    unit <- unit[rows]
  }
  .affine_loglik(fa$kind, fa$y, fa$g0, fa$G, unit, affine_nodes(setup, values), fa$a1, fa$a2, fa$otype,
    fa$cut, fa$disc, if (is.null(W)) matrix(0, 0, 0) else dbl(W), as.integer(affine_n_units(setup, values)), freq)
}

# Distribution information and the coefficients of the linear predictor. Returns NULL when not applicable
affine_parts <- function(cm, setup, k, values, unit) {
  if (!affine_available(setup)) return(NULL)
  # Dependency pruning: the other parameters of the distribution (cutpoints, slopes) and the coefficients of the
  # linear predictor are each cached by "the variables that the expression reads".
  # When a Newton step changes only the cutpoints, g0 and G are not recomputed (and the other way round)
  d <- cm$ir$decls[[k]]
  fa <- memo_by_vars(setup, paste0("fam:", k), family_vars(cm, k, setup), values, \() {
    f <- affine_family(cm, setup, k, values)
    if (is.null(f)) f <- affine_cat_family(cm, setup, k, values, unit)
    f %||% FALSE
  })
  if (isFALSE(fa)) return(NULL)
  if (is.null(fa$g0)) {
    if (!affine_in(fa$eta, setup$latent)) return(NULL)
    vars <- expr_vars(fa$eta, values, setup)
    # The coefficients G of the integration variable usually read only some of the parameters (no recomputation
    # when the intercepts change)
    dep <- shape_memo(setup, paste0("load:", k, ":", deparse1(fa$eta)), \() intersect(vars, slope_reads(fa$eta, setup$latent)))
    coef <- \(dims) latent_affine_coef(cm, setup, k, fa$eta, values, dims) %||% FALSE
    zero <- memo_by_vars(setup, paste0("zero:", k), vars, values, \() coef(integer()))
    load <- if (isFALSE(zero)) FALSE else memo_by_vars(setup, paste0("load:", k), dep, values, \() coef(NULL))
    if (isFALSE(load)) return(NULL)
    fa$g0 <- zero$g0
    fa$G <- load$G
  }
  fa
}

# Expectation of the categorical likelihood under the node weights, plus the gradient and the negative Hessian
# in the directions of moved, summed by group (.affine_score).
# With an empty moved there is only the expectation. moved does not go through the cache: a moved value is used
# only once, and storing it would push out the current value
affine_score <- function(cm, setup, k, values, moved, h, unit, W, group, n, hess) {
  if (!has_score(cm, k)) return(NULL)
  unit <- as.integer(unit)
  base <- affine_parts(cm, setup, k, values, unit)
  if (is.null(base)) return(NULL)
  d <- cm$ir$decls[[k]]
  cat <- d$dist == "dcatlogit"
  a <- jaba.graph::ir_dist_args(d)
  ok <- TRUE
  bumped <- lapply(moved, \(v) {
    changed <- names(v)[!mapply(identical, v, values[names(v)])]
    out <- base[c("g0", "G", "cut", "disc")]
    if (cat) {
      n_units <- affine_n_units(setup, v)
      z <- \(t) eval_decl_mat(cm, k, a$z, set_latent_units(setup, v, matrix(t, n_units, 1)))
      z0 <- z(0)
      return(utils::modifyList(out, list(cut = dbl(z0), disc = dbl(z(1) - z0))))
    }
    if (any(all.vars(a$cut) %in% changed)) out$cut <- dbl(eval_decl_mat(cm, k, a$cut, v))
    if (any(all.vars(a$disc) %in% changed)) out$disc <- dbl(eval_decl_mat(cm, k, a$disc, v))
    if (any(all.vars(a$eta) %in% changed)) {
      co <- latent_affine_coef(cm, setup, k, a$eta, v)
      if (is.null(co)) {
        ok <<- FALSE
        return(out)
      }
      out$g0 <- dbl(co$g0)
      out$G <- dbl(co$G)
    }
    out
  })
  if (!ok) return(NULL)
  fast <- if (score_kind(d$dist) == 5L) cum_logit_score(cm, setup, k, values, base, bumped, h, unit, W, group, n, hess)
  if (!is.null(fast)) return(fast)
  .affine_score(score_kind(d$dist), base$y, base[c("g0", "G", "cut", "disc")], bumped, h, unit, affine_nodes(setup, values), dbl(W),
    hess, as.integer(group), as.integer(n), row_freq(setup, k) %||% numeric(0))
}

# Expected contribution of one child declaration to a normal block (as child_normal_part_nodes(), but without
# expanding the nodes).
# The linear predictor is bilinear in the block variable x and the integration variable:
# eta = A + B x + sum_d (C_d + D_d x) t_d
child_normal_part_affine <- function(cm, setup, b, child, values, weights) {
  if (!affine_available(setup) || isTRUE(child$dynamic) || b$var %in% setup$latent) return(NULL)
  k <- child$decl
  fam <- cm$families[[k]]
  own <- cm$ir$decls[[k]]$target %in% setup$latent
  if (!fam$type %in% c("logit", "probit", "gauss") || cm$ir$decls[[k]]$truncated || (own && (fam$type != "gauss" || fam$log_response))) {
    return(NULL)
  }
  unit <- as.integer(latent_elem(setup, k))
  rows <- !is.na(child$elem)
  if (anyNA(unit[rows])) return(NULL)
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  n_rows <- cm$ir$decls[[k]]$n_rows
  f <- function(vals, x, Tm) {
    vals[[b$var]][] <- x
    eta_rows(cm, setup, k, fam$eta, set_latent_units(setup, vals, Tm))
  }
  # Slope in the block variable: B + sum_d D_d t_d
  slopes <- function(vals, t1 = affine_step(b, values)) {
    z <- matrix(0, n, D)
    B <- f(vals, t1, z) - f(vals, 0, z)
    Dm <- matrix(0, n_rows, D)
    for (d in read_by(cm, setup, k, fam$eta, D)) {
      e <- z
      e[, d] <- 1
      Dm[, d] <- f(vals, t1, e) - f(vals, 0, e) - B
    }
    list(B = B / t1, D = Dm / t1)
  }
  # Which parameters the slope reads (FALSE: not bilinear). In most blocks the slope does not change, or follows
  # only one parameter, so it need not be recomputed every time
  dep <- shape_memo(setup, paste0("bil:", k, ":", b$var), \() {
    if (!affine_in(fam$eta, b$var) || !affine_in(fam$eta, setup$latent)) return(FALSE)
    intersect(expr_vars(fam$eta, values, setup), slope_reads(fam$eta, b$var))
  })
  if (isFALSE(dep)) return(NULL)
  fa <- affine_parts(cm, setup, k, values, unit)
  s <- if (!is.null(fa)) tryCatch(memo_by_vars(setup, paste0("slope:", k, ":", b$var), dep, values, \() slopes(values)), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  sel <- which(rows)
  x <- values[[b$var]][child$elem[sel]]
  # eta = g0 + G t = (A + C t) + (B + D t) x
  p <- fast_normal_part(cm, setup, k, values, fa, s, x, sel, unit, weights)
  if (is.null(p)) p <- .affine_normal_part(fa$kind, dbl(fa$g0[sel] - s$B[sel] * x), dbl(s$B[sel]), dbl(fa$G[sel, , drop = FALSE] - s$D[sel, , drop = FALSE] * x),
    dbl(s$D[sel, , drop = FALSE]), dbl(x), unit[sel], affine_nodes(setup, values), dbl(weights),
    dbl(fa$y[sel]), dbl(if (length(fa$a1) == 0) 0 else fa$a1[sel]))
  e <- child$elem[sel]
  f <- row_freq(setup, k)[sel] %||% 1
  list(prec = sum_by(as.vector(p$prec) * f, e, b$n_elem), num = sum_by(as.vector(p$num) * f, e, b$n_elem))
}

# ---- Cache with dependency pruning -------------------------------------------------------
# The variables that the expression reads (without the integration variable: the affine coefficients are found
# with the integration variable set to 0 and 1, so they do not depend on its current value)
expr_vars <- function(expr, values, setup) setdiff(intersect(all.vars(expr), names(values)), setup$latent)

decl_vars <- function(cm, k, setup) {
  d <- cm$ir$decls[[k]]
  vars <- c(d$target, unlist(lapply(jaba.graph::ir_dist_args(d), all.vars)))
  setdiff(intersect(vars, names(cm$values)), setup$latent)
}

# The variables that affine_family() reads: response, size, standard deviation, cutpoints, slopes, without the
# predictor
family_vars <- function(cm, k, setup) {
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  a <- jaba.graph::ir_dist_args(d)
  read <- if (is_ordinal_dist(d$dist)) a[c("cut", "disc")] else
    switch(fam$type %||% "", logit = fam["size"], probit = list(), gauss = fam["scale"])
  if (is.null(read)) return(decl_vars(cm, k, setup))
  setdiff(intersect(c(d$target, unlist(lapply(read, all.vars))), names(cm$values)), setup$latent)
}

# When the values of these variables are the same as last time, returns the last result (stored in the
# stack_cache of this ECM stage)
memo_by_vars <- function(setup, key, vars, values, compute) local_memo(setup, key, values[vars], compute)
