# Fast core for affine integration variables (C++ in src/local.cpp) --------------------------
#
# R/affine.R writes the predictor of each row as g0 + G t; here it is decided how to sum over the nodes:
#   normal rows  only the node moments of each unit are needed (no recomputation while the weights stay the
#                same), or the rows of each unit are first added up to a quadratic
#   logit rows   base point plus a third-order expansion: differences and small Newton steps no longer go
#                through the nodes
#   others       row by row and node by node (affine_direct()); when the coefficients of only a few rows have
#                changed, only those rows are recomputed
# When the integration variable has several dimensions and a row reads only some of them, the nodes that repeat
# on these dimensions are first merged into one (15 x 3 nodes leave only 15).
# The results are the same as computing node by node (they differ by rounding error). When a result is not a
# finite number, NULL is returned and the caller computes it in the original way.
#
# The caches are stored in setup$stack_cache, all as lists with a snap: they are dropped when the grid is
# placed again (marginal_frame())

local_memo <- function(setup, key, snap, compute) {
  hit <- setup$stack_cache[[key]]
  if (!is.null(hit) && identical(hit$snap, snap)) return(hit$val)
  val <- compute()
  assign(key, list(snap = snap, val = val), envir = setup$stack_cache)
  val
}

# Nodes on the dimensions that this row reads: nodes (nodes x dimensions x units), map (which one each original
# node corresponds to), top (largest absolute value in each dimension)
local_grid <- function(setup, values, dims) {
  local_memo(setup, paste0("grid:", paste(dims, collapse = ",")), dims, \() {
    g <- .fold_nodes(affine_nodes(setup, values), dims)
    g$top <- apply(abs(g$nodes), 2, max)
    g
  })
}

local_weights <- function(setup, grid, dims, W) {
  local_memo(setup, paste0("weight:", paste(dims, collapse = ",")), W, \() {
    w <- .fold_weights(dbl(W), grid$map, nrow(grid$nodes))
    list(w = w, moments = .node_moments(grid$nodes, w))
  })
}

read_dims <- function(G) {
  d <- .used_dims(G)
  if (length(d) == 0) 1L else d
}

all_finite <- function(...) .all_finite(lapply(list(...), dbl))

# Expected log-likelihood of each row under the node weights (multiplied by the row frequency)
fast_row_loglik <- function(cm, setup, k, values, unit, fa, W) {
  if (nrow(W) != affine_n_units(setup, values) || !all_finite(W)) return(NULL)
  split <- cum_rows(setup, k, fa, unit)
  if (!fa$kind %in% c(0L, 2L) && is.null(split)) return(NULL)
  dims <- read_dims(fa$G)
  if (length(dims) > 3) return(NULL)
  out <- if (fa$kind == 2L) {
    G <- fa$G[, dims, drop = FALSE]
    if (!isTRUE(all(fa$a1 > 0)) || !all_finite(fa$a1, fa$g0, G)) return(NULL)
    grid <- local_grid(setup, values, dims)
    .gauss_rows(fa$y, fa$g0, G, unit, local_weights(setup, grid, dims, W)$moments, fa$a1, fa$a2, FALSE)
  } else if (is.null(split)) {
    logit_rows(setup, k, fa, dims, unit, values, W)
  } else {
    total <- local_weights(setup, local_grid(setup, values, dims), dims, W)$moments[1, ]
    sum_by(logit_rows(setup, k, split$fa, dims, split$unit, values, W), split$row, length(unit)) + ifelse(is.na(unit), 0, total[unit]) * split$add
  }
  if (!all_finite(out)) return(NULL)
  f <- row_freq(setup, k)
  if (is.null(f)) out else out * f
}

logit_rows <- function(setup, k, fa, dims, unit, values, W) {
  G <- fa$G[, dims, drop = FALSE]
  out <- logit_near_base(setup, k, fa, G, dims, unit, values, W)
  if (!is.null(out)) return(out)
  base <- logit_make_base(setup, k, fa$y, fa$a1, fa$g0, G, dims, unit, values, W)
  base$moments[1, ] + base$choose
}

# Writes each row of a cumulative logit (GRM) as one or two binary logit rows, plus a constant that depends only
# on the cutpoint difference (.cum_split() in C++).
# Returns NULL for other likelihoods
cum_rows <- function(setup, k, fa, unit, memo = TRUE) {
  if (fa$kind != 3L || fa$otype != 1L) return(NULL)
  compute <- \() {
    s <- .cum_split(fa$y, fa$cut)
    if (is.null(s)) return(FALSE)
    s$add <- ifelse(is.infinite(s$gap), 0, ifelse(s$gap > log(2), log1p(-exp(-s$gap)), log(-expm1(-s$gap))))
    s$at <- s$row + length(fa$y) * (s$col - 1L)
    s$one <- rep(1, length(s$row))
    s$unit <- unit[s$row]
    s
  }
  s <- if (memo) local_memo(setup, paste0("split:", k), list(fa$y, fa$cut), compute) else compute()
  if (isFALSE(s)) return(NULL)
  # The responses and the order do not change: y keeps using the same vector, so that the base point is recognised
  if (memo) {
    first <- local_memo(setup, paste0("split_y:", k), list(fa$y, ncol(fa$cut)), \() s[c("y", "one", "unit")])
    s[names(first)] <- first
  }
  s$fa <- list(kind = 0L, y = s$y, a1 = s$one, g0 = fa$g0[s$row] - fa$cut[s$at], G = fa$G[s$row, , drop = FALSE])
  s
}

# Expectation, gradient and negative Hessian of the cumulative logit (kind 5 of affine_score()), with the split
# binary rows and the base point
cum_logit_score <- function(cm, setup, k, values, base, bumped, h, unit, W, group, n, hess) {
  if (nrow(W) != affine_n_units(setup, values) || !all_finite(W)) return(NULL)
  group <- as.integer(group)
  if (length(bumped) == 0) {
    ll <- fast_row_loglik(cm, setup, k, values, unit, base, W)
    return(if (!is.null(ll)) matrix(sum_by(ll, group, n), n))
  }
  s <- cum_rows(setup, k, base, unit)
  if (is.null(s)) return(NULL)
  dims <- read_dims(do.call(rbind, c(list(base$G), lapply(bumped, `[[`, "G"))))
  if (length(dims) > 3) return(NULL)
  G <- s$fa$G[, dims, drop = FALSE]
  b <- logit_base_of(setup, k, s$fa$y, s$fa$a1, dims, W)
  if (is.null(b) || !identical(b$g0, s$fa$g0) || !identical(b$G, G)) {
    b <- logit_make_base(setup, k, s$fa$y, s$fa$a1, s$fa$g0, G, dims, s$unit, values, W)
  }
  size <- local_weights(setup, local_grid(setup, values, dims), dims, W)$moments[1, ]
  size <- ifelse(is.na(unit), 0, size[unit])
  f <- row_freq(setup, k) %||% rep(1, length(unit))
  J <- length(bumped)
  dir <- lapply(bumped, \(v) cbind((v$g0 - base$g0)[s$row] - (v$cut - base$cut)[s$at], (v$G - base$G)[s$row, dims, drop = FALSE]) / h)
  out <- .logit_score(b$moments, dir, group[s$row], as.integer(n), f[s$row], hess)
  # Derivatives of the constant log(1 - exp(-gap)) of the cutpoint difference
  inner <- which(is.finite(s$gap))
  y <- base$y[inner]
  d1 <- 1 / expm1(s$gap[inner])
  add <- function(x) sum_by(replace(numeric(length(unit)), inner, x) * size * f, group, n)
  move <- lapply(bumped, \(v) ((v$cut - base$cut)[cbind(inner, y)] - (v$cut - base$cut)[cbind(inner, y - 1)]) / h)
  out[, 1] <- out[, 1] + sum_by(s$add * size * f, group, n)
  for (j in seq_len(J)) out[, 1 + j] <- out[, 1 + j] + add(d1 * move[[j]])
  if (hess) {
    at <- 1 + J
    for (i in seq_len(J)) for (j in seq_len(i)) {
      at <- at + 1
      out[, at] <- out[, at] + add(d1 * (1 + d1) * move[[i]] * move[[j]])
    }
  }
  if (all_finite(out)) out
}

# Base point of the logit rows: usable only with the same weights, data and dimensions. far is the largest
# distance of the predictor from the base point
logit_base_of <- function(setup, k, y, size, dims, W) {
  b <- setup$stack_cache[[paste0("logit:", k)]]
  if (!is.null(b) && identical(b$snap, list(dims, W)) && identical(b$y, y) && identical(b$size, size)) b
}

logit_near_base <- function(setup, k, fa, G, dims, unit, values, W, far = 0.02) {
  b <- logit_base_of(setup, k, fa$y, fa$a1, dims, W)
  if (is.null(b)) return(NULL)
  out <- .logit_near(b$moments, b$g0, b$G, fa$g0, G, local_grid(setup, values, dims)$top, far)
  if (length(out) == 0) NULL else out + b$choose
}

logit_make_base <- function(setup, k, y, size, g0, G, dims, unit, values, W) {
  grid <- local_grid(setup, values, dims)
  w <- local_weights(setup, grid, dims, W)
  old <- setup$stack_cache[[paste0("logit:", k)]]
  choose <- if (!is.null(old) && identical(old$y, y) && identical(old$size, size)) old$choose else
    if (all(size == 1) && all(y == 0 | y == 1)) 0 else lchoose(size, y) * w$moments[1, ifelse(is.na(unit), 1L, unit)] * !is.na(unit)
  b <- list(snap = list(dims, W), y = y, size = size, g0 = g0, G = G, choose = choose,
    moments = .logit_base(y, size, g0, G, unit, grid$nodes, w$w, FALSE))
  assign(paste0("logit:", k), b, envir = setup$stack_cache)
  b
}

# Log-likelihood of each unit at each node
fast_unit_loglik <- function(cm, setup, k, values, unit, fa) {
  n <- affine_n_units(setup, values)
  if (fa$kind == 2L) return(local_memo(setup, paste0("units:", k), fa[c("y", "g0", "G", "a1", "a2")], \() {
    dims <- read_dims(fa$G)
    G <- fa$G[, dims, drop = FALSE]
    if (!isTRUE(all(fa$a1 > 0)) || !all_finite(fa$a1, fa$g0, G)) return(NULL)
    grid <- local_grid(setup, values, dims)
    out <- .gauss_units(fa$y, fa$g0, G, unit, grid$nodes, fa$a1, fa$a2, n, row_freq(setup, k) %||% numeric(0))
    if (!all_finite(out)) NULL else if (ncol(out) == length(grid$map)) out else .unfold(out, grid$map)
  }))
  # Differences for the standard errors move only one item at a time: change that item in the last full result
  key <- paste0("units:", k)
  now <- fa[c("g0", "G", "a1", "cut", "disc")]
  old <- setup$stack_cache[[key]]
  # When the old values are very large (a slope has run to 1e15) subtraction cannot be used: only rounding error
  # would be left
  rows <- if (!is.null(old) && old$exact && identical(old$y, fa$y)) .changed_rows(old$snap, now, length(unit), length(unit) %/% 3L)
  if (!is.null(rows)) {
    if (length(rows) == 0) return(old$val)
    before <- fa
    before[names(now)] <- old$snap
    out <- old$val + (affine_units(cm, setup, k, values, unit, fa, rows) - affine_units(cm, setup, k, values, unit, before, rows))
    if (all_finite(out)) return(out)
  }
  out <- affine_units(cm, setup, k, values, unit, fa)
  assign(key, list(snap = now, y = fa$y, val = out, exact = isTRUE(max(abs(out)) < 1e5)), envir = setup$stack_cache)
  out
}

affine_units <- function(cm, setup, k, values, unit, fa, rows = NULL) {
  whole <- is.null(rows)
  part <- fa
  at <- unit
  f <- row_freq(setup, k)
  if (!whole) {
    part[c("y", "g0")] <- list(fa$y[rows], fa$g0[rows])
    part[c("G", "cut")] <- list(fa$G[rows, , drop = FALSE], if (nrow(fa$cut) == length(unit)) fa$cut[rows, , drop = FALSE] else fa$cut)
    if (length(fa$a1) == length(unit)) part$a1 <- fa$a1[rows]
    at <- unit[rows]
    f <- f[rows]
  }
  split <- cum_rows(setup, k, part, at, memo = whole)
  if (part$kind != 0L && is.null(split)) return(affine_direct(cm, setup, k, values, unit, fa, rows = rows))
  n <- affine_n_units(setup, values)
  if (is.null(split)) {
    add <- if (all(part$a1 == 1)) 0 else lchoose(part$a1, part$y)
    logit <- part
  } else {
    add <- split$add
    logit <- split$fa
  }
  dims <- read_dims(logit$G)
  G <- logit$G[, dims, drop = FALSE]
  if (!all_finite(logit$g0, G)) return(affine_direct(cm, setup, k, values, unit, fa, rows = rows))
  grid <- local_grid(setup, values, dims)
  out <- .logit_units(logit$y, dbl(rep_len(logit$a1, length(logit$y))), logit$g0, G, split$unit %||% at, grid$nodes, n, grid$map,
    (if (is.null(split)) f else f[split$row]) %||% numeric(0))
  if (identical(add, 0)) out else out + sum_by(add * (f %||% 1), at, n)
}

# Expected contribution to a normal block (prec and num of each row). The predictor is (g0 + G t), its slope in
# the block variable x is s$B + s$D t, and sel holds the rows that are used
fast_normal_part <- function(cm, setup, k, values, fa, s, x, sel, unit, W) {
  if (!fa$kind %in% c(0L, 2L) || nrow(W) != affine_n_units(setup, values) || !all_finite(W)) return(NULL)
  whole <- length(sel) == length(unit)
  # Rows that are not used have no value of x: with such rows the original method is used
  if (fa$kind == 0L && !whole) return(NULL)
  dims <- sort(union(read_dims(fa$G), read_dims(s$D)))
  if (length(dims) > 3) return(NULL)
  G <- fa$G[sel, dims, drop = FALSE]
  D <- s$D[sel, dims, drop = FALSE]
  g0 <- if (whole) fa$g0 else fa$g0[sel]
  B <- if (whole) dbl(s$B) else dbl(s$B[sel])
  y <- if (whole) fa$y else fa$y[sel]
  a1 <- if (whole) fa$a1 else fa$a1[sel]
  if (!whole) unit <- unit[sel]
  if (!all_finite(g0, G, B, D, a1, x)) return(NULL)
  grid <- local_grid(setup, values, dims)
  w <- local_weights(setup, grid, dims, W)
  if (fa$kind == 2L) {
    if (!isTRUE(all(a1 > 0))) return(NULL)
    p <- .gauss_block(y, g0 - B * x, B, G - D * x, D, unit, w$moments, a1)
  } else {
    b <- logit_base_of(setup, k, y, a1, dims, W)
    if (is.null(b) || !identical(b$g0, g0) || !identical(b$G, G)) b <- list(moments = .logit_base(y, a1, g0, G, unit, grid$nodes, w$w, TRUE))
    p <- .logit_block(b$moments, y, a1, g0 - B * x, B, G - D * x, D, unit, w$moments)
  }
  if (all_finite(p$prec, p$num)) p
}

# Expected contribution to a variance or precision block: frequency of each row / 2 and E (y - eta)^2 / 2.
# The expression of the scale must not read the integration variable
child_gamma_part_affine <- function(cm, setup, b, child, values, weights) {
  if (!affine_available(setup) || isTRUE(child$dynamic) || is.null(child$elem)) return(NULL)
  k <- child$decl
  if (cm$families[[k]]$type != "gauss" || nrow(weights) != affine_n_units(setup, values) || !all_finite(weights)) return(NULL)
  unit <- as.integer(latent_elem(setup, k))
  fa <- affine_parts(cm, setup, k, values, unit)
  if (is.null(fa) || fa$kind != 2L) return(NULL)
  rows <- !is.na(child$elem)
  if (anyNA(unit[rows])) return(NULL)
  dims <- read_dims(fa$G)
  G <- fa$G[, dims, drop = FALSE]
  if (!all_finite(fa$g0, G)) return(NULL)
  M <- local_weights(setup, local_grid(setup, values, dims), dims, weights)$moments
  f <- row_freq(setup, k) %||% 1
  s2 <- .gauss_rows(fa$y, fa$g0, G, unit, M, fa$a1, fa$a2, TRUE) * f
  size <- M[1, ifelse(is.na(unit), 1L, unit)] * f
  c1 <- precision_coef(cm, b$var, child, values)
  if (!all_finite(s2, c1)) return(NULL)
  list(shape = sum_by(size[rows] / 2, child$elem[rows], b$n_elem), rate = sum_by(c1 * s2[rows] / 2, child$elem[rows], b$n_elem))
}

# Analytic version of placing the nodes (adapt_setup_numeric()): usable only when every row is logit or normal
# and the predictor is affine in the integration variable
place_concave <- function(cm, setup, values, start) {
  if (is.null(setup$latent) || isTRUE(setup$discrete) || length(setup$disc_cols) > 0) return(NULL)
  if (is.null(setup$stack_cache)) setup$stack_cache <- new.env(parent = emptyenv())
  parts <- list()
  for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
    unit <- as.integer(ch$elem)
    fa <- affine_parts(cm, setup, ch$decl, values, unit)
    if (is.null(fa) || !fa$kind %in% c(0L, 2L) || !all_finite(fa$y, fa$a1, fa$g0, fa$G) || !all(fa$a1 > 0)) return(NULL)
    parts[[length(parts) + 1]] <- list(kind = fa$kind, y = fa$y, a1 = rep_len(fa$a1, length(unit)), g0 = fa$g0, G = fa$G,
      unit = unit, freq = row_freq(setup, ch$decl) %||% numeric(0))
  }
  .place_concave(parts, start, setup$grid_z, as.integer(setup$grid_order %||% seq_len(ncol(start))), 50L)
}

# Second part of the Louis formula (marginal_hessian_louis()): variance of the complete-data score of each
# parameter under the posterior distribution of the nodes.
# Each entry of groups holds parameters that can be perturbed together (each governs different rows): block,
# unit (element or unit), col (free coordinate); up and down are the perturbed values.
# The coefficients of the predictor and the standard deviation use central differences; the score is analytic in
# the nodes. Takes only logit, normal and cumulative logit, returns NULL for the others
affine_louis_part <- function(cm, setup, blocks, groups, values, W, h, p) {
  n <- affine_n_units(setup, values)
  if (!affine_available(setup) || !is.null(setup$laplace) || nrow(W) != n || !all_finite(W)) return(NULL)
  tasks <- list()
  for (gr in groups) {
    b <- blocks[[gr$block]]
    if (b$prior_decl %in% setup$weighted_decls) return(NULL)
    col <- rep(NA_integer_, b$n_unit %||% b$n_elem)
    col[gr$unit] <- as.integer(gr$col)
    for (ch in b$children) {
      k <- ch$decl
      if (!k %in% setup$weighted_decls) next
      elem <- if (is.null(b$unit)) ch$elem else ch$unit_row
      if (isTRUE(ch$dynamic) || is.null(elem)) return(NULL)
      unit <- as.integer(latent_elem(setup, k))
      at <- \(v) affine_parts(cm, setup, k, v, unit)
      base <- at(values)
      if (is.null(base) || !(base$kind %in% c(0L, 2L) || (base$kind == 3L && base$otype == 1L))) return(NULL)
      up <- at(gr$up)
      down <- at(gr$down)
      if (is.null(up) || is.null(down)) return(NULL)
      task <- list(kind = base$kind, y = base$y, a1 = base$a1, g0 = base$g0, G = base$G, dg0 = (up$g0 - down$g0) / (2 * h),
        dG = (up$G - down$G) / (2 * h), dls = numeric(0), unit = unit, col = col[elem], freq = row_freq(setup, k) %||% numeric(0))
      if (base$kind == 0L && !identical(up$a1, down$a1)) return(NULL)
      if (base$kind == 2L) {
        if (!isTRUE(all(base$a1 > 0, up$a1 > 0, down$a1 > 0)) || !identical(up$a2, down$a2)) return(NULL)
        task$dls <- (log(up$a1) - log(down$a1)) / (2 * h)
      }
      if (base$kind == 3L) {
        # The constant of the cutpoint difference does not depend on the node, so it does not enter the variance
        s <- cum_rows(setup, k, base, unit)
        if (is.null(s)) return(NULL)
        dcut <- (up$cut - down$cut) / (2 * h)
        task[c("kind", "y", "a1", "g0", "G")] <- s$fa[c("kind", "y", "a1", "g0", "G")]
        task$dg0 <- task$dg0[s$row] - dcut[s$at]
        task$dG <- task$dG[s$row, , drop = FALSE]
        task$unit <- s$unit
        task$col <- task$col[s$row]
        if (length(task$freq)) task$freq <- task$freq[s$row]
      }
      if (!all_finite(task$g0, task$G, task$dg0, task$dG, task$dls)) return(NULL)
      tasks[[length(tasks) + 1]] <- task
    }
  }
  X <- local_grid(setup, values, seq_len(ncol(setup$nodes)))$nodes
  if (nrow(X) != ncol(W)) return(NULL)
  .louis_scores(tasks, X, dbl(W), dbl(setup$freq %||% rep(1, n)), as.integer(p))
}
