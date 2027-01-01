# The planner: decides how each block is updated -------------------------------

# Every estimated variable is a block. How it is updated (b$update) depends only on the expressions:
#   normal  the prior is normal (truncation is allowed), every declaration that reads it is logit, probit or normal,
#           and the block is affine in the linear predictor and does not enter a scale
#   gamma   the prior is an untruncated gamma, the children are normal or lognormal, the mean does not contain the
#           block, and the precision is 1 / sd^2 = c * x; for invgamma the variance is sd^2 = c * x
#   mh      the rest, an elementwise random walk. A block with a closed form only given auxiliary variables is also
#           noted in b$exact (R/exact_steps.R); ECM treats it as mh
# Joint steps are in attr(, "groups"): those found automatically (item steps, strongly correlated coefficients, auto
# = TRUE) and those that cut needs. A plan with cut has no objective, so ECM does not accept it
cond_plan <- function(cm, cut = NULL) keep_seed(cond_plan_impl(cm, cut))

# The numerical checks of the planner use random numbers (perturbed values); keep_seed() leaves the .Random.seed of the
# user unaffected
cond_plan_impl <- function(cm, cut = NULL) {
  cut <- check_cut(cm, cut)
  blocks <- lapply(cm$est_vars, \(v) plan_block_cut(cm, v, cut[[v]]))
  names(blocks) <- cm$est_vars
  for (v in names(cm$fixed)) {
    b <- blocks[[v]]
    if (b$update %in% c("invwishart", "wishart", "curve")) {
      stop(sprintf("jaba: fix() on single elements of `%s` is not available; it is a %s block", v, b$update), call. = FALSE)
    }
    blocks[[v]]$free <- free_mask(cm, v, b$n_elem)
    if (b$update == "dirichlet") blocks[[v]]$hold <- as.vector(cm$fixed[[v]])
  }
  for (v in intersect(names(blocks), cm$est_vars)) blocks[[v]]$labels <- elem_names(v, length(cm$values[[v]]), cm)
  for (v in names(cm$ordered)) {
    if (blocks[[v]]$update != "mh") {
      stop(sprintf("jaba: ordered() on `%s` needs an MH block; it is a %s block", v, blocks[[v]]$update),
        call. = FALSE)
    }
  }
  if (!is.null(cm$cml)) {
    if (length(cut) > 0) stop("jaba: `cut` is not available with conditional likelihood (cml)", call. = FALSE)
    blocks <- plan_cml(cm, blocks)
  }
  # With cut a vector is not drawn together with its standard deviation
  for (v in names(blocks)) {
    if (identical(blocks[[v]]$update, "curve") && length(cut) > 0) blocks[[v]]$update <- "mh"
    more <- if (is.null(cm$cml)) exact_update(cm, v, blocks[[v]])
    blocks[[v]][names(more)] <- more
  }
  out <- structure(blocks, class = "jaba_cond_plan")
  groups <- if (is.null(cm$cml)) auto_groups(cm, blocks)
  if (length(cut) > 0) groups <- c(groups, cut_groups(cm, blocks, groups))
  if (length(groups) > 0) attr(out, "groups") <- groups
  if (length(cut) > 0) attr(out, "cut") <- cut
  out
}

# cut = list(theta = "lt"): the names must be right, and theta must really be read by lt
check_cut <- function(cm, cut) {
  if (length(cut) == 0) return(NULL)
  if (!is.list(cut) || is.null(names(cut)) || !all(vapply(cut, is.character, logical(1)))) {
    stop("jaba: `cut` must be a named list, like list(theta = \"lt\")", call. = FALSE)
  }
  target <- vapply(cm$ir$decls, `[[`, character(1), "target")
  for (v in names(cut)) {
    if (v %in% names(held_whole(cm))) {
      stop(sprintf("jaba: `cut` names `%s`, which fix() holds completely, so there is nothing to cut", v), call. = FALSE)
    }
    check_block_names(v, cm$est_vars, "cut")
    readers <- unique(target[cm$ir$row_decl[var_reads(cm, v)$row]])
    bad <- setdiff(cut[[v]], readers)
    if (length(bad) > 0) {
      stop(sprintf("jaba: in `cut`, the declaration of `%s` does not read `%s`; these do: %s", bad[1], v, paste(readers, collapse = ", ")),
        call. = FALSE)
    }
  }
  cut
}

check_block_names <- function(names, choices, arg) {
  bad <- setdiff(names, choices)
  if (length(bad) == 0) return(invisible())
  stop(sprintf("jaba: in `%s`, `%s` is not a block of the model.%s The blocks are: %s", arg, bad[1], did_you_mean(bad[1], choices),
    paste(choices, collapse = ", ")), call. = FALSE)
}

# Plan after removing the declarations that are cut: they are not among the rows that read v
plan_block_cut <- function(cm, v, cut) {
  if (is.null(cut)) return(plan_block(cm, v))
  k <- which(vapply(cm$ir$decls, \(d) d$target %in% cut && d$target != v, logical(1)))
  reads <- cm$ir$reads[[v]]
  cm$ir$reads[[v]] <- reads[!cm$ir$row_decl[reads$row] %in% k, , drop = FALSE]
  b <- plan_block(cm, v)
  b$cut <- k
  b
}

# The draws after a cut do not come from one joint distribution. The result is the cut distribution (Plummer, 2015) only
# when the parameters given theta keep up with every new value of theta. Drawn one by one, the coefficients lean towards
# the old theta, so the normal blocks in the declarations that are cut are merged into one step, and the one with the most
# elements (one per person) is integrated out. Warns when this is not possible
cut_groups <- function(cm, blocks, groups) {
  used <- unlist(lapply(Filter(\(g) g$kind == "normal", groups), \(g) c(g$vars, g$out)))
  cut <- unique(unlist(lapply(blocks, `[[`, "cut")))
  out <- list()
  for (k in cut) {
    member <- Filter(\(b) is.null(b$cut) && k %in% c(b$prior_decl, vapply(b$children, `[[`, integer(1), "decl")), blocks)
    # The scales need not be drawn together
    member <- Filter(\(b) (b$exact %||% b$update) %in% c("normal", "coef", "mh", "mvnormal", "lasso"), member)
    if (length(member) < 2 || any(names(member) %in% used)) next
    member <- member[order(vapply(member, `[[`, numeric(1), "n_elem"))]
    vars <- names(member)
    last <- length(vars)
    g <- tryCatch(normal_group(cm, blocks, vars[-last], vars[last]), error = function(e) NULL) %||%
      tryCatch(normal_group(cm, blocks, vars), error = function(e) NULL)
    if (is.null(g)) {
      warning(sprintf(paste0("jaba: with this `cut` the blocks %s are drawn one after another. They follow the variable that is cut only slowly, ",
        "so their draws can be off"), paste0("`", vars, "`", collapse = ", ")), call. = FALSE)
      next
    }
    out <- c(out, list(g))
    used <- c(used, vars)
  }
  out
}

# Joint steps that are found automatically: item steps, then strongly correlated coefficients among the other blocks
auto_groups <- function(cm, blocks) {
  items <- find_item_groups(cm, blocks)
  c(items, find_line_groups(cm, blocks[setdiff(names(blocks), unlist(lapply(items, `[[`, "vars")))]))
}

# CML: the item parameters are merged into one "cml" block; theta and its hyperparameters are not updated
plan_cml <- function(cm, blocks) {
  cml <- cm$cml
  vars <- cml$item_vars
  free <- lapply(vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- vars
  blocks <- blocks[setdiff(names(blocks), c(cml$excluded, vars))]
  blocks$.cml <- list(var = ".cml", update = "cml", vars = vars, support = cml$support, free = free,
    n_elem = sum(lengths(free)), children = list())
  blocks
}

plan_block <- function(cm, v) {
  ir <- cm$ir
  prior_decl <- which(vapply(ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  if (length(prior_decl) != 1) {
    stop(sprintf("jaba: `%s` must be defined by exactly one declaration", v), call. = FALSE)
  }
  prior <- ir$decls[[prior_decl]]
  # The prior has rows only for the free elements; the length of the block follows the variable
  n_elem <- length(cm$values[[v]])
  if (prior$dist == "dmnorm") return(plan_mvn_block(cm, v, prior_decl))
  if (prior$dist %in% mat_dists) return(plan_mat_block(cm, v, prior_decl))
  # Vector-valued and discrete priors are handled first: each row of a child declaration of a Dirichlet reads the whole
  # vector and does not go through the checks of child_maps()
  if (prior$dist == "ddirch") {
    rows <- ddirch_rows(cm, prior_decl)
    # Fixed probability vectors have no prior row, but the data can read them
    all_rows <- if (is.null(cm$fixed[[v]])) rows else asplit(matrix(seq_len(n_elem), ncol = row_length(cm$fixed[[v]])), 1)
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, rows = rows,
      children = dirichlet_children(cm, v, lapply(all_rows, as.vector)), update = "dirichlet", support = c(0, 1)))
  }
  if ((is_cat_dist(prior$dist) || prior$dist == "dbern") && reads_several_in_row(cm, v, prior_decl)) {
    return(plan_discrete_joint(cm, v, prior_decl))
  }
  # The mean of a multi_normal() reads v (the means of a growth curve, the coefficients of a latent regression): these
  # declarations are handled separately, and the normal block is drawn jointly instead
  mvn_kids <- mvn_mean_children(cm, v)
  children <- child_maps(cm, v, skip = vapply(mvn_kids, `[[`, integer(1), "decl"))
  if (length(mvn_kids) > 0) {
    ok <- prior$dist == "dnorm" && !prior$truncated &&
      all(vapply(children, `[[`, character(1), "type") %in% c("logit", "probit", "gauss")) &&
      all(vapply(children, \(ch) !isTRUE(ch$dynamic) && is_affine(cm, v, ch), logical(1))) &&
      all(vapply(mvn_kids, \(ch) is_mvn_mean_affine(cm, v, ch), logical(1)))
    if (!ok) {
      stop(sprintf(paste("jaba: `%s` is read by the mean of a multi_normal(); it needs an untruncated normal",
        "prior and every reader affine in it"), v), call. = FALSE)
    }
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, children = children,
      mvn_children = mvn_kids, update = "normal", support = c(-Inf, Inf)))
  }
  if (is_cat_dist(prior$dist) || prior$dist == "dbern") {
    levels <- discrete_levels(cm, prior_decl, cm$values)
    coupled <- any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, children = children,
      update = "discrete", levels = levels, support = range(levels), coupled = coupled))
  }
  is_ord <- v %in% names(cm$ordered)
  if (is_ord || any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))) {
    return(plan_curve(cm, plan_unit_block(cm, v, prior_decl, children)))
  }
  child_types <- vapply(children, `[[`, character(1), "type")
  normal_ok <- !is_ord && prior$dist == "dnorm" &&
    all(child_types %in% c("logit", "probit", "gauss", "ald")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  scale_ok <- function(dist, power) {
    !is_ord && !normal_ok && prior$dist == dist && !prior$truncated && length(children) > 0 &&
      all(child_types == "gauss") &&
      all(vapply(children, \(ch) is_scale_linear(cm, v, ch, power), logical(1)))
  }
  gamma_ok <- scale_ok("dgamma", -2)
  invgamma_ok <- scale_ok("dinvgamma", 2)
  # A Laplace prior (double_exponential(), that is, dald with tau = 0.5) with child declarations that can be turned into
  # normals: the Bayesian lasso.
  # Gibbs uses a scale mixture of normals (one tau2 per element, 1 / tau2 is inverse Gaussian), ECM an exact CM step with
  # soft thresholding
  lasso_ok <- !is_ord && prior$dist == "dald" && !prior$truncated && is_laplace_prior(cm, prior_decl) &&
    all(child_types %in% c("logit", "probit", "gauss")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  beta_ok <- !is_ord && prior$dist == "dbeta" && !prior$truncated && length(children) > 0 &&
    all(vapply(children, \(ch) is_prob_identity(cm, v, ch), logical(1)))
  list(
    var = v,
    prior_decl = prior_decl,
    n_elem = n_elem,
    children = children,
    update = if (normal_ok) "normal" else if (lasso_ok) "lasso" else if (gamma_ok) "gamma" else if (invgamma_ok) "invgamma"
      else if (beta_ok) "beta" else "mh",
    support = block_support(cm, prior_decl),
    reach = if (normal_ok || lasso_ok) prior_reach(cm, prior_decl)
  )
}

# How large the prior allows this variable to be
prior_reach <- function(cm, k) {
  a <- tryCatch(decl_args(cm, k, cm$values), error = function(e) NULL)
  s <- max(1, unlist(a[c("sd", "sigma")]))
  if (is.finite(s)) s else 1
}

# The affine coefficient is computed as eta(t) - eta(0). When the unit of the variable is very large (1e16, coefficient
# 1e-8), the difference at t = 1 is lost in the rounding error of eta,
# so t follows the size of the variable. It is 1 for ordinary units; a power of 2, so dividing back has no rounding
affine_step <- function(b, values) {
  m <- max(b$reach, abs(values[[b$var]]), 1)
  if (is.finite(m) && m > 1e4) 2^ceiling(log2(m)) else 1
}

# The names of all functions in an expression (used to decide whether it contains user-defined R functions, so that a
# fallback to numerical checks is needed)
expr_call_heads <- function(e) {
  if (!is.call(e)) return(character())
  hd <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  unique(c(hd, unlist(lapply(as.list(e)[-1L], expr_call_heads))))
}

std_ast_funs <- c(
  "+", "-", "*", "/", "^", "pow", "(", "[", ":", "c", "ifelse", "sum", "prod", "inprod",
  "exp", "log", "log1p", "expm1", "sqrt", "abs", "sin", "cos", "tan", "tanh",
  "ilogit", "inv_logit", "expit", "plogis", "logit", "qlogis",
  "phi", "Phi", "iprobit", "pnorm", "probit", "qnorm", "icloglog", "pmax", "pmin"
)

# Checks whether any estimated variable read by the expressions still has free elements that are not fixed
expr_reads_free_est <- function(cm, exprs) {
  vs <- intersect(unique(unlist(lapply(exprs, all.vars))), cm$est_vars)
  if (length(vs) == 0L) return(FALSE)
  any(vapply(vs, \(w) any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))
}

# tau of the dald is always 0.5, and mu and sigma read no estimated variable that is not fixed (the present lasso accepts
# only constant priors)
is_laplace_prior <- function(cm, k) {
  da <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, k, cm$values)
  all(a$tau == 0.5)
}

# Precision and variance blocks: the child declaration is normal, its mean does not depend on v, and
# sd^power = c * v[elem] (c does not depend on v).
# power = -2: precision (gamma prior). power = 2: variance (inv_gamma prior). Only the expressions are looked at
is_scale_linear <- function(cm, v, child, power) {
  fam <- cm$families[[child$decl]]
  if (v %in% all.vars(fam$eta) || !one_element(cm, v, child)) return(FALSE)
  # power = 1 (standard deviation, scale of the ALD): ir_scale_trait() knows only variances and precisions, so check whether
  # the expression is of first degree in v
  if (power == 1) return(affine_in(fam$scale, v) && zero_with(fam$scale, v))
  st <- jaba.graph::ir_scale_trait(fam$scale, v)
  st$ok && identical(st$kind, if (power == -2) "precision" else "variance")
}

# 1 / sd^2 of each row when v is set to 1 (only the rows that read v). This is c for a precision block and 1 / c for a
# variance block
precision_coef <- function(cm, v, child, values) {
  fam <- cm$families[[child$decl]]
  values[[v]][] <- 1
  s <- eval_decl_short(cm, child$decl, fam$scale, values)
  1 / (if (length(s) == 1L) s else pick(s, used_rows(child$elem)))^2
}

# The declarations that read v, and which element of v each row reads
child_maps <- function(cm, v, skip = integer()) {
  ir <- cm$ir
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  out <- lapply(setdiff(sort(unique(decl)), skip), \(k) {
    d <- ir$decls[[k]]
    sub <- reads[decl == k, ]
    if (d$target == v) {
      stop(sprintf("jaba: the prior of `%s` reads `%s` itself; this is not supported", v, v), call. = FALSE)
    }
    if (anyDuplicated(sub$row)) {
      # A class variable inside the index (p[item, cls[person]]): the element read by each row depends on the current class
      elem <- index_elem(cm, k, v, cm$values)
      if (is.null(elem)) {
        # One row reads several elements (the steps d[item, 1:L] of partial credit): record the elements read by each row, and
        # update the block by "unit" instead
        return(list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows),
          type = cm$families[[k]]$type, multi = TRUE, row = sub$row - ir$gid0[k], row_elem = sub$elem))
      }
      return(list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type, dynamic = TRUE))
    }
    elem <- rep(NA_integer_, d$n_rows)
    elem[sub$row - ir$gid0[k]] <- sub$elem
    list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type)
  })
  out
}

# The support of the prior (for the MH transformation), already intersected with the known bounds of lower, upper and
# uniform(). Bounds that read an unknown do not count
block_support <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "ddirch") return(c(0, 1))
  if (d$dist %in% c("dmnorm", mat_dists)) return(c(-Inf, Inf))
  if (is_cat_dist(d$dist)) return(c(1, ncol(cat_prob_matrix(cm, k, cm$values))))
  cm$transforms[[d$target]]$support
}

# Whether the linear predictor is affine in v and the scale (sd, size) does not depend on v. Only the expressions are
# looked at
is_affine <- function(cm, v, child) {
  fam <- cm$families[[child$decl]]
  scales_free <- !any(vapply(list(fam$scale, fam$size, fam$tau), reads_any, logical(1), vars = v))
  scales_free && affine_in(fam$eta, v) && one_element(cm, v, child)
}

# Each row reads only one element of v. For fixed indices look at the read table (child_maps() marks those that read
# several as multi).
# When an index changes with a class, the index must be written the same way everywhere in the expression:
# v[z[i]] - v[w[i]] would go unnoticed when z and w happen to be equal
one_element <- function(cm, v, child) {
  if (isTRUE(child$multi)) return(FALSE)
  !isTRUE(child$dynamic) || length(unique(index_calls(cm$ir$decls[[child$decl]]$rhs, v))) == 1L
}

# Perturb the other estimated variables a little (strictly inside the support and the cone of ordered(), and without
# missing variables with a one-sided bound that start at 0)
jitter_values <- function(cm, values, include_discrete = FALSE, sd = 0.3, spread = list()) {
  # Evaluate the expressions of the truncation bounds directly: the expr_entry() that checks them would call back here
  cm$prog <- NULL
  for (w in cm$est_vars) {
    x <- values[[w]]
    k <- defining_decl(cm, w)
    d <- cm$ir$decls[[k]]
    if (is_discrete_var(cm, w)) {
      if (include_discrete) {
        n_lv <- if (d$dist == "dbern") 2L else ncol(cat_prob_matrix(cm, k, values))
        values[[w]][] <- if (d$dist == "dbern") stats::rbinom(length(x), 1, 0.5) else sample.int(max(2L, n_lv), length(x), TRUE)
      }
      next
    }
    if (d$dist == "ddirch" && length(cm$row_elems[[k]]) > 1) {
      # The probability vectors of all items have the same starting values; without a perturbation, reading the wrong item would
      # not show
      for (e in cm$row_elems[[k]]) {
        u <- x[e] * exp(stats::rnorm(length(e), 0, 0.3))
        values[[w]][e] <- u / sum(u)
      }
      next
    }
    if (d$dist %in% c("ddirch", mat_dists)) next
    s <- elem_support(cm, k)
    lo <- rep_len(sup_side(s, 1), length(x))
    hi <- rep_len(sup_side(s, 2), length(x))
    if (d$truncated) {
      bd <- decl_bounds(cm, k, values)
      e <- cm$elem_of_row[[k]]
      lo[e] <- pmax(lo[e], bd$lower)
      hi[e] <- pmin(hi[e], bd$upper)
    }
    size <- rep_len(spread[[w]] %||% sd, length(x))
    x_new <- vapply(seq_along(x), \(j) {
      sj <- c(lo[j], hi[j])
      uj <- to_free(x[j], sj)
      if (!is.finite(uj)) uj <- 0
      from_free(uj + stats::rnorm(1, 0, size[j]), sj)
    }, numeric(1))
    if (w %in% names(cm$ordered)) {
      ord <- cm$ordered[[w]]
      for (idx in split(seq_along(x_new), ord$slice)) x_new[idx] <- sort(x_new[idx])
    }
    values[[w]][] <- x_new
  }
  enforce_fixed(cm, values)
}

#' @export
print.jaba_cond_plan <- function(x, ...) {
  rows <- lapply(x, \(b) {
    kids <- vapply(c(b$children, b$mvn_children), \(ch) sprintf("%s (%s)", ch$target, ch$type), character(1))
    data.frame(
      block = b$var,
      n = b$n_elem,
      support = sprintf("(%s, %s)", min(sup_side(b$support, 1)), max(sup_side(b$support, 2))),
      children = paste(kids, collapse = ", "),
      update = if (is.null(b$own)) b$exact %||% b$update else "own"
    )
  })
  tab <- do.call(rbind, unname(rows))
  cat("jaba plan: one block per variable\n")
  print(as_cond_table(tab), n = Inf)
  for (g in attr(x, "groups")) cat(group_line(g), "\n", sep = "")
  for (v in names(attr(x, "cut"))) {
    cat(sprintf("cut: %s is drawn without the declaration of %s\n", v, paste(attr(x, "cut")[[v]], collapse = ", ")))
  }
  invisible(x)
}

group_line <- function(g) {
  if (g$kind == "item") return(sprintf("together: %s (one proposal per item, before their own draws)", g$name))
  if (is.null(g$out)) return(sprintf("together: %s", g$name))
  sprintf("marginalized: %s with %s summed out, then %s", g$name, g$out, g$out)
}


# When one row reads several elements of the block: the elements read by the same row are linked into one unit (for
# example all steps of an item).
# The block is updated by MH (Gibbs) or coordinate-wise Newton (ECM), each time moving only the h-th element of each unit;
# the objective is the total of the unit (the prior plus the rows that read this unit)
plan_unit_block <- function(cm, v, prior_decl, children) {
  n <- length(cm$values[[v]])
  parent <- seq_len(n)
  find <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  for (ch in children) {
    if (!isTRUE(ch$multi)) next
    # Link the first element of each row with the other elements of the same row. The same set of elements is repeated in many
    # rows, so only distinct pairs are looked at
    first <- ch$row_elem[match(ch$row, ch$row)]
    new <- which(!duplicated(first * (n + 1) + ch$row_elem) & first != ch$row_elem)
    for (i in new) {
      r <- find(first[i])
      s <- find(ch$row_elem[i])
      if (s != r) parent[s] <- r
    }
  }
  # Adjacent elements coupled by ordered() are merged into the same unit too, so that proposing them at the same time and
  # accepting them element by element cannot leave the ordered cone or break detailed balance
  ord <- cm$ordered[[v]]
  if (!is.null(ord)) {
    for (i in seq_along(ord$lo)) {
      r <- find(ord$lo[i])
      s <- find(ord$hi[i])
      if (s != r) parent[s] <- r
    }
  }
  root <- vapply(seq_len(n), find, integer(1))
  unit <- match(root, unique(root))
  pos <- stats::ave(seq_len(n), unit, FUN = seq_along)
  children <- lapply(children, \(ch) {
    if (isTRUE(ch$multi)) {
      first <- ch$row_elem[!duplicated(ch$row)]
      ch$unit_row <- rep(NA_integer_, length(ch$elem))
      ch$unit_row[unique(ch$row)] <- unit[first]
    } else if (isTRUE(ch$dynamic)) {
      if (max(unit) > 1) {
        stop(sprintf("jaba: `%s` has multiple coupled units and is read through a discrete index", v), call. = FALSE)
      }
      # Only one unit: whichever element is read, every row belongs to it (the expected objective of ECM sums with this table)
      ch$unit_row <- rep(1L, length(ch$elem))
    } else {
      ch$unit_row <- unit[ch$elem]
    }
    ch
  })
  sup <- block_support(cm, prior_decl)
  tr_v <- cm$transforms[[v]]
  ord_tr <- if (!is.null(ord) && !is.null(tr_v) && identical(tr_v$kind, "ordered") && !is.finite(sup[2])) {
    lo <- tr_v$info$lower %||% -Inf
    is_log <- logical(n)
    for (pos_b in tr_v$info$blocks) {
      if (is.finite(lo)) is_log[pos_b[1L]] <- TRUE
      if (length(pos_b) > 1L) is_log[pos_b[-1L]] <- TRUE
    }
    list(blocks = tr_v$info$blocks, lower = lo, is_log = is_log)
  }
  list(var = v, prior_decl = prior_decl, n_elem = n, children = children, update = "mh",
    support = sup, ordered_tr = ord_tr, unit = unit, n_unit = max(unit), pos = pos)
}

# The log conditional density of each unit of a unit block (without augmentation variables)
unit_logtarget <- function(cm, b, values) {
  out <- order_penalty(cm, b, values[[b$var]])
  out <- out + sum_by(decl_loglik(cm, b$prior_decl, values), b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  for (ch in b$children) {
    ur <- if (isTRUE(ch$dynamic)) {
      ca <- child_at(cm, ch, values)
      if (is.null(ca$elem)) stop(sprintf("jaba: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
      b$unit[ca$elem]
    } else {
      ch$unit_row
    }
    out <- out + loglik_by(cm, ch$decl, values, ur, b$n_unit)
  }
  out
}
