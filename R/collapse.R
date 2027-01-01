# Collapse of identical cases (ECM) -----------------------------------------------
#
# With one integration variable and one unit per person, persons with the same posterior node weights need only
# one E step, which is then multiplied by the number of persons. Whose weights are the same? There are two
# cases:
#
# 1. Response patterns: persons whose data are exactly the same (same items, responses, covariates). This is
#    what mirt and TAM do.
# 2. Sufficient statistics: when the slopes of all items are fixed, or share one slope c to be estimated (Rasch,
#    PCM; slopes that are known weights are fine too),
#    log p(y | t) = c s(y) t + (a constant that depends only on y) + (a term that depends only on t).
#    So the posterior distribution depends only on which items were answered, the prior and the total score sum
#    s(y). Persons with the same items and the same total score are one class, no matter which items they
#    answered correctly. The rows of the child declarations are also collapsed to "class x item x response",
#    with frequencies.
#
# The collapse is exact: the log-likelihood of a class is the mean over its members, and the members differ only
# by constants that do not depend on t,
#   sum_i log ∫ exp(l_i(t)) p(t) dt = n × log ∫ exp(mean_i l_i(t)) p(t) dt.
# Every sum in the CM steps is "quantity of the row x node weight"; multiplying the weights by the number of
# persons and the rows by the frequencies is the same as summing over every person.
#
# How it is done:
# - The child declarations keep only representative rows (in case 1 the rows of the representative person, in
#   case 2 the first row of each "class x item x response"); setup$row_freq is the frequency of each row divided
#   by the number of persons in its class.
# - The units of the integration variable become the classes. The rows that are kept may read different persons
#   of the same class, so when the integration variable is set, all these persons get the value of the class
#   (setup$scatter).
# - The objective of ecm_objective() is sum(number of persons x log marginal), and the node weights passed to
#   the CM steps are also multiplied by the number of persons.
# - The output (node weights, eap, psd) is expanded back to every person.
#
# Scope: the prior may be constant (fixed grid), or may vary with the person or the parameters (multiple groups,
# latent regression, adaptive grid).
# Out of scope (not a single one-dimensional integration variable, rows of a child declaration that do not read
# exactly one unit, no persons that can be collapsed): returns NULL and the original path is run.

collapse_setup <- function(cm, plan, setup) {
  v <- setup$latent
  joint <- isTRUE(setup$joint)
  if (length(v) != 1 || isTRUE(setup$discrete) || !is.null(setup$bifactor) || ncol(setup$nodes) != 1) return(NULL)
  if (joint) {
    if (length(setup$parts) != 1 || setup$parts[[1]]$discrete || !setup$parts[[1]]$block$update %in% c("normal", "mh")) {
      return(NULL)
    }
  } else if (!is.null(setup$grid_z) || !is.null(setup$node_array) || isTRUE(setup$prior_varies) || !is.null(setup$unit_elems)) {
    return(NULL)
  }
  N <- length(cm$values[[v]])
  kids <- setup$latent_children
  if (length(kids) == 0) return(NULL)
  # A prior that depends on parameters also has one row per person; it decides together with the child
  # declarations who can be collapsed
  priors <- lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit))
  ir <- cm$ir
  for (ch in kids) {
    d <- ir$decls[[ch$decl]]
    # Each row reads exactly one unit, not through a class index, and the response is not an estimated variable
    if (isTRUE(ch$dynamic) || isTRUE(ch$multi) || anyNA(ch$elem) || d$type != "stoch" ||
      d$target %in% cm$est_vars || !is.null(cm$row_elems[[ch$decl]]) || d$dist %in% c("dmnorm", "ddirch", mat_dists)) {
      return(NULL)
    }
  }
  for (p in priors) {
    if (!is.null(cm$row_elems[[p$decl]]) || anyNA(p$elem) || !setequal(p$elem, seq_len(N)) || anyDuplicated(p$elem)) return(NULL)
  }
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  # The way other blocks read these declarations must also be by fixed rows (class indices and the mean of
  # multi_normal are not handled)
  for (b in plan) {
    for (ch in b$children) if (ch$decl %in% decls && isTRUE(ch$dynamic)) return(NULL)
    for (ch in b$mvn_children) if (ch$decl %in% decls) return(NULL)
  }
  pat <- collapse_cached(cm, v, kids, priors, N)
  if (is.null(pat) || pat$n_patterns >= N) return(NULL)
  cm_c <- cm
  # The rows have changed, so the compiled expressions cannot be shared
  cm_c$prog <- new.env(parent = emptyenv())
  cm_c$memo <- NULL
  plan_c <- plan
  units <- list()
  for (ch in c(kids, priors)) {
    k <- ch$decl
    keep <- logical(ir$decls[[k]]$n_rows)
    keep[pat$rows[[as.character(k)]]$at] <- TRUE
    newpos <- cumsum(keep)
    grid <- ir$decls[[k]]$grid[keep, , drop = FALSE]
    cm_c$ir$decls[[k]]$grid <- grid
    cm_c$ir$decls[[k]]$n_rows <- sum(keep)
    cm_c$grid_cols[[k]] <- as.list(as.data.frame(grid))
    cm_c$elem_of_row[[k]] <- cm$elem_of_row[[k]][keep]
    cm_c$elem_same[k] <- FALSE
    if (length(cm$def_elems[[k]]) == length(keep)) cm_c$def_elems[[k]] <- cm$def_elems[[k]][keep]
    units[[as.character(k)]] <- pat$pattern[ch$elem[keep]]
    for (w in names(plan_c)) {
      plan_c[[w]]$children <- lapply(plan_c[[w]]$children, \(c) if (c$decl == k) collapse_child(c, keep, newpos) else c)
    }
  }
  # Which elements each row reads is needed only for planning; the collapsed model does not keep it
  cm_c$ir$reads <- NULL
  unit_of <- \(k) units[[as.character(k)]]
  setup_c <- setup
  setup_c$shape_cache <- new.env(parent = emptyenv())
  setup_c$n_units <- pat$n_patterns
  setup_c$rep <- pat$rep
  setup_c$n_rows_full <- vapply(ir$decls, `[[`, numeric(1), "n_rows")
  if (joint) {
    setup_c$parts[[1]]$unit_elems <- matrix(pat$rep)
    setup_c$row_unit <- units
    setup_c$prior_list <- lapply(priors, \(p) list(decl = p$decl, unit = unit_of(p$decl)))
    setup_c$latent_children <- lapply(kids, \(c) list(decl = c$decl, elem = unit_of(c$decl)))
    if (!is.null(setup$node_array)) setup_c$node_array <- setup$node_array[pat$rep, , , drop = FALSE]
  } else {
    setup_c$unit_elems <- matrix(pat$rep)
    # The unit that each row of a child declaration reads becomes the number of the class
    setup_c$latent_children <- lapply(plan_c[[v]]$children, \(c) {
      c$elem <- unit_of(c$decl)
      c
    })
  }
  setup_c$row_freq <- lapply(pat$rows, `[[`, "freq")
  setup_c$scatter <- list(elem = pat$used, unit = pat$pattern[pat$used])
  setup_c$freq <- pat$freq
  setup_c$pattern <- pat$pattern
  setup_c$by_score <- pat$by_score
  list(cm = cm_c, plan = plan_c, setup = setup_c)
}

# Keeps only the rows in keep of a child declaration (the element and unit of each row in the plan, and the row
# numbers when one row reads several elements)
collapse_child <- function(ch, keep, newpos) {
  ch$elem <- ch$elem[keep]
  if (!is.null(ch$unit_row)) ch$unit_row <- ch$unit_row[keep]
  if (!is.null(ch$row)) {
    sel <- keep[ch$row]
    ch$row_elem <- ch$row_elem[sel]
    ch$row <- newpos[ch$row[sel]]
  }
  ch
}

# Expands a grid whose units are classes back to every person (the setup returned by cond_ecm() has persons as
# units)
expand_setup <- function(full, collapsed) {
  p <- collapsed$pattern
  if (!is.null(full$node_array)) full$node_array <- collapsed$node_array[p, , , drop = FALSE]
  full$prior_varies <- collapsed$prior_varies
  if (is.matrix(collapsed$log_prior_nodes)) full$log_prior_nodes <- collapsed$log_prior_nodes[p, , drop = FALSE]
  full
}

# The classification looks only at the data and does not depend on the starting values or on which parameters
# are fixed, so it is computed only once for the same model (cond_ecm() runs several stages)
collapse_cached <- function(cm, v, kids, priors, N) {
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  targets <- unique(vapply(cm$ir$decls[decls], `[[`, character(1), "target"))
  data <- cm$values[setdiff(targets, cm$est_vars)]
  hit <- cm$memo$collapse
  if (!is.null(hit) && identical(hit$v, v) && identical(hit$decls, decls) && identical(hit$data, data)) return(hit$pat)
  pat <- collapse_patterns(cm, v, kids, priors, N)
  if (!is.null(cm$memo)) cm$memo$collapse <- list(v = v, decls = decls, data = data, pat = pat)
  pat
}

# Whether the response contributes to the integration variable as "known score x one common multiplier x t". If
# so, returns the score of each row and the base response, otherwise NULL.
#   partial credit: sum of the first y - 1 disc x slope of eta in t, logit: y x slope
# The multiplier may be a parameter to be estimated (one slope shared by all items), but not one slope for each
# item: the weights of the total score would change with the parameters.
row_score <- function(cm, v, k) {
  d <- cm$ir$decls[[k]]
  args <- jaba.graph::ir_dist_args(d)
  fam <- cm$families[[k]]
  if (d$truncated || d$target %in% unlist(lapply(args, all.vars))) return(NULL)
  pcm <- d$dist %in% c("dpcm", "dtppcm")
  if (pcm) {
    if (v %in% c(all.vars(args$cut), all.vars(args$disc))) return(NULL)
    eta <- args$eta
    L <- ncol(eval_decl_mat(cm, k, args$cut, cm$values))
  } else if (fam$type == "logit" && !any(all.vars(fam$size) %in% cm$est_vars)) {
    eta <- fam$eta
  } else {
    return(NULL)
  }
  # The total score is a sufficient statistic only when the predictor is a straight line over the whole range, and
  # the slope must have the form "known number x one number shared by all rows". Looks only at the expression:
  # putting in values and comparing ratios says nothing about other places (max(a[item], .5), 1 + ilogit(k[item]))
  slope <- jaba.graph::ir_linear_form(eta, v, env = cm$input_env)
  if (!slope$single_elem || !identical(slope$degree, 1L) || !shared_factor(cm, d, slope$c1) || !shared_factor(cm, d, args$disc)) return(NULL)
  # Coefficient of each category (other than the base category) in each row. Whatever the shared multiplier is,
  # the result after division is the same, so it is set to 1 (the starting value may be 0)
  one <- cm$values
  for (w in intersect(c(all.vars(slope$c1), all.vars(args$disc)), cm$est_vars)) one[[w]][free_mask(cm, w, length(one[[w]]))] <- 1
  at <- function(t) {
    one[[v]][] <- t
    eval_decl(cm, k, eta, one)
  }
  b <- at(1) - at(0)
  if (!pcm) {
    A <- matrix(b)
  } else {
    A <- matrix(if (is.null(args$disc)) 1 else eval_decl_mat(cm, k, args$disc, one), d$n_rows, L) * b
    for (h in seq_len(L)[-1]) A[, h] <- A[, h] + A[, h - 1]
  }
  ref <- which.max(abs(A))
  if (length(ref) == 0 || !all(is.finite(A)) || A[ref] == 0) return(NULL)
  # Removes rounding error: equal total scores must give the same number
  A <- signif(A / A[ref], 12)
  y <- decl_target(cm, k, cm$values)
  if (pcm) list(score = cbind(0, A)[cbind(seq_along(y), y)], base = 1) else list(score = y * A[, 1], base = 0)
}

# Whether the expression is "a number that reads only data x a number that is the same in every row"
shared_factor <- function(cm, d, e) {
  if (is.null(e) || is.numeric(e)) return(TRUE)
  est <- intersect(all.vars(e), cm$est_vars)
  if (!any(vapply(est, \(w) is_discrete_var(cm, w) || any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))) return(TRUE)
  if (is.name(e)) return(length(cm$values[[as.character(e)]]) == 1L)
  a <- call_args(e)
  fn <- call_name(e)
  if (fn == "[") return(!any(all.vars(e) %in% d$index_names) && all(vapply(a[-1L], \(i) length(i) == 1L && is.numeric(i), logical(1))))
  if (fn %in% c("(", "*", "/") || fn == "-" && length(a) == 1L) return(all(vapply(a, \(x) shared_factor(cm, d, x), logical(1))))
  if (any(all.vars(e) %in% d$index_names)) return(FALSE)
  all(vapply(a, \(x) shared_factor(cm, d, x), logical(1)))
}

# Key of each row of declaration k: the values in this row of every part of the right-hand side that reads only
# data (covariates, the item in a[item]), leaving out the estimated variables. The expression is the same in all
# rows, so two rows with the same values are the same function of the parameters, and there is no need to try
# parameter values. The index of the integration variable itself does not count (that is the unit). Returns NULL
# when the evaluation fails
row_key <- function(cm, v, k) {
  d <- cm$ir$decls[[k]]
  parts <- list()
  walk <- function(e) {
    if (identical(e, quote(expr = ))) return(invisible())
    used <- all.vars(e)
    if (!any(used %in% cm$est_vars)) {
      if (any(used %in% d$index_names)) parts[[length(parts) + 1]] <<- e
      return(invisible())
    }
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && identical(e[[2]], as.name(v))) return(invisible())
    for (a in as.list(e)[-1]) walk(a)
  }
  walk(d$rhs)
  tryCatch(unlist(lapply(unique(parts), \(e) {
    M <- eval_decl_mat(cm, k, e, cm$values)
    if (nrow(M) != d$n_rows) stop("shape")
    lapply(seq_len(ncol(M)), \(j) M[, j])
  }), recursive = FALSE) %||% list(), error = function(e) NULL)
}

# The class of each person: pattern (length N, number of the class), rep (representative person of each class),
# freq (number of persons), rows (rows kept in each declaration, with frequencies), used (persons read by the
# rows that are kept). All keys are combined as integer codes, vectorised; paste() is not called row by row or
# person by person.
collapse_patterns <- function(cm, v, kids, priors, N) {
  ir <- cm$ir
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  if (is.null(ir$reads)) return(NULL)
  # A row that reads two elements of the integration variable (for example theta[p] - theta[q]) is not handled
  if (anyDuplicated(var_reads(cm, v)$row)) return(NULL)
  unit <- integer()
  code <- numeric()
  offset <- 0
  total <- list()
  by_score <- list()
  for (ch in c(kids, priors)) {
    k <- ch$decl
    d <- ir$decls[[k]]
    is_prior <- d$target == v
    suff <- if (!is_prior) tryCatch(row_score(cm, v, k), error = function(e) NULL)
    if (!is.null(suff)) total <- c(total, list(round(sum_by(suff$score, ch$elem, N), 8)))
    cols <- if (is_prior || !is.null(suff)) list() else list(decl_target(cm, k, cm$values))
    key <- row_key(cm, v, k)
    if (is.null(key)) return(NULL)
    cols <- c(list(rep(1, d$n_rows)), cols, key)
    kk <- combine_codes(do.call(cbind, cols))
    if (!is.null(suff)) by_score[[as.character(k)]] <- combine_codes(cbind(kk, decl_target(cm, k, cm$values)))
    # Rows of different declarations are never equal: the codes get an offset
    code <- c(code, kk + offset)
    offset <- offset + max(kk, 0)
    unit <- c(unit, ch$elem)
  }
  # Key of a person: the codes of all rows of that person (sorted), padded with 0 for persons with fewer rows,
  # plus the total score
  pattern <- combine_codes(do.call(cbind, c(list(ragged_matrix(unit, code, N)), total)))
  P <- max(pattern)
  rep <- match(seq_len(P), pattern)
  freq <- tabulate(pattern, P)
  is_rep <- logical(N)
  is_rep[rep] <- TRUE
  used <- rep
  rows <- list()
  for (ch in c(kids, priors)) {
    key <- as.character(ch$decl)
    if (is.null(by_score[[key]])) {
      rows[[key]] <- list(at = which(is_rep[ch$elem]), freq = NULL)
      next
    }
    cls <- pattern[ch$elem]
    g <- combine_codes(cbind(cls, by_score[[key]]))
    at <- match(seq_len(max(g)), g)
    rows[[key]] <- list(at = at, freq = tabulate(g, length(at)) / freq[cls[at]])
    used <- c(used, ch$elem[at])
  }
  list(pattern = pattern, rep = rep, freq = freq, n_patterns = P, rows = rows, used = unique(used),
    by_score = length(by_score) > 0)
}

# Sorts the values of each group (group is 1..n) and puts them in one row, padded with 0 where the lengths
# differ (all values are >= 1)
ragged_matrix <- function(group, x, n) {
  o <- order(group, x)
  group <- group[o]
  x <- x[o]
  cnt <- tabulate(group, n)
  M <- matrix(0, n, max(cnt, 1))
  if (length(x) > 0) M[cbind(group, sequence(cnt[cnt > 0]))] <- x
  M
}

# Gives the same code to rows of a matrix (numeric, may contain NaN and Inf) that are exactly equal (from 1, in
# order of first occurrence)
combine_codes <- function(M) {
  code <- rep(1, nrow(M))
  for (j in seq_len(ncol(M))) {
    x <- match(M[, j], unique(M[, j]))
    u <- (code - 1) * max(x) + x
    code <- match(u, unique(u))
  }
  code
}
