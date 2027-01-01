# The own unit of each parameter ---------------------------------------------------------
#
# When the data change unit (y times 1e6, x times 1e-6), the parameters change along. The step of the differences, the
# limit of the step, the length of the extrapolation and the stopping conditions must all change along for the result
# to be the same. param_sizes() derives the typical size of each element from the data and the expressions: in the mean
# of a normal row, each added term is as large as the standard deviation of y; each term inside a link function is
# about 1; the size of a coefficient is the size of its term divided by what it is multiplied by. The prior is used only
# when the expressions do not give a size.
# In ECM, parameters without a range use x / size as the unbounded scale (with_units()). Parameters with a range are on
# the log or logit scale, which has no unit in the first place.
# size is a power of 2: multiplying and dividing are exact, and parameters of size about 1 are exactly as without a change
# of unit.

location_scale <- list(dnorm = c("mean", "sd"), dlnorm = c("meanlog", "sdlog"), dt = c("mu", "sigma"), dlogis = c("location", "scale"),
  dald = c("mu", "sigma"), dshash = c("mu", "sigma"))

# Functions whose argument has size 1 (log or logit scale)
unit_free_funs <- c("exp", "ilogit", "expit", "plogis", "phi", "iprobit", "pnorm", "tanh", "log1p", "expm1", "sin", "cos", "atan", "logit",
  "probit", "qlogis", "qnorm", "log1mexp", "inv_cloglog", "icloglog")
# Those among them whose value at 0 is 0
zero_at_zero <- c("tanh", "sin", "atan", "log1p", "expm1")

# Returns size (one vector per variable, NA where it cannot be derived), loads (a coefficient multiplied by another
# variable to be estimated), saddle (those for which the whole coefficient is 0 when they are 0), alive (the d of
# (a + d * x) * theta: a is not 0, so d can get away even when it starts from 0), and start (standard deviations and
# coefficients written as an expression, such as the exp(lu) of exp(lu) * z: where they start)
param_sizes <- function(cm) {
  hit <- cm$memo$sizes
  if (!is.null(hit) && identical(hit$values, cm$values)) return(hit$out)
  # Expressions that cannot be walked to the end: use the size of the starting values themselves; the fit can still run
  out <- tryCatch(keep_seed(param_sizes_impl(cm)), error = function(e) {
    if (isTRUE(getOption("jaba.debug"))) stop(e)
    list(size = lapply(cm$values[cm$est_vars], \(x) pmax(1, abs(as.numeric(x)))), loads = lapply(cm$values[cm$est_vars], \(x) logical(length(x))),
      saddle = lapply(cm$values[cm$est_vars], \(x) logical(length(x))), alive = lapply(cm$values[cm$est_vars], \(x) logical(length(x))), start = list())
  })
  if (!is.null(cm$memo)) cm$memo$sizes <- list(values = cm$values, out = out)
  out
}

param_sizes_impl <- function(cm) {
  est <- cm$est_vars
  values <- cm$values
  length_of <- vapply(values[est], length, integer(1))
  size <- lapply(length_of, \(n) rep(NA_real_, n))
  loads <- saddle <- alive <- dead <- lapply(length_of, logical)
  start <- list()
  latent <- cm$latent$quadrature
  classes <- cm$latent$sum
  fixed_size <- character()
  # Integrated variables: use the standard deviation of the prior when it is constant
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% latent) next
    s <- if (d$dist == "dmnorm") {
      tryCatch(sqrt(diag(solve(mvn_prior(cm, k, values)$prec[[1]]))), error = function(e) NULL)
    } else if (d$dist %in% names(location_scale)) {
      a <- jaba.graph::ir_dist_args(d)[[location_scale[[d$dist]][2]]]
      if (!any(all.vars(a) %in% est)) eval_decl(cm, k, a, values)
    }
    reads <- any(all.vars(d$rhs) %in% est)
    if (is.null(s) || !all(is.finite(s) & s > 0)) next
    n <- length_of[[d$target]]
    # After identical persons are collapsed, s has one value per merged class, and its length need not divide n
    size[[d$target]][] <- rep_len(if (d$dist == "dmnorm") rep(s, each = n / length(s)) else s, n)
    if (!reads || d$dist != "dmnorm") fixed_size <- c(fixed_size, d$target)
  }
  value_of <- function(k, e) tryCatch(eval_decl_mat(cm, k, e, values), error = function(e) NULL)
  has_est <- function(e) any(all.vars(e) %in% est)
  is_leaf <- function(e) is.name(e) || (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% est)
  leaf_ids <- function(k, e) {
    v <- as.character(if (is.name(e)) e else e[[2]])
    # A class variable as an index: each row may read any of the elements
    if (!is.name(e) && any(all.vars(as.call(as.list(e)[-2])) %in% est)) return(list(var = v, ids = NULL))
    vals <- values
    vals[[v]][] <- seq_along(vals[[v]])
    list(var = v, ids = tryCatch(eval_decl_mat(cm, k, e, vals), error = function(e) NULL))
  }
  # The typical size of an expression (one per row, or rows × columns)
  typical <- function(k, e) {
    if (!has_est(e)) return(abs(value_of(k, e) %||% NA_real_))
    if (is_leaf(e)) {
      l <- leaf_ids(k, e)
      s <- size[[l$var]]
      x <- abs(as.numeric(values[[l$var]]))
      s <- ifelse(is.na(s) & x > 0, x, s)
      if (is.null(l$ids)) return(matrix(stats::median(s)))
      return(matrix(s[l$ids], nrow(l$ids)))
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    a <- as.list(e)[-1]
    if (fn == "(") return(typical(k, a[[1]]))
    if (fn == "inprod" && length(a) == 2) return(row_norm(times(typical(k, a[[1]]), typical(k, a[[2]]))))
    if (fn == "sum" && length(a) == 1) return(row_norm(typical(k, a[[1]])))
    if (fn %in% c("+", "-") && length(a) == 1) return(typical(k, a[[1]]))
    if (fn %in% c("+", "-")) {
      x <- typical(k, a[[1]])
      y <- typical(k, a[[2]])
      if (all(is.na(x))) return(y)
      if (all(is.na(y))) return(x)
      one <- 0 * times(x, y) + 1
      return(sqrt(times(one, x)^2 + times(one, y)^2))
    }
    if (fn == "*") return(times(typical(k, a[[1]]), typical(k, a[[2]])))
    if (fn == "/") return(times(typical(k, a[[1]]), 1 / typical(k, a[[2]])))
    if (fn == "sqrt") return(sqrt(typical(k, a[[1]])))
    if (fn %in% c("^", "pow") && length(a) == 2 && !has_est(a[[2]])) {
      x <- typical(k, a[[1]])
      p <- value_of(k, a[[2]])
      one <- 0 * times(x, p) + 1
      return(times(one, x)^times(one, p))
    }
    out <- abs(value_of(k, e) %||% NA_real_)
    ifelse(is.finite(out) & out > 0, out, NA_real_)
  }
  # Multiply rows × columns by one per row: the shorter side is recycled row by row (storage is column-major, so plain
  # recycling goes row by row)
  times <- function(x, y) {
    if (length(x) < length(y)) return(times(y, x))
    if (length(y) == 1 || length(x) == length(y)) {
      if (!is.matrix(x) && is.matrix(y) && length(y) > 1) dim(x) <- dim(y)
      return(x * as.numeric(y))
    }
    if (is.matrix(x) && is.matrix(y) && nrow(y) == 1 && ncol(y) == ncol(x)) y <- rep(as.numeric(y), each = nrow(x))
    x * rep_len(as.numeric(y), length(x))
  }
  row_norm <- function(x) if (is.matrix(x) && ncol(x) > 1) matrix(sqrt(rowSums(x^2, na.rm = TRUE)), nrow(x)) else x
  # Walk through the expression and record the size of each leaf. S is the size of this expression; load: this part is
  # multiplied by another variable to be estimated; plain: only additions and subtractions from the root to here;
  # zero: all functions from the multiplication sign to here have the value 0 at 0 (exp() does not)
  notes <- list()
  bare <- function(e) if (is.call(e) && identical(e[[1]], as.name("("))) bare(e[[2]]) else e
  factors <- list()
  # Each factor of a product assumes that the others do not move, so changing them together overshoots: a * b * d and a^3
  # get further away in every round.
  # with is the total degree of the factors multiplied with this leaf (itself has degree 1); moving only a step of
  # 1 / (1 + with) on the log scale gets there in one round.
  # A product of two different variables (a * b) does not get further away and keeps its original step; by holds the
  # variables read by the factors multiplied with it
  degree <- function(k, e) {
    if (!has_est(e)) return(0)
    if (is_leaf(e)) return(if (as.character(if (is.name(e)) e else e[[2]]) %in% fixed_size) 0 else 1)
    a <- as.list(e)[-1]
    switch(if (is.name(e[[1]])) as.character(e[[1]]) else "", "(" = , "+" = , "-" = , sum = max(vapply(a, \(x) degree(k, x), numeric(1))),
      "*" = , "/" = , inprod = sum(vapply(a, \(x) degree(k, x), numeric(1))), sqrt = degree(k, a[[1]]) / 2,
      "^" = , pow = if (has_est(a[[2]])) 0 else degree(k, a[[1]]) * power_of(k, a[[2]]), 0)
  }
  power_of <- function(k, e) {
    p <- mean(abs(value_of(k, e) %||% 1))
    if (is.finite(p)) p else 1
  }
  damp <- function(S, old, with) {
    if (with == 0) return(S)
    ok <- is.finite(old) & old > 0
    S[ok] <- (S^(1 / (1 + with)) * old^(with / (1 + with)))[ok]
    S
  }
  own_size <- function(v) {
    x <- abs(as.numeric(values[[v]]))
    ifelse(is.na(size[[v]]) & x > 0, x, size[[v]])
  }
  moves <- FALSE
  walk <- function(k, e, S, load = FALSE, plain = TRUE, zero = TRUE, with = 0, by = character()) {
    if (!has_est(e)) return(invisible())
    if (is_leaf(e)) {
      l <- leaf_ids(k, e)
      if (with <= 1 && !l$var %in% by) with <- 0
      n <- length_of[[l$var]]
      if (is.null(l$ids)) {
        w <- 1 / damp(as.numeric(S), rep_len(stats::median(own_size(l$var)), length(S)), with)^2
        w <- w[is.finite(w) & w >= 0]
        note <- list(var = l$var, sum = rep(mean(w), n), n = rep(1, n))
      } else {
        w <- as.numeric(times(l$ids * 0 + 1, S))
        ids <- rep_len(as.numeric(l$ids), length(w))
        w <- 1 / damp(w, own_size(l$var)[ids], with)^2
        ok <- is.finite(w) & !is.na(ids)
        note <- list(var = l$var, sum = sum_by(w[ok], ids[ok], n), n = tabulate(ids[ok], n))
      }
      notes[[length(notes) + 1]] <<- c(note, load = load, plain = plain, zero = zero, alive = moves)
      return(invisible())
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    a <- as.list(e)[-1]
    # Variables inside an index have no unit
    if (fn == "[") return(invisible())
    if (fn == "(") return(walk(k, a[[1]], S, load, plain, zero, with, by))
    if (fn %in% c("+", "-", "sum")) return(for (x in a) walk(k, x, S, load, plain && fn != "sum", zero, with, by))
    if (fn == "inprod" && length(a) == 2) {
      fn <- "*"
      plain <- FALSE
    }
    if (fn == "*") {
      for (i in 1:2) {
        other <- a[[3 - i]]
        to <- times(S, 1 / typical(k, other))
        now <- is_load(a[[i]], other)
        # A coefficient written as an expression: its size is decided by the whole expression
        if (now && any(all.vars(other) %in% latent) && !is_leaf(bare(a[[i]])) && NCOL(to) == 1) {
          factors[[paste(k, paste(deparse(a[[i]]), collapse = ""))]] <<- list(decl = k, arg = a[[i]], latent = TRUE, factor = TRUE, to = as.numeric(to))
          x <- value_of(k, a[[i]])
          moves <<- !is.null(x) && isTRUE(mean(abs(x) > 1e-6 * as.numeric(to)) > 0.5)
        }
        walk(k, a[[i]], to, load || now, FALSE, zero, with + degree(k, other), c(by, all.vars(other)))
        moves <<- FALSE
      }
      return(invisible())
    }
    if (fn == "/") {
      # The size of the denominator is "numerator / the size of this part"
      walk(k, a[[1]], times(S, typical(k, a[[2]])), load, FALSE, zero, with + degree(k, a[[2]]), c(by, all.vars(a[[2]])))
      return(walk(k, a[[2]], times(typical(k, a[[1]]), 1 / S), load, FALSE, FALSE, with + degree(k, a[[1]]), c(by, all.vars(a[[1]]))))
    }
    if (fn == "sqrt") return(walk(k, a[[1]], times(2 * S, typical(k, e)), load, FALSE, zero, with, by))
    if (fn %in% c("^", "pow") && length(a) == 2 && !has_est(a[[2]])) {
      # The size of x^p is S: x is S^(1 / p)
      p <- value_of(k, a[[2]])
      if (is.null(p) || !all(is.finite(p) & p != 0)) return(invisible())
      base <- times(0 * S + 1, 0 * p + 1)
      return(walk(k, a[[1]], times(base, S)^times(base, 1 / p), load, FALSE, zero && all(p > 0), with / power_of(k, a[[2]]), by))
    }
    if (fn == "log") return(walk(k, a[[1]], typical(k, a[[1]]), load, FALSE, FALSE))
    if (fn %in% unit_free_funs) return(walk(k, a[[1]], 1, load, plain, zero && fn %in% zero_at_zero))
    invisible()
  }
  # When two variables to be estimated are multiplied, the side with fewer elements is the coefficient. Integrated variables
  # are not coefficients
  is_load <- function(e, other) {
    mine <- setdiff(intersect(all.vars(e), est), classes)
    yours <- setdiff(intersect(all.vars(other), est), classes)
    if (length(mine) == 0 || length(yours) == 0 || any(mine %in% latent)) return(FALSE)
    any(yours %in% latent) || max(length_of[mine]) < max(length_of[yours])
  }
  collect <- function(notes) {
    new <- lapply(length_of, \(n) list(sum = numeric(n), n = numeric(n)))
    for (x in notes) {
      new[[x$var]]$sum <- new[[x$var]]$sum + x$sum
      new[[x$var]]$n <- new[[x$var]]$n + x$n
      if (isTRUE(x$load)) loads[[x$var]][x$n > 0] <<- TRUE
      if (isTRUE(x$load) && isTRUE(x$zero)) saddle[[x$var]][x$n > 0] <<- TRUE
      if (isTRUE(x$alive)) alive[[x$var]][x$n > 0] <<- TRUE else if (isTRUE(x$load)) dead[[x$var]][x$n > 0] <<- TRUE
    }
    old <- size
    for (v in setdiff(est, fixed_size)) {
      s <- 1 / sqrt(new[[v]]$sum / new[[v]]$n)
      ok <- is.finite(s) & s > 0
      size[[v]][ok] <<- s[ok]
    }
    !identical(is.na(unlist(old)), is.na(unlist(size))) || any(abs(log(unlist(size) / unlist(old))) > 0.1, na.rm = TRUE)
  }
  y_size <- list()
  for (pass in 1:8) {
    notes <- list()
    for (k in rev(cm$decl_order)) {
      d <- cm$ir$decls[[k]]
      if (d$type != "stoch" || !has_est(d$rhs)) next
      args <- jaba.graph::ir_dist_args(d)
      dist <- sub("^d_cens_", "", d$dist)
      is_y <- !d$target %in% est
      e <- cm$elem_of_row[[k]]
      own <- if (is_y) {
        y <- decl_target(cm, k, values)
        y_size[[as.character(k)]] <- y_size[[as.character(k)]] %||% row_sizes(cm, k, if (dist == "dlnorm") log(y) else y, est, latent, classes)
      } else size[[d$target]][e]
      fam <- cm$families[[k]]
      if (fam$type %in% c("logit", "probit")) {
        walk(k, fam$eta, 1)
      } else if (!is.null(location_scale[[dist]])) {
        nm <- location_scale[[dist]]
        if (!all(is.na(own))) {
          walk(k, args[[nm[1]]], own)
          if (has_est(args[[nm[2]]])) {
            walk(k, args[[nm[2]]], own)
            if (pass == 1 || is.null(start[[as.character(k)]])) start[[as.character(k)]] <- list(decl = k, arg = args[[nm[2]]], latent = d$target %in% latent)
            start[[as.character(k)]]$to <- own
          }
        }
        for (a in args[setdiff(names(args), nm)]) walk(k, a, 1)
      } else if (is_y) {
        avg <- mean(abs(decl_target(cm, k, values)))
        for (i in seq_along(args)) {
          a <- args[[i]]
          s <- switch(names(args)[i], lambda = avg, rate = 1 / avg, scale = avg, shape1 = , shape2 = typical(k, a), 1)
          walk(k, a, s)
        }
      }
    }
    if (!collect(notes) && pass > 2) break
  }
  # The remaining ones: the standard deviation of the prior, or failing that the size of the starting value
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% est || d$dist %in% c("dmnorm", "ddirch", mat_dists)) next
    e <- cm$elem_of_row[[k]]
    miss <- is.na(size[[d$target]][e])
    if (!any(miss)) next
    nm <- location_scale[[d$dist]][2]
    s <- if (length(nm) == 1 && !is.na(nm)) tryCatch(eval_decl(cm, k, jaba.graph::ir_dist_args(d)[[nm]], values), error = function(e) NULL)
    s <- if (is.null(s)) rep(NA_real_, length(e)) else rep_len(s, length(e))
    # A very wide prior does not tell the size
    s[!is.finite(s) | s <= 0 | s > 100] <- 1
    size[[d$target]][e[miss]] <- pmax(s, abs(values[[d$target]][e]))[miss]
  }
  size <- lapply(size, \(s) ifelse(is.finite(s) & s > 0, s, 1))
  list(size = size, loads = loads, saddle = saddle, alive = Map(\(a, d) a & !d, alive, dead), start = c(start, factors))
}

# How large the y of each row is: the standard deviation. When the standard deviation parameter has several elements (one
# per item), the items can have different units, so it is computed item by item
row_sizes <- function(cm, k, y, est, latent, classes) {
  d <- cm$ir$decls[[k]]
  nm <- location_scale[[sub("^d_cens_", "", d$dist)]]
  # t, logistic and asymmetric Laplace tolerate outliers, but the standard deviation is decided entirely by the outliers:
  # when the two differ a lot, look at the middle half of the data
  tails <- isTRUE(sub("^d_cens_", "", d$dist) %in% c("dt", "dlogis", "dald"))
  spread <- function(x) {
    x <- x[is.finite(x)]
    s <- if (length(x) > 1) stats::sd(x) else NA_real_
    mid <- if (tails && length(x) > 1) stats::IQR(x) / 1.35 else 0
    if (isTRUE(mid > 1e-14 * max(abs(stats::median(x)), 0) && s > 5 * mid)) return(mid)
    if (is.finite(s) && s > 1e-14 * max(abs(x))) s else NA_real_
  }
  all_of <- spread(y)
  if (is.na(all_of)) all_of <- max(abs(y[is.finite(y)]), 0)
  if (!isTRUE(all_of > 0)) all_of <- 1
  out <- rep(all_of, length(y))
  if (is.null(nm)) return(out)
  arg <- jaba.graph::ir_dist_args(d)[[nm[2]]]
  vars <- setdiff(intersect(all.vars(arg), est), c(latent, classes))
  if (length(vars) == 0 || any(all.vars(arg) %in% c(latent, classes))) return(out)
  key <- NULL
  for (v in vars) {
    # Replace each element by a different number; the value of the expression then tells which elements this row reads
    vals <- cm$values
    vals[[v]][] <- 1 + seq_along(vals[[v]]) / length(vals[[v]])
    a <- tryCatch(eval_decl_short(cm, k, arg, vals), error = function(e) 1)
    vals[[v]][] <- 1
    b <- tryCatch(eval_decl_short(cm, k, arg, vals), error = function(e) 1)
    key <- cbind(key, rep_len(signif(a / b, 10), length(y)))
  }
  g <- match(do.call(paste, as.data.frame(key)), unique(do.call(paste, as.data.frame(key))))
  # With too many groups (one standard deviation per row) the units cannot be told apart
  if (max(g) == 1 || max(g) > length(y) / 3) return(out)
  s <- vapply(split(y, g), spread, numeric(1))
  s[is.na(s)] <- all_of
  unname(s[g])
}

# Starting values: changed only when very far from the unit of the data. Coefficients do not start from 0 (when the
# coefficient or standard deviation of a random effect is 0, 0 is a saddle point)
start_scale <- function(cm, plan, values = cm$values) {
  p <- param_sizes(cm)
  skip <- c(cm$latent$quadrature, cm$latent$sum, names(cm$ordered), names(cm$source$inits))
  far <- function(x, to, by = 30) !(x / to > 1 / by & x / to < by)
  for (v in setdiff(cm$est_vars, skip)) {
    x <- as.numeric(values[[v]])
    s <- p$size[[v]]
    on <- p$saddle[[v]]
    if (!any(on) || length(x) != length(s)) next
    # Those with bounds on both sides (correlations): at most a quarter of the range
    range <- plan[[v]]$support %||% c(-Inf, Inf)
    s <- pmin(s, (sup_side(range, 2) - sup_side(range, 1)) / 4)
    none <- on & abs(x) < 1e-6 * s
    zero <- none & !p$alive[[v]]
    out <- on & !none & far(abs(x), s)
    # The sizes differ a little from each other, so that two coefficients estimated together do not stay equal forever
    x[zero] <- (s * (0.7 + 0.1 * cos(2.4 * seq_along(x))))[zero]
    x[out] <- (sign(x) * s / 2)[out]
    if (any(zero | out)) values[[v]][] <- back_inside(x, plan[[v]]$support, s)
  }
  for (a in p$start) {
    if (all(is.na(a$to))) next
    now <- tryCatch(eval_decl(cm, a$decl, a$arg, values), error = function(e) NULL)
    if (is.null(now)) next
    to <- a$to * if (isTRUE(a$latent)) 0.5 else 1
    v <- scale_leaf(cm, a$arg, skip)
    if (is.null(v)) next
    # The starting value lies on a flat stretch (s = 1 in pmax(s, 20)): moving s a little has no effect and ECM cannot leave
    # either, so it is changed even when the difference is small
    stuck <- bends(a$arg, v) && flat_at(cm, a$decl, a$arg, plan[[v]], now, values)
    # The expression of a coefficient can change sign (a + d * x), and a few rows near 0 do not count as too small: look at
    # whether more than half of the rows are
    off_size <- if (isTRUE(a$factor)) mean(far(abs(now), to, 8)) > 0.5 else any(far(abs(now), to, 30))
    if (!stuck && !isTRUE(off_size)) next
    new <- solve_scale(cm, a$decl, a$arg, plan[[v]], to, values)
    if (is.null(new)) next
    if (stuck) {
      # Do not change when the expression cannot get closer to the size of the data (the standard deviation of the data is below
      # 20)
      then <- tryCatch(eval_decl(cm, a$decl, a$arg, new), error = function(e) NULL)
      off <- \(x) stats::median(abs(log(abs(x) / to)), na.rm = TRUE)
      if (is.null(then) || !isTRUE(off(then) < off(now) - 0.05)) next
    }
    new[[v]][] <- back_inside(as.numeric(new[[v]]), plan[[v]]$support, p$size[[v]])
    values <- new
  }
  values <- enforce_fixed(cm, values)
  if (all(is.finite(unlist(values[cm$est_vars])))) values else cm$values
}

# The starting value lies on a flat stretch: when the variable moves a little (1%), no value of the expression changes
flat_at <- function(cm, k, arg, b, now, values) {
  if (is.null(b)) return(FALSE)
  x <- values[[b$var]]
  move <- function(sign) {
    values[[b$var]][] <- if (all(sup_open(b$support))) x + sign * 0.01 * pmax(1, abs(x)) else from_free(to_free(x, b$support) + sign * 0.01, b$support)
    enforce_fixed(cm, values)
  }
  all(vapply(c(-1, 1), \(s) isTRUE(all.equal(tryCatch(eval_decl(cm, k, arg, move(s)), error = function(e) NULL), now, tolerance = 1e-12)), logical(1)))
}

# Elements that went out of range (a correlation in (-1, 1)) are put back inside the range, a tenth of the width away from
# that side (a tenth of the size of the element when the other side has no bound).
# Not put back to the original value: a coefficient of 0 may be a saddle point. edge = TRUE: stopping on the bound is
# fine too
back_inside <- function(x, support, size = 1, edge = FALSE) {
  if (is.null(support)) return(x)
  lo <- rep_len(sup_side(support, 1), length(x))
  hi <- rep_len(sup_side(support, 2), length(x))
  size <- if (length(size) == length(x)) size else rep(1, length(x))
  gap <- if (edge) 0 else ifelse(is.finite(hi - lo), hi - lo, size) / 10
  ifelse(if (edge) x < lo else x <= lo, lo + gap, ifelse(if (edge) x > hi else x >= hi, hi - gap, x))
}

# The variable whose size can be adjusted in the expression of a standard deviation: the only one, or one that enters only
# by addition (the l0 of exp(l0 + l1 * x))
scale_leaf <- function(cm, arg, skip) {
  vars <- setdiff(intersect(all.vars(arg), cm$est_vars), skip)
  if (length(vars) == 0) return(NULL)
  if (length(vars) == 1) return(vars)
  add <- character()
  walk <- function(e) {
    if (is.name(e)) return(add <<- c(add, as.character(e)))
    if (!is.call(e) || !is.name(e[[1]])) return(NULL)
    fn <- as.character(e[[1]])
    if (fn == "[") return(add <<- c(add, as.character(e[[2]])))
    if (fn %in% c("+", "(", "exp", "sqrt")) for (a in as.list(e)[-1]) walk(a)
  }
  walk(arg)
  hit <- intersect(vars, add)
  if (length(hit) > 0) hit[1]
}

# Which element of the block each row of declaration k reads
scale_rows <- function(b, k, x, to) {
  child <- Filter(\(c) c$decl == k && length(c$elem) == length(to), b$children)
  if (length(x) > 1 && length(child) > 0) child[[1]]$elem else rep(1, length(to))
}

# Set each element of variable v to the value that brings the expression closest to `to` (search on a grid on the log or
# original scale, then interpolate once)
solve_scale <- function(cm, k, arg, b, to, values) {
  if (is.null(b) || !any(is.infinite(b$support))) return(NULL)
  v <- b$var
  low <- rep_len(sup_side(b$support, 1), length(values[[v]]))
  positive <- is.finite(low)
  t <- seq(-60, 60)
  put <- function(t) {
    values[[v]][] <- ifelse(positive, low + exp(t), t)
    enforce_fixed(cm, values)
  }
  ids <- scale_rows(b, k, values[[v]], to)
  gap <- vapply(t, \(x) {
    # The expression can be negative (a linear standard deviation): log gives NaN, and that value does not count
    r <- suppressWarnings(log(tryCatch(eval_decl(cm, k, arg, put(x)), error = function(e) NA_real_) / to))
    as.numeric(tapply(rep_len(r, length(to)), factor(ids, seq_len(max(ids, na.rm = TRUE))), stats::median, na.rm = TRUE))
  }, numeric(max(ids, na.rm = TRUE)))
  gap <- matrix(gap, ncol = length(t))
  x <- as.numeric(values[[v]])
  best <- apply(gap, 1, \(g) {
    i <- which.min(abs(g))
    # This expression cannot reach `to` (tanh is at most 1)
    if (length(i) == 0 || abs(g[i]) > 1.5) return(NA_real_)
    j <- if (i < length(t) && isTRUE(g[i] * g[i + 1] < 0)) i + 1 else if (i > 1 && isTRUE(g[i] * g[i - 1] < 0)) i - 1 else i
    if (i == j) t[i] else t[i] - g[i] * (t[j] - t[i]) / (g[j] - g[i])
  })
  if (length(best) == 1) best <- rep(best, length(x))
  length(best) <- length(x)
  ok <- is.finite(best)
  x[ok] <- ifelse(positive, low + exp(best), best)[ok]
  values[[v]][] <- x
  values
}

# Add size to the blocks. Needed only by elements without a range (1 for those with a range) and by the off-diagonal of
# the Cholesky factor of a covariance matrix
param_units <- function(cm, plan, values) {
  p <- param_sizes(cm)
  out <- list()
  for (b in plan[cm$est_vars]) {
    if (is.null(b)) next
    if (b$update %in% c("invwishart", "wishart")) {
      l <- tryCatch(diag(t(chol(matrix(values[[b$var]], b$dim)))), error = function(e) rep(1, b$dim))
      at <- which(lower.tri(diag(b$dim), diag = TRUE), arr.ind = TRUE)
      out[[b$var]] <- ifelse(at[, 1] == at[, 2], 1, two_power(l[at[, 1]]))
    } else if (b$update %in% c("mh", "normal", "lasso", "mvnormal") && any(sup_open(b$support)) &&
      !b$var %in% names(cm$ordered)) {
      s <- two_power(p$size[[b$var]])
      out[[b$var]] <- ifelse(rep_len(sup_open(b$support), length(s)), s, 1)
    }
  }
  out
}

two_power <- function(x) 2^round(log2(x))

with_units <- function(blocks, unit) {
  lapply(blocks, \(b) {
    b$size <- unit[[b$var]]
    b
  })
}

# The unbounded scale and the original scale of a block
elem_to_free <- function(b, x) {
  u <- to_free(x, b$support)
  if (is.null(b$size)) u else u / b$size
}

elem_from_free <- function(b, u) from_free(if (is.null(b$size)) u else u * b$size, b$support)

# ---- One-dimensional Newton step ----------------------------------------------------

# Two-sided differences (on the unbounded scale, step h). A difference smaller than the rounding error is taken as 0: when
# the second difference cannot be measured, try once more with a step 100 times larger.
# f returns the target of each element (or of each unit; unit is the unit of the elements), and sel holds the elements
# that move together.
# cache remembers the elements for which no step changes anything (masked loadings); these get the larger step only once
# every 20 times
diff_pair <- function(f, u, f0, h, cache = NULL, key = "", sel = rep(TRUE, length(u)), unit = seq_along(u)) {
  noise <- 32 * .Machine$double.eps * (1 + abs(f0[unit]))
  old <- cache[[key]] %||% list(flat = logical(length(u)), n = 0)
  step <- rep(h, length(u))
  pair <- function() {
    fp <<- f(u + step * sel)[unit]
    fm <<- f(u - step * sel)[unit]
    d <<- fp - 2 * f0[unit] + fm
  }
  fp <- fm <- d <- NULL
  pair()
  small <- sel & is.finite(d) & abs(d) <= noise & (!old$flat | old$n %% 20 == 0)
  bad <- sel & !is.finite(d) & is.finite(f0[unit])
  if (any(small | bad)) {
    step[small] <- 100 * h
    step[bad] <- h / 100
    pair()
  }
  if (!is.null(cache)) {
    if (length(old$flat) != length(u)) old$flat <- logical(length(u))
    old$flat[sel] <- (is.finite(d) & abs(d) <= noise & abs(fp - fm) <= noise)[sel]
    old$n <- old$n + 1
    cache[[key]] <- old
  }
  grad <- ifelse(abs(fp - fm) <= noise, 0, (fp - fm) / (2 * step))
  hess <- ifelse(abs(d) <= noise, 0, d / step^2)
  list(step = step, fp = fp, fm = fm, grad = grad, hess = hess)
}

# Steps whose expected gain is smaller than the rounding error are not taken, so there is no need to keep halving.
# Not taken either when the slope cannot be computed (the standard deviation reached 0 and the density is Inf)
worth_step <- function(step, grad, f0) {
  worth <- abs(step * grad) > 1e-14 * (1 + abs(f0))
  ifelse(is.na(worth) | !worth, 0, step)
}

# The longest step: 5 on the log and logit scales; for elements without a range 5 times their own size (relative to the
# current value when far away)
step_limit <- function(u, support, cap = 5) ifelse(rep_len(sup_open(support), length(u)), cap * pmax(1, abs(u)), cap)

# One-dimensional Newton step grad / |hess|. Where the curve bends upwards it still goes uphill; when the curvature cannot
# be measured it goes to the limit. The caller then halves the steps that do not go up
newton_move <- function(grad, hess, u, support, cap = 5) {
  limit <- step_limit(u, support, cap)
  step <- ifelse(is.finite(hess) & hess != 0, grad / abs(hess), sign(grad) * limit)
  step[!is.finite(step)] <- 0
  pmax(pmin(step, limit), -limit)
}
