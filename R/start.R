# Starting values of ECM ----------------------------------------------------------------
#
# In partial credit models for multiple-group or longitudinal data, the abilities of the groups differ a lot and the
# groups are linked one after another by common items. Starting with all difficulties at 0, each EM step passes the
# information only to the neighbouring group, which takes thousands of steps. The conditional likelihood does not need
# the ability distribution, so it is used first to get the difficulties:
#   1. CML gives the relative positions of the difficulties (slopes that are parameters to be estimated are taken as 1)
#   2. The ability of each person is the posterior mean under a flat prior, which depends only on the response pattern and
#      the total score. The persons whose prior mean of ability is constant decide the origin
#   3. With the difficulties fixed, first estimate the parameters of the prior (means and variances of the groups), then
#      leave the joint estimation to ECM

# Starting values of ECM without init, in this order: start_scale() (replaces only what is far from the units of the
# data), start_cml() (the three steps at the top of the file), start_data() where that does not apply, and last
# start_classes().
# A step that fails leaves the values of the step before. The result has the shape of cm$values. The signs of the
# coefficients are decided separately by start_signs() in ecm_fit()
cond_start <- function(cm, plan = cond_plan(cm), collapse = TRUE) {
  first <- if (is.null(cm$cml)) tryCatch(start_scale(cm, plan), error = function(e) NULL)
  if (!is.null(first)) cm$values <- first
  out <- tryCatch(keep_seed(start_cml(cm, plan, collapse)), error = function(e) NULL)
  out <- out %||% tryCatch(start_data(cm, plan), error = function(e) NULL)
  start_classes(cm, plan, out %||% cm$values)
}

# When the parameters of the classes (the p of p[item, z[person]]) start from the same value in every class, each
# person has the same probability of belonging to each class, and EM stays there forever.
# The index in the expression shows which axis is the class. The classes are spread on the unbounded scale from low to
# high, plus a small difference that changes with the element. Those with starting values from the user are not touched
start_classes <- function(cm, plan, values) {
  at <- list()
  walk <- function(e) {
    if (!is.call(e)) return()
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) for (j in seq_along(e)[-(1:2)]) {
      if (!identical(e[[j]], quote(expr = )) && any(all.vars(e[[j]]) %in% cm$latent$sum)) at[[as.character(e[[2]])]] <<- j - 2L
    }
    for (p in as.list(e)[-1]) if (!missing(p)) walk(p)
  }
  for (d in cm$ir$decls) walk(d$rhs)
  if (length(at) == 0) return(enforce_fixed(cm, values))
  # Means and standard deviations of the outcome start at those of the data
  given <- c(names(cm$source$inits), names(cm$ordered))
  data <- cm$from_data[setdiff(intersect(names(cm$from_data), cm$est_vars), given)]
  for (v in names(data)) values[[v]][] <- data[[v]]$start
  units <- utils::modifyList(param_units(cm, plan, values), lapply(data, `[[`, "size"))
  for (v in setdiff(intersect(names(at), cm$est_vars), given)) {
    b <- plan[[v]]
    if (!b$update %in% grid_updates || length(b$mvn_children) > 0) next
    x <- values[[v]]
    dims <- dim(x) %||% length(x)
    where <- arrayInd(seq_along(x), dims)
    class <- where[, at[[v]]]
    K <- dims[at[[v]]]
    cell <- apply(where[, -at[[v]], drop = FALSE], 1, paste, collapse = ",")
    if (K < 2 || any(tapply(as.vector(x), cell, \(y) diff(range(y))) > 1e-8)) next
    # For scale parameters (lower bound 0, no upper bound) a small difference between the classes is enough
    far <- if (identical(as.numeric(b$support), c(0, Inf))) 0.2 else 1
    # Spread the classes from low to high, then tilt them slightly in the order of the items. Same starting point as pyjaba
    place <- match(cell, unique(cell))
    tilt <- if (max(place) > 1L) 2 * (place - 1) / (max(place) - 1) - 1 else 0
    move <- far * (0.75 * (2 * class - K - 1) / (K - 1) + 0.15 * tilt)
    size <- if (all(sup_open(b$support))) rep_len(units[[v]] %||% 1, length(x)) else 1
    values[[v]][] <- from_free(to_free(as.vector(x), b$support) + move * size, b$support)
  }
  enforce_fixed(cm, values)
}

# Intercepts and residual variances start from the data: the integrated variables are put at their prior mean, each
# intercept takes the value that maximises the expected objective (the mean for normal rows, the logit of the proportion
# correct for logit rows), and the standard deviations are then estimated from the residuals. Starting from 0, when
# the mean of the data is far from 0 (about 4 for log times), EM first lets the latent variable absorb the mean and
# then gives it back to the intercept step by step, and the grid has to move along dozens of times
start_data <- function(cm, plan, n_pass = 5) {
  latent <- cm$latent$quadrature
  if (length(latent) == 0 || length(cm$latent$sum) > 0 || !is.null(cm$cml)) return(NULL)
  observed <- user_data_decls(cm)
  setup <- list(latent = NULL, weighted_decls = integer(), use_prior = TRUE)
  usable <- function(b, updates) {
    ok <- b$update %in% updates && !b$var %in% c(latent, names(cm$ordered)) && length(b$children) > 0 && length(b$mvn_children) == 0
    ok && all(child_decls(b) %in% observed) && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic) || isTRUE(ch$multi), logical(1)))
  }
  gauss <- \(k) identical(cm$families[[k]]$type, "gauss")
  # Intercepts: their coefficient in the linear predictor contains no integrated variable (that of a slope does, so
  # slopes do not count), and they are themselves in the linear part of the model
  shift <- Filter(\(b) usable(b, c("normal", "mh")) && all(is.infinite(b$support)) && all(vapply(child_decls(b), \(k) {
    lf <- jaba.graph::ir_linear_form(cm$families[[k]]$eta, b$var, env = cm$input_env)
    lf$ok && lf$single_elem && !any(latent %in% all.vars(lf$c1))
  }, logical(1))), plan)
  # Scales: appear only in the standard deviation of normal rows
  scale <- Filter(\(b) usable(b, c("gamma", "invgamma", "mh")) && identical(b$support, c(0, Inf)) && is.null(b$unit) &&
    all(vapply(child_decls(b), \(k) gauss(k) && !b$var %in% all.vars(cm$families[[k]]$eta), logical(1))), plan)
  # Intercepts and covariate coefficients of other distributions (Poisson, Weibull, gamma): first estimate a few steps as if
  # there were no random effects
  loads <- param_sizes(cm)$loads
  rate <- Filter(\(b) usable(b, "mh") && all(is.infinite(b$support)) && !any(loads[[b$var]]) &&
    all(vapply(child_decls(b), \(k) cm$ir$decls[[k]]$dist %in% c("dpois", "dgamma", "dweib", "dnegbin", "dexp"), logical(1))), plan)
  rate <- with_units(rate, param_units(cm, plan, cm$values))
  # Location parameters of t, logistic and asymmetric Laplace: likewise first as if there were no random effects. The
  # step of the differences is 0.1 units, which smooths the kink
  heavy <- \(k) !is.null(location_scale(cm$ir$decls[[k]]$dist)) && !gauss(k)
  place <- Filter(\(b) usable(b, c("normal", "mh", "ald")) && all(is.infinite(b$support)) && is.null(b$unit) && !any(loads[[b$var]]) &&
    all(vapply(child_decls(b), \(k) heavy(k) && b$var %in% all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])[[location_scale(cm$ir$decls[[k]]$dist)[1]]]),
      logical(1))), plan)
  place <- with_units(place, param_units(cm, plan, cm$values))
  shift <- shift[setdiff(names(shift), names(place))]
  # Parameters in the prior mean of an integrated variable (u ~ normal(mu, su)): first take for each unit the estimate from
  # its own data, then maximise over the mean given these
  means <- Filter(\(v) {
    lb <- plan[[v]]
    prior <- cm$ir$decls[[lb$prior_decl]]
    lb$update == "normal" && prior$dist == "dnorm" && !prior$truncated && length(lb$mvn_children) == 0 && all(vapply(child_decls(lb), gauss, logical(1)))
  }, latent)
  center <- lapply(means, \(v) Filter(\(b) b$update %in% c("normal", "mh") && all(is.infinite(b$support)) && !b$var %in% names(cm$ordered) && length(b$mvn_children) == 0 &&
    identical(as.integer(child_decls(b)), as.integer(plan[[v]]$prior_decl)) &&
    b$var %in% all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[plan[[v]]$prior_decl]])$mean), plan))
  means <- means[lengths(center) > 0]
  center <- center[lengths(center) > 0]
  if (length(shift) + length(scale) + length(rate) + length(place) + length(means) == 0) return(NULL)
  values <- cm$values
  # Parameters with a flat prior, or a likelihood that is not normal in them, have no conditional normal: one Newton step in each
  # pass. It is a start, and two that do the same work (the guessing and the difficulty of an item, without ability) never settle
  units <- param_units(cm, plan, cm$values)
  climb <- \(b) as.numeric(cm_newton(cm, setup, with_units(list(b), units)[[1]], values, NULL, n_steps = 1)[[b$var]])
  for (pass in seq_len(n_pass)) {
    old <- values
    for (b in shift) {
      if (b$update == "mh") {
        x <- climb(b)
        values[[b$var]][is.finite(x)] <- x[is.finite(x)]
        values <- enforce_fixed(cm, values)
        next
      }
      data <- cm_normal(cm, setup, b, values, NULL, with_prior = FALSE, part_only = TRUE)
      if (!is.null(data$Q)) next
      x <- as.numeric(cm_normal(cm, setup, b, values, NULL)[[b$var]])
      use <- data$prec > 0 & is.finite(x)
      values[[b$var]][use] <- x[use]
      values <- enforce_fixed(cm, values)
    }
    for (i in seq_along(means)) {
      v <- means[i]
      k <- plan[[v]]$prior_decl
      data <- cm_normal(cm, setup, plan[[v]], values, NULL, with_prior = FALSE, part_only = TRUE)
      if (!is.null(data$Q)) next
      own <- data$num / data$prec
      use <- data$prec > 0 & is.finite(own)
      values[[v]][use] <- own[use]
      for (b in center[[i]]) {
        x <- if (b$update == "mh") climb(b) else as.numeric(cm_normal(cm, setup, b, values, NULL, with_prior = FALSE)[[b$var]])
        values[[b$var]][is.finite(x)] <- x[is.finite(x)]
        values <- enforce_fixed(cm, values)
      }
      values[[v]][cm$elem_of_row[[k]]] <- decl_args(cm, k, values)$mean
      values <- enforce_fixed(cm, values)
    }
    for (b in scale) {
      new <- if (b$update == "mh") cm_newton(cm, setup, b, values, NULL, n_steps = 10) else cm_gamma(cm, setup, b, values, NULL)
      x <- as.numeric(new[[b$var]])
      use <- is.finite(x) & x > 0
      values[[b$var]][use] <- x[use]
      values <- enforce_fixed(cm, values)
    }
    if (length(place) > 0) for (it in 1:10) {
      last <- values
      for (b in place) values <- enforce_fixed(cm, cm_newton(cm, setup, b, values, NULL, n_steps = 2, h = 0.1))
      if (max(abs(unlist(lapply(place, \(b) elem_to_free(b, values[[b$var]]) - elem_to_free(b, last[[b$var]]))))) < 0.05) break
    }
    if (length(rate) > 0) for (it in 1:20) {
      last <- values
      for (b in rate) values <- enforce_fixed(cm, cm_newton(cm, setup, b, values, NULL, n_steps = 2))
      moved <- unlist(lapply(rate, \(b) abs(elem_to_free(b, values[[b$var]]) - elem_to_free(b, last[[b$var]]))))
      if (max(moved) < 0.1) break
    }
    if (max(abs(unlist(values[names(c(shift, scale))]) - unlist(old[names(c(shift, scale))])), 0) < 1e-3) break
  }
  if (all(is.finite(unlist(values[cm$est_vars])))) values
}

# The coefficients of random effects (the lam of lam * theta[person]) start from positive values. When another slope is
# restricted to be positive (a ~ lognormal()), the direction of theta is already decided, and the sign of lam cannot be
# changed by flipping the sign of theta: from the wrong side ECM cannot get across 0 (there theta cannot explain any
# kind of data and its standard deviation shrinks to 0), and it stops at a maximum that is real but much lower. So first
# compute the objective of both sides at the starting values and take the higher side.
# When flipping the signs of all coefficients together gives the same height, it is a mirror image (nothing else
# decides the direction); ECM can get across 0, and the starting values are not touched.
# When it is not a mirror image:
#   1. With the others all at 0, compare the two signs of each element by itself (when other rows decide the direction of
#      theta, this step is not affected by the signs of the other elements, and the vector can have any length)
#   2. Starting from the highest set, compare all sets that "change only one" and take the highest, until none is higher;
#      then compare those that change two together
# A higher one must not be accepted as soon as it is seen: with one positive and one negative covariate, flipping the
# wrong one is also a little higher
# The highest start need not have the highest end: a few other sets within rival_within of the highest are kept in the
# attribute rivals, and each of them is also run once after the fit (higher_rival())
start_signs <- function(cm, plan, setup, init, skip = character(), max_pairs = 66, max_rivals = 2) {
  if (is.null(setup$latent) || isTRUE(setup$discrete) || isTRUE(setup$kinks)) return(init)
  on <- param_sizes(cm)$saddle
  open <- \(v) !is.null(plan[[v]]) && all(is.infinite(plan[[v]]$support)) && !v %in% c(names(cm$ordered), cm$latent$laplace)
  at <- lapply(stats::setNames(nm = Filter(open, setdiff(setup$params, skip))), \(v) which(on[[v]] & free_mask(cm, v, length(init[[v]])) & as.numeric(init[[v]]) != 0))
  at <- at[lengths(at) > 0]
  if (length(at) == 0) return(init)
  value <- function(v) {
    f <- tryCatch(ecm_objective(cm, place_nodes(cm, setup, v), v)$value, error = function(e) NA_real_)
    if (is.finite(f)) f else -Inf
  }
  top <- value(init)
  if (!is.finite(top)) return(init)
  slack <- 1e-6 * (1 + abs(top))
  # The coefficients in the prior mean of the integrated variables have to flip their sign along
  means <- unlist(lapply(setdiff(cm$latent$quadrature, cm$latent$sum), \(v) all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[plan[[v]]$prior_decl]])$mean)))
  mirror <- init
  for (v in union(names(at), Filter(open, intersect(means, setup$params)))) mirror[[v]][] <- -mirror[[v]]
  if (abs(value(enforce_fixed(cm, mirror)) - top) <= slack) return(init)
  # A set of signs is a vector of 1 and -1 (or 0), one per element
  var <- rep(names(at), lengths(at))
  elem <- unlist(at, use.names = FALSE)
  n <- length(elem)
  with_signs <- function(s) {
    values <- init
    for (i in seq_len(n)) values[[var[i]]][elem[i]] <- s[i] * values[[var[i]]][elem[i]]
    values
  }
  now <- rep(1, n)
  # Every set that was compared; at the end those close to the highest are picked out
  seen <- list(signs = list(now), value = top)
  try_all <- function(signs) {
    f <- vapply(signs, \(s) value(with_signs(s)), numeric(1))
    seen <<- list(signs = c(seen$signs, signs), value = c(seen$value, f))
    better <- length(f) > 0 && max(f) > top + slack
    if (better) {
      now <<- signs[[which.max(f)]]
      top <<- max(f)
    }
    better
  }
  alone <- vapply(seq_len(n), \(i) {
    f <- vapply(c(1, -1), \(s) value(with_signs(replace(numeric(n), i, s))), numeric(1))
    if (isTRUE(f[2] > f[1] + slack)) -1 else 1
  }, numeric(1))
  whole <- lapply(unique(var[duplicated(var)]), \(v) ifelse(var == v, -1, 1))
  try_all(c(if (n > 1) list(alone), whole))
  pairs <- if (n > 1 && choose(n, 2) <= max_pairs) utils::combn(n, 2, simplify = FALSE)
  turn <- \(e) replace(now, e, -now[e])
  while (try_all(lapply(seq_len(n), turn)) || try_all(lapply(pairs, turn))) NULL
  out <- with_signs(now)
  # Equal height means a mirror image, and the result is the same too
  close <- order(-seen$value)
  close <- close[seen$value[close] > top - rival_within & seen$value[close] < top - slack]
  close <- close[c(TRUE, -diff(seen$value[close]) > slack)[seq_along(close)]]
  if (length(close) == 0) return(out)
  # Those that differ only in the prior (elements not used by the data, such as a loading fixed at 1) need not be run
  setup$other_decls <- Filter(\(k) !cm$ir$decls[[k]]$target %in% cm$est_vars, setup$other_decls)
  data <- value(out)
  rivals <- list()
  for (s in seen$signs[close]) {
    if (length(rivals) == max_rivals) break
    start <- with_signs(s)
    if (abs(value(start) - data) > slack) rivals <- c(rivals, list(start))
  }
  if (length(rivals) > 0) attr(out, "rivals") <- rivals
  out
}

start_cml <- function(cm, plan, collapse = TRUE) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0 || !is.null(cm$cml)) return(NULL)
  lb <- plan[[latent]]
  if (!varying_normal_prior(cm, lb)) return(NULL)
  cml <- cml_setup(cm, latent, any_slope = TRUE)
  cm1 <- cm
  cm1$cml <- cml
  free <- lapply(cml$item_vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- cml$item_vars
  # Handles only the case where the difficulties enter directly by addition and their support is the whole real line
  if (!all(sup_open(do.call(rbind, cml$support)))) return(NULL)
  sizes <- vapply(free, sum, numeric(1))
  unpack <- function(u) {
    values <- cm$values
    at <- 0
    for (v in cml$item_vars) {
      values[[v]][free[[v]]] <- u[at + seq_len(sizes[[v]])]
      at <- at + sizes[[v]]
    }
    values
  }
  u <- unlist(lapply(cml$item_vars, \(v) cm$values[[v]][free[[v]]]))
  f <- function(u) cml_loglik(cml, unpack(u))
  # The conditional likelihood decides only the relative positions, and there may be steps that nobody passed: add a very
  # small diagonal
  fit <- cml_newton(cm1, u, unpack, f, "ml", 30, ridge0 = 1e-6)
  if (is.null(fit) || !all(is.finite(fit$u))) return(NULL)
  values <- unpack(pmax(pmin(fit$u, 15), -15))

  # Origin: whether the whole set of difficulties can be shifted together
  delta <- cml_delta(cml, values)
  th <- score_eap(cml, delta)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  n <- length(th)
  mean0 <- numeric(n)
  mean0[cm$elem_of_row[[lb$prior_decl]]] <- rep_len(a$mean, cm$ir$decls[[lb$prior_decl]]$n_rows)
  same <- logical(n)
  same[cm$elem_of_row[[lb$prior_decl]]] <- !rows_with_unknowns(cm, lb$prior_decl, "mean")
  ref <- if (any(same & is.finite(th))) same & is.finite(th) else is.finite(th)
  shift <- mean(th[ref] - mean0[ref])
  if (all(unlist(free))) {
    for (v in cml$item_vars) {
      moved <- values
      moved[[v]][] <- moved[[v]] - shift
      if (max(abs(cml_delta(cml, moved) - (delta - shift))) < 1e-8) {
        values <- moved
        th <- th - shift
        break
      }
    }
  }
  values[[latent]][is.finite(th)] <- th[is.finite(th)]

  # With the difficulties (and slopes) fixed, estimate only the parameters read by the ability prior. A fixed mean is
  # released first, and after the estimation everything is shifted back together
  px <- location_relax(cm, plan)
  cm2 <- px$cm %||% cm
  plan2 <- px$plan %||% plan
  setup <- ecm_setup(cm2, plan2, "ml", NULL)
  prior_vars <- unique(unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[lb$prior_decl]]), all.vars)))
  setup$params <- intersect(setup$params, prior_vars)
  setup$adaptive <- TRUE
  col <- if (isTRUE(collapse)) collapse_setup(cm2, plan2, setup)
  if (is.null(col)) col <- list(cm = cm2, plan = plan2, setup = setup)
  fit <- ecm_phases(col$cm, col$plan, col$setup, values, adapt_setup_numeric, 3, 50, 1e-2, TRUE, FALSE, 1, still = 0.02)
  if (is.null(px)) fit$values else px$back(fit$values)
}

# The location version of parameter expansion (PX-EM; Liu, Rubin and Wu, 1998): when one element in the mean of the
# ability prior is fixed by fix(), shifting the abilities, the difficulties and all means together does not change the
# likelihood, but with that element fixed EM moves only a little per step in this direction.
# So ML first runs on the model with the fixed element released, and after convergence is shifted back to the fixed value.
# Returns the released model, its plan, and the function that does the shift.
# Whether the shift leaves the likelihood unchanged is read from the expressions (R/invariance.R); NULL when this
# cannot be seen
#
# The check and the plan of the released model both go through all rows, and cond_start() and cond_ecm() each use them
# once, so the last result is remembered
location_relax <- function(cm, plan) {
  key <- list(plan = plan, fixed = cm$fixed, values = cm$values)
  hit <- cm$memo$relax
  if (!is.null(hit) && identical(hit$key, key)) return(hit$out)
  out <- location_relax_impl(cm, plan)
  if (!is.null(cm$memo)) cm$memo$relax <- list(key = key, out = out)
  out
}

location_relax_impl <- function(cm, plan) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0) return(NULL)
  lb <- plan[[latent]]
  prior <- cm$ir$decls[[lb$prior_decl]]
  if (is.null(lb) || prior$dist != "dnorm" || prior$truncated) return(NULL)
  mean_vars <- intersect(all.vars(jaba.graph::ir_dist_args(prior)$mean), names(cm$fixed))
  if (length(mean_vars) != 1) return(NULL)
  mu <- mean_vars
  at <- which(!free_mask(cm, mu, length(cm$values[[mu]])))
  if (length(at) != 1 || mu %in% names(cm$ordered)) return(NULL)
  children <- vapply(lb$children, `[[`, integer(1), "decl")
  decls <- cm$ir$decls
  # The mean of the ability prior shifts along with mu, and the standard deviation does not change
  args <- jaba.graph::ir_dist_args(prior)
  if (!mean_follows(cm, args$mean, mu) || reads_any(args$sd, mu)) return(NULL)
  observed <- which(vapply(decls, \(d) d$type == "stoch" && !d$target %in% cm$est_vars, logical(1)))
  item_vars <- setdiff(intersect(unlist(lapply(children, \(k) lapply(jaba.graph::ir_dist_args(decls[[k]]), all.vars))), cm$est_vars),
    c(latent, mu))
  for (v in item_vars) {
    if (v %in% names(cm$fixed) || v %in% names(cm$ordered) || !all(sup_open(plan[[v]]$support)) || reads_any(args$mean, v) || reads_any(args$sd, v)) next
    for (sign in c(1, -1)) {
      move <- list(type = "shift", t = latent, coef = stats::setNames(list(1, sign), c(mu, v)))
      if (!all(vapply(observed, \(k) decl_invariant(cm, move, k), logical(1)))) next
      cm2 <- cm
      cm2$fixed[[mu]] <- NULL
      target <- cm$values[[mu]][at]
      return(list(cm = cm2, plan = cond_plan(cm2), back = \(values) {
        out <- apply_move(move, values, target - values[[mu]][at])
        out[[mu]][at] <- target
        out
      }))
    }
  }
  NULL
}

# Each row of declaration k: whether argument arg reads an unknown that is not fixed. Looks at the read table and plugs
# in no values
rows_with_unknowns <- function(cm, k, arg) {
  out <- logical(cm$ir$decls[[k]]$n_rows)
  for (w in intersect(all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])[[arg]]), cm$est_vars)) {
    r <- var_reads(cm, w)
    r <- r[cm$ir$row_decl[r$row] == k & free_mask(cm, w, length(cm$values[[w]]))[r$elem], ]
    out[r$row - cm$ir$gid0[k]] <- TRUE
  }
  out
}

# The posterior mean of each person's ability under a flat prior (normal with standard deviation 5). In the Rasch
# family it depends only on the response pattern and the total score
score_eap <- function(cml, delta, grid = seq(-15, 15, by = 0.25)) {
  tau <- cbind(0, t(apply(delta, 1, cumsum)))
  if (cml$L == 1) tau <- cbind(0, delta)
  logden <- vapply(grid, \(t) {
    z <- sweep(-tau, 2, t * (0:cml$L), "+")
    m <- do.call(pmax, as.data.frame(z))
    m + log(rowSums(exp(z - m)))
  }, numeric(cml$J))
  logden <- matrix(logden, cml$J)
  out <- rep(NA_real_, length(cml$person_score))
  for (g in seq_along(cml$patterns)) {
    who <- which(cml$person_pattern == g)
    r <- cml$person_score[who]
    base <- -colSums(logden[cml$patterns[[g]] + 1, , drop = FALSE]) + stats::dnorm(grid, 0, 5, log = TRUE)
    for (s in unique(r)) {
      lp <- base + s * grid
      w <- exp(lp - max(lp))
      out[who[r == s]] <- sum(w * grid) / sum(w)
    }
  }
  out
}
