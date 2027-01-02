# Is the stopping point a maximum --------------------------------------------------------
#
# When EM stops, all that is known is that this step did not raise the objective. Here the gradient and curvature of the
# observed-data objective are computed at the stopping point (marginal_frame()), and three questions are asked, none of
# which depends on the units of the parameters:
#   1. Is there a direction that bends upwards (a saddle point)? Look at the negative Hessian on the correlation
#      scale: its eigenvalues after the diagonal is scaled to 1
#   2. How much can one Newton step raise the objective (g' H^-1 g / 2)? If it is a lot, continue from there
#   3. For a standard deviation or slope that stopped at 0: does the objective get higher a little further inside? The
#      derivative there is 0, so try a few points directly
# When there is a higher point, run again from there. When it cannot move and has not reached the top, converged = FALSE,
# and the elements are named

ecm_leave_saddle <- function(cm, fit, fit_from, max_rivals = 3) {
  starts <- fit$rival_starts
  fit$rival_starts <- NULL
  # Equal classes are a saddle point, and every direction between them bends up in the same way: step off it, always to the
  # same places
  if (isTRUE(fit$identical_classes)) {
    blocks <- fit$plan[fit$setup$params]
    u <- ecm_pack(blocks, fit$values)
    for (k in 1:3) {
      new <- refit_at(cm, fit, fit_from, ecm_unpack(blocks, u + 0.5 * cos(2.4 * k * seq_along(u)), fit$values))
      if (is.null(new) || !is_higher(new, fit)) next
      fit <- new
      break
    }
  }
  fit <- ecm_climb_on(cm, fit, fit_from)
  # A local check does not see other hills. Run once more from the other side of the valley and keep the higher one
  for (i in seq_len(max_rivals)) {
    if (!isTRUE(fit$converged)) break
    new <- higher_rival(cm, fit, fit_from, if (i == 1) starts)
    if (is.null(new)) break
    count <- fit$left_saddle
    fit <- ecm_climb_on(cm, new, fit_from)
    fit$left_saddle <- fit$left_saddle + count
  }
  # A slope stopped on a ripple of the grid, where there is in fact no maximum (R/steep.R)
  steep <- tryCatch(list(away = steep_away(fit)), error = function(e) list(failed = conditionMessage(e)))
  fit$running_away <- union(fit$running_away, steep$away)
  # When the check could not be done, ecm_report() says so
  fit$steep_unchecked <- steep$failed
  fit
}

# The objective is higher than that of fit
is_higher <- function(new, fit, by = 1e-7) {
  top <- utils::tail(fit$objective, 1)
  isTRUE(is.finite(utils::tail(new$objective, 1)) && utils::tail(new$objective, 1) > top + max(by, 1e-12 * abs(top)))
}

# Run again from where fit stopped, with the parameters replaced by values
refit_at <- function(cm, fit, fit_from, values, params = fit$setup$params) {
  init <- cm$values
  # The u of laplace() and the nodes also start from there: when the standard deviation of an integrated variable is very
  # small, u has a long way to go
  vars <- c(params, if (!is.null(fit$setup$laplace)) c(cm$latent$laplace, cm$latent$quadrature))
  init[vars] <- values[vars]
  tryCatch(fit_from(enforce_fixed(cm, init), fit), error = function(e) NULL)
}

# Another run is worth it only when the objective at the start is lower than the highest by no more than this. In
# simulations, the starts that needed another run were 1.0 to 3.4 lower;
# with somewhat more data the difference is far above this number, so there are no extra runs
rival_within <- 4

# Run once from each start on the other side and return the highest of these fits; NULL when none is higher than fit.
# starts: the signs that start_signs() compared and whose objective is close to that of the highest set. The highest start
# need not have the highest end
higher_rival <- function(cm, fit, fit_from, starts = NULL) {
  best <- NULL
  keep <- function(new) if (is_higher(new, best %||% fit, 1e-6)) best <<- new
  for (init in starts) keep(tryCatch(fit_from(init), error = function(e) NULL))
  for (values in c(rivals_at_zero(fit), latent_off(fit))) keep(refit_at(cm, fit, fit_from, values))
  best
}

# Putting all coefficients of an integrated variable at 0 (it cannot explain any kind of data) can also be a hill: when
# the data are weak and the prior of the coefficients pulls them towards 0.
# param_sizes() reads the coefficients from the expressions; when one of them cannot be 0 (lognormal(0, 0.5)) there is no
# need to try
latent_off <- function(fit) {
  cm <- fit$cm
  setup <- fit$setup
  if (is.null(setup$latent)) return(NULL)
  on <- param_sizes(cm)$saddle
  at <- lapply(stats::setNames(nm = intersect(names(on)[vapply(on, any, NA)], setup$params)), \(v) which(on[[v]] & free_mask(cm, v, length(on[[v]]))))
  at <- at[lengths(at) > 0]
  values <- fit$values
  for (v in names(at)) values[[v]][at[[v]]] <- 0
  if (identical(values, fit$values)) return(NULL)
  f <- tryCatch(ecm_objective(cm, place_nodes(cm, setup, values), values)$value, error = function(e) NA_real_)
  if (isTRUE(f > utils::tail(fit$objective, 1) - rival_within)) list(values)
}

# The standard deviation of a laplace() vector stopped at a positive value: 0 (a straight line) may be a hill too, with a
# valley in between, and it may be higher. This happens when the curve in the data is weak.
# Put each element at 0 by itself, and with several elements also all of them together. Those whose prior has density
# 0 at 0 (gamma(2, 2)) need not be tried
rivals_at_zero <- function(fit, max_tried = 3) {
  cm <- fit$cm
  setup <- fit$setup
  if (is.null(setup$laplace)) return(NULL)
  at <- list()
  for (v in intersect(laplace_sds(cm, setup$laplace), setup$params)) {
    b <- fit$plan[[v]]
    if (!isTRUE(sup_side(b$support, 1)[1] == 0)) next
    for (e in which(rep_len(b$free %||% TRUE, b$n_elem) & as.numeric(fit$values[[v]]) > 0)) at <- c(at, list(list(var = v, elem = e)))
  }
  out <- lapply(c(lapply(at, list), if (length(at) > 1) list(at)), \(set) {
    values <- fit$values
    for (a in set) values[[a$var]][a$elem] <- 0
    values
  })
  value <- vapply(out, \(v) tryCatch(ecm_objective(cm, place_nodes(cm, setup, v), v)$value, error = function(e) NA_real_), numeric(1))
  # With many elements try only the few that lose least
  out[utils::head(intersect(order(-value), which(is.finite(value))), max_tried)]
}

# When the stopping point is not yet the top, keep going until there is no higher point
ecm_climb_on <- function(cm, fit, fit_from, max_escapes = 2, max_more = 6) {
  fit$left_saddle <- 0L
  if (!isTRUE(fit$converged) && (isTRUE(fit$identical_classes) || isTRUE(fit$grid_check$collapsed) || length(fit$unbounded) > 0 ||
    !is.finite(utils::tail(fit$objective, 1)))) return(fit)
  more <- 0
  # When the likelihood has kinks (asymmetric_laplace), the objective on the grid itself is jagged by about 0.01, and the
  # curvature has no meaning either
  kinks <- fit_has_kinks(fit)
  small <- if (kinks) 1e-2 else 1e-6
  repeat {
    down <- tryCatch(ecm_downhill(fit), error = function(e) NULL)
    fit$running_away <- down$away
    fit$running_together <- down$together
    fit$no_effect <- down$idle
    fit$singular_cov <- down$singular
    fit$at_zero <- down$at_zero
    if (kinks || !really_rises(down)) down$downhill <- NULL
    # laplace_downhill() does not look at whether the objective would get higher when a standard deviation that stopped at
    # 0 moves up; edge_better() compares that
    edge <- if (!is.null(fit$setup$laplace) && isTRUE(fit$converged)) edge_better(fit)
    if ((is.null(down) || isTRUE(down$settled)) && is.null(edge) || !isTRUE(fit$converged)) break
    top <- utils::tail(fit$objective, 1)
    better <- \(f) is_higher(f, fit)
    go <- \(values) refit_at(cm, fit, fit_from, values, down$params %||% fit$setup$params)
    # A direction that bends upwards: run both sides. When they are equally high (mirror-image modes), take the one with the
    # larger sum of parameter values, so that the result does not depend on rounding error
    if (!is.null(down$downhill) && fit$left_saddle < max_escapes) {
      fits <- Filter(\(f) !is.null(f) && better(f), lapply(grid_escape(down$m, down$downhill), go))
      if (length(fits) > 0) {
        tops <- vapply(fits, \(f) utils::tail(f$objective, 1), numeric(1))
        near <- which(tops >= max(tops) - 1e-6 * (1 + abs(top)))
        size <- vapply(fits[near], \(f) sum(unlist(f$values[down$params])), numeric(1))
        count <- fit$left_saddle + 1L
        fit <- fits[[near[which.max(size)]]]
        fit$left_saddle <- count
        next
      }
    }
    more <- more + 1
    if (more > max_more) break
    # Stopped on a flat stretch: it may be higher on the other side of the kink, which the gradient there does not show
    over <- idle_better(down)
    new <- if (!is.null(over)) go(over)
    if (!is.null(new) && better(new)) {
      new$left_saddle <- fit$left_saddle
      fit <- new
      next
    }
    from <- if (kinks && !is.null(down$m)) kink_climb(down$m, down$curve, latent = isTRUE(fit$setup$kinks)) else (if (is.null(fit$setup$laplace)) edge_better(fit) else edge) %||% edge_reached(down) %||% if (isTRUE(down$gain > small)) newton_climb(down$m, down$curve)
    new <- if (!is.null(from)) go(from)
    if (!is.null(new) && better(new)) {
      new$left_saddle <- fit$left_saddle
      fit <- new
      next
    }
    # A higher point (from) can be named but ECM does not get there, or it stopped at a saddle point
    if (!is.null(from) && isTRUE(down$gain > if (kinks) 0.1 else 1e-3) || !is.null(down$downhill)) {
      fit$converged <- FALSE
      fit$not_stationary <- down$names
    }
    break
  }
  fit
}

# No higher point on either side along the direction that bends upwards: the sign of the curvature is only rounding error
really_rises <- function(down) {
  d <- down$downhill
  if (is.null(d)) return(FALSE)
  top <- down$m$lp(d$at)$value
  for (t in c(1, 0.25, 0.05) / sqrt(d$curv)) for (side in c(1, -1)) {
    if (isTRUE(down$m$lp(d$at + side * t * d$dir)$value > top + 1e-12 * (1 + abs(top)))) return(TRUE)
  }
  FALSE
}

cm_is_gauss <- function(cm, k) identical(cm$families[[k]]$type, "gauss")

# The gradient and curvature at the stopping point. downhill is the direction that bends upwards (only at a saddle point),
# gain is the increase from one Newton step, names are the elements that the increase mainly comes from, idle are the
# elements on a flat stretch, without effect on the objective (R/crease.R), and away are the elements still running to
# infinity or to the edge of their range: along a direction to infinity the gradient and the curvature go to 0 together
# while the Newton step keeps the same size.
# together are the elements that run to infinity only jointly (run_together())
# NULL for models that cannot be checked
ecm_downhill <- function(fit) {
  setup <- fit$collapse$setup %||% fit$setup
  if (is.null(setup) || !is.null(setup$bifactor)) return(NULL)
  if (!is.null(setup$laplace)) return(laplace_downhill(fit))
  ccm <- fit$collapse$cm %||% fit$cm
  # Adaptive nodes are placed again as the parameters move: for variables with a very small standard deviation, and in the
  # direction where intercept and slope cancel, a small move of the parameters already leaves the original nodes, and nodes
  # that stay still would measure an uphill direction that does not exist. The curvature is computed by the formula of Louis
  # at the placed nodes, as in climb_moving()
  move <- nodes_move(setup)
  setup$adaptive <- move
  cplan <- fit$collapse$plan %||% fit$plan
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  blocks <- with_units(cplan[setup$params], setup$unit)
  m <- marginal_frame(ccm, setup, blocks, fit$values)
  if (m$p == 0) return(NULL)
  if (move && as.numeric(m$n_row) * m$p < 6e7) m$hessian <- \(u) frozen_hessian(ccm, setup, blocks, m, u, m$lp(u)$setup)
  if (m$p <= 40 && narrow_latent(ccm, setup, fit$values)) m <- plain_differences(m, unlist(lapply(blocks, free_is_linear))[!is.na(unlist(m$index))])
  curve <- if (fit_has_kinks(fit)) with_soft_kinks(0.1, marginal_curve(m, m$u0)) else marginal_curve(m, m$u0)
  if (is.null(curve)) return(NULL)
  h <- abs(diag(curve$H))
  g <- curve$g
  # Location parameters without a range; those whose rows are all normal always have a maximum and are not looked at
  can_run <- unlist(lapply(blocks, \(b) rep_len(!sup_open(b$support) |
    any(vapply(child_decls(b), \(k) !cm_is_gauss(ccm, k), logical(1))), block_n_free(b))))
  used <- !is.na(unlist(m$index))
  names <- coordinate_names(blocks)[used]
  running <- which((h < 1e-4 | (h < 1e-2 & abs(g) > 0.2 * h)) & can_run[used])
  # After moving step units towards 0 (log scale) the objective is almost unchanged
  top <- m$lp(m$u0)$value
  moved <- \(i, t) tryCatch(m$lp(replace(m$u0, i, m$u0[i] + t))$value, error = \(e) NA_real_)
  level <- \(i, step = 3) isTRUE(abs(moved(i, -step) - top) < 0.01)
  # A very small standard deviation: the error of the differences in H (4e-4 for one person) is larger than the true
  # curvature, and h does not show that it is flat. Look directly at the objective:
  # towards 0 it hardly changes and does not get lower (with a standard deviation that is small but not 0 it gets
  # lower), and there is no curvature nearby
  small <- setdiff(which((toward_zero(blocks) & small_scale(fit, blocks))[used]), running)
  best_at_0 <- \(i) isTRUE(moved(i, -3) - top > -1e-6) && level(i) && isTRUE(abs(moved(i, 0.1) + moved(i, -0.1) - 2 * top) < 1e-4)
  running <- union(running, Filter(best_at_0, small))
  # Parameters not read by the likelihood of ML (hyperparameters that appear only in priors, items without data) stay at
  # their starting values and are not running away.
  # Look at the model before merging: persons merged by total score do not have a row for every item
  if (!isTRUE(setup$use_prior)) {
    running <- intersect(running, which(unlist(lapply(blocks, \(b) likelihood_reads(fit$cm, fit$setup, b)))[used]))
  }
  # Those that stopped on a kink have already reached the top; those on the flat stretch (the s of pmax(s, 0.6) is much
  # smaller than 0.6) are not running away either
  linear <- unlist(lapply(blocks, free_is_linear))[used]
  still <- setup
  still$adaptive <- FALSE
  # Elements without effect on the likelihood are also reported when the prior has curvature (MAP). First look only at the
  # expressions; only when no row would change, confirm it with the objective
  bendy <- if (!fit_has_kinks(fit)) bend_params(fit$cm, setup$params) else character()
  idle <- which(names %in% unlist(lapply(bendy, \(v) flat_elements(fit, v))))
  bent <- running[coordinate_vars(names[running]) %in% bendy]
  # The objective without the prior of v itself
  bare <- function(v, u) {
    own <- vapply(ccm$ir$decls[still$other_decls], \(d) identical(d$target, v), logical(1))
    still$other_decls <- still$other_decls[!own]
    ecm_objective(ccm, still, m$values_at(u))$value
  }
  if (length(c(bent, idle)) > 0) {
    one <- rep(1, m$p)
    idle <- no_effect_here(bare, m$u0, coordinate_vars(names), union(bent, idle))
    creased <- which(crease_coords(\(u) ecm_objective(ccm, still, m$values_at(u))$value, m$u0, one, linear, setdiff(bent, idle)))
    running <- setdiff(running, c(idle, creased))
  }
  # The covariance matrix is nearly singular (a variance of 0, a correlation of 1 or -1): a diagonal element of the Cholesky
  # factor goes to 0 and the objective hardly changes. The estimate is at the edge of its range, not running to infinity.
  # Move only one unit: 86% of the difference to 0 lies here, and further away the inverse matrix cannot be computed
  cov_diag <- unlist(lapply(blocks, \(b) rep(b$update %in% c("invwishart", "wishart"), block_n_free(b))))[used] & !linear
  singular <- Filter(\(i) level(i, 1), which(cov_diag & (h < 1e-2 | seq_along(h) %in% running)))
  # The other elements of the row whose diagonal is 0 lose their curvature along with it
  if (length(singular) > 0) running <- setdiff(running, which(unlist(lapply(blocks, \(b) rep(b$update %in% c("invwishart", "wishart"), block_n_free(b))))[used]))
  away <- names[running]
  together <- if (!fit_has_kinks(fit) && length(singular) == 0 && curve$low >= -1e-3) run_together(m, curve, top, linear & can_run[used], running)
  # Positive parameters that go to 0 (standard deviations of random effects)
  at_zero <- names[Filter(level, running[toward_zero(blocks)[used][running] & (g[running] <= 0 | small_scale(fit, blocks)[used][running])])]
  part <- abs(curve$step * g)
  # Elements that go to the edge of their range: there is a finite bound in the direction of the Newton step
  side <- do.call(cbind, lapply(blocks, \(b) {
    limit <- is.null(b$ordered_tr) && !is.null(b$support)
    vapply(1:2, \(s) limit & rep_len(is.finite(sup_side(b$support, s)), block_n_free(b)), logical(block_n_free(b))) |> matrix(ncol = 2) |> t()
  }))[, used, drop = FALSE]
  to_edge <- which(ifelse(g > 0, side[2, ], side[1, ]) & (names %in% away | part > 0.1 * max(part)) & g != 0)
  o <- order(-part)
  # The objective with the nodes held still, for edge_reached(): nodes cannot be placed where the standard deviation is 0
  setup$adaptive <- FALSE
  at_rest <- \(u) ecm_objective(ccm, setup, m$values_at(u))$value
  out <- list(away = away, together = names[together], singular = names[singular], at_zero = at_zero, idle = names[idle], idle_at = idle, idle_vars = coordinate_vars(names)[idle], bare = bare, m = m, at_rest = at_rest, to_edge = to_edge, params = setup$params, curve = curve, gain = curve$gain, names = names[o[part[o] > 0.1 * max(part)]])
  if (curve$low < -1e-3) {
    out$downhill <- list(at = m$u0, dir = curve$dir, curv = curve$dir_curv)
    out$names <- names[abs(curve$dir) > 0.3 * max(abs(curve$dir))]
  }
  out
}

# Several elements run to infinity together (a 2 x 2 logit with an empty cell): each one by itself has curvature, and only
# the joint direction is flat.
# When the objective still gets higher after 1 and 2 units along the Newton step in that direction, and more and more
# slowly, there is no maximum. Directions that the data cannot tell apart (collinear covariates) are equally high
# however far one goes, and do not count
run_together <- function(m, curve, top, can_run, running) {
  flat <- which(apply(abs(curve$basis), 2, max) > 10)
  B <- curve$basis[, flat, drop = FALSE]
  d <- drop(B %*% crossprod(B, curve$g))
  if (length(flat) == 0 || !any(d != 0)) return(integer())
  d <- d / max(abs(d))
  who <- which(abs(d) > 0.1)
  if (length(setdiff(who, running)) == 0 || !all(can_run[who])) return(integer())
  rise <- diff(c(top, vapply(1:2, \(t) tryCatch(m$lp(m$u0 + t * d)$value, error = \(e) NA_real_), numeric(1))))
  if (isTRUE(all(rise > 1e-9 * (1 + abs(top)))) && isTRUE(rise[2] < rise[1])) who else integer()
}

# Coordinates with lower bound 0 and no upper bound
toward_zero <- function(blocks) unlist(lapply(blocks, \(b) rep_len(identical(as.numeric(b$support), c(0, Inf)), block_n_free(b))))

# Coordinates whose value is small compared with the typical size (R/scale.R). When a standard deviation is very small the
# objective is flat there, the gradient is only rounding error, and its sign does not show whether it goes to 0 or to
# infinity
small_scale <- function(fit, blocks) {
  size <- param_sizes(fit$cm)$size
  unlist(lapply(blocks, \(b) {
    n <- block_n_free(b)
    x <- as.numeric(fit$values[[b$var]])
    if (length(x) != n) return(logical(n))
    s <- rep_len(size[[b$var]], n)
    abs(x) < 0.3 * ifelse(is.na(s), 1, s)
  }))
}

# The gradient and curvature computed directly by differences of the objective. When a covariance matrix is nearly
# singular, the log density of the prior is divided by a very small variance, and the two sides of the EM identity
# almost cancel, so that only error is left; the objective with the nodes placed again is still accurate. The step of
# each coordinate depends on its curvature (curve_step())
plain_differences <- function(m, linear) {
  value <- \(u) m$lp(u)$value
  f0 <- value(m$u0)
  step <- vapply(seq_len(m$p), \(j) {
    e <- \(t) replace(numeric(m$p), j, t)
    s <- curve_step(\(t) list(up = value(m$u0 + e(t)), down = value(m$u0 - e(t))), f0, identity, 1e-3, linear[j], abs(m$u0[j]))
    if (s$flat && linear[j]) 1e-3 else s$step
  }, numeric(1))
  move <- \(j) replace(numeric(m$p), j, step[j])
  m$grad <- function(u, h = NULL, weights = NULL) vapply(seq_len(m$p), \(j) (value(u + move(j)) - value(u - move(j))) / (2 * step[j]), numeric(1))
  m$hessian <- function(u) {
    f <- value(u)
    H <- diag(vapply(seq_len(m$p), \(j) (value(u + move(j)) - 2 * f + value(u - move(j))) / step[j]^2, numeric(1)), m$p)
    for (i in seq_len(m$p)) for (j in seq_len(i - 1)) {
      a <- move(i)
      b <- move(j)
      H[i, j] <- H[j, i] <- (value(u + a + b) - value(u + a - b) - value(u - a + b) + value(u - a - b)) / (4 * step[i] * step[j])
    }
    H
  }
  m
}

# Whether the objective rises as the gradient says when moving a part of the Newton step along direction b (it does
# not when the gradient is 0 / 0)
climbs <- function(m, u, live, b, g) {
  slope <- sum(b * g)
  if (slope^2 / 2 < 1e-7) return(TRUE)
  top <- m$lp(u)$value
  for (t in c(1, 0.1, 0.01, 1e-3)) {
    up <- m$lp(replace(u, live, u[live] + t * slope * b))$value - top
    if (isTRUE(up > max(0.5 * t * slope^2, 1e-9 * (1 + abs(top))))) return(TRUE)
  }
  FALSE
}

# The gradient, the Hessian, the Newton step and its gain at u. negative curvature is judged on the correlation scale:
# S H S, where S makes the diagonal 1.
# Covariates that are not centred make intercept and slope almost perfectly correlated, and the Hessian by differences is
# only error in that direction:
# change to the eigenvector directions and take the differences of the gradient once more (whitened); the curvature
# there is always near 1 and much more accurate.
# m$hessian: replaces the method for the Hessian
marginal_curve <- function(m, u, max_eval = 3000) {
  g <- m$grad(u)
  H <- if (!is.null(m$hessian)) m$hessian(u) else if (is.null(m$n_row) || as.numeric(m$n_row) * m$p < 6e7) marginal_hessian_louis(m, u)
  if (is.null(H)) {
    if (m$p * m$grad_cost > max_eval) return(NULL)
    H <- marginal_hessian_dense(m, u, 1e-4)
  }
  if (!all(is.finite(H)) || !all(is.finite(g))) return(NULL)
  p <- m$p
  d <- abs(diag(H))
  # Elements with almost no curvature (a guessing parameter that shrank to 1e-11) are looked at separately: after
  # scaling the diagonal to 1, the sign is only rounding error
  floor <- max(1e-5, 16 * .Machine$double.eps * abs(m$lp(u)$value) / 1e-8)
  # The diagonal is 0 but there are cross terms with other elements: there is certainly a direction that bends upwards
  # (an NRM with all slopes at 0). Use the size of the cross terms as the scale
  cross <- apply(abs(H - diag(diag(H), p)), 1, max)
  d <- ifelse(d <= floor & cross > 100 * floor, cross, d)
  live <- which(d > floor)
  basis <- diag(1 / sqrt(floor), p)
  dir <- numeric(p)
  low <- 1
  if (length(live) > 0) {
    s <- 1 / sqrt(d[live])
    ev <- eigen(-H[live, live, drop = FALSE] * outer(s, s), symmetric = TRUE)
    low <- min(ev$values)
    dir[live] <- s * ev$vectors[, length(live)]
    dir <- dir / sqrt(sum(dir^2))
    own <- sweep(s * ev$vectors, 2, sqrt(pmax(abs(ev$values), 1e-12)), "/")
    if (min(abs(ev$values)) < 1e-4 && low > -1e-3 && length(live) * m$grad_cost <= max_eval) {
      w <- whiten(\(t, h) m$grad(replace(u, live, t), h)[live], u[live], own, flat = which(abs(ev$values) < 1e-2))
      if (is.null(w)) return(NULL)
      # Directions whose curvature is only rounding error (the mean and all difficulties moving together): the Newton step
      # there is 0 / 0 and is not taken. Nearly collinear covariates (x and x^2, x near 2005) have an equally small
      # curvature, but there really is a way to go: move a little along the gradient, and keep the direction when the
      # objective rises with it
      own <- w$basis
      for (j in which(w$sign == 0 | sqrt(colSums((own / s)^2)) > 2e5)) if (!climbs(m, u, live, own[, j], g[live])) own[, j] <- 0
    }
    basis[live, live] <- own
  }
  gb <- drop(crossprod(basis, g))
  list(g = g, H = H, low = low, dir = dir, dir_curv = -sum(dir * (-H %*% dir)), basis = basis, step = drop(basis %*% gb), gain = sum(gb^2) / 2)
}

# The values of the negative Hessian in the directions of basis, computed by differences of the gradient; then change
# to the basis that turns it into the identity matrix. At most four times:
# the first basis comes from a Hessian that is not accurate enough, and the scale of the flattest direction can be far
# off. sign is the sign of the curvature in each direction (0 is no curvature).
# flat: only these directions are inaccurate, the others are already the identity matrix in basis. Take the
# differences only for these, and remove their cross terms with the other directions
whiten <- function(grad, u, basis, rounds = 4, flat = seq_len(ncol(basis))) {
  rest <- setdiff(seq_len(ncol(basis)), flat)
  B <- basis[, flat, drop = FALSE]
  K <- basis[, rest, drop = FALSE]
  p <- length(flat)
  good <- FALSE
  for (round in seq_len(rounds)) {
    # Once the scale of the directions is settled, go a little further: when intercept and slope cancel, a step that is
    # too short shows only rounding error
    h <- if (good) 0.03 else 1e-3
    D <- matrix(vapply(seq_len(p), \(j) {
      e <- h * B[, j]
      (grad(u - e, 1e-3) - grad(u + e, 1e-3)) / (2 * h)
    }, numeric(length(u))), ncol = p)
    R <- crossprod(B, D)
    R <- (R + t(R)) / 2
    if (length(rest) > 0) {
      C <- crossprod(K, D)
      R <- R - crossprod(C)
      B <- B - K %*% C
    }
    if (!all(is.finite(R))) return(NULL)
    ev <- eigen(R, symmetric = TRUE)
    B <- sweep(B %*% ev$vectors, 2, sqrt(pmax(abs(ev$values), 1e-6)), "/")
    if (good) break
    good <- max(abs(ev$values)) < 10 * min(abs(ev$values))
  }
  sign <- rep(1, ncol(basis))
  sign[flat] <- ifelse(abs(ev$values) > 1e-6, sign(ev$values), 0)
  basis[, flat] <- B
  list(basis = basis, sign = sign)
}

# Newton steps from the stopping point, accepting only those that go up. Returns the parameter values, or NULL when
# there is no higher point
newton_climb <- function(m, curve = NULL, n = 8, max_eval = 3000, start = m$u0, tol = 1e-7, keep = FALSE) {
  value <- function(u) {
    f <- m$lp(u)$value
    if (is.finite(f)) f else -Inf
  }
  u <- start
  f <- first <- value(u)
  for (i in seq_len(n)) {
    # keep: the curvature stays the one that was given, only the gradient is computed again
    if (keep && !is.null(curve)) {
      curve$g <- m$grad(u)
      gb <- drop(crossprod(curve$basis, curve$g))
      curve$step <- drop(curve$basis %*% gb)
      curve$gain <- sum(gb^2) / 2
    }
    if (is.null(curve)) curve <- marginal_curve(m, u, max_eval)
    if (is.null(curve) || curve$gain < tol) break
    # When the Newton step cannot move (the curvature of one direction is only error), move along the gradient scaled by the
    # diagonal curvature instead
    d <- abs(diag(curve$H))
    plain <- ifelse(d > 0, curve$g / pmax(d, 1e-8), 0) / length(u)
    for (step in list(curve$step, pmax(pmin(plain, 5), -5))) {
      for (t in 2^-(0:14)) {
        f1 <- value(u + t * step)
        if (f1 > f) break
      }
      if (f1 > f) break
    }
    if (f1 <= f) break
    u <- u + t * step
    f <- f1
    if (!keep) curve <- NULL
  }
  if (f > first) structure(m$values_at(u), at = u)
}
# A likelihood with kinks: going coordinate by coordinate (or along a one-sided gradient) stops on the ridge of a
# kink. Round off |u| and then take Newton steps, with a rounding width that gets smaller each time;
# the end points are compared by the original objective
kink_climb <- function(m, curve, latent) {
  # With latent variables the integral has already smoothed a part, and the grid is also jagged by about 0.01: use fewer
  # widths and do not chase smaller differences
  small <- if (latent) 1e-2 else 1e-5
  u <- m$u0
  first <- m$lp(u)$value
  best <- list(value = first + small, u = NULL)
  for (width in if (latent) c(0.1, 0.01) else c(0.3, 0.03, 0.003, 5e-4)) {
    u <- attr(with_soft_kinks(width, newton_climb(m, if (latent) curve, start = u, tol = small / 10, keep = latent)), "at") %||% u
    f <- m$lp(u)$value
    if (isTRUE(f > best$value)) best <- list(value = f, u = u)
  }
  if (!is.null(best$u)) m$values_at(best$u)
}

# When the maximum is at the edge of the range (a guessing parameter of 0), ECM keeps going there on the logit scale,
# more and more slowly. Put it directly on the bound and compare
edge_reached <- function(down) {
  if (length(down$to_edge) == 0) return(NULL)
  m <- down$m
  at <- \(j) replace(m$u0, j, sign(down$curve$g[j]) * Inf)
  top <- down$at_rest(m$u0)
  # NaN (0 * Inf) is common at the limit; isTRUE() skips it
  for (j in c(list(down$to_edge), if (length(down$to_edge) > 1) as.list(utils::head(down$to_edge, 10)))) {
    if (isTRUE(suppressWarnings(down$at_rest(at(j))) > top + 1e-7)) return(m$values_at(at(j)))
  }
  NULL
}

# Elements without effect on the likelihood (the s of pmax(s, 20) is below 20) are moved one at a time to the other
# side of the kink, to see whether the objective gets higher.
# How far away the kink is is not known, and the hill on the other side may be narrow (in exp(pmax(ls, 1)) a small
# difference in ls makes a large difference): first find where the change begins, then try from there, from near to far
idle_better <- function(down, max_alone = 12) {
  best <- NULL
  if (length(down$idle_at) == 0) return(NULL)
  u <- down$m$u0
  safe <- function(expr) {
    f <- tryCatch(suppressWarnings(expr), error = function(e) NA_real_)
    if (is.finite(f)) f else -Inf
  }
  value <- \(x) safe(down$at_rest(x))
  start <- value(u)
  if (!is.finite(start)) return(NULL)
  slack <- max(1e-6, 1e-12 * abs(start))
  top <- start + slack
  for (k in utils::head(seq_along(down$idle_at), max_alone)) for (side in c(1, -1)) {
    j <- down$idle_at[k]
    move <- \(t) replace(u, j, u[j] + side * t)
    tried <- far <- c(0.1, 0.3, 1, 2, 3, 5, 10, 30)
    at <- vapply(far, \(t) value(move(t)), numeric(1))
    # Where the change begins: without its own prior (with MAP the prior has a slope on the flat stretch too)
    like <- \(t) safe(down$bare(down$idle_vars[k], move(t)))
    flat <- like(0)
    other <- \(t) abs(like(t) - flat) > slack
    hit <- if (!any(at > top)) Position(other, far)
    if (length(hit) == 1 && !is.na(hit)) {
      lo <- c(0, far)[hit]
      hi <- far[hit]
      for (i in 1:30) {
        mid <- (lo + hi) / 2
        if (other(mid)) hi <- mid else lo <- mid
      }
      near <- lo + (far[hit] - lo) * 2^-(1:14)
      tried <- c(far, near)
      at <- c(at, vapply(near, \(t) value(move(t)), numeric(1)))
    }
    if (max(at) > top) {
      top <- max(at)
      best <- move(tried[which.max(at)])
    }
  }
  if (!is.null(best)) down$m$values_at(best)
}

# Standard deviations and slopes of random effects that stopped near 0: move a little inside, place the grid again,
# and see whether the objective gets higher
edge_better <- function(fit, max_alone = 12) {
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  plan <- (fit$collapse$plan %||% fit$plan)[setup$params]
  if (is.null(setup$latent) && is.null(setup$laplace)) return(NULL)
  known <- param_sizes(fit$cm)
  spread <- unique(c(unlist(lapply(setup$prior_list, \(p) all.vars(cm$ir$decls[[p$decl]]$rhs))), if (!is.null(setup$laplace)) laplace_sds(cm, setup$laplace)))
  at <- list()
  for (b in plan) {
    if (!identical(as.numeric(b$support), c(0, Inf)) || !b$update %in% grid_updates) next
    x <- as.numeric(fit$values[[b$var]])
    s <- known$size[[b$var]]
    e <- which(x < (if (is.null(setup$laplace)) 1e-3 else 0.05) * s & rep_len(b$free %||% TRUE, length(x)) & (known$loads[[b$var]] | b$var %in% spread))
    if (length(e) > 0) at[[b$var]] <- list(var = b$var, elem = e, size = s[e])
  }
  # Standard deviations and coefficients written as an expression (exp(lu)): the elements for which the value of the
  # expression is much smaller than the size that the data can show
  exprs <- lapply(Filter(\(a) isTRUE(a$latent) && !all(is.na(a$to)), known$start), \(a) {
    v <- scale_leaf(fit$cm, a$arg, c(fit$cm$latent$quadrature, fit$cm$latent$sum, names(cm$ordered)))
    if (is.null(v) || !v %in% setup$params || !all(sup_open(plan[[v]]$support))) return(NULL)
    b <- fit$plan[[v]]
    now <- tryCatch(abs(rep_len(eval_decl(fit$cm, a$decl, a$arg, fit$values), length(a$to))), error = function(e) NULL)
    if (is.null(now)) return(NULL)
    low <- which(tapply(now / a$to, factor(scale_rows(b, a$decl, fit$values[[v]], a$to), seq_along(fit$values[[v]])), stats::median, na.rm = TRUE) < 1e-3)
    if (length(low) > 0) list(var = v, elem = low, move = \(frac) solve_scale(fit$cm, a$decl, a$arg, b, frac * a$to, fit$values)[[v]])
  })
  exprs <- Filter(Negate(is.null), exprs)
  if (length(at) + length(exprs) == 0) return(NULL)
  if (!is.null(setup$laplace)) setup$laplace$tol <- 1e-16
  value <- function(v) tryCatch(ecm_objective(cm, place_nodes(cm, setup, v), v)$value, error = function(e) -Inf)
  best <- NULL
  top <- value(fit$values)
  if (!is.finite(top)) return(NULL)
  top <- top + max(1e-6, 1e-12 * abs(top))
  try_at <- function(var, elem, put) for (frac in c(0.01, 0.1, 0.5)) {
    v <- fit$values
    x <- put(frac)
    if (is.null(x)) next
    v[[var]][elem] <- x
    f <- value(v)
    if (isTRUE(f > top)) {
      top <<- f
      best <<- v
    }
  }
  larger <- \(a, x) if (any(x > as.numeric(fit$values[[a$var]])[a$elem])) x
  for (a in at) {
    try_at(a$var, a$elem, \(frac) larger(a, frac * a$size))
    if (length(a$elem) > 1 && length(a$elem) <= max_alone) for (i in seq_along(a$elem)) {
      one <- list(var = a$var, elem = a$elem[i], size = a$size[i])
      try_at(one$var, one$elem, \(frac) larger(one, frac * one$size))
    }
  }
  for (a in exprs) {
    try_at(a$var, a$elem, \(frac) a$move(frac)[a$elem])
    if (length(a$elem) > 1 && length(a$elem) <= max_alone) for (e in a$elem) try_at(a$var, e, \(frac) a$move(frac)[e])
  }
  best
}

# The width (standard deviation, scale), the centre and y in each row of an observed declaration, all on the own scale
# of the distribution (log y for gamma and Weibull).
# Only distributions whose width depends on parameters are looked at; NULL for the others
decl_width <- function(cm, setup, k) {
  d <- cm$ir$decls[[k]]
  dist <- sub("^d_cens_", "", d$dist)
  args <- jaba.graph::ir_dist_args(d)
  reads <- function(nm) any(unlist(lapply(args[nm], all.vars)) %in% setup$params)
  if (d$target %in% cm$est_vars) return(NULL)
  nm <- location_scale(dist)
  if (!is.null(nm)) {
    if (!reads(nm[2])) return(NULL)
    return(list(log = dist == "dlnorm", width = \(v) eval_decl(cm, k, args[[nm[2]]], v), center = \(v) eval_decl(cm, k, args[[nm[1]]], v),
      expr = args[nm[2]]))
  }
  arg <- \(nm, v) eval_decl(cm, k, args[[nm]], v)
  switch(dist,
    dgamma = if (reads("shape")) list(log = TRUE, width = \(v) 1 / sqrt(arg("shape", v)), center = \(v) log(arg("shape", v) * arg("scale", v)), expr = args["shape"]),
    dinvgamma = if (reads("shape")) list(log = TRUE, width = \(v) 1 / sqrt(arg("shape", v)), center = \(v) -log(arg("shape", v) * arg("rate", v)), expr = args["shape"]),
    dweib = if (reads("shape")) list(log = TRUE, width = \(v) 1 / arg("shape", v), center = \(v) log(arg("scale", v)), expr = args["shape"]),
    dbeta = if (reads(c("shape1", "shape2"))) list(log = FALSE, expr = args[c("shape1", "shape2")],
      width = \(v) {
        a <- arg("shape1", v)
        b <- arg("shape2", v)
        sqrt(a / (a + b) * (b / (a + b)) / (a + b + 1))
      }, center = \(v) arg("shape1", v) / (arg("shape1", v) + arg("shape2", v))))
}

# For each observed declaration whose width depends on parameters: the smallest width divided by the standard
# deviation of the data in that row
scale_sizes <- function(cm, setup, values) {
  out <- numeric()
  for (k in setdiff(setup$active_decls, vapply(setup$prior_list, `[[`, integer(1), "decl"))) {
    w <- decl_width(cm, setup, k)
    if (is.null(w)) next
    r <- vapply(width_states(cm, setup, w, values), \(v) min(suppressWarnings(w$width(v)) / y_spread(cm, setup, k, w$log), na.rm = TRUE), numeric(1))
    if (any(is.finite(r))) out[cm$ir$decls[[k]]$target] <- min(r)
  }
  out
}

# The width that is so small that there is no need to go on. The density of a shape parameter is only rounding error near
# 1e12, where the width is 1e-6
scale_floor <- function(cm, setup) {
  k <- setdiff(setup$active_decls, vapply(setup$prior_list, `[[`, integer(1), "decl"))
  dist <- sub("^d_cens_", "", vapply(cm$ir$decls[k], \(d) d$dist %||% "", character(1)))
  stats::setNames(ifelse(dist %in% c("dgamma", "dinvgamma", "dweib", "dbeta"), 2e-6, 1e-10), vapply(cm$ir$decls[k], `[[`, character(1), "target"))
}

# When the expression of the width reads a class, compute it once for each class
width_states <- function(cm, setup, w, values) {
  classes <- c(cm$latent$sum, cm$latent$quadrature)
  if (is.null(setup$latent) || !any(unlist(lapply(w$expr, all.vars)) %in% classes)) return(list(values))
  lapply(seq_len(nrow(setup$nodes)), \(q) set_node(setup, values, q))
}

y_spread <- function(cm, setup, k, log) {
  key <- paste0("spread:", k)
  if (!is.null(setup$sizes[[key]])) return(setup$sizes[[key]])
  y <- decl_target(cm, k, cm$values)
  if (log) y <- log(ifelse(y > 0, y, NA))
  out <- row_sizes(cm, k, y, cm$est_vars, cm$latent$quadrature, cm$latent$sum)
  if (is.environment(setup$sizes)) setup$sizes[[key]] <- out
  out
}

# The likelihood has no upper bound: the width is almost 0 and still wants to shrink (one class of a mixture shrinks to a
# single person). A small width alone is not a problem:
# in a regression that fits very well the mean square of the residuals equals the square of the width; in a class that
# shrank to one point the residuals are 0. Returns the names of those declarations
zero_scales <- function(cm, setup, values, weights = NULL) {
  size <- scale_sizes(cm, setup, values)
  out <- names(size)[size < 1e-12]
  # When the shape parameters of gamma and beta are above 1e11, the density itself is only rounding error
  tiny <- 3e-6
  for (k in setdiff(setup$active_decls, vapply(setup$prior_list, `[[`, integer(1), "decl"))) {
    name <- cm$ir$decls[[k]]$target
    on_nodes <- k %in% setup$weighted_decls && is.matrix(weights)
    # ML with one scale per class: when all data of that class lie at one point there is no upper limit, and the scale
    # need not be as small as 1e-6 to count
    by_class <- on_nodes && isTRUE(setup$discrete) && !isTRUE(setup$use_prior)
    small <- if (by_class) 1e-3 else tiny
    if (name %in% out || !isTRUE(size[name] < small)) next
    w <- decl_width(cm, setup, k)
    if (is.null(w)) next
    y <- decl_target(cm, k, values)
    if (w$log) y <- log(y)
    push <- total <- width <- rel <- numeric(0)
    for (q in if (on_nodes) seq_len(nrow(setup$nodes)) else 1L) {
      v <- if (on_nodes) set_node(setup, values, q) else values
      s <- w$width(v)
      p <- if (on_nodes) node_weight(setup, weights, k, q) else rep(1, length(y))
      use <- which(s / y_spread(cm, setup, k, w$log) < small & is.finite(y) & p > 0)
      push <- c(push, sum(p[use] * (1 - pmin(((y[use] - w$center(v)[use]) / s[use])^2, 1e6))))
      total <- c(total, sum(p[use]))
      width <- c(width, min(s))
      rel <- c(rel, min(s / y_spread(cm, setup, k, w$log)))
    }
    apart <- on_nodes && isTRUE(setup$discrete) && max(width) > min(width) * (1 + 1e-8)
    need <- ifelse(rel < tiny, 0.5, 0.99)
    if (isTRUE(if (apart) any(push > need * total & total > 0.5) else sum(push) > max(need) * sum(total))) out <- c(out, name)
  }
  out
}

# The standard deviation of an integrated variable shrank below one thousandth of its typical size (R/scale.R), and
# the prior density is infinite at 0 (half_t_var(), gamma() with a shape below 1): the posterior density has no upper
# bound at 0, and that point is not an estimate. Without a prior, shrinking to 0 is a normal boundary solution and
# does not count
sunk_scales <- function(cm, setup, values) {
  if (!isTRUE(setup$use_prior)) return(character())
  spiked <- character()
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (!d$target %in% setup$params) next
    if (d$dist == "dgamma" && all(as.numeric(decl_args(cm, k, values)$shape) >= 1) || !d$dist %in% c("dgamma", "d_half_t_var")) next
    spiked <- c(spiked, d$target)
  }
  if (length(spiked) == 0) return(character())
  out <- character()
  for (k in vapply(setup$prior_list, `[[`, integer(1), "decl")) {
    d <- cm$ir$decls[[k]]
    if (d$dist != "dnorm") next
    e <- jaba.graph::ir_dist_args(d)$sd
    if (!any(all.vars(e) %in% spiked)) next
    now <- tryCatch(min(eval_decl(cm, k, e, values)), error = function(e) NA_real_)
    if (isTRUE(now < 1e-3 * stats::median(param_sizes(cm)$size[[d$target]]))) out <- c(out, d$target)
  }
  out
}

# The Hessian at v: the grid stays at the position for v
frozen_hessian <- function(cm, setup, blocks, m, v, placed) {
  setup <- placed %||% setup
  setup$adaptive <- FALSE
  if (m$adaptive) m <- marginal_frame(cm, setup, blocks, m$values_at(v), free = m$free)
  marginal_hessian_louis(m, v) %||% marginal_hessian_dense(m, v)
}
