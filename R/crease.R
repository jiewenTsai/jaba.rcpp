# Estimates exactly at a kink of the parameter ----------------------------------------------
#
# With expressions such as pmin(a, 1), abs(b), pmax(q[item], k) the maximum is often exactly at the kink: the
# likelihood wants a larger a, and the prior pulls a back to exactly 1. There the slopes on the left and on the
# right differ, there is no second derivative, and the "curvature" from differences is the difference of the
# slopes divided by the step length, so it depends only on the step length. The standard error is therefore NA
# (cond_se()), and it must not be said that the estimate is still running to infinity (ecm_downhill()).
# Looks only at parameters inside functions that may bend (may_bend()); other models take no extra time.

# Parameters that appear inside functions that may bend
bend_params <- function(cm, params, test = may_bend) {
  exprs <- unlist(lapply(seq_along(cm$ir$decls), \(k) if (identical(cm$ir$decls[[k]]$type, "stoch")) decl_exprs(cm, k)), recursive = FALSE)
  Filter(\(v) any(vapply(exprs, \(e) test(e, v), logical(1))), params)
}

# f is the objective in one coordinate (0 is the estimate, t is in the unit of that coordinate). TRUE when the
# estimate is at a kink.
# The second difference is proportional to the square of the step length where the function is smooth, and to
# the step length at a kink: when the step is cut to a third, the former leaves 1/9 and the latter 1/3.
# ECM may stop a little away from the kink, farther than the smallest step length, and then the differences do
# not see it: the slope is still large there, so first find the highest point nearby and then look (climb)
on_crease <- function(f, linear = TRUE, climb = TRUE) {
  value <- \(t) tryCatch(suppressWarnings(f(t)), error = function(e) NA_real_)
  look <- function(at) {
    f0 <- value(at)
    second <- \(t) c(value(at - t), value(at + t))
    drop <- \(y) abs(2 * f0 - sum(y))
    noise <- 1e4 * .Machine$double.eps * (1 + abs(f0))
    # Step length at which the two sides of the objective together are about 0.1 lower, roughly 0.3 standard errors
    t <- 0.1
    lo <- 0
    hi <- Inf
    for (i in 1:40) {
      d <- drop(second(t))
      if (is.finite(d) && d >= 0.03 && d <= 0.3) break
      if (is.finite(d) && d < 0.03) lo <- t else hi <- t
      cap <- if (linear) 1e12 else 2
      if (lo >= cap || hi < 1.01 * lo) break
      new <- if (is.finite(d) && d > noise) t * min(max(sqrt(0.1 / d), 1e-3), 1e3) else if (is.finite(d)) 30 * t else t / 30
      if (new <= lo || new >= hi) new <- if (lo > 0 && is.finite(hi)) sqrt(lo * hi) else if (lo > 0) 10 * lo else hi / 10
      t <- min(new, cap)
    }
    steps <- t / 3^(0:3)
    pairs <- lapply(steps, second)
    d <- vapply(pairs, drop, numeric(1))
    if (!all(is.finite(d))) return(list(bent = FALSE, gain = 0, width = t))
    small <- pairs[[4]]
    slope <- (small[2] - small[1]) / (2 * steps[4])
    # A weak kink (the slopes of the two sides differ only a little) only just shows at the smallest step, and is
    # clearer one step smaller. When the kink is beside the point, one step smaller goes back to 1/9
    weak <- d[4] > 100 * noise && d[4] > 0.12 * d[3] && isTRUE(drop(second(steps[4] / 3)) > 0.12 * d[4])
    # The top is exactly at the 1 of pmin(a, 1): the slopes of both sides are 0, one side has curvature and the
    # other is flat. At every step length the second difference is the mean of the two sides and shows nothing; the
    # difference between the two sides has to be looked at. For a smooth function this difference, without the
    # slope, is proportional to the cube of the step length, too small to be seen here
    odd <- vapply(pairs, \(y) y[2] - y[1], numeric(1))
    uneven <- d[4] > 100 * noise && abs(odd[3] - 3 * odd[4]) > 0.3 * 6 * d[4]
    list(bent = any(d[3:4] > 0.15 * d[2:3] & d[2:3] > noise) || weak || uneven, gain = if (d[4] > noise) slope^2 / (2 * d[4] / steps[4]^2) else 0, width = t)
  }
  here <- look(0)
  if (here$bent) return(TRUE)
  if (!climb || !isTRUE(here$gain > 1e-3)) return(FALSE)
  top <- tryCatch(suppressWarnings(stats::optimize(\(t) max(value(t), -1e300, na.rm = TRUE), c(-1, 1) * here$width, maximum = TRUE,
    tol = 1e-5 * here$width))$maximum, error = function(e) 0)
  look(top)$bent
}

# Which free coordinates have stopped at a kink. at: look only at these coordinates
crease_coords <- function(objective, v0, unit, linear, at) {
  out <- logical(length(v0))
  for (i in at) out[i] <- on_crease(\(t) objective(replace(v0, i, v0[i] + t * unit[i])), linear[i])
  out
}

# Each coordinate is "bend" (the estimate is at a kink, or so close that there is a kink within the step length
# of the differences), "flat" (on a flat stretch, without effect on the objective) or "".
# curves is the result of frame_curves(). Most coordinates are far from a kink: the curvature from a move of 0.3
# standard errors is the same as the curvature of the differences (0.02 standard errors), and the slope is 0, so
# there is no kink in between; this costs only two more evaluations. Only those that differ are searched closely
# (on_crease()). at_top = FALSE: the value is not at the maximum (the null value of a test), the slope is not 0,
# look only at that point
frame_creases <- function(fit, fr, curves, at_top = TRUE) {
  out <- character(fr$p)
  if (fit_has_kinks(fit)) return(out)
  vars <- coordinate_vars(fr$names)
  maybe <- bend_params(fr$cm, fr$setup$params)
  at <- which(vars %in% maybe)
  if (length(at) == 0) return(out)
  # Those whose function name already shows a bend (pmin()). When the curvature is not like a parabola, these
  # count as being at a kink; the others may really be running to infinity
  known <- vars %in% bend_params(fr$cm, maybe, bends)
  linear <- unlist(lapply(fr$blocks, free_is_linear))[fr$free]
  objective <- if (is.null(fr$point)) fr$objective else \(v) fr$point(v)$value
  top <- objective(fr$v0)
  tiny <- 1e-14 * (1 + abs(top))
  noise <- 1e4 * .Machine$double.eps * (1 + abs(top))
  for (i in at) {
    f <- \(t) tryCatch(suppressWarnings(objective(replace(fr$v0, i, fr$v0[i] + t))), error = function(e) NA_real_)
    bend <- \(t) abs(2 * top - f(t) - f(-t)) / t^2
    curv <- curves$curv[i]
    if (!curves$flat[i] && !curves$open[i] && isTRUE(curv > 0)) {
      t <- sqrt(0.1 / curv)
      if (linear[i] || t <= 2) {
        side <- c(f(-t), f(t))
        wide <- (2 * top - sum(side)) / t^2
        gain <- if (at_top) (side[2] - side[1])^2 / (8 * wide * t^2) else 0
        if (isTRUE(abs(wide / curv - 1) < 0.1 && gain < 1e-3)) next
      }
    }
    if (all(abs(c(f(-0.01 * fr$unit[i]), f(0.01 * fr$unit[i])) - top) <= tiny, na.rm = FALSE) %in% TRUE) {
      out[i] <- "flat"
    } else if (on_crease(\(t) f(t * fr$unit[i]), linear[i], at_top) || !curves$flat[i] &&
      (curves$open[i] && known[i] && !fr$names[i] %in% fit$running_away || !curves$open[i] && isTRUE(bend(curves$size[i]) > 1.1 * bend(curves$size[i] / 5) + noise / curves$size[i]^2))) {
      out[i] <- "bend"
    }
  }
  out
}

# Which elements of variable v can be moved a little (0.01) without changing any row of the likelihood
# expressions; returns their names. Only evaluates expressions, so it is fast. The integration variable may
# happen to be 0, so other numbers are put in
flat_elements <- function(fit, v) {
  cm <- fit$cm
  b <- fit$plan[[v]]
  n <- length(fit$values[[v]])
  if (block_n_free(b) != n) return(character())
  values <- fit$values
  for (w in cm$latent$quadrature) values[[w]][] <- 0.3 + 0.7 * sin(seq_along(values[[w]]))
  reads <- var_reads(cm, v)
  decl <- cm$ir$row_decl[reads$row]
  moved <- logical(n)
  for (k in intersect(unique(decl), fit$setup$active_decls)) {
    if (cm$ir$decls[[k]]$target %in% fit$setup$params) next
    rows <- reads$row[decl == k]
    elem <- reads$elem[decl == k]
    at <- function(t) {
      x <- values
      x[[v]][] <- from_free(to_free(as.numeric(values[[v]]), b$support) + t, b$support)
      lapply(Filter(\(e) reads_any(e, v), decl_exprs(cm, k)), \(e) eval_decl(cm, k, e, x))
    }
    same <- tryCatch(suppressWarnings({
      now <- at(0)
      Reduce(`&`, lapply(c(-0.01, 0.01), \(t) Reduce(`&`, Map(\(x, y) (x == y) %in% TRUE, now, at(t)))))
    }), error = function(e) FALSE)
    if (length(same) != cm$ir$decls[[k]]$n_rows) return(character())
    moved[elem[!same[match(rows, which(cm$ir$row_decl == k))]]] <- TRUE
  }
  flat <- !moved & rep_len(b$free %||% TRUE, n) & likelihood_reads(cm, fit$setup, b)
  if (any(flat)) block_names(b, n)[flat] else character()
}

# Apart from the prior of the element itself, the objective does not change for any move near the current value:
# pmax(s, 0.6) with s much smaller than 0.6.
# rest(var, u) is the objective without the prior of var itself
no_effect_here <- function(rest, u, vars, at) {
  Filter(\(i) {
    f <- tryCatch(vapply(c(0, -0.01, 0.01), \(t) rest(vars[i], replace(u, i, u[i] + t)), numeric(1)), error = function(e) NA_real_)
    all(is.finite(f)) && all(abs(f - f[1]) <= 1e-14 * (1 + abs(f[1])))
  }, at)
}
