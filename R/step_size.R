# The size of the MH proposals and the units of the data -----------------------------------
#
# Variables without a range (regression coefficients, means) are proposed on the original scale, so the step size has
# a unit: when the unit of the response is 1e8, 0.5 amounts to not moving; when it is 1e-8, 0.5 amounts to being
# rejected every time.
# Variables with a range are proposed on the log or logit scale, which has no unit.
#
#   curve_size()    turns the curvature of the log conditional density into a conditional standard deviation; finds
#                   the step of the differences itself
#   first_steps()   the step sizes at the start of the burn-in
#   steps_learn()   first half of the burn-in: when the acceptance rate is too high or too low, compute again at the
#                   current state
#   adapt_steps()   tunes by the acceptance rate
#   flat_start()    the priors flat() and half_flat() show no size, so the data decide the starting values
#   slow_steps()    elements whose acceptance rate is still unreasonable after the burn-in

is_linear <- function(b) all(is.infinite(b$support))

# The step size (in multiples of the standard deviation) and the acceptance rate of a one-dimensional random walk on a
# normal target: a = 2 / pi * atan(2 / s). An acceptance rate of 0.44 is 2.4
rw_scale <- function(rate) 2 / tan(pi * rate / 2)
rw_best <- rw_scale(0.44)

# The step t of the differences (one per element): the second difference should fall between 1e-4 and 0.25, that is, a
# move of 0.01 to 0.5 standard deviations.
# second(t) returns the second difference d of each element and its rounding error noise.
# Returns the standard deviation t / sqrt(|d|); NA for elements that no step changes
curve_size <- function(second, t, todo = rep(TRUE, length(t))) {
  out <- rep(NA_real_, length(t))
  lo <- numeric(length(t))
  hi <- rep(Inf, length(t))
  for (k in 1:60) {
    if (!any(todo)) break
    s <- second(ifelse(todo, t, 0))
    d <- abs(s$d)
    ok <- is.finite(d)
    small <- ok & (d < 1e-4 | d <= 10 * s$noise)
    big <- !ok | d > 0.25
    hit <- todo & !small & !big
    out[hit] <- t[hit] / sqrt(d[hit])
    todo <- todo & !hit
    lo[todo & small] <- t[todo & small]
    hi[todo & big] <- t[todo & big]
    new <- ifelse(ok & d > 10 * s$noise, t * sqrt(0.01 / d), ifelse(small, 30, 1 / 30) * t)
    outside <- !(new > lo & new < hi)
    new[outside] <- ifelse(lo > 0, sqrt(lo * hi), t / 30)[outside]
    todo <- todo & is.finite(new) & new > 1e-150 & new < 1e150 & hi > 1.01 * lo
    t[todo] <- new[todo]
  }
  out
}

# The log conditional density of each unit of a block
block_target <- function(cm, b, values) if (is.null(b$unit)) block_logtarget(cm, b, values) else unit_logtarget(cm, b, values)

# Only the rows that read the block, without the prior
block_likelihood <- function(cm, b, values) {
  out <- numeric(b$n_unit %||% b$n_elem)
  for (ch in b$children) {
    ch <- child_at(cm, ch, values)
    out <- out + loglik_by(cm, ch$decl, values, if (is.null(b$unit)) ch$elem else ch$unit_row %||% b$unit[ch$elem], length(out))
  }
  out
}

# The conditional standard deviation of each element of a block at the position values (only for blocks without a
# range). NA when it cannot be computed. Uses no random numbers
elem_size <- function(cm, b, values, guess = 1, todo = NULL, target = block_target) {
  n <- b$n_elem
  todo <- (todo %||% rep(TRUE, n)) & rep_len(b$free %||% TRUE, n)
  if (!any(todo)) return(rep(NA_real_, n))
  unit <- b$unit %||% seq_len(n)
  pos <- b$pos %||% rep(1L, n)
  x <- as.vector(values[[b$var]])
  at <- function(x) {
    values[[b$var]][] <- x
    suppressWarnings(target(cm, b, values))
  }
  f0 <- at(x)
  second <- function(t) {
    d <- rep(NaN, n)
    for (p in unique(pos[t > 0])) {
      on <- pos == p & t > 0
      d[on] <- (2 * f0 - at(x + t * on) - at(x - t * on))[unit[on]]
    }
    list(d = d, noise = 100 * .Machine$double.eps * (1 + abs(f0[unit])))
  }
  curve_size(second, rep_len(guess, n) * 0.1, todo)
}

step_blocks <- function(plan) Filter(\(b) b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate)), plan)

# Initial step size: 0.5 for those with a range (log scale), 2.4 times the conditional standard deviation for those
# without
first_steps <- function(cm, plan, values) {
  lapply(step_blocks(plan), \(b) {
    out <- rep(0.5, b$n_elem)
    if (!is_linear(b)) return(out)
    s <- tryCatch(elem_size(cm, b, values), error = function(e) NA_real_)
    ifelse(is.finite(s), rw_best * s, out)
  })
}

# First half of the burn-in, looked at every 10 sweeps: for elements with an acceptance rate of 0.15 or below or 0.8 or
# above, compute the conditional standard deviation again at the current state.
# Changed only when it differs by a factor of two or more. When the start is far from the posterior, the residual
# standard deviation is still on its way, and the step size has to change along several times
steps_learn <- function(cm, plan, state, it, n_burn) {
  if (it %% 10 != 0 || it > n_burn / 2) return(state)
  for (b in Filter(is_linear, step_blocks(plan))) {
    v <- b$var
    rate <- state$batch_accepted[[v]] / state$batch_tries[[v]]
    todo <- state$batch_tries[[v]] >= 5 & (rate < 0.15 | rate > 0.8)
    if (!any(todo)) next
    s <- rw_best * tryCatch(elem_size(cm, b, state$values, state$step[[v]] / rw_best, todo), error = function(e) NA_real_)
    new <- is.finite(s) & abs(log(s / state$step[[v]])) > log(2)
    state$step[[v]][new] <- s[new]
    state$batch_accepted[[v]][new] <- 0
    state$batch_tries[[v]][new] <- 0
  }
  # The width of the slice sampler in the group moves has a unit too
  if (length(state$moves) > 0 && it %% max(10, n_burn %/% 10) == 0) {
    state$moves <- lapply(state$moves, \(m) {
      if (!isTRUE(m$quadratic)) m$size <- move_size(cm, plan, m, state$values)
      m
    })
  }
  state
}

# Tune the step size every 50 sweeps. Turn the acceptance rate into "how many standard deviations the step is" and
# then into the step for 0.44, so one or two rounds are enough even when it is many times off.
# When already close, go only half the way (the acceptance rate itself has sampling error). Elements with fewer than 20
# proposals keep accumulating first (after the Newton proposals start, the random walk takes only one fifth)
adapt_steps <- function(state) {
  for (v in names(state$step)) {
    ready <- state$batch_tries[[v]] >= 20
    state$step[[v]][ready] <- tuned_step(state$step[[v]][ready], state$batch_accepted[[v]][ready], state$batch_tries[[v]][ready])
    state$batch_accepted[[v]][ready] <- 0
    state$batch_tries[[v]][ready] <- 0
  }
  state
}

tuned_step <- function(step, accepted, tries) {
  rate <- (accepted + 0.5) / (tries + 1)
  step * (rw_best / rw_scale(rate))^ifelse(abs(rate - 0.44) < 0.25, 0.5, 1)
}

# End of the burn-in: count the acceptance rates anew from here
steps_freeze <- function(state) {
  state$batch_accepted <- lapply(state$batch_accepted, \(x) x * 0)
  state$batch_tries <- lapply(state$batch_tries, \(x) x * 0)
  state
}

# ---- Starting values --------------------------------------------------------------------

# Each unit climbs by itself: try one step on each side, double the step when it gets better and halve it when it does
# not. f returns the value of each unit
climb <- function(f, u, step, unit, pos, n_try = 60) {
  for (p in unique(pos)) {
    on <- pos == p
    h <- step
    best <- f(u)
    for (k in seq_len(n_try)) {
      todo <- on & h > 0.05 * step
      if (!any(todo)) break
      up <- f(u + h * todo)
      down <- f(u - h * todo)
      up[is.na(up)] <- -Inf
      down[is.na(down)] <- -Inf
      side <- ifelse(up >= down, 1, -1)
      better <- pmax(up, down) > best
      go <- todo & better[unit]
      u[go] <- (u + side[unit] * h)[go]
      best <- ifelse(better, pmax(up, down), best)
      h <- ifelse(better[unit], 2 * h, h / 2)
    }
  }
  u
}

# The centre of flat() is 0 and that of half_flat() is 1, whatever the units of the data. So the variables with such a
# prior (except those in given) first climb to a high place of the conditional density, and the draws start only after
# two rounds.
# Latent variables whose prior size is decided by them (theta ~ normal(mu, sd)) look only at the likelihood; otherwise the
# starting value of sd would decide theta, and theta would in turn decide sd. Models without such priors are not affected
flat_start <- function(cm, plan, given = character()) {
  dist <- vapply(plan, \(b) if (is.null(b$prior_decl)) "" else cm$ir$decls[[b$prior_decl]]$dist, character(1))
  flat <- setdiff(names(plan)[dist %in% c("dflat", "dhalfflat")], given)
  if (length(flat) == 0 || !is.null(cm$cml)) return(cm$values)
  usable <- \(b) b$update %in% c("mh", "normal", "coef", "curve") && length(b$children) > 0 && length(b$mvn_children) == 0
  reads <- \(b) unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[b$prior_decl]]), all.vars))
  latent <- Filter(\(b) usable(b) && is_linear(b) && !b$var %in% c(flat, given, names(cm$ordered)) && any(reads(b) %in% flat), plan)
  flat <- Filter(usable, plan[flat])
  observed <- \(b) any(vapply(b$children, \(ch) !ch$target %in% cm$est_vars, logical(1)))
  scales <- Filter(Negate(is_linear), flat)
  first <- vapply(scales, observed, logical(1))
  values <- enforce_fixed(cm, cm$values)
  settle <- function(b, target = block_target) {
    unit <- b$unit %||% seq_len(b$n_elem)
    pos <- b$pos %||% rep(1L, b$n_elem)
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    set <- function(u) {
      x <- as.vector(values[[b$var]])
      x[free] <- from_free(u, b$support)[free]
      replace(values, b$var, list(replace(values[[b$var]], seq_along(x), x)))
    }
    f <- \(u) suppressWarnings(target(cm, b, set(u))) + (if (is_linear(b)) 0 else sum_by(log_jacobian(u, b$support), unit, max(unit)))
    u0 <- to_free(as.vector(values[[b$var]]), b$support)
    size <- if (is_linear(b)) elem_size(cm, b, values, target = target) else rep(1, b$n_elem)
    size[!is.finite(size)] <- 0
    u <- climb(f, u0, size, unit, pos)
    new <- set(u)
    # In directions without a highest point (an item that everyone answers correctly, a variance that goes to 0) the
    # curvature is near 0: stay in the original place
    end <- if (is_linear(b)) elem_size(cm, b, new, pmax(size, abs(u - u0) / 10), target = target) else ifelse(abs(u) < 100, 0, Inf)
    ok <- is.finite(u) & is.finite(end) & abs(u - u0) > end
    set(ifelse(ok, u, u0))
  }
  for (round in 1:2) {
    for (b in scales[first]) values <- settle(b)
    for (b in latent) values <- settle(b, block_likelihood)
    for (b in Filter(is_linear, flat)) values <- settle(b)
    for (b in scales) values <- settle(b)
  }
  values <- enforce_fixed(cm, values)
  if (isTRUE(is.finite(suppressWarnings(full_logjoint(cm, values))))) values else cm$values
}

# How large the perturbation of the random starts is: 4 conditional standard deviations, at most the standard
# deviation of the prior. 0.5 when it cannot be computed. Only for variables without a range
start_spread <- function(cm, plan, values) {
  linear <- Filter(\(b) b$update %in% c("mh", "normal", "lasso", "coef", "curve") && is_linear(b), plan)
  lapply(linear, \(b) {
    s <- 4 * tryCatch(elem_size(cm, b, values), error = function(e) rep(NA_real_, b$n_elem))
    if (cm$ir$decls[[b$prior_decl]]$dist == "dnorm") {
      prior <- rep(Inf, b$n_elem)
      prior[cm$elem_of_row[[b$prior_decl]]] <- decl_args(cm, b$prior_decl, values)$sd
      s <- pmin(s, prior, na.rm = TRUE)
    }
    ifelse(is.finite(s), s, 0.5)
  })
}

# ---- Checks after the burn-in --------------------------------------------------------------

# After the burn-in the random walk has an acceptance rate of 0.05 or below or 0.9 or above, and there is no Newton
# proposal with an acceptance rate of 0.1 or above:
# the step size is not tuned, or the chain is still at its start. Returns the acceptance rates, named by element
slow_steps <- function(cm, state, min_tries = 100) {
  joint <- lapply(state$step, \(x) numeric(length(x)))
  for (g in Filter(\(g) !is.null(g$L) && isTRUE(g$tries > 0), state$groups)) {
    for (i in seq_along(g$vars)) {
      r <- g$tab$var == i
      joint[[g$vars[i]]][g$tab$elem[r]] <- (g$acc / g$tries)[g$tab$unit[r]]
    }
  }
  unlist(lapply(unname(names(state$step)), \(v) {
    tries <- state$batch_tries[[v]]
    rate <- state$batch_accepted[[v]] / pmax(tries, 1)
    bad <- tries >= min_tries & (rate < 0.05 | rate > 0.9) & joint[[v]] < 0.1
    stats::setNames(rate[bad], elem_names(v, length(rate), cm)[bad])
  }))
}

# moving: the draws still move in one direction, and the last quarter is more than 5 standard deviations (those of the
# last quarter) away from the first quarter.
# stuck, few: with 1000 draws or more, an effective sample size below 10, below 40. The effective sample size is
# computed only for those whose means in the four segments differ a lot
drifting_draws <- function(cm, state, draws) {
  n <- nrow(draws)
  names <- unlist(lapply(names(state$step), \(v) elem_names(v, length(state$step[[v]]), cm)))
  x <- draws[, intersect(colnames(draws), names), drop = FALSE]
  if (n < 200 || ncol(x) == 0) return(list())
  part <- lapply(1:4, \(k) x[(1 + (k - 1) * (n %/% 4)):(k * (n %/% 4)), , drop = FALSE])
  m <- matrix(vapply(part, colMeans, numeric(ncol(x))), ncol(x))
  s <- sqrt(colMeans(sweep(part[[4]], 2, m[, 4])^2))
  d <- m[, -1, drop = FALSE] - m[, -4, drop = FALSE]
  moving <- abs(rowSums(sign(d))) == 3 & abs(m[, 4] - m[, 1]) > 5 * s
  inside <- rowMeans(matrix(vapply(1:4, \(k) colMeans(sweep(part[[k]], 2, m[, k])^2), numeric(ncol(x))), ncol(x)))
  slow <- if (n < 1000) integer() else which(!moving & rowMeans((m - rowMeans(m))^2) > inside / 100)
  ess <- vapply(slow, \(j) chain_ess(x[, j]), numeric(1))
  list(moving = colnames(x)[moving], stuck = colnames(x)[slow[ess < 10]], few = colnames(x)[slow[ess >= 10 & ess < 40]])
}

some_names <- function(x) paste(c(sprintf("`%s`", utils::head(x, 5)), if (length(x) > 5) sprintf("%d more", length(x) - 5L)), collapse = ", ")

# One warning for all chains together
warn_slow <- function(fits) {
  rate <- unlist(lapply(fits, `[[`, "slow"))
  if (length(rate) > 0) {
    warning(sprintf(paste0("jaba: the Metropolis steps of %s are not tuned: the acceptance rate is %s after the burn-in (it should be near 0.44). ",
      "The draws may be far from the posterior. Use a larger `n_burn`, or give starting values in `init`"), some_names(unique(names(rate))),
      paste(unique(sprintf("%.2f", range(rate))), collapse = " to ")), call. = FALSE)
  }
  moving <- unique(unlist(lapply(fits, `[[`, "moving")))
  if (length(moving) > 0) {
    warning(sprintf(paste0("jaba: the draws of %s still move in one direction after the burn-in. ",
      "The chain has not reached the posterior. Use a larger `n_burn`, or give starting values in `init`"), some_names(moving)), call. = FALSE)
  }
  stuck <- setdiff(unlist(lapply(fits, `[[`, "stuck")), moving)
  if (length(stuck) > 0) {
    warning(sprintf(paste0("jaba: the draws of %s hardly move: the effective sample size is below 10. Do not use these draws. ",
      "Center the covariates, use a narrower prior, or run more iterations"), some_names(stuck)), call. = FALSE)
  }
  few <- setdiff(unlist(lapply(fits, `[[`, "few")), c(moving, stuck))
  if (length(few) > 0) {
    warning(sprintf(paste0("jaba: %s moves slowly: the effective sample size is below 40 in a chain, so its mean and standard deviation are rough. ",
      "Run more iterations"), some_names(few)), call. = FALSE)
  }
  lapply(fits, \(f) {
    f$slow <- f$moving <- f$stuck <- f$few <- NULL
    f
  })
}
