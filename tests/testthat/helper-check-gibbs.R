# Checks of every Gibbs step: conditional distributions against the full log joint density (cond_check_conditionals(),
# cond_check_mixing()), and the Geweke check

#' Constant-difference check of the exact blocks
#'
#' `"beta"` and `"dirichlet"` blocks are checked against the prior plus the
#' children's log likelihoods in the same way. A `"discrete"` block's planned
#' log conditional is compared, level by level, with the full joint log density
#' of the model. A `"lasso"` block is checked given a random mixing variance
#' `tau2`: its normal conditional against the augmented target with the
#' Laplace prior replaced by `N(mu, tau2)`.
#'
#' A `"gamma"` block is checked the same way: its planned gamma log density
#' minus the log full conditional computed from the declarations (prior plus
#' every child's normal log density) must be constant.
#'
#' A `"curve"` block is checked at random values of the SD and the vector
#' together: the planned log density of the SD (vector integrated out) plus the
#' normal log density of the vector, against the full joint log density.
#'
#' For each `"normal"` block, draws the augmentation variables at the current
#' values, then evaluates at random points both the planned normal density
#' `log q(x)` and the augmented log full conditional computed directly from
#' the declarations (prior plus `kappa * eta - omega * eta^2 / 2` for logit,
#' `-(z - eta)^2 / 2` for probit, the normal log density for normal children).
#' Their difference must be the same at every point. The returned spread is
#' the largest range of that difference over the elements.
#'
#' Steps for several blocks are checked in the same way: an item step, whose
#' target has the augmentation variables integrated out, against the change of the
#' full log density, and a joint or marginalized draw, `log q(x) + log q(z | x)`,
#' against the augmented log density. For a block with a `cut` in [cond_plan()]
#' the density is the one without the declaration that is cut.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param values Values to check at (default: the starting values with every
#'   continuous variable perturbed, so that no child is degenerate).
#' @param n_points Number of random points.
#' @return A named vector of spreads, one per block and one per step for several blocks (about 1e-12 when correct).
#' @noRd
cond_check_conditionals <- function(cm, plan = cond_plan(cm), values = NULL, n_points = 6) {
  # By default the check is at perturbed values that respect the order and the fixed elements, directly against the
  # (augmented) log joint density of the full model, without reusing b$children
  values <- values %||% sorted_jitter(cm)
  plan <- gibbs_plan(plan, "newton")
  aug <- augment(cm, plan, values)
  aug_decls <- augmented_decls(plan)
  checked <- Filter(\(b) b$update %in% c("normal", "gamma", "invgamma", "beta", "dirichlet", "mvnormal",
    "invwishart", "wishart", "discrete_joint", "discrete", "lasso", "mh", "cml", "coef", "scale", "curve"), plan)
  one <- function(b) {
    if (b$update == "coef") return(coef_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "scale") return(scale_spread(cm, b, values, n_points))
    if (b$update == "cml") return(cml_spread(cm, b, values, n_points))
    if (b$update == "curve") return(curve_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "discrete") return(discrete_spread(cm, b, values))
    if (b$update == "lasso") return(lasso_spread(cm, b, plan, values, aug, aug_decls, n_points))
    if (b$update == "discrete_joint") return(discrete_joint_spread(cm, b, values))
    if (b$update == "dirichlet") return(dirichlet_spread(cm, b, values, n_points))
    if (b$update == "mvnormal" && !isFALSE(b$conjugate)) return(mvn_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "normal" && length(b$mvn_children) > 0) return(joint_normal_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update %in% c("invwishart", "wishart")) return(mat_spread(cm, b, values, n_points))
    if (b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))) return(mh_spread(cm, b, values, n_points))
    if (b$update == "beta") {
      part <- beta_conditional(cm, b, values)
      log_q <- \(x) stats::dbeta(x, part$a, part$b, log = TRUE)
      use_aug <- FALSE
    } else if (b$update == "normal") {
      part <- normal_conditional(cm, b, values, aug)
      log_q <- \(x) stats::dnorm(x, part$num / part$prec, 1 / sqrt(part$prec), log = TRUE)
      use_aug <- TRUE
    } else {
      part <- gamma_conditional(cm, b, values)
      log_q <- \(x) gamma_logq(b, part, x)
      use_aug <- FALSE
    }
    joint_fn <- if (use_aug) \(v) full_augmented_logjoint(cm, v, aug, aug_decls, b$cut) else \(v) full_logjoint(cm, v, b$cut)
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    if (!any(free)) return(0)
    x0 <- values[[b$var]]
    q0 <- log_q(x0)
    l0 <- joint_fn(values)
    max(vapply(seq_len(n_points), \(i) {
      on <- free & (if (sum(free) == 1) TRUE else stats::runif(b$n_elem) < 0.5)
      if (!any(on)) on[which(free)[1]] <- TRUE
      x <- x0
      x[on] <- random_point_block(cm, b, values)[on]
      values_x <- values
      values_x[[b$var]][] <- x
      qx <- log_q(x)
      lx <- joint_fn(values_x)
      max(abs(sum((qx - q0)[on]) - (lx - l0)), abs((qx - q0)[!on]), 0)
    }, numeric(1)))
  }
  # For blocks with an exact draw, the target of the random walk (mh = "rw") is checked too
  out <- vapply(checked, \(b) max(one(b), if (!is.null(b$exact)) mh_spread(cm, b, values, n_points)), numeric(1))
  for (g in plan_groups(plan)) {
    out[[g$name]] <- if (g$kind == "item") item_spread(cm, plan, g, values, n_points) else
      group_draw_spread(cm, plan, g, values, aug, aug_decls, n_points)
  }
  out
}

# Dirichlet: the Dirichlet log density of the plan minus the log joint density of the full model is constant
dirichlet_spread <- function(cm, b, values, n_points) {
  a <- dirichlet_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(i) {
    x <- values[[b$var]]
    for (el in simplex_rows(b)) {
      g <- stats::rgamma(length(el), 1)
      x[el] <- g / sum(g)
    }
    values[[b$var]][] <- x
    el <- unlist(simplex_rows(b))
    log_q <- sum(ifelse(a[el] == 1, 0, (a[el] - 1) * log(x[el])))
    log_q - full_logjoint(cm, values)
  }, numeric(1))
  diff(range(diffs))
}

# Joint normal block: the joint normal of the plan minus the augmented log joint density of the full model is constant
joint_normal_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- normal_conditional(cm, b, values, aug)
  mean <- solve(part$Q, part$num)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- as.vector(values[[b$var]])
    x[free] <- (mean + stats::rnorm(b$n_elem))[free]
    values[[b$var]][] <- x
    r <- x - mean
    log_q <- -0.5 * sum(r * (part$Q %*% r))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# Joint discrete block: a few persons each go through all profiles; the conditional log density of the plan minus the log
# joint density of the whole model must be the same for every profile
discrete_joint_spread <- function(cm, b, values, n_check = 3) {
  lt <- joint_discrete_logtarget(cm, b, values)
  units <- unique(round(seq(1, b$n_units, length.out = min(n_check, b$n_units))))
  max(vapply(units, \(i) {
    d <- vapply(seq_len(nrow(b$profiles)), \(p) {
      v <- values
      v[[b$var]][b$unit_elems[i, ]] <- b$profiles[p, ]
      lt[i, p] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# Multivariate normal block: the sum of the plan's densities over all units minus the augmented log joint density of the
# full model is constant
mvn_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- mvn_conditional(cm, b, values, aug)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- matrix(stats::rnorm(b$n_units * b$dim), b$n_units)
    values[[b$var]][as.vector(b$unit_elems)] <- as.vector(x)
    values <- enforce_fixed(cm, values)
    x[] <- values[[b$var]][as.vector(b$unit_elems)]
    log_q <- sum(vapply(seq_len(b$n_units), \(i) {
      Q <- part$Q[, , i]
      r <- x[i, ] - solve(Q, part$num[i, ])
      as.numeric(0.5 * determinant(Q)$modulus - 0.5 * crossprod(r, Q %*% r))
    }, numeric(1)))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# Covariance (precision) matrix block: the (inverse) Wishart of the plan minus the log joint density of the full model is
# constant
mat_spread <- function(cm, b, values, n_points) {
  part <- mat_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- stats::rWishart(1, b$dim + 3, diag(b$dim))[, , 1] / (b$dim + 3)
    values[[b$var]][] <- x
    # Rows of which only a part is free: they are conjugate only after the other elements are filled in, so the comparison is
    # with the joint density after filling in
    more <- vapply(names(part$fill), \(k) {
      r <- part$fill[[k]]
      P <- if (b$update == "invwishart") solve(x) else x
      nrow(r) / 2 * as.numeric(determinant(P)$modulus) - 0.5 * sum((r %*% P) * r) - sum(decl_loglik(cm, as.integer(k), values))
    }, numeric(1))
    mat_logq(b, part, x) - full_logjoint(cm, values) - sum(more)
  }, numeric(1))
  diff(range(diffs))
}

# MH and unit blocks (with non-conjugate mvnormal and ordered): when some units move, the difference in the block target
# equals the difference in the joint density of the full model, and it is 0 for the units that did not move
mh_spread <- function(cm, b, values, n_points) {
  eval_b <- \(v) block_target(cm, b, v)
  f0 <- eval_b(values)
  l0 <- full_logjoint(cm, values, b$cut)
  n_u <- b$n_unit %||% b$n_elem
  unit <- b$unit %||% seq_len(b$n_elem)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  max(vapply(seq_len(n_points), \(i) {
    on_u <- if (n_u == 1) TRUE else stats::runif(n_u) < 0.5
    if (!any(on_u)) on_u[1] <- TRUE
    cand <- random_point_block(cm, b, values, sd = 0.05)
    vx <- values
    sel <- free & on_u[unit]
    vx[[b$var]][sel] <- cand[sel]
    if (!is.null(cm$ordered[[b$var]]) && is.null(cm$fixed[[b$var]])) {
      vx[[b$var]][] <- sort_along(vx[[b$var]], cm$ordered[[b$var]]$axis)
      vx[[b$var]][!sel] <- values[[b$var]][!sel]
    }
    f1 <- eval_b(vx)
    l1 <- full_logjoint(cm, vx, b$cut)
    if (!is.finite(l0) || !is.finite(l1)) return(if (identical(is.finite(sum(f1)), is.finite(l1))) 0 else Inf)
    max(abs(sum(f1 - f0) - (l1 - l0)), abs((f1 - f0)[!on_u]), 0)
  }, numeric(1)))
}

# CML: the conditional likelihood against the likelihood ratio of the original model. Given any ability,
# log p(responses | theta) - log p(total score | theta) equals the conditional likelihood. The probability of the total
# score is built up item by item from the category probabilities of each row (without delta and the elementary symmetric
# functions). Returns the range of the difference between the two
cml_spread <- function(cm, b, values, n_points) {
  cml <- cm$cml
  k <- cml$decl
  d <- cm$ir$decls[[k]]
  base <- if (d$dist == "dpcm") 1 else 0
  probe <- values
  probe[[cml$latent]][] <- seq_along(probe[[cml$latent]])
  zero <- values
  zero[[cml$latent]][] <- 0
  person <- as.integer(round(eval_decl(cm, k, cml$pred, probe) - eval_decl(cm, k, cml$pred, zero)))
  nth <- stats::ave(person, person, FUN = seq_along)
  score <- decl_target(cm, k, values) - base
  N <- length(values[[cml$latent]])
  total <- sum_by(score, person, N)
  ref <- function(v) {
    v[[cml$latent]][] <- stats::rnorm(N)
    lp <- vapply(0:cml$L, \(s) {
      vs <- v
      vs[[d$target]][] <- s + base
      decl_loglik(cm, k, vs)
    }, numeric(d$n_rows))
    lp <- matrix(lp, d$n_rows)
    P <- matrix(0, N, cml$L * max(nth) + 1)
    P[, 1] <- 1
    for (j in seq_len(max(nth))) {
      rows <- which(nth == j)
      p <- person[rows]
      new <- 0 * P[p, , drop = FALSE]
      for (s in 0:cml$L) {
        to <- seq_len(ncol(P) - s)
        new[, to + s] <- new[, to + s] + P[p, to, drop = FALSE] * exp(lp[rows, s + 1])
      }
      P[p, ] <- new
    }
    out <- sum(lp[cbind(seq_along(score), score + 1)]) - sum(log(P[cbind(seq_len(N), total + 1)]))
    for (kk in cml$other_decls) out <- out + sum(decl_loglik(cm, kk, v))
    out
  }
  diffs <- vapply(seq_len(n_points + 1), \(i) {
    v <- values
    if (i > 1) for (w in b$vars) {
      e <- which(b$free[[w]])
      v[[w]][e] <- from_free(to_free(values[[w]][e], sup_at(b$support[[w]], e)) + stats::rnorm(length(e), 0, 0.5), sup_at(b$support[[w]], e))
    }
    cml_logpost(cm, v) - ref(v)
  }, numeric(1))
  if (!all(is.finite(diffs))) return(Inf)
  diff(range(diffs))
}

random_point_block <- function(cm, b, values, sd = 0.7) {
  x <- values[[b$var]]
  k <- b$prior_decl
  lo <- rep_len(sup_side(b$support, 1), length(x))
  hi <- rep_len(sup_side(b$support, 2), length(x))
  if (!is.null(k) && isTRUE(cm$ir$decls[[k]]$truncated)) {
    bd <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lo[e] <- pmax(lo[e], bd$lower)
    hi[e] <- pmin(hi[e], bd$upper)
  }
  # Elements fixed by fix() stay at their value
  free <- rep_len(b$free %||% TRUE, length(x))
  vapply(seq_along(x), \(j) if (free[j]) random_point(x[j], c(lo[j], hi[j]), sd = sd) else as.numeric(x[j]), numeric(1))
}

random_point <- function(x, s, sd = 0.7) {
  if (is.finite(s[1]) && is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  if (is.finite(s[1]) || is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  x + stats::rnorm(length(x), 0, sd)
}

# Augmented log joint density of the full model: goes through all stochastic declarations of the model (without
# b$children) and only replaces the augmented declarations by their augmented log-likelihood
# cut: declarations removed by cond_plan(cut = )
full_augmented_logjoint <- function(cm, values, aug, aug_decls, cut = NULL) {
  stoch <- setdiff(which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))), cut)
  out <- order_total_penalty(cm, values)
  for (k in stoch) {
    if (!k %in% aug_decls) {
      out <- out + sum(decl_loglik(cm, k, values))
      next
    }
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    y <- decl_target(cm, k, values)
    a <- aug[[as.character(k)]]
    term <- switch(fam$type,
      logit = {
        size <- eval_decl(cm, k, fam$size, values)
        (y - size / 2) * eta - a * eta^2 / 2
      },
      probit = -(a - eta)^2 / 2,
      ald = {
        t <- ald_terms(cm, k, values)
        stats::dnorm(y, eta + t$shift * a, sqrt(t$k2 * t$sigma * a), log = TRUE)
      }
    )
    out <- out + sum(term)
  }
  out
}

#' Geweke test of the planned sampler
#'
#' Compares the prior (forward draws) with the marginal of the
#' successive-conditional chain that alternates one [gibbs_sweep()] with a new
#' data set drawn given the parameters (Geweke, 2004). A correct sampler gives
#' the prior, so the z statistics are standard normal. Moments tested: the mean
#' and the mean square of every element (for blocks of up to `max_elem`
#' elements) or of the block average (larger blocks). An element whose prior has
#' very heavy tails (a half-t variance) has no useful mean square; the moments
#' are then those of its log, or of its inverse hyperbolic sine when it can be
#' negative.
#'
#' The test passes when every p-value, after Holm's correction, is above 0.01.
#' The chain is cut into `n_starts` parts, and each part starts from a new draw from
#' the prior. The parts are then independent, and the standard error comes from the
#' spread of their means. With few parts and a chain that moves slowly these means are skewed, and
#' a correct sampler can fail; more parts help.
#'
#' A slow chain can still miss a wrong step, because it stays close to its correct starts.
#' When `ess` (the effective sample size of the chain) is below 400, use a larger
#' `n_iter` or narrower priors. A half-t prior on a variance makes the chain
#' stay near 0 for long periods, and then a correct sampler still fails a little too often
#' (3 of 80 tests in a simulation). Test the model with an inverse gamma prior, such
#' as `inv_gamma(3, 1)`, on the variances.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param n_iter Length of the successive-conditional chain, all parts together.
#' @param n_starts Number of parts, each with its own start from the prior; `n_iter` must be at least 10 times as large.
#' @param n_forward Number of forward draws.
#' @param n_warmup Sweeps used to tune the MH steps before the chain starts.
#' @param max_elem Blocks larger than this are tested through their average.
#' @param mh,moves As in [cond_gibbs()].
#' @param simulate_from Another model from [cond_model()] with the same variables.
#'   The prior draws and the data then come from it, and the sampler is still that of
#'   `cm`. When the two models differ (another prior, another link) the test must
#'   fail: a check of the check.
#' @return A check (see [jaba-tables]) with one row per moment: `check`,
#'   `forward`, `chain`, `ess`, `z`, `p.value`, `p.holm` and `passed`.
#'   `attr(x, "passed")` is `TRUE` when all passed.
#' @noRd
cond_geweke <- function(cm, plan = cond_plan(cm), n_iter = 20000, n_forward = 20000,
                        n_warmup = 1000, max_elem = 10, mh = c("newton", "rw"), moves = TRUE, simulate_from = NULL, n_starts = max(50, min(500, n_iter %/% 10))) {
  check_whole(n_starts, "n_starts", 5)
  if (!inherits(cm, "jaba_cond")) stop("jaba: cond_geweke() needs a model from cond_model(). It simulates from the declarations", call. = FALSE)
  if (length(attr(plan, "cut")) > 0) {
    stop("jaba: cond_geweke() needs draws from one joint distribution; a plan with `cut` has none. Check the plan without `cut`", call. = FALSE)
  }
  mh <- match.arg(mh)
  plan <- gibbs_plan(plan, mh)
  own <- curve_own(plan)
  est_vars <- setdiff(cm$est_vars, cm$cml$excluded)
  simulate <- geweke_simulator(cm, simulate_from)
  g <- function(values) {
    unlist(lapply(est_vars, \(v) if (length(values[[v]]) > max_elem) mean(values[[v]]) else as.vector(values[[v]])), use.names = FALSE)
  }
  labels <- unlist(lapply(est_vars, \(v) {
    n <- length(cm$values[[v]])
    if (n > max_elem) sprintf("mean(%s)", v) else elem_names(v, n, cm)
  }))
  forward <- matrix(t(replicate(n_forward, g(simulate(cm$values, "all")))), n_forward)
  if (n_iter < 10 * n_starts) stop(sprintf("jaba: `n_iter` must be at least 10 times `n_starts` (%d)", as.integer(n_starts)), call. = FALSE)
  state <- gibbs_state(cm, own, simulate(cm$values, "all"))
  state$steps <- gibbs_steps(cm, plan)
  state$rescale <- keep_seed(rescale_pairs(cm, own))
  if (moves) state <- add_moves(cm, plan, state)
  if (mh == "newton" && n_warmup >= 200) state$groups <- mh_groups(cm, own)
  for (it in seq_len(n_warmup)) {
    state$it <- it
    state <- gibbs_sweep(cm, plan, state)
    state <- link_learn(cm, newton_learn(cm, state, it, n_warmup), it, n_warmup)
    state$values <- simulate(state$values, "data")
    state <- rescale_learn(cm, plan, steps_learn(cm, plan, state, it, n_warmup), it, n_warmup)
    if (it %% 50 == 0) state <- adapt_steps(state)
  }
  chain <- matrix(NA_real_, n_iter, ncol(forward))
  part <- ceiling(seq_len(n_iter) * n_starts / n_iter)
  for (it in seq_len(n_iter)) {
    state$it <- it
    if (it == 1 || part[it] != part[it - 1]) state$values <- simulate(cm$values, "all")
    state <- gibbs_sweep(cm, plan, state)
    state$values <- simulate(state$values, "data")
    chain[it, ] <- g(state$values)
  }
  geweke_table(forward, chain, labels, part)
}

# Draws from the prior and of the data. When from is another model, only the variables that have a distribution are taken;
# the others (data, constants) stay those of cm
geweke_simulator <- function(cm, from) {
  if (is.null(from)) return(\(values, what) simulate_values(cm, values, if (what == "data") cm$est_vars))
  if (!inherits(from, "jaba_cond")) stop("jaba: `simulate_from` must come from cond_model()", call. = FALSE)
  shared <- c(cm$est_vars, observed_targets(cm))
  bad <- Filter(\(v) length(from$values[[v]]) != length(cm$values[[v]]), shared)
  if (length(bad) > 0 || !setequal(cm$est_vars, from$est_vars)) {
    stop(sprintf("jaba: the model in `simulate_from` must have the same variables with the same lengths as `cm`%s",
      if (length(bad) > 0) sprintf(" (look at `%s`)", bad[1]) else ""), call. = FALSE)
  }
  \(values, what) {
    v <- from$values
    v[shared] <- values[shared]
    values[shared] <- simulate_values(from, v, if (what == "data") from$est_vars)[shared]
    values
  }
}

geweke_table <- function(forward, chain, labels, part) {
  rows <- lapply(seq_along(labels), \(j) {
    f <- forward[, j]
    x <- chain[, j]
    if (stats::var(f) == 0 && stats::var(x) == 0) return(NULL)
    label <- labels[j]
    # Tails too heavy: the variance of the mean and of the square has no meaning, so change the scale
    if (mean((f - mean(f))^4) > 30 * stats::var(f)^2) {
      up <- all(f > 0) && all(x > 0)
      f <- if (up) log(f) else asinh(f)
      x <- if (up) log(x) else asinh(x)
      label <- sprintf(if (up) "log %s" else "asinh %s", label)
    }
    one <- function(f, x, label) {
      # Each segment starts from a new draw from the prior, so the segments are independent: the variation of the segment means
      # is the standard error, with the degrees of freedom of Welch. z is the standard normal quantile with the same p value
      m <- tapply(x, part, mean)
      v <- c(stats::var(f) / length(f), stats::var(m) / length(m))
      t <- (mean(m) - mean(f)) / sqrt(sum(v))
      z <- -sign(t) * stats::qnorm(stats::pt(-abs(t), sum(v)^2 / (v[2]^2 / (length(m) - 1)), log.p = TRUE), log.p = TRUE)
      data.frame(check = label, forward = mean(f), chain = mean(m), ess = sum(tapply(x, part, chain_ess)), z = z)
    }
    # The square of a 0/1 variable is the variable itself
    rbind(one(f, x, sprintf("E[%s]", label)), if (!all(f %in% 0:1)) one(f^2, x^2, sprintf("E[(%s)^2]", label)))
  })
  out <- do.call(rbind, rows)
  out$p.value <- 2 * stats::pnorm(-abs(out$z))
  out$p.holm <- stats::p.adjust(out$p.value, "holm")
  out$passed <- out$p.holm > 0.01
  low <- which(out$ess < 400)
  as_cond_check(out, title = sprintf("Geweke test: %d sweeps from %d starts", length(part), max(part)), note = if (length(low) > 0) {
    sprintf("The smallest effective sample size is %.0f (%s). Below 400 a wrong step can stay unnoticed; use a larger `n_iter` or narrower priors.",
      min(out$ess), out$check[which.min(out$ess)])
  })
}

discrete_spread <- function(cm, b, values, n_check = 3) {
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  max(vapply(utils::head(sample.int(b$n_elem), n_check), \(j) {
    d <- vapply(seq_along(b$levels), \(l) {
      v <- values
      v[[b$var]][j] <- b$levels[l]
      lt[j, l] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# lasso: given tau2 (random), the conditional normal against "the augmented joint density of the full model with the
# Laplace prior replaced by N(mu, tau2)"
lasso_spread <- function(cm, b, plan, values, aug, aug_decls, n_points) {
  la <- laplace_args(cm, b, values)
  tau2 <- stats::runif(b$n_elem, 0.05, 2)
  part <- normal_conditional(cm, b, values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  mean <- (part$num + la$mu / tau2) / prec
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  joint_lasso <- function(vx) {
    x <- vx[[b$var]]
    full_augmented_logjoint(cm, vx, aug, aug_decls, b$cut) - sum(decl_loglik(cm, b$prior_decl, vx)) +
      sum(stats::dnorm(x, la$mu, sqrt(tau2), log = TRUE))
  }
  x0 <- values[[b$var]]
  q0 <- stats::dnorm(x0, mean, 1 / sqrt(prec), log = TRUE)
  l0 <- joint_lasso(values)
  max(vapply(seq_len(n_points), \(i) {
    x <- x0
    x[free] <- random_point_block(cm, b, values)[free]
    vx <- values
    vx[[b$var]][] <- x
    qx <- stats::dnorm(x, mean, 1 / sqrt(prec), log = TRUE)
    max(abs(sum((qx - q0)[free]) - (joint_lasso(vx) - l0)), abs((qx - q0)[!free]), 0)
  }, numeric(1)))
}

check_whole <- function(x, name, least) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < least || x != round(x)) {
    stop(sprintf("jaba: `%s` must be one whole number, %d or more", name, as.integer(least)), call. = FALSE)
  }
  as.integer(x)
}

# Variables in the data that have a distribution (responses)
observed_targets <- function(cm) {
  target <- vapply(cm$ir$decls, \(d) if (d$type == "stoch") d$target else NA_character_, character(1))
  setdiff(unique(stats::na.omit(target)), cm$est_vars)
}

# Check: the (sd, w) log density of the plan minus the (augmented) log joint density of the whole model is constant. One
# standard deviation at a time, the others fixed
curve_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- curve_parts(cm, b, values, aug)
  prior <- curve_prior(cm, b, values)
  w0 <- as.numeric(values[[b$var]])
  spread <- function(log_q) {
    d <- vapply(seq_len(n_points), \(p) {
      x <- log_q()
      x$log_q - full_augmented_logjoint(cm, x$values, aug, aug_decls)
    }, numeric(1))
    diff(range(d))
  }
  out <- vapply(b$curve$joint, \(j) {
    p <- curve_group(cm, values, part, prior, j, w0)
    spread(\() {
      s <- stats::runif(1, 0.3, 1.5)
      q <- p$l + 1 / s^2
      z <- stats::rnorm(length(q))
      values[[j$var]][j$elem] <- s
      values[[b$var]][j$cols] <- prior$mean[j$cols] + drop(p$Q %*% (p$g / q + z / sqrt(q)))
      list(values = values, log_q = p$log_sd(s) + 0.5 * sum(log(q)) - 0.5 * sum(z^2))
    })
  }, numeric(1))
  i <- curve_rest(b)
  if (length(i) > 0) {
    p <- curve_rest_part(b, part, prior, i, w0)
    out <- c(out, spread(\() {
      z <- stats::rnorm(length(i))
      values[[b$var]][i] <- backsolve(p$R, forwardsolve(t(p$R), p$h) + z)
      list(values = values, log_q = -0.5 * sum(z^2))
    }))
  }
  max(out)
}

coef_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- coef_conditional(cm, b, values, aug)
  U <- part$unit_elems
  lim <- normal_limits(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- as.vector(random_point_block(cm, b, values))
    values[[b$var]][] <- x
    log_q <- sum(vapply(seq_len(nrow(U)), \(i) {
      xi <- x[U[i, ]]
      sum(xi * part$num[i, ]) - 0.5 * sum(xi * (matrix(part$Q[, , i], ncol(U)) %*% xi))
    }, numeric(1)))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# Given the auxiliary variable u: the half-t prior becomes IG(df / 2, df / u)
scale_spread <- function(cm, b, values, n_points) {
  sd <- isTRUE(b$sd)
  # u is drawn again at every call: the same seed gives the same u
  seed <- sample.int(1e6, 1)
  set.seed(seed)
  prior <- if (cm$ir$decls[[b$prior_decl]]$dist == "dinvgamma") prior_gamma_part(cm, b, values) else half_t_part(cm, b, values)
  set.seed(seed)
  part <- gamma_conditional(cm, b, values)
  log_ig <- \(s, shape, rate) sum(-(shape + 1) * log(s) - rate / s)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- as.vector(random_point_block(cm, b, values))
    values[[b$var]][] <- x
    s <- if (sd) x^2 else x
    joint <- full_logjoint(cm, values, b$cut) - sum(decl_loglik(cm, b$prior_decl, values)) +
      log_ig(s, prior$shape, prior$rate)
    log_ig(s, part$shape, part$rate) - joint
  }, numeric(1))
  diff(range(diffs))
}

# Log density of the conditional distribution (for cond_check_conditionals())
gamma_logq <- function(b, part, x) {
  if (b$update == "gamma") return(stats::dgamma(x, shape = part$shape, rate = part$rate, log = TRUE))
  stats::dgamma(1 / x, shape = part$shape, rate = part$rate, log = TRUE) - 2 * log(x)
}

# Against the log joint density of the whole model: when only some items move, the change in the target (minus the
# Jacobian) must equal the change in the joint density
item_spread <- function(cm, plan, g, values, n_points = 6) {
  target <- item_target(cm, plan, g, values)
  a <- as.vector(values[[g$vars[1]]])
  b <- as.vector(values[[g$vars[2]]])
  product <- g$form == "product"
  f_at <- function(a, b) target(cbind(a, if (product) a * b else b))$f + (if (product) log(abs(a)) else 0)
  f0 <- f_at(a, b)
  l0 <- full_logjoint(cm, values)
  max(vapply(seq_len(n_points), \(i) {
    on <- stats::runif(length(a)) < 0.5
    on[sample.int(length(a), 1)] <- TRUE
    new <- values
    for (v in g$vars) {
      on_v <- on & free_mask(cm, v, length(a))
      new[[v]][on_v] <- random_point_block(cm, plan[[v]], values)[on_v]
    }
    d <- f_at(as.vector(new[[g$vars[1]]]), as.vector(new[[g$vars[2]]])) - f0
    max(abs(sum(d) - (full_logjoint(cm, new) - l0)), abs(d[!on]), 0)
  }, numeric(1)))
}

# Unknowns whose values are categories (enumerated or nominal)
class_vars <- function(cm) {
  dist <- vapply(cm$ir$decls, \(d) if (identical(d$type, "stoch") && d$target %in% cm$est_vars) d$dist else "", "")
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  unique(target[is_cat_dist(dist) | dist %in% c("dbern", "dbin")])
}

# Against the augmented log joint density of the whole model: log p(x) + log p(z | x) minus it must be constant
group_draw_spread <- function(cm, plan, g, values, aug, aug_decls, n_points = 6) {
  s <- group_system(cm, plan, g, values, aug)
  z_free <- if (!is.null(g$out)) free_mask(cm, g$out, length(values[[g$out]]))
  part <- group_marginal(g, s, if (!is.null(g$out)) as.vector(values[[g$out]]), z_free)
  diffs <- vapply(seq_len(n_points), \(i) {
    for (v in c(g$vars, g$out)) values[[v]][] <- random_point_block(cm, plan[[v]], values)
    values <- enforce_fixed(cm, values)
    x <- group_get(g, values)
    log_q <- sum(x * part$num) - 0.5 * (if (is.matrix(part$prec)) sum(x * (part$prec %*% x)) else sum(part$prec * x^2))
    if (!is.null(g$out)) {
      z <- as.vector(values[[g$out]])
      m <- group_given(g, s, x) / s$qz
      log_q <- log_q - 0.5 * sum((s$qz * (z - m)^2)[z_free])
    }
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls)
  }, numeric(1))
  diff(range(diffs))
}

move_logtarget <- function(cm, plan, move, values, delta) move_target(cm, plan, move, values)(delta)

# Target of one group: when only some units move, the change in the sum equals the change in the full log joint density,
# and the units that did not move do not change
group_spread <- function(cm, g, values, n_points = 4) {
  u <- group_free(g, values)
  f0 <- group_logtarget(cm, g, values, u)
  jac <- \(u) sum(vapply(seq_along(g$vars), \(i) sum(log_jacobian(group_raw(g, u)[g$tab$var == i], g$blocks[[i]]$support)), numeric(1)))
  l0 <- full_logjoint(cm, values)
  max(vapply(seq_len(n_points), \(i) {
    on <- stats::runif(g$n_unit) < 0.5
    v <- u + on[g$tab$unit] * stats::rnorm(length(u), 0, 0.01)
    f1 <- group_logtarget(cm, g, values, v)
    l1 <- full_logjoint(cm, group_set(g, values, v))
    max(abs(sum(f1 - f0) - (l1 - l0 + jac(v) - jac(u))), abs((f1 - f0)[!on]), 0)
  }, numeric(1)))
}

# Group move: the target along the orbit minus the full log joint density (for a scaling, the Jacobian is subtracted
# first) is constant; the quadratic form and the Jacobian of the scaling are checked too
move_spread <- function(cm, plan, move, values, sizes = list(), n_points = 6) {
  # Unit of a shift (a scaling is a ratio and has no unit)
  step <- if (move$type == "scale") 1 else sizes[[move$t]] %||% 1
  d <- step * c(0, stats::rnorm(n_points, 0, 0.1))
  diffs <- vapply(d, \(x) move_logtarget(cm, plan, move, values, x) -
    (if (move$type == "scale") move$n_scaled * x else 0) - full_logjoint(cm, apply_move(move, values, x)), numeric(1))
  err <- diff(range(diffs))
  if (move$type == "scale") {
    # Check that n_scaled equals the rate of change of the log volume of the free elements
    moved <- c(move$t, names(move$coef))
    vol <- function(vals) {
      sum(vapply(moved, \(v) {
        fr <- rep_len(plan[[v]]$free %||% TRUE, plan[[v]]$n_elem)
        sum(log(abs(vals[[v]][fr])))
      }, numeric(1)))
    }
    err <- max(err, abs((vol(apply_move(move, values, 0.1)) - vol(values)) / 0.1 - move$n_scaled))
  }
  if (isTRUE(move$quadratic)) {
    f <- vapply(c(-1, 0, 1), \(x) move_logtarget(cm, plan, move, values, x * step), numeric(1))
    quad_err <- max(vapply(d / step, \(x) abs(move_logtarget(cm, plan, move, values, x * step) -
      (f[2] + (f[3] - f[1]) / 2 * x + (f[3] - 2 * f[2] + f[1]) / 2 * x^2)), numeric(1)))
    err <- max(err, quad_err)
  }
  err
}

#' Checks of the MH groups and group moves against the full joint density
#'
#' Engine B for the steps of [cond_gibbs()] that have no closed form. For each
#' group of MH blocks, the change of the group target must equal the
#' change of the full log joint density, and units that did not move must not
#' change. For each group move (`shift`, `scale`, `shear`), the target along the move must equal the full
#' log joint density up to a constant.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param values Values to check at (default: perturbed starting values).
#' @return A named vector of absolute errors (rounding error when correct).
#' @noRd
cond_check_mixing <- function(cm, plan = cond_plan(cm), values = NULL) {
  plan <- gibbs_plan(plan, "newton")
  groups <- mh_groups(cm, plan)
  sizes <- trial_sizes(cm, plan)
  if (is.null(values)) values <- sorted_jitter(cm, sizes)
  moves <- group_moves(cm, plan)
  out <- c(vapply(groups, \(g) group_spread(cm, g, values), numeric(1)),
    vapply(moves, \(m) move_spread(cm, plan, m, values, sizes), numeric(1)))
  names(out) <- c(names(groups), vapply(moves, \(m) sprintf("%s(%s)", m$type, paste(c(m$t, m$by, names(m$mask)), collapse = ", ")), character(1)))
  out
}

# For variables without a range: how large a perturbation must be to show a change in the log density without being so
# large that only rounding error is left: a power of 10, unchanged when 1 is suitable
trial_sizes <- function(cm, plan) {
  out <- list()
  for (b in plan) {
    x <- cm$values[[b$var]]
    if (!b$update %in% c("mh", "normal", "coef", "curve") || !all(is.infinite(b$support)) || length(b$children) == 0) next
    decls <- unique(vapply(b$children, `[[`, integer(1), "decl"))
    ll <- function(v) unlist(lapply(decls, \(k) decl_loglik(cm, k, v)))
    a <- ll(cm$values)
    ok <- is.finite(a)
    z <- 0.3 * cos(2.4 * seq_along(x) + 0.4)
    change <- function(size) {
      values <- cm$values
      values[[b$var]][] <- as.vector(x) + size * z
      max(abs(ll(values) - a)[ok], 0)
    }
    size <- 1
    d <- change(1)
    if (!any(ok) || !is.finite(d)) next
    low <- 1e-4 * (1 + max(abs(a[ok])))
    while (is.finite(d) && d < low && size < 1e20) d <- change(size <- size * 10)
    if (size == 1) while (is.finite(d) && d > 1e6 && size > 1e-20) d <- change(size <- size / 10)
    if (is.finite(d) && size != 1 && size < 1e20) out[[b$var]] <- size
  }
  out
}

# Starting values plus a perturbation, with the variables that have an order restriction sorted again. sizes: how many
# times larger the perturbation is made (trial_sizes())
sorted_jitter <- function(cm, sizes = list()) {
  values <- jitter_values(cm, cm$values)
  for (v in names(sizes)) values[[v]][] <- as.vector(cm$values[[v]]) + sizes[[v]] * as.vector(values[[v]] - cm$values[[v]])
  values <- enforce_fixed(cm, values)
  for (v in names(cm$ordered)) values[[v]][] <- sort_along(values[[v]], cm$ordered[[v]]$axis)
  values
}

mat_logq <- function(b, part, x) {
  if (b$update == "invwishart") dinvwish_log(x, part$df, part$scale) else dwish_log(x, part$df, part$scale)
}

# Result of the checks: one row per check. The columns are free; usual are check, worst, limit, passed, detail.
# attr(x, "passed") says whether all checks passed; by default it comes from the column passed
as_cond_check <- function(x, passed = NULL, title = NULL, note = NULL) {
  x <- as_cond_table(x, title, note)
  class(x) <- c("jaba_cond_check", class(x))
  attr(x, "passed") <- passed %||% check_passed(x)
  x
}

fill_values <- function(cm, values) {
  for (v in setdiff(names(cm$values), names(values))) values[[v]] <- cm$values[[v]]
  values
}

# Draws each declaration in order; the variables in keep are not drawn
simulate_values <- function(cm, values, keep = NULL) {
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || d$target %in% keep) next
    values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
    # ordered(): independent draws sorted along axis are exactly the prior restricted to the increasing set. fix(): fixed
    # elements get their value back
    if (d$target %in% names(cm$ordered)) values[[d$target]] <- sort_along(values[[d$target]], cm$ordered[[d$target]]$axis)
    if (d$target %in% names(cm$fixed)) values <- enforce_fixed(cm, values)
  }
  values
}
