# ECM: marginal maximum likelihood (or posterior mode) from the same plan as Gibbs --

# The integration variables are removed by Gauss-Hermite quadrature (Bock and Aitkin, 1981), and the other blocks get
# one CM step each in the order of the plan; without integration variables this is the joint mode of all blocks.
# prior = "ml" drops the priors of the blocks and keeps the truncation bounds. A normal block maximizes a quadratic
# lower bound:
# logit uses the Polya-Gamma expectation (MM step), probit the latent mean of Albert and Chib (EM step). No CM step
# lowers the expected objective, so the marginal objective does not decrease (generalized EM); a SQUAREM step is
# taken only if it is not worse than the two plain steps.
# cm_steps is 1 by default: one Newton step is enough to stay monotone, and every further step is another pass over
# the data without fewer iterations; for PCM, GPCM and GRM this is 5 to 14 times faster with the same solution.
# bounds is for elements whose ML solution runs to the boundary (GDINA keeps the probability within 1e-4 and 1 -
# 1e-4, which is +-9.21 as a logit). A vector with laplace() has at most 1000 elements, but it is slow long before
# that: a 2PL with 300 persons and 4 time points takes 110 seconds, Gibbs 11. Returns jaba_cond_ecm; the results of
# the checks stay in the fit, and ecm_report() gives the warnings
cond_ecm <- function(cm, plan = cond_plan(cm), prior = c("map", "ml"), n_nodes = NULL,
                     max_iter = 1000, tol = 1e-8, init = cm$values, accelerate = TRUE,
                     adaptive = NULL, max_phases = 6, bounds = NULL, newton = TRUE, cm_steps = 1,
                     collapse = TRUE, saddle = TRUE, analytic = TRUE, m_step = NULL) {
  check_engine(cm, "ecm")
  check_plan(plan, "cond_ecm()")
  prior <- match.arg(prior)
  say_held(cm)
  fit_from <- function(init, like = NULL) ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases,
    bounds, newton, cm_steps, collapse && length(m_step) == 0, analytic = analytic, like = like, m_step = m_step)
  check_m_step(cm, plan, m_step)
  fit <- fit_from(if (missing(init)) NULL else init)
  if (isTRUE(saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  ecm_report(fit)
  fit
}

# When init is NULL the starting values of cond_start() are used. The results of the checks stay in fit; the
# caller decides whether to warn (ecm_report())
ecm_fit <- function(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, bounds, newton,
                    cm_steps, collapse, analytic = TRUE, like = NULL,
                    signs = is.null(init), m_step = NULL) {
  force(signs)
  rivals <- NULL
  if (length(attr(plan, "cut")) > 0) {
    stop("jaba: a plan with `cut` has no objective function to maximize; use cond_gibbs(cm, plan)", call. = FALSE)
  }
  if (!is.null(cm$cml)) return(cml_mode(cm, plan, prior, fit_values(cm, init) %||% cm$values, max_iter))
  marked <- length(cm$latent$laplace) > 0
  if (marked) {
    laplace_options(cm, bounds)
    collapse <- FALSE
  }
  plan <- elem_boxes(cm, plan)
  own_start <- !is.null(init)
  # When starting values given by the user are outside bounds, stops and says so; the others (defaults of
  # the model, values computed from the data) are moved inside
  given <- c(names(cm$source$inits), if (own_start && !identical(init, cm$values)) names(init))
  if (!own_start && !is.null(bounds)) apply_bounds(plan, bounds, move_inside(cm, plan, bounds[setdiff(names(bounds), given)], cm$values))
  if (is.null(init)) {
    init <- cond_start(cm, plan, collapse)
  } else if (identical(init, cm$values)) {
    init <- enforce_fixed(cm, init)
  } else {
    init <- grid_init(cm, init)
  }
  # When continuing from where the last fit stopped, a standard deviation that stopped at 0 stays at 0 and need
  # not shrink again from a positive value
  if (marked && is.null(like)) init <- laplace_start(cm, plan, init)
  # ML: first converge on an equivalent model in which the location constraint is released, then go back to the
  # original model to finish (see location_relax())
  px <- if (prior == "ml" && is.null(bounds) && accelerate && !marked && length(m_step) == 0) location_relax(cm, plan)
  if (!is.null(px)) {
    first <- ecm_fit(px$cm, px$plan, "ml", n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, NULL, newton,
      cm_steps, collapse, analytic = analytic, like = like, signs = signs)
    init <- px$back(first$values)
    rivals <- lapply(first$rival_starts, px$back)
    signs <- FALSE
  }
  plan <- ald_blocks_numeric(plan, cm)
  # When continuing from an earlier fit, values that stopped at a bound may stay at the bound
  if (!is.null(bounds)) {
    init <- move_inside(cm, plan, if (own_start && is.null(like)) bounds[setdiff(names(bounds), given)] else bounds, init, edge = !is.null(like))
  }
  plan <- apply_bounds(plan, bounds, init, edge = !is.null(like))
  # like: continues from where another fit stopped, and also keeps its grid (type and number of nodes) instead of
  # refining again from the default number of nodes
  if (!is.null(like)) adaptive <- like$adaptive
  asked <- adaptive
  # One-dimensional normal with a constant prior: by default the grid also follows each person (fewer nodes, and
  # more accurate)
  adaptive <- adaptive %||% default_adaptive(cm, plan)
  auto <- is.null(asked) && isTRUE(adaptive)
  asked <- adaptive
  # When the prior depends on parameters, the grid shared by all persons is placed on the prior at base, which is
  # at first the starting values
  base <- init
  grid_at <- \(n) {
    at <- cm
    at$values[cm$est_vars] <- base[cm$est_vars]
    s <- keep_seed(ecm_setup(at, plan, prior, n, asked, analytic))
    s$grid_base <- base[cm$est_vars]
    s$m_step <- m_step
    s
  }
  setup <- grid_at(n_nodes)
  if (is.numeric(like$n_nodes) && is.numeric(setup$n_nodes) && !identical(like$n_nodes, setup$n_nodes)) {
    finer <- tryCatch(grid_at(like$n_nodes), error = function(e) NULL)
    if (!is.null(finer)) setup <- swap_grid(setup, finer)
  }
  setup$unit <- param_units(cm, plan, init)
  setup$param_size <- param_sizes(cm)$size[setup$params]
  if (isTRUE(adaptive) && isTRUE(setup$kinks)) {
    v <- setdiff(setup$latent, cm$latent$sum)
    stop("jaba: adaptive = TRUE needs a smooth likelihood, and ",
      paste0(utils::head(kink_names(cm, setup$weighted_decls, v), 3), "()", collapse = " and "), " has kinks. Leave `adaptive` out ",
      "(the fit then uses a dense fixed grid), or use gibbs()", call. = FALSE)
  }
  adaptive <- adaptive %||% (isTRUE(setup$prior_varies) && !is.null(setup$grid_z) && length(setup$disc_cols) == 0 &&
    !isTRUE(setup$kinks))
  if (adaptive && length(setup$disc_cols) > 0) {
    stop("jaba: adaptive quadrature is not available when a discrete variable is enumerated with it", call. = FALSE)
  }
  if (adaptive && !is.null(setup$bifactor)) {
    stop("jaba: adaptive quadrature is not available for the bifactor reduction (it needs one grid shared by a person's groups)",
      call. = FALSE)
  }
  adapt <- if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  if (adaptive && is.null(setup$grid_z)) {
    stop("jaba: adaptive quadrature is available for a multi_normal() |> quadrature() variable", call. = FALSE)
  }
  # Collapse of identical cases (R/collapse.R): NULL when out of scope, and then the original path is run
  setup$adaptive <- adaptive
  col <- if (isTRUE(collapse)) keep_seed(collapse_setup(cm, plan, setup)) else NULL
  run <- col %||% list(cm = cm, plan = plan, setup = setup)
  if (signs && max_iter > 1) init <- start_signs(run$cm, run$plan, run$setup, init, skip = c(names(cm$source$inits), names(bounds)))
  # Other signs with an objective of about the same height: ecm_leave_saddle() also runs each of them once after
  # the run
  rivals <- attr(init, "rivals") %||% rivals
  attr(init, "rivals") <- NULL
  from <- first_init <- init
  n_place <- 0
  # Standard deviations that the earlier fit left next to 0 (laplace_shrink()) stay there, unless the starting
  # values have made them larger
  near_zero <- like$near_zero
  near_zero <- near_zero[vapply(names(near_zero), \(v) isTRUE(all(init[[v]][near_zero[[v]]] < 1.5 * like$values[[v]][near_zero[[v]]])), logical(1))]
  repeat {
    fit <- ecm_phases(run$cm, run$plan, run$setup, from, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps, near_zero = near_zero)
    near_zero <- fit$near_zero
    if (max_iter < 2 || length(fit$unbounded) > 0) break
    # The fixed grid is in the wrong place: the prior standard deviation is very different from the one used when
    # the grid was placed. Move it to the estimates and run again
    place <- if (!isTRUE(adaptive) && n_place < 6) grid_replace(cm, plan, run$setup, fit$values, base, first_init)
    if (!is.null(place)) {
      n_place <- n_place + 1
      base <- place$base
      grid <- grid_at(run$setup$n_nodes)
      run$setup <- swap_grid(run$setup, grid)
      if (is.null(col)) setup <- run$setup else setup <- swap_grid(setup, grid)
      from <- place$from
      next
    }
    # Whether the nodes are dense enough (grid_check() in R/ecm.R). When the user has not set the number of nodes,
    # the grid is refined and the fit run again from the current estimates, which is fast
    chk <- grid_check(run, fit, adapt, grid_at)
    # When the adaptive grid was chosen by default but is not accurate enough (the responses are almost a step
    # function, and the posterior is not like a normal), the fixed grid is also run once, and the one that changes
    # less after refinement is kept
    if (auto && (!isTRUE(abs(chk$change) <= 0.1) || any(diff(fit$phases$objective[!fit$phases$stale]) < -0.1))) {
      auto <- FALSE
      fixed <- tryCatch(ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, first_init, accelerate, FALSE, max_phases, NULL, newton,
        cm_steps, collapse, analytic = analytic, m_step = m_step), error = function(e) NULL)
      # Both are off by more than 1 (a slope has run to infinity): the size of the change depends on where it stopped.
      # If they differ by less than a factor of two the fixed grid is used; only then do the standard errors show that
      # there is no maximum
      slack <- if (isTRUE(abs(chk$change) > 1)) 2 else 1
      if (isTRUE(abs(fixed$grid_check$change) < slack * abs(chk$change)) || (!is.null(fixed) && !is.finite(chk$change %||% NA))) {
        # The adaptive grid has just been tried and was worse, so the warning should not recommend it again
        if (!is.null(fixed$grid_check)) fixed$grid_check$can_adapt <- FALSE
        fixed$rival_starts <- rivals
        return(fixed)
      }
    }
    more <- if (sum(fit$iterations) < max_iter) grid_more(run$setup, chk)
    finer <- if (!is.null(more)) tryCatch(grid_at(more), error = function(e) NULL)
    if (is.null(finer)) {
      fit$grid_check <- chk
      break
    }
    from <- fit$values
    # Before changing to the new grid, first check at the current values whether it is dense enough; if not, refine
    # again at once, so that the grids in between need not be run to the end
    while (!is.null(finer)) {
      run$setup <- swap_grid(run$setup, finer)
      if (is.null(col)) setup <- run$setup else setup <- swap_grid(setup, finer)
      more <- if (grid_can_grow(run$setup)) grid_more(run$setup, grid_check(run, grid_state(run, from, adapt), adapt, grid_at))
      finer <- if (!is.null(more)) tryCatch(grid_at(more), error = function(e) NULL)
    }
  }
  fit$n_nodes <- run$setup$n_nodes
  if (is.null(col)) setup <- fit$setup
  fit$adaptive <- adaptive
  if (!is.null(px)) fit$expanded <- list(phases = first$phases, n_steps = sum(first$phases$n_steps))
  if (!is.null(col)) {
    # The collapsed model stays in fit$collapse (cond_se() and cond_check_ecm() use it to compute the objective);
    # fit$cm, fit$plan and fit$setup are set back to the full ones, so that functions with persons as units, such as
    # cond_scores(), work as usual
    fit$collapse <- list(cm = fit$cm, plan = fit$plan, setup = fit$setup)
    fit$n_patterns <- col$setup$n_units
    setup <- expand_setup(setup, fit$setup)
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
    fit$cm <- cm
    fit$plan <- plan
    fit$setup <- setup
  }
  fit$rival_starts <- rivals
  fit$zero_sd <- zero_sd_vectors(cm, plan, setup, fit$values)
  fit$grid_gap <- fit$grid_check$change
  if (length(fit$not_stationary) > 0 || length(fit$unbounded) > 0 || length(fit$zero_sd$zero) > 0 || isTRUE(fit$grid_check$collapsed) || !is.finite(utils::tail(fit$objective, 1))) fit$converged <- FALSE
  # The iterations are used up
  fit$out_of_steps <- !isTRUE(fit$converged) && max_iter > 1
  # A difference of more than 1 after refinement: when a slope runs to infinity the response function becomes a
  # step between two nodes, and the log-likelihood is wrong
  fit$bad_grid <- max_iter > 1 && !isTRUE(fit$grid_check$collapsed) && isTRUE(abs(fit$grid_gap %||% 0) > 1)
  if (fit$bad_grid) fit$converged <- FALSE
  fit$used_all <- sum(fit$iterations) >= max_iter
  fit
}

# Warnings with a class, so that a program can catch only one kind with withCallingHandlers()
warn_as <- function(class, ...) {
  warning(structure(class = c(class, "warning", "condition"), list(message = paste0("jaba: ", ...), call = NULL)))
}

# What the user has to be told after the run: the stopping point is not a maximum, it is on the edge of the
# range, the nodes are too sparse, the objective has no upper bound
ecm_report <- function(fit) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  chk <- fit$grid_check
  bad <- function(...) {
    warn_as("jaba_not_converged", ...)
    told <<- TRUE
  }
  told <- isTRUE(chk$collapsed) || isTRUE(fit$bad_grid)
  map <- identical(fit$prior, "map")
  if (!is.finite(utils::tail(fit$objective, 1))) {
    bad("the objective is not a finite number at the last values, so the estimates cannot be used (converged = FALSE). ",
      "Try other starting values with `init`")
  }
  no_top <- length(fit$unbounded) > 0 || length(fit$zero_sd$zero) > 0
  # The CM steps of laplace() are inaccurate on a grid that is too coarse, so add nodes first. A point where it
  # stopped is compared with the threshold of the check (0.001 in ecm_leave_saddle()); when the steps are used up,
  # the threshold is the same as for the warning below that the grid is too coarse: what a user
  # who ran only a few steps needs is more steps
  coarse <- \(gap) !is.null(fit$setup$laplace) && (isTRUE(any(chk$spacing > 1.5)) || isTRUE(abs(chk$change %||% 0) > gap))
  more_nodes <- paste0("The grid is too coarse for these steps: use more `n_nodes`", if (isTRUE(chk$can_adapt)) " or adaptive = TRUE")
  if (length(fit$not_stationary) > 0 && !no_top) {
    bad("ECM stopped where the objective can still go up, so this is not a maximum (converged = FALSE). ",
      "Elements with a slope left: ", some(fit$not_stationary), ". ", if (is.null(fit$setup$laplace)) {
        "Try other starting values with `init`"
      } else if (is.null(chk)) {
        "Try other starting values with `init` or a smaller `tol`, or use gibbs()"
      } else if (coarse(1e-3)) {
        paste0(more_nodes, ", or gibbs()")
      } else {
        "Try other starting values with `init`, a smaller `tol` or more `n_nodes`, or use gibbs()"
      })
  }
  if (length(fit$unbounded) > 0) {
    bad("the standard deviation (scale) of ", some(fit$unbounded), " goes to 0. The objective has no upper limit there, so this is ",
      "not a maximum (converged = FALSE). ", scale_advice(fit))
  }
  report_zero_sd(fit)
  # The values no longer mean anything, so the warnings about the grid and the range need not be given
  if (no_top) return(invisible())
  if (isTRUE(fit$out_of_steps) && !told && !isTRUE(fit$identical_classes)) {
    moving <- union(fit$drifting, union(fit$toward_boundary, still_moving(fit)))
    text <- paste(c("ECM", sprintf(" has not converged after %d iterations (converged = FALSE); the last one changed the objective by %.2g. ",
      as.integer(fit$iterations), if (length(fit$objective) > 1) diff(utils::tail(fit$objective, 2)) else NA_real_),
      if (length(moving) > 0) c("Still moving: ", some(moving), ". ")), collapse = "")
    if (length(fit$drifting) > 0) {
      warn_as(c("jaba_boundary", "jaba_not_converged"), text, some(fit$drifting), " keeps moving in one direction, so the maximum is ",
        "probably on the limit of its range. ", if (map) paste0(tighter(fit$drifting), ", or use `bounds`") else "Use prior = \"map\", or `bounds`")
    } else {
      bad(text, "The estimates can be far from the maximum. ", if (coarse(0.1)) {
        paste0(more_nodes, if (!isFALSE(fit$used_all)) ", and then a larger `max_iter`")
      } else {
        paste0("Use ", if (!isFALSE(fit$used_all)) "a larger `max_iter`, or ", "other starting values with `init`", if (!map) ", or prior = \"map\"")
      })
    }
  }
  # The standard deviation of a curve is 0: report_zero_sd() has already said so
  at_limits <- fit$at_limits[!coordinate_vars(fit$at_limits) %in% fit$zero_sd$flat]
  if (length(at_limits) > 0) {
    warn_as("jaba_boundary", "on the limit of the range: ", some(at_limits),
      ". There is no standard error for these elements", if (identical(fit$prior, "ml")) ". prior = \"map\" with a weak prior keeps them inside")
  }
  # Elements that stopped at bounds given by the user are meant to stop there
  away <- setdiff(union(fit$running_away, fit$running_together), c(fit$at_limits, fit$drifting, fit$at_bounds))
  away <- away[!coordinate_vars(away) %in% fit$zero_sd$flat]
  zero <- intersect(away, fit$at_zero)
  if (length(zero) > 0) {
    warn_as("jaba_boundary", "the objective is highest when ", some(zero), if (length(zero) > 1) " are 0, the limit of their range" else " is 0, the limit of its range",
      ". The value printed depends on `tol`, and there is no standard error. Leave the term out, or use ",
      if (map) "a prior that is 0 at 0" else "prior = \"map\" with a prior that is 0 at 0")
  }
  away <- setdiff(away, zero)
  if (length(away) > 0) {
    warn_as("jaba_boundary", "there is no maximum inside the range for ", some(away), ": the objective goes up, more and more ",
      "slowly, as the value moves to its limit or to infinity. The value depends on `tol`, and its standard error means nothing. ",
      if (map) tighter(away) else "Use prior = \"map\"")
  }
  if (!is.null(fit$steep_unchecked)) {
    message("jaba: the slopes were not checked for a missing maximum: ", fit$steep_unchecked)
  }
  if (length(fit$singular_cov) > 0) {
    v <- unique(sub("^chol\\((.*)\\)\\[.*$", "\\1", fit$singular_cov))
    warn_as("jaba_boundary", "the covariance matrix ", some(v), " is singular at the estimate: a variance is 0, or a correlation is 1 or -1. ",
      "The data do not show that all the variables in it are needed. ",
      if (map) "Use a simpler model, or a prior that keeps the matrix inside its range" else "Use a simpler model, or prior = \"map\"")
  }
  if (length(fit$no_effect) > 0) {
    warn_as("jaba_no_effect", some(fit$no_effect), if (length(fit$no_effect) > 1) " have" else " has", " no effect on the likelihood at the ",
      "last value: a function such as pmax() or ifelse() is flat there. Another starting value can give a higher maximum: use `init`")
  }
  if (is.null(chk)) return(invisible())
  asked <- model_points(fit$cm, names(chk$n_nodes)[!fit$setup$n_nodes_user])
  more <- names(asked)[chk$n_nodes[names(asked)] > asked]
  if (length(more) > 0) {
    message(sprintf("jaba: quadrature(n_points = %d) is too few for `%s` on this grid; %d nodes were used. `n_nodes` sets a number that is not changed",
      as.integer(asked[[more[1]]]), more[1], chk$n_nodes[[more[1]]]))
  }
  if (isTRUE(chk$collapsed)) {
    warn_as(c("jaba_coarse_grid", "jaba_not_converged"), "the prior sd of `", chk$small, "` became smaller than the distance between the nodes. On a fixed grid the ",
      "objective then grows without a limit, so the estimates are wrong (converged = FALSE). ",
      if (chk$can_adapt) "Use adaptive = TRUE" else "Give the scale a prior, or use gibbs()")
    return(invisible())
  }
  say <- \(...) warn_as("jaba_coarse_grid", ...)
  # Quantile models: the objective on the grid is jagged, which tooth ECM stops on depends on the starting values,
  # and it is still jagged after refinement
  no_grid <- if (data_kinks(fit)) paste(", or gibbs(), which needs no grid for", ald_name(fit)) else ""
  wide <- chk$spacing[is.finite(chk$spacing) & chk$spacing > 1.5 | is.infinite(chk$spacing)]
  if (length(wide) > 0) {
    v <- names(wide)[which.max(wide)]
    say(sprintf("the nodes of `%s` are too far apart: the distance is %.1f posterior sds for %s[%d] (%d nodes). ",
      v, max(wide), v, chk$unit[[v]], chk$n_nodes[[v]]), if (max(wide) > 2) "Standard errors are not computed. ",
      sprintf("Use more nodes, for example n_nodes = c(%s = %d)%s%s", v, chk$need[[v]], if (chk$can_adapt) " or adaptive = TRUE" else "", no_grid))
  }
  if (isTRUE(fit$bad_grid)) {
    steep <- steep_elements(fit)
    warn_as(c("jaba_coarse_grid", "jaba_not_converged"), sprintf(paste0("the objective moves by %.2g on a finer grid (%s instead of %s nodes), ",
      "so the log-likelihood and the estimates are wrong (converged = FALSE). "), chk$change, paste(chk$finer, collapse = " x "),
      paste(chk$n_nodes, collapse = " x ")), if (length(steep) > 0) {
        sprintf("%s goes to infinity, and the response function becomes a step between two nodes. %sbounds = list(%s = c(0, 20))", some(steep),
          if (map) paste0(tighter(steep), ", or use ") else "Use prior = \"map\", or ", coordinate_vars(steep[1]))
      } else if (map) paste0("Use more `n_nodes`", no_grid) else paste0("Use more `n_nodes`, or prior = \"map\"", no_grid))
  } else if (isTRUE(abs(chk$change) > 0.1)) {
    say(sprintf("the objective moves by %.2g on a finer grid (%s instead of %s nodes), so the grid is too coarse. ",
      chk$change, paste(chk$finer, collapse = " x "), paste(chk$n_nodes, collapse = " x ")), "Use more `n_nodes`", no_grid)
  }
  invisible()
}

# The prior to change to when a standard deviation shrinks to 0
scale_advice <- function(fit) {
  cm <- fit$cm
  ml <- if (identical(fit$prior, "ml")) " and prior = \"map\"" else ""
  width <- unique(unlist(lapply(cm$ir$decls, \(d) if (identical(d$type, "stoch") && d$target %in% fit$unbounded) {
    a <- jaba.graph::ir_dist_args(d)
    intersect(unlist(lapply(a[-1], all.vars)), fit$setup$params)
  })))
  sprintf("Give %s a prior that is 0 at 0, for example %s ~ inv_gamma(2, 1)%s, or use gibbs()",
    if (length(width) > 0) paste0("`", width, "`", collapse = " and ") else "the standard deviations",
    if (length(width) > 0) width[1] else "variance", if (nzchar(ml)) paste0(",", sub("^ and", " and use", ml)) else "")
}

# Advice when it is already MAP: which parameter needs a tighter prior
tighter <- function(who) sprintf("Give `%s` a tighter prior", coordinate_vars(who)[1])

# Positive parameters much larger than the other elements of the same variable (a slope has run to infinity)
steep_elements <- function(fit) {
  as.character(unlist(lapply(fit$plan[fit$setup$params], \(b) {
    x <- as.numeric(fit$values[[b$var]])
    if (!identical(as.numeric(b$support), c(0, Inf))) return(NULL)
    elem_names(b$var, length(x), fit$cm)[which(x > 50 * max(1, stats::median(x)))]
  })))
}

# ---- Checks of the number of nodes and the grid -------------------------------------

# Default number of nodes of the fixed grid. One dimension 61: the distance pi / sqrt(Q + 1/2) is 0.4 times the
# prior standard deviation, dense enough when the posterior standard deviation is above 0.27.
# Likelihoods with kinks (ALD, min(t1 - b1, t2 - b2)) converge slowly and need more. An adaptive grid is placed
# by the posterior distribution of each person, and 15 are enough
default_nodes <- function(D, moves = FALSE, kinks = FALSE) {
  if (D <= 1) return(if (kinks) 121L else if (moves) 15L else 61L)
  if (kinks) return(c(21L, 9L)[min(D, 3) - 1])
  c(9L, 5L)[min(D, 3) - 1]
}

# Upper limit of the automatic refinement (per dimension)
most_nodes <- function(D, kinks = FALSE) c(241L, if (kinks) 61L else 31L, 11L)[min(max(D, 1), 3)]

# Number of nodes of each integration variable. n_nodes is NULL (use default), one number, or a named vector
# c(theta = 21, zeta = 3); variables that are not named use default. default is a named vector, and model holds
# the numbers written in quadrature(n_points = ) in the model (still refined when too coarse)
node_counts <- function(n_nodes, default, model = NULL) {
  base <- default
  default[names(model)] <- as.integer(model)
  out <- default
  user <- rep(FALSE, length(out))
  if (!is.null(n_nodes)) {
    if (!is.numeric(n_nodes) || length(n_nodes) == 0 || any(!is.finite(n_nodes)) || any(n_nodes < 2 | n_nodes != round(n_nodes))) {
      stop("jaba: `n_nodes` must be a whole number of at least 2, or one per variable, like c(",
        paste(sprintf("%s = %d", names(default), default), collapse = ", "), ")", call. = FALSE)
    }
    if (is.null(names(n_nodes))) {
      if (length(n_nodes) > 1) {
        stop(sprintf("jaba: `n_nodes` has %d numbers without names. Write which variable each one is for, like c(%s)",
          length(n_nodes), paste(sprintf("%s = %d", names(default), default), collapse = ", ")), call. = FALSE)
      }
      out[] <- as.integer(n_nodes)
      user[] <- TRUE
    } else {
      out[names(n_nodes)] <- as.integer(n_nodes)
      user <- names(out) %in% names(n_nodes)
    }
  }
  list(n = out, user = user, base = base)
}

check_node_names <- function(n_nodes, latent) {
  if (is.null(names(n_nodes))) return(invisible())
  bad <- setdiff(names(n_nodes), latent)
  if (length(bad) == 0 && !anyDuplicated(names(n_nodes))) return(invisible())
  stop(sprintf("jaba: `n_nodes` names %s. %s", if (length(bad) > 0) paste0("`", bad[1], "`") else "a variable twice",
    if (length(latent) == 0) "This model has no quadrature() variable" else
      sprintf("The quadrature() variables are %s", paste0("`", latent, "`", collapse = ", "))), call. = FALSE)
}

# Whether the declarations that a block reads have kinks in the integration variable (R/symbolic.R)
has_kinks <- function(cm, decls, latent) length(kink_names(cm, decls, latent)) > 0

# The density of the ALD also has kinks in the parameters, with or without an integration variable
reads_ald <- function(cm, decls) any(vapply(decls, \(k) identical(cm$families[[k]]$type, "ald"), logical(1)))

# Whether the grid is dense enough. The nodes are on the standardised z, at a distance of pi / sqrt(Q + 1/2).
# The standard deviation of the posterior distribution of each person is also computed on z (with several
# dimensions, the conditional standard deviation given the other dimensions). The distance divided by it is "how
# many posterior standard deviations the distance is": up to 1.5 the integral is accurate, from 2 on the
# standard errors cannot be trusted. Then the objective is computed once more at the same parameter values on a
# grid twice as dense, to see how much it differs. run is the model that is actually run (collapsed or original)
grid_check <- function(run, fit, adapt, grid_at) {
  setup <- fit$setup
  n_nodes <- setup$n_nodes
  Z <- setup$grid_z %||% setup$z_nodes
  if (is.null(n_nodes) || is.null(Z) || is.null(fit$weights)) return(NULL)
  parts <- Filter(\(p) !p$discrete, setup$parts %||% list(list(var = setup$latent, cols = 1, discrete = FALSE)))
  W <- fit$weights
  if (!is.null(setup$pattern)) W <- W[setup$rep, , drop = FALSE]
  sds <- grid_posterior_sd(Z, W, setup$cont_cols, setup$disc_cols)
  spacing <- unit <- need <- list()
  for (p in parts) {
    s <- sds[, match(p$cols, setup$cont_cols), drop = FALSE]
    low <- which(s == min(s), arr.ind = TRUE)[1, ]
    spacing[[p$var]] <- pi / sqrt(n_nodes[[p$var]] + 0.5) / min(s)
    # Exactly normal given the other variables, and the grid follows each person: 3 nodes already give the exact
    # integral
    if (isTRUE(setup$adaptive) && p$var %in% setup$exact_vars) spacing[[p$var]] <- 0
    # The rows after the collapse are classes; report the representative person of the class
    unit[[p$var]] <- as.integer(unname(if (!is.null(setup$rep)) setup$rep[low[[1]]] else
      if (is.null(p$unit_elems)) low[[1]] else p$unit_elems[low[[1]], low[[2]]]))
    # On a very coarse grid the standard deviation itself is inaccurate (the posterior probability crowds on one
    # node), so the grid is at most doubled at a time
    need[[p$var]] <- as.integer(min(2 * ceiling((pi / (1.4 * min(s)))^2 / 2) + 1, 2 * n_nodes[[p$var]] + 1))
  }
  spacing <- unlist(spacing)
  collapsed <- if (!isTRUE(setup$adaptive)) grid_collapsed(run$cm, setup, fit$values)
  D <- length(setup$cont_cols)
  # n_nodes is a named vector, and so is finer
  finer <- finer_nodes(n_nodes, D)
  value_with <- function(n) {
    tryCatch({
      s <- swap_grid(run$setup, grid_at(n))
      if (isTRUE(setup$adaptive)) s <- adapt(run$cm, s, fit$values)
      s$stack_cache <- new.env(parent = emptyenv())
      s$stack_init <- fit$values
      ecm_objective(run$cm, s, fit$values)$value
    }, error = function(e) NA_real_)
  }
  change <- NA_real_
  if (is.null(collapsed)) {
    now <- utils::tail(fit$objective, 1)
    change <- value_with(finer) - now
    # For items with an extremely large slope the likelihood jumps by a step between two nodes: doubling the nodes
    # may by chance change nothing. With one more node the positions shift by half a distance, so compare once more
    if (D == 1 && !isTRUE(setup$adaptive)) {
      again <- value_with(finer + 1L) - now
      if (isTRUE(abs(again) > abs(change))) {
        change <- again
        finer <- finer + 1L
      }
    }
  }
  # With kinks the error is roughly inversely proportional to the number of nodes, and a change to finer removes
  # only part of it: convert to the whole error
  if (isTRUE(setup$kinks) && D > 1) change <- change * max(finer / (finer - n_nodes))
  list(n_nodes = n_nodes, spacing = spacing, unit = unlist(unit), need = unlist(need), finer = finer,
    change = change,
    collapsed = !is.null(collapsed), small = collapsed, can_adapt = !isTRUE(setup$adaptive) && !isTRUE(setup$kinks) &&
      length(setup$disc_cols) == 0 && is.null(setup$bifactor) && (isTRUE(setup$joint) || isTRUE(setup$can_move) || D > 1))
}

finer_nodes <- function(n, D) if (D == 1) 2L * n + 1L else n + 2L * as.integer(ceiling(n / 4))

# For grid_check(): computes the objective and the weights once at values, without running ECM
grid_state <- function(run, values, adapt) {
  s <- run$setup
  if (isTRUE(s$adaptive)) s <- adapt(run$cm, s, values)
  s$stack_cache <- new.env(parent = emptyenv())
  s$stack_init <- values
  at <- ecm_objective(run$cm, s, values)
  w <- if (is.null(s$freq)) at$weights else at$weights / s$freq
  # The same as the result of ecm_run(), expanded back to every person
  if (!is.null(s$pattern)) w <- w[s$pattern, , drop = FALSE]
  list(setup = s, values = values, objective = at$value, weights = w)
}

# (Conditional) posterior standard deviation of each unit on z: units × continuous dimensions. With enumerated
# discrete variables each class is looked at separately, and the smallest among the classes with a large enough
# posterior probability is taken
grid_posterior_sd <- function(Z, W, cont, disc) {
  n <- nrow(W)
  D <- length(cont)
  one <- function(cols) {
    w <- W[, cols, drop = FALSE]
    size <- rowSums(w)
    w <- w / size
    X <- Z[cols, cont, drop = FALSE]
    m <- w %*% X
    out <- matrix(Inf, n, D)
    if (D == 1) {
      out[, 1] <- sqrt(pmax(w %*% X^2 - m^2, 0))
    } else {
      # Diagonal of the inverse of the covariance: conditional precision given the other dimensions
      C <- array(0, c(n, D, D))
      for (i in seq_len(D)) for (j in seq_len(i)) C[, i, j] <- C[, j, i] <- drop(w %*% (X[, i] * X[, j])) - m[, i] * m[, j]
      for (i in seq_len(n)) {
        if (!is.finite(size[i]) || size[i] <= 0) next
        P <- tryCatch(solve(matrix(C[i, , ], D)), error = function(e) NULL)
        out[i, ] <- if (is.null(P)) 0 else 1 / sqrt(pmax(diag(P), 0))
      }
    }
    out[!(size > 0.05) | !is.finite(out)] <- Inf
    out
  }
  if (length(disc) == 0) return(one(seq_len(nrow(Z))))
  key <- apply(Z[, disc, drop = FALSE], 1, paste, collapse = " ")
  Reduce(pmin, lapply(split(seq_len(nrow(Z)), key), one))
}

# Must the grid shared by all persons move? If the prior standard deviation is at least 2.5 times or at most 0.4
# times the one used to place the grid, or the mean moved by more than two standard deviations, the grid moves to the
# estimates. If the standard deviation is too small to be measured between the nodes (the objective on the grid has
# no upper bound, and the estimates are useless), start again from the starting values, with a grid for one eighth of
# the standard deviation
grid_replace <- function(cm, plan, setup, values, base, init) {
  if (!isTRUE(setup$prior_varies) || is.null(setup$grid_z)) return(NULL)
  moved <- small <- FALSE
  for (p in setup$parts) {
    if (p$discrete || !p$block$update %in% c("normal", "mh")) next
    k <- p$block$prior_decl
    then <- decl_args(cm, k, base)
    now <- decl_args(cm, k, values)
    if (min(now$sd) < 0.7 * mean(then$sd) * pi / sqrt(setup$n_nodes[[p$var]] + 0.5)) {
      arg <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])$sd
      v <- scale_leaf(cm, arg, cm$latent$quadrature)
      to <- rep_len(then$sd / 8, cm$ir$decls[[k]]$n_rows)
      new <- if (!is.null(v)) solve_scale(cm, k, arg, plan[[v]], to, base)
      if (is.null(new)) return(NULL)
      base <- new
      small <- TRUE
    } else if (max(now$sd) > 2.5 * mean(then$sd) || max(now$sd) < 0.4 * mean(then$sd) ||
      max(abs(now$mean - mean(then$mean))) > 2 * mean(then$sd)) {
      moved <- TRUE
    }
  }
  if (small) {
    from <- init
    prior <- unique(unlist(lapply(setup$prior_list, \(p) all.vars(cm$ir$decls[[p$decl]]$rhs))))
    from[intersect(prior, setup$params)] <- base[intersect(prior, setup$params)]
    list(base = base, from = from)
  } else if (moved) {
    list(base = values, from = values)
  }
}

# On a fixed grid an estimated prior standard deviation shrank below the distance between nodes: the prior density
# sits on one node, and the objective has no upper bound as the standard deviation goes to 0. Returns the name of the
# variable, or NULL
grid_collapsed <- function(cm, setup, values) {
  if (!isTRUE(setup$prior_varies)) return(NULL)
  for (p in setup$parts) {
    if (p$discrete || !p$block$update %in% c("normal", "mh")) next
    base <- mean(decl_args(cm, p$block$prior_decl, setup$grid_base %||% cm$values)$sd)
    now <- min(decl_args(cm, p$block$prior_decl, values)$sd)
    if (now < 0.7 * base * pi / sqrt(setup$n_nodes[[p$var]] + 0.5)) return(p$var)
  }
  NULL
}

# Only a one-dimensional adaptive grid is refined automatically, up to 63 nodes. In two dimensions it is not
# refined: ML solutions with very large slopes would be drawn to false step solutions after refinement. Instead
# cond_se() compares the standard errors on a dense grid (warn_grid_se())
grid_limit <- function(setup) {
  D <- length(setup$cont_cols)
  if (!isTRUE(setup$adaptive)) most_nodes(D, isTRUE(setup$kinks)) else if (D == 1) 63L else 0L
}

grid_can_grow <- function(setup) any(!setup$n_nodes_user & setup$n_nodes < grid_limit(setup))

# The number of nodes to refine to; returns NULL when the grid is dense enough, when the user has set the number
# of nodes, or when the upper limit is already reached
grid_more <- function(setup, chk) {
  if (is.null(chk) || chk$collapsed || !grid_can_grow(setup)) return(NULL)
  top <- grid_limit(setup)
  # An adaptive grid has few nodes and refining it is cheap, so the demand is a little stricter
  wide <- !(chk$spacing <= 1.5) | isTRUE(abs(chk$change) > if (isTRUE(setup$adaptive)) 1e-3 else 0.1)
  grow <- wide & !setup$n_nodes_user & chk$n_nodes < top
  if (!any(grow)) return(NULL)
  n <- chk$n_nodes
  # When the points written in the model are too few, use at least the default of this model
  n[grow] <- pmin(top, pmax(chk$need, chk$finer, setup$n_nodes_base %||% 0L))[grow]
  n
}

# The same model with the grid of another setup. A collapsed setup keeps only the representative units
swap_grid <- function(setup, grid) {
  for (w in c("nodes", "z_nodes", "log_prior_nodes", "grid_z", "logw", "n_nodes", "bifactor", "grid_base")) setup[w] <- grid[w]
  if (!is.null(setup$node_array)) {
    setup$node_array <- if (is.null(setup$rep)) grid$node_array else grid$node_array[setup$rep, , , drop = FALSE]
  }
  setup
}

# ECM does not use the normal mixture of the ALD: normal blocks with ALD child declarations use numerical Newton
# steps instead. With an integration variable a dense fixed grid is used and checked (default_nodes(),
# grid_check()); without one the objective itself has kinks, and the Newton step may stop at a kink
ald_blocks_numeric <- function(plan, cm = NULL) {
  plan <- curve_blocks_numeric(plan)
  has_ald <- vapply(plan, \(b) any(vapply(b$children, \(ch) identical(ch$type, "ald"), logical(1))), logical(1))
  for (v in names(plan)[has_ald]) if (plan[[v]]$update == "normal") plan[[v]]$update <- "mh"
  if (!is.null(cm) && any(has_ald) && !any(names(plan)[has_ald] %in% cm$latent$quadrature)) {
    warning("jaba: an asymmetric Laplace likelihood has kinks, and ECM can stop at one of them before the maximum; ",
      "try several `init`, or use gibbs()", call. = FALSE)
  }
  plan
}

# Adaptive quadrature: the grid of each person moves to the current posterior mean and covariance, then another
# stage is run. Monotone within each stage; stops when the parameters no longer change (or at max_phases).
# Without adaptation there is only one stage
ecm_phases <- function(cm, plan, setup, init, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps, still = 1e-5, near_zero = list()) {
  # near_zero: standard deviations that are best at 0 (variable name -> elements); fixed after they have shrunk to
  # a very small value, and looked at again when the other parameters have stopped
  full <- list(cm = cm, plan = plan)
  tol_u <- setup$laplace$tol
  hold <- function(values) {
    cm <<- full$cm
    plan <<- full$plan
    for (v in names(near_zero)) {
      now <- values[[v]]
      now[free_mask(cm, v, length(now))] <- NA
      now[near_zero[[v]]] <- values[[v]][near_zero[[v]]]
      cm$fixed[[v]] <<- now
      plan[[v]]$free <<- is.na(as.vector(now))
    }
    # When the standard deviation of the integration variable is very small, log det(H) changes very fast with u: u
    # has to be solved more accurately, otherwise the objective jumps up and down by 1e-5
    setup$laplace$tol <<- if (length(near_zero) > 0) 1e-16 else tol_u
  }
  if (length(near_zero) > 0) hold(init)
  phases <- list()
  begins <- numeric()
  n_before <- n_zero <- climbed <- n_shrink <- 0
  # max_iter is the total over all stages
  left <- max_iter
  repeat {
    if (isTRUE(setup$adaptive)) {
      if (length(near_zero) > 0) init <- laplace_follow(cm, setup, init)
      setup <- adapt(cm, setup, init)
    }
    fit <- ecm_run(cm, plan, setup, init, left, tol, accelerate, newton, cm_steps)
    left <- left - fit$iterations
    begins <- c(begins, fit$objective[1])
    phases[[length(phases) + 1]] <- list(objective = utils::tail(fit$objective, 1), iterations = fit$iterations,
      n_steps = fit$n_steps, n_accepted = fit$n_accepted, stale = fit$stale)
    if (!isTRUE(setup$adaptive)) break
    # The standard deviation is 0 in three stages in a row: it cannot come back, and placing the grid again only
    # moves around within the rounding error
    n_zero <- if (length(fit$unbounded) > 0) n_zero + 1 else 0
    if (n_zero == 3) break
    sized <- with_units(plan[setup$params], setup$unit)
    u_new <- ecm_pack(sized, fit$values)
    u_old <- ecm_pack(sized, init)
    same_inf <- is.infinite(u_new) & is.infinite(u_old) & sign(u_new) == sign(u_old)
    diff_u <- ifelse(same_inf, 0, abs(u_new - u_old))
    change <- if (length(diff_u) == 0) 0 else max(diff_u)
    n_full <- sum(!vapply(phases, `[[`, logical(1), "stale"))
    # Also looks at how much this stage increases the objective: less than tol means that it has already stopped
    gain <- utils::tail(fit$objective, 1) - fit$objective[1]
    settled <- isTRUE(gain < tol) || (change < still && isTRUE(gain < 1e-4))
    if (!is.null(setup$laplace) && n_shrink < 8 && left >= 1 && isTRUE(gain < 0.1) && (length(near_zero) == 0 || !fit$stale && settled)) {
      small <- laplace_shrink(full$cm, setup, fit$values, near_zero)
      if (small$changed) {
        n_shrink <- n_shrink + 1
        n_before <- n_full
        init <- small$values
        near_zero <- small$near_zero
        hold(init)
        next
      }
    }
    # The grid keeps going stale (the starting values are far away, and it has to be placed again every few steps):
    # go on as long as the objective still rises, in the end max_iter stops it
    np <- length(phases)
    stuck <- np >= 20 * max_phases && !isTRUE(phases[[np]]$objective - phases[[np - 20]]$objective > 1e-3)
    # After the grid is placed again it stays lower than in earlier stages: a slope has run to several hundred
    # million, 15 nodes cannot catch it, and placing the grid again does not help
    # The values compared are those right after the grid was placed; at the end of a stage the grid may already be
    # inaccurate
    lost <- np > 6 && isTRUE(max(begins[seq(np - 2, np)]) < max(begins[seq_len(np - 3)]) - 1)
    if (lost) fit$converged <- FALSE
    done <- !fit$stale && settled
    # With the grid placed well, every stage still moves a little in the same direction (variables with 3 nodes,
    # when the standard deviation is small): take Newton steps directly on a grid that moves along
    if (!lost && !done && !stuck && !fit$stale && climbed < 3 && change > 1e-3 && n_full - n_before >= 3 && newton && accelerate && left >= 1) {
      climbed <- climbed + 1
      up <- tryCatch(climb_moving(cm, plan, setup, fit$values), error = function(e) NULL)
      if (!is.null(up)) {
        n_before <- n_full
        init <- up
        next
      }
    }
    if (lost || done || n_full - n_before >= max_phases || stuck) break
    if (left < 1) {
      fit$converged <- FALSE
      break
    }
    init <- fit$values
    # Each stage can take only a few steps and the maximum is still far away: take a few Newton steps on the
    # observed-data objective, placing the grid again at every evaluation
    if (np %in% (8 * 2^(0:6)) && newton && accelerate && fit$stale && isTRUE(begins[np] >= max(begins) - 1)) {
      init <- tryCatch(climb_moving(cm, plan, setup, init), error = function(e) NULL) %||% init
    }
  }
  # How much the parameters still moved in the last stage: the grid is placed at the start of the stage, so after
  # a large move it is not at the estimates
  fit$grid_lag <- if (isTRUE(setup$adaptive)) change else 0
  if (length(near_zero) > 0) fit[c("near_zero", "cm", "plan")] <- c(list(near_zero), full)
  fit$phases <- do.call(rbind, lapply(phases, as.data.frame))
  for (k in c("iterations", "n_steps", "n_accepted")) fit[[k]] <- sum(fit$phases[[k]])
  fit
}

# Whether the adaptive grid has gone stale: the posterior mean of a person has moved by more than half a
# standard deviation from the start of this stage, or the standard deviation has changed by a factor of 1.5 or
# more. When the grid is fixed while the prior variance keeps shrinking, the numerical integral is distorted
# (the prior density concentrates on one node and the objective has no upper bound), so the grid has to be
# changed before going far. Used only for grids that move: enumerated discrete variables and fixed grids are not
# changed
grid_stale <- function(setup, weights, shift = 0.5, ratio = 1.5) {
  arr <- setup$node_array
  if (!isTRUE(setup$adaptive) || is.null(arr) || is.null(weights) || length(dim(arr)) != 3 ||
    !identical(dim(arr)[1:2], dim(weights))) {
    return(\(state) FALSE)
  }
  moments <- function(W) {
    if (!is.null(setup$freq)) W <- W / setup$freq
    lapply(seq_len(dim(arr)[3]), \(d) {
      x <- arr[, , d]
      m <- rowSums(W * x)
      list(m = m, sd = sqrt(pmax(rowSums(W * x^2) - m^2, 0)))
    })
  }
  first <- moments(weights)
  function(state) {
    if (any(is.nan(state$weights))) return(TRUE)
    now <- moments(state$weights)
    any(mapply(\(a, b) {
      r <- b$sd / a$sd
      any(abs(b$m - a$m) > shift * a$sd | r > ratio | r < 1 / ratio, na.rm = TRUE)
    }, first, now))
  }
}

# Classes with coinciding parameters: when classes k and l have the same parameters, the posterior ratio
# w_ik / w_il is the same for every unit. Returns the class numbers of each group
same_class_groups <- function(w, tol = 1e-4) {
  avg <- colMeans(w)
  ok <- which(avg > 1e-8)
  r <- sweep(w[, ok, drop = FALSE], 2, avg[ok], "/")
  group <- -seq_len(ncol(w))
  for (k in seq_along(ok)) {
    if (group[ok[k]] > 0) next
    d <- apply(abs(r - r[, k]), 2, max)
    group[ok[d < tol * max(1, max(r[, k]))]] <- ok[k]
  }
  unname(Filter(\(g) length(g) > 1, split(seq_along(group), group)))
}

class_pairs <- function(groups) unlist(lapply(groups, \(g) utils::combn(g, 2, paste, collapse = "-")))

show_class_groups <- function(groups) paste(vapply(groups, paste, "", collapse = " and "), collapse = "; ")

climb_moving <- function(cm, plan, setup, values) {
  if (isTRUE(setup$kinks) || !is.null(setup$laplace) || !is.null(setup$bifactor)) return(NULL)
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  blocks <- with_units(plan[setup$params], setup$unit)
  m <- marginal_frame(cm, setup, blocks, values, with_jacobian = FALSE)
  if (m$p == 0 || m$p > 200) return(NULL)
  # The curvature is computed on the grid held still (the formula of Louis); the gradient and the objective place
  # the grid again every time
  m$hessian <- \(u) frozen_hessian(cm, setup, blocks, m, u, m$lp(u)$setup)
  if (m$p <= 40 && narrow_latent(cm, setup, values)) m <- plain_differences(m, unlist(lapply(blocks, free_is_linear))[!is.na(unlist(m$index))])
  out <- newton_climb(m, n = 6, max_eval = 1000)
  if (!is.null(out)) attr(out, "at") <- NULL
  out
}

# ECM of one stage (fixed nodes)
ecm_run <- function(cm, plan, setup, init, max_iter, tol, accelerate, newton = TRUE, cm_steps = 1) {
  prior <- if (setup$use_prior) "map" else "ml"
  # The values of the integration variable at all nodes are decided only by the grid and are shared by the whole
  # ECM stage (one evaluation for all nodes)
  if (!is.null(setup$latent) || isTRUE(setup$joint)) {
    # The full-column stack (rows × nodes) is built only when it is needed (stacked_of()); models that take only the
    # affine fast path do not allocate it
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
  }
  # Parameters without a range use their own unit (R/scale.R)
  # A standard deviation that ecm_phases() holds next to 0 has no step; its prior is still in the objective
  moves <- Filter(\(b) any(b$free %||% TRUE), plan[setup$params])
  blocks <- laplace_blocks(with_units(lapply(moves, ecm_filter_block, setup = setup), setup$unit), setup)
  # Every row counts exactly once in the objective; if not, it is better to stop than to give estimates that leave
  # out data
  used <- ecm_rows_used(cm, setup)
  if (any(abs(used$used - used$times) > 1e-6 * used$times)) {
    k <- which.max(abs(used$used - used$times))
    stop(sprintf("jaba: internal error: %g of the %d rows of `%s` are in the objective. Please report this model; gibbs() can fit it",
      used$used[k], used$times[k], used$target[k]), call. = FALSE)
  }
  trial_env <- new.env(parent = emptyenv())
  trial_env$active <- FALSE
  setup$trial_env <- trial_env
  # Elements for which no move changes anything (diff_pair()), shared by the whole stage
  setup$sizes <- new.env(parent = emptyenv())
  # A state: values, objective, node weights (used directly by the next E step)
  evaluate <- function(values) {
    o <- ecm_objective(cm, setup, values)
    list(values = o$values %||% values, objective = o$value, weights = o$weights, x = o$x)
  }
  cm_list <- ecm_steps(cm, setup, blocks, cm_steps)
  # One round of ECM: the E step uses the weights in the state, then the CM steps run in the order of the plan
  step <- function(state, trial = FALSE) {
    trial_env$active <- trial
    laplace_use(setup, state)
    on.exit(trial_env$active <- FALSE, add = TRUE)
    values <- state$values
    for (cm_step in cm_list) values <- cm_step(values, cm_weights(state))
    evaluate(values)
  }
  toward_boundary <- character()
  n_leave <- 0
  climbs <- 0
  # When progress is slow (intercept and slope almost perfectly correlated, a very small variance), take a few
  # Newton steps on the observed-data objective. Tried once at iterations 25, 50, 100, ...
  climb <- function(state) {
    if (!newton || !accelerate || isTRUE(setup$kinks) || !is.null(setup$laplace) || !is.null(setup$bifactor)) return(NULL)
    fixed <- setup
    fixed$adaptive <- FALSE
    m <- marginal_frame(cm, fixed, blocks, state$values, with_jacobian = FALSE)
    if (m$p == 0 || m$p > 200) return(NULL)
    values <- newton_climb(m, n = 4, max_eval = 1000)
    if (is.null(values)) return(NULL)
    # When the grid does not cover that place, move less far
    u0 <- ecm_pack(blocks, state$values)
    u1 <- ecm_pack(blocks, values)
    ok <- is.finite(u0) & is.finite(u1)
    for (part in c(1, 0.5, 0.2, 0.05)) {
      new <- evaluate(if (part == 1) values else ecm_unpack(blocks, ifelse(ok, u0 + part * (u1 - u0), u0), state$values))
      if (isTRUE(new$objective > state$objective) && !stale(new)) return(new)
    }
    NULL
  }
  jump <- function(state, history) {
    climbs <<- climbs + 1
    if (climbs %in% 2^(0:10)) {
      j <- tryCatch(climb(state), error = function(e) NULL)
      if (!is.null(j)) return(j)
    }
    # While one element drifts to infinity the run does not stop, so the other elements that stopped at a bound are
    # looked at now, without waiting for the run to stop
    if (n_leave < 6) {
      n_leave <<- n_leave + 1
      j <- leave_bound(cm, setup, blocks, state, evaluate, 0.01)$state
      if (!is.null(j)) return(j)
    }
    j <- jump_to_bounds(blocks, state, history, evaluate)
    if (is.null(j) && newton) {
      j <- newton_on_drift(blocks, state, history, evaluate)
      if (!is.null(j)) toward_boundary <<- union(toward_boundary, drifting_elements(blocks, history))
    }
    j
  }
  # When the objective no longer changes, look at the first-order condition. If some element can still go up,
  # continue from there; if it cannot move, this does not count as converged
  settle <- function(state) {
    zero <- laplace_try_zero(cm, setup, blocks, state, evaluate)
    if (!is.null(zero)) return(list(state = zero, names = character()))
    laplace_use(setup, state)
    g <- first_order_gap(cm, setup, blocks, state)
    bad <- g$gap > max(1e-5, 100 * tol)
    if (!any(bad)) return(leave_bound(cm, setup, blocks, state, evaluate, max(1e-5, 100 * tol)))
    new <- evaluate(enforce_fixed(cm, g$values))
    list(state = if (is.finite(new$objective) && new$objective > state$objective) new, names = names(g$gap)[bad])
  }
  start <- evaluate(init)
  stale <- grid_stale(setup, start$weights)
  # With laplace() and a very small standard deviation of the integration variable, a small move of u takes it out
  # of reach of the nodes and the objective drops a lot. Placing the grid again from there would leave the
  # maximum, so go only part of the way, to where the nodes still reach and the objective does not go down. If
  # nothing works, stay at the original point
  keep_near <- if (!is.null(setup$laplace)) function(old, new) {
    if (!stale(new) || isTRUE(new$objective >= old$objective)) return(NULL)
    u0 <- ecm_pack(blocks, old$values)
    u1 <- ecm_pack(blocks, new$values)
    ok <- is.finite(u0) & is.finite(u1)
    for (part in 0.5^(1:8)) {
      s <- tryCatch(evaluate(ecm_unpack(blocks, ifelse(ok, u0 + part * (u1 - u0), u0), old$values)), error = function(e) NULL)
      if (isTRUE(s$objective > old$objective) && !stale(s)) return(s)
    }
    old
  }
  # A standard deviation (scale) has shrunk to almost 0. When the objective falls this is rounding error; when it
  # still rises, one that is below scale_floor() and keeps shrinking will not come back
  degenerate <- function(old, new) {
    if (length(sunk_scales(cm, setup, new$values)) > 0) return(TRUE)
    if (went_down(old, new)) return(length(zero_scales(cm, setup, old$values, old$weights)) > 0)
    size <- scale_sizes(cm, setup, new$values)
    low <- size < scale_floor(cm, setup)[names(size)]
    any(low) && any((size < scale_sizes(cm, setup, old$values)[names(size)])[low])
  }
  run <- if (accelerate) {
    ecm_squarem(start, step, evaluate, blocks, max_iter, tol, jump, stale, settle, degenerate, keep_near)
  } else {
    ecm_plain(start, step, max_iter, tol, \(v) ecm_pack(blocks, v), jump, stale, settle, degenerate)
  }
  final <- run$state
  # Collapsed: divide the weights by the number of persons. The means and standard deviations are computed with
  # classes as units, and expanded back to every person only at the end
  weights <- if (is.null(setup$freq)) final$weights else final$weights / setup$freq
  out <- list(
    weights = weights,
    values = final$values,
    objective = run$trace,
    iterations = length(run$trace) - 1,
    n_steps = run$n_steps,
    n_accepted = run$n_accepted,
    converged = run$converged,
    stale = run$stale,
    not_stationary = run$not_stationary,
    unbounded = held_origin(cm, union(zero_scales(cm, setup, final$values, final$weights), sunk_scales(cm, setup, final$values))),
    rows_used = ecm_rows_used(cm, setup),
    drifting = if (run$converged) character() else drifting_elements(blocks, run$history),
    at_bounds = c(elements_at_bounds(blocks, final$values), elements_at_limits(blocks, final$values)),
    at_limits = elements_at_limits(blocks, final$values),
    toward_boundary = if (is.null(setup$laplace)) toward_boundary else setdiff(toward_boundary, laplace_inside(cm, setup, final$values)),
    history = run$history,
    accelerate = accelerate,
    prior = prior,
    setup = setup,
    cm = cm,
    plan = plan
  )
  if (isTRUE(setup$discrete)) {
    out$posterior <- weights
    colnames(out$posterior) <- setup$nodes[, 1]
    # All persons have the same posterior class probabilities: the classes have the same parameters and the data
    # cannot tell them apart. Starting values with equal classes make ECM stay symmetric at every step, so it stops
    # at this point and reports convergence (the gradient is 0, but it is not a maximum)
    spread <- if (nrow(weights) > 1 && ncol(weights) > 1) max(apply(weights, 2, \(x) max(x) - min(x))) else NA_real_
    out$identical_classes <- is.finite(spread) && spread < 1e-8
    if (out$identical_classes) {
      out$converged <- FALSE
      warning("jaba: every unit has the same class probabilities, so the classes are identical. ECM stops at this ",
        "symmetric point when it starts from equal classes, and it is not a maximum. Give `init` with different ",
        "values per class (for example a high and a low probability). The fit has converged = FALSE.", call. = FALSE)
    } else if (ncol(weights) > 2 && nrow(weights) > 1) {
      # Only some of the classes coincide (for example two out of three). Some models cannot tell certain classes
      # apart by design (for example when the Q matrix of DINA does not separate two patterns), whatever the estimates
      # are: classes that still coincide after the parameters are scattered do not count. The scatter uses a fixed
      # sequence and does not touch the user's random numbers
      same <- same_class_groups(weights)
      if (length(same) > 0) {
        u <- ecm_pack(blocks, final$values)
        moved <- tryCatch(ecm_unpack(blocks, u + 0.05 * pmax(1, abs(u)) * cos(2.4 * seq_along(u)), final$values),
          error = \(e) NULL)
        w2 <- if (is.null(moved)) NULL else tryCatch(evaluate(moved)$weights, error = \(e) NULL)
        by_design <- if (is.matrix(w2) && all(is.finite(w2))) class_pairs(same_class_groups(w2)) else class_pairs(same)
        same <- Filter(\(g) !all(class_pairs(list(g)) %in% by_design), same)
      }
      out$same_classes <- same
      if (length(same) > 0) {
        warning(sprintf(paste0("jaba: classes %s have the same parameters, so this is a solution with fewer classes. ",
          "ECM keeps classes equal when they start equal. Give `init` with different values for them. If they still ",
          "coincide, the data support fewer classes."), show_class_groups(same)), call. = FALSE)
      }
    }
  } else if (!is.null(setup$latent)) {
    eta <- node_values(setup, nrow(weights))
    out$eap <- sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]))
    out$psd <- sqrt(pmax(sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]^2)) - out$eap^2, 0))
    out$eap <- matrix(out$eap, nrow(weights))
    out$psd <- matrix(out$psd, nrow(weights))
    if (!is.null(setup$freq)) {
      out$weights <- weights[setup$pattern, , drop = FALSE]
      out$eap <- out$eap[setup$pattern, , drop = FALSE]
      out$psd <- out$psd[setup$pattern, , drop = FALSE]
    }
    if (ncol(out$eap) == 1) {
      out$eap <- as.vector(out$eap)
      out$psd <- as.vector(out$psd)
    }
  }
  structure(out, class = "jaba_cond_ecm")
}

# The CM steps of one ECM round in the order of execution. Each step is a function f(values, weights) that returns
# new values.
# The slope and the intercept (cutpoints) of an item form one group that solves the full Newton equations in one step
# (cm_newton_group()), at the place of the first block of the group.
ecm_steps <- function(cm, setup, blocks, cm_steps = 1) {
  groups <- Filter(\(g) g$D > 1, mh_groups(cm, blocks[setdiff(names(blocks), names(setup$m_step))]))
  grouped <- unlist(lapply(groups, `[[`, "vars"))
  curvature <- new.env(parent = emptyenv())
  steps <- list()
  add <- function(run) steps[[length(steps) + 1]] <<- run
  add_group <- function(g) {
    # Take the value now: g of the loop changes later
    force(g)
    add(\(values, weights) cm_newton_group(cm, setup, g, values, weights, curvature, cm_steps))
  }
  add_block <- function(b) {
    update <- switch(b$update,
      normal = cm_normal, lasso = cm_lasso, gamma = , invgamma = cm_gamma, dirichlet = cm_dirichlet,
      mvnormal = cm_mvnormal, invwishart = , wishart = cm_mat, beta = cm_beta,
      \(cm, setup, b, values, weights) cm_newton(cm, setup, b, values, weights, n_steps = cm_steps))
    add(\(values, weights) enforce_fixed(cm, update(cm, setup, b, values, weights)))
  }
  for (b in blocks) {
    if (b$var %in% names(setup$m_step)) {
      add(own_m_step(cm, setup, b, setup$m_step[[b$var]]))
    } else if (b$var %in% grouped) {
      for (g in Filter(\(g) g$vars[1] == b$var, groups)) add_group(g)
    } else {
      add_block(b)
    }
  }
  steps
}

# M step written by the user. f(x, target, values, posterior) returns the new value of the variable. target(x)
# is the expected log density of each element (including the prior), and posterior is the result of the E step:
# nodes (persons × nodes × dimensions) and weights (persons × nodes, each row sums to 1).
# EM requires that the expected log density does not go down; if it does, stop and say which variable it is
own_m_step <- function(cm, setup, b, f) {
  force(b)
  force(f)
  function(values, weights) {
    expected <- if (is.null(b$unit)) expected_block_target else expected_unit_target
    goal <- own_target(cm, b, values, \(v) expected(cm, setup, b, v, weights))
    now <- values[[b$var]]
    posterior <- if (!is.null(setup$latent)) list(nodes = own_copy(node_values(setup, nrow(weights))), weights = own_copy(weights / rowSums(weights)))
    new <- f(own_copy(now), goal, lapply(values, own_copy), posterior)
    if (!is.numeric(new) || length(new) != length(now) || anyNA(new)) {
      stop(sprintf("ecm(): the M step for `%s` must return %d numbers, without NA", b$var, length(now)), call. = FALSE)
    }
    out <- values
    out[[b$var]][] <- as.numeric(new)
    out <- enforce_fixed(cm, out)
    before <- sum(goal(now))
    after <- sum(goal(out[[b$var]]))
    if (!isTRUE(after >= before - 1e-8 * (1 + abs(before)))) {
      stop(sprintf("ecm(): the M step for `%s` lowered the expected log density from %.6g to %.6g", b$var, before, after), call. = FALSE)
    }
    out
  }
}

check_m_step <- function(cm, plan, m_step) {
  if (length(m_step) == 0) return(invisible())
  check_own_list(m_step, "ecm()", "m_step")
  for (v in names(m_step)) {
    b <- plan[[v]]
    if (is.null(b) || !b$update %in% grid_updates || length(b$mvn_children) > 0 || v %in% unlist(cm$latent)) {
      stop(sprintf("ecm(): there is no M step of your own for `%s`. It must be a variable that is maximised, and not a matrix or a simplex", v), call. = FALSE)
    }
  }
}

# Second condition for convergence (the first-order condition). With fixed weights, the derivative of the
# expected target is the derivative of the marginal target (the EM identity), so a few more evaluations of the
# expected target in each block are enough. The gap of each element is "how much one Newton step can increase
# the target", which does not depend on the unit of the parameter. For elements at a bound the derivative on the
# unbounded scale is always 0: try a few points inside the bound on the original scale instead (a one-sided
# condition). Returns gap (a named vector) and values (the values after each element has gone up by itself).
# Looks only at blocks with an elementwise expected target; the others (Dirichlet, covariance matrices) are
# exact maxima
first_order_gap <- function(cm, setup, blocks, state, h = 1e-4) {
  values <- state$values
  gap <- numeric()
  for (b in blocks) {
    n <- b$n_elem
    if (!b$update %in% grid_updates || length(b$mvn_children) > 0 || n == 0) next
    x <- as.numeric(values[[b$var]])
    unit <- b$unit %||% seq_len(n)
    pos <- rep_len(b$pos %||% 1L, n)
    free <- rep_len(b$free %||% TRUE, n)
    f <- function(x) {
      v <- values
      v[[b$var]][] <- x
      out <- if (is.null(b$unit)) expected_block_target(cm, setup, b, v, cm_weights(state)) else expected_unit_target(cm, setup, b, v, cm_weights(state))
      out[is.nan(out)] <- -Inf
      out
    }
    f0 <- f(x)
    out <- numeric(n)
    # Tries new values for the elements e and keeps those that go up
    try_at <- function(e, x_new) {
      x1 <- replace(x, e, x_new)
      f1 <- f(x1)
      gain <- (f1 - f0)[unit[e]]
      up <- is.finite(f1[unit[e]]) & is.finite(gain) & gain > 0
      if (!any(up)) return(numeric(length(e)))
      x[e[up]] <<- x_new[up]
      f0 <<- f(x)
      ifelse(up, gain, 0)
    }
    for (p in unique(pos)) {
      e <- which(pos == p & free & is.finite(f0[unit]))
      if (length(e) == 0) next
      u <- elem_to_free(b, x)
      back <- \(at, w) from_free(if (is.null(b$size)) w else w * b$size[at], sup_at(b$support, at))
      inside <- e[is.finite(u[e])]
      if (length(inside) > 0) {
        d <- diff_pair(\(w) f(replace(x, inside, back(inside, w)))[unit[inside]], u[inside], f0[unit[inside]], h)
        step <- newton_move(d$grad, d$hess, u[inside], sup_at(b$support, inside), cap = 1)
        gain <- abs(d$grad * step) / 2
        # When both sides are lower (including the kink of the lasso) it is a maximum
        gain[!is.finite(gain) | pmax(d$fp, d$fm) <= f0[unit[inside]]] <- 0
        out[inside] <- gain
        if (any(gain > 1e-6)) {
          for (k in 1:12) {
            todo <- gain > 1e-6
            if (!any(todo)) break
            got <- try_at(inside[todo], back(inside[todo], u[inside[todo]] + step[todo]))
            gain[which(todo)[got > 0]] <- 0
            step <- step / 2
          }
        }
      }
      for (side in 1:2) {
        s <- rep_len(sup_side(b$support, side), n)
        near <- e[is.finite(s[e]) & abs(x[e] - s[e]) < 1e-6 * pmax(1, abs(s[e]))]
        if (length(near) == 0) next
        width <- abs(rep_len(sup_side(b$support, 3 - side), n) - s)[near]
        width <- ifelse(is.finite(width), width, pmax(1, abs(s[near])))
        for (d in c(1e-4, 1e-3, 1e-2, 0.1, 0.5)) {
          got <- try_at(near, s[near] + (if (side == 1) d else -d) * width)
          out[near] <- out[near] + got
        }
      }
    }
    values[[b$var]][] <- x
    gap <- c(gap, stats::setNames(out, block_names(b, length(x))))
  }
  list(gap = gap, values = values)
}

# Where the condition on one element at a time is not enough: when the a of a * (theta - b) is at its lower
# bound 0, no move of b changes the likelihood, and when b is on the wrong side a does not want to leave 0
# either. So when elements at a bound take away the slope of other parameters, try to move them together: the
# elements at the bound go a little inwards, those parameters search for their maximum again there, and if the
# objective is higher, continue from there. First try all together, and if it is not higher, one by one. How far
# to go depends on the size of the parameter, see below. Returns list(state, names), or NULL when there is no better
# point
leave_bound <- function(cm, setup, blocks, state, evaluate, min_gain, max_alone = 30) {
  usable <- Filter(\(b) b$update %in% grid_updates && length(b$mvn_children) == 0 && b$n_elem > 0, blocks)
  is_open <- \(b) all(sup_open(b$support))
  sizes <- setup$param_size %||% param_sizes(cm)$size
  edges <- list()
  for (b in Filter(Negate(is_open), usable)) {
    x <- as.numeric(state$values[[b$var]])
    start <- as.numeric(cm$values[[b$var]])
    for (side in 1:2) {
      s <- rep_len(sup_side(b$support, side), b$n_elem)
      has <- is.finite(s)
      if (!any(has)) next
      far <- abs(x - s)
      # The size follows the data and the model (R/scale.R), not the current values of the other elements: when one
      # item has a very large slope, the other items are still inside the range
      ref <- pmax(sizes[[b$var]], stats::median(abs(start - s)[has]))
      ref <- pmin(ref, abs(rep_len(sup_side(b$support, 3 - side), b$n_elem) - s) / 2)
      e <- which(has & far < 1e-3 * ref & rep_len(b$free %||% TRUE, b$n_elem))
      if (length(e) > 0) {
        edges[[length(edges) + 1]] <- data.frame(var = b$var, elem = e, bound = s[e], ref = (if (side == 1) ref else -ref)[e])
      }
    }
  }
  if (length(edges) == 0) return(NULL)
  edges <- do.call(rbind, edges)
  put <- function(values, edge, frac) {
    for (i in seq_len(nrow(edge))) values[[edge$var[i]]][edge$elem[i]] <- edge$bound[i] + frac * edge$ref[i]
    values
  }
  # Elements that the likelihood does not look at at all when at the bound (the prior does not count)
  near <- put(state$values, edges, 0)
  no_prior <- setup
  no_prior$use_prior <- FALSE
  decls <- unlist(lapply(usable[unique(edges$var)], child_decls))
  lost <- Filter(\(b) {
    if (!is_open(b) || !any(child_decls(b) %in% decls)) return(FALSE)
    f <- function(x) {
      v <- near
      v[[b$var]][] <- x
      if (is.null(b$unit)) expected_block_target(cm, no_prior, b, v, cm_weights(state)) else expected_unit_target(cm, no_prior, b, v, cm_weights(state))
    }
    x <- as.numeric(near[[b$var]])
    f0 <- f(x)
    any(abs(f(x + 0.5 * pmax(b$size %||% 1, abs(x))) - f0) <= 1e-10 * (1 + abs(f0)))
  }, usable)
  if (length(lost) == 0) return(NULL)
  setup$sizes <- new.env(parent = emptyenv())
  # When the a of a * (theta - b) shrinks to 0, b can run to 1e15 (their product does not change). Differences
  # cannot measure anything there, so start from the original size
  from <- state$values
  for (b in lost) {
    x <- as.numeric(from[[b$var]])
    away <- abs(x) > 1e3 * pmax(b$size %||% 1, abs(as.numeric(cm$values[[b$var]])))
    from[[b$var]][away] <- as.numeric(cm$values[[b$var]])[away]
  }
  try_edges <- function(edge) {
    best <- NULL
    for (frac in c(0.1, 0.5)) {
      v <- put(from, edge, frac)
      for (k in 1:4) for (b in lost) v <- enforce_fixed(cm, cm_newton(cm, setup, b, v, cm_weights(state), n_steps = 5))
      new <- evaluate(v)
      if (is.finite(new$objective) && new$objective > (best$objective %||% (state$objective + min_gain))) best <- new
    }
    best
  }
  best <- try_edges(edges)
  if (is.null(best) && nrow(edges) > 1 && nrow(edges) <= max_alone) {
    for (i in seq_len(nrow(edges))) {
      best <- try_edges(edges[i, ])
      if (!is.null(best)) break
    }
  }
  if (is.null(best)) return(NULL)
  list(state = best, names = unique(unlist(lapply(seq_len(nrow(edges)), \(i) block_names(blocks[[edges$var[i]]])[edges$elem[i]]))))
}

# How many times each row of every declaration in the objective is counted. The child declarations of the
# integration variable are summed by unit, and rows that read no unit would be left out
ecm_rows_used <- function(cm, setup) {
  decls <- unique(c(setup$latent_decls, vapply(setup$prior_list, `[[`, integer(1), "decl"),
    if (isTRUE(setup$discrete)) setup$latent_prior, setup$other_decls))
  out <- do.call(rbind, lapply(decls, \(k) {
    n <- cm$ir$decls[[k]]$n_rows
    used <- 0
    for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
      if (ch$decl != k || (isTRUE(setup$discrete) && k %in% setup$latent_prior)) next
      each <- (row_freq(setup, k) %||% rep(1, n)) * (if (is.null(setup$freq)) 1 else setup$freq[ch$elem])
      used <- used + sum(each[!is.na(ch$elem)])
    }
    if (k %in% setup$other_decls) used <- used + n
    if (isTRUE(setup$discrete) && k == setup$latent_prior) used <- used + length(setup$latent_prior_elem)
    data.frame(decl = k, target = cm$ir$decls[[k]]$target, times = as.numeric(setup$n_rows_full[k] %||% n), used = used)
  }))
  out
}

went_down <- function(old, new) is.finite(old$objective) && !isTRUE(new$objective >= old$objective - 1e-6 * (1 + abs(old$objective)))

ecm_plain <- function(state, step, max_iter, tol, pack, jump = NULL, stale = \(state) FALSE,
                      settle = \(state) NULL, degenerate = \(old, new) FALSE) {
  trace <- state$objective
  converged <- moved <- FALSE
  not_stationary <- character()
  tries <- 0
  history <- list()
  for (it in seq_len(max_iter)) {
    # The objective is never a finite number: the starting values are too far off, and a longer run will not change
    # that
    if (it > 10 && !any(is.finite(trace))) break
    new <- step(state)
    trace <- c(trace, new$objective)
    history <- c(utils::tail(history, 20), list(pack(new$values)))
    if (!is.null(jump) && it %% 25 == 0) {
      j <- jump(new, history)
      if (!is.null(j)) {
        new <- j
        trace[length(trace)] <- new$objective
        history <- list()
      }
    }
    # A standard deviation has shrunk to almost 0: the objective has only rounding error left or no upper bound, so
    # stop at the previous point
    if ((it %% 5 == 0 || went_down(state, new)) && degenerate(state, new)) {
      trace <- trace[-length(trace)]
      break
    }
    done <- is.finite(new$objective) && is.finite(state$objective) && abs(new$objective - state$objective) < tol
    state <- new
    moved <- stale(state)
    if (moved) break
    if (done) {
      left <- settle(state)
      converged <- is.null(left)
      tries <- tries + 1
      if (converged || is.null(left$state) || tries > 20) {
        not_stationary <- left$names
        break
      }
      state <- left$state
      trace <- c(trace, state$objective)
      history <- list()
    }
  }
  list(state = state, trace = trace, n_steps = length(trace) - 1, n_accepted = 0L, converged = converged,
    stale = moved, history = history, not_stationary = not_stationary)
}

# SQUAREM (Varadhan and Roland, 2008, S3 step length).
# s0 is x, s1 is F(x). Each round first computes s2 = F(F(x)), extrapolates to xa on the unbounded scale,
# and then runs one more step F(xa). F(xa) is accepted only when its objective is not lower than that of s2;
# otherwise the two ordinary ECM steps are kept.
# The trace records the objective of s1, so it does not go down.
ecm_squarem <- function(s0, step, evaluate, blocks, max_iter, tol, jump = NULL, stale = \(state) FALSE,
                        settle = \(state) NULL, degenerate = \(old, new) FALSE, keep_near = NULL) {
  not_stationary <- character()
  tries <- 0
  s1 <- step(s0)
  near <- if (!is.null(keep_near)) keep_near(s0, s1)
  if (!is.null(near)) s1 <- near
  trace <- c(s0$objective, s1$objective)
  n_steps <- 1L
  n_accepted <- 0L
  converged <- FALSE
  history <- list()
  moved <- stale(s1) || !is.null(near)
  for (it in seq_len(if (moved) 0 else max_iter)) {
    if (it > 10 && !any(is.finite(trace))) break
    s2 <- step(s1)
    n_steps <- n_steps + 1L
    near <- if (!is.null(keep_near)) keep_near(s1, s2)
    if (!is.null(near)) {
      s1 <- near
      trace <- c(trace, s1$objective)
      moved <- TRUE
      break
    }
    new_s0 <- s1
    new_s1 <- s2
    u0 <- ecm_pack(blocks, s0$values)
    u1 <- ecm_pack(blocks, s1$values)
    u2 <- ecm_pack(blocks, s2$values)
    # Elements on the boundary of the support (±Inf on the unbounded scale) are not extrapolated, they take the
    # value of s2 directly
    ok <- is.finite(u0) & is.finite(u1) & is.finite(u2)
    d1 <- (u1 - u0)[ok]
    d2 <- (u2 - 2 * u1 + u0)[ok]
    s_d1 <- sum(d1^2)
    s_d2 <- sum(d2^2)
    moved <- stale(s2)
    if (!moved && any(ok) && is.finite(s_d1) && is.finite(s_d2) && s_d2 > 0) {
      alpha <- min(-sqrt(s_d1 / s_d2), -1)
      # When the extrapolation reaches a place that the grid does not cover, the objective there cannot be trusted:
      # shorten the extrapolation (alpha = -1 is s2), at most four times
      for (try in 1:5) {
        ua <- u2
        ua[ok] <- u0[ok] - 2 * alpha * d1 + alpha^2 * d2
        sa <- tryCatch({
          xa <- evaluate(ecm_unpack(blocks, ua, s0$values))
          # A point where the objective is not finite has no weights for the next step
          if (is.finite(xa$objective)) list(x = xa, fx = if (stale(xa)) NULL else step(xa, trial = TRUE))
        }, error = function(e) NULL)
        if (!is.null(sa) && !is.null(sa$fx)) n_steps <- n_steps + 1L
        far <- !is.null(sa) && (is.null(sa$fx) || stale(sa$fx))
        if (!far || alpha > -1.2) break
        alpha <- (alpha - 1) / 2
      }
      if (far) sa <- NULL
      if (!moved && !is.null(sa) && is.finite(sa$fx$objective) && sa$fx$objective >= s2$objective) {
        new_s0 <- sa$x
        new_s1 <- sa$fx
        n_accepted <- n_accepted + 1L
      }
    }
    trace <- c(trace, new_s1$objective)
    history <- c(utils::tail(history, 20), list(ecm_pack(blocks, new_s1$values)))
    if (!moved && !is.null(jump) && it %% 25 == 0) {
      j <- jump(new_s1, history)
      if (!is.null(j)) {
        new_s0 <- j
        new_s1 <- step(j)
        n_steps <- n_steps + 1L
        trace[length(trace)] <- new_s1$objective
        history <- list()
        moved <- stale(new_s1)
      }
    }
    if ((it %% 5 == 0 || went_down(s1, new_s1)) && degenerate(s1, new_s1)) {
      trace <- trace[-length(trace)]
      break
    }
    done <- is.finite(new_s1$objective) && is.finite(s1$objective) && abs(new_s1$objective - s1$objective) < tol
    s0 <- new_s0
    s1 <- new_s1
    if (moved) break
    if (done) {
      left <- settle(s1)
      converged <- is.null(left)
      tries <- tries + 1
      if (converged || is.null(left$state) || tries > 20) {
        not_stationary <- left$names
        break
      }
      s0 <- left$state
      s1 <- step(s0)
      n_steps <- n_steps + 1L
      trace <- c(trace, s1$objective)
      history <- list()
      moved <- stale(s1)
      if (moved) break
    }
  }
  # Only part of the way was possible, with almost no gain: this means that it has stopped, so look at the
  # first-order condition
  if (moved && !is.null(near) && s1$objective - trace[1] < tol) {
    left <- settle(s1)
    converged <- is.null(left)
    not_stationary <- left$names %||% character()
    moved <- FALSE
  }
  list(state = s1, trace = trace, n_steps = n_steps, n_accepted = n_accepted, converged = converged,
    stale = moved, history = history, not_stationary = not_stationary)
}

# Conversion between the values of the blocks and the vector on the unbounded scale (shared by SQUAREM, cond_se,
# marginal_frame and cond_check_ecm)
ecm_pack <- function(blocks, values, ordered_free = FALSE) {
  as.numeric(unlist(lapply(blocks, \(b) block_to_free(b, values[[b$var]], ordered_free = ordered_free)), use.names = FALSE))
}

ecm_unpack <- function(blocks, u, values, ordered_free = FALSE) {
  pos <- 0
  for (b in blocks) {
    if (b$update == "held") next
    n <- block_n_free(b)
    values[[b$var]][] <- block_from_free(b, u[pos + seq_len(n)], ordered_free = ordered_free)
    pos <- pos + n
  }
  values
}

# ---- Setup: integration variables, nodes, which declarations the objective contains ---

ecm_setup <- function(cm, plan, prior, n_nodes, adaptive = NULL, analytic = TRUE) {
  no_variational(cm)
  latent <- cm$latent$quadrature
  check_node_names(n_nodes, latent)
  enumerated <- cm$latent$sum
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  setup <- list(latent = NULL, params = cm$est_vars, latent_decls = integer(), weighted_decls = integer(),
    discrete = FALSE, shape_cache = new.env(parent = emptyenv()))
  for (v in latent) stop_truncated_latent(cm, v, defining_decl(cm, v)[1])
  # Several variables integrated together (eta1 and eta2 in SEM), or a one-dimensional normal whose prior depends
  # on parameters: joint integration, with the general adaptive grid
  # Several integration variables, a mix of enumerate() and quadrature(), and attribute matrices (joint discrete
  # blocks) go through joint integration
  joint_vars <- c(latent, enumerated)
  bf <- if (length(latent) == 2 && length(enumerated) == 0) bifactor_shape(cm, plan, latent) else NULL
  if (!is.null(bf)) {
    setup <- bifactor_setup(cm, plan, bf, setup, n_nodes)
    stoch <- setdiff(stoch, bf$priors)
    latent <- character()
  }
  if (length(joint_vars) > 1 && is.null(bf) ||
    any(vapply(enumerated, \(v) plan[[v]]$update == "discrete_joint", logical(1))) ||
    (length(latent) == 1 && (varying_normal_prior(cm, plan[[latent]]) || (isTRUE(adaptive) && moving_grid(cm, plan))))) {
    setup <- joint_latent_setup(cm, plan, joint_vars, setup, n_nodes, adaptive, analytic)
    stoch <- setdiff(stoch, vapply(setup$prior_list, `[[`, integer(1), "decl"))
    latent <- character()
    enumerated <- character()
  }
  if (length(enumerated) == 1) {
    # Integration by enumeration (|> enumerate()): the nodes are the values of the discrete variable, and the prior
    # weight of a node is its prior (it depends on the parameters and is recomputed every time the objective is
    # computed)
    lb <- plan[[enumerated]]
    if (lb$update != "discrete") {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", enumerated),
        call. = FALSE)
    }
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", enumerated),
        call. = FALSE)
    }
    ecm_memory_check(cm, length(cm$values[[enumerated]]), length(lb$levels), 1, child_decls(lb), classes = TRUE)
    setup$latent <- enumerated
    setup$discrete <- TRUE
    setup$prior_varies <- TRUE
    setup$nodes <- matrix(lb$levels)
    setup$latent_prior <- lb$prior_decl
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- c(setup$latent_decls, lb$prior_decl)
    setup$latent_prior_elem <- cm$elem_of_row[[lb$prior_decl]]
    setup$params <- setdiff(cm$est_vars, enumerated)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  if (length(latent) == 1 && plan[[latent]]$update == "mvnormal") {
    # Multivariate normal: the prior mean and covariance must be constant, and the nodes are the product
    # Gauss–Hermite grid m + A z (A A' = covariance)
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    pr <- mvn_prior(cm, lb$prior_decl, cm$values)
    # Whether the expressions of the mean and the covariance read estimated variables that are not fixed
    prior_args <- jaba.graph::ir_dist_args(cm$ir$decls[[lb$prior_decl]])
    reads_param <- expr_reads_free_est(cm, prior_args)
    constant <- !reads_param && pr$shared && nrow(unique(pr$mean)) == 1
    D <- lb$dim
    # Check the memory before the product grid is built (the grid itself, with n^D rows, may be very large)
    setup$kinks <- has_kinks(cm, child_decls(lb), latent)
    nn <- node_counts(n_nodes, stats::setNames(default_nodes(D, kinks = setup$kinks), latent), model_points(cm, latent))
    setup$n_nodes <- nn$n
    setup$n_nodes_user <- nn$user
    setup$n_nodes_base <- nn$base
    n_gh <- nn$n[[1]]
    ecm_memory_check(cm, lb$n_units, n_gh^D, D, child_decls(lb))
    gh <- gauss_hermite(n_gh)
    grid <- as.matrix(expand.grid(rep(list(gh$nodes), D)))
    logw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$weights), D)))))
    # The grid is placed on the prior at the starting values: the centre is the mean of the means, and A A' is the
    # covariance of the first person
    m0 <- colMeans(pr$mean)
    cov0 <- solve(pr$prec[[1]])
    A <- t(chol(cov0))
    setup$latent <- latent
    setup$nodes <- sweep(grid %*% t(A), 2, m0, "+")
    setup$log_prior_nodes <- logw
    setup$grid_z <- grid
    setup$cont_cols <- seq_len(D)
    setup$logw <- logw
    setup$latent_prior <- lb$prior_decl
    setup$latent_prior_elem <- seq_len(lb$n_units)
    if (!constant) {
      # The prior depends on parameters (for example Phi is estimated): the grid is fixed, and the prior weight of a
      # node becomes the multivariate normal density at the current parameters divided by the base density of the
      # grid, N(m0, cov0). The marginal target is then still a numerical approximation of the same integral, the M
      # step of Phi (second moments under the node weights) is exact, and ECM stays monotone
      setup$prior_varies <- TRUE
      setup$latent_prior <- lb$prior_decl
      setup$latent_prior_elem <- seq_len(lb$n_units)
      P0 <- solve(cov0)
      z <- sweep(setup$nodes, 2, m0)
      log_base <- 0.5 * as.numeric(determinant(P0)$modulus) - D / 2 * log(2 * pi) - 0.5 * rowSums((z %*% P0) * z)
      setup$log_prior_nodes <- logw - log_base
    }
    setup$n_units <- lb$n_units
    setup$unit_elems <- lb$unit_elems
    setup$parts <- stats::setNames(list(list(var = latent, cols = seq_len(D), unit_elems = lb$unit_elems,
      discrete = FALSE, block = lb)), latent)
    setup$prior_list <- list(list(decl = lb$prior_decl, unit = seq_len(lb$n_units)))
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- if (constant) setup$latent_decls else c(setup$latent_decls, lb$prior_decl)
    setup$latent_block <- lb
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  } else if (length(latent) == 1) {
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    a <- decl_args(cm, lb$prior_decl, cm$values)
    constant <- constant_normal_prior(cm, lb)
    # Integration only needs a normal prior; whether the conditional distribution is normal (can be drawn with PG)
    # does not matter: theta of ordinal responses is an MH block in Gibbs
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist == "dnorm" && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!normal_prior || !constant) {
      stop(sprintf("jaba: `%s` needs a normal prior with a constant mean and sd for quadrature", latent),
        call. = FALSE)
    }
    setup$kinks <- has_kinks(cm, child_decls(lb), latent)
    nn <- node_counts(n_nodes, stats::setNames(default_nodes(1, kinks = setup$kinks), latent), model_points(cm, latent))
    setup$n_nodes <- nn$n
    setup$n_nodes_user <- nn$user
    setup$n_nodes_base <- nn$base
    ecm_memory_check(cm, length(cm$values[[latent]]), nn$n[[1]], 1, child_decls(lb))
    gh <- gauss_hermite(nn$n[[1]])
    setup$latent <- latent
    setup$nodes <- matrix(a$mean[1] + a$sd[1] * gh$nodes)
    setup$log_prior_nodes <- log(gh$weights)
    setup$z_nodes <- matrix(gh$nodes)
    setup$can_move <- moving_grid(cm, plan)
    setup$cont_cols <- 1L
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- setup$latent_decls
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  other <- setdiff(stoch, setup$latent_decls)
  if (prior == "ml") {
    targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
    other <- other[!targets %in% cm$est_vars]
  }
  setup$other_decls <- other
  check_unit_rows(cm, setup)
  check_jumps(cm, setup$weighted_decls, setup$latent)
  setup$use_prior <- prior == "map"
  setup$active_decls <- union(setup$weighted_decls, setup$other_decls)
  setup$has_discrete <- isTRUE(setup$discrete) || length(setup$disc_cols) > 0
  discrete_params <- Filter(\(v) plan[[v]]$update %in% c("discrete", "discrete_joint"), setup$params)
  if (length(discrete_params) > 0) {
    stop(sprintf("jaba: ECM needs the discrete variable `%s` integrated out with |> enumerate()", discrete_params[1]),
      call. = FALSE)
  }
  laplace_setup(cm, plan, setup)
}

# The integration is done unit by unit (person by person), so each row of a child declaration must read exactly
# one unit. With two or more (theta[p1] - theta[p2], theta[1:N], the classes of two persons) the likelihood
# cannot be split into a product over units, and these rows would be left out: stop before computing anything
check_unit_rows <- function(cm, setup) {
  for (ch in setup$latent_children) {
    bad <- which(is.na(ch$elem))
    if (length(bad) == 0) next
    d <- cm$ir$decls[[ch$decl]]
    vars <- intersect(setup$latent, all.vars(d$rhs))
    v <- vars[vapply(vars, \(w) anyDuplicated(var_reads(cm, w)$row[cm$ir$row_decl[var_reads(cm, w)$row] == ch$decl]) > 0, logical(1))][1]
    if (is.na(v)) v <- vars[1]
    # The whole variable is written as theta[1:N]: most likely each row was meant to read its own element
    whole <- all(vapply(index_calls(d$rhs, v), \(e) length(e) == 3 && !any(all.vars(e[[3]]) %in% d$index_names), logical(1)))
    stop(sprintf("jaba: %d of %d rows of `%s` read more than one element of `%s`, which is integrated one element at a time. ",
      length(bad), d$n_rows, d$target, v),
      if (!whole && length(dim(cm$values[[v]])) == 2) sprintf(paste0("If the rows of `%s` are persons, write each column as ",
        "its own variable, like %s1 ~ normal(0, 1, dim = N) |> quadrature(), or the whole row with multi_normal(). "), v, v),
      if (whole) sprintf("If every row has its own element, write `%s` without the index, or `%s[id]` with a data vector `id`. ", v, v),
      sprintf("If a row depends on several elements (like %s[p1] - %s[p2]), use gibbs() or the package jaba.torch", v, v),
      call. = FALSE)
  }
  invisible()
}

# Keeps only the child declarations that really appear in the objective (for example, with prior = "ml" the
# child declarations of the hyperpriors are removed, so that the E step and the CM steps have exactly the same
# target)
ecm_filter_block <- function(b, setup) {
  if (is.null(setup$active_decls)) return(b)
  b$children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$children)
  b$mvn_children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$mvn_children)
  b
}

# Numbers of the child declarations of a block
child_decls <- function(lb) vapply(lb$children, `[[`, integer(1), "decl")

# The mean or standard deviation of a one-dimensional normal prior varies with persons or parameters (multiple
# groups, latent regression). The conditional distribution need not be normal: theta of polytomous items is an MH
# block in Gibbs and takes the same path when it is integrated
varying_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  lb$update %in% c("normal", "mh") && d$dist == "dnorm" && !d$truncated && !constant_normal_prior(cm, lb)
}

# One-dimensional normal with a constant prior, and a likelihood without kinks: the grid can follow each person
default_adaptive <- function(cm, plan) {
  if (moving_grid(cm, plan)) TRUE
}

moving_grid <- function(cm, plan) {
  if (length(cm$latent$quadrature) != 1 || length(cm$latent$sum) > 0) return(FALSE)
  lb <- plan[[cm$latent$quadrature]]
  lb$update %in% c("normal", "mh") && length(lb$mvn_children) == 0 && !has_kinks(cm, child_decls(lb), lb$var) && constant_normal_prior(cm, lb)
}

# Are the mean and standard deviation of a one-dimensional normal prior constant? The expression reads no variable that is
# estimated, and the value is the same for every person
constant_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  if (d$dist != "dnorm" || isTRUE(d$truncated)) return(FALSE)
  da <- jaba.graph::ir_dist_args(d)
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  length(unique(a$mean)) == 1L && length(unique(a$sd)) == 1L
}

# ---- Joint integration: several variables on the same set of units (persons) -------------

# Maps the elements of each integration variable to units: element i of a one-dimensional normal is person i, a
# multivariate normal uses the unit_elems of the block.
# In every declaration that reads integration variables, each row belongs to one person (the same person when it
# reads several of them). The prior declarations (including those that read other integration variables, for
# example eta2 ~ normal(beta * eta1, ...)) go into prior_list; the prior weight of each node is the sum of their
# log densities and changes with the parameters
joint_latent_setup <- function(cm, plan, latent, setup, n_nodes, adaptive = NULL, analytic = TRUE) {
  parts <- list()
  col <- 0
  n_units <- NULL
  unit_of <- list()
  discrete_vars <- cm$latent$sum
  for (v in latent) {
    lb <- plan[[v]]
    is_disc <- v %in% discrete_vars
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", v),
        call. = FALSE)
    }
    if (is_disc && !lb$update %in% c("discrete", "discrete_joint")) {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", v),
        call. = FALSE)
    }
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist %in% c("dnorm", "dmnorm") && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!is_disc && !(lb$update %in% c("normal", "mvnormal") || (lb$update == "mh" && normal_prior))) {
      stop(sprintf("jaba: `%s` is marked quadrature() but is not a normal or multi_normal variable. Use gibbs() for this model", v),
        call. = FALSE)
    }
    if (lb$update == "normal" && cm$ir$decls[[lb$prior_decl]]$truncated) {
      stop(sprintf("jaba: quadrature() needs an untruncated prior for `%s`", v), call. = FALSE)
    }
    ue <- if (lb$update %in% c("mvnormal", "discrete_joint")) lb$unit_elems else matrix(seq_len(lb$n_elem))
    if (!is.null(n_units) && nrow(ue) != n_units) {
      stop_unit_mismatch(cm, names(unit_of)[length(unit_of)], n_units, v, nrow(ue))
    }
    n_units <- nrow(ue)
    u <- integer(length(cm$values[[v]]))
    u[as.vector(ue)] <- rep(seq_len(n_units), ncol(ue))
    unit_of[[v]] <- u
    parts[[v]] <- list(var = v, cols = col + seq_len(ncol(ue)), unit_elems = ue, discrete = is_disc,
      levels = lb$levels, block = lb)
    col <- col + ncol(ue)
  }
  # The person of each row of each declaration
  row_unit <- list()
  put <- function(k, units) {
    key <- as.character(k)
    old <- row_unit[[key]] %||% rep(NA_integer_, cm$ir$decls[[k]]$n_rows)
    clash <- !is.na(old) & !is.na(units) & old != units
    if (any(clash)) {
      stop(sprintf("jaba: a row of `%s` reads different persons of the integrated variables", cm$ir$decls[[k]]$target),
        call. = FALSE)
    }
    old[is.na(old)] <- units[is.na(old)]
    row_unit[[key]] <<- old
  }
  priors <- integer()
  for (v in latent) {
    lb <- plan[[v]]
    priors <- c(priors, lb$prior_decl)
    put(lb$prior_decl, if (lb$update == "mvnormal") seq_len(n_units) else unit_of[[v]][cm$elem_of_row[[lb$prior_decl]]])
    for (ch in lb$children) {
      if (isTRUE(ch$dynamic)) stop("jaba: integrated variables cannot be read through a class index", call. = FALSE)
      e <- if (lb$update %in% c("mvnormal", "discrete_joint")) ch$unit else unit_of[[v]][ch$elem]
      put(ch$decl, e)
    }
  }
  kids <- setdiff(as.integer(names(row_unit)), priors)
  D <- col
  disc_cols <- unlist(lapply(Filter(\(p) p$discrete, parts), `[[`, "cols"))
  cont_cols <- setdiff(seq_len(D), disc_cols)
  if (length(cont_cols) > 0) {
    setup$kinks <- has_kinks(cm, c(kids, priors), names(Filter(\(p) !p$discrete, parts)))
    moves <- !isFALSE(adaptive) && length(disc_cols) == 0 && !setup$kinks
    # Variables that are normal given the other integration variables (speed) come last: with a grid that follows
    # each person, 3 nodes are exact
    exact <- if (moves && analytic) normal_given_rest(cm, parts, c(kids, priors)) else character()
    vars <- names(Filter(\(p) !p$discrete, parts))
    if (length(exact) == length(vars)) exact <- exact[-1]
    k <- length(cont_cols) - length(exact)
    default <- stats::setNames(ifelse(vars %in% exact, 3L, default_nodes(k, moves, setup$kinks)), vars)
    nn <- node_counts(n_nodes, default, model_points(cm, vars))
    setup$n_nodes <- nn$n
    setup$n_nodes_user <- nn$user
    setup$n_nodes_base <- nn$base
    setup$exact_vars <- exact
    setup$grid_order <- order(unlist(lapply(parts, \(p) rep(p$var %in% exact, length(p$cols)))))
    gh <- lapply(nn$n, gauss_hermite)
  }
  setup$joint <- TRUE
  setup$latent <- latent
  setup$parts <- parts
  setup$n_units <- n_units
  setup$row_unit <- row_unit
  setup$prior_list <- lapply(priors, \(k) list(decl = k, unit = row_unit[[as.character(k)]]))
  setup$latent_children <- lapply(kids, \(k) list(decl = k, elem = row_unit[[as.character(k)]]))
  setup$latent_decls <- kids
  setup$weighted_decls <- c(kids, priors)
  # Grid: the continuous dimensions are standard Gauss–Hermite z, the discrete dimensions are the values
  # themselves. The weights of the continuous part are the GH weights
  axes <- vector("list", D)
  wax <- vector("list", D)
  for (p in parts) for (j in seq_along(p$cols)) {
    axes[[p$cols[j]]] <- if (p$discrete) p$levels else gh[[p$var]]$nodes
    wax[[p$cols[j]]] <- if (p$discrete) rep(1, length(p$levels)) else gh[[p$var]]$weights
  }
  # Check the memory before the product grid is built
  ecm_memory_check(cm, n_units, prod(as.numeric(lengths(axes))), D, kids)
  setup$grid_z <- as.matrix(expand.grid(axes))
  setup$logw <- rowSums(log(as.matrix(expand.grid(wax))))
  setup$nodes <- setup$grid_z
  setup$disc_cols <- disc_cols
  setup$cont_cols <- cont_cols
  setup$prior_varies <- TRUE
  setup$prior_known <- length(latent) == 1 && constant_normal_prior(cm, plan[[latent]])
  setup$params <- setdiff(cm$est_vars, latent)
  fixed_joint_nodes(cm, setup)
}

# Fixed nodes when there is no adaptation: the continuous part is placed on the prior at the starting values
# (one-dimensional normal: mean of the means and of the standard deviations; multivariate normal: mean and
# covariance of the first person), and the prior weight of a node = GH weight − base density (the prior
# declarations are added separately)
fixed_joint_nodes <- function(cm, setup) {
  X <- setup$grid_z
  log_base <- numeric(nrow(X))
  for (p in setup$parts) {
    if (p$discrete) next
    lb <- p$block
    Z <- X[, p$cols, drop = FALSE]
    if (lb$update == "mvnormal") {
      pr <- mvn_prior(cm, lb$prior_decl, cm$values)
      m0 <- pr$mean[1, ]
      A <- inverse_root(pr$prec[[1]])
    } else {
      a <- decl_args(cm, lb$prior_decl, cm$values)
      m0 <- mean(a$mean)
      A <- matrix(mean(a$sd))
    }
    X[, p$cols] <- sweep(Z %*% t(A), 2, m0, "+")
    log_base <- log_base - sum(log(diag(A))) - ncol(Z) / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  n <- setup$n_units
  setup$node_array <- array(rep(X, each = n), c(n, nrow(X), ncol(X)))
  setup$log_prior_nodes <- setup$logw - log_base
  setup
}

# Log joint density of each person (child declarations plus prior declarations, summed by person)
unit_logjoint <- function(cm, setup, values) {
  n <- setup$n_units
  out <- numeric(n)
  for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
    rows <- !is.na(ch$elem)
    out <- out + sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows], ch$elem[rows], n)
  }
  out
}

# Values of the joint integration variables (persons × dimensions)
get_joint <- function(setup, values) {
  X <- matrix(0, setup$n_units, length(unlist(lapply(setup$parts, `[[`, "cols"))))
  for (p in setup$parts) X[, p$cols] <- matrix(values[[p$var]][as.vector(p$unit_elems)], setup$n_units)
  X
}

set_joint <- function(setup, values, X) {
  if (!is.null(setup$scatter)) {
    # Collapsed (R/collapse.R): the rows that are kept may come from different persons of the same class, and all
    # these persons must have the value of the class
    values[[setup$latent]][setup$scatter$elem] <- X[setup$scatter$unit, 1]
    return(values)
  }
  for (p in setup$parts) values[[p$var]][as.vector(p$unit_elems)] <- as.vector(X[, p$cols, drop = FALSE])
  values
}

# Prior standard deviation of each dimension (given the other dimensions; the largest over the units)
latent_prior_sd <- function(cm, setup, values) {
  out <- numeric(ncol(setup$grid_z))
  for (p in setup$parts) {
    k <- p$block$prior_decl
    out[p$cols] <- if (p$discrete) 1 else if (p$block$update == "mvnormal") {
      do.call(pmax, lapply(mvn_prior(cm, k, values)$prec, \(P) 1 / sqrt(diag(P))))
    } else max(decl_args(cm, k, values)$sd)
  }
  out[!is.finite(out) | out <= 0] <- 1
  out
}

# General adaptive quadrature: the conditional mode of each person is found by a numerical Newton's method
# (gradient and Hessian from central differences, all persons computed together), and the curvature is the
# negative Hessian at the mode. The grid is placed at mu_i + A_i z, as in adapt_setup().
# The whole computation is done on X / S, where S is the conditional standard deviation of each person and
# dimension (starting from the prior standard deviation, then updated by the curvature): the step length of the
# differences, the lower limit of the curvature and the stopping threshold are all relative to S, so they do not
# depend on the units of the data
# target: replaces the target of each person (X is persons × dimensions), used by the tests to compare with the
# numerical method
adapt_setup_numeric <- function(cm, setup, values, max_newton = 50, h = 1e-3, target = NULL) {
  X <- get_joint(setup, values)
  n <- nrow(X)
  D <- ncol(X)
  fast <- if (is.null(target)) place_concave(cm, setup, values, X)
  if (!is.null(fast)) return(placed_setup(cm, setup, values, fast$nodes, fast$log_base))
  S0 <- S <- matrix(rep(latent_prior_sd(cm, setup, values), each = n), n)
  f <- target %||% function(X) unit_logjoint(cm, setup, set_joint(setup, values, X))
  derivs <- function(X) {
    f0 <- f(X)
    g <- matrix(0, n, D)
    H <- array(0, c(n, D, D))
    fp <- fm <- matrix(0, n, D)
    for (j in seq_len(D)) {
      E <- matrix(0, n, D)
      E[, j] <- h * S[, j]
      fp[, j] <- f(X + E)
      fm[, j] <- f(X - E)
      g[, j] <- (fp[, j] - fm[, j]) / (2 * h)
      H[, j, j] <- (fp[, j] - 2 * f0 + fm[, j]) / h^2
    }
    for (j in seq_len(D)) for (k in seq_len(D)) {
      if (k <= j) next
      E <- F <- matrix(0, n, D)
      E[, j] <- F[, j] <- h * S[, j]
      E[, k] <- h * S[, k]
      F[, k] <- -E[, k]
      H[, j, k] <- H[, k, j] <- (f(X + E) - f(X + F) - f(X - F) + f(X - E)) / (4 * h^2)
    }
    list(f = f0, g = g, H = H)
  }
  # Inverse of the negative Hessian. Computed from the eigenvalues, so it also works when the scales differ a lot
  # (a standard deviation close to 0)
  inv_neg_hess <- function(H, i) {
    M <- -matrix(H[i, , ], D)
    M <- (M + t(M)) / 2
    ev <- eigen(M, symmetric = TRUE)
    ev$vectors %*% (t(ev$vectors) / pmax(ev$values, 1e-6))
  }
  for (it in seq_len(max_newton)) {
    d <- derivs(X)
    curv <- vapply(seq_len(D), \(j) -d$H[, j, j], numeric(n))
    # The step was too long and went to a place with density 0: make it smaller and compute again
    d$g[!is.finite(d$g)] <- 0
    d$H[!is.finite(d$H)] <- 0
    step <- if (D == 1) {
      matrix(d$g[, 1] / pmax(-d$H[, 1, 1], 1e-6), n)
    } else {
      matrix(t(vapply(seq_len(n), \(i) inv_neg_hess(d$H, i) %*% d$g[i, ], numeric(D))), n)
    }
    # Step halving is done separately for each person, and only steps that do not go down are accepted
    todo <- rep(TRUE, n)
    for (halving in 1:30) {
      Xn <- X
      Xn[todo, ] <- X[todo, ] + step[todo, ] * S[todo, ]
      fn <- f(Xn)
      ok <- todo & is.finite(fn) & fn >= d$f - 1e-12
      X[ok, ] <- Xn[ok, ]
      todo <- todo & !ok
      if (!any(todo)) break
      step[todo, ] <- step[todo, ] / 2
    }
    old <- S
    S[] <- ifelse(is.finite(curv), pmin(S0, S / sqrt(pmax(curv, 1e-6))), S / 30)
    if (max(abs(step)) < 1e-8 && max(abs(log(S / old))) < 1) break
  }
  # The differences reach a place with density 0 (the correlation of two dimensions is close to 1): make the step
  # length of that person smaller and compute again
  for (try in 1:8) {
    d <- derivs(X)
    bad <- rowSums(!is.finite(d$H)) > 0
    if (!any(bad)) break
    S[bad, ] <- S[bad, ] / 10
  }
  d$H[!is.finite(d$H)] <- 0
  Z <- setup$grid_z
  Q <- nrow(Z)
  o <- setup$grid_order %||% seq_len(D)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  if (D == 1) {
    # One dimension: the scale of each person is the inverse square root of the curvature, no matrix has to be
    # factorised person by person
    # When the likelihood is not log-concave (guessing parameters) the curvature at the mode may be too small, so
    # the scale is at most twice the prior standard deviation
    scale <- pmin(S[, 1] / sqrt(pmax(-d$H[, 1, 1], 1e-6)), scale_cap(cm, setup, values))
    arr[, , 1] <- X[, 1] + outer(scale, Z[, 1])
    log_base[] <- outer(-log(scale) - 0.5 * log(2 * pi), 0.5 * Z[, 1]^2, "-")
  } else for (i in seq_len(n)) {
    # o is the order of the dimensions: the later dimensions have their nodes on the conditional distribution given
    # the earlier ones
    # Factorise on the scale of S first and multiply back: with a standard deviation as small as 1e-160 the square
    # is 0 in floating point
    A <- matrix(0, D, D)
    A[o, o] <- S[i, o] * lower_root(inv_neg_hess(d$H, i)[o, o])
    arr[i, , ] <- sweep(Z %*% t(A), 2, X[i, ], "+")
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  # A standard deviation too small for floating point (below 1e-308): only rounding error is left of the density,
  # and the objective is taken as -Inf, the same as when the standard deviation is 0
  if (any(S0 < .Machine$double.xmin)) log_base[] <- Inf
  placed_setup(cm, setup, values, arr, log_base)
}

# Puts the nodes and the base density into setup
placed_setup <- function(cm, setup, values, arr, log_base) {
  setup$node_array <- arr
  setup$log_prior_nodes <- rep(setup$logw, each = nrow(log_base)) - log_base
  # When the prior is constant, the prior density at the nodes is computed in advance and need not be recomputed
  # in every E step
  setup$prior_varies <- !isTRUE(setup$prior_known)
  if (isTRUE(setup$prior_known)) {
    a <- decl_args(cm, setup$prior_list[[1]]$decl, values)
    setup$log_prior_nodes <- setup$log_prior_nodes + stats::dnorm(arr[, , 1], a$mean[1], a$sd[1], log = TRUE)
  }
  if (!is.null(setup$prior_list)) {
    setup$weighted_decls <- unique(c(setup$weighted_decls, vapply(setup$prior_list, `[[`, integer(1), "decl")))
    setup$active_decls <- c(union(setup$weighted_decls, setup$other_decls), setup$laplace$priors)
  }
  setup
}

# Cholesky factor of V (lower triangular). When the standard deviation of an integration variable is close to 0,
# V is almost degenerate and is padded until it can just be factorised;
# such fits are stopped by zero_scales() and sunk_scales()
lower_root <- function(V) {
  A <- tryCatch(t(chol(V)), error = function(e) NULL)
  if (!is.null(A)) return(A)
  s <- sqrt(pmax(diag(V), .Machine$double.xmin))
  C <- V / outer(s, s)
  C[!is.finite(C)] <- 0
  for (add in 10^(-14:0)) {
    A <- tryCatch(t(chol(C + diag(add, nrow(C)))), error = function(e) NULL)
    if (!is.null(A)) return(s * A)
  }
  diag(s)
}

# Upper limit of the scale of a one-dimensional adaptive grid: twice the prior standard deviation, one value per
# unit
scale_cap <- function(cm, setup, values) {
  p <- setup$prior_list[[1]]
  sd <- rep_len(decl_args(cm, p$decl, values)$sd, length(p$unit))
  out <- rep(Inf, setup$n_units)
  out[p$unit] <- ifelse(is.finite(sd) & sd > 0, 2 * sd, Inf)
  out
}

# Gauss-Hermite nodes and weights for the standard normal
gauss_hermite <- function(n) statmod::gauss.quad.prob(n, "normal")

# Log-likelihood of each person at each node (elements of the integration variable × nodes)
node_loglik <- function(cm, setup, values) {
  n <- latent_n(setup, values)
  if (affine_available(setup)) {
    # Affine fast path (R/affine.R); child declarations for which it does not apply go back, one by one, to
    # full-column evaluation or to the loop over the nodes
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- affine_loglik(cm, setup, ch$decl, values, ch$elem)
      if (is.null(ll)) ll <- child_loglik_nodes(cm, setup, ch, values, n)
      out <- out + ll
    }
    return(out)
  }
  if (!is.null(stacked_of(setup))) {
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (is.null(ll)) {
        out <- NULL
        break
      }
      rows <- !is.na(ch$elem)
      out <- out + sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n)
    }
    if (!is.null(out)) return(out)
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    for (ch in setup$latent_children) {
      rows <- !is.na(ch$elem)
      ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows]
      out[, q] <- out[, q] + sum_by(ll, ch$elem[rows], n)
    }
  }
  out
}

# Log-likelihood of one child declaration by units × nodes (full-column evaluation, or node by node when that is
# not possible)
child_loglik_nodes <- function(cm, setup, ch, values, n) {
  rows <- !is.na(ch$elem)
  if (!is.null(stacked_of(setup))) {
    ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
    if (!is.null(ll)) return(sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n))
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    vq <- set_node(setup, values, q)
    out[, q] <- sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, vq))[rows], ch$elem[rows], n)
  }
  out
}

# Sets the integration variable to node q (every element or every unit to the same node). setup$nodes is
# nodes × dimensions
set_node <- function(setup, values, q) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, matrix(setup$node_array[, q, ], setup$n_units)))
  if (!is.null(setup$scatter)) {
    values[[setup$latent]][setup$scatter$elem] <- setup$nodes[q, 1]
  } else if (!is.null(setup$node_array)) {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- as.vector(setup$node_array[, q, ])
  } else if (is.null(setup$unit_elems)) {
    values[[setup$latent]][] <- setup$nodes[q, 1]
  } else {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- rep(setup$nodes[q, ], each = setup$n_units)
  }
  values
}

# Value of the integration variable of each person at each node (persons × nodes × dimensions)
node_values <- function(setup, n) {
  if (!is.null(setup$node_array)) return(setup$node_array)
  array(rep(setup$nodes, each = n), c(n, nrow(setup$nodes), ncol(setup$nodes)))
}

# Adaptive quadrature (the method of Pinheiro and Bates 1995): the grid of each person becomes mu_i + A_i z,
# where mu_i is the conditional mode of the integration variable at the current parameters and A_i A_i' is the
# inverse of the negative Hessian there. The mode is found by iterating the conditional distribution of the
# multivariate normal block (logit uses the Pólya–Gamma expectation, a monotone MM step), and the curvature uses
# the true Hessian (logit: size p (1 - p)). The prior weight of a node becomes the prior density divided by
# N(mu_i, S_i)
adapt_setup <- function(cm, setup, values, max_newton = 100) {
  lb <- setup$latent_block
  U <- lb$unit_elems
  D <- lb$dim
  n <- lb$n_units
  decl_names <- vapply(lb$children, \(ch) as.character(ch$decl), "")
  solve_units <- function(part) t(vapply(seq_len(n), \(i) {
    Q <- part$Q[, , i]
    tryCatch(solve(Q, part$num[i, ]), error = \(e) drop(tcrossprod(inverse_root(Q)) %*% part$num[i, ]))
  }, numeric(D)))
  for (it in seq_len(max_newton)) {
    aug <- stats::setNames(lapply(lb$children, \(ch) expected_aug(cm, ch$decl, values)), decl_names)
    x <- matrix(solve_units(mvn_conditional(cm, lb, values, aug, with_prior = TRUE)), n)
    change <- max(abs(x - matrix(values[[lb$var]][as.vector(U)], n)))
    values[[lb$var]][as.vector(U)] <- as.vector(x)
    if (change < 1e-8) break
  }
  part_fun <- function(ch) {
    k <- ch$decl
    fam <- cm$families[[k]]
    if (fam$type == "logit") {
      p <- stats::plogis(eval_decl(cm, k, fam$eta, values))
      return(child_mvn_part(cm, lb, ch, values, eval_decl(cm, k, fam$size, values) * p * (1 - p)))
    }
    if (fam$type == "probit") {
      y <- decl_target(cm, k, values)
      eta <- eval_decl(cm, k, fam$eta, values)
      s <- ifelse(y > 0.5, 1, -1)
      r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
      w <- ifelse(s * eta < -20, 1 / (eta^2 + 1), pmin(pmax(r * (r + s * eta), 0), 1))
      return(child_mvn_part(cm, lb, ch, values, numeric(), weight = w))
    }
    child_mvn_part(cm, lb, ch, values, NULL)
  }
  part <- mvn_conditional(cm, lb, values, NULL, with_prior = TRUE, part_fun = part_fun)
  Z <- setup$grid_z
  Q <- nrow(Z)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  for (i in seq_len(n)) {
    A <- inverse_root(part$Q[, , i])
    arr[i, , ] <- sweep(Z %*% t(A), 2, x[i, ], "+")
    # Log density of N(mu_i, S_i) at mu_i + A z: -log|A| - D/2 log(2 pi) - z'z / 2
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  setup$node_array <- arr
  setup$log_prior_nodes <- sweep(-log_base, 2, setup$logw, "+")
  setup$prior_varies <- TRUE
  setup
}

# Posterior mean of the integration variable for each unit (units × dimensions)
latent_posterior_mean <- function(setup, weights) {
  eta <- node_values(setup, nrow(weights))
  matrix(vapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]), numeric(nrow(weights))), nrow(weights))
}

latent_n <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# Log prior of each element of a discrete integration variable at each value (elements × values)
latent_log_prior <- function(cm, setup, values) {
  if (isTRUE(setup$joint)) {
    if (affine_available(setup)) {
      out <- matrix(0, setup$n_units, nrow(setup$grid_z))
      for (p in setup$prior_list) {
        ll <- affine_loglik(cm, setup, p$decl, values, p$unit)
        if (is.null(ll)) {
          out <- NULL
          break
        }
        out <- out + ll
      }
      if (!is.null(out)) return(out)
    }
    if (!is.null(stacked_of(setup))) {
      out <- matrix(0, setup$n_units, nrow(setup$grid_z))
      for (p in setup$prior_list) {
        ll <- decl_loglik_nodes(cm, setup, p$decl, values, stacked_of(setup))
        if (is.null(ll)) {
          out <- NULL
          break
        }
        rows <- !is.na(p$unit)
        out <- out + sum_by_nodes(ll[rows, , drop = FALSE], p$unit[rows], setup$n_units)
      }
      if (!is.null(out)) return(out)
    }
    out <- matrix(0, setup$n_units, nrow(setup$grid_z))
    for (q in seq_len(ncol(out))) {
      vq <- set_node(setup, values, q)
      for (p in setup$prior_list) {
        rows <- !is.na(p$unit)
        out[, q] <- out[, q] + sum_by(decl_loglik(cm, p$decl, vq)[rows], p$unit[rows], setup$n_units)
      }
    }
    return(out)
  }
  k <- setup$latent_prior
  e <- setup$latent_prior_elem
  out <- matrix(0, latent_n(setup, values), nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    out[e, q] <- decl_loglik(cm, k, values)
  }
  out
}

# Marginal objective and node weights
ecm_objective <- function(cm, setup, values) {
  if (!is.null(setup$laplace)) return(laplace_objective(cm, setup, values))
  other <- sum(vapply(setup$other_decls, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
  # ordered(): cutpoints that are not increasing are outside the parameter space
  for (v in names(cm$ordered)) {
    other <- other + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  if (is.null(setup$latent)) return(list(value = other, weights = NULL))
  joint <- node_loglik(cm, setup, values)
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, other))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- joint + rep(setup$log_prior_nodes, each = nrow(joint))
  }
  post <- .node_posterior(joint, TRUE)
  log_marginal <- post$log_marginal
  weights <- post$weights
  # Collapse of response patterns (R/collapse.R): each row is one pattern, multiplied by the number of persons.
  # The sums in the CM steps are all "quantity of the row × node weight", so multiplying the weights by the number
  # of persons is the same as summing over every person
  if (!is.null(setup$freq)) return(list(value = sum(setup$freq * log_marginal) + other, weights = weights * setup$freq))
  list(value = sum(log_marginal) + other, weights = weights)
}

# ---- CM step: normal blocks -----------------------------------------------------

pg_mean <- function(size, eta) {
  out <- size * tanh(eta / 2) / (2 * eta)
  small <- abs(eta) < 1e-6
  if (any(small)) out[small] <- (size / 4 + 0 * eta)[small]
  out
}

probit_latent_mean <- function(y, eta) {
  ratio_pos <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE))
  ratio_neg <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(-eta, log.p = TRUE))
  ifelse(y > 0.5, eta + ratio_pos, eta - ratio_neg)
}

# Expected value of the augmentation variables at the current values (logit: PG mean, probit: truncated normal
# mean)
expected_aug <- function(cm, k, values) {
  fam <- cm$families[[k]]
  eta <- eval_decl(cm, k, fam$eta, values)
  if (fam$type == "logit") return(pg_mean(eval_decl(cm, k, fam$size, values), eta))
  if (fam$type == "probit") return(probit_latent_mean(decl_target(cm, k, values), eta))
  NULL
}

# After a collapse one row stands for several (R/collapse.R): frequency of each row, divided by the number of
# persons in its class. NULL when nothing was collapsed
row_freq <- function(setup, k) setup$row_freq[[as.character(k)]]

# Quantity of each row (a vector, or a matrix of rows × nodes) multiplied by the frequency
freq_rows <- function(setup, k, x) {
  f <- row_freq(setup, k)
  if (is.null(f)) x else x * f
}

# Weight of each row of child declaration k at node q
node_weight <- function(setup, weights, k, q) freq_rows(setup, k, weights[latent_elem(setup, k), q])

# The element of the integration variable that each row of a child declaration reads (for the prior declaration
# of a discrete integration variable: the element that each row defines)
latent_elem <- function(setup, k) {
  if (isTRUE(setup$joint)) return(setup$row_unit[[as.character(k)]])
  if (isTRUE(setup$prior_varies) && k == setup$latent_prior) return(setup$latent_prior_elem)
  ch <- Filter(\(c) c$decl == k, setup$latent_children)
  ch[[1]]$elem
}

expected_prior_normal_part <- function(cm, setup, b, values, weights) {
  k <- b$prior_decl
  e <- cm$elem_of_row[[k]]
  rows <- latent_elem(setup, k)
  if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the enumerated variable", b$var), call. = FALSE)
  prec <- numeric(b$n_elem)
  num <- numeric(b$n_elem)
  for (q in seq_len(nrow(setup$nodes))) {
    a <- decl_args(cm, k, set_node(setup, values, q))
    w <- weights[rows, q]
    prec <- prec + sum_by(w / a$sd^2, e, b$n_elem)
    num <- num + sum_by(w * a$mean / a$sd^2, e, b$n_elem)
  }
  list(prec = prec, num = num)
}

# CM step of the Bayesian lasso (MAP): the child declarations give a quadratic lower bound of the expected
# target, -prec x^2 / 2 + num x (for PG and probit it is the lower bound of EM, for the normal it is exact).
# With the Laplace prior -|x - mu| / s added, the exact elementwise maximum is the soft threshold
# x = mu + S(num / prec - mu, 1 / (s prec)). The lower bound touches at the current value, so the target does
# not go down. Under ML the prior is not used, as in cm_normal()
cm_lasso <- function(cm, setup, b, values, weights) {
  if (!setup$use_prior) return(cm_normal(cm, setup, b, values, weights, with_prior = FALSE))
  part <- cm_normal(cm, setup, b, values, weights, with_prior = FALSE, part_only = TRUE)
  la <- laplace_args(cm, b, values)
  z <- part$num / part$prec - la$mu
  x <- la$mu + sign(z) * pmax(abs(z) - 1 / (la$s * part$prec), 0)
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

cm_normal <- function(cm, setup, b, values, weights, with_prior = setup$use_prior, part_only = FALSE) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    # The prior reads the integration variable (EMVS: lam ~ normal(0, sqrt(gam v1 + (1 - gam) v0)), gam enumerated):
    # the prior is part of the model, so ML needs it too, with the expectation over the nodes; the precision is
    # E[1 / sd^2]
    expected_prior_normal_part(cm, setup, b, values, weights)
  } else if (with_prior) {
    prior_normal_part(cm, b, values)
  } else {
    list(prec = numeric(b$n_elem), num = numeric(b$n_elem))
  }
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    if (on_latent) {
      p <- child_normal_part_affine(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    if (on_latent && !is.null(stacked_of(setup)) && !isTRUE(child$dynamic)) {
      p <- child_normal_part_nodes(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      aug <- expected_aug(cm, child$decl, values_q)
      p <- child_normal_part(cm, b, child, values_q, aug, weight = w)
      part$prec <- part$prec + p$prec
      part$num <- part$num + p$num
    }
  }
  # multi_normal child declarations (the mean reads this block): when the response is the integration variable and
  # the right-hand side contains no integration variable, the expected contribution needs only the posterior mean;
  # otherwise it is weighted over the nodes
  part <- add_mvn_mean_parts(cm, b, values, part, part_fun = \(child) {
    if (!child$decl %in% setup$weighted_decls) return(mvn_mean_part(cm, b, child, values))
    rhs_vars <- unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[child$decl]]), all.vars))
    if (child$target %in% setup$latent && is.null(setup$freq) && !any(rhs_vars %in% setup$latent)) {
      z <- latent_posterior_mean(setup, weights)
      if (isTRUE(setup$joint)) z <- z[, setup$parts[[child$target]]$cols, drop = FALSE]
      return(mvn_mean_part(cm, b, child, values, z = z))
    }
    total <- NULL
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, child$decl, q)
      p <- mvn_mean_part(cm, b, child, vq, weight = w)
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  })
  if (part_only) return(part)
  if (!is.null(part$Q)) {
    x0 <- as.numeric(values[[b$var]])
    # Elements fixed with fix() are taken as known
    free <- rep_len(b$free %||% TRUE, length(x0))
    x <- x0
    x[free] <- tryCatch(solve(part$Q[free, free, drop = FALSE], part$num[free] - part$Q[free, !free, drop = FALSE] %*% x0[!free]),
      error = function(e) x0[free])
    if (any(!is.finite(x))) x <- x0
    lo <- rep_len(sup_side(b$support, 1), length(x))
    hi <- rep_len(sup_side(b$support, 2), length(x))
    lo[!free] <- hi[!free] <- x0[!free]
    if (any(x < lo | x > hi)) x <- box_qp(part$Q, part$num, x0, lo, hi)
    values[[b$var]][] <- x
    return(values)
  }
  x <- part$num / part$prec
  x <- pmin(pmax(x, sup_side(b$support, 1)), sup_side(b$support, 2))
  # Elements for which the data give no information (for example b when a = 0) keep their original value, so they
  # do not lower the objective
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# Maximum of the quadratic -x'Qx / 2 + num'x with a range: exact maximum coordinate by coordinate, no step goes
# down. Clamping the unconstrained solution into the range does not give the maximum, and is sometimes even
# lower than before
box_qp <- function(Q, num, x, lo, hi, max_sweep = 500) {
  x <- pmin(pmax(x, lo), hi)
  for (it in seq_len(max_sweep)) {
    old <- x
    for (j in seq_along(x)) {
      if (Q[j, j] > 0) x[j] <- min(max((num[j] - sum(Q[j, -j] * x[-j])) / Q[j, j], lo[j]), hi[j])
    }
    if (max(abs(x - old)) <= 1e-12 * max(1, abs(x))) break
  }
  x
}

# ---- CM step: precision blocks (Gamma conjugate, exact maximum of the expected target) ---

# The expected target in x is (shape - 1) log x - rate x (map) or shape log x - rate x (ml);
# the shape and rate of the child declarations are expectations under the node weights. The mode is
# (shape - 1) / rate or shape / rate
cm_gamma <- function(cm, setup, b, values, weights) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    sh <- rt <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_gamma_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      sh <- sh + wq * pr$shape
      rt <- rt + wq * pr$rate
    }
    list(shape = sh, rate = rt)
  } else if (setup$use_prior) {
    prior_gamma_part(cm, b, values)
  } else {
    list(shape = numeric(b$n_elem), rate = numeric(b$n_elem))
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    fast <- if (on_latent) child_gamma_part_affine(cm, setup, b, child, values, weights)
    if (!is.null(fast)) {
      part$shape <- part$shape + fast$shape
      part$rate <- part$rate + fast$rate
    }
    n_q <- if (!is.null(fast)) 0 else if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_gamma_part(cm, b, child, values_q, weight = w)
      part$shape <- part$shape + p$shape
      part$rate <- part$rate + p$rate
    }
    x <- laplace_x(cm, setup, child$decl, values)
    if (!is.null(x)) {
      rows <- !is.na(child$elem)
      part$rate <- part$rate + sum_by(x[rows] / 2 * precision_coef(cm, b$var, child, values), child$elem[rows], b$n_elem)
    }
  }
  # gamma: the expected target of x is (shape - 1) log x - rate x (under ml shape log x - rate x)
  # invgamma: -(shape + 1) log x - rate / x (under ml -shape log x - rate / x)
  prior_term <- if (has_prior) 1 else 0
  x <- if (b$update == "gamma") (part$shape - prior_term) / part$rate else part$rate / (part$shape + prior_term)
  # When the mode is not inside (0, Inf) (too few data) the original value is kept, so the objective does not go
  # down because of it
  x <- ifelse(is.finite(x) & x > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# ---- CM step: Dirichlet and Beta blocks (exact maximum of the expected target) -----------

# Expected part of the child declarations: the child declarations of the integration variable (including the
# prior of a discrete integration variable) are computed once at each node and multiplied by the node weights
expected_parts <- function(cm, setup, b, values, weights, part_fun) {
  total <- NULL
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- part_fun(cm, b, child, values_q, weight = w)
      total <- if (is.null(total)) p else Map(`+`, total, p)
    }
  }
  total
}

# Dirichlet: the expected target is Σ (alpha_k - 1 + n_k) log w_k (under ml Σ n_k log w_k), the mode is
# w_k ∝ the numerator
cm_dirichlet <- function(cm, setup, b, values, weights) {
  counts <- expected_parts(cm, setup, b, values, weights, \(cm, b, child, values, weight) {
    list(n = child_dirichlet_part(cm, b, child, values, weight))
  })$n %||% numeric(b$n_elem)
  prior_term <- if (b$prior_decl %in% setup$weighted_decls) {
    rows <- latent_elem(setup, b$prior_decl)
    if (anyNA(rows) || length(rows) != 1) stop(sprintf("jaba: prior of `%s` cannot vary across multiple units", b$var), call. = FALSE)
    pr <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- pr + weights[rows, q] * (ddirch_alpha(cm, b$prior_decl, set_node(setup, values, q)) - 1)
    }
    pr
  } else if (setup$use_prior) {
    ddirch_alpha(cm, b$prior_decl, values) - 1
  } else {
    0
  }
  # Probability vectors fixed with fix() are not in rows, and the prior has no rows for them either
  fixed <- setdiff(seq_len(b$n_elem), unlist(simplex_rows(b)))
  prior_term <- replace(rep_len(prior_term, b$n_elem), fixed, 0)
  num <- counts + prior_term
  # alpha < 1 and the counts are too small: the density has no upper bound on the side of 0, so there is no mode
  if (any(prior_term < 0 & num <= 0)) {
    k <- which.min(num)
    stop(sprintf(paste0("jaba: the posterior of `%s` has no mode. Its dirichlet prior has alpha = %.3g, below 1, for component %d, ",
      "and the expected count there is %.3g, so the density goes up without limit as %s[%d] goes to 0. ",
      "Use alpha of at least 1, prior = \"ml\", or gibbs()"), b$var, prior_term[k] + 1, k, counts[k], b$var, k), call. = FALSE)
  }
  num <- pmax(num, 0)
  values[[b$var]][] <- simplex_normalize(b, num, values[[b$var]])
  values
}

# Beta: the expected target is (a - 1 + s) log p + (b - 1 + f) log(1 - p) (without the prior under ml), the mode
# is (a - 1 + s) / (a + b - 2 + s + f)
cm_beta <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, child_beta_part) %||%
    list(a = numeric(b$n_elem), b = numeric(b$n_elem))
  if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_beta_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      part$a <- part$a + wq * (pr$a - 1)
      part$b <- part$b + wq * (pr$b - 1)
    }
  } else if (setup$use_prior) {
    pr <- prior_beta_part(cm, b, values)
    part$a <- part$a + pr$a - 1
    part$b <- part$b + pr$b - 1
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  old_x <- values[[b$var]]
  lo_edge <- if (has_prior) 1e-12 else 0
  hi_edge <- if (has_prior) 1 - 1e-12 else 1
  cand <- ifelse(part$a > 0 & part$b > 0, part$a / (part$a + part$b),
    ifelse(part$a <= 0 & part$b > 0, lo_edge,
      ifelse(part$b <= 0 & part$a > 0, hi_edge, old_x)))
  q_val <- \(p) weighted_ll(part$a, log(p)) + weighted_ll(part$b, log(1 - p))
  ok <- is.finite(cand) & cand >= 0 & cand <= 1 & is.finite(q_val(cand)) & (q_val(cand) >= q_val(old_x))
  values[[b$var]][] <- ifelse(ok, cand, old_x)
  values
}

# ---- CM step: multivariate normal and covariance matrices -------------------------------

# Multivariate normal parameters (the posterior mode when they are not integrated out): the same quadratic lower
# bound as cm_normal(), each unit solves Q x = b
cm_mvnormal <- function(cm, setup, b, values, weights) {
  parts <- function(child) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    total <- NULL
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_mvn_part(cm, b, child, values_q, expected_aug(cm, child$decl, values_q), weight = w,
        push = laplace_row_slope(cm, setup, child$decl, values_q, q))
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  }
  part <- mvn_conditional(cm, b, values, NULL, with_prior = setup$use_prior, part_fun = parts)
  x <- t(vapply(seq_len(b$n_units), \(i) {
    out <- tryCatch(solve(part$Q[, , i], part$num[i, ]), error = function(e) rep(NA_real_, b$dim))
    if (any(!is.finite(out))) values[[b$var]][b$unit_elems[i, ]] else out
  }, numeric(b$dim)))
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(matrix(x, b$n_units))
  values
}

# Mode of a covariance matrix. Inverse Wishart: scale / (df + p + 1) (ml: S / n).
# Wishart (precision): (df - p - 1) scale (ml: n S^-1)
# When the prior declaration of an integration variable is the child declaration (ECM estimates Phi), S and n
# are expectations under the node weights
cm_mat <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, \(...) child_mat_part(...)[c("S", "n")])
  if (is.null(part)) return(values)
  S <- part$S
  n <- part$n
  a <- mat_prior(cm, b$prior_decl, values)
  p <- b$dim
  x <- tryCatch({
    if (b$update == "invwishart") {
      if (setup$use_prior) (a$scale + S) / (a$df + n + p + 1) else S / n
    } else {
      if (setup$use_prior) (a$df + n - p - 1) * solve(solve(a$scale) + S) else n * solve(S)
    }
  }, error = function(e) matrix(NA_real_, p, p))
  ok <- all(is.finite(x)) && all(eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values > 0)
  if (ok) values[[b$var]][] <- x
  values
}

# ---- CM step: other blocks (elementwise Newton's method, only steps that go up are accepted) ---

# Contribution of the prior to the expected target of a block (or unit): when the prior itself reads the
# integration variable (as in EMVS), both ML and MAP need the expectation under the node weights
expected_prior_target <- function(cm, setup, k, values, weights, group, n_out) {
  if (k %in% setup$weighted_decls) {
    out <- numeric(n_out)
    rows <- !is.na(group)
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, k, q)[rows]
      ll <- decl_loglik(cm, k, vq)[rows]
      out <- out + sum_by(weighted_ll(w, ll), group[rows], n_out)
    }
    return(out)
  }
  if (!setup$use_prior) return(numeric(n_out))
  rows <- !is.na(group)
  sum_by(decl_loglik(cm, k, values)[rows], group[rows], n_out)
}

expected_group_prior <- function(cm, setup, g, values, weights) {
  out <- group_order(cm, g, values)
  for (i in seq_along(g$vars)) {
    k <- g$blocks[[i]]$prior_decl
    out <- out + expected_prior_target(cm, setup, k, values, weights, g$unit[[i]][cm$elem_of_row[[k]]], g$n_unit)
  }
  out
}

# Expected target of each element of a block (child declarations of the integration variable are averaged with
# the node weights)
expected_block_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, cm$elem_of_row[[b$prior_decl]], b$n_elem)
  for (child in b$children) {
    if (child$decl %in% setup$weighted_decls && !isTRUE(child$dynamic)) {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      wl <- affine_loglik(cm, setup, child$decl, values, latent_elem(setup, child$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$elem[rows], b$n_elem)
        next
      }
    }
    if (child$decl %in% setup$weighted_decls) {
      for (q in seq_len(nrow(setup$nodes))) {
        values_q <- values
        values_q <- set_node(setup, values_q, q)
        ch <- child_at(cm, child, values_q)
        rows <- !is.na(ch$elem)
        w <- node_weight(setup, weights, child$decl, q)[rows]
        ll <- decl_loglik(cm, child$decl, values_q)[rows]
        out <- out + sum_by(weighted_ll(w, ll), ch$elem[rows], b$n_elem)
      }
    } else {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      ll <- decl_loglik(cm, child$decl, values)[rows]
      out <- out + sum_by(ll, ch$elem[rows], b$n_elem)
    }
  }
  out + laplace_target(cm, setup, b, values, "elem", b$n_elem)
}

# Weight times log-likelihood. Nodes with weight 0 do not count: when a probability is numerically 0 or 1 the
# log-likelihood there is -Inf, 0 * -Inf is NaN, and the expectation of the whole block is spoiled (the CM step
# does not move at all, yet it looks like convergence)
weighted_ll <- function(w, ll) {
  out <- w * ll
  if (anyNA(out)) out[w == 0] <- 0
  out
}

# A block whose expectation cannot be computed is not updated. Warn only once, so that it does not look like
# convergence
warn_not_number <- function(cm, v, f, setup = NULL) {
  if (isTRUE(setup$trial_env$active)) return(invisible())
  key <- paste0("nan_", v)
  if (!anyNA(f) || is.null(cm$memo) || !is.null(cm$memo[[key]])) return(invisible())
  cm$memo[[key]] <- TRUE
  warning(sprintf("jaba: the expected log likelihood of `%s` is not a number at the current values; these elements are not updated", v),
    call. = FALSE)
}

# Limit of the step length of a group of blocks (step_limit()): the whole step of each unit is multiplied by the
# same factor, the direction does not change
group_step_scale <- function(g, step, u) {
  k <- numeric(length(step)) + 1
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    k[r] <- pmin(1, step_limit(u[r], sup_at(g$blocks[[i]]$support, g$tab$elem[r])) / abs(step[r]))
  }
  k[is.nan(k)] <- 1
  low <- rep(1, g$n_unit)
  m <- tapply(k, g$tab$unit, min)
  low[as.integer(names(m))] <- m
  low[g$tab$unit]
}

cm_newton <- function(cm, setup, b, values, weights, n_steps = 10, h = 1e-4) {
  if (!is.null(b$unit)) return(cm_newton_unit(cm, setup, b, values, weights, min(n_steps, 3), h))
  f <- function(u) {
    values[[b$var]][] <- elem_from_free(b, u)
    expected_block_target(cm, setup, b, values, weights)
  }
  u <- elem_to_free(b, values[[b$var]])
  f0 <- f(u)
  warn_not_number(cm, b$var, f0, setup)
  for (s in seq_len(n_steps)) {
    d <- diff_pair(f, u, f0, h, setup$sizes, b$var)
    step <- worth_step(newton_move(d$grad, d$hess, u, b$support) * (b$free %||% 1), d$grad, f0)
    if (all(step == 0)) break
    for (halving in 1:30) {
      if (all(step == 0)) break
      f_new <- f(u + step)
      better <- is.finite(f_new) & f_new >= f0
      better[is.na(better)] <- FALSE
      u[better] <- u[better] + step[better]
      f0[better] <- f_new[better]
      step[better] <- 0
      step <- step / 2
    }
  }
  values[[b$var]][] <- elem_from_free(b, u)
  values
}

#' @export
print.jaba_cond_ecm <- function(x, ...) {
  top <- utils::tail(x$objective, 1)
  cat(sprintf("jaba ECM (%s): %d iterations, converged = %s, objective = %s\n",
    x$prior, x$iterations, x$converged, if (is.finite(top)) sprintf("%.6f", top) else "not a finite number"))
  lap <- x$setup$laplace
  if (!is.null(lap)) cat(sprintf("Integrated out (Laplace): %s\n", paste(sprintf("%s (%d)", lap$vars, as.integer(lap$n)), collapse = ", ")))
  if (length(x$zero_sd$flat) > 0) cat(sprintf("%s is 0: the curve is a straight line\n", paste(x$zero_sd$flat, collapse = ", ")))
  if (!is.null(x$n_nodes)) {
    exact <- names(x$n_nodes) %in% (if (isTRUE(x$adaptive)) x$setup$exact_vars)
    grid <- sprintf("%s %d", names(x$n_nodes), x$n_nodes)
    grid[exact] <- sprintf("%s %d (exact given %s)", names(x$n_nodes), x$n_nodes, paste(names(x$n_nodes)[!exact], collapse = ", "))[exact]
    cat(sprintf("Nodes: %s%s\n", paste(grid, collapse = ", "), if (isTRUE(x$adaptive)) sprintf("; placed for every person, %d times", NROW(x$phases)) else ""))
  }
  if (length(x$not_stationary) > 0) {
    cat(sprintf("Not a maximum, the objective can still go up along: %s\n", paste(utils::head(x$not_stationary, 8), collapse = ", ")))
  }
  if (isTRUE(x$accelerate)) {
    cat(sprintf("SQUAREM: %d ECM steps, %d of %d extrapolations accepted\n",
      x$n_steps, x$n_accepted, x$iterations - NROW(x$phases)))
  }
  if (!is.null(x$n_patterns)) cat(sprintf("E-step on %d %s of %d persons\n", x$n_patterns,
    if (isTRUE(x$collapse$setup$by_score)) "classes (same items, prior and total score)" else "response patterns", nrow(x$weights)))
  if (length(x$drifting) > 0) {
    cat(sprintf("Still moving at a steady pace: %s\n", paste(utils::head(x$drifting, 8), collapse = ", ")))
    cat(if (identical(x$prior, "map")) "The maximum is probably on the boundary: use a tighter prior,\n" else
      "The ML estimate is probably on the boundary: use a weak prior (prior = \"map\"),\n")
    cat("or bound it (bounds = list(<variable> = c(lower, upper))) so the other parameters converge.\n")
  }
  if (length(x$at_bounds) > 0) {
    cat(sprintf("On a bound: %s\n", paste(utils::head(x$at_bounds, 8), collapse = ", ")))
  }
  if (isTRUE(x$identical_classes)) {
    cat("The classes are identical (the symmetric point, not a maximum): give `init` with different values per class.\n")
  }
  if (length(x$same_classes) > 0) {
    cat(sprintf("Classes %s have the same parameters: give `init` with different values for them, or use fewer classes.\n",
      show_class_groups(x$same_classes)))
  }
  tb <- setdiff(x$toward_boundary, x$at_bounds)
  if (length(tb) > 0) {
    cat(sprintf("Moved toward the boundary by line search (ML at infinity): %s\n", paste(utils::head(tb, 8), collapse = ", ")))
  }
  idle <- not_read(x)
  if (length(idle) > 0) {
    cat(sprintf("Not read by the likelihood, left at the starting value: %s\n", paste(c(utils::head(idle, 8), if (length(idle) > 8) "..."), collapse = ", ")))
  }
  print_held(x$cm)
  invisible(x)
}


# Without convergence, the elements that still moved in the last iterations: the move is compared with the size
# of the element itself; those with more than 0.3 times the largest are kept, from large to small
still_moving <- function(fit) {
  U <- do.call(cbind, fit$history)
  if (NCOL(U) < 2) return(character())
  U <- U[, seq(max(1, ncol(U) - 10), ncol(U)), drop = FALSE]
  r <- abs(U[, ncol(U)] - U[, 1]) / pmax(abs(U[, ncol(U)]), abs(U[, 1]))
  r[!is.finite(r)] <- 0
  nm <- unlist(lapply(fit$plan[fit$setup$params], block_free_names), use.names = FALSE)
  o <- order(-r)
  nm[o[r[o] > 0.3 * max(r)]]
}

# Without convergence, the elements that kept moving in the same direction on the unbounded scale over the last
# 20 iterations, and whose steps did not shrink geometrically.
# Under linear convergence the steps shrink geometrically. Steps that hardly shrink usually mean that the ML
# solution lies on the boundary (for example the guessing probability of an item goes to 0). Near the boundary
# EM converges sublinearly; a weak prior (prior = "map") takes it away from the boundary
drifting_elements <- function(blocks, history) {
  if (length(history) < 21) return(character())
  U <- do.call(cbind, history)
  steps <- U[, -1, drop = FALSE] - U[, -ncol(U), drop = FALSE]
  monotone <- apply(steps, 1, \(x) all(x > 0) || all(x < 0))
  first <- abs(rowSums(steps[, 1:10, drop = FALSE]))
  last <- abs(rowSums(steps[, 11:20, drop = FALSE]))
  total <- first + last
  # An element stopped at a bound is -Inf on the unbounded scale and its difference is NaN; it does not take part
  # in the comparison
  top <- max(0, total[is.finite(total)])
  keep <- (monotone & last >= 0.8 * first & total >= 0.1 * top & total > 1e-6 & is.finite(total)) %in% TRUE
  nm <- unlist(lapply(blocks, block_free_names))
  unname(nm[keep][order(-total[keep])])
}


# bounds: box constraints given by the user, intersected with the original support of the block (the CM steps
# clamp to the support anyway)
apply_bounds <- function(plan, bounds, values, edge = FALSE) {
  if (is.null(bounds)) return(plan)
  for (v in names(bounds)) {
    b <- plan[[v]]
    if (is.null(b)) stop(sprintf("jaba: bounds names `%s`, which is not an estimated variable", v), call. = FALSE)
    if (!b$update %in% c("normal", "mh")) {
      stop(sprintf("jaba: bounds are available for normal and MH blocks; `%s` is a %s block", v, b$update),
        call. = FALSE)
    }
    r <- bounds[[v]]
    if (length(r) != 2 || !(r[1] < r[2])) stop(sprintf("jaba: bounds$%s must be c(lower, upper)", v), call. = FALSE)
    # Elements fixed with fix() are not restricted by bounds
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    x <- values[[v]][free]
    if (if (edge) any(x < r[1] | x > r[2]) else any(x <= r[1] | x >= r[2])) {
      stop(sprintf("jaba: starting values of `%s` must lie strictly inside its bounds", v), call. = FALSE)
    }
    b$support <- if (is.matrix(b$support)) {
      cbind(pmax(b$support[, 1], r[1]), pmin(b$support[, 2], r[2]))
    } else {
      c(max(b$support[1], r[1]), min(b$support[2], r[2]))
    }
    held <- values[[v]][!free]
    if (any(held <= r[1] | held >= r[2])) {
      side <- \(s, i) rep_len(sup_side(s, i), b$n_elem)
      old <- plan[[v]]$support
      b$support <- cbind(ifelse(free, side(b$support, 1), side(old, 1)), ifelse(free, side(b$support, 2), side(old, 2)))
      b$ordered_tr <- NULL
    }
    b$bounded <- TRUE
    plan[[v]] <- b
  }
  plan
}

# Moves elements outside bounds to the inside (back_inside())
move_inside <- function(cm, plan, bounds, values, edge = FALSE) {
  size <- param_sizes(cm)$size
  for (v in intersect(names(bounds), names(plan))) {
    r <- bounds[[v]]
    if (length(r) != 2 || !isTRUE(r[1] < r[2])) next
    s <- plan[[v]]$support
    range <- cbind(pmax(sup_side(s, 1), r[1]), pmin(sup_side(s, 2), r[2]))
    values[[v]][] <- back_inside(as.numeric(values[[v]]), if (nrow(range) == 1) as.numeric(range) else range, size[[v]], edge)
  }
  enforce_fixed(cm, values)
}

elements_at_bounds <- function(blocks, values) {
  out <- character()
  for (b in blocks) {
    if (!isTRUE(b$bounded)) next
    x <- values[[b$var]]
    hit <- (abs(x - sup_side(b$support, 1)) < 1e-10 | abs(x - sup_side(b$support, 2)) < 1e-10) & rep_len(b$free %||% TRUE, length(x))
    out <- c(out, block_names(b, length(x))[hit])
  }
  out
}


# Elements that stopped on the edge of the declared range (truncated prior, variance 0, probability 0 or 1), for
# the blocks to which the user gave no separate bounds
elements_at_limits <- function(blocks, values) {
  as.character(unlist(lapply(blocks, \(b) {
    if (isTRUE(b$bounded) || !b$update %in% grid_updates || !is.null(b$ordered_tr) || all(sup_open(b$support))) return(NULL)
    x <- as.numeric(values[[b$var]])
    u <- to_free(x, b$support)
    hit <- (!is.finite(u) | abs(u) > 30) & !rep_len(sup_open(b$support), length(x)) & rep_len(b$free %||% TRUE, length(x))
    block_names(b, length(x))[hit]
  })))
}

# In blocks with a range, elements that keep drifting towards the boundary are set directly to the end of the
# range on the side of the drift (extrapolated to the limit).
# Accepted only when the objective has not gone down, so it is still GEM and the monotonicity does not change
jump_to_bounds <- function(blocks, state, history, evaluate) {
  if (!any(vapply(blocks, \(b) isTRUE(b$bounded), logical(1)))) return(NULL)
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  U <- do.call(cbind, history)
  direction <- sign(U[, ncol(U)] - U[, ncol(U) - 1])
  values <- state$values
  pos <- 0
  moved <- FALSE
  for (b in blocks) {
    n <- block_n_free(b)
    if (isTRUE(b$bounded)) {
      nm <- block_names(b, n)
      hit <- which(nm %in% drift)
      for (e in hit) {
        values[[b$var]][e] <- rep_len(sup_side(b$support, if (direction[pos + e] < 0) 1 else 2), n)[e]
        moved <- TRUE
      }
    }
    pos <- pos + n
  }
  if (!moved) return(NULL)
  new <- evaluate(values)
  if (is.finite(new$objective) && new$objective >= state$objective) new else NULL
}


# A step in the style of ECME: EM climbs only slowly along the direction of the drift (the gap in the likelihood
# shrinks roughly as 1/k). In the subspace of the drifting elements, take the Newton direction of the
# observed-data objective itself (numerical gradient and Hessian), then do a line search along this direction
# that doubles the step length: on an exponential tail every doubling takes away another part of the gap, and a
# few evaluations are enough. Only results with a higher objective are accepted, so it is still GEM and the
# monotonicity does not change. The Hessian needs 2 * k^2 evaluations, where k is the number of drifting
# elements. Not done above 1000: when so many elements move together the whole run is slow, and it is not that
# some element goes to the boundary. When the latent variables are also estimated by the joint mode k can be
# above a thousand, and doing this once would take millions of evaluations
newton_on_drift <- function(blocks, state, history, evaluate, h = 1e-2, max_double = 12) {
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  nm <- unlist(lapply(blocks, block_free_names))
  u0 <- ecm_pack(blocks, state$values)
  idx <- match(drift, nm)
  idx <- idx[is.finite(u0[idx])]
  k <- length(idx)
  if (k == 0 || 2 * k^2 > 1000) return(NULL)
  f <- function(x) {
    u <- u0
    u[idx] <- x
    s <- evaluate(ecm_unpack(blocks, u, state$values))
    if (!is.finite(s$objective)) s$objective <- -Inf
    s
  }
  x0 <- u0[idx]
  f0 <- state$objective
  E <- diag(h, k)
  fp <- vapply(seq_len(k), \(j) f(x0 + E[, j])$objective, numeric(1))
  fm <- vapply(seq_len(k), \(j) f(x0 - E[, j])$objective, numeric(1))
  if (!all(is.finite(c(fp, fm)))) return(NULL)
  g <- (fp - fm) / (2 * h)
  H <- diag((fp - 2 * f0 + fm) / h^2, k)
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    H[i, j] <- H[j, i] <- (f(x0 + E[, i] + E[, j])$objective - f(x0 + E[, i] - E[, j])$objective -
      f(x0 - E[, i] + E[, j])$objective + f(x0 - E[, i] - E[, j])$objective) / (4 * h^2)
  }
  ev <- eigen(-(H + t(H)) / 2, symmetric = TRUE)
  # Directions with the wrong curvature take the absolute value, and values that are too small get a lower limit
  lam <- pmax(abs(ev$values), 1e-8 * max(abs(ev$values), 1e-8))
  d <- drop(ev$vectors %*% (crossprod(ev$vectors, g) / lam))
  if (!all(is.finite(d)) || sum(d * g) <= 0) d <- g
  best <- NULL
  best_f <- f0
  step <- 1
  for (r in seq_len(max_double)) {
    s <- f(x0 + step * d)
    if (s$objective > best_f) {
      best <- s
      best_f <- s$objective
      step <- step * 2
    } else {
      break
    }
  }
  if (is.null(best)) {
    step <- 0.5
    for (r in 1:10) {
      s <- f(x0 + step * d)
      if (s$objective > f0) return(s)
      step <- step / 2
    }
  }
  best
}


# Expected target of a unit block (one value per unit). Uses the path that evaluates all nodes at once when
# there is one
expected_unit_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  out + expected_children_target(cm, setup, b, values, weights)
}

# The part of the child declarations in the above
expected_children_target <- function(cm, setup, b, values, weights) {
  out <- numeric(b$n_unit)
  for (ch in b$children) {
    rows <- !is.na(ch$unit_row)
    if (ch$decl %in% setup$weighted_decls) {
      le <- latent_elem(setup, ch$decl)[rows]
      wl <- affine_loglik(cm, setup, ch$decl, values, latent_elem(setup, ch$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$unit_row[rows], b$n_unit)
        next
      }
      ll <- if (!is.null(stacked_of(setup))) decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (!is.null(ll)) {
        wl <- weighted_ll(weights[le, , drop = FALSE], freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE])
        out <- out + sum_by(rowSums(wl), ch$unit_row[rows], b$n_unit)
      } else {
        for (q in seq_len(nrow(setup$nodes))) {
          values_q <- set_node(setup, values, q)
          ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values_q))[rows]
          out <- out + sum_by(weighted_ll(weights[le, q], ll), ch$unit_row[rows], b$n_unit)
        }
      }
    } else {
      out <- out + sum_by(decl_loglik(cm, ch$decl, values)[rows], ch$unit_row[rows], b$n_unit)
    }
  }
  out + laplace_target(cm, setup, b, values, "unit_row", b$n_unit)
}

# Expected target of each unit for a group of blocks (sharing units): the priors of the blocks plus the child
# declarations (computed only once)
expected_group_target <- function(cm, setup, g, values, u, weights) {
  values <- group_set(g, values, u)
  out <- expected_group_prior(cm, setup, g, values, weights)
  for (i in seq_along(g$decls)) {
    b <- list(var = g$vars[1], n_unit = g$n_unit, children = list(list(decl = g$decls[i], unit_row = g$rows[[i]])))
    out <- out + expected_children_target(cm, setup, b, values, weights)
  }
  out
}

# Newton CM step when all child declarations are categorical likelihoods (partial credit, nominal logit, GRM):
# the expectation, the gradient and the Hessian are computed in one pass through the data,
# and trying a step takes one more pass. The Hessian is new every time, an old one need not be reused. Returns
# NULL when not applicable
cm_newton_fused <- function(cm, setup, g, values, weights, n_steps = 1, h = 1e-6) {
  weighted <- g$decls %in% setup$weighted_decls
  if (!all(weighted) || !all(vapply(g$decls, \(k) has_score(cm, k), logical(1)))) return(NULL)
  D <- g$D
  bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
  has_prior <- setup$use_prior || any(vapply(g$blocks, \(b) b$prior_decl %in% setup$weighted_decls, logical(1)))
  own <- function(values) expected_group_prior(cm, setup, g, values, weights)
  score <- function(u, moves = TRUE) {
    base <- group_set(g, values, u)
    moved <- if (moves) lapply(bump, \(b) group_set(g, values, u + h * b)) else list()
    out <- 0
    for (i in seq_along(g$decls)) {
      k <- g$decls[i]
      s <- affine_score(cm, setup, k, base, moved, h, latent_elem(setup, k), weights, g$rows[[i]], g$n_unit, moves)
      if (is.null(s)) return(NULL)
      out <- out + s
    }
    out[, 1] <- out[, 1] + own(base)
    out
  }
  at <- cbind(g$tab$unit, g$tab$pos)
  u <- group_free(g, values)
  low <- which(lower.tri(diag(D), TRUE), arr.ind = TRUE)
  low <- low[order(low[, 1], low[, 2]), , drop = FALSE]
  for (s in seq_len(n_steps)) {
    now <- score(u)
    if (is.null(now)) return(NULL)
    f0 <- now[, 1]
    G <- now[, 1 + seq_len(D), drop = FALSE]
    H <- array(0, c(g$n_unit, D, D))
    for (r in seq_len(nrow(low))) H[, low[r, 1], low[r, 2]] <- H[, low[r, 2], low[r, 1]] <- now[, 1 + D + r]
    if (has_prior) {
      # The derivatives of the prior have only as many elements as there are parameters, so differences are used
      h2 <- 1e-3
      f <- function(u) expected_group_prior(cm, setup, g, group_set(g, values, u), weights)
      p0 <- f(u)
      plus <- lapply(bump, \(b) f(u + h2 * b))
      for (i in seq_len(D)) {
        minus <- f(u - h2 * bump[[i]])
        d1 <- (plus[[i]] - minus) / (2 * h2)
        d2 <- -(plus[[i]] - 2 * p0 + minus) / h2^2
        G[, i] <- G[, i] + ifelse(is.finite(d1), d1, 0)
        H[, i, i] <- H[, i, i] + ifelse(is.finite(d2), d2, 0)
      }
    }
    G[!is.finite(G)] <- 0
    L <- curvature_chol(g, H, absolute = TRUE)
    step <- solve_upper(L, solve_lower(L, G))
    # Units whose expected gain is smaller than the rounding error are already at the top and need not be tried
    # again
    left <- rowSums(step * G) > 1e-14 * (1 + abs(f0))
    left[is.na(left)] <- FALSE
    step <- step[at]
    step[!is.finite(step) | !left[g$tab$unit]] <- 0
    step <- step * group_step_scale(g, step, u)
    for (halving in 1:30) {
      if (!any(left)) break
      sc <- score(u + step, FALSE)
      if (is.null(sc)) {
        step <- step / 2
        next
      }
      f_new <- sc[, 1]
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      left <- left & !take
      step[m] <- 0
      step <- step / 2
    }
  }
  group_set(g, values, u)
}


# CM step for a group of blocks: each unit takes a joint Newton step over all its own elements, and only steps
# that go up are accepted. The gradient uses central differences (2 D evaluations, which also give the second
# differences of the diagonal). The off-diagonal second differences need another D (D - 1) / 2 evaluations, so
# the Hessian is kept in cache: updated every time for the first three times, and every 5 times after that
# (chord Newton method). Whether the Hessian is new or old, the gradient is the current one and the step must
# raise the expected target, so the fixed point and the monotonicity do not change
cm_newton_group <- function(cm, setup, g, values, weights, cache, n_steps = 1, h = 1e-4) {
  fused <- cm_newton_fused(cm, setup, g, values, weights, n_steps)
  if (!is.null(fused)) return(fused)
  key <- paste(g$vars, collapse = "+")
  D <- g$D
  u <- group_free(g, values)
  f <- function(u) expected_group_target(cm, setup, g, values, u, weights)
  at <- cbind(g$tab$unit, g$tab$pos)
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    old <- cache[[key]]
    n <- (old$n %||% 0) + 1
    G <- matrix(0, g$n_unit, D)
    fresh <- n <= 3 || n %% 5 == 0
    H <- if (fresh) array(0, c(g$n_unit, D, D)) else old$H
    # A somewhat larger step length for the second differences keeps the rounding error small
    h2 <- 1e-3
    bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
    if (fresh) d <- lapply(bump, \(b) diff_pair(f, u, f0, h2, setup$sizes, key, b, g$tab$unit))
    for (k in seq_len(D)) {
      e <- which(bump[[k]])
      if (fresh) {
        G[cbind(g$tab$unit[e], k)] <- d[[k]]$grad[e]
        H[cbind(g$tab$unit[e], k, k)] <- -d[[k]]$hess[e]
      } else {
        dif <- (f(u + h * bump[[k]]) - f(u - h * bump[[k]]))[g$tab$unit]
        dif[abs(dif) <= 32 * .Machine$double.eps * (1 + abs(f0[g$tab$unit]))] <- 0
        G[cbind(g$tab$unit[e], k)] <- (dif / (2 * h))[e]
      }
    }
    if (fresh) {
      # Units without a position k have not moved, so their target is f0. Elements whose step length was enlarged do
      # not count for the off-diagonal terms
      used <- lapply(seq_len(D), \(k) bump[[k]] & d[[k]]$step == h2)
      plus <- lapply(seq_len(D), \(k) replace(f0, g$tab$unit[used[[k]]], d[[k]]$fp[used[[k]]]))
      for (i in seq_len(D)) for (j in seq_len(i - 1)) {
        H[, i, j] <- H[, j, i] <- -(f(u + h2 * (used[[i]] + used[[j]])) - plus[[i]] - plus[[j]] + f0) / h2^2
      }
    }
    G[!is.finite(G)] <- 0
    L <- if (fresh) curvature_chol(g, H, absolute = TRUE) else old$L
    if (!isTRUE(setup$trial_env$active)) cache[[key]] <- list(n = n, H = H, L = L)
    step <- solve_upper(L, solve_lower(L, G))
    left <- rowSums(step * G) > 1e-14 * (1 + abs(f0))
    left[is.na(left)] <- TRUE
    step <- step[at]
    step[!is.finite(step) | !left[g$tab$unit]] <- 0
    step <- step * group_step_scale(g, step, u)
    for (halving in 1:24) {
      if (!any(left)) break
      # Units that cannot move in the Newton direction take, in the last few tries, the gradient scaled by the
      # diagonal curvature
      if (halving == 17) {
        r <- left[g$tab$unit]
        diag_h <- vapply(seq_len(nrow(at)), \(i) H[at[i, 1], at[i, 2], at[i, 2]], numeric(1))
        grad_step <- numeric(length(u))
        for (i in seq_along(g$vars)) {
          v <- g$tab$var == i
          grad_step[v] <- newton_move(G[at][v], -diag_h[v], u[v], sup_at(g$blocks[[i]]$support, g$tab$elem[v]))
        }
        step[r] <- (grad_step / D)[r]
      }
      f_new <- f(u + step)
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      f0[take] <- f_new[take]
      left <- left & !take
      step[m] <- 0
      if (!any(left)) break
      step <- step / 2
    }
  }
  group_set(g, values, u)
}

# CM step of a unit block: one-dimensional Newton coordinate by coordinate (element h of each unit), only upward
# steps are accepted
cm_newton_unit <- function(cm, setup, b, values, weights, n_steps, h) {
  u <- elem_to_free(b, values[[b$var]])
  f <- function(u) {
    values[[b$var]][] <- elem_from_free(b, u)
    expected_unit_target(cm, setup, b, values, weights)
  }
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    for (p in seq_len(max(b$pos))) {
      sel <- b$pos == p & (b$free %||% TRUE)
      if (!any(sel)) next
      d <- diff_pair(f, u, f0, h, setup$sizes, b$var, sel, b$unit)
      step <- worth_step(newton_move(d$grad, d$hess, u, b$support), d$grad, f0[b$unit])
      step[!sel] <- 0
      for (halving in 1:30) {
        if (all(step == 0)) break
        f_new <- f(u + step)
        better <- is.finite(f_new) & f_new >= f0
        better[is.na(better)] <- FALSE
        moved <- sel & better[b$unit]
        upd <- better & tabulate(b$unit[sel & step != 0], b$n_unit) > 0
        u[moved] <- u[moved] + step[moved]
        f0[upd] <- f_new[upd]
        step[moved] <- 0
        step <- step / 2
      }
    }
  }
  values[[b$var]][] <- elem_from_free(b, u)
  values
}
