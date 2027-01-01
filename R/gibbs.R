# Gibbs engine: MH blocks, augmentation variables, normal blocks --------------------

# Draws in the steps of the plan; gibbs_steps() has the order. The target of an MH block already has the augmentation
# variables integrated out. They are drawn after the MH step and do not enter it: the two steps together are a valid
# joint kernel of (block, augmentation variables), so a sweep leaves the posterior invariant. MH works on the
# unbounded scale, with the Jacobian.
# mh = "newton": the elements of one unit (also from several blocks) are proposed together from N(u + P^-1 g(u),
# P^-1), where g is a gradient by differences and P the negative Hessian, learned in the warmup and then fixed;
# every fifth sweep uses a random walk instead, so that units whose conditional is far from normal do not get stuck;
# with a warmup below 200 sweeps only the random walk is used. For the start without init see R/chains.R.
# collapse = TRUE is another sampler (see the top of R/gibbs_grid.R). Returns jaba_cond_gibbs; with several chains values,
# accept and the like are those of the first chain
cond_gibbs <- function(cm, plan = cond_plan(cm), n_iter = 2000, n_burn = 1000,
                       init = NULL, monitor = setdiff(cm$est_vars, cm$cml$excluded),
                       mh = c("newton", "rw"), moves = TRUE, collapse = FALSE, n_nodes = NULL, n_weights = NULL,
                       chains = 1, thin = 1, keep_mean = NULL, keep_burn = FALSE, progress = interactive(), draw_step = NULL) {
  chains <- check_count(chains)
  check_engine(cm, "gibbs")
  if (!is.list(plan)) stop("jaba: the second argument of cond_gibbs() is the plan, from cond_plan(cm). Write the others with their names, for example n_iter = 2000", call. = FALSE)
  say_held(cm)
  plan <- plan_draw_step(cm, plan, draw_step, isTRUE(collapse))
  o <- list(thin = thin, monitor = if (!missing(monitor)) monitor, mh = match.arg(mh), moves = moves,
    keep_mean = keep_mean, keep_burn = keep_burn, progress = progress)
  if (isTRUE(collapse)) return(gibbs_collapsed(cm, plan, n_iter, n_burn, init, chains, c(o, list(n_nodes = n_nodes, n_weights = n_weights))))
  gibbs_chains(cm, plan, gibbs_settings(cm, o, n_iter, n_burn), init, chains)
}

# collapse = TRUE: the starting point and the grid come from ECM
gibbs_collapsed <- function(cm, plan, n_iter, n_burn, init, chains, o) {
  check_engine(cm, "ecm")
  if (length(attr(plan, "cut")) > 0) stop("jaba: `cut` is not used with collapse = TRUE; use collapse = FALSE", call. = FALSE)
  if (length(o$keep_mean) > 0) {
    stop("jaba: `keep_mean` is not available with collapse = TRUE; the result has `eap` and `psd` of the quadrature variable", call. = FALSE)
  }
  if (isTRUE(o$keep_burn)) stop("jaba: `keep_burn` is not available with collapse = TRUE", call. = FALSE)
  thin <- o$thin %||% 1
  # n_iter = 0 runs only the burn-in and keeps no draws
  if (n_iter > 0) check_kept(n_iter, thin)
  fit <- run_chains(cm, init, chains, random = FALSE, run = \(init, k) {
    if (!is.null(init)) init <- init[intersect(names(init), setdiff(names(init), cm$latent$quadrature))]
    thin_draws(gibbs_grid(cm, plan, n_iter, n_burn, o$monitor, o$n_nodes, n_weights = o$n_weights, init = init), thin)
  })
  # When the chain does not move the summaries are far off, so it is not enough to wait until the user looks at
  # the diagnostics
  if (NROW(fit$draws) >= 500) {
    d <- draws_diagnostics(fit$draws, fit$chain)
    ess <- pmin(d$ess_bulk, d$ess_tail)
    if (any(ess < 50, na.rm = TRUE)) {
      i <- which.min(ess)
      warning(sprintf(paste0("jaba: the draws with collapse = TRUE move badly: `%s` has %.0f effective draws out of %d. ",
        "The means and SDs are not reliable. Use collapse = FALSE, or a larger `n_iter`"), d$par[i], ess[i], nrow(fit$draws)), call. = FALSE)
    }
  }
  fit
}

# One chain. s is the result of gibbs_settings(). which holds the number of the chain and the total (only for
# printing the progress). resume: a chain that is continued (continue_draws()), without another burn-in
gibbs_run <- function(cm, plan, s, init = NULL, which = c(1, 1), resume = NULL) {
  shown <- plan
  plan <- gibbs_plan(plan, s$mh)
  own <- curve_own(plan)
  n_burn <- s$n_burn
  n_iter <- s$n_iter
  if (is.null(resume)) {
    init <- if (is.null(init)) enforce_fixed(cm, cm$values) else if (identical(init, cm$values)) enforce_fixed(cm, init) else grid_init(cm, init)
    check_density(cm, init)
    state <- gibbs_state(cm, own, init)
    if (s$moves) state <- add_moves(cm, plan, state)
    if (s$mh == "newton" && n_burn >= 200) state$groups <- mh_groups(cm, own)
    done <- 0L
  } else {
    state <- resume$state
    n_burn <- 0L
    done <- resume$kept
  }
  start <- state$it %||% 0L
  state$steps <- gibbs_steps(cm, plan)
  state$rescale <- keep_seed(rescale_pairs(cm, own))
  col_names <- unlist(lapply(s$monitor, \(v) elem_names(v, length(state$values[[v]]), cm)))
  # When continuing, thin keeps counting in the original rhythm
  n_keep <- (done + n_iter) %/% s$thin - done %/% s$thin
  draws <- matrix(NA_real_, n_keep, length(col_names), dimnames = list(NULL, col_names))
  burn <- if (isTRUE(s$keep_burn) && n_burn >= s$thin) matrix(NA_real_, n_burn %/% s$thin, length(col_names), dimnames = list(NULL, col_names))
  mean_acc <- resume$mean_acc %||% mean_start(cm, s$keep_mean, state$values)
  tell <- if (s$progress) progress_printer(which, n_burn + n_iter, n_burn)
  kept <- 0L
  sweeps <- 0L
  for (i in seq_len(n_burn + n_iter)) {
    it <- start + i
    state$it <- it
    state <- gibbs_sweep(cm, plan, state)
    if (i <= n_burn) state <- link_learn(cm, newton_learn(cm, state, i, n_burn), i, n_burn)
    if (i <= n_burn) state <- rescale_learn(cm, plan, steps_learn(cm, plan, state, i, n_burn), i, n_burn)
    if (i <= n_burn && i %% 50 == 0) state <- adapt_steps(state)
    if (i == n_burn) state <- steps_freeze(state)
    if (it %% 50 == 0 || i == n_burn + n_iter) check_state(cm, state, it)
    if (!is.null(burn) && i <= n_burn && i %% s$thin == 0) burn[i %/% s$thin, ] <- unlist(state$values[s$monitor], use.names = FALSE)
    if (i > n_burn) {
      sweeps <- i - n_burn
      if ((done + sweeps) %% s$thin == 0) {
        kept <- kept + 1L
        if (length(col_names) > 0) draws[kept, ] <- unlist(state$values[s$monitor], use.names = FALSE)
      }
      mean_acc <- mean_add(mean_acc, state$values)
    }
    if (!is.null(tell)) tell(i)
  }
  check_moved(cm, plan, state)
  accept <- vapply(names(state$tries), \(v) {
    tr <- sum(state$tries[[v]])
    if (tr > 0) sum(state$accepted[[v]]) / tr else NA_real_
  }, numeric(1))
  if (length(state$together) > 0) accept <- c(accept, vapply(state$together, \(x) x[1] / x[2], numeric(1)))
  out <- structure(list(draws = draws[seq_len(kept), , drop = FALSE], accept = accept, values = state$values, plan = shown,
    cm = cm), class = "jaba_cond_gibbs")
  if (!is.null(burn)) out$burn <- burn
  out$slow <- slow_steps(cm, state)
  out[c("moving", "stuck", "few")] <- drifting_draws(cm, state, out$draws)[c("moving", "stuck", "few")]
  if (length(s$keep_mean) > 0) out$mean <- mean_result(cm, mean_acc)
  state$steps <- state$rescale <- NULL
  out$resume <- list(settings = s, chains = list(list(state = state, kept = done + sweeps, mean_acc = mean_acc)))
  out
}

# Which declaration has a log density that is not a number (na) or not a finite number, written as one sentence.
# NULL when all are fine
bad_density <- function(cm, values, na_only) {
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch") next
    ll <- suppressWarnings(decl_loglik(cm, k, values))
    bad <- which(if (na_only) is.na(ll) else !is.finite(ll))
    if (length(bad) > 0) return(sprintf("the log density of `%s` is %s at row %d", d$target, format(ll[bad[1]]), bad[1]))
  }
  NULL
}

# The density at the starting values is NaN: every later proposal is rejected and the chain stays where it is.
# -Inf is fine: the next finite proposal is always accepted
check_density <- function(cm, values) {
  if (!is.null(cm$cml)) return(invisible())
  why <- keep_seed(bad_density(cm, values, na_only = TRUE))
  if (!is.null(why)) stop(sprintf("jaba: %s at the starting values. Check the data, or give starting values in `init`", why), call. = FALSE)
}

check_state <- function(cm, state, it) {
  for (v in cm$est_vars) {
    x <- state$values[[v]]
    if (!all(is.finite(x))) {
      e <- which(!is.finite(x))[1]
      stop(sprintf("jaba: the draw of `%s` is %s at sweep %d. The posterior may have no upper limit; check the priors and the data",
        elem_names(v, length(x), cm)[e], format(x[e]), it), call. = FALSE)
    }
  }
}

# Elements that were tried many times and never accepted: stop, do not take a constant for the result of
# sampling
check_moved <- function(cm, plan, state, min_tries = 200) {
  for (v in names(state$tries)) {
    tries <- state$tries[[v]]
    stuck <- which(tries >= min_tries & state$accepted[[v]] == 0 & free_mask(cm, v, length(tries)))
    if (length(stuck) == 0) next
    why <- bad_density(cm, state$values, na_only = FALSE)
    e <- stuck[1]
    if (!is.null(plan[[v]]$own)) {
      stop(sprintf("gibbs(): the draw step for `%s` left %s where it was in all %d sweeps", v, if (length(tries) == 1) "it" else sprintf("`%s`", elem_names(v, length(tries), cm)[e]), as.integer(tries[e])), call. = FALSE)
    }
    stop(sprintf("jaba: `%s` never moved: all %d proposals were rejected%s. %s", elem_names(v, length(tries), cm)[e], as.integer(tries[e]),
      if (is.null(why)) "" else paste0(" (", why, ")"),
      if (is.null(why)) "Use a longer burn-in, so that the step size can adapt, or other starting values in `init`" else
        "Check the data and the priors, or give other starting values in `init`"), call. = FALSE)
  }
}

# Seed of the parallel random number stream: decided by the random numbers of R, so set.seed() still reproduces
# the results
stream_seed <- function() floor(stats::runif(1) * 2^31)


gibbs_state <- function(cm, plan, values) {
  steps <- first_steps(cm, plan, values)
  for (b in Filter(\(b) b$update == "cml", plan)) {
    steps[b$vars] <- lapply(b$free, \(x) rep(0.5, length(x)))
  }
  zeros <- lapply(steps, \(x) numeric(length(x)))
  list(values = values, step = steps, accepted = zeros, tries = zeros,
    batch_accepted = zeros, batch_tries = zeros)
}

# One sweep: updates the state step by step in the order of state$steps (made here if it is absent)
gibbs_sweep <- function(cm, plan, state) {
  for (s in state$steps %||% gibbs_steps(cm, plan)) state <- s$run(state)
  # The augmentation variables and "the blocks already updated in this sweep" are valid only within one sweep
  state$aug <- NULL
  state$done <- NULL
  state
}

# The steps of one sweep in the order of execution. Each step is list(name, update, vars, run); run(state) returns
# the new state.
# Order: discrete -> Dirichlet and beta -> MH (first Newton proposals for whole groups, then block by block)
# -> augmentation variables -> normal ones -> precisions, variances and covariance matrices -> linked groups -> group
# moves.
gibbs_steps <- function(cm, plan) {
  own <- curve_own(plan)
  groups <- plan_groups(plan, own)
  normal_groups <- Filter(\(g) g$kind == "normal", groups)
  # Blocks already drawn by a combined step no longer have a step of their own (the item step is an extra step, a
  # and b are still drawn)
  grouped <- unlist(lapply(normal_groups, \(g) c(g$vars, g$out)))
  steps <- list()
  add <- function(name, update, run, vars = name) {
    steps[[length(steps) + 1]] <<- list(name = name, update = update, vars = vars, run = run)
  }
  on_values <- function(draw, b) {
    force(b)
    \(state) {
      state$values <- draw(cm, b, state$values)
      state
    }
  }
  for (b in own) {
    if (b$update == "discrete") add(b$var, b$update, on_values(discrete_draw, b))
    if (b$update == "discrete_joint") add(b$var, b$update, on_values(discrete_joint_draw, b))
  }
  for (b in own) {
    if (b$update == "dirichlet") add(b$var, b$update, on_values(dirichlet_draw, b))
    if (b$update == "beta") add(b$var, b$update, on_values(beta_draw, b))
  }
  mh <- Filter(\(b) is.null(b$own) && is_mh(b), own)
  if (length(mh) > 0) {
    # One sweep in every 5 uses the random walk instead (a fixed schedule that does not look at the state, so it
    # does not affect the invariant distribution)
    add("(joint proposals)", "newton", vars = names(mh), run = function(state) {
      newton <- if ((state$it %||% 1) %% 5 == 0) list() else Filter(\(g) !is.null(g$L), state$groups)
      for (g in newton) state <- newton_step(cm, g, state)
      for (g in Filter(\(g) !is.null(g$A), state$groups)) state <- turned_step(cm, g, state)
      state$done <- unlist(lapply(newton, `[[`, "vars"))
      state
    })
  }
  for (b in own) {
    local({
      b <- b
      if (!is.null(b$own)) return(add(b$var, "own", \(state) own_draw(cm, b, state)))
      if (is_mh(b)) add(b$var, "mh", \(state) if (b$var %in% state$done) state else mh_step(cm, b, state))
      if (b$update == "cml") add(b$var, "cml", \(state) cml_step(cm, b, state), vars = b$vars)
      if (b$update == "scale") add(b$var, "scale", on_values(gamma_draw, b))
    })
  }
  for (g in Filter(\(g) g$kind == "item", groups)) {
    local({
      g <- g
      add(g$name, "item", \(state) item_step(cm, plan, g, state), vars = g$vars)
    })
  }
  if (length(augmented_decls(own)) > 0) {
    targets <- vapply(cm$ir$decls[augmented_decls(own)], `[[`, character(1), "target")
    add("(augment)", "augment", vars = unique(targets), run = function(state) {
      state$aug <- augment(cm, own, state$values)
      state
    })
  }
  # With a cut, draw the cut blocks first: the parameters that read them (regression coefficients) must match the
  # values of this sweep, otherwise the variance in the next step sees old coefficients with new abilities and
  # comes out too large
  for (b in own[order(vapply(own, \(b) is.null(b$cut), logical(1)))]) {
    local({
      b <- b
      if (b$var %in% grouped) {
        # The whole group is drawn at once, at the position of the first variable
        lapply(Filter(\(g) identical(g$vars[1], b$var), normal_groups), \(g) {
          add(g$name, if (is.null(g$out)) "joint" else "marginal", vars = c(g$vars, g$out), run = function(state) {
            state$values <- group_draw(cm, plan, g, state$values, state$aug)
            state
          })
        })
        return(NULL)
      }
      if (b$update == "normal") {
        add(b$var, "normal", function(state) {
          state$values <- enforce_fixed(cm, normal_draw(cm, b, state$values, state$aug))
          state
        })
      }
      if (b$update == "coef") {
        add(b$var, "coef", function(state) {
          state$values <- coef_draw(cm, b, state$values, state$aug)
          state
        })
      }
      if (b$update == "lasso") add(b$var, "lasso", \(state) lasso_draw(cm, b, state, state$aug))
      if (b$update == "curve") {
        add(b$var, "curve", \(state) curve_draw(cm, b, state), vars = unique(c(vapply(b$curve$joint, `[[`, "", "var"), b$var)))
      }
      if (b$update == "mvnormal" && !isFALSE(b$conjugate)) {
        add(b$var, "mvnormal", function(state) {
          state$values <- mvn_draw(cm, b, state$values, state$aug)
          state
        })
      }
    })
  }
  for (b in own) {
    if (b$update %in% c("gamma", "invgamma")) add(b$var, b$update, on_values(gamma_draw, b))
    if (b$update %in% c("invwishart", "wishart")) add(b$var, b$update, on_values(mat_draw, b))
  }
  if (isTRUE(attr(plan, "resolved"))) lapply(keep_seed(rescale_pairs(cm, own)), \(r) {
    add(r$name, "rescale", vars = c(r$scale, r$latent), run = function(state) {
      # Not done when moves = FALSE
      if (!is.null(state$moves) && !rescale_skip(state, r)) state$values <- rescale_draw(cm, r, state$values)
      state
    })
  })
  add("(linked groups)", "link", vars = character(), run = function(state) {
    if (length(state$link$dirs) == 0) return(state)
    s <- link_step(cm, plan, state$link, state$values)
    state$values <- s$values
    state$link <- s$link
    state
  })
  add("(group moves)", "moves", vars = character(), run = function(state) {
    for (m in state$moves) state$values <- move_draw(cm, plan, m, state$values)
    state
  })
  steps
}

# ---- Precision, variance and scale blocks (Gamma, inverse Gamma) ------------------------------
# The conditional distribution of a precision (gamma) is Gamma(shape, rate). That of a variance, or of the scale of an
# ALD, is InvGamma(shape, rate), that is, 1 / x ~ Gamma(shape, rate); a standard deviation (b$sd) is drawn through its
# square. shape and rate are sums over the prior and the rows, the same sums for all of them.

# The rows of one child declaration, summed by element. sd or c is the scale of the row with the block set to 1, r the
# response minus the mean. weight: weight of each row (for ECM the posterior weights of the nodes)
#   normal rows  1/2 and r^2 / (2 sd^2)
#   ALD rows     1 and rho(r) / c, rho(r) = r (tau - I(r < 0)): the density with the mixing variable integrated out.
#     Given the mixing variable it is conjugate too (shape 3/2), but the two hold each other back and the chain moves very
#     slowly. So this draw must come before the augmentation variables
child_gamma_part <- function(cm, b, child, values, weight = 1) {
  child <- child_at(cm, child, values)
  if (is.null(child$elem)) stop("jaba: precision/variance block does not support multi-element rows", call. = FALSE)
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  w <- pick(rep_len(weight, length(child$elem)), rows)
  resp <- pick(decl_target(cm, child$decl, values), rows)
  if (isTRUE(fam$log_response)) resp <- log(resp)
  r <- resp - pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  e <- pick(child$elem, rows)
  if (fam$type == "ald") {
    tau <- pick(eval_decl(cm, child$decl, fam$tau, values), rows)
    return(list(shape = sum_by(w, e, b$n_elem), rate = sum_by(w * r * (tau - (r < 0)) / scale_coef(cm, b$var, child, values), e, b$n_elem)))
  }
  c1 <- precision_coef(cm, b$var, child, values)
  list(shape = sum_by(w / 2, e, b$n_elem), rate = sum_by(w * c1 * r^2 / 2, e, b$n_elem))
}

# The part of the prior, in the order of the elements. gamma: gamma(alpha, beta) of the DSL is shape,
# scale = 1 / beta in the IR, so rate = beta. inv_gamma(alpha, beta) of the DSL is shape,
# rate = 1 / beta in the IR, and the Gamma rate of 1 / x is beta
prior_gamma_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  # Fixed elements have no prior row: put 1, and enforce_fixed() puts back the original value after the draw
  shape <- rep(1, b$n_elem)
  rate <- rep(1, b$n_elem)
  shape[e] <- a$shape
  rate[e] <- if (b$update == "gamma") 1 / a$scale else 1 / a$rate
  list(shape = shape, rate = rate)
}

# half-t prior: s | u ~ IG(df / 2, df / u), u ~ IG(1 / 2, 1 / A^2) (Huang & Wand, 2013), s the variance.
# u is drawn here from the current s every time and need not be stored
half_t_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  s <- as.vector(values[[b$var]])[e]
  if (isTRUE(b$sd)) s <- s^2
  shape <- rate <- rep(1, b$n_elem)
  u <- 1 / stats::rgamma(length(e), (a$df + 1) / 2, rate = a$df / s + 1 / a$scale^2)
  shape[e] <- a$df / 2
  rate[e] <- a$df / u
  list(shape = shape, rate = rate)
}

gamma_conditional <- function(cm, b, values) {
  half_t <- cm$ir$decls[[b$prior_decl]]$dist %in% c("d_half_t", "d_half_t_var")
  part <- if (half_t) half_t_part(cm, b, values) else prior_gamma_part(cm, b, values)
  for (child in b$children) {
    p <- child_gamma_part(cm, b, child, values)
    part$shape <- part$shape + p$shape
    part$rate <- part$rate + p$rate
  }
  part
}

gamma_draw <- function(cm, b, values) {
  part <- gamma_conditional(cm, b, values)
  g <- stats::rgamma(b$n_elem, shape = part$shape, rate = part$rate)
  values[[b$var]][] <- if (b$update == "gamma") g else if (isTRUE(b$sd)) sqrt(1 / g) else 1 / g
  enforce_fixed(cm, values)
}

# ---- Augmentation variables ---------------------------------------------------

# Declarations that need augmentation: the logit, probit or ALD child declarations of the normal kinds of
# blocks, and the ALD prior of the block itself
augmented_decls <- function(plan) {
  kids <- unlist(lapply(plan, \(b) {
    if (!b$update %in% c("normal", "lasso", "mvnormal", "coef", "curve") || isFALSE(b$conjugate)) return(NULL)
    c(vapply(Filter(\(ch) ch$type %in% c("logit", "probit", "ald"), b$children), `[[`, integer(1), "decl"),
      if (b$update == "normal" && identical(b$exact, "normal")) b$prior_decl)
  }))
  sort(unique(kids))
}

augment <- function(cm, plan, values) {
  decls <- augmented_decls(plan)
  # Drop the n × 1 dimensions given by C++ first, then as.vector() in each normal block need not copy
  out <- lapply(decls, \(k) {
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    if (fam$type == "logit") {
      size <- eval_decl_short(cm, k, fam$size, values)
      return(as.vector(.draw_aug_stream(0L, dbl(size), eta, stream_seed(), stream_seed())))
    }
    y <- decl_target(cm, k, values)
    if (fam$type == "ald") return(ald_draw_v(y - eta, ald_terms(cm, k, values)))
    as.vector(.draw_aug_stream(1L, dbl(y), eta, stream_seed(), stream_seed()))
  })
  stats::setNames(out, as.character(decls))
}

# ALD(mu, sigma, tau) = mu + shift v + sqrt(k2 sigma v) z, v ~ Exp(mean sigma), z ~ N(0, 1),
# shift = (1 - 2 tau) / (tau (1 - tau)), k2 = 2 / (tau (1 - tau)) (Kozumi & Kobayashi, 2011)
ald_terms <- function(cm, k, values) {
  fam <- cm$families[[k]]
  n <- cm$ir$decls[[k]]$n_rows
  tau <- rep_len(eval_decl(cm, k, fam$tau, values), n)
  list(sigma = rep_len(eval_decl(cm, k, fam$scale, values), n),
    shift = (1 - 2 * tau) / (tau * (1 - tau)), k2 = 2 / (tau * (1 - tau)))
}

# Given the residual r, 1 / v ~ inverse Gaussian(mean sqrt(g / d), shape = g), d = r^2 / (k2 sigma),
# g = 2 / sigma + shift^2 / (k2 sigma)
ald_draw_v <- function(r, a) {
  g <- 2 / a$sigma + a$shift^2 / (a$k2 * a$sigma)
  d <- pmax(abs(r), 1e-10 * a$sigma)^2 / (a$k2 * a$sigma)
  1 / as.vector(.draw_invgauss(sqrt(g / d), g))
}

# Given its augmentation variable a probit or ALD row is a normal row, y ~ N(eta, var). Returns y and var (one number when it
# is the same in every row)
normal_rows <- function(cm, k, values, aug_k, y = decl_target(cm, k, values)) {
  fam <- cm$families[[k]]
  if (fam$type == "probit") return(list(y = aug_k, var = 1))
  if (fam$type == "ald") {
    a <- ald_terms(cm, k, values)
    return(list(y = y - a$shift * aug_k, var = a$k2 * a$sigma * aug_k))
  }
  sd <- if (is.null(fam$scale)) decl_args(cm, k, values)$sd else eval_decl_short(cm, k, fam$scale, values)
  list(y = if (isTRUE(fam$log_response)) log(y) else y, var = sd^2)
}

# The precision w of each row of declaration k (one number when it is the same in every row) and w * (y - c0), where c0 is
# the predictor without the block. The joint, curve and multivariate normal draws are built from these; child_normal_part()
# has the logit case once more, in C++. A new augmentation is added here, there and in augment()
row_weights <- function(cm, k, c0, values, aug_k, y = decl_target(cm, k, values)) {
  fam <- cm$families[[k]]
  if (fam$type == "logit") return(list(w = aug_k, wr = y - eval_decl_short(cm, k, fam$size, values) / 2 - aug_k * c0))
  r <- normal_rows(cm, k, values, aug_k, y)
  w <- 1 / r$var
  list(w = w, wr = w * (r$y - c0))
}

# ---- Normal blocks ------------------------------------------------------------

# Contribution of one child to the precision and the linear term of the block (summed by element).
# weight: weight of each row (1 for Gibbs, the posterior weights of the nodes for ECM)
child_normal_part <- function(cm, b, child, values, aug_k, weight = 1) {
  child <- child_at(cm, child, values)
  k <- child$decl
  fam <- cm$families[[k]]
  n <- cm$ir$decls[[k]]$n_rows
  aug_k <- if (is.null(aug_k)) numeric() else as.vector(aug_k)
  at <- function(x) {
    values[[b$var]][] <- x
    values
  }
  t <- affine_step(b, values)
  v0 <- at(0)
  v1 <- at(t)
  # The same as row_weights(), in C++ together with the predictor because this is the most frequent step: kind 0 is a logit
  # row, a1 its size; kind 1 a normal row, a1 its variance. Rows that do not read the block (elem is NA) are skipped
  if (fam$type == "logit") {
    kind <- 0L
    a1 <- row_arg(cm, k, fam$size, values)
    y <- decl_target(cm, k, values)
  } else {
    kind <- 1L
    r <- normal_rows(cm, k, values, aug_k)
    a1 <- list(x = dbl(r$var), rows = length(r$var), cols = 1L)
    y <- r$y
  }
  p <- .normal_part(kind, row_arg(cm, k, fam$eta, v0), row_arg(cm, k, fam$eta, v1), a1, v0, v1, dbl(y), aug_k,
    dbl(if (length(weight) == 1) weight else rep_len(weight, n)), as.integer(child$elem), as.integer(b$n_elem))
  if (t != 1) p[c("prec", "num")] <- list(p$prec / t^2, p$num / t)
  p
}

# Rows that read the block. NULL when every row reads it, so that pick() does not copy
used_rows <- function(elem) if (anyNA(elem)) which(!is.na(elem)) else NULL
pick <- function(x, rows) if (is.null(rows)) x else x[rows]

sum_by <- function(x, group, n) {
  if (is.double(x) && length(x) == length(group) && !is.matrix(x)) return(.sum_by(x, as.integer(group), as.integer(n)))
  out <- numeric(n)
  s <- rowsum(x, group, reorder = FALSE)
  out[as.integer(rownames(s))] <- s[, 1]
  out
}

# The part of the prior N(mean, sd), in the order of the elements
prior_normal_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  # Fixed elements have no prior row: put 1 for the precision, and enforce_fixed() puts back the original value
  # later
  prec <- rep(1, b$n_elem)
  num <- numeric(b$n_elem)
  prec[e] <- 1 / a$sd^2
  num[e] <- a$mean / a$sd^2
  list(prec = prec, num = num)
}

# ---- Bayesian lasso (Park & Casella, 2008) -----------------------------------------------
# Laplace(mu, s) = mixture of the normal N(mu, tau2) over tau2 ~ Exp(rate = 1 / (2 s^2)). Given x,
# 1 / tau2 ~ inverse Gaussian(mean = 1 / (s |x - mu|), shape = 1 / s^2). tau2 is kept in the state of the
# sampler, it is not a variable of the model
laplace_args <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  mu <- numeric(b$n_elem)
  s <- rep(1, b$n_elem)
  mu[e] <- a$mu
  s[e] <- 2 * a$sigma
  list(mu = mu, s = s)
}

lasso_draw <- function(cm, b, state, aug) {
  la <- laplace_args(cm, b, state$values)
  tau2 <- lasso_tau2_draw(cm, b, state$values)
  part <- normal_conditional(cm, b, state$values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  num <- part$num + la$mu / tau2
  state$values[[b$var]][] <- .draw_gauss(prec, num)
  state$values <- enforce_fixed(cm, state$values)
  state
}

# Scale variables of the lasso | coefficients: 1 / tau2 ~ inverse Gaussian(1 / (s |x - mu|), 1 / s^2)
lasso_tau2_draw <- function(cm, b, values) {
  la <- laplace_args(cm, b, values)
  d <- pmax(abs(values[[b$var]] - la$mu), 1e-12 * la$s)
  1 / .draw_invgauss(1 / (la$s * d), rep_len(1 / la$s^2, b$n_elem))
}

# Conditional normal of the block: the prior plus the part of each child declaration
normal_conditional <- function(cm, b, values, aug, with_prior = TRUE) {
  part <- if (with_prior && is_ald_prior(cm, b)) prior_ald_part(cm, b, values, aug) else
    if (with_prior) prior_normal_part(cm, b, values) else list(prec = numeric(b$n_elem), num = numeric(b$n_elem))
  for (child in b$children) {
    p <- child_normal_part(cm, b, child, values, aug[[as.character(child$decl)]])
    part$prec <- part$prec + p$prec
    part$num <- part$num + p$num
  }
  add_mvn_mean_parts(cm, b, values, part)
}

# multi_normal child declarations link the elements: the precision becomes a full matrix part$Q
add_mvn_mean_parts <- function(cm, b, values, part, part_fun = NULL) {
  if (length(b$mvn_children) == 0) return(part)
  Q <- diag(part$prec, b$n_elem)
  num <- part$num
  for (child in b$mvn_children) {
    p <- if (is.null(part_fun)) mvn_mean_part(cm, b, child, values) else part_fun(child)
    Q <- Q + p$Q
    num <- num + p$num
  }
  list(prec = diag(Q), num = num, Q = Q)
}

normal_draw <- function(cm, b, values, aug) {
  part <- normal_conditional(cm, b, values, aug)
  if (!is.null(part$Q)) {
    # The elements are correlated: fixed elements are taken as known, the others are drawn from the conditional
    # distribution given them
    values[[b$var]][] <- draw_given(part$Q, part$num, as.vector(values[[b$var]]), rep_len(b$free %||% TRUE, b$n_elem),
      rep(-Inf, b$n_elem), rep(Inf, b$n_elem))
    return(values)
  }
  if (cm$ir$decls[[b$prior_decl]]$truncated) {
    lim <- normal_limits(cm, b, values)
    x <- .draw_tgauss(part$prec, part$num, lim$lower, lim$upper)
  } else {
    x <- .draw_gauss(part$prec, part$num)
  }
  values[[b$var]][] <- x
  values
}

# ---- MH blocks ----------------------------------------------------------------

# A multi_normal() vector without a conjugate form is drawn by MH too
is_mh <- function(b) b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))

# The units of a block are the sets of its elements that share one value of the conditional density: the elements that some
# row reads together, or that ordered() links (plan_unit_block()). Without b$unit every element is a unit of its own.
# block_unit() gives the unit of each element, block_pos() its place in the unit
block_unit <- function(b) b$unit %||% seq_len(b$n_elem)
block_pos <- function(b) b$pos %||% rep(1L, b$n_elem)

# The unit that each row of a child declaration reads; NA for the rows that do not read the block
child_unit <- function(cm, b, child, values) {
  if (!is.null(child$unit_row) && !isTRUE(child$dynamic)) return(child$unit_row)
  elem <- child_at(cm, child, values)$elem
  if (is.null(elem)) stop(sprintf("jaba: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
  if (is.null(b$unit)) elem else b$unit[elem]
}

# Log conditional density of each unit (without augmentation variables): the prior plus the log densities of the rows
# that read it
block_target <- function(cm, b, values) {
  k <- b$prior_decl
  out <- order_penalty(cm, b, values[[b$var]])
  prior <- sum_by(decl_loglik(cm, k, values), block_unit(b)[cm$elem_of_row[[k]]], length(out))
  block_likelihood(cm, b, values, out + prior)
}

# Only the rows that read the block, added to out
block_likelihood <- function(cm, b, values, out = numeric(b$n_unit %||% b$n_elem)) {
  for (ch in b$children) out <- out + loglik_by(cm, ch$decl, values, child_unit(cm, b, ch, values), length(out))
  out
}

# Conversion between the support (lower, upper) and the unbounded scale (delegated directly to the unified
# bijection primitives of jaba.graph 0.6.0). s is two numbers, or a matrix with one row per element (the
# elements have different bounds, see elem_support())
to_free <- function(x, s) if (is.matrix(s)) map_elem(jaba.graph::ir_to_free, x, s) else jaba.graph::ir_to_free(x, s)

from_free <- function(u, s) if (is.matrix(s)) map_elem(jaba.graph::ir_from_free, u, s) else jaba.graph::ir_from_free(u, s)

# log |dx / du|
log_jacobian <- function(u, s) if (is.matrix(s)) map_elem(jaba.graph::ir_log_jacobian, u, s) else jaba.graph::ir_log_jacobian(u, s)

in_open_support <- function(x, s) if (is.matrix(s)) is.finite(x) & is.finite(to_free(x, s)) else jaba.graph::ir_in_open_support(x, s)

# Each element uses its own bounds. Elements with the same bounds are computed together
map_elem <- function(f, x, s) {
  if (length(x) != nrow(s)) stop("jaba: internal error, one row of bounds per element is needed", call. = FALSE)
  key <- match(s[, 1], s[, 1]) + (match(s[, 2], s[, 2]) - 1) * nrow(s)
  for (e in split(seq_along(x), key)) x[e] <- f(x[e], s[e[1L], ])
  x
}

# Some of the elements of a support, one of its sides, which elements have no range
sup_at <- function(s, e) if (is.matrix(s)) s[e, , drop = FALSE] else s
sup_side <- function(s, side) if (is.matrix(s)) s[, side] else s[side]
sup_open <- function(s) if (is.null(s)) TRUE else is.infinite(sup_side(s, 1)) & is.infinite(sup_side(s, 2))

# Own bounds of each element (they differ when the lower and upper bounds are data vectors). When all are the
# same this is block_support(). Bounds that read unknowns do not count
elem_support <- function(cm, k) {
  s <- block_support(cm, k)
  d <- cm$ir$decls[[k]]
  if (!d$dist %in% names(dist_table) || !(d$truncated || d$dist == "dunif")) return(s)
  known <- \(e) !is.null(e) && !identical(e, quote(expr = )) && !any(all.vars(e) %in% cm$est_vars)
  n <- length(cm$values[[d$target]])
  e <- cm$elem_of_row[[k]]
  out <- cbind(rep(s[1], n), rep(s[2], n))
  if (d$dist == "dunif") {
    args <- jaba.graph::ir_dist_args(d)
    if (known(args$min)) out[e, 1] <- pmax(out[e, 1], eval_decl(cm, k, args$min, cm$values))
    if (known(args$max)) out[e, 2] <- pmin(out[e, 2], eval_decl(cm, k, args$max, cm$values))
  }
  if (d$truncated) {
    rhs <- as.list(d$rhs)
    if (known(rhs$lower_)) out[e, 1] <- pmax(out[e, 1], eval_decl(cm, k, rhs$lower_, cm$values))
    if (known(rhs$upper_)) out[e, 2] <- pmin(out[e, 2], eval_decl(cm, k, rhs$upper_, cm$values))
  }
  if (all(out[, 1] == out[1, 1]) && all(out[, 2] == out[1, 2])) return(out[1, ])
  out
}

# ECM and its standard errors clamp element by element inside the bounds, so the support of the block is
# replaced by the own bounds of each element. Gibbs uses the widest bounds: a proposal outside its own bounds
# has density 0 and is not accepted
elem_boxes <- function(cm, plan) {
  for (v in names(plan)) {
    b <- plan[[v]]
    if (!b$update %in% c("normal", "mh") || length(b$mvn_children) > 0 || is.matrix(b$support)) next
    s <- elem_support(cm, b$prior_decl)
    if (!is.matrix(s)) next
    plan[[v]]$support <- s
    # The unbounded scale of an ordering knows only one common lower bound
    plan[[v]]$ordered_tr <- NULL
  }
  plan
}

# One random walk step: one element of every unit is proposed at a time, and it is accepted by the density of its unit. The
# density of a unit depends only on its own elements, so for the next position the units that moved take the new value and
# the others keep the old one
mh_step <- function(cm, b, state) {
  v <- b$var
  unit <- block_unit(b)
  pos <- block_pos(b)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  cur <- NULL
  for (h in seq_len(max(pos))) {
    sel <- which(pos == h & free)
    if (length(sel) == 0) next
    at <- unit[sel]
    s <- sup_at(b$support, sel)
    values <- state$values
    u <- to_free(values[[v]][sel], s)
    u_new <- u + state$step[[v]][sel] * stats::rnorm(length(sel))
    x_new <- from_free(u_new, s)
    values[[v]][sel] <- x_new
    if (is.null(cur)) cur <- block_target(cm, b, state$values)
    new <- block_target(cm, b, values)
    log_ratio <- new[at] + log_jacobian(u_new, s) - cur[at] - log_jacobian(u, s)
    accept <- in_open_support(x_new, s) & is.finite(new[at]) & (log(stats::runif(length(sel))) < log_ratio)
    accept[is.na(accept)] <- FALSE
    cur[at[accept]] <- new[at[accept]]
    state$values[[v]][sel[accept]] <- x_new[accept]
    for (k in c("accepted", "batch_accepted")) state[[k]][[v]][sel] <- state[[k]][[v]][sel] + accept
    for (k in c("tries", "batch_tries")) state[[k]][[v]][sel] <- state[[k]][[v]][sel] + 1
  }
  state
}
