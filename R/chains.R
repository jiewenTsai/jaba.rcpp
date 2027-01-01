# Several chains, starting values, thinning, running means, progress and continuation ---------

# Checks the settings and fills in the defaults. o holds the settings given by the user (those not given are
# absent or NULL)
gibbs_settings <- function(cm, o, n_iter = NULL, n_burn = NULL) {
  whole <- function(x, name, least) {
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < least || x != round(x)) {
      stop(sprintf("jaba: `%s` must be one whole number, %d or more", name, least), call. = FALSE)
    }
    as.integer(x)
  }
  s <- list(n_iter = whole(n_iter %||% 2000, "n_iter", 1L), n_burn = whole(n_burn %||% 1000, "n_burn", 0L),
    thin = whole(o$thin %||% 1, "thin", 1L), monitor = o$monitor %||% setdiff(named_vars(cm), cm$cml$excluded),
    rng = match.arg(o$rng %||% "stream", c("stream", "r")), mh = match.arg(o$mh %||% "newton", c("newton", "rw")),
    moves = o$moves %||% TRUE, keep_mean = o$keep_mean, keep_burn = isTRUE(o$keep_burn),
    progress = isTRUE(o$progress))
  check_kept(s$n_iter, s$thin)
  check_monitor(cm, s$monitor, "monitor")
  check_monitor(cm, s$keep_mean, "keep_mean")
  s
}

# The posterior standard deviation and R-hat need at least two draws
check_kept <- function(n_iter, thin) {
  kept <- n_iter %/% thin
  if (kept < 2) {
    stop(sprintf("jaba: n_iter = %d with thin = %d keeps %d draw%s of each chain; at least 2 are needed", as.integer(n_iter), as.integer(thin),
      as.integer(kept), if (kept == 1) "" else "s"), call. = FALSE)
  }
}

check_monitor <- function(cm, vars, arg) {
  choices <- setdiff(named_vars(cm), cm$cml$excluded)
  bad <- setdiff(vars, choices)
  if (length(bad) == 0) return(invisible())
  stop(sprintf("jaba: `%s` in `%s` is not an estimated variable.%s The variables are: %s", bad[1], arg, did_you_mean(bad[1], choices),
    paste(choices, collapse = ", ")), call. = FALSE)
}

check_count <- function(chains) {
  if (!is.numeric(chains) || length(chains) != 1L || !is.finite(chains) || chains < 1 || chains != round(chains)) {
    stop("jaba: `chains` must be one whole number, 1 or more", call. = FALSE)
  }
  as.integer(chains)
}

# Runs run(init, k) once for each chain, then combines them
run_chains <- function(cm, init, chains, run, random = TRUE, plan = NULL) {
  chains <- check_count(chains)
  first <- chain_inits(cm, init, chains, random, plan)
  fits <- lapply(seq_len(chains), \(k) run(first(k), k))
  fits <- warn_slow(fits)
  if (chains == 1L) fits[[1]] else gibbs_combine(fits)
}

gibbs_chains <- function(cm, plan, s, init, chains) {
  from <- cm
  if (is.null(init) || is.list(init) && !is.null(names(init)) || identical(init, "random")) {
    from$values <- flat_start(cm, plan, if (is.list(init)) names(init))
  }
  # The starting values of flat() priors are determined by the data. When only some starting values are given, so
  # are the others
  if (!identical(from$values, cm$values) && !inherits(init, c("jaba_cond_ecm", "jaba_cond_gibbs"))) {
    if (is.list(init)) init <- utils::modifyList(from$values[cm$est_vars], init) else if (is.null(init) && chains == 1L) init <- from$values[cm$est_vars]
  }
  run_chains(from, init, chains, \(init, k) gibbs_run(cm, plan, s, init, c(k, chains)), plan = plan)
}

# ---- Starting values --------------------------------------------------------------------

# Returns a function: the starting values of chain k (NULL is the model's own starting values).
# Random numbers are used only just before each chain starts. random = FALSE: without init every chain starts
# from the same point (collapse = TRUE starts from the mode)
chain_inits <- function(cm, init, chains, random = TRUE, plan = NULL) {
  spread <- if (is.null(init) && chains > 1L && random || identical(init, "random")) start_spread(cm, plan %||% cond_plan(cm), cm$values)
  if (is.null(init)) {
    if (chains == 1L || !random) return(\(k) NULL)
    return(\(k) random_start(cm, spread))
  }
  if (is.character(init)) {
    if (!identical(init, "random")) stop("jaba: `init` must be \"random\", a fit, or a list of starting values", call. = FALSE)
    return(\(k) random_start(cm, spread))
  }
  if (inherits(init, fit_classes)) return(fit_starts(cm, init, chains))
  if (!is.list(init)) stop("jaba: `init` must be \"random\", a fit, or a list of starting values", call. = FALSE)
  if (is_per_chain(init)) {
    if (length(init) != chains) {
      stop(sprintf("jaba: `init` holds %d sets of starting values but `chains` is %d", length(init), chains), call. = FALSE)
    }
    return(\(k) init[[k]])
  }
  \(k) init
}

# One set per chain: a list without names in which every element is a list
is_per_chain <- function(init) {
  is.list(init) && is.null(names(init)) && length(init) > 0L && all(vapply(init, is.list, logical(1)))
}

# Adds a perturbation on the unbounded scale to the starting values of the model. For variables without a range
# the size of the perturbation follows spread (start_spread()) and does not depend on the units of the data.
# Categorical variables and probability vectors are replaced too, as long as this does not make the density 0
random_start <- function(cm, spread = list(), sd = 0.5) {
  tidy <- function(values) {
    values <- enforce_fixed(cm, values)
    for (v in names(cm$ordered)) values[[v]][] <- sort_along(values[[v]], cm$ordered[[v]]$axis)
    values
  }
  for (discrete in c(TRUE, FALSE)) for (i in 1:10) {
    values <- tidy(jitter_values(cm, cm$values, include_discrete = discrete, sd = sd, spread = spread))
    if (isTRUE(is.finite(suppressWarnings(full_logjoint(cm, values))))) return(values)
  }
  cm$values
}

# Starts from another fit. With only one chain it is that point; with several, a perturbation of the size of the
# standard error is added
fit_starts <- function(cm, fit, chains) {
  check_same_model(cm, fit$cm)
  if (inherits(fit, "jaba_cond_gibbs")) {
    last <- lapply(fit$resume$chains, \(x) x$state$values)
    if (length(last) == 0) last <- list(fit$values)
    if (is.null(last[[1]])) stop("jaba: this result holds no state to start from; give a named list of starting values in `init`", call. = FALSE)
    return(\(k) last[[(k - 1L) %% length(last) + 1L]][cm$est_vars])
  }
  if (length(fit[["collapse"]]$cm$cml) > 0 || inherits(fit, "jaba_cond_cml")) {
    stop("jaba: a conditional likelihood fit cannot start the sampler; give a named list of starting values in `init`", call. = FALSE)
  }
  at <- fit$values[cm$est_vars]
  spread <- lapply(at, \(x) numeric(length(x)))
  latent <- fit$setup$latent
  if (length(latent) > 0 && is.numeric(fit$eap) && length(fit$eap) == length(unlist(at[latent]))) {
    from <- 0
    for (v in latent) {
      e <- from + seq_along(at[[v]])
      at[[v]][] <- fit$eap[e]
      spread[[v]] <- fit$psd[e]
      from <- max(e)
    }
  }
  at <- enforce_fixed(cm, replace(cm$values, names(at), at))
  if (chains == 1L) return(\(k) at[cm$est_vars])
  se <- tryCatch(suppressWarnings(cond_se(fit)$se), error = function(e) NULL)
  for (v in names(se)) if (length(se[[v]]) == length(spread[[v]])) spread[[v]] <- as.vector(se[[v]])
  \(k) {
    for (v in cm$est_vars) {
      d <- cm$ir$decls[[defining_decl(cm, v)]]
      if (d$dist %in% vec_dists || is_discrete_var(cm, v)) next
      s <- elem_support(cm, defining_decl(cm, v))
      x <- as.vector(at[[v]])
      u <- to_free(x, s)
      # Standard error on the unbounded scale: divided by dx/du
      size <- spread[[v]] / exp(log_jacobian(u, s))
      size[!is.finite(size)] <- 0
      u[!is.finite(u)] <- 0
      at[[v]][] <- from_free(u + pmin(size, 2) * stats::rnorm(length(u)), s)
    }
    at <- enforce_fixed(cm, at)
    for (v in names(cm$ordered)) at[[v]][] <- sort_along(at[[v]], cm$ordered[[v]]$axis)
    at[cm$est_vars]
  }
}

# The fits that `init = ` accepts
fit_classes <- c("jaba_cond_ecm", "jaba_cond_gibbs")

# When init is a fit, takes out its estimates (cond_ecm()); anything else is returned as it is
fit_values <- function(cm, init) {
  if (!inherits(init, fit_classes)) return(init)
  check_same_model(cm, init$cm)
  init$values[intersect(names(init$values), cm$est_vars)]
}

# The fit used as the starting point must be of the same model and the same data
check_same_model <- function(cm, other) {
  a <- cm$source
  b <- other$source
  if (is.null(a) || is.null(b)) return(invisible())
  what <- NULL
  for (v in union(names(a$data), names(b$data))) {
    if (isTRUE(all.equal(a$data[[v]], b$data[[v]], check.attributes = FALSE))) next
    what <- sprintf("its data are different (`%s`)", v)
    break
  }
  if (is.null(what) && !identical(deparse(a$model$expr), deparse(b$model$expr))) what <- "it is from another model"
  if (is.null(what)) return(invisible())
  stop(sprintf("jaba: this fit cannot be used as `init`: %s. To use some of its values, give a named list: init = fit$values[c(\"a\", \"b\")]", what),
    call. = FALSE)
}

# ---- Running means (keep_mean) --------------------------------------------------------------
# Count, mean and sum of squared deviations of each chain (Welford). Computed at every sweep, not affected by
# thin

mean_start <- function(cm, vars, values) {
  lapply(stats::setNames(vars, vars), \(v) list(n = 0, mean = numeric(length(values[[v]])), ss = numeric(length(values[[v]]))))
}

mean_add <- function(acc, values) {
  for (v in names(acc)) {
    a <- acc[[v]]
    x <- as.vector(values[[v]])
    n <- a$n + 1
    d <- x - a$mean
    m <- a$mean + d / n
    acc[[v]] <- list(n = n, mean = m, ss = a$ss + d * (x - m))
  }
  acc
}

# Two chains combined
mean_pool <- function(a, b) {
  n <- a$n + b$n
  d <- b$mean - a$mean
  list(n = n, mean = a$mean + d * b$n / n, ss = a$ss + b$ss + d^2 * a$n * b$n / n)
}

mean_result <- function(cm, acc) {
  lapply(stats::setNames(names(acc), names(acc)), \(v) {
    a <- acc[[v]]
    data.frame(mean = a$mean, sd = sqrt(a$ss / max(a$n - 1, 1)), row.names = elem_names(v, length(a$mean), cm))
  })
}

# ---- Combining --------------------------------------------------------------------------

# Combines several chains into one result: draws holds one chain after another, chain records which chain each
# row belongs to. The other fields are those of the first chain; the eap and psd by person, and mean, are
# combined over the chains (psd^2 is the mean of the within-chain variances plus the between-chain variance
# of eap)
gibbs_combine <- function(fits) {
  out <- fits[[1]]
  n <- vapply(fits, \(f) nrow(f$draws), integer(1))
  out$draws <- do.call(rbind, lapply(fits, \(f) f$draws))
  out$chain <- rep(seq_along(fits), n)
  if (!is.null(out$burn)) {
    out$burn_chain <- rep(seq_along(fits), vapply(fits, \(f) nrow(f$burn), integer(1)))
    out$burn <- do.call(rbind, lapply(fits, `[[`, "burn"))
  }
  out$n_chains <- length(fits)
  if (length(fits) > 1L && is.numeric(out$eap) && is.numeric(out$psd) && all(n == n[1])) {
    eap <- vapply(fits, \(f) as.vector(f$eap), numeric(length(out$eap)))
    psd <- vapply(fits, \(f) as.vector(f$psd), numeric(length(out$psd)))
    eap <- matrix(eap, ncol = length(fits))
    psd <- matrix(psd, ncol = length(fits))
    centre <- rowMeans(eap)
    pooled <- sqrt(rowMeans(psd^2) + rowMeans((eap - centre)^2))
    out$eap[] <- centre
    out$psd[] <- pooled
  }
  if (!is.null(out$resume)) {
    out$resume$chains <- lapply(fits, \(f) f$resume$chains[[1]])
    if (!is.null(out$mean)) {
      acc <- lapply(out$resume$chains, `[[`, "mean_acc")
      out$mean <- mean_result(out$cm, Reduce(\(a, b) Map(mean_pool, a, b), acc))
    }
  }
  out
}

# collapse = TRUE has no thin of its own: thinned after all draws are made
thin_draws <- function(fit, thin) {
  if (thin > 1) fit$draws <- fit$draws[seq(thin, nrow(fit$draws), by = thin), , drop = FALSE]
  fit
}

# ---- Progress ---------------------------------------------------------------------------

# Prints at most once per second, on the same line (standard error). Short runs print nothing
progress_printer <- function(which, total, burn) {
  t0 <- last <- proc.time()[[3]]
  shown <- FALSE
  function(i) {
    now <- proc.time()[[3]]
    if (i < total && now - last < 1) return(invisible())
    if (i == total && !shown) return(invisible())
    last <<- now
    shown <<- TRUE
    left <- (now - t0) / i * (total - i)
    cat(sprintf("\r%-70s", progress_line(which, i, total, burn, left)), if (i == total) "\n", sep = "", file = stderr())
  }
}

progress_line <- function(which, i, total, burn, left) {
  sprintf("chain %d of %d: %3.0f%%%s, %s left", as.integer(which[1]), as.integer(which[2]), 100 * i / total, if (i <= burn) " (burn-in)" else "",
    if (left >= 90) sprintf("%.0f min", left / 60) else sprintf("%.0f s", left))
}

# ---- Continuation -----------------------------------------------------------------------

# gibbs(init = earlier draws): each chain continues from where it stopped, and the new draws are appended. There
# is no new burn-in, and the step sizes do not change.
# With one chain and an unbroken random number stream, the result is the same as that of one longer run
continue_draws <- function(fit, n_iter, progress = interactive()) {
  r <- fit$resume
  if (is.null(r)) {
    stop("jaba: this fit cannot be continued: after integrate_out() the chains keep no state. Run it again with more `draws`", call. = FALSE)
  }
  s <- r$settings
  s$n_iter <- n_iter
  s <- gibbs_settings(fit$cm, utils::modifyList(s, list(thin = 1L, progress = progress)), n_iter, 0)
  s$thin <- r$settings$thin
  n <- length(r$chains)
  chain <- fit$chain %||% rep(1L, nrow(fit$draws))
  fits <- lapply(seq_len(n), \(k) {
    more <- gibbs_run(fit$cm, fit$plan, s, which = c(k, n), resume = r$chains[[k]])
    more$draws <- rbind(fit$draws[chain == k, , drop = FALSE], more$draws)
    more$resume$settings <- r$settings
    if (!is.null(fit$burn)) more$burn <- fit$burn[(fit$burn_chain %||% rep(1L, nrow(fit$burn))) == k, , drop = FALSE]
    more
  })
  fits <- warn_slow(fits)
  out <- if (n == 1) fits[[1]] else gibbs_combine(fits)
  out
}

# Sorts along axis from small to large
sort_along <- function(x, axis = NULL) {
  dims <- dim(x) %||% length(x)
  if (length(dims) == 1) return(sort(x))
  axis <- axis %||% length(dims)
  other <- setdiff(seq_along(dims), axis)
  out <- apply(array(x, dims), other, sort)
  out <- aperm(array(out, c(dims[axis], dims[other])), order(c(axis, other)))
  x[] <- as.vector(out)
  x
}
