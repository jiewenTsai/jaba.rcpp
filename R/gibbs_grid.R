# Marginal sampling: ability integrated out numerically as in ECM, persons with the same posterior merged ---
#
# The target is the marginal posterior of the parameters: the prior times exp(marginal target of ECM), that is,
# the distribution whose mode cond_ecm(prior = "map") finds.
# These are the two parts of a collapsed Gibbs:
#   1. parameters | data (ability integrated out): there is no ready conditional distribution, so MH is used
#   2. ability | parameters, data: an exact discrete distribution on the grid. It is not drawn here; its mean
#      and variance are averaged directly over the draws (Rao-Blackwell), which gives eap and psd of each person
# Part 1 makes one move per round, chosen at random from three kinds. The choice does not look at the current
# position and each kind keeps the target distribution by itself, so the mixture keeps it too (Tierney 1994).
# S is the inverse of the negative Hessian on the free scale, L L' = S:
#   independent proposals: 0.8 N(m, S) + 0.2 t4(m, S). With only the normal, "target divided by proposal" has no
#     upper bound when the tails of the posterior are heavier; the chain is rarely proposed to the tails and
#     hardly leaves them once there (Mengersen and Tweedie 1996), so the spread is too small and differs between
#     seeds. With the t mixed in there is an upper bound. With only the t the acceptance rate drops a lot in
#     high dimensions (121 dimensions: 0.11 against 0.43 for the normal)
#   random walk: u' = u + rw L z. Does most of the work when the acceptance rate of the independent proposals
#     is low
#   data augmentation on the grid: draw one node for each person from the conditional distribution of ability on
#     the grid (these are the weights of the E step), then update the parameters for one round with the
#     conditional distributions of cond_gibbs(); ability is drawn again every time and not kept for the next
#     round (Tanner and Wong 1987). In models such as slope * (theta - b) the range of the difficulty gets wider
#     where the slope is small (a funnel); proposals with a fixed scale cannot move there, while the conditional
#     distribution gets wider by itself. The cost depends on the number of persons, so with many merged persons
#     it is done less often (see grid_da())
# The independent proposals and the random walk each compute the marginal target once; the cost depends on the
# number of classes, not on the number of persons.
# The gradient uses the EM identity: the gradient of the marginal target equals the gradient of the expected
# complete-data log-likelihood (with the posterior weights fixed), so the expected_*_target() of ECM are
# differenced directly, and a block needs only a few evaluations. The Hessian takes differences of the gradient.
# A fixed grid (one-dimensional normal whose prior has no parameters) is set at the beginning and does not move
# during sampling.
# An adaptive grid (the nodes of each person are placed at the conditional mode of that person; used when the
# prior has parameters) is placed again by the current set of parameters every time the target is computed: if
# the grid were placed only once at the ECM solution, the nodes would no longer match the integrand once the
# parameters have gone far (for example when the standard deviation of ability has become half as large), and
# the target would be wrong away from the ECM solution. With the grid placed again, the grid is a function of
# the parameters, the target is still a function of the parameters, and MH holds as before.
# These models do no sweep: the nodes move, so "the conditional distribution of the parameters given the nodes"
# is not the one that the engine uses.
# Without the sweep, only the first two kinds of moves reach the lower tail of a scale parameter (log on the
# free scale). That tail is exponential (the density is like e^u), and proposals with a fixed scale rarely get
# into it. So one more kind of move is then added: pick a bounded parameter and do slice sampling along its
# coordinate (Neal 2003, stepping out and shrinking); the width of the slice stretches along with the tail by
# itself.

# Elementwise contribution (or by coordinate for ordered) to the log Jacobian
block_elem_log_jacobian <- function(b, u) {
  if (!is.null(b$ordered_tr)) return(ifelse(b$ordered_tr$is_log, u, 0))
  log_jacobian(u, b$support)
}

# log |dx / du| on the free scale, for blocks whose transformation is not elementwise
block_log_jacobian <- function(b, u) {
  if (b$update == "dirichlet") {
    x <- block_from_free(b, u, ordered_free = TRUE)
    return(sum(log(x)))
  }
  if (b$update %in% c("invwishart", "wishart")) {
    # x = L L', u is the lower triangle of L with the log of the diagonal: |dx / dL| = 2^p prod L_ii^(p - i + 1),
    # |dL / du| = prod L_ii
    p <- b$dim
    L <- matrix(0, p, p)
    L[lower.tri(L, diag = TRUE)] <- u
    return(p * log(2) + sum((p - seq_len(p) + 2) * diag(L)))
  }
  sum(block_elem_log_jacobian(b, u)[rep_len(b$free %||% TRUE, length(u))])
}

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

# Starting point: the mode of ECM, the frame of the marginal posterior, the mode and the curvature on the free
# scale. When ECM stops at a saddle point (for example with the slopes of the NRM starting from 0, symmetric in
# sign), the negative Hessian is not positive definite and the normal approximation has no meaning.
# Walk out along the most negative direction and run ECM again from there, at most twice. If there is still no mode,
# start once more from perturbed starting values, again with at most two such walks (at most 6 attempts altogether)
grid_start <- function(cm, plan, n_nodes = NULL, init = NULL) {
  if (!is.null(init)) init <- grid_init(cm, init)
  # With a constant prior the sampling uses a fixed grid: the nodes do not move with the parameters, only then is
  # data augmentation on the grid possible
  adaptive <- if (moving_grid(cm, plan)) FALSE
  fit_from <- function(init) ecm_fit(cm, plan, "map", n_nodes, 1000, 1e-6, init, TRUE, adaptive, 6, NULL, FALSE, 1, TRUE)
  start <- NULL
  jittered <- FALSE
  escapes <- 0
  for (attempt in 1:6) {
    start <- start %||% fit_from(init)
    ccm <- start$collapse$cm %||% start$cm
    cplan <- start$collapse$plan %||% start$plan
    setup <- start$collapse$setup %||% start$setup
    blocks <- cplan[setup$params]
    if (is.null(setup$latent) || isTRUE(setup$has_discrete) || isTRUE(setup$discrete)) {
      stop("jaba: collapse = TRUE needs quadrature() variables (enumerate() variables are not supported)", call. = FALSE)
    }
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- start$values
    m <- marginal_frame(ccm, setup, blocks, start$values)
    t1 <- proc.time()[[3]]
    lap <- marginal_laplace(m)
    if (m$n_far > 0 && (isTRUE(lap$failed) || !is.null(lap$downhill) || !lap$converged)) {
      # Some element is extremely close to a bound (or extremely far away) and no mode was found from there: take it
      # as being at the bound, and search again from a little inside
      m <- marginal_frame(ccm, setup, blocks, start$values, clamp_far = TRUE)
      lap <- marginal_laplace(m)
    }
    saddle <- !isTRUE(lap$failed) && !is.null(lap$downhill)
    bad <- isTRUE(lap$failed) || saddle || !lap$converged
    if (!bad || attempt == 6) break
    if (saddle && m$n_edge == 0 && escapes < 2) {
      # Saddle point: walk out along the direction that bends upwards and run ECM again. When both sides are equally
      # high (mirrored modes) both are run and the one with the larger sum of the parameter values is taken, so that
      # the result does not change sides with the rounding error
      escapes <- escapes + 1
      fits <- lapply(grid_escape(m, lap$downhill), \(v) {
        init <- cm$values
        init[setup$params] <- v[setup$params]
        fit_from(enforce_fixed(cm, init))
      })
      top <- vapply(fits, \(f) utils::tail(f$objective, 1), numeric(1))
      best_top <- max(top, na.rm = TRUE)
      near <- if (is.finite(best_top)) which(is.finite(top) & top >= best_top - 1e-6 * (1 + abs(best_top))) else seq_along(fits)
      size <- vapply(fits[near], \(f) sum(unlist(f$values[setup$params])), numeric(1))
      start <- fits[[near[which.max(size)]]]
      next
    }
    # Other cases: ECM stopped at a place without a mode. Common in hierarchical models: with b of b ~ normal(0, sg)
    # starting from 0, sg drops to 0 in one step, which is a singular point of the joint density. Run once more from
    # perturbed starting values
    if (jittered) break
    jittered <- TRUE
    escapes <- 0
    start <- fit_from(enforce_fixed(cm, jitter_values(cm, init %||% cm$values)))
  }
  if (isTRUE(lap$failed) || (bad && m$n_edge > 0)) {
    # A chain that starts from here gets stuck next to the singular point and its results are wrong, so it is not
    # run
    stop("jaba: the ECM fit that starts the sampler is not near a mode of the marginal posterior: ",
      if (isTRUE(lap$failed)) "the curvature there is not finite" else "a parameter is on its bound and no mode was found from there",
      " (as when the scale of a hierarchical prior goes to 0). ",
      if (is.null(init)) "Give starting values with `init`, or use collapse = FALSE" else "Use collapse = FALSE, or try other values for `init`",
      call. = FALSE)
  }
  if (bad) {
    warning("jaba: the ECM fit that starts the sampler is not at a mode (",
      if (saddle) "the curvature there is not negative definite" else "the search for the mode did not finish",
      "); the independent proposals may be poor. Give other starting values with `init`", call. = FALSE)
  }
  list(start = start, setup = setup, m = m, lap = lap, t1 = t1)
}

# Starting values given by the user: may hold only some of the variables, the shape follows the model, and
# elements fixed with fix() cannot be changed
grid_init <- function(cm, init) {
  init <- fit_values(cm, init)
  if (!is.list(init) || is.null(names(init)) || !all(names(init) %in% names(cm$values))) {
    stop("jaba: `init` must be a fit of this model, or a named list of its variables, like `cm$values`", call. = FALSE)
  }
  values <- cm$values
  for (v in names(init)) {
    if (v %in% names(held_whole(cm))) next
    if (!v %in% cm$est_vars) {
      if (!identical(init[[v]], values[[v]])) {
        stop(sprintf("jaba: `init$%s` cannot change a data variable", v), call. = FALSE)
      }
      next
    }
    x <- init[[v]]
    if (!is.numeric(x) || length(x) != length(values[[v]]) || !all(is.finite(x))) {
      stop(sprintf("jaba: `init$%s` must be %d finite numbers. It has %d%s", v, length(values[[v]]), length(x),
        if (is.numeric(x) && all(is.finite(x))) "" else ", and not all are finite numbers"), call. = FALSE)
    }
    attributes(x) <- attributes(values[[v]])
    values[[v]] <- x
  }
  values <- enforce_fixed(cm, values)
  check_start(cm, values, names(init), "`init` value")
  values
}

gibbs_grid <- function(cm, plan, n_iter, n_burn, monitor = NULL, n_nodes = NULL, n_weights = NULL, init = NULL) {
  if (!is.null(cm$cml)) stop("jaba: collapse = TRUE is not for conditional likelihood models (they do not depend on the number of persons)", call. = FALSE)
  if (length(cm$latent$laplace) > 0) {
    stop(sprintf("jaba: collapse = TRUE does not integrate `%s`, which is marked laplace(). Use collapse = FALSE", cm$latent$laplace[1]), call. = FALSE)
  }
  # The likelihood of a quantile model has kinks in ability, so the integral on the grid jumps up and down with
  # the parameters (a single draw can be off by up to two log units), and the chain is drawn to false peaks of the
  # grid
  bent <- vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && d$dist == "dald" && any(c(d$target, all.vars(d$rhs)) %in% cm$latent$quadrature), TRUE)
  if (any(bent)) {
    stop(sprintf(paste0("jaba: collapse = TRUE does not cover this quantile model: the asymmetric_laplace() rows of `%s` have kinks in `%s`, ",
      "and an integral on a grid is too coarse for them. Use collapse = FALSE, which samples from the exact posterior"), cm$ir$decls[[which(bent)[1]]]$target,
      intersect(c(all.vars(cm$ir$decls[[which(bent)[1]]]$rhs), cm$ir$decls[[which(bent)[1]]]$target), cm$latent$quadrature)[1]), call. = FALSE)
  }
  # The augmentation variables in the sweep use the parallel random number stream (its seed comes from the random
  # numbers of R, so set.seed() still reproduces the results), whatever the setting of the user is
  old <- options(jaba.rng = "stream")
  on.exit(options(old), add = TRUE)
  t0 <- proc.time()[[3]]
  st <- grid_start(cm, plan, n_nodes, init)
  start <- st$start
  setup <- st$setup
  m <- st$m
  lap <- st$lap
  t1 <- st$t1
  gap <- start$grid_check$change
  if (isTRUE(abs(gap) > 0.1)) {
    warn_as("jaba_coarse_grid", sprintf(paste0("the grid of collapse = TRUE is too coarse: at the starting point the log posterior moves by %.2g on a finer grid, ",
      "so the draws can be wrong. Use more `n_nodes`, or collapse = FALSE"), gap))
  }
  monitor <- monitor %||% setup$params
  if (!all(monitor %in% setup$params)) {
    stop("jaba: with collapse = TRUE only the parameters can be monitored; the quadrature variable is summarized in `eap` and `psd`", call. = FALSE)
  }
  t2 <- proc.time()[[3]]
  u <- lap$mode
  cur <- m$lp(u)
  # Centre and scale of the proposals. At first the normal approximation at the mode; after the first half of the
  # burn-in they are replaced by the mean and covariance of the draws themselves (see the loop)
  prop <- list(center = lap$mode, R = lap$R, adapted = FALSE, df = 4, share_t = 0.2)
  da <- grid_da(cm, plan, start, setup, m, cur, lap)
  values <- m$values_at(u)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]), cm)))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  size <- setup$freq %||% rep(1, nrow(cur$weights))
  # The weights of the bifactor are "units × nodes squared", not one row per person, so ability is not summarised
  # here
  eta <- if (is.null(setup$bifactor)) node_values(setup, nrow(cur$weights))
  moments <- function(state) {
    if (is.null(eta)) return(list(m1 = 0, m2 = 0))
    # The nodes of an adaptive grid follow this set of parameters
    x <- if (m$adaptive) node_values(state$setup, nrow(state$weights)) else eta
    p <- state$weights / size
    m1_mat <- vapply(seq_len(dim(x)[3]), \(d) rowSums(p * x[, , d]), numeric(nrow(p)))
    m2_mat <- vapply(seq_len(dim(x)[3]), \(d) rowSums(p * x[, , d]^2), numeric(nrow(p)))
    list(m1 = matrix(m1_mat, nrow = nrow(p), ncol = dim(x)[3]),
      m2 = matrix(m2_mat, nrow = nrow(p), ncol = dim(x)[3]))
  }
  mom <- moments(cur)
  m1 <- m2 <- 0
  # The burn-in has two halves. In the first half independent proposals and the random walk get half each; at its
  # end the centre and scale of the proposals are replaced by the mean and covariance of these draws (shrunk
  # towards the normal approximation). The second half measures the acceptance rate of the independent proposals,
  # and at the end of the burn-in the share p_rw of the random walk is set. The step length of the random walk is
  # tuned during the whole burn-in (target acceptance rate 0.25). After the burn-in nothing is tuned any more
  p_da <- if (is.null(da)) 0 else da$share
  p_rw <- 0.5
  rw <- 2.38 / sqrt(m$p)
  half <- floor(n_burn / 2)
  path <- matrix(NA_real_, half, m$p)
  tune <- c(rw_tries = 0, rw_hits = 0, indep_tries = 0, indep_hits = 0, hmc_tries = 0)
  count <- c(rw_tries = 0, rw_hits = 0, indep_tries = 0, indep_hits = 0, da_tries = 0, slice_tries = 0, hmc_tries = 0, hmc_hits = 0)
  # Models with a separate grid for each person have no sweep, and with many parameters neither the independent
  # proposals nor the random walk can move: 60% of the moves become Hamiltonian moves.
  # Whether this pays is judged by the number of evaluations (not by time, so that the same seed gives the same
  # result), and it is decided at the start and not changed during sampling.
  # The random walk gets about 0.33 / p effective draws per evaluation; a Hamiltonian move takes four gradients
  # and gets one
  p_hmc <- if (is.null(da) && m$adaptive && m$p > 5 && 1 / (4 * m$grad_evals) > 0.33 / m$p) 0.6 else 0
  eps <- 0.6
  # Coordinate slices are done only for models without the sweep (not when the sweep is switched off by the switch
  # for tests)
  p_slice <- if (is.null(da) && length(m$slice) > 0 && !isTRUE(getOption("jaba.collapse_da") == 0)) 0.1 else 0
  for (it in seq_len(n_burn + n_iter)) {
    kind <- if (stats::runif(1) < p_da) "da" else if (p_slice > 0 && stats::runif(1) < p_slice) "slice" else if (p_hmc > 0 && stats::runif(1) < p_hmc) "hmc" else if (stats::runif(1) < p_rw) "rw" else "indep"
    if (kind == "slice") {
      at <- grid_slice(m, u, cur, m$slice[ceiling(stats::runif(1) * length(m$slice))], sqrt(colSums(prop$R^2)))
      u <- at$u
      cur <- at$state
      ok <- TRUE
    } else if (kind == "hmc") {
      at <- grid_hmc(m, u, cur, prop$R, eps)
      ok <- at$ok
      # During burn-in the step length is tuned towards an acceptance rate of 0.8
      if (it <= n_burn) eps <- min(1.5, eps * exp((at$accept - 0.8) / sqrt(1 + tune[["hmc_tries"]])))
      if (ok) {
        u <- at$u
        cur <- at$state
      }
    } else if (kind == "da") {
      da$state$it <- it
      da$state <- da$sweep(da$state, values, cur$weights)
      # The step lengths of the MH blocks in the sweep are tuned only during burn-in, and the acceptance counts are
      # set to zero at its end (the reported acceptance rate is the one after burn-in)
      if (it <= n_burn && da$state$n_sweeps %% 20 == 0) da$state <- adapt_steps(da$state)
      u <- m$free_of(da$state$values)
      cur <- m$lp(u)
      ok <- TRUE
    } else {
      z <- as.numeric(crossprod(prop$R, stats::rnorm(m$p)))
      new_u <- if (kind == "rw") u + rw * z else {
        prop$center + if (stats::runif(1) < prop$share_t) z / sqrt(stats::rchisq(1, prop$df) / prop$df) else z
      }
      new <- m$lp(new_u)
      log_ratio <- if (!is.finite(new$value)) -Inf else if (kind == "rw") new$value - cur$value else {
        new$value - proposal_log_q(prop, new_u) - (cur$value - proposal_log_q(prop, u))
      }
      ok <- is.finite(new$value) && !is.na(log_ratio) && (log_ratio >= 0 || log(stats::runif(1)) < log_ratio)
      if (ok) {
        u <- new_u
        cur <- new
      }
    }
    if (ok) {
      values <- m$values_at(u)
      mom <- moments(cur)
    }
    if (it > n_burn) {
      count[[paste0(kind, "_tries")]] <- count[[paste0(kind, "_tries")]] + 1
      if (kind %in% c("rw", "indep", "hmc")) count[[paste0(kind, "_hits")]] <- count[[paste0(kind, "_hits")]] + ok
    } else {
      if (kind == "hmc") tune[["hmc_tries"]] <- tune[["hmc_tries"]] + 1
      if (kind == "rw" || (kind == "indep" && it > half)) {
        tune[[paste0(kind, "_tries")]] <- tune[[paste0(kind, "_tries")]] + 1
        tune[[paste0(kind, "_hits")]] <- tune[[paste0(kind, "_hits")]] + ok
      }
      if (tune[["rw_tries"]] >= 25) {
        rw <- rw * exp(tune[["rw_hits"]] / tune[["rw_tries"]] - 0.25)
        tune[c("rw_tries", "rw_hits")] <- 0
      }
      if (it <= half) path[it, ] <- u
      if (it == half) prop <- proposal_adapt(prop, path)
      if (it == n_burn) {
        p_rw <- proposal_share(tune[["indep_hits"]], tune[["indep_tries"]])
        if (!is.null(da)) da$state <- da$reset(da$state)
      }
    }
    if (length(col_names) > 0 && it > n_burn) {
      draws[it - n_burn, ] <- unlist(values[monitor], use.names = FALSE)
    }
    if (it > n_burn) {
      m1 <- m1 + mom$m1
      m2 <- m2 + mom$m2
    }
  }
  # The weights of importance sampling get more uneven with the dimension, so the number of points grows with the
  # number of free parameters
  n_weights <- n_weights %||% max(200, 50 * m$p)
  proposal <- if (n_weights > 0) proposal_weights(m, prop, n_weights)
  eap <- m1 / max(n_iter, 1)
  psd <- sqrt(pmax(m2 / max(n_iter, 1) - eap^2, 0))
  if (is.null(eta) || n_iter == 0) {
    eap <- psd <- NULL
  } else {
    pattern <- setup$pattern %||% seq_len(nrow(eap))
    eap <- eap[pattern, , drop = FALSE]
    psd <- psd[pattern, , drop = FALSE]
    if (ncol(eap) == 1L) {
      eap <- as.vector(eap)
      psd <- as.vector(psd)
    }
  }
  n_moves <- max(n_iter, 1)
  structure(list(draws = draws, accept = count[["indep_hits"]] / max(count[["indep_tries"]], 1),
    accept_rw = count[["rw_hits"]] / max(count[["rw_tries"]], 1), step_rw = rw,
    moves = c(independent = count[["indep_tries"]], random_walk = count[["rw_tries"]], augmentation = count[["da_tries"]],
      slice = count[["slice_tries"]], hamiltonian = count[["hmc_tries"]]) / n_moves,
    accept_hmc = if (p_hmc > 0) count[["hmc_hits"]] / max(count[["hmc_tries"]], 1),
    accept_da = if (!is.null(da)) da$accept(da$state), adapted = prop$adapted,
    values = values, plan = plan, cm = cm,
    eap = eap, psd = psd, n_patterns = if (!is.null(start$collapse)) setup$n_units,
    n_nodes = ncol(cur$weights), n_free = m$p, curvature = lap$method, start = start, seconds = c(ecm = t1 - t0, curvature = t2 - t1,
      sampling = proc.time()[[3]] - t2), proposal = proposal,
    grid = list(params = setup$params)), class = "jaba_cond_gibbs")
}

# Log density of the independent proposal (1 - share_t) N(center, S) + share_t t_df(center, S), without the term
# -log |R| (shared by both components). S = R'R
proposal_log_q <- function(prop, u) {
  p <- length(u)
  d <- sum(backsolve(prop$R, u - prop$center, transpose = TRUE)^2)
  df <- prop$df
  a <- log1p(-prop$share_t) - 0.5 * d - 0.5 * p * log(2 * pi)
  b <- log(prop$share_t) + lgamma((df + p) / 2) - lgamma(df / 2) - 0.5 * p * log(df * pi) - 0.5 * (df + p) * log1p(d / df)
  top <- max(a, b)
  if (!is.finite(top)) return(top)
  top + log(exp(a - top) + exp(b - top))
}

# Replaces the centre and scale of the proposals by the draws of the first half of the burn-in. The chain is
# correlated, so only the number n of "different points" counts:
# new value = lam * that of the draws + (1 - lam) * that of the normal approximation, lam = n / (n + 20 p). With
# fewer than 5 p different points nothing is replaced
proposal_adapt <- function(prop, path) {
  p <- ncol(path)
  n <- nrow(unique(path))
  if (n < 5 * p) return(prop)
  lam <- n / (n + 20 * p)
  S <- lam * stats::cov(path) + (1 - lam) * crossprod(prop$R)
  R <- tryCatch(chol((S + t(S)) / 2), error = function(e) NULL)
  if (is.null(R)) return(prop)
  utils::modifyList(prop, list(center = lam * colMeans(path) + (1 - lam) * prop$center, R = R, adapted = TRUE))
}

# Share of the random walk, by the acceptance rate of the independent proposals in the second half of the
# burn-in. Every accepted independent proposal is an almost independent point, so they get the larger part when
# the acceptance rate is high enough. The random walk keeps at least 20%, otherwise the chain cannot move in the
# tails
proposal_share <- function(hits, tries) {
  if (tries < 20) return(0.5)
  rate <- hits / tries
  if (rate >= 0.2) 0.2 else if (rate >= 0.05) 0.5 else 0.8
}

# Quality of the independent proposals, and the marginal likelihood. Draw n independent points from the
# proposal, w = target / proposal (it has an upper bound, so the variance of the estimate is finite):
#   share of effective draws = (sum w)^2 / (n sum w^2), 1 means that the posterior is this proposal
#   log marginal likelihood = log mean(w); the target contains the prior and the Jacobian of the transformation,
#     so this is the integral on the free scale
# Drawn only after sampling has ended, so the earlier draws are not affected
proposal_weights <- function(m, prop, n) {
  lw <- vapply(seq_len(n), \(i) {
    z <- as.numeric(crossprod(prop$R, stats::rnorm(m$p)))
    u <- prop$center + if (stats::runif(1) < prop$share_t) z / sqrt(stats::rchisq(1, prop$df) / prop$df) else z
    v <- m$lp(u)$value
    if (is.finite(v)) v - proposal_log_q(prop, u) else -Inf
  }, numeric(1))
  top <- max(lw)
  w <- exp(lw - top)
  list(n = n, ess = sum(w)^2 / (n * sum(w^2)), log_evidence = top + log(mean(w)) + sum(log(diag(prop$R))),
    mcse = stats::sd(w) / (mean(w) * sqrt(n)))
}

# Slice sampling along coordinate j (stepping out and shrinkage of Neal 2003). The width is two standard
# deviations of the proposal in this coordinate, with at most 7 steps outwards. Returns the new position and the
# marginal posterior there
grid_slice <- function(m, u, cur, j, sd) {
  at <- function(x) {
    v <- u
    v[j] <- x
    m$lp(v)
  }
  level <- cur$value - stats::rexp(1)
  w <- 2 * sd[j]
  lo <- u[j] - w * stats::runif(1)
  hi <- lo + w
  left <- floor(8 * stats::runif(1))
  right <- 7 - left
  inside <- function(x) {
    v <- at(x)$value
    is.finite(v) && v > level
  }
  while (left > 0 && inside(lo)) {
    lo <- lo - w
    left <- left - 1
  }
  while (right > 0 && inside(hi)) {
    hi <- hi + w
    right <- right - 1
  }
  repeat {
    x <- lo + (hi - lo) * stats::runif(1)
    new <- at(x)
    if (is.finite(new$value) && new$value > level) break
    if (x < u[j]) lo <- x else hi <- x
    if (hi - lo < 1e-10 * max(1, abs(u[j]))) return(list(u = u, state = cur))
  }
  u[j] <- x
  list(u = u, state = new)
}

# Hamiltonian move: leapfrog steps in the coordinates u = u0 + R'x, with a total length of about a quarter of
# the circle of a normal distribution; at the end the marginal posterior decides whether to accept.
# The leapfrog method is reversible and preserves volume, so errors of the gradient affect only the acceptance
# rate, not the stationary distribution
grid_hmc <- function(m, u, cur, R, eps) {
  slope <- function(u) tryCatch(drop(R %*% m$grad(u)), error = function(e) NA_real_)
  eps <- eps * stats::runif(1, 0.8, 1.2)
  n <- min(8, max(1, ceiling(pi / 2 / eps)))
  z0 <- stats::rnorm(m$p)
  no <- list(ok = FALSE, accept = 0)
  g <- slope(u)
  if (!all(is.finite(g))) return(no)
  z <- z0 + eps / 2 * g
  for (i in seq_len(n)) {
    u <- u + eps * drop(crossprod(R, z))
    g <- slope(u)
    if (!all(is.finite(g))) return(no)
    z <- z + (if (i < n) eps else eps / 2) * g
  }
  new <- m$lp(u)
  accept <- if (is.finite(new$value)) min(1, exp(new$value - cur$value - (sum(z^2) - sum(z0^2)) / 2)) else 0
  list(ok = stats::runif(1) < accept, accept = accept, u = u, state = new)
}

# Data augmentation sweep on the grid. The target is the joint distribution of (parameters, node of each
# person): prior × prod_i [weight of the node × likelihood of this person at this node],
# and summing it over the nodes gives the marginal posterior. One sweep:
#   1. Each person draws one node from node | parameters (the probabilities are the weights of the E step;
#      merged persons each draw their own)
#   2. The integration variable is set to the value of the drawn node, and the other blocks are updated for one
#      round by the steps of cond_gibbs() (without the step of the integration variable itself)
# The nodes are drawn again in every sweep, so this is a move on the parameters that keeps the marginal
# posterior.
# Returns NULL when it cannot be done (the bifactor reduction with two integration variables, an integration
# variable that is handled jointly with other blocks, a block without a corresponding step in Gibbs).
# share: the share of the sweeps. The cost of a sweep depends on the number of persons and that of a marginal
# target on the number of classes, so with many merged persons it is done less often:
# min(0.25, 1.5 number of classes / number of persons)
grid_da <- function(cm, plan, start, setup, m, cur, lap) {
  share <- getOption("jaba.collapse_da")
  if (isTRUE(share == 0) || isTRUE(m$adaptive)) return(NULL)
  lat <- setup$latent
  if (length(lat) != 1 || !is.null(setup$bifactor) || isTRUE(setup$joint) || is.null(plan[[lat]])) return(NULL)
  if (!all(setdiff(names(plan), lat) %in% setup$params)) return(NULL)
  n_units <- nrow(cur$weights)
  eta <- node_values(setup, n_units)
  collapsed <- !is.null(start$collapse)
  if (collapsed && (dim(eta)[3] != 1 || is.null(setup$pattern))) return(NULL)
  pattern <- if (collapsed) setup$pattern else seq_len(n_units)
  elems <- if (collapsed || is.null(setup$unit_elems)) matrix(seq_along(pattern)) else setup$unit_elems
  if (nrow(elems) != length(pattern) || ncol(elems) != dim(eta)[3] || max(elems) > length(cm$values[[lat]])) return(NULL)
  size <- setup$freq %||% rep(1, n_units)
  steps <- Filter(\(s) s$name == "(augment)" || all(s$vars %in% setup$params) && length(s$vars) > 0, gibbs_steps(cm, plan))
  if (!all(setup$params %in% unlist(lapply(steps, `[[`, "vars")))) return(NULL)
  state <- gibbs_state(cm, plan, cm$values)
  state$n_sweeps <- 0
  # Starting step lengths of the MH blocks: conditional standard deviation of each element under the normal
  # approximation (when the default of 0.5 is too far off, a small number of sweeps cannot tune it)
  csd <- 1 / sqrt(diag(chol2inv(lap$R)))
  for (v in intersect(names(state$step), setup$params)) {
    at <- m$index[[v]]
    if (length(at) == length(state$step[[v]])) state$step[[v]] <- ifelse(is.na(at), state$step[[v]], 1.5 * csd[at])
  }
  n_dim <- dim(eta)[3]
  sweep <- function(state, values, weights) {
    # Draw one node for each person: compare the cumulative probabilities with one uniform random number
    prob <- weights / size
    node <- rep(1L, length(pattern))
    x <- stats::runif(length(pattern))
    acc <- prob[, 1][pattern]
    for (q in seq_len(ncol(prob) - 1)) {
      node <- node + (x > acc)
      acc <- acc + prob[, q + 1][pattern]
    }
    state$values[setup$params] <- values[setup$params]
    for (d in seq_len(n_dim)) state$values[[lat]][elems[, d]] <- eta[cbind(pattern, node, d)]
    for (s in steps) state <- s$run(state)
    state$aug <- NULL
    state$done <- NULL
    state$n_sweeps <- state$n_sweeps + 1
    state
  }
  # One trial run: if the steps of this model cannot run here, this move is not used. The result of the trial is
  # dropped, but it uses up random numbers
  ok <- tryCatch({
    trial <- sweep(state, m$values_at(m$free_of(start$values)), cur$weights)
    all(is.finite(m$free_of(trial$values)))
  }, error = function(e) FALSE)
  if (!ok) return(NULL)
  list(state = state, sweep = sweep, share = share %||% min(0.25, 1.5 * n_units / length(pattern)),
    reset = \(state) {
      for (k in c("accepted", "tries", "batch_accepted", "batch_tries")) state[[k]] <- lapply(state[[k]], \(x) x * 0)
      state
    },
    accept = \(state) {
      v <- intersect(names(state$tries), setup$params)
      vapply(v, \(k) sum(state$accepted[[k]]) / max(sum(state$tries[[k]]), 1), numeric(1))
    })
}

# The marginal posterior on the free scale and its gradient. u is the free vector of all parameter blocks joined
# together; fixed elements do not move. with_jacobian = FALSE looks at the target of the original scale in the
# unbounded coordinates (for ecm_downhill() to check for saddle points on the original scale, leaving out bounds
# and the kinks of the lasso). When free is given, these coordinates are used (fit_frame())
marginal_frame <- function(cm, setup, blocks, values, clamp_far = FALSE, with_jacobian = TRUE, free = NULL) {
  blocks <- lapply(blocks, ecm_filter_block, setup = setup)
  # The adaptive grid follows the parameters. The mode of each person is searched from the mode at the end of ECM
  # (the centre of the grid), so the positions depend only on the parameters
  adapt <- if (isTRUE(setup$adaptive) && !is.null(setup$node_array)) {
    if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  }
  if (!is.null(adapt)) {
    X <- apply(setup$node_array, c(1, 3), mean)
    if (isTRUE(setup$joint)) {
      values <- set_joint(setup, values, X)
    } else {
      values[[setup$latent_block$var]][as.vector(setup$latent_block$unit_elems)] <- as.vector(X)
    }
  }
  # setup$stack_cache holds what does not change within one ECM stage; among these, the stacks of the nodes and
  # the computed results go with the nodes. They must be computed again after the grid is placed again; what has
  # nothing to do with the nodes (whether an expression is affine, dependencies, indices) is reused
  cache <- setup$stack_cache
  placed <- NULL
  setup_at <- function(vals) {
    if (is.null(adapt)) return(setup)
    # lp() and grad() are often called one after the other with the same values
    if (identical(placed$vals, vals)) return(placed$at)
    at <- adapt(cm, setup, vals)
    if (!is.null(cache)) {
      fresh <- new.env(parent = emptyenv())
      for (k in ls(cache, all.names = TRUE)) {
        x <- cache[[k]]
        if (!k %in% c("T", ".stacked") && !(is.list(x) && !is.null(x$snap))) assign(k, x, envir = fresh)
      }
      cache <<- fresh
      at$stack_cache <- fresh
      at$stack_init <- vals
    }
    placed <<- list(vals = vals, at = at)
    at
  }
  space <- free_space(blocks, values)
  u_hat <- space$u
  n <- space$n
  offset <- space$offset
  fixed_ok <- space$kept
  # When ECM puts an element at a bound (for example the lower bound 0 of a slope), the free scale is infinite.
  # This element must still be drawn: start from a point inside the bound, and marginal_laplace() moves it to the
  # mode on the free scale. An MH block does not stop exactly at the bound but at values such as 1e-100, where the
  # free scale is -230. Such a "far" value may also be real (the units of the data are very large or very small),
  # so the mode is first searched from the value as it is, and only when none is found does clamp_far take them as
  # being at the bound (see grid_start())
  bounded <- unlist(lapply(blocks, \(b) {
    if (!is.null(b$ordered_tr)) return(b$ordered_tr$is_log)
    rep(b$update %in% grid_updates && length(b$mvn_children) == 0 & !sup_open(b$support), length.out = block_n_free(b))
  }))
  kink <- unlist(lapply(blocks, \(b) {
    if (b$update == "lasso" && isTRUE(setup$use_prior)) {
      abs(as.numeric(values[[b$var]]) - laplace_args(cm, b, values)$mu) < 1e-8
    } else {
      rep(FALSE, block_n_free(b))
    }
  }))
  far <- bounded & is.finite(u_hat) & abs(u_hat) > 30 & fixed_ok
  edge <- (!is.finite(u_hat) & fixed_ok) | (far & clamp_far)
  if (!is.null(free)) {
    # The coordinates are already decided
  } else if (with_jacobian) {
    edge_sign <- ifelse(is.nan(u_hat[edge]), 0, sign(u_hat[edge]))
    u_hat[edge] <- 4 * edge_sign
    free <- is.finite(u_hat) & fixed_ok
  } else {
    free <- is.finite(u_hat) & fixed_ok & !far & !kink
  }
  # Elements for which coordinate slices are possible: bounded parameters (including the log-difference
  # coordinates of ordered), covariance matrices, probability vectors
  soft <- unlist(lapply(blocks, \(b) {
    if (!is.null(b$ordered_tr)) return(b$ordered_tr$is_log)
    rep(b$update %in% c("invwishart", "wishart", "dirichlet") | !sup_open(b$support), length.out = block_n_free(b))
  }))
  space <- free_space(blocks, values, u_hat, free)
  full <- space$full
  values_at <- space$values_at
  # Blocks with independent elements and an expected target get the gradient from the EM identity; the other
  # blocks (covariance matrices, probability vectors, normal blocks drawn jointly) difference the marginal
  # posterior directly
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  jac <- function(u) sum(vapply(seq_along(blocks), \(k) {
    e <- offset[k] + seq_len(n[k])
    if (!easy[k]) return(block_log_jacobian(blocks[[k]], u[e]))
    sum(block_elem_log_jacobian(blocks[[k]], u[e])[free[e]])
  }, numeric(1)))
  lp <- function(v) {
    vals <- values_at(v)
    if (is.null(adapt)) {
      o <- ecm_objective(cm, setup, vals)
    } else {
      # The parameters are so extreme that the grid cannot be placed (the curvature is not positive definite, for
      # example): take the posterior as 0, and this proposal is not accepted
      o <- tryCatch({
        at <- setup_at(vals)
        c(ecm_objective(cm, at, vals), list(setup = at))
      }, error = function(e) list(value = -Inf))
    }
    if (with_jacobian) o$value <- o$value + jac(full(v))
    o
  }
  # Elements that can be perturbed together: the same block, at the same position within their own units
  groups <- list()
  for (k in which(easy)) {
    b <- blocks[[k]]
    pos <- b$pos %||% rep(1L, b$n_elem)
    unit <- b$unit %||% seq_len(b$n_elem)
    for (h in sort(unique(pos))) {
      e <- which(pos == h & free[offset[k] + seq_len(n[k])])
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(block = k, index = offset[k] + e, unit = unit[e])
    }
  }
  target <- function(b, vals, weights, at) {
    if (!is.null(b$unit)) expected_unit_target(cm, at, b, vals, weights) else expected_block_target(cm, at, b, vals, weights)
  }
  to_v <- cumsum(free)
  # The EM identity: weights fixed, nodes fixed on the grid of u. The nodes of an adaptive grid move with the
  # parameters, but the value of the integral does not depend on where the nodes are placed (only the error of the
  # numerical integration differs), so this is still the gradient of the marginal target
  grad <- function(v, h = 1e-4, weights = NULL) {
    u <- full(v)
    at <- setup_at(ecm_unpack(blocks, u, values, ordered_free = TRUE))
    if (is.null(weights) || !is.null(adapt)) weights <- ecm_objective(cm, at, ecm_unpack(blocks, u, values, ordered_free = TRUE))$weights
    g <- numeric(length(u))
    for (gr in groups) {
      b <- blocks[[gr$block]]
      up <- um <- u
      up[gr$index] <- u[gr$index] + h
      um[gr$index] <- u[gr$index] - h
      tp <- target(b, ecm_unpack(blocks, up, values, ordered_free = TRUE), weights, at)
      tm <- target(b, ecm_unpack(blocks, um, values, ordered_free = TRUE), weights, at)
      e_k <- offset[gr$block] + seq_len(n[gr$block])
      loc <- gr$index - offset[gr$block]
      g[gr$index] <- (tp[gr$unit] - tm[gr$unit]) / (2 * h) +
        if (with_jacobian) (block_elem_log_jacobian(b, up[e_k])[loc] - block_elem_log_jacobian(b, um[e_k])[loc]) / (2 * h) else 0
    }
    hard <- which(free & rep(!easy, n))
    for (j in hard) {
      e <- replace(numeric(length(u)), j, h)
      g[j] <- (lp((u + e)[free])$value - lp((u - e)[free])$value) / (2 * h)
    }
    g[free]
  }
  # Variation of the complete-data scores under the posterior distribution of the nodes (the second part of the
  # Louis formula); one pass through the data gives the scores of all parameters
  louis_part <- function(v, weights, h) {
    if (!is.null(adapt) || !all(easy)) return(NULL)
    u <- full(v)
    at <- \(x) ecm_unpack(blocks, x, values, ordered_free = TRUE)
    affine_louis_part(cm, setup, blocks, lapply(groups, \(gr) {
      list(block = gr$block, unit = gr$unit, col = to_v[gr$index], up = at(replace(u, gr$index, u[gr$index] + h)), down = at(replace(u, gr$index, u[gr$index] - h)))
    }), at(u), weights, h, sum(free))
  }
  list(p = sum(free), u0 = u_hat[free], lp = lp, grad = grad, louis_part = louis_part, values_at = values_at, free_of = space$free_of, index = space$index,
    pattern = if (all(easy) && is.null(adapt)) tryCatch(marginal_pattern(cm, blocks, offset, n, free), error = function(e) NULL),
    free = free, freq = setup$freq, plain = is.null(setup$bifactor), adaptive = !is.null(adapt), n_edge = sum(edge),
    n_far = sum(far), slice = which(soft[free]),
    # How many evaluations one gradient takes, and how many numbers the weights have (marginal_curve() uses them to
    # estimate the cost)
    grad_cost = 2 * length(groups) + 2 * sum(free & rep(!easy, n)),
    # How many evaluations of the marginal posterior one gradient equals: one for the weights, two for each element
    # without a usable identity (covariance matrices, the mean of multi_normal()),
    # and two per group for the rest, where the nodes need not be placed again and the two together are about one
    # seventh
    grad_evals = 1 + 2 * sum(free & rep(!easy, n)) + length(groups) / 7,
    n_row = if (is.null(setup$latent)) NULL else as.numeric(latent_n(setup, values)) * nrow(setup$nodes))
}

# Which positions of the Hessian of the expected complete-data log-likelihood (weights fixed) may be nonzero:
# two elements appear in the same row of the same declaration. One row of a unit block counts as touching the
# whole unit. Returns the adjacency matrix between the free parameters; returns NULL for child declarations
# whose index changes with the parameter values
marginal_pattern <- function(cm, blocks, offset, n, free) {
  to_v <- cumsum(free)
  by_decl <- list()
  add <- function(k, b, key, decl) {
    cur <- by_decl[[as.character(decl)]] %||% list()
    cur[[length(cur) + 1]] <- list(block = k, key = key)
    by_decl[[as.character(decl)]] <<- cur
  }
  for (k in seq_along(blocks)) {
    b <- blocks[[k]]
    unit <- b$unit
    e <- cm$elem_of_row[[b$prior_decl]]
    add(k, b, if (is.null(unit)) e else unit[e], b$prior_decl)
    for (ch in b$children) {
      if (isTRUE(ch$dynamic)) return(NULL)
      add(k, b, if (is.null(unit)) ch$elem else ch$unit_row, ch$decl)
    }
  }
  p <- sum(free)
  A <- diag(p) > 0
  members <- function(k, id) {
    b <- blocks[[k]]
    e <- if (is.null(b$unit)) id else which(b$unit == id)
    g <- offset[k] + e
    to_v[g[free[g]]]
  }
  for (entries in by_decl) {
    len <- max(vapply(entries, \(x) length(x$key), numeric(1)))
    keys <- vapply(entries, \(x) as.integer(rep_len(x$key, len)), integer(len))
    keys <- unique(matrix(keys, ncol = length(entries)))
    for (r in seq_len(nrow(keys))) {
      idx <- unlist(lapply(seq_along(entries), \(j) if (!is.na(keys[r, j])) members(entries[[j]]$block, keys[r, j])))
      if (length(idx) > 0) A[idx, idx] <- TRUE
    }
  }
  A
}

# Groups of columns: two columns of the same group have no common neighbour, so a whole group is perturbed at
# once and the response of each row comes from only one of the columns
color_columns <- function(A) {
  B <- (A %*% A) > 0
  color <- integer(ncol(A))
  for (j in seq_len(ncol(A))) {
    used <- color[B[, j]]
    k <- 1L
    while (k %in% used) k <- k + 1L
    color[j] <- k
  }
  color
}

# Hessian of the marginal posterior (the identity of Louis 1982):
#   the Hessian of the expected complete-data log-likelihood with the weights fixed (sparse, the gradient is
#     differenced by the groups above)
#   plus, within each class, the variation of the complete-data scores under the posterior distribution of the
#     nodes (the scores are differences of the log weights; the constant of a class does not affect the
#     variation)
# central = TRUE: central differences for the scores (used for standard errors and tests, needed for accuracy in
# the weak directions), with twice as many evaluations of the objective
marginal_hessian_louis <- function(m, u, h = 1e-4, central = FALSE) {
  if (is.null(m$pattern) || !isTRUE(m$plain)) return(NULL)
  o <- m$lp(u)
  W <- o$weights
  if (!is.matrix(W)) return(NULL)
  # Columns linked to many elements (for example a slope shared by all items) are perturbed alone, and their rows
  # are filled in by symmetry; the other columns are grouped after these columns have been taken out
  A <- m$pattern
  hub <- rep(FALSE, m$p)
  color <- color_columns(A)
  repeat {
    j <- which.max(colSums(A))
    if (sum(A[, j]) <= 1) break
    A2 <- A
    A2[j, ] <- FALSE
    A2[, j] <- FALSE
    color2 <- color_columns(A2)
    if (max(color2[!hub & seq_len(m$p) != j]) + sum(hub) + 1 >= max(color[!hub]) + sum(hub)) break
    A <- A2
    hub[j] <- TRUE
    color <- color2
  }
  color[hub] <- 0L
  H <- matrix(0, m$p, m$p)
  column <- function(cols) {
    e <- numeric(m$p)
    e[cols] <- h
    (m$grad(u + e, weights = W) - m$grad(u - e, weights = W)) / (2 * h)
  }
  for (k in seq_len(max(color))) {
    cols <- which(color == k)
    d <- column(cols)
    for (j in cols) H[A[, j], j] <- d[A[, j]]
  }
  for (j in which(hub)) H[, j] <- H[j, ] <- column(j)
  fast <- m$louis_part(u, W, h)
  if (!is.null(fast)) {
    H <- H + fast
    return((H + t(H)) / 2)
  }
  live <- W > 0
  logW <- log(W)
  S <- matrix(0, length(W), m$p)
  for (j in seq_len(m$p)) {
    e <- replace(numeric(m$p), j, h)
    up <- log(m$lp(u + e)$weights)
    s <- if (central) (up - log(m$lp(u - e)$weights)) / (2 * h) else (up - logW) / h
    s[!live | !is.finite(s)] <- 0
    S[, j] <- s
  }
  H <- H + .louis_cross(S, dbl(W), dbl(m$freq %||% rep(1, nrow(W))))
  (H + t(H)) / 2
}

# Mode and curvature: the Hessian uses central differences of the gradient, then a few Newton steps move the
# mode to the mode on the free scale (with the Jacobian)
marginal_hessian_dense <- function(m, u, h = 1e-3) {
  H <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, h)
    (m$grad(u + e) - m$grad(u - e)) / (2 * h)
  }, numeric(m$p))
  (H + t(H)) / 2
}

# The point of ECM is the mode on the original scale; the free scale adds the Jacobian, which moves the mode.
# For an element near its bound (a very small slope) the curvature at the ECM point is almost 0 and the gradient is
# 1, so a plain Newton step would fly away. So every step must raise the marginal posterior, and is damped if it does
# not (Levenberg-Marquardt).
# After a long way, damping or raised eigenvalues, the curvature is computed again at the new point, at most 3 times,
# with at most 8 Newton steps each time
marginal_laplace <- function(m) {
  method <- "louis"
  u <- m$u0
  value <- function(x) {
    v <- m$lp(x)$value
    if (is.finite(v)) v else -Inf
  }
  # Eigendecomposition of the negative Hessian, the eigenvalues with a floor, and the covariance. By differences where
  # the formula of Louis does not apply; NULL when it is not finite
  curvature <- function(u) {
    H <- if (method == "louis") marginal_hessian_louis(m, u)
    dense <- is.null(H)
    if (dense) H <- marginal_hessian_dense(m, u)
    if (!all(is.finite(H))) return(NULL)
    ev <- eigen(-H, symmetric = TRUE)
    # The floor to which eigenvalues are raised: use absolute values when the largest eigenvalue is not positive (a
    # saddle everywhere)
    floor <- max(abs(ev$values)) * 1e-8
    if (floor == 0) floor <- 1
    lam <- pmax(ev$values, floor)
    S <- ev$vectors %*% (t(ev$vectors) / lam)
    S <- (S + t(S)) / 2
    list(ev = ev, lam = lam, floored = any(ev$values < floor), S = S, sd = sqrt(diag(S)), dense = dense)
  }
  for (round in 1:3) {
    u_start <- u
    cv <- curvature(u)
    if (is.null(cv)) return(list(failed = TRUE))
    if (cv$dense) method <- "dense"
    ev <- cv$ev
    # Negative eigenvalue: this point is not a mode (saddle point). Report the most negative direction and its
    # curvature, so that grid_start() can walk out
    worst <- which.min(ev$values)
    downhill <- if (ev$values[worst] < -1e-6 * max(abs(ev$values))) list(at = u, dir = ev$vectors[, worst], curv = -ev$values[worst])
    floored <- cv$floored
    lam <- cv$lam
    S <- cv$S
    sd <- cv$sd
    f <- value(u)
    moved <- 0
    damp <- 0
    damped <- FALSE
    for (i in 1:8) {
      g <- m$grad(u)
      if (!all(is.finite(g))) return(list(failed = TRUE))
      gv <- as.numeric(crossprod(ev$vectors, g))
      repeat {
        step <- as.numeric(ev$vectors %*% (gv / (lam + damp)))
        size <- max(abs(step) / sd)
        if (size < 1e-3) break
        f1 <- value(u + step)
        if (f1 >= f - 1e-8 * (1 + abs(f))) break
        damped <- TRUE
        damp <- if (damp == 0) 1e-3 * max(lam) else 10 * damp
      }
      if (size < 1e-3) break
      u <- u + step
      f <- f1
      moved <- moved + size
      damp <- if (damp > 1e-2 * max(lam)) damp / 10 else 0
    }
    if (!is.null(downhill) || !(floored || damped || moved > 1)) break
  }
  if (is.null(downhill) && (floored || damped || moved > 1) && any(u != u_start)) {
    cv <- curvature(u)
    if (!is.null(cv)) {
      floored <- cv$floored
      S <- cv$S
      sd <- cv$sd
    }
  }
  # Found or not: the remaining Newton step is less than a tenth of a standard deviation (the gradient itself has
  # the error of the differences, so nothing smaller can be asked for)
  left <- max(abs(as.numeric(S %*% m$grad(u))) / sd)
  list(mode = u, cov = S, R = chol(S), method = method, downhill = downhill, rounds = round,
    converged = is.finite(left) && left < 0.1 && !floored)
}

# Walks out of a saddle point along the direction in which the marginal posterior bends upwards: the step length
# starts at 1 / sqrt(curvature) and is doubled while it still gets higher (at most 6 times).
# The higher of the two directions is taken. In models with sign symmetry both directions are equally high; then
# both points are returned and grid_start() chooses
grid_escape <- function(m, downhill) {
  at <- function(t) {
    v <- m$lp(downhill$at + t * downhill$dir)$value
    if (is.finite(v)) v else -Inf
  }
  t <- 1 / sqrt(downhill$curv)
  up <- at(t)
  down <- at(-t)
  tie <- abs(up - down) <= 1e-9 * (1 + abs(up))
  if (!tie && down > up) t <- -t
  best <- max(up, down)
  for (i in 1:6) {
    nxt <- at(2 * t)
    if (nxt <= best) break
    t <- 2 * t
    best <- nxt
  }
  lapply(if (tie) c(t, -t) else t, \(s) m$values_at(downhill$at + s * downhill$dir))
}
