# Conditional maximum likelihood (CML) and Bayesian CML ------------------------------------
#
# In the Rasch family (Rasch, PCM, RSM, LLTM: ability enters only as theta[person] and the slope is 1) the total
# score is the sufficient statistic of ability. Conditional on the total score ability drops out, and the
# conditional likelihood of the item parameters is
#   log CL(delta) = -sum_i sum_l delta_il m_il - sum_g sum_r n_gr log gamma_gr(delta),
# where m_il is the number of persons with a score >= l on item i, gamma_gr is the elementary symmetric function
# of total score r for response pattern g (a set of items), and n_gr is the number of persons with pattern g and
# total score r. CL determines only the relative positions of delta, so one element has to be fixed with fix().
#
# - cond_ecm(): prior = "ml" is CML, "map" is the posterior mode of CL times the prior (Newton's method), with
#   standard errors from the information matrix
# - cond_gibbs(): the item parameters have CL times the prior as their target, with elementwise random walk MH
#   (Gibbs-within-MH). CL cannot be split into a product over items, so the elements are accepted one after
#   another. The hyperparameters of the item parameters are updated as in the original plan
#
# The step parameters delta of each row are computed from the model: cut - eta(theta = 0) for partial credit,
# -logit(theta = 0) for Bernoulli, so b[item] + c[step] (RSM) and a design matrix times weights (LLTM) both
# work. Which rows belong to the same item is found by grouping on the values of delta.

cml_setup <- function(cm, latent, any_slope = FALSE) {
  if (!latent %in% cm$est_vars) stop(sprintf("jaba: cml = `%s` is not an estimated variable", latent), call. = FALSE)
  decls <- cm$ir$decls
  reads <- lapply(decls, \(d) unique(unlist(lapply(jaba.graph::ir_dist_args(d), all.vars))))
  readers <- which(vapply(seq_along(decls), \(k) decls[[k]]$type == "stoch" && latent %in% reads[[k]], logical(1)))
  if (length(readers) != 1 || decls[[readers]]$target %in% cm$est_vars) {
    stop(sprintf("jaba: CML needs `%s` to be read by exactly one observed declaration", latent), call. = FALSE)
  }
  k <- readers
  d <- decls[[k]]
  rt <- jaba.graph::ir_rasch_trait(cm$ir, k, latent, any_slope = any_slope, est_vars = cm$est_vars, templates = list())
  if (!rt$ok) {
    if (identical(rt$reason, "non-unit disc")) {
      stop("jaba: CML needs the Rasch family; remove disc (the slope must be 1)", call. = FALSE)
    }
    if (identical(rt$reason, "unsupported distribution")) {
      stop("jaba: CML is available for partial_credit() without disc and bernoulli(logit = )", call. = FALSE)
    }
    if (!any_slope || !all(expr_call_heads(jaba.graph::ir_dist_args(d)$eta %||% jaba.graph::ir_dist_args(d)$prob) %in% std_ast_funs)) {
      stop(sprintf("jaba: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
    }
  }
  pred <- rt$pred
  cut <- rt$cut
  unit_slope <- rt$ok && is.numeric(rt$c1) && length(rt$c1) == 1L && isTRUE(abs(rt$c1 - 1) < 1e-12)
  if (!unit_slope) {
    stop(sprintf("jaba: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
  }
  # The symbolic layer has already proved that pred = c0 + 1 * latent[idx] and that cut does not read latent: take
  # the person number of each row directly from cm$values (without any jitter_values)
  v0 <- cm$values
  v0[[latent]][] <- 0
  v1 <- v0
  v1[[latent]][] <- seq_along(v1[[latent]])
  person <- eval_decl(cm, k, pred, v1) - eval_decl(cm, k, pred, v0)
  ok <- all(is.finite(person)) && all(abs(person - round(person)) < 1e-8) && all(round(person) >= 1)
  if (!ok) stop(sprintf("jaba: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
  person <- as.integer(round(person))

  # theta and the hyperparameters that serve only theta are not estimated
  excluded <- latent
  repeat {
    add <- Filter(\(v) {
      users <- which(vapply(reads, \(r) v %in% r, logical(1)))
      length(users) > 0 && all(vapply(decls[users], \(dd) dd$target %in% excluded, logical(1)))
    }, setdiff(cm$est_vars, excluded))
    if (length(add) == 0) break
    excluded <- c(excluded, add)
  }
  item_vars <- setdiff(intersect(unique(c(all.vars(pred), all.vars(cut))), cm$est_vars), excluded)
  if (length(item_vars) == 0) stop("jaba: CML found no item parameters", call. = FALSE)
  for (v in item_vars) {
    if (v %in% names(cm$ordered)) stop(sprintf("jaba: ordered() on `%s` is not supported with CML", v), call. = FALSE)
    kp <- which(vapply(decls, \(dd) dd$target == v && dd$type == "stoch", logical(1)))[1]
    if (!is.na(kp) && decls[[kp]]$dist %in% c("dcat", "dcatlogit", "dbern", "dbin", "dpois", "ddirch", mat_dists)) {
      stop(sprintf("jaba: CML item parameter `%s` cannot have a %s prior", v, dist_label(decls[[kp]]$dist)), call. = FALSE)
    }
  }
  supports <- lapply(item_vars, \(v) var_support(cm, v))
  names(supports) <- item_vars

  out <- list(latent = latent, decl = k, dist = d$dist, pred = pred, cut = cut, excluded = excluded,
    item_vars = item_vars, support = supports)
  # Which rows belong to the same item: delta is the same under two sets of parameters in general position
  wiggle <- function(f) {
    vals <- cm$values
    for (v in item_vars) {
      n <- length(vals[[v]])
      vals[[v]][] <- from_free(to_free(vals[[v]], supports[[v]]) + 0.3 * f(seq_len(n)), supports[[v]])
    }
    vals
  }
  D1 <- cml_delta_rows(cm, out, wiggle(\(s) sin(1.7 * s)))
  D2 <- cml_delta_rows(cm, out, wiggle(\(s) cos(2.3 * s + 0.5)))
  item <- combine_codes(round(cbind(D1, D2), 8))
  # With functions that can go flat (max(b[item], 0)) different items may happen to be equal: also look at the
  # data that the row reads
  if (length(bend_heads(pred, item_vars, flat_funs)) > 0 || length(bend_heads(cut, item_vars, flat_funs)) > 0) {
    key <- row_key(cm, latent, k)
    if (length(key) > 0) item <- combine_codes(cbind(item, do.call(cbind, key)))
  }
  # Models with a design matrix such as LLTM may give two different items exactly the same delta: within a person
  # they are split by order of occurrence
  if (ncol(d$grid) >= 2 || sum(lengths(cm$values[item_vars])) < max(tabulate(person))) {
    occ <- stats::ave(person, person, item, FUN = seq_along)
    if (any(occ > 1)) item <- combine_codes(cbind(item, occ))
  }
  J <- max(item)
  L <- ncol(D1)
  rep_rows <- match(seq_len(J), item)
  cm_rep <- cm
  cm_rep$ir$decls[[k]]$grid <- d$grid[rep_rows, , drop = FALSE]
  cm_rep$ir$decls[[k]]$n_rows <- J
  cm_rep$grid_cols[[k]] <- as.list(as.data.frame(cm_rep$ir$decls[[k]]$grid))
  cm_rep$prog <- new.env(parent = emptyenv())
  out$cm_rep <- cm_rep

  # Response data: score by person x item (0 to L), NA where there is no response
  x <- decl_target(cm, k, cm$values)
  score <- if (d$dist == "dpcm") x - 1 else x
  if (anyDuplicated((person * (J + 1) + item)[!is.na(score)])) {
    stop("jaba: CML needs at most one response per person and item", call. = FALSE)
  }
  N <- length(cm$values[[latent]])
  X <- matrix(NA_real_, N, J)
  X[cbind(person, item)[!is.na(score), , drop = FALSE]] <- score[!is.na(score)]
  seen <- which(rowSums(!is.na(X)) > 0)
  X <- X[seen, , drop = FALSE]
  out$m <- vapply(seq_len(L), \(l) colSums(X >= l, na.rm = TRUE), numeric(J))
  out$m <- matrix(out$m, J, L)
  obs <- !is.na(X)
  groups <- split(seq_len(nrow(X)), combine_codes(obs))
  out$patterns <- lapply(groups, \(g) which(obs[g[1], ]) - 1L)
  out$counts <- lapply(groups, \(g) {
    r <- rowSums(X[g, , drop = FALSE], na.rm = TRUE)
    as.numeric(tabulate(r + 1, nbins = sum(obs[g[1], ]) * L + 1))
  })
  names(out$patterns) <- names(out$counts) <- NULL
  # Response pattern and total score of each person (NA for persons without responses)
  out$person_pattern <- out$person_score <- rep(NA_integer_, N)
  for (g in seq_along(groups)) out$person_pattern[seen[groups[[g]]]] <- g
  out$person_score[seen] <- as.integer(rowSums(X, na.rm = TRUE))
  out$J <- J
  out$L <- L
  # Other terms of the target: the priors of the item parameters themselves, and the other declarations that read
  # item parameters
  out$other_decls <- which(vapply(seq_along(decls), \(kk) kk != k && decls[[kk]]$type == "stoch" &&
    (decls[[kk]]$target %in% item_vars || any(item_vars %in% reads[[kk]])), logical(1)))
  out
}

# Step parameters of each row (rows x L)
cml_delta_rows <- function(cm, cml, values) {
  k <- cml$decl
  values[[cml$latent]][] <- 0
  e0 <- eval_decl(cm, k, cml$pred, values)
  if (is.null(cml$cut)) return(matrix(-e0, ncol = 1))
  eval_decl_mat(cm, k, cml$cut, values) - e0
}

# Step parameters of each item (J x L)
cml_delta <- function(cml, values) cml_delta_rows(cml$cm_rep, cml, values)

cml_loglik <- function(cml, values) {
  delta <- cml_delta(cml, values)
  if (any(!is.finite(delta))) return(-Inf)
  .cml_loglik(dbl(delta), dbl(cml$m), cml$patterns, cml$counts)
}

# CL plus the priors of the item parameters (only CL when prior = FALSE)
cml_logpost <- function(cm, values, prior = TRUE) {
  cml <- cm$cml
  out <- cml_loglik(cml, values)
  if (prior) for (kk in cml$other_decls) out <- out + sum(decl_loglik(cm, kk, values))
  out
}

var_support <- function(cm, v) {
  k <- which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  elem_support(cm, k)
}

# Gibbs: elementwise random walk MH for the item parameters, the target is CL times the prior
cml_step <- function(cm, b, state) {
  values <- state$values
  lp <- cml_logpost(cm, values)
  for (v in b$vars) {
    for (e in which(b$free[[v]])) {
      s <- sup_at(b$support[[v]], e)
      u <- to_free(values[[v]][e], s)
      u_new <- u + state$step[[v]][e] * stats::rnorm(1)
      vn <- values
      vn[[v]][e] <- from_free(u_new, s)
      lp_new <- cml_logpost(cm, vn)
      r <- lp_new + log_jacobian(u_new, s) - lp - log_jacobian(u, s)
      acc <- in_open_support(vn[[v]][e], s) && is.finite(lp_new) && !is.na(r) && (r >= 0 || log(stats::runif(1)) < r)
      if (acc) {
        values <- vn
        lp <- lp_new
      }
      state$accepted[[v]][e] <- state$accepted[[v]][e] + acc
      state$tries[[v]][e] <- state$tries[[v]][e] + 1
      state$batch_accepted[[v]][e] <- state$batch_accepted[[v]][e] + acc
      state$batch_tries[[v]][e] <- state$batch_tries[[v]][e] + 1
    }
  }
  state$values <- values
  state
}

# CML (prior = "ml") or the posterior mode of CL times the prior ("map")
cml_mode <- function(cm, plan, prior, init, max_iter) {
  b <- plan$.cml
  hyper <- setdiff(cm$est_vars, c(cm$cml$excluded, cm$cml$item_vars))
  if (prior == "map" && length(hyper) > 0) {
    stop(sprintf("jaba: ecm() with cml cannot estimate the hyperparameter `%s`; use gibbs()", hyper[1]), call. = FALSE)
  }
  init <- if (identical(init, cm$values)) enforce_fixed(cm, init) else grid_init(cm, init)
  pack <- function(values) unlist(lapply(b$vars, \(v) to_free(values[[v]][b$free[[v]]], sup_at(b$support[[v]], b$free[[v]]))))
  unpack <- function(u) {
    values <- init
    at <- 0
    for (v in b$vars) {
      idx <- which(b$free[[v]])
      values[[v]][idx] <- from_free(u[at + seq_along(idx)], sup_at(b$support[[v]], idx))
      at <- at + length(idx)
    }
    values
  }
  f <- function(u) {
    out <- cml_logpost(cm, unpack(u), prior = prior == "map")
    if (is.finite(out)) out else -1e300
  }
  fit <- cml_newton(cm, pack(init), unpack, f, prior, max_iter, b = b) %||% cml_bfgs(pack(init), f, max_iter)
  u <- fit$u
  H <- fit$H
  values <- unpack(u)
  V <- tryCatch(solve(-H), error = function(e) matrix(NA_real_, length(u), length(u)))
  sd_u <- sqrt(ifelse(diag(V) < 0, NA, diag(V)))  # NA when not positive definite, not silently 0
  # Within 0.02 standard errors of a finite estimate the objective is a parabola; if it is not, the ML is at
  # infinity (an item that everybody answers correctly) and the curvature cannot be taken as information
  f0 <- f(u)
  open <- vapply(seq_along(u), \(k) {
    if (is.na(sd_u[k]) || !isTRUE(H[k, k] < 0)) return(FALSE)
    d <- vapply(c(1, 2), \(m) {
      e <- replace(numeric(length(u)), k, m * 0.02 / sqrt(-H[k, k]))
      2 * f0 - f(u + e) - f(u - e)
    }, numeric(1))
    !isTRUE(d[1] > 1e-4 && d[1] < 1.6e-3 && d[2] < 8 * d[1])
  }, logical(1))
  sd_u[open] <- NA
  # An estimate that stops at a bound given by the user is finite, it only has no standard error
  edge <- unlist(lapply(b$vars, \(v) {
    x <- as.numeric(values[[v]])[b$free[[v]]]
    s <- sup_at(b$support[[v]], b$free[[v]])
    pmin(abs(x - sup_side(s, 1)), abs(x - sup_side(s, 2))) < 1e-3 * pmax(1, abs(x))
  }))
  if (any(open & !edge)) {
    warn_infinite(unlist(lapply(b$vars, \(v) element_names(v, values[[v]], cm)[b$free[[v]]]))[open & !edge])
  }
  if (!isTRUE(fit$converged) && max_iter > 1) {
    warning(sprintf("jaba: conditional ML has not converged after %d iterations (converged = FALSE). Use a larger `max_iter`",
      as.integer(fit$iterations)), call. = FALSE)
  }
  se <- list()
  at <- 0
  for (v in b$vars) {
    idx <- which(b$free[[v]])
    s <- sup_at(b$support[[v]], idx)
    out <- array(0, dim(values[[v]]) %||% length(values[[v]]))
    out[idx] <- sd_u[at + seq_along(idx)] * exp(log_jacobian(u[at + seq_along(idx)], s))
    se[[v]] <- out
    at <- at + length(idx)
  }
  # Covariance on the natural scale. Estimates that stop at a bound or lie at infinity have none
  size <- unlist(lapply(b$vars, \(v) log_jacobian(to_free(as.numeric(values[[v]])[b$free[[v]]], sup_at(b$support[[v]], b$free[[v]])), sup_at(b$support[[v]], b$free[[v]]))))
  V <- V * tcrossprod(exp(size))
  V[is.na(sd_u), ] <- NA
  V[, is.na(sd_u)] <- NA
  dimnames(V) <- rep(list(unlist(lapply(b$vars, \(v) element_names(v, values[[v]], cm)[b$free[[v]]]))), 2L)
  structure(list(values = values, objective = f(u), loglik = cml_logpost(cm, values, prior = FALSE), vcov = V, converged = fit$converged,
    iterations = fit$iterations, gradient = max(abs(fit$g)), method = fit$method, se = se,
    delta = cml_delta(cm$cml, values), prior = prior, cm = cm, plan = plan),
    class = "jaba_cond_cml")
}

# Newton's method: the gradient and the information matrix of the conditional likelihood are computed from
# formulas (src/cml.cpp), then taken to the unbounded scale through the derivatives of delta in the parameters.
# When delta is linear in the parameters (Rasch, PCM, RSM, LLTM without transformed parameters) the conditional
# likelihood is concave, and a Newton step with step halving always goes up.
# When the range of the difficulties is so large that the log scale is needed, NULL is returned and the caller
# uses cml_bfgs() instead
cml_newton <- function(cm, u, unpack, f, prior, max_iter, h = 1e-5, ridge0 = 0, b = NULL) {
  cml <- cm$cml
  p <- length(u)
  if (p == 0) return(list(u = u, g = numeric(0), H = matrix(0, 0, 0), converged = TRUE, iterations = 0, method = "newton"))
  delta <- function(u) as.vector(cml_delta(cml, unpack(u)))
  score <- function(u, hess) {
    d <- cml_delta(cml, unpack(u))
    if (any(!is.finite(d))) return(NULL)
    s <- .cml_score(dbl(d), dbl(cml$m), cml$patterns, cml$counts, hess)
    if (s$ok) s
  }
  jac <- function(u) {
    vapply(seq_len(p), \(k) {
      e <- replace(numeric(p), k, h)
      (delta(u + e) - delta(u - e)) / (2 * h)
    }, numeric(cml$J * cml$L))
  }
  # Whether delta is linear in u: no bend, and a large step in each of the two directions is compared with the
  # first-order expansion
  J <- matrix(jac(u), ncol = p)
  linear <- !bends(cml$pred, cml$item_vars) && !bends(cml$cut, cml$item_vars) && all(vapply(c(0.7, -1.3), \(a) {
    e <- a * sin(seq_len(p) * 1.7 + 0.4)
    isTRUE(all.equal(delta(u + e), delta(u) + as.vector(J %*% e), tolerance = 1e-7))
  }, logical(1)))
  if (linear) J[abs(J) < 1e-9] <- 0
  prior_part <- if (prior == "map") cml_prior_derivs(cm, unpack, b = b) else \(u, hess) list(g = 0, H = 0)
  derivs <- function(u, hess = TRUE) {
    s <- score(u, hess)
    if (is.null(s)) return(NULL)
    if (!linear) J <<- matrix(jac(u), ncol = p)
    pr <- prior_part(u, hess)
    out <- list(g = as.vector(crossprod(J, as.vector(s$grad))) + pr$g)
    if (hess) out$H <- -crossprod(J, s$info %*% J) + pr$H
    out
  }
  now <- derivs(u)
  if (is.null(now) || !all(is.finite(now$g))) return(NULL)
  f0 <- f(u)
  done <- FALSE
  it <- 0
  while (it < min(max_iter, 200)) {
    if (max(abs(now$g)) < 1e-7) {
      done <- TRUE
      break
    }
    it <- it + 1
    # When nobody passes some step of an item (or everybody does), the ML is at infinity and the information matrix
    # gets close to singular: add a little to the diagonal
    A <- -now$H
    if (!all(is.finite(A))) return(NULL)
    ridge <- ridge0 * max(abs(diag(A)))
    R <- NULL
    for (tr in 1:30) {
      R <- tryCatch(chol(A + diag(ridge, p)), error = function(e) NULL)
      if (!is.null(R)) break
      ridge <- max(10 * ridge, 1e-8 * max(abs(diag(A)), 1))
      if (!is.finite(ridge)) break
    }
    if (is.null(R)) return(NULL)
    step <- backsolve(R, forwardsolve(t(R), now$g))
    if (!all(is.finite(step))) return(NULL)
    gain <- sum(step * now$g)
    # The expected gain is already below the rounding error
    if (gain < 1e-13 * (1 + abs(f0))) {
      if (f(u + step) >= f0) {
        nxt <- derivs(u + step)
        if (!is.null(nxt)) {
          u <- u + step
          now <- nxt
        }
      }
      done <- max(abs(now$g)) < 1e-5 && (ridge0 > 0 || ridge == 0)
      break
    }
    a <- min(1, 5 / max(abs(step)))
    repeat {
      f1 <- f(u + a * step)
      if (f1 >= f0) break
      a <- a / 2
      if (a < 1e-10) break
    }
    if (a < 1e-10) break
    u <- u + a * step
    f0 <- f1
    now <- derivs(u)
    if (is.null(now) || !all(is.finite(now$g))) return(NULL)
  }
  if (!linear) {
    # When the parameters have a nonlinear transformation, the standard errors need the true second derivatives:
    # take differences of the gradient
    H <- matrix(0, p, p)
    for (k in seq_len(p)) {
      e <- replace(numeric(p), k, 1e-4)
      dp <- derivs(u + e, FALSE)
      dm <- derivs(u - e, FALSE)
      if (is.null(dp) || is.null(dm)) return(NULL)
      H[, k] <- (dp$g - dm$g) / 2e-4
    }
    now$H <- (H + t(H)) / 2
  }
  list(u = u, g = now$g, H = matrix(now$H, p), converged = done, iterations = it, method = "newton")
}

# Gradient and Hessian of the prior part on the unbounded scale. For priors that are independent for each
# element (the most common case) all elements are moved at the same time, and only three evaluations are needed.
# Priors that read other item parameters (hierarchical) and vector priors use elementwise differences
cml_prior_derivs <- function(cm, unpack, h = 1e-4, b = NULL) {
  cml <- cm$cml
  own <- Filter(\(kk) {
    d <- cm$ir$decls[[kk]]
    d$target %in% cml$item_vars && !d$dist %in% vec_dists &&
      !any(unlist(lapply(jaba.graph::ir_dist_args(d), all.vars)) %in% cml$item_vars) &&
      length(cm$elem_of_row[[kk]]) == d$n_rows
  }, cml$other_decls)
  rest <- setdiff(cml$other_decls, own)
  # Which element of which variable each u corresponds to
  free <- (b %||% cond_plan(cm)$.cml)$free
  tab <- do.call(rbind, lapply(names(free), \(v) data.frame(var = v, elem = which(free[[v]]))))
  row_lp <- function(u) {
    values <- unpack(u)
    out <- numeric(length(u))
    for (kk in own) {
      ll <- decl_loglik(cm, kk, values)
      at <- match(paste(cm$ir$decls[[kk]]$target, cm$elem_of_row[[kk]]), paste(tab$var, tab$elem))
      ok <- !is.na(at)
      out[at[ok]] <- out[at[ok]] + ll[ok]
    }
    out
  }
  f <- function(u) sum(vapply(rest, \(kk) sum(decl_loglik(cm, kk, unpack(u))), numeric(1)))
  function(u, hess) {
    a <- row_lp(u + h)
    b <- row_lp(u - h)
    g <- (a - b) / (2 * h)
    H <- if (hess) diag((a - 2 * row_lp(u) + b) / h^2, length(u)) else 0
    if (length(rest) > 0) {
      g <- g + num_grad(f, u)
      if (hess) H <- H + stats::optimHess(u, f)
    }
    list(g = g, H = H)
  }
}

# Conditional likelihood on the log scale with numerical differences: slow, used only when cml_newton() cannot
# be used
cml_bfgs <- function(u0, f, max_iter) {
  opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15, maxit = max_iter))
  H <- stats::optimHess(opt$par, f)
  u <- opt$par
  for (it in 1:5) {
    g <- num_grad(f, u)
    if (max(abs(g)) < 1e-7) break
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step)) break
    if (f(u - step) >= f(u)) u <- u - step else break
    H <- stats::optimHess(u, f)
  }
  list(u = u, g = num_grad(f, u), H = H, converged = opt$convergence == 0, iterations = opt$counts[[1]], method = "bfgs")
}

num_grad <- function(f, u, h = 1e-5) {
  vapply(seq_along(u), \(j) {
    e <- replace(numeric(length(u)), j, h)
    (f(u + e) - f(u - e)) / (2 * h)
  }, numeric(1))
}

#' @export
coef.jaba_cond_cml <- function(object, ...) {
  x <- unlist(lapply(names(object$values), \(v) stats::setNames(as.numeric(object$values[[v]]), element_names(v, object$values[[v]], object$cm))))
  x[rownames(object$vcov)]
}

#' @export
vcov.jaba_cond_cml <- function(object, ...) object$vcov

# Conditional likelihood: given the total score of each person. Can be compared only with models that remove the
# same variable
#' @export
logLik.jaba_cond_cml <- function(object, ...) {
  structure(object$loglik, df = nrow(object$vcov), nobs = stats::nobs(object), class = "logLik")
}

#' @export
nobs.jaba_cond_cml <- function(object, ...) sum(!is.na(object$cm$cml$person_pattern))

#' @export
print.jaba_cond_cml <- function(x, ...) {
  what <- if (x$prior == "ml") "conditional ML" else "posterior mode (conditional likelihood x prior)"
  cat(sprintf("jaba %s: converged = %s, objective = %.6f, max |gradient| = %.1e\n",
    what, x$converged, x$objective, x$gradient))
  cat(sprintf("%d items, %d steps per item, %d response patterns\n", x$cm$cml$J, x$cm$cml$L, length(x$cm$cml$patterns)))
  invisible(x)
}
