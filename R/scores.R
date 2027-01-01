# Person scores: with the item parameters fixed at the ECM solution, a point estimate of the (one-dimensional) integrated
# variable of each person
#
# - wle: the weighted likelihood estimate of Warm (1989), solves S(θ) + J(θ) / (2 I(θ)) = 0
# - jeffreys: the MAP with the Jeffreys prior, maximises log L(θ) + ½ log I(θ), that is, S + I′ / (2 I) = 0.
#   The two differ by Σ_k p_k l′_k l″_k / (2I). When θ is the canonical parameter of an exponential family (Rasch, PCM,
#   GPCM, 2PL logit, NRM) this term is 0 (Firth 1993). In the cumulative logit model (GRM) it is numerically 0 too (within
#   1e-8 at three values of θ), in the probit model it is not. The "WLE" of the kits is this one
# - map: the posterior mode with the prior (the normal prior in the model)
#
# I(θ) = Σ_k p_k l′_k², I′(θ) = Σ_k p_k l′_k (l′_k² + 2 l″_k), J(θ) = Σ_k p_k l′_k (l″_k + l′_k²),
# l_k is the log probability of category k. Discrete responses enumerate every category; for normal responses l″ is
# constant, and they contribute only to S and I.

# The standard error is 1 / sqrt(I) (for map 1 / sqrt(I + precision of the prior)), the same as TAM::tam.wle() and
# different from mirt::fscores().
# range: the interval in which the solution is searched. tol: stop when the interval is shorter than this
person_scores <- function(fit, method = c("wle", "jeffreys", "map"), range = c(-7, 7), tol = 1e-9) {
  method <- match.arg(method)
  setup <- fit$setup
  if (is.null(setup$latent) || length(setup$latent) != 1 || isTRUE(setup$has_discrete) || isTRUE(setup$discrete) ||
    ncol(setup$nodes) != 1 || length(fit$values[[setup$latent]]) != (setup$n_units %||% length(fit$values[[setup$latent]]))) {
    stop(sprintf("jaba: predict(method = \"%s\") needs one latent variable with one value per person. Use method = \"mean\"", method), call. = FALSE)
  }
  cm <- fit$cm
  v <- setup$latent
  n <- length(fit$values[[v]])
  parts <- function(t) score_parts(cm, setup, fit$values, v, t, n)
  prior_prec <- NULL
  g <- function(t) {
    p <- parts(t)
    out <- switch(method,
      wle = p$S + ifelse(p$I > 0, p$J / (2 * p$I), 0),
      jeffreys = p$S + ifelse(p$I > 0, p$I1 / (2 * p$I), 0),
      map = p$S + latent_prior_slope(cm, fit$values, v, t))
    out
  }
  lo <- rep(range[1], n)
  hi <- rep(range[2], n)
  g_lo <- g(lo)
  g_hi <- g(hi)
  # When the estimating equation does not change sign within the interval (for example the MLE of an extreme score), take
  # the end that g points to
  bracket <- !is.na(g_lo) & !is.na(g_hi) & g_lo > 0 & g_hi < 0
  mid <- (lo + hi) / 2
  while (max(hi - lo) > tol) {
    mid <- (lo + hi) / 2
    gm <- g(mid)
    up <- !is.na(gm) & gm > 0
    lo[up] <- mid[up]
    hi[!up] <- mid[!up]
  }
  theta <- (lo + hi) / 2
  theta[!bracket & !is.na(g_lo) & g_lo <= 0] <- range[1]
  theta[!bracket & !is.na(g_hi) & g_hi >= 0] <- range[2]
  p <- parts(theta)
  info <- p$I
  if (method == "map") info <- info + latent_prior_precision(cm, fit$values, v, theta)
  theta[p$I == 0 & method != "map"] <- NA
  data.frame(estimate = theta, se = 1 / sqrt(info))
}

# S, I, I′ and J of each person at θ = t (vectors of length n)
score_parts <- function(cm, setup, values, v, t, n, h = 1e-4) {
  S <- I <- I1 <- J <- numeric(n)
  for (ch in setup$latent_children) {
    k <- ch$decl
    rows <- !is.na(ch$elem)
    e <- ch$elem[rows]
    at <- function(x) {
      values[[v]][] <- x
      category_logp(cm, k, values)
    }
    L0 <- at(t)
    Lp <- at(t + h)
    Lm <- at(t - h)
    if (is.null(L0$logp)) {
      # Normal responses: l″ is constant, they contribute only to S and I
      d1 <- (Lp$obs - Lm$obs) / (2 * h)
      d2 <- (Lp$obs - 2 * L0$obs + Lm$obs) / h^2
      S <- S + sum_by(d1[rows], e, n)
      I <- I + sum_by(-d2[rows], e, n)
      next
    }
    d1 <- (Lp$logp - Lm$logp) / (2 * h)
    d2 <- (Lp$logp - 2 * L0$logp + Lm$logp) / h^2
    x <- L0$index
    d1_obs <- d1[cbind(which(rows), x[rows])]
    d1_obs[!is.finite(d1_obs)] <- 0
    S <- S + sum_by(d1_obs, e, n)
    p <- exp(L0$logp)
    d1[p == 0 | !is.finite(d1)] <- 0
    d2[p == 0 | !is.finite(d2)] <- 0
    I <- I + sum_by(rowSums(p * d1^2)[rows], e, n)
    I1 <- I1 + sum_by(rowSums(p * d1 * (d1^2 + 2 * d2))[rows], e, n)
    J <- J + sum_by(rowSums(p * d1 * (d2 + d1^2))[rows], e, n)
  }
  list(S = S, I = I, I1 = I1, J = J)
}

# The log probabilities of all categories in each row of declaration k (n × K) and the position of the observed category.
# For normal responses returns the log density of the observed value
category_logp <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  x <- decl_target(cm, k, values)
  if (is_ordinal_dist(d$dist)) {
    a <- ordinal_args(cm, k, values)
    return(list(logp = ordinal_logp(d$dist, a$eta, a$cut, a$disc), index = x))
  }
  if (is_cat_dist(d$dist)) return(list(logp = log(cat_prob_matrix(cm, k, values)), index = x))
  if (d$dist %in% c("dbern", "dbin")) {
    size <- if (d$dist == "dbern") rep(1, d$n_rows) else eval_decl(cm, k, jaba.graph::ir_dist_args(d)$size, values)
    K <- max(size) + 1
    logp <- matrix(-Inf, d$n_rows, K)
    tgt <- d$target
    for (j in seq_len(K)) {
      vj <- values
      vj[[tgt]][cm$elem_of_row[[k]]] <- j - 1
      ok <- j - 1 <= size
      logp[ok, j] <- decl_loglik(cm, k, vj)[ok]
    }
    return(list(logp = logp, index = x + 1))
  }
  if (cm$families[[k]]$type == "gauss") return(list(logp = NULL, obs = decl_loglik(cm, k, values)))
  stop(sprintf("jaba: this score needs the density of every response, and `%s` %s. Use method = \"mean\"", d$target,
    if (startsWith(d$dist, "d_cens_")) "has censored rows (censor())" else
      sprintf("has the distribution %s, which is not covered", dist_label(d$dist))), call. = FALSE)
}

latent_prior_slope <- function(cm, values, v, t, h = 1e-4) {
  k <- which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  f <- function(x) {
    values[[v]][] <- x
    out <- numeric(length(x))
    out[cm$elem_of_row[[k]]] <- decl_loglik(cm, k, values)
    out
  }
  (f(t + h) - f(t - h)) / (2 * h)
}

latent_prior_precision <- function(cm, values, v, t, h = 1e-4) {
  -(latent_prior_slope(cm, values, v, t + h, h) - latent_prior_slope(cm, values, v, t - h, h)) / (2 * h)
}
