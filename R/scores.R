# 個人分數：題目參數固定在 ECM 的解，對每個人的積分變數（一維）求點估計
#
# - wle：Warm (1989) 的加權概似估計，解 S(θ) + J(θ) / (2 I(θ)) = 0
# - jeffreys：Jeffreys 先驗的 MAP，最大化 log L(θ) + ½ log I(θ)，即 S + I′ / (2 I) = 0。
#   兩者差 Σ_k p_k l′_k l″_k / (2I)。θ 是指數族的典型參數時（Rasch、PCM、GPCM、2PL logit、NRM）
#   這一項是 0（Firth 1993）。logit 累積模型（GRM）數值上也是 0（三個 θ 都在 1e-8 內），
#   probit 不是。kits 的「WLE」是這一種
# - map：先驗（模型裡的常態先驗）的後驗眾數
# - eap：ECM 已經算好的事後平均與標準差
#
# I(θ) = Σ_k p_k l′_k²，I′(θ) = Σ_k p_k l′_k (l′_k² + 2 l″_k)，J(θ) = Σ_k p_k l′_k (l″_k + l′_k²)，
# l_k 是類別 k 的對數機率。離散反應列舉每個類別；常態反應的 l″ 是常數，只貢獻 S 與 I。

#' Person scores
#'
#' One row per person with an estimate of each latent variable and its standard
#' error. The posterior mean (`"eap"`) works for every [cond_ecm()] fit with
#' `quadrature()` variables and for the draws of [cond_gibbs()].
#'
#' The other methods need a [cond_ecm()] fit with one one-dimensional latent
#' variable. The item parameters stay at the ECM solution, and each person's value
#' is estimated by Warm's weighted
#' likelihood (`"wle"`), the posterior mode under the Jeffreys prior
#' (`"jeffreys"`, the score `kits` calls WLE; it equals Warm's WLE when the
#' latent value is the canonical parameter of an exponential family, as in
#' Rasch, PCM, GPCM, 2PL logit and NRM; numerically also for the logistic graded
#' response model, but not for probit models), or the
#' posterior mode under the model's prior (`"map"`).
#'
#' The standard error of wle and jeffreys is the classical `1 / sqrt(I)` at the
#' estimate (as in `TAM::tam.wle()`); `mirt::fscores()` reports a different one.
#' After [cond_ecm()] the standard deviation of `"eap"` treats the parameters as
#' known. After [cond_gibbs()] it includes their uncertainty.
#'
#' @param fit A fit from [cond_ecm()] or draws from [cond_gibbs()]. For a fit of
#'   [cond_cavi()] the result is always the posterior mean and standard deviation.
#' @param method `"eap"`, `"wle"`, `"jeffreys"` or `"map"`.
#' @param vars Latent variables, by name. By default all variables marked
#'   `quadrature()`. Draws of a model without marks need it.
#' @param range Search interval for the estimate (not for `"eap"`).
#' @param tol Stop when the interval is shorter than `tol`.
#'
#' @return A data frame with one row per person. `unit` is the number or the label
#'   of the person. With one latent variable the columns are `theta` and `se`
#'   (`1 / sqrt(I)` for wle and jeffreys, `1 / sqrt(I + prior precision)` for
#'   map, the posterior sd for eap). With several, each variable has two columns
#'   with its own name, such as `theta`, `theta_se`, `zeta`, `zeta_se`; a
#'   variable with several values per person has `theta_1`, `theta_1_se`, and so on.
#' @seealso [cond_reliability()]
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' fit <- cond_ecm(cond_model(m, d))
#' head(cond_scores(fit))
#' head(cond_scores(fit, "wle"))
#' @export
cond_scores <- function(fit, method = c("eap", "wle", "jeffreys", "map"), vars = NULL, range = c(-7, 7), tol = 1e-9) {
  method <- match.arg(method)
  if (inherits(fit, "jaba_cond_cavi")) {
    if (method != "eap") message(sprintf("jaba: method = \"%s\" is not for a cond_cavi() fit. These are the posterior means", method))
    return(cavi_scores(fit))
  }
  if (method == "eap") return(eap_table(person_moments(fit, vars, "cond_scores()")))
  if (inherits(fit, "jaba_cond_gibbs")) {
    stop(sprintf("jaba: method = \"%s\" needs a cond_ecm() fit; draws give the posterior mean, cond_scores(draws, \"eap\")", method),
      call. = FALSE)
  }
  setup <- fit$setup
  if (is.null(setup$latent) || length(setup$latent) != 1 || isTRUE(setup$has_discrete) || isTRUE(setup$discrete) ||
    ncol(setup$nodes) != 1 || length(fit$values[[setup$latent]]) != (setup$n_units %||% length(fit$values[[setup$latent]]))) {
    stop(sprintf("jaba: cond_scores(method = \"%s\") needs one one-dimensional quadrature() variable. Use method = \"eap\"", method),
      call. = FALSE)
  }
  if (!is.null(vars)) known_latent(vars, setup$latent, "cond_scores()")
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
  # 估計式在區間內不變號時（例如極端分數的 MLE），取 g 指向的端點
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
  as_cond_table(data.frame(unit = unit_column(cm, v, n), theta = theta, se = 1 / sqrt(info)))
}

# ---- 事後平均與標準差 --------------------------------------------------------------

# 人 × 潛在變數的事後平均（mean）與標準差（sd），欄名是變數名稱。cond_scores()、cond_reliability() 共用
person_moments <- function(fit, vars, what) {
  if (inherits(fit, "jaba_cond_gibbs")) {
    check_draws(fit, what)
    # collapse = TRUE：潛在變數沒有抽，事後平均與標準差是積分出來的
    if (!is.null(fit$start) && !is.null(fit$moves)) {
      if (is.null(fit$eap)) stop(sprintf("jaba: %s has no person values for a bifactor model with collapse = TRUE. Use collapse = FALSE", what),
        call. = FALSE)
      return(grid_moments(fit$cm, fit$start$setup, fit$eap, fit$psd, vars, what))
    }
    return(draw_moments(fit, vars, what))
  }
  if (!inherits(fit, "jaba_cond_ecm") || inherits(fit, "jaba_cond_cml")) {
    stop(sprintf("jaba: %s needs a cond_ecm() fit (not conditional ML) or the draws of cond_gibbs()", what), call. = FALSE)
  }
  if (is.null(fit$setup$latent)) {
    stop(sprintf("jaba: %s needs a latent variable of the persons, and this model has no quadrature() variable", what), call. = FALSE)
  }
  grid_moments(fit$cm, fit$setup, fit$eap, fit$psd, vars, what)
}

grid_moments <- function(cm, setup, eap, psd, vars, what) {
  parts <- setup$parts %||% stats::setNames(list(list(var = setup$latent, cols = 1L, discrete = isTRUE(setup$discrete))), setup$latent)
  names(parts) <- vapply(parts, `[[`, "", "var")
  discrete <- names(parts)[vapply(parts, \(p) isTRUE(p$discrete), TRUE)]
  known <- setdiff(names(parts), discrete)
  hit <- intersect(vars %||% if (length(known) == 0) discrete, discrete)
  if (length(hit) > 0) {
    stop(sprintf("jaba: `%s` is discrete, so it has probabilities and no mean. For one enumerate() variable they are in fit$posterior", hit[1]),
      call. = FALSE)
  }
  use <- if (is.null(vars)) known else known_latent(vars, known, what)
  eap <- as.matrix(eap)
  psd <- as.matrix(psd)
  gather(cm, use, function(v) {
    p <- parts[[v]]
    bf <- setup$bifactor
    if (is.null(bf)) return(list(mean = eap[, p$cols, drop = FALSE], sd = psd[, p$cols, drop = FALSE]))
    # bifactor 的一列是一個人的一組
    if (v == setup$latent[1]) {
      first <- match(seq_len(bf$n_person), bf$person)
      return(list(mean = eap[first, p$cols, drop = FALSE], sd = psd[first, p$cols, drop = FALSE]))
    }
    x <- cm$values[[v]]
    if (length(dim(x)) != 2 || nrow(x) != bf$n_person || any(bf$person != rep(seq_len(nrow(x)), ncol(x)))) {
      stop(sprintf("jaba: `%s` does not have one row per person. Name the other variable: vars = \"%s\"", v, setup$latent[1]), call. = FALSE)
    }
    list(mean = matrix(eap[, p$cols], nrow(x)), sd = matrix(psd[, p$cols], nrow(x)))
  }, what)
}

draw_moments <- function(fit, vars, what) {
  cm <- fit$cm
  marked <- intersect(cm$latent$quadrature, cm$est_vars)
  if (is.null(vars) && length(marked) == 0) {
    several <- Filter(\(v) length(cm$values[[v]]) > 1, cm$est_vars)
    stop(sprintf("jaba: %s does not know which variables belong to persons. Name them, for example vars = \"%s\"", what,
      if (length(several) > 0) several[length(several)] else "theta"), call. = FALSE)
  }
  use <- if (is.null(vars)) marked else known_latent(vars, cm$est_vars, what)
  classes <- intersect(use, class_vars(cm))
  if (length(classes) > 0) {
    stop(sprintf("jaba: `%s` is a class, so it has probabilities and no mean. The share of the draws in class 1: mean(as.matrix(draws)[, \"%s\"] == 1)",
      classes[1], elem_names(classes[1], length(cm$values[[classes[1]]]), cm)[1]), call. = FALSE)
  }
  index <- draw_index(cm, colnames(fit$draws))
  check_monitored(cm, index, use)
  plan <- fit$plan %||% cond_plan(cm)
  gather(cm, use, function(v) {
    e <- person_layout(cm, plan, v)
    m <- as.numeric(cm$values[[v]])
    fixed <- cm$fixed[[v]]
    if (!is.null(fixed)) m[is.finite(fixed)] <- fixed[is.finite(fixed)]
    s <- numeric(length(m))
    D <- fit$draws[, index[[v]]$column, drop = FALSE]
    m[index[[v]]$element] <- colMeans(D)
    s[index[[v]]$element] <- apply(D, 2, stats::sd)
    list(mean = matrix(m[e], nrow(e)), sd = matrix(s[e], nrow(e)))
  }, what)
}

# 每個變數的 人 × 維度 接成一張表。每個人好幾個值的變數，欄名是 theta_1、theta_2（有標籤時 theta_math）
gather <- function(cm, vars, moments, what) {
  parts <- lapply(vars, function(v) {
    m <- moments(v)
    D <- ncol(m$mean)
    labels <- if (length(cm$labels[[v]]) >= 2) cm$labels[[v]][[2]]
    colnames(m$mean) <- colnames(m$sd) <- if (D == 1) v else paste(v, if (length(labels) == D) labels else seq_len(D), sep = "_")
    m
  })
  n <- vapply(parts, \(p) nrow(p$mean), 1L)
  if (any(n != n[1])) {
    stop(sprintf("jaba: `%s` has %d units and `%s` has %d. Ask for one of them with `vars`", vars[1], n[1], vars[which(n != n[1])[1]],
      n[n != n[1]][1]), call. = FALSE)
  }
  list(mean = do.call(cbind, lapply(parts, `[[`, "mean")), sd = do.call(cbind, lapply(parts, `[[`, "sd")), unit = unit_column(cm, vars[1], n[1]))
}

eap_table <- function(m) {
  v <- colnames(m$mean)
  out <- list(unit = m$unit)
  for (j in seq_along(v)) {
    out[[if (length(v) == 1) "theta" else v[j]]] <- m$mean[, j]
    out[[if (length(v) == 1) "se" else paste0(v[j], "_se")]] <- m$sd[, j]
  }
  as_cond_table(as.data.frame(lapply(out, unname), optional = TRUE))
}

# 人的編號，有標籤時是標籤
unit_column <- function(cm, v, n) {
  labels <- cm$labels[[v]]
  if (length(labels) >= 1 && length(labels[[1]]) == n) as.character(labels[[1]]) else seq_len(n)
}

known_latent <- function(vars, known, what) {
  if (!is.character(vars) || length(vars) == 0) stop("jaba: `vars` must be names of variables, for example \"theta\"", call. = FALSE)
  bad <- setdiff(vars, known)
  if (length(bad) > 0) {
    stop(sprintf("jaba: %s: `%s` is not one of the variables it can use.%s They are %s", what, bad[1], did_you_mean(bad[1], known),
      paste0("`", known, "`", collapse = ", ")), call. = FALSE)
  }
  unique(vars)
}

# 每個人在 θ = t 的 S、I、I′、J（向量，長度 n）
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
      # 常態反應：l″ 是常數，只貢獻 S 與 I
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

# 宣告 k 每一列所有類別的對數機率（n × K）與觀測到的類別位置。常態反應回傳觀測值的對數密度
category_logp <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  x <- decl_target(cm, k, values)
  if (is_ordinal_dist(d$dist)) {
    a <- ordinal_args(cm, k, values)
    return(list(logp = ordinal_logp(d$dist, a$eta, a$cut, a$disc), index = x))
  }
  if (is_cat_dist(d$dist)) return(list(logp = log(cat_prob_matrix(cm, k, values)), index = x))
  if (d$dist %in% c("dbern", "dbin")) {
    size <- if (d$dist == "dbern") rep(1, d$n_rows) else eval_decl(cm, k, jaba.ir::ir_dist_args(d)$size, values)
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
  stop(sprintf("jaba: this score needs the density of every response, and `%s` %s. Use cond_scores(fit, \"eap\")", d$target,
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
