# 模型比較的指標。Gibbs：DIC、WAIC、PSIS-LOO，預設用邊際對數概似（R/marginal_loglik.R）。ECM：logLik、AIC、BIC。

#' Fit indices of a model
#'
#' One row of indices to compare models fitted to the same data. Smaller is
#' better for all of them, except `logLik`.
#'
#' For draws of [cond_gibbs()]:
#' * `Deviance` is the posterior mean of -2 times the log-likelihood, `pD` the
#'   mean deviance minus the deviance at the posterior means of the parameters,
#'   and `DIC` is `Deviance + pD`.
#' * `WAIC` and its number of parameters `p_waic` (Watanabe, 2010), and `LOOIC`
#'   with its standard error, from leave-one-out cross-validation by Pareto
#'   smoothed importance sampling (Vehtari, Gelman and Gabry, 2017; needs the
#'   package loo). One unit, a person, is left out at a time.
#'
#' The `type` says which likelihood is used:
#' * `"marginal"` (the default) integrates the latent variables of the persons
#'   out; see [cond_marginal_loglik()]. Use it to compare models, also when they
#'   have different latent variables.
#' * `"conditional"` uses the density of the data at the drawn values of the
#'   latent variables. It only compares models with the same latent structure,
#'   and it asks how well new data of the *same* persons are predicted. It works
#'   for every model that [cond_gibbs()] can fit.
#' * `"complete"` adds the densities of the latent variables to
#'   `"conditional"`. Only `Deviance`, `pD` and `DIC` are given. The same limit
#'   holds for comparisons.
#'
#' Do not compare values of different types, of normal and
#' `asymmetric_laplace()` data, or of different quantiles. `DIC` uses the
#' posterior means, which have no meaning when classes change their labels
#' between draws; use `WAIC` or `LOOIC` there.
#'
#' For a [cond_ecm()] fit the row has `logLik`, `npar`, `nobs`, `AIC` and `BIC`,
#' for `prior = "map"` as well as `"ml"`; see [logLik()][jaba-methods].
#'
#' `loo::loo()` and `loo::waic()` also work on the draws, and give the values of
#' every person and the Pareto k diagnostics. [anova()][anova.jaba_cond_gibbs]
#' puts several models in one table.
#'
#' @param fit,x Draws from [cond_gibbs()], or a fit from [cond_ecm()].
#' @param type The likelihood; see above. Not used for a [cond_ecm()] fit, which
#'   always has the marginal likelihood.
#' @param n_draws Number of draws to use, evenly spaced. `Inf` uses all.
#' @param n_nodes Nodes per integrated variable for `"marginal"`; see
#'   [cond_marginal_loglik()].
#' @param ... For `loo()` and `waic()`: passed to the package loo. Otherwise not
#'   used.
#' @return `cond_fit_indices()`: a data frame with one row. `loo()` and
#'   `waic()`: the objects of the package loo.
#' @references
#' Merkle, E. C., Furr, D., and Rabe-Hesketh, S. (2019). Bayesian comparison of
#' latent variable models: Conditional versus marginal likelihoods.
#' *Psychometrika*, 84, 802-829. \doi{10.1007/s11336-019-09679-0}
#'
#' Vehtari, A., Gelman, A., and Gabry, J. (2017). Practical Bayesian model
#' evaluation using leave-one-out cross-validation and WAIC. *Statistics and
#' Computing*, 27, 1413-1432. \doi{10.1007/s11222-016-9696-4}
#'
#' Watanabe, S. (2010). Asymptotic equivalence of Bayes cross validation and
#' widely applicable information criterion in singular learning theory. *Journal
#' of Machine Learning Research*, 11, 3571-3594.
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, d)
#' cond_fit_indices(cond_ecm(cm))
#' cond_fit_indices(cond_gibbs(cm, n_iter = 300, n_burn = 200), n_draws = 100)
#' @export
cond_fit_indices <- function(fit, type = c("marginal", "conditional", "complete"), n_draws = 200, n_nodes = NULL, ...) {
  if (inherits(fit, "jaba_cond_ecm")) {
    if (!missing(type) && !identical(type, "marginal")) {
      stop(sprintf("jaba: a cond_ecm() fit has the marginal likelihood only. type = \"%s\" needs the draws of cond_gibbs()", type[1]),
        call. = FALSE)
    }
    return(ecm_indices(fit))
  }
  type <- match.arg(type)
  check_draws(fit, "cond_fit_indices()")
  u <- unit_draws(fit, type, n_draws, n_nodes)
  ll <- u$loglik
  mean_dev <- -2 * mean(rowSums(ll))
  # 類別變數沒有平均，條件概似的 pD 就沒有意義。邊際概似已經把類別加總掉了
  classes <- if (type != "marginal") class_vars(fit$cm)
  pd <- if (length(classes) > 0) NA_real_ else mean_dev + 2 * sum(u$centre)
  out <- data.frame(Deviance = mean_dev, pD = pd, DIC = mean_dev + pd, WAIC = NA_real_, p_waic = NA_real_, LOOIC = NA_real_,
    SE_LOOIC = NA_real_)
  note <- character()
  pointwise <- NULL
  if (type != "complete") {
    if (nrow(ll) < 2) stop("jaba: WAIC and LOO need at least 2 draws", call. = FALSE)
    out$p_waic <- sum(apply(ll, 2, stats::var))
    out$WAIC <- -2 * (sum(col_logmeanexp(ll)) - out$p_waic)
    if (requireNamespace("loo", quietly = TRUE)) {
      l <- suppressWarnings(loo::loo(ll))
      out$LOOIC <- l$estimates["looic", "Estimate"]
      out$SE_LOOIC <- l$estimates["looic", "SE"]
      pointwise <- l$pointwise[, "looic"]
      high <- sum(l$diagnostics$pareto_k > 0.7)
      if (high > 0) {
        note <- sprintf("LOOIC is not reliable: Pareto k is above 0.7 for %d of %d units. Use more `n_draws`, or see loo::loo(fit)", high, ncol(ll))
      }
    } else {
      note <- "LOOIC needs the package loo: install.packages(\"loo\")"
    }
  }
  if (length(classes) > 0) {
    note <- c(note, sprintf("No pD and DIC: they need the posterior mean of `%s`, which is a class number and has no mean. Use type = \"marginal\"",
      paste(classes, collapse = "`, `")))
  }
  if (any(vapply(fit$cm$ir$decls, \(d) identical(d$dist, "dald"), TRUE))) {
    note <- c(note, "Do not compare the values of different quantiles, or with a model for the mean")
  }
  if (type != "marginal") note <- c(note, "Compare only models with the same latent variables")
  out <- as_cond_table(out, title = sprintf("Fit indices, %s likelihood (%d units, %d of %d draws)", type, ncol(ll), nrow(ll), nrow(fit$draws)),
    note = if (length(note) > 0) note)
  attr(out, "type") <- type
  attr(out, "looic") <- pointwise
  out
}

# 值是類別（列舉的或名目的）的未知數
class_vars <- function(cm) {
  dist <- vapply(cm$ir$decls, \(d) if (identical(d$type, "stoch") && d$target %in% cm$est_vars) d$dist else "", "")
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  unique(target[is_cat_dist(dist) | dist %in% c("dbern", "dbin")])
}

ecm_indices <- function(fit) {
  if (inherits(fit, "jaba_cond_cml")) {
    stop("jaba: cond_fit_indices() needs a cond_ecm() fit (not conditional ML)", call. = FALSE)
  }
  if (isTRUE(fit$setup$kinks)) {
    stop("jaba: cond_ecm() integrates asymmetric_laplace() data only roughly, so its log-likelihood cannot compare models. Use ",
      "cond_gibbs() and cond_fit_indices(draws)", call. = FALSE)
  }
  ll <- suppressWarnings(stats::logLik(fit))
  map <- identical(fit$prior, "map")
  doubt <- loglik_doubt(fit)
  as_cond_table(data.frame(logLik = as.numeric(ll), npar = attr(ll, "df"), nobs = stats::nobs(fit), AIC = stats::AIC(ll), BIC = stats::BIC(ll)),
    title = sprintf("Fit indices, cond_ecm(prior = \"%s\")", fit$prior),
    note = c(if (!is.null(doubt)) paste0("Do not use these values: ", doubt),
      if (map) "logLik is the log-likelihood at the posterior mode, without the priors"))
}

# log(每欄 exp 的平均)
col_logmeanexp <- function(M) {
  top <- apply(M, 2, max)
  top + log(colMeans(exp(sweep(M, 2, top))))
}

# 抽樣 × 單位的對數概似，與事後平均上的值（centre）
unit_draws <- function(fit, type, n_draws, n_nodes = NULL) {
  if (type == "marginal") return(keep_seed(marginal_draws(fit, n_draws, n_nodes)))
  cm <- fit$cm
  index <- draw_index(cm, colnames(fit$draws))
  if (!is.null(fit$start) && !is.null(fit$moves)) {
    stop(sprintf("jaba: type = \"%s\" needs draws of the latent variables, and collapse = TRUE sums them out. Use type = \"marginal\"", type),
      call. = FALSE)
  }
  if (!is.null(cm$cml)) stop(sprintf("jaba: type = \"%s\" is not available for conditional ML (cml = )", type), call. = FALSE)
  check_monitored(cm, index, cm$est_vars)
  latent <- unlist(cm$latent, use.names = FALSE)
  latent <- intersect(latent, cm$est_vars)
  if (type == "complete" && length(latent) == 0) {
    stop("jaba: type = \"complete\" adds the densities of the latent variables, and the model marks none. Write |> quadrature() behind ",
      "their priors, or use type = \"conditional\"", call. = FALSE)
  }
  map <- unit_rows(cm, fit$plan %||% cond_plan(cm), latent, type == "complete")
  one <- function(values) {
    ll <- unlist(lapply(map$decls, \(k) decl_loglik(cm, k, values)))
    sum_by(ll, map$unit, map$n)
  }
  rows <- spaced_draws(nrow(fit$draws), n_draws)
  ll <- vapply(rows, \(i) one(values_from_draw(cm, fit, i, index)), numeric(map$n))
  ll <- matrix(t(matrix(ll, map$n)), length(rows), dimnames = list(NULL, map$names))
  list(loglik = ll, centre = one(values_from_draw(cm, draw_mean(fit), 1, index)), draw = rows)
}

# 每一列資料屬於哪個單位：第一個積分變數的人；不讀潛在變數的列自成一個單位
unit_rows <- function(cm, plan, latent, with_latent) {
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  stoch <- vapply(cm$ir$decls, \(d) identical(d$type, "stoch"), TRUE)
  data_decls <- user_data_decls(cm)
  decls <- c(data_decls, if (with_latent) which(stoch & target %in% latent))
  if (length(data_decls) == 0) stop("jaba: the model has no observed variable", call. = FALSE)
  layouts <- lapply(stats::setNames(latent, latent), \(v) person_layout(cm, plan, v))
  n <- if (length(latent) == 0) 0L else min(vapply(layouts, nrow, 1L))
  whole <- names(layouts)[vapply(layouts, \(l) nrow(l) == n, TRUE)]
  unit <- names <- list()
  last <- n
  for (k in decls) {
    rows <- which(cm$ir$row_decl == k)
    size <- length(decl_loglik(cm, k, cm$values))
    u <- rep(NA_integer_, size)
    for (v in whole) {
      person <- integer(length(cm$values[[v]]))
      person[as.vector(layouts[[v]])] <- rep(seq_len(n), ncol(layouts[[v]]))
      if (target[k] == v) {
        u <- person[if (size == n) layouts[[v]][, 1] else cm$elem_of_row[[k]]]
      } else {
        reads <- var_reads(cm, v)
        at <- match(rows, reads$row)
        if (length(rows) == size) u <- ifelse(is.na(u), person[reads$elem[at]], u)
      }
    }
    alone <- which(is.na(u))
    u[alone] <- last + seq_along(alone)
    last <- last + length(alone)
    unit <- c(unit, list(u))
    if (length(alone) > 0) names <- c(names, list(elem_names(target[k], length(cm$values[[target[k]]]))[cm$elem_of_row[[k]][alone]]))
  }
  list(decls = decls, unit = unlist(unit), n = last, names = c(if (n > 0) as.character(unit_column(cm, whole[1], n)), unlist(names)))
}

# 變數 v 的元素排成 人 × 每人幾個
# 幾個人（潛在變數的單位）下面沒有任何資料。單位數和其他變數不同的變數（人在學校裡的學校）不看
units_without_data <- function(cm, plan, latent) {
  if (length(latent) == 0L) return(0L)
  layouts <- lapply(latent, \(v) person_layout(cm, plan, v))
  n <- min(vapply(layouts, nrow, 1L))
  # 從資料列往上，一層一層找讀到的元素。未知數的先驗那一列也往上
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  got <- lapply(cm$values, \(x) logical(length(x)))
  front <- which(cm$ir$row_decl %in% user_data_decls(cm))
  while (length(front) > 0L) {
    now <- integer()
    for (v in names(cm$ir$reads)) {
      r <- cm$ir$reads[[v]]
      e <- unique(r$elem[r$row %in% front])
      e <- e[!got[[v]][e]]
      got[[v]][e] <- TRUE
      for (k in if (length(e) > 0L) which(target == v)) {
        rows <- which(cm$ir$row_decl == k)
        of <- cm$elem_of_row[[k]]
        now <- c(now, if (length(of) == length(rows)) rows[of %in% e] else rows)
      }
    }
    front <- now
  }
  has <- logical(n)
  for (i in seq_along(latent)) if (nrow(layouts[[i]]) == n) {
    seen <- got[[latent[i]]][layouts[[i]]]
    has <- has | rowSums(matrix(seen, n)) > 0
  }
  sum(!has)
}

person_layout <- function(cm, plan, v) {
  x <- cm$values[[v]]
  e <- plan[[v]]$unit_elems
  if (!is.null(e)) return(e)
  if (length(dim(x)) == 2) matrix(seq_along(x), nrow(x)) else matrix(seq_along(x))
}

#' @rdname cond_fit_indices
#' @exportS3Method loo::loo
loo.jaba_cond_gibbs <- function(x, type = c("marginal", "conditional"), n_draws = 200, n_nodes = NULL, ...) {
  check_draws(x, "loo()")
  loo::loo(unit_draws(x, match.arg(type), n_draws, n_nodes)$loglik, ...)
}

#' @rdname cond_fit_indices
#' @exportS3Method loo::waic
waic.jaba_cond_gibbs <- function(x, type = c("marginal", "conditional"), n_draws = 200, n_nodes = NULL, ...) {
  check_draws(x, "waic()")
  loo::waic(unit_draws(x, match.arg(type), n_draws, n_nodes)$loglik, ...)
}

#' Compare models by their posterior draws
#'
#' `anova()` puts the [cond_fit_indices()] of several [cond_gibbs()] results for
#' the same data in one table. Smaller is better.
#'
#' `diff` is the `LOOIC` of the model minus the smallest one, and `SE_diff` the
#' standard error of that difference over the persons. A difference of less than
#' about two standard errors does not separate the models.
#'
#' @param object Draws from [cond_gibbs()].
#' @param ... More draws, of other models for the same data.
#' @param type,n_draws,n_nodes See [cond_fit_indices()].
#' @return A data frame of class `anova` with one row per model.
#' @examples
#' set.seed(1)
#' x <- rnorm(50)
#' y <- 0.8 * x + rnorm(50)
#' small <- jaba.graph::jaba_model({
#'   a ~ normal(0, 10)
#'   s ~ half_normal(5)
#'   y ~ normal(a, s, observed = TRUE)
#' })
#' large <- jaba.graph::jaba_model({
#'   a ~ normal(0, 10)
#'   b ~ normal(0, 10)
#'   s ~ half_normal(5)
#'   y ~ normal(a + b * x, s, observed = TRUE)
#' })
#' fit0 <- cond_gibbs(cond_model(small, list(y = y)), n_iter = 500, n_burn = 300)
#' fit1 <- cond_gibbs(cond_model(large, list(y = y, x = x)), n_iter = 500, n_burn = 300)
#' anova(fit0, fit1)
#' @export
anova.jaba_cond_gibbs <- function(object, ..., type = c("marginal", "conditional"), n_draws = 200, n_nodes = NULL) {
  type <- match.arg(type)
  fits <- list(object, ...)
  shown <- as.list(substitute(list(object, ...)))[-1]
  label <- vapply(seq_along(fits), \(i) {
    given <- names(shown)[i] %||% ""
    if (nzchar(given)) given else if (is.name(shown[[i]])) as.character(shown[[i]]) else sprintf("fit %d", i)
  }, "")
  if (length(fits) < 2) stop("jaba: anova() compares two or more models, for example anova(fit0, fit1)", call. = FALSE)
  for (i in seq_along(fits)) check_draws(fits[[i]], sprintf("anova(): `%s`", label[i]))
  for (i in seq_along(fits)[-1]) check_same_data(fits[[1]], fits[[i]], label[c(1, i)])
  each <- lapply(fits, cond_fit_indices, type = type, n_draws = n_draws, n_nodes = n_nodes)
  table <- do.call(rbind, lapply(each, \(x) as.data.frame(unclass(x)[c("DIC", "pD", "WAIC", "p_waic", "LOOIC", "SE_LOOIC")])))
  best <- which.min(table$LOOIC)
  if (length(best) == 1) {
    d <- lapply(each, \(x) attr(x, "looic") - attr(each[[best]], "looic"))
    table$diff <- vapply(d, sum, 1)
    table$SE_diff <- vapply(d, \(x) sqrt(length(x)) * stats::sd(x), 1)
  }
  rownames(table) <- make.unique(label)
  notes <- unique(unlist(lapply(seq_along(each), \(i) {
    n <- attr(each[[i]], "note")
    if (length(n) > 0) ifelse(grepl("^LOOIC is not", n), paste0(label[i], ": ", n), n)
  })))
  heading <- c(sprintf("Draws of cond_gibbs() for the same data, %s likelihood (smaller is better)", type), notes, "")
  structure(table, heading = heading, class = c("anova", "data.frame"))
}

#' @rdname jaba-methods
#' @export
nobs.jaba_cond_gibbs <- function(object, ...) {
  check_draws(object, "nobs()")
  cm <- object$cm
  latent <- intersect(unlist(cm$latent, use.names = FALSE), cm$est_vars)
  plan <- object$plan %||% cond_plan(cm)
  as.integer(unit_rows(cm, plan, latent, FALSE)$n - units_without_data(cm, plan, latent))
}
