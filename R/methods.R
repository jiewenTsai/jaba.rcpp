# Standard methods of the result objects: coef(), vcov(), logLik(), nobs(), confint(), summary().
# The result of cond_ecm() is a jaba_cond_ecm, the result of cond_gibbs() is a jaba_cond_gibbs.
# Both are still lists, so code that takes values with $values or $draws is not affected

# ---- cond_ecm() ------------------------------------------------------------------

# The estimated elements: names, values, number of free parameters (counted as in cond_se())
ecm_elements <- function(fit) {
  blocks <- c(fit$plan[(fit$collapse$setup %||% fit$setup)$params], held_blocks(fit$cm))
  nm <- unlist(lapply(blocks, \(b) block_names(b, length(fit$values[[b$var]]))), use.names = FALSE)
  est <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  free <- free_space(blocks, fit$values)$free
  read <- if (identical(fit$prior, "ml")) unlist(lapply(blocks, \(b) likelihood_reads(fit$cm, fit$setup, b))) else TRUE
  # The laplace() vectors come after the parameters. They are already integrated out and are not free parameters
  u <- laplace_estimate(fit)
  list(names = c(nm, names(u)), estimate = c(stats::setNames(est, nm), u), n_free = sum(free & read))
}

# Which free parameters of a block the objective of prior = "ml" reads. The priors are not in the objective, so
# hyperparameters that appear only in priors and items without data do not count. The free parameters of a simplex and
# of a covariance matrix do not correspond to elements: when it is read, all of them count
likelihood_reads <- function(cm, setup, b) {
  n <- block_n_free(b)
  decl <- cm$ir$row_decl[var_reads(cm, b$var)$row]
  # Elements with a factor of 0 in front (q is 0 in q[item] * a[item] * theta[person]) are not read
  elem <- unique(unlist(lapply(intersect(unique(decl), setup$active_decls), \(k) used_elems(cm, k, b$var))))
  if (n != length(cm$values[[b$var]])) return(rep(length(elem) > 0, n))
  seq_len(n) %in% elem
}

# Which elements of variable v declaration k really uses. Only the expression and the data are looked at: what is
# multiplied by 0, divides 0, has power 0, or is on the side not chosen by ifelse() does not count as used.
# A flat stretch (pmax(s, 20)) counts as used, because another value would have an effect.
# This goes element by element, not row by row: one row of
# Q[it, 1] * A[it, 1] * t1[p] + Q[it, 2] * A[it, 2] * t2[p] can use just one element of A.
# off is carried along into the expression: this position is multiplied by 0. off has the shape of one value, one per
# row, or rows × slice length (A[it, 1:2])
# Classes of enumerate() (A[it, cls[p]] * Q[it, cls[p]]): each person can be in any class, so each class is looked at
# once and the results are combined
used_elems <- function(cm, k, v) {
  key <- paste("used", k, v)
  now <- list(values = cm$values, fixed = cm$fixed, latent = cm$latent, grid = cm$grid_cols[[k]])
  hit <- cm$memo[[key]]
  if (!is.null(hit) && identical(hit$now, now)) return(hit$out)
  out <- unique(as.integer(unlist(lapply(class_states(cm, k), \(state) used_in_state(cm, k, v, state)))))
  if (!is.null(cm$memo)) cm$memo[[key]] <- list(now = now, out = out)
  out
}

# Every combination of the class variables read by declaration k: list(variable = value). When one row reads several
# elements of the same variable (an attribute matrix), they need not be equal, and the variable is not listed
class_states <- function(cm, k, max_states = 100) {
  vars <- intersect(cm$latent$sum, unlist(lapply(decl_exprs(cm, k), all.vars)))
  vars <- Filter(\(w) {
    r <- var_reads(cm, w)
    !anyDuplicated(r$row[cm$ir$row_decl[r$row] == k])
  }, vars)
  levels <- lapply(stats::setNames(vars, vars), \(w) {
    def <- defining_decl(cm, w)
    if (cm$ir$decls[[def]]$dist == "dbern") return(0:1)
    K <- n_categories(cm, def)
    if (is.na(K)) integer() else seq_len(K)
  })
  levels <- levels[lengths(levels) > 0]
  if (length(levels) == 0 || prod(lengths(levels)) > max_states) return(list(list()))
  grid <- expand.grid(levels)
  lapply(seq_len(nrow(grid)), \(i) as.list(grid[i, , drop = FALSE]))
}

# state: the values of the class variables
used_in_state <- function(cm, k, v, state) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  reads <- var_reads(cm, v)
  reads <- reads[cm$ir$row_decl[reads$row] == k, ]
  row <- match(reads$row, which(cm$ir$row_decl == k))
  if (identical(d$target, v)) return(unique(reads$elem))
  numbered <- known <- cm$values
  numbered[[v]][] <- seq_along(numbered[[v]])
  # Elements that can change are NA: only the data and the fixed elements give a number
  for (w in cm$est_vars) known[[w]][free_mask(cm, w, length(known[[w]]))] <- state[[w]] %||% NA
  for (w in names(state)) numbered[[w]] <- known[[w]]
  unknown <- setdiff(cm$est_vars, names(state))
  cols <- cm$grid_cols[[k]] %||% as.list(as.data.frame(d$grid))
  # One number, one number per row, or rows × length. NULL when it gives none of these three. row = loop variable: a
  # slice that does not change with the row (g[1:2]) is also one stretch per row.
  # Computed as a whole column only when that equals computing row by row: user functions and max(g[i]) go row by row
  value <- function(e, values) {
    call <- matrix_index(e, d$index_names, d$index_names)
    x <- tryCatch(suppressWarnings(if (all(expr_call_heads(call) %in% row_funs)) {
      eval(call, cols, eval_env(cm, values))
    } else {
      eval_rows_vec(cm, k, e, values)
    }), error = function(e) NULL)
    if (is.matrix(x) && nrow(x) == n && ncol(x) > 1) return(unname(x))
    if (n == 1 && length(x) > 1) return(matrix(x, 1))
    if (length(x) %in% c(1, n)) as.vector(x)
  }
  matrix_like <- function(out, x) {
    dim(out) <- dim(x)
    if (length(out) > 0) out
  }
  each_row <- \(x) if (is.matrix(x)) rowSums(!x) == 0 else x
  both <- function(f, a, b) {
    if (is.matrix(a) && is.matrix(b) && ncol(a) != ncol(b)) f(each_row(a), each_row(b)) else f(a, b)
  }
  is_zero <- function(e) {
    x <- value(e, known)
    matrix_like(x %in% 0, x) %||% FALSE
  }
  # The value of the expression is 0 whatever the elements that are not fixed yet are
  zero <- function(e) {
    if (!is.call(e)) return(is_zero(e))
    a <- call_args(e)
    fn <- call_name(e)
    if (fn == "(") return(zero(a[[1]]))
    if (fn == "*" && length(a) == 2) return(both(`|`, zero(a[[1]]), zero(a[[2]])))
    if (fn == "/") return(zero(a[[1]]))
    if (fn %in% c("+", "-")) return(if (length(a) == 1) zero(a[[1]]) else both(`|`, both(`&`, zero(a[[1]]), zero(a[[2]])), is_zero(e)))
    if (fn == "inprod" && length(a) == 2) return(each_row(zero(call("*", a[[1]], a[[2]]))))
    if (fn == "sum" && length(a) == 1) return(each_row(zero(a[[1]])))
    is_zero(e)
  }
  on <- integer()
  walk <- function(e, off) {
    if (!reads_any(e, v)) return(invisible())
    a <- if (is.call(e)) call_args(e)
    fn <- call_name(e)
    if (is.name(e) || fn == "[" && identical(a[[1]], as.name(v))) {
      # Which element is used is known only when the data decide it. When the z in a[z[p]] is a class to be estimated, or the
      # whole vector is used without an index (f(beta)), everything that can be read counts
      sure <- if (is.name(e)) length(cm$values[[v]]) == 1 else !any(unlist(lapply(a[-1], all.vars)) %in% unknown)
      at <- if (sure) value(e, numbered)
      if (length(at) == 1) at <- rep(at, n)
      if (is.null(at) || anyNA(at)) {
        on <<- c(on, reads$elem[!rep_len(each_row(off), n)[row]])
      } else {
        if (is.matrix(off) && !identical(dim(off), dim(at))) off <- each_row(off)
        on <<- unique(c(on, at[!(if (is.matrix(off)) off else rep_len(off, length(at)))]))
      }
      for (x in a[-1]) walk(x, each_row(off))
      return(invisible())
    }
    if (fn == "*" && length(a) == 2) {
      walk(a[[1]], both(`|`, off, zero(a[[2]])))
      walk(a[[2]], both(`|`, off, zero(a[[1]])))
    } else if (fn == "/") {
      walk(a[[1]], off)
      walk(a[[2]], both(`|`, off, zero(a[[1]])))
    } else if (fn %in% c("^", "pow")) {
      walk(a[[1]], both(`|`, off, zero(a[[2]])))
      walk(a[[2]], off)
    } else if (fn == "ifelse" && length(a) == 3) {
      no <- is_zero(a[[1]])
      known_true <- matrix_like(!no & !is.na(value(a[[1]], known) %||% NA), no)
      walk(a[[1]], off)
      walk(a[[2]], both(`|`, off, no))
      walk(a[[3]], both(`|`, off, known_true))
    } else if (fn == "inprod" && length(a) == 2) {
      walk(call("*", a[[1]], a[[2]]), each_row(off))
    } else {
      # Functions computed elementwise keep the shape. Others (sum(), user functions) use the whole stretch together, and it
      # is left out only when the whole stretch is 0
      if (!fn %in% setdiff(std_ast_funs, c("[", ":", "c", "sum", "prod"))) off <- each_row(off)
      for (x in a) walk(x, off)
    }
  }
  for (e in decl_exprs(cm, k)) walk(e, FALSE)
  unique(on)
}

# The elements that stay at their starting values with prior = "ml" (when a whole variable is not read, only the name
# of the variable is given)
not_read <- function(fit) {
  if (!identical(fit$prior, "ml") || is.null(fit$setup$active_decls)) return(character())
  unlist(lapply(fit$plan[fit$setup$params], \(b) {
    off <- which(!likelihood_reads(fit$cm, fit$setup, b) & rep_len(b$free %||% TRUE, block_n_free(b)))
    if (length(off) == block_n_free(b)) b$var else if (length(off) > 0) block_names(b, length(fit$values[[b$var]]))[off]
  }), use.names = FALSE)
}

# The part of the objective that is the priors of the estimated variables. With prior = "ml" these declarations are not
# in the objective in the first place, and this returns 0
ecm_prior_part <- function(fit) {
  if (!identical(fit$prior, "map")) return(0)
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  other <- setup$other_decls
  targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
  on_par <- other[targets %in% cm$est_vars]
  sum(vapply(on_par, \(k) sum(decl_loglik(cm, k, fit$values)), numeric(1)))
}

#' Standard methods for fits and draws
#'
#' The usual accessors for the results of `fit(g, ecm())` and `fit(g, gibbs())`. The results are lists (`f$values`, `f$draws`).
#'
#' For `ecm()`:
#' * `coef()` gives the estimates as a named vector (`a[3]`), on the scale
#'   of the model. A vector marked `laplace()`, such as the weights of a
#'   smooth curve, comes last.
#' * `vcov()` and `confint()` use the observed information and the
#'   delta method. Elements held by `fix()` or ending on a bound are `NA`.
#' * `confint()` works on the free scale by default: the log of a positive
#'   parameter and the logit of a parameter between two limits (a probability,
#'   a correlation). The limits are transformed back, so they stay inside the
#'   allowed range. `scale = "natural"` gives estimate plus or minus z times se.
#' * `logLik()` gives the marginal log-likelihood at the estimate, with the
#'   latent variables of `quadrature()`, `enumerate()` or `laplace()` summed
#'   out, and `df` is the number of free parameters: the SD of a smooth curve
#'   counts, its weights do not. `AIC()` and `BIC()` use both.
#'   With `ecm("ml")` a parameter that the likelihood does not read (a
#'   hyperparameter of a prior, an item without data, a loading that is multiplied
#'   by 0 in every row) does not count.
#'   With `ecm("map")` the estimate is a posterior mode: the value is the
#'   log-likelihood there, without the priors of the estimated variables. It
#'   is below the maximum, so `AIC()` and `BIC()` are a little larger than
#'   with `ecm("ml")`, and with strong priors `df` overstates how flexible
#'   the model is.
#'   Values held by `fix(as_data = TRUE)` are data: `logLik()` includes the
#'   log density of their prior, and the parameters of that prior count.
#' * `nobs()` gives the number of units of the integrated variable (persons),
#'   or the number of observed rows when the model has none. Fixed values do
#'   not count.
#' * `summary()` gives a data frame with the columns `par`, `estimate`, `sd`,
#'   `lower`, `upper`, `z`, `p`: the estimates of `coef()`, the standard errors
#'   (`sd`), the intervals of `confint()` and the Wald test of 0 (`z`, `p`).
#'   `z` and `p` are empty when 0 is not inside the allowed range, for example
#'   for a variance. With `ecm("map")` the standard errors, `z` and `p` include
#'   the prior.
#'
#' The first five columns of `summary()`, `par`, `estimate`, `sd`, `lower` and
#' `upper`, are the same for `ecm()`, `gibbs()`, `variational()` and `nuts()`,
#' so the tables of two fits can be put next to each other:
#' `rbind(summary(f1)[1:5], summary(f2)[1:5])`.
#'
#' `anova()`, `AIC()` and `BIC()` of a fit are those of jaba.graph. Tests of parameter invariance (DIF) from one fit are in the
#' package strucchange, see [estfun.jaba_cond_ecm].
#'
#' For `gibbs()`:
#' * `summary()` gives a data frame with the columns `par`, `estimate`, `sd`,
#'   `lower`, `upper`, `median`, `ess`, `rhat`: the posterior mean (`estimate`),
#'   the posterior standard deviation, the quantile interval of `confint()` and
#'   the median of every monitored element, with the effective sample size
#'   `ess` and `rhat`. With one chain `rhat` is the
#'   split R-hat of that chain (first half against second half; Gelman et
#'   al., 2013): it detects a chain that is still drifting, not a chain stuck
#'   in one of several modes. With `chains` above 1 every chain is split in
#'   two and `rhat` compares all the halves, so chains that sit in different
#'   places show up; give each chain its own starting values (`init`) for
#'   that. `ess` uses the initial monotone sequence estimator of Geyer (1992),
#'   summed over the chains. Neither is rank-normalized. All of them are computed by the package posterior
#'   (`ess_basic()`, `rhat_basic()`).
#' * `coef()` gives the posterior means, `vcov()` the posterior covariance
#'   matrix, and `as.matrix()` the draws.
#'
#' @param object,x The result of `fit(g, ecm())` or `fit(g, gibbs())`.
#' @param method How to compute the covariance matrix. `"louis"`: the information of the marginal likelihood by Louis' formula;
#'   `"hessian"`: second differences of the objective; `"xpd"`: the cross-product of the persons' scores; `"sandwich"`: robust
#'   against a wrong model; `"auto"` picks a suitable one of the first two.
#' @param se `FALSE` skips the standard errors.
#' @param parm Variables (`"b"`), elements (`"b[2]"`) or positions; all by
#'   default.
#' @param level Confidence level; for `gibbs()` the share of the draws inside the interval.
#' @param scale `"free"` computes the interval on the log or logit scale of a
#'   parameter with limits; `"natural"` on the scale of the model.
#' @param pars Variables (`"a"`) or elements (`"a[3]"`) to report; all by default.
#' @param diagnostics `"classic"` gives `ess` and split `rhat`. `"rank"` gives
#'   the rank-normalized `ess_bulk`, `ess_tail` and `rhat` (Vehtari et al., 2021). An R-hat below 1.01 and at least
#'   400 effective draws are the usual limits.
#' @param ... Not used.
#' @return See above.
#' @references
#' Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., and
#' Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). CRC Press.
#'
#' Geyer, C. J. (1992). Practical Markov chain Monte Carlo. *Statistical
#' Science*, 7(4), 473-483. \doi{10.1214/ss/1177011137}
#'
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., and Bürkner,
#' P.-C. (2021). Rank-normalization, folding, and localization: An improved
#' R-hat for assessing convergence of MCMC. *Bayesian Analysis*, 16(2), 667-718.
#' @examples
#' library(jaba.graph)
#' set.seed(1)
#' Y <- matrix(rbinom(1000, 1, plogis(outer(rnorm(200), c(-1, -0.5, 0, 0.5, 1), "-"))), 200)
#' model <- jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' f <- fit(jaba_graph(model, jaba_data(Y)) |> integrate_out(theta), ecm("ml"))
#' coef(f)
#' logLik(f)
#' AIC(f)
#' summary(f)
#' @name jaba-methods
NULL

#' @rdname jaba-methods
#' @export
coef.jaba_cond_ecm <- function(object, ...) ecm_elements(object)$estimate

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_ecm <- function(object, method = c("auto", "louis", "hessian", "xpd", "sandwich"), ...) {
  in_new_words(cond_se(object, method = match.arg(method)))$vcov
}

#' @rdname jaba-methods
#' @export
logLik.jaba_cond_ecm <- function(object, ...) {
  why <- loglik_doubt(object)
  if (!is.null(why)) warning("jaba: ", why, call. = FALSE)
  val <- utils::tail(object$objective, 1) - ecm_prior_part(object)
  df <- ecm_elements(object)$n_free
  structure(val, df = df, nobs = stats::nobs(object), class = "logLik")
}

# The reason why the log-likelihood cannot be used or is not accurate. NULL when there is none
loglik_doubt <- function(fit) {
  gap <- fit$grid_gap %||% 0
  if (isTRUE(abs(gap) > 0.1)) return(sprintf("the log-likelihood is not accurate: it moves by %.2g on a finer grid", gap))
  if (!isTRUE(fit$converged)) "the ECM fit did not converge, so logLik() is not at a maximum"
}

#' @rdname jaba-methods
#' @export
nobs.jaba_cond_ecm <- function(object, ...) {
  # Persons without any data contribute nothing to the likelihood and are not counted
  latent <- unlist(object$cm$latent, use.names = FALSE)
  empty <- units_without_data(object$cm, object$plan %||% cond_plan(object$cm), intersect(latent, object$cm$est_vars))
  # With bifactor, one row of the weights is one group of one person; the unit is still the person
  if (!is.null(object$setup$bifactor)) return(as.integer(object$setup$bifactor$n_person - empty))
  # Data rows that belong to no person each count as one unit; without integrated variables these are all rows (same as
  # nobs() of cond_gibbs()).
  # Missing rows were already removed when the model was built
  cm <- object$cm
  alone <- if (is.null(object$weights)) cm$ir$decls else cm$ir$decls[object$setup$other_decls]
  rows <- sum(vapply(alone, \(d) if (identical(d$type, "stoch") && !d$target %in% c(cm$est_vars, cm$held_data)) as.numeric(d$n_rows) else 0, numeric(1)))
  as.integer(rows + if (is.null(object$weights)) 0 else nrow(object$weights) - empty)
}

#' @rdname jaba-methods
#' @export
confint.jaba_cond_ecm <- function(object, parm = NULL, level = 0.95, scale = c("free", "natural"), method = "auto", ...) {
  scale <- match.arg(scale)
  check_level(level)
  se <- in_new_words(cond_se(object, method = method))
  limits <- element_limits(object)
  if (scale == "natural") limits[] <- rep(c(-Inf, Inf), each = nrow(limits))
  out <- wald_interval(se$estimate, se$se_vector, limits, level)
  dimnames(out) <- list(names(se$estimate), sprintf("%g %%", 100 * c(0.5 - level / 2, 0.5 + level / 2)))
  out[chosen_elements(parm, rownames(out)), , drop = FALSE]
}

#' @rdname jaba-methods
#' @export
summary.jaba_cond_ecm <- function(object, pars = NULL, se = TRUE, level = 0.95, method = "auto", ...) {
  check_level(level)
  est <- ecm_elements(object)$estimate
  # The first five columns are the same in every engine: par, estimate, sd, lower, upper
  out <- data.frame(par = names(est), estimate = unname(est), sd = NA_real_, lower = NA_real_, upper = NA_real_, z = NA_real_,
    p = NA_real_)
  keep <- chosen_elements(pars, out$par)
  if (isTRUE(se)) {
    s <- in_new_words(cond_se(object, method = method))
    limits <- element_limits(object)
    out$sd <- unname(s$se_vector)
    # Parameters whose range does not have 0 in its interior (variances, positive slopes) have no Wald test of "equal to 0"
    inside <- limits[, 1] < 0 & limits[, 2] > 0
    out$z <- ifelse(inside, out$estimate / out$sd, NA_real_)
    out$p <- 2 * stats::pnorm(-abs(out$z))
    out[c("lower", "upper")] <- wald_interval(out$estimate, out$sd, limits, level)
  }
  map <- identical(object$prior, "map")
  out <- as_cond_table(out[keep, ], title = sprintf("%s%s", if (map) "Posterior mode" else "Maximum likelihood",
    if (isTRUE(se)) sprintf(", %g%% intervals", 100 * level) else ""),
    note = if (map && isTRUE(se)) "The standard errors, z and p include the priors.")
  rownames(out) <- NULL
  attr(out, "prior") <- object$prior
  attr(out, "converged") <- object$converged
  out
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1 || !isTRUE(level > 0 && level < 1)) {
    stop("jaba: `level` must be one number between 0 and 1, for example 0.95", call. = FALSE)
  }
}

# The range of each element (elements × lower and upper bound); the interval is computed on its log or logit scale.
# Of a covariance matrix only the diagonal is positive; probabilities lie between 0 and 1
element_limits <- function(fit) {
  if (inherits(fit, "jaba_cond_cml")) stop("jaba: this needs an ecm() fit (not conditional ML)", call. = FALSE)
  limits <- do.call(rbind, lapply(c(fit$plan[fit$setup$params], held_blocks(fit$cm)), \(b) {
    n <- length(fit$values[[b$var]])
    if (b$update == "dirichlet") return(cbind(rep(0, n), rep(1, n)))
    if (b$update %in% c("wishart", "invwishart")) return(cbind(ifelse(as.vector(diag(b$dim)) == 1, 0, -Inf), rep(Inf, n)))
    s <- b$support %||% c(-Inf, Inf)
    unname(cbind(rep_len(sup_side(s, 1), n), rep_len(sup_side(s, 2), n)))
  }))
  # The laplace() vectors come last and have no range
  n_u <- length(laplace_estimate(fit))
  rbind(limits, matrix(rep(c(-Inf, Inf), each = n_u), n_u, 2))
}

# Wald interval: for bounded parameters computed on the log or logit scale and transformed back
wald_interval <- function(x, se, limits, level = 0.95) {
  z <- stats::qnorm(0.5 + level / 2)
  lo <- limits[, 1]
  hi <- limits[, 2]
  side <- function(sign) {
    out <- x + sign * z * se
    k <- which(is.finite(lo) & !is.finite(hi))
    out[k] <- lo[k] + (x - lo)[k] * exp(sign * z * (se / (x - lo))[k])
    k <- which(!is.finite(lo) & is.finite(hi))
    out[k] <- hi[k] - (hi - x)[k] * exp(-sign * z * (se / (hi - x))[k])
    k <- which(is.finite(lo) & is.finite(hi))
    w <- hi - lo
    out[k] <- (lo + w * stats::plogis(stats::qlogis((x - lo) / w) + sign * z * se * w / ((x - lo) * (hi - x))))[k]
    out
  }
  unname(cbind(side(-1), side(1)))
}

# The variable that the name of an element or coordinate belongs to: b[2], alr(b)[1] and chol(b)[1] are all b
coordinate_vars <- function(names) sub("^(alr|chol)\\((.*)\\)$", "\\2", sub("\\[.*$", "", names))

# Positions in names of the elements named by the user, in the order of the user: variable names (all elements), element
# names or positions. For confint(), summary() and plot()
chosen_elements <- function(pars, names) {
  if (is.null(pars)) return(seq_along(names))
  if (length(pars) == 0) stop("jaba: `pars` is empty. Leave it out for all parameters, or give names, for example \"b\"", call. = FALSE)
  if (is.numeric(pars)) {
    if (anyNA(pars) || any(pars != round(pars)) || any(abs(pars) > length(names)) || any(pars == 0)) {
      stop(sprintf("jaba: positions must be whole numbers from 1 to %d", length(names)), call. = FALSE)
    }
    return(seq_along(names)[pars])
  }
  if (!is.character(pars)) stop("jaba: give the names of the parameters, for example \"b\" or \"b[2]\"", call. = FALSE)
  vars <- coordinate_vars(names)
  unique(unlist(lapply(pars, \(x) {
    at <- which(names == x)
    if (length(at) == 0) at <- which(vars == x)
    if (length(at) == 0) {
      stop(sprintf("jaba: no parameter is called `%s`.%s The variables are %s", x, did_you_mean(x, c(unique(vars), names)),
        paste(unique(vars), collapse = ", ")), call. = FALSE)
    }
    at
  })))
}

# ---- cond_gibbs() ----------------------------------------------------------------

#' @rdname jaba-methods
#' @export
summary.jaba_cond_gibbs <- function(object, pars = NULL, level = 0.95, diagnostics = c("classic", "rank"), ...) {
  if ("probs" %in% ...names()) {
    stop("jaba: summary() has no `probs` any more. Write `level = 0.9` for the 90% interval (columns lower, upper); the median ",
      "is always there. Other quantiles: apply(as.matrix(fit), 2, quantile, probs = )", call. = FALSE)
  }
  check_level(level)
  diagnostics <- match.arg(diagnostics)
  d <- object$draws
  if (!is.null(d) && !is.null(pars)) d <- d[, chosen_elements(pars, colnames(d)), drop = FALSE]
  if (is.null(d)) d <- matrix(numeric(), 0L, 0L)
  # The first five columns are the same in every engine: par, estimate, sd, lower, upper
  if (ncol(d) == 0L) {
    out <- data.frame(par = character(), estimate = numeric(), sd = numeric(), lower = numeric(), upper = numeric(),
      median = numeric(), ess = numeric(), rhat = numeric())
  } else {
    q <- apply(d, 2L, stats::quantile, probs = c((1 - level) / 2, (1 + level) / 2, 0.5), names = FALSE, na.rm = TRUE)
    diag <- draws_diagnostics(d, object$chain, diagnostics)[-1L]
    out <- data.frame(par = colnames(d), estimate = colMeans(d), sd = apply(d, 2L, stats::sd), lower = q[1L, ], upper = q[2L, ],
      median = q[3L, ], diag, row.names = NULL, check.names = FALSE)
  }
  out <- as_cond_table(out, title = sprintf("Posterior mean, %g%% intervals", 100 * level))
  attr(out, "n_draws") <- nrow(d)
  attr(out, "n_chains") <- object$n_chains %||% 1L
  out
}

#' @rdname jaba-methods
#' @export
coef.jaba_cond_gibbs <- function(object, ...) colMeans(object$draws)

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_gibbs <- function(object, ...) stats::cov(object$draws)

#' @rdname jaba-methods
#' @export
confint.jaba_cond_gibbs <- function(object, parm = NULL, level = 0.95, ...) {
  # The intervals of draws are quantiles, not a normal approximation
  check_level(level)
  d <- object$draws[, chosen_elements(parm, colnames(object$draws)), drop = FALSE]
  a <- (1 - level) / 2
  out <- t(apply(d, 2, stats::quantile, probs = c(a, 1 - a), names = FALSE, na.rm = TRUE))
  dimnames(out) <- list(colnames(d), sprintf("%.1f %%", 100 * c(a, 1 - a)))
  out
}

#' @rdname jaba-methods
#' @export
as.matrix.jaba_cond_gibbs <- function(x, ...) x$draws

#' @rdname jaba-methods
#' @export
print.jaba_cond_gibbs <- function(x, ...) {
  d <- x$draws
  n_chains <- x$n_chains %||% 1L
  cat(sprintf("jaba Gibbs draws: %d kept draws of %d monitored elements, %d chain%s%s\n", nrow(d), ncol(d), n_chains,
    if (n_chains > 1L) "s" else "", if (!is.null(x$moves)) " (theta summed out)" else ""))
  acc <- x$accept
  acc <- acc[is.finite(acc)]
  if (length(acc) > 0L) {
    cat(sprintf("MH acceptance: %s\n", paste(sprintf("%s %.2f", names(acc) %||% "all", acc), collapse = ", ")))
  }
  if (ncol(d) > 0L && nrow(d) >= 4L) {
    s <- summary(x)
    print(s, n = 20L)
    low <- sum(s$ess < 100, na.rm = TRUE)
    drift <- sum(s$rhat > 1.05, na.rm = TRUE)
    if (low > 0L) cat(sprintf("note: elements with fewer than 100 effective draws: %d; run more iterations\n", low))
    if (drift > 0L) {
      cat(sprintf("note: elements with split R-hat above 1.05 (%s): %d; run longer\n",
        if (n_chains > 1L) "the chains or their halves differ" else "the two halves of the chain differ", drift))
    }
  }
  if (!is.null(x$alignment) && (x$alignment$n_swapped_draws %||% 0L) > 0L) {
    cat(sprintf("alignment: %s\n", x$alignment$summary))
  }
  print_held(x$cm)
  invisible(x)
}
