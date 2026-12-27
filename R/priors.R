# rt_model() 的先驗。每一項存成數字，prior_call() 換成模型裡的一個呼叫。

#' Priors of the response time models
#'
#' Sets the priors that [rt_model()] writes into the model. Every parameter has a
#' proper prior by default. The defaults are weak and do not look at the data.
#'
#' | argument | parameters of [rt_model()] | default |
#' |---|---|---|
#' | `a` | discrimination `a` | normal(1, 1), positive |
#' | `b` | difficulty `b` | normal(0, 3) |
#' | `lambda` | time intensity `lambda` | normal(0, 10) |
#' | `sigma` | residual variance `sigma2` of the log times (`sigma`, the scale, in a quantile model) | half-t(3, 1) on the square root |
#' | `rho` | cross-relations `rho` | normal(0, 1) |
#' | `beta` | regression coefficients `beta_theta_*`, `beta_zeta_*`, and `cc` (speed on ability) | normal(0, 1) |
#' | `speed` | (residual) variance `v` of speed, or its scale in a quantile model | half-t(3, 1) on the square root |
#'
#' A variance takes `c(df = , scale = )` for a half-t prior on its square root
#' (Gelman, 2006) or `c(shape = , scale = )` for an inverse-gamma prior on the
#' variance.
#'
#' `"flat"` for any argument gives a flat prior on that parameter, so
#' [cond_ecm()] with `prior = "map"` maximizes the likelihood in it. With flat
#' priors on the variances the posterior can be improper in small samples; use
#' them for ECM, not for [cond_gibbs()].
#'
#' **Small samples.** The density of a half-t prior goes to infinity at variance 0.
#' With few persons (below about 60 with 5 items) that differ little in speed, the
#' posterior mode of `v` can then be 0, and [cond_ecm()] ends with `converged = FALSE`. Two
#' ways out: [cond_gibbs()], whose posterior mean does not have this problem, or priors that are 0 at 0,
#' `rt_priors(speed = c(shape = 2, scale = 0.1), sigma = c(shape = 2, scale = 0.1))`.
#'
#' `rt_priors("julia")` gives the priors of ExtendedRtIrtModeling.jl: `b` has a
#' standard normal prior between -4 and 4, `lambda` positive and centred at the mean and standard
#' deviation of the log times (`lt_mean` and `lt_sd` of [cond_data()]), and
#' inverse-gamma(0.001, 0.001) variances.
#'
#' @param a,b,lambda `c(mean, sd)`, for `b` and `lambda` also `c(mean, sd, lower, upper)`,
#'   or `"flat"`. `a` is always positive.
#' @param sigma,speed `c(df = , scale = )`, `c(shape = , scale = )` or `"flat"`.
#' @param rho,beta The standard deviation of a normal prior with mean 0, or `"flat"`.
#' @return An object of class `jaba_rt_priors`; printing shows the prior of each
#'   parameter as it is written in the model.
#' @references Gelman, A. (2006). Prior distributions for variance parameters in
#'   hierarchical models. *Bayesian Analysis*, 1(3), 515-534.
#' @examples
#' rt_priors()
#' rt_priors(a = c(1, 0.3))                      # a tighter prior of the discriminations
#' rt_priors(beta = "flat", speed = "flat")      # priors on the items only
#' rt_priors("julia")
#' @export
rt_priors <- function(a = c(mean = 1, sd = 1), b = c(mean = 0, sd = 3), lambda = c(mean = 0, sd = 10),
                      sigma = c(df = 3, scale = 1), rho = c(sd = 1), beta = c(sd = 1), speed = c(df = 3, scale = 1)) {
  if (identical(a, "julia")) {
    p <- rt_priors(b = c(0, 1, -4, 4), sigma = c(shape = 0.001, scale = 0.001), speed = c(shape = 0.001, scale = 0.001))
    p$lambda <- list(family = "normal", mean = quote(lt_mean), sd = quote(lt_sd), lower = 0, upper = Inf)
    return(p)
  }
  p <- list(a = location_prior(a, "a", positive = TRUE), b = location_prior(b, "b"), lambda = location_prior(lambda, "lambda"),
    sigma = variance_prior(sigma, "sigma"), rho = coef_prior(rho, "rho"), beta = coef_prior(beta, "beta"),
    speed = variance_prior(speed, "speed"))
  structure(p, class = "jaba_rt_priors")
}

prior_numbers <- function(x, what, sets) {
  need <- paste(vapply(sets, \(s) sprintf("c(%s)", paste(s, collapse = ", ")), ""), collapse = " or ")
  bad <- function() stop(sprintf("jaba: rt_priors(%s = ) needs %s, or \"flat\"", what, need), call. = FALSE)
  if (!is.numeric(x) || anyNA(x)) bad()
  for (s in sets) {
    if (length(x) != length(s)) next
    if (is.null(names(x))) return(stats::setNames(as.numeric(x), s))
    if (setequal(names(x), s)) return(stats::setNames(as.numeric(x[s]), s))
  }
  bad()
}

location_prior <- function(x, what, positive = FALSE) {
  if (identical(x, "flat")) return(list(family = "flat", lower = if (positive) 0 else -Inf, upper = Inf))
  p <- prior_numbers(x, what, if (positive) list(c("mean", "sd")) else list(c("mean", "sd"), c("mean", "sd", "lower"), c("mean", "sd", "lower", "upper")))
  p <- c(p, c(lower = if (positive) 0 else -Inf, upper = Inf)[setdiff(c("lower", "upper"), names(p))])
  if (!is.finite(p[["sd"]]) || p[["sd"]] <= 0) stop(sprintf("jaba: rt_priors(%s = ): the sd must be positive", what), call. = FALSE)
  if (p[["lower"]] >= p[["upper"]]) stop(sprintf("jaba: rt_priors(%s = ): lower must be below upper", what), call. = FALSE)
  c(list(family = "normal"), as.list(p[c("mean", "sd", "lower", "upper")]))
}

coef_prior <- function(x, what) {
  if (identical(x, "flat")) return(list(family = "flat", lower = -Inf, upper = Inf))
  p <- prior_numbers(x, what, list("sd"))
  location_prior(c(0, p[["sd"]]), what)
}

variance_prior <- function(x, what) {
  if (identical(x, "flat")) return(list(family = "flat", lower = 0, upper = Inf))
  p <- prior_numbers(x, what, list(c("df", "scale"), c("shape", "scale")))
  if (any(p <= 0)) stop(sprintf("jaba: rt_priors(%s = ): %s must be positive", what, paste(names(p), collapse = " and ")), call. = FALSE)
  c(list(family = if ("df" %in% names(p)) "half_t_var" else "inv_gamma"), as.list(p))
}

# 模型裡的呼叫，例如 normal(1, 1, dim = J, lower = 0)
prior_call <- function(p, dim = NULL) {
  e <- switch(p$family,
    flat = if (identical(p$lower, 0)) quote(half_flat()) else quote(flat()),
    normal = call("normal", p$mean, p$sd),
    half_t_var = call("half_t_var", p$df, p$scale),
    inv_gamma = call("inv_gamma", p$shape, p$scale))
  if (!is.null(dim)) e$dim <- dim
  if (p$family == "normal") {
    if (is.finite(p$lower)) e$lower <- p$lower
    if (is.finite(p$upper)) e$upper <- p$upper
  }
  e
}

#' @rdname rt_priors
#' @param x Priors.
#' @param ... Not used.
#' @export
print.jaba_rt_priors <- function(x, ...) {
  what <- c(a = "a", b = "b", lambda = "lambda", sigma = "sigma2", rho = "rho", beta = "beta_*, cc", speed = "v")
  cat("Priors for rt_model():\n")
  cat(sprintf("  %-10s ~ %s\n", what[names(x)], vapply(x, \(p) deparse1(prior_call(p)), "")), sep = "")
  if (any(vapply(x, \(p) p$family == "half_t_var", TRUE))) cat("  half_t_var(df, scale): the square root of the variance is half-t\n")
  invisible(x)
}
