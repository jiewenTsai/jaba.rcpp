# 反應與作答時間的內建模型：寫成 jaba.graph 的程式碼，使用者看得到、也可以改。

#' Ready-made models of responses and response times
#'
#' Writes one of five models in the model language and returns it. The result is
#' an ordinary [jaba.graph::jaba_model()]: print it, copy it, change it, and pass it
#' to [cond_model()] with data from [cond_data()].
#'
#' The response model is a 2PL (or 1PL) for every model: the logit of a correct
#' response is `a[item] * (theta[person] - b[item])`. `theta` is ability, with
#' residual variance 1. `zeta` is speed, and the log time has mean `lambda[item] -
#' zeta[person]`.
#'
#' | `model` | what it adds |
#' |---|---|
#' | `"irt"` | responses only; ability may depend on covariates |
#' | `"null"` | log-normal times; speed and ability are correlated (van der Linden, 2007) |
#' | `"latreg"` | as `"null"`, and both depend on covariates |
#' | `"latent"` | speed is regressed on ability and the covariates |
#' | `"cross"` | speed and ability are independent, and ability enters the time of each item with its own weight `rho[item]` |
#'
#' For `"null"` and `"latreg"` the speed of a person is `cc` times the ability
#' residual plus a residual with variance `v`. So the variance of speed is `cc^2 +
#' v`, and its correlation with ability is `cc / sqrt(cc^2 + v)`. These formulas are
#' kept in `attr(model, "derived")`, and [cond_derived()] computes them. With `speed_var = "fixed"` the variance of
#' speed is 1 and `cc` is the correlation.
#'
#' @section Quantile models:
#' With `quantile = 0.25` the model describes the 0.25 quantile in place of the
#' mean, with an asymmetric Laplace working likelihood: of the log times
#' (`"cross"`) or of speed (`"latent"`). Use [cond_gibbs()] for these models, with
#' the default `collapse = FALSE`. [cond_ecm()] runs `"cross"` on a dense grid and
#' warns; it stops for `"latent"`, because speed has no normal distribution there.
#' `quantile = "q"` writes the name
#' `q`, to be given in the data; [cond_fit_set()] then fits several quantiles, for
#' example `cond_fit_set(rt_model("cross", quantile = "q"), d, over = list(q =
#' c(0.25, 0.5, 0.75)))`. The working likelihood finds the quantile. Its standard
#' errors, AIC and BIC are not those of a model for the whole distribution.
#'
#' @section Changing a model:
#' Copy the printed model into [jaba.graph::jaba_model()] and change a line. For log times
#' with heavier tails than a normal distribution write `lt ~ student_t(5,
#' lambda[item_t] - zeta[person_t], sqrt(sigma2[item_t]), observed = TRUE)`;
#' `shash()` in the same place is for skewed times.
#'
#' The scripts in `system.file("examples", package = "jaba.rcpp")` fit published models with
#' response times: testlets, two abilities, conditional dependence, the model of the
#' package LNIRT, speed that changes during the test, and item preknowledge.
#'
#' @section Intercepts:
#' `intercept = TRUE` adds `beta_theta_0` and `beta_zeta_0`. The items already set
#' the location of ability and speed, so only the priors tell the two apart. Do
#' not use it with `prior = "ml"`. It is better to centre the covariates.
#'
#' @param model The model, see the table.
#' @param item `"2pl"`, or `"1pl"` for a common discrimination of 1.
#' @param speed_var `"free"` or `"fixed"`: the variance of speed (`"null"`,
#'   `"latreg"` and `"cross"`).
#' @param quantile `NULL` for the mean, a number between 0 and 1, or the name of
#'   an entry of the data.
#' @param cov Names of the covariates in the data (`"irt"`, `"latreg"`,
#'   `"latent"`). Each gets its own coefficient, `beta_theta_x` for ability and
#'   `beta_zeta_x` for speed.
#' @param intercept `TRUE` adds an intercept to the latent regressions.
#' @param priors Priors from [rt_priors()].
#' @return A `jaba_dsl` object, with the attribute `derived`: a named list of
#'   formulas in the parameters.
#' @references van der Linden, W. J. (2007). A hierarchical framework for
#'   modeling speed and accuracy on test items. *Psychometrika*, 72(3), 287-308.
#' @examples
#' m <- rt_model("cross")
#' m
#' design <- rt_design(N = 200, J = 5)
#' set.seed(1)
#' d <- cond_simulate(m, design, at = list(a = 1, b = c(-1, -0.5, 0, 0.5, 1), lambda = 3, sigma2 = 0.3,
#'   rho = c(-0.2, 0, 0.1, 0.2, 0.3), v = 0.3))
#' fit <- cond_ecm(cond_model(m, d))
#' as.data.frame(summary(fit), wide = TRUE)      # one row per item
#' head(cond_scores(fit), 3)                     # ability and speed of the persons
#' # does ability have its own effect on the times of some items?
#' anova(cond_ecm(cond_model(rt_model("null"), d)), fit)
#'
#' rt_model("latreg", cov = "x1", speed_var = "fixed", priors = rt_priors(beta = "flat"))
#' @export
rt_model <- function(model = c("cross", "irt", "null", "latreg", "latent"), item = c("2pl", "1pl"),
                     speed_var = c("free", "fixed"), quantile = NULL, cov = NULL, intercept = FALSE, priors = rt_priors()) {
  model <- match.arg(model)
  item <- match.arg(item)
  speed_var <- match.arg(speed_var)
  if (!inherits(priors, "jaba_rt_priors")) stop("jaba: `priors` must come from rt_priors()", call. = FALSE)
  refuse <- function(...) stop(sprintf("jaba: rt_model(\"%s\"): ", model), sprintf(...), call. = FALSE)
  uses <- \(...) model %in% c(...)
  times <- !uses("irt")
  fixed <- speed_var == "fixed"
  if (fixed && uses("irt")) refuse("this model has no speed; leave out speed_var")
  if (fixed && uses("latent")) refuse("speed_var = \"fixed\" is available for \"null\", \"latreg\" and \"cross\"")
  if (!is.null(quantile)) {
    if (!uses("cross", "latent")) refuse("quantile = is available for \"cross\" (log times) and \"latent\" (speed)")
    ok <- length(quantile) == 1 && ((is.numeric(quantile) && isTRUE(quantile > 0 && quantile < 1)) ||
      (is.character(quantile) && identical(quantile, make.names(quantile))))
    if (!ok) refuse("quantile = must be one number between 0 and 1, or a name; for several quantiles write quantile = \"q\" and use cond_fit_set(over = list(q = ...))")
    if (is.character(quantile)) quantile <- as.name(quantile)
  }
  if (!is.null(cov) && !is.character(cov)) refuse("cov = takes the names of covariates in the data, not their values")
  if (uses("null", "cross") && (length(cov) > 0 || isTRUE(intercept))) refuse("this model has no covariates; use \"latreg\" or \"latent\"")
  if (uses("latreg") && length(cov) == 0) refuse("cov = is needed; without covariates this is rt_model(\"null\")")
  taken <- c("a", "b", "lambda", "sigma", "sigma2", "rho", "cc", "v", "theta", "zeta", "y", "lt", "person", "item", "person_t",
    "item_t", "N", "J", "X", if (is.name(quantile)) as.character(quantile))
  odd <- cov[cov %in% taken | cov != make.names(cov) | duplicated(cov)]
  if (length(odd) > 0) refuse("the covariate name `%s` cannot be used; rename it in the data", odd[1])

  J <- quote(J)
  N <- quote(N)
  # 潛在迴歸：beta_theta_x1 * x1 + beta_theta_x2 * x2，沒有共變數時是 NULL
  slopes <- \(who) sprintf("beta_%s_%s", who, c(if (isTRUE(intercept)) "0", cov))
  regression <- function(who) {
    terms <- c(if (isTRUE(intercept)) list(as.name(sprintf("beta_%s_0", who))),
      lapply(cov, \(x) call("*", as.name(sprintf("beta_%s_%s", who, x)), as.name(x))))
    sum_terms(terms)
  }
  has_reg <- length(cov) > 0 || isTRUE(intercept)
  on_theta <- if (has_reg && uses("irt", "latreg")) regression("theta")
  on_zeta <- if (has_reg && uses("latreg", "latent")) regression("zeta")
  coefs <- c(if (!is.null(on_theta)) slopes("theta"), if (!is.null(on_zeta)) slopes("zeta"))
  declare <- \(name, prior, dim = NULL) call("~", as.name(name), prior_call(prior, dim))

  quantile_times <- uses("cross") && !is.null(quantile)
  spread <- if (quantile_times) "sigma" else "sigma2"
  st <- c(
    if (item == "2pl") declare("a", priors$a, J),
    declare("b", priors$b, J),
    if (times) declare("lambda", priors$lambda, J),
    if (times) declare(spread, priors$sigma, J),
    if (uses("cross")) declare("rho", priors$rho, J),
    lapply(coefs, declare, prior = priors$beta),
    if (uses("null", "latreg", "latent")) if (fixed) quote(cc ~ uniform(-1, 1)) else declare("cc", priors$beta),
    if (times && !fixed) declare("v", priors$speed),
    bquote(theta ~ quadrature(normal(.(on_theta %||% 0), 1, dim = N)))
  )
  if (times) {
    # latreg：ability 的殘差 theta - (迴歸) 進入速度
    ability <- if (uses("latreg")) call("(", call("-", quote(theta), if (is_sum(on_theta)) call("(", on_theta) else on_theta)) else quote(theta)
    mean <- if (uses("cross")) 0 else sum_terms(c(if (!is.null(on_zeta)) list(on_zeta), list(call("*", quote(cc), ability))))
    speed <- if (uses("latent") && !is.null(quantile)) bquote(asymmetric_laplace(.(mean), v, .(quantile), dim = N)) else {
      bquote(normal(.(mean), .(if (!fixed) quote(sqrt(v)) else if (uses("cross")) 1 else quote(sqrt(1 - cc^2))), dim = N))
    }
    st <- c(st, bquote(zeta ~ quadrature(.(speed))))
  }
  eta <- if (item == "2pl") quote(a[item] * (theta[person] - b[item])) else quote(theta[person] - b[item])
  st <- c(st, bquote(y ~ bernoulli(logit = .(eta), observed = TRUE)))
  if (times) {
    mean <- if (uses("cross")) quote(lambda[item_t] - zeta[person_t] - rho[item_t] * theta[person_t]) else quote(lambda[item_t] - zeta[person_t])
    st <- c(st, if (quantile_times) bquote(lt ~ asymmetric_laplace(.(mean), sigma[item_t], .(quantile), observed = TRUE)) else
      bquote(lt ~ normal(.(mean), sqrt(sigma2[item_t]), observed = TRUE)))
  }
  out <- eval(bquote(jaba.graph::jaba_model(.(as.call(c(as.name("{"), Filter(Negate(is.null), st)))))))
  out$env <- globalenv()
  attr(out, "derived") <- if (uses("null", "latreg") && !fixed) {
    list(var_speed = quote(cc^2 + v), cor_ability_speed = quote(cc / sqrt(cc^2 + v)))
  } else if (uses("null", "latreg")) list(cor_ability_speed = quote(cc)) else list()
  attr(out, "rt_model") <- model
  attr(out, "derived_limits") <- list(var_speed = c(0, Inf), cor_ability_speed = c(-1, 1))[names(attr(out, "derived"))]
  out
}

is_sum <- function(e) is.call(e) && identical(e[[1]], as.name("+"))
sum_terms <- function(terms) if (length(terms) == 0) NULL else Reduce(\(x, y) call("+", x, y), terms)


#' Design of a test for cond_simulate()
#'
#' The index vectors of a test in which every person answers every item, for the
#' models of [rt_model()] and for your own models. [cond_simulate()] adds the
#' responses and times. `rt_priors("julia")` also reads the mean and the standard
#' deviation of the log times: write them into the design, `d$lt_mean <- 3` and
#' `d$lt_sd <- 0.5`.
#'
#' @param N,J Number of persons and items.
#' @param cov Covariates: a number (standard normal covariates `x1`, `x2`, ... are
#'   drawn), or a matrix with one row per person and column names.
#' @return A `jaba_cond_data` list as from [cond_data()], without `y` and `lt`.
#' @examples
#' set.seed(1)
#' rt_design(N = 100, J = 4, cov = 2)
#' @export
rt_design <- function(N, J, cov = NULL) {
  N <- check_whole(N, "N", 1)
  J <- check_whole(J, "J", 1)
  if (is.numeric(cov) && is.null(dim(cov)) && length(cov) == 1) {
    cov <- if (cov > 0) matrix(stats::rnorm(N * cov), N, dimnames = list(NULL, sprintf("x%d", seq_len(cov))))
  }
  X <- check_cov(read_block(cov, NULL, "cov"))
  if (!is.null(X) && nrow(X) != N) stop(sprintf("jaba: `cov` has %d rows, and N is %d", nrow(X), N), call. = FALSE)
  zero <- matrix(0, N, J)
  d <- as_cond_data(zero, zero, X, seq_len(N), item_labels(J))
  d[c("y", "lt", "lt_mean", "lt_sd")] <- NULL
  d
}
