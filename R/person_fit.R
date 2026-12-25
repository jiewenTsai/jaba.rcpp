# 反應時間的個人適配：每個人的標準化殘差平方和（Marianti et al., 2014）

#' Person fit of the response times
#'
#' For each person, `lt` is the sum over their rows of the squared standardized
#' residuals `(log time - mean)^2 / variance` (Marianti, Fox, Avetisyan,
#' Veldkamp and Tijmstra, 2014). Under the model it has a chi-square
#' distribution with `df` degrees of freedom, the number of observed rows.
#' Large values point to unusual timing: rapid guessing, knowing the items
#' before the test, running out of time, or a speed that changes.
#'
#' For draws of [cond_gibbs()] the statistic is computed for every draw, so the
#' result includes the uncertainty of all parameters. `lt` is the posterior
#' mean, `p_flag` the share of the draws with `lt` above the 95% quantile of the
#' chi-square distribution, and `flagged` says whether that share is at least
#' `flag`. The persons' speed must be monitored, which is the default.
#'
#' For a [cond_ecm()] fit the statistic is computed once, at the estimates and
#' the posterior means of the latent variables, and `p.value` is the upper tail of
#' the chi-square distribution. The speed comes from the same times, so this
#' test is conservative: about one degree of freedom too many.
#' [cond_preknowledge()] has a version that corrects for it.
#'
#' The variable `time` needs a normal distribution, or a lognormal one (the
#' residuals are then on the log scale).
#'
#' @param fit Draws from [cond_gibbs()] or a fit from [cond_ecm()].
#' @param time The observed variable with the (log) times.
#' @param person The index of the persons in the data. When the declaration of `time`
#'   reads `person_t` and not `person`, that one is used.
#' @param flag Share of draws from which on a person is flagged.
#' @param n_draws Number of draws to use, evenly spaced. All by default.
#' @return A data frame with one row per person: `unit`, `lt`, `df`, and `p_flag`
#'   and `flagged` for draws or `p.value` for a fit. For draws the attribute
#'   `share` is the share of flagged persons, and `share_mean` the share whose
#'   mean `lt` is above the 95% quantile.
#' @references
#' Fox, J.-P., and Marianti, S. (2017). Person-fit statistics for joint models
#' for accuracy and speed. *Journal of Educational Measurement*, 54, 243-262.
#' \doi{10.1111/jedm.12143}
#'
#' Marianti, S., Fox, J.-P., Avetisyan, M., Veldkamp, B. P., and Tijmstra, J.
#' (2014). Testing for aberrant behavior in response time modeling. *Journal of
#' Educational and Behavioral Statistics*, 39, 426-451.
#' \doi{10.3102/1076998614559412}
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:100, 8), item = rep(1:8, each = 100), N = 100, J = 8)
#' d$lt <- rnorm(800, 4 - rnorm(100, 0, 0.3)[d$person], 0.5)
#' m <- jaba.ir::jaba_model({
#'   lam ~ normal(0, 10, dim = J)
#'   s ~ half_t(3, 1, dim = J)
#'   v ~ half_t(3, 1)
#'   zeta ~ normal(0, v, dim = N) |> quadrature()
#'   lt ~ normal(lam[item] - zeta[person], s[item], observed = TRUE)
#' })
#' draws <- cond_gibbs(cond_model(m, d), n_iter = 300, n_burn = 200)
#' cond_person_fit(draws)
#' @export
cond_person_fit <- function(fit, time = "lt", person = "person", flag = 0.95, n_draws = Inf) {
  gibbs <- inherits(fit, "jaba_cond_gibbs")
  if (gibbs) check_draws(fit, "cond_person_fit()") else need_fit(fit, "cond_person_fit()")
  if (!is.numeric(flag) || length(flag) != 1 || !isTRUE(flag > 0 && flag <= 1)) {
    stop("jaba: `flag` must be one number between 0 and 1, for example 0.95", call. = FALSE)
  }
  cm <- fit$cm
  parts <- person_fit_parts(cm, time, person, "cond_person_fit()")
  statistic <- parts$statistic
  df <- parts$df
  if (!gibbs) {
    out <- data.frame(unit = parts$unit, lt = NA_real_, df = df)
    seen <- df > 0
    out$lt[seen] <- statistic(eap_values(fit))[seen]
    out$p.value <- stats::pchisq(out$lt, df, lower.tail = FALSE)
    return(as_cond_table(out, parts$title, "At the estimates and the posterior means of the persons"))
  }
  index <- draw_index(cm, colnames(fit$draws))
  check_monitored(cm, index, variables_read(cm, parts$decls))
  limit <- stats::qchisq(0.95, df)
  use <- spaced_draws(nrow(fit$draws), n_draws)
  total <- above <- numeric(length(df))
  for (i in use) {
    s <- statistic(values_from_draw(cm, fit, i, index))
    total <- total + s
    above <- above + (s > limit)
  }
  person_fit_table(parts, total, above, length(use), flag)
}

# 哪些列屬於誰，以及一組值的統計量
person_fit_parts <- function(cm, time, person, what) {
  ks <- normal_decls(cm, time, what, "time")
  rows <- lapply(ks, \(k) row_index(cm, k, person, "person"))
  unit <- rows[[1]]$unit
  code <- unlist(lapply(rows, `[[`, "code"))
  n <- length(unit)
  list(decls = ks, unit = unit, df = tabulate(code, n),
    title = sprintf("Person fit of `%s`: sum of squared standardized residuals by `%s`", time, rows[[1]]$name),
    statistic = function(values) sum_by(unlist(lapply(ks, \(k) normal_residual(cm, k, values)^2)), code, n))
}

# n 次抽樣的總和與超過界限的次數
person_fit_table <- function(parts, total, above, n, flag) {
  df <- parts$df
  limit <- stats::qchisq(0.95, df)
  seen <- df > 0
  out <- data.frame(unit = parts$unit, lt = ifelse(seen, total / n, NA_real_), df = df, p_flag = ifelse(seen, above / n, NA_real_))
  out$flagged <- out$p_flag >= flag
  share <- mean(out$flagged, na.rm = TRUE)
  share_mean <- mean((out$lt > limit)[seen])
  out <- as_cond_table(out, parts$title, sprintf("%d of %d persons flagged (%.1f%%), p_flag >= %g", sum(out$flagged, na.rm = TRUE), sum(seen),
    100 * share, flag))
  attr(out, "share") <- share
  attr(out, "share_mean") <- share_mean
  attr(out, "n_draws") <- n
  attr(out, "flag") <- flag
  out
}

# cond_continue()：前後兩段的表合起來
person_fit_pool <- function(a, b, title = attr(a, "title")) {
  n <- c(attr(a, "n_draws"), attr(b, "n_draws"))
  person_fit_table(list(unit = a$unit, df = a$df, title = title), a$lt * n[1] + b$lt * n[2], a$p_flag * n[1] + b$p_flag * n[2], sum(n),
    attr(a, "flag"))
}

need_fit <- function(fit, what) {
  if (!inherits(fit, "jaba_cond_ecm") || inherits(fit, "jaba_cond_cml")) {
    stop(sprintf("jaba: %s needs a cond_ecm() fit (not conditional ML) or the draws of cond_gibbs()", what), call. = FALSE)
  }
  invisible(fit)
}

# 觀測變數 y 的宣告編號
observed_decls <- function(cm, y, arg = "y") {
  if (!is.character(y) || length(y) != 1) stop(sprintf("jaba: `%s` must be the name of an observed variable", arg), call. = FALSE)
  target <- vapply(cm$ir$decls, `[[`, "", "target")
  observed <- vapply(cm$ir$decls, \(d) identical(d$type, "stoch"), TRUE) & !target %in% cm$est_vars
  ks <- which(observed & target == y)
  if (length(ks) == 0) {
    known <- unique(target[observed])
    stop(sprintf("jaba: `%s` is not an observed variable of the model.%s The observed variables are %s; set `%s`", y, did_you_mean(y, known),
      paste0("`", known, "`", collapse = ", "), arg), call. = FALSE)
  }
  ks
}

normal_decls <- function(cm, y, what, arg = "y") {
  ks <- observed_decls(cm, y, arg)
  for (k in ks) {
    fam <- cm$families[[k]]
    if (identical(fam$type, "gauss")) next
    dist <- cm$ir$decls[[k]]$dist
    stop(sprintf("jaba: %s needs normal or lognormal times, and `%s` is %s", what, y,
      if (identical(fam$type, "ald")) "asymmetric_laplace(), whose squared residuals have no chi-square distribution" else
        if (isTRUE(cm$ir$decls[[k]]$truncated) || startsWith(dist, "d_cens_")) "truncated or censored" else
          "from another distribution"), call. = FALSE)
  }
  ks
}

normal_residual <- function(cm, k, values) {
  fam <- cm$families[[k]]
  x <- decl_target(cm, k, values)
  if (isTRUE(fam$log_response)) x <- log(x)
  (x - eval_decl(cm, k, fam$eta, values)) / eval_decl(cm, k, fam$scale, values)
}

variables_read <- function(cm, ks) {
  intersect(cm$est_vars, unique(unlist(lapply(ks, \(k) all.vars(cm$ir$decls[[k]]$rhs)))))
}

# 潛在變數換成事後平均的估計值
eap_values <- function(fit) {
  values <- fit$values
  setup <- fit$setup
  if (is.null(setup$latent)) return(values)
  if (isTRUE(setup$has_discrete)) {
    stop(sprintf("jaba: this needs the persons' values, and `%s` is discrete. Use the draws of cond_gibbs()",
      fit$cm$latent$sum[1]), call. = FALSE)
  }
  eap <- as.matrix(fit$eap)
  if (is.null(setup$parts)) {
    values[[setup$latent]][] <- eap[, 1]
    return(values)
  }
  for (p in setup$parts) values[[p$var]][as.vector(p$unit_elems)] <- as.vector(eap[, p$cols])
  values
}

# 宣告 k 的每一列屬於索引 name 的哪一個：code 是編號，unit 是每個編號的名稱（沒有標籤時是整數）。
# 時間有自己的索引（person_t）時，用宣告真的讀到的那一個
row_index <- function(cm, k, name, arg) {
  if (!is.character(name) || length(name) != 1) stop(sprintf("jaba: `%s` must be the name of an index in the data", arg), call. = FALSE)
  d <- cm$ir$decls[[k]]
  data <- cm$source$data
  read <- all.vars(d$rhs)
  own <- paste0(name, "_t")
  found <- if (name %in% read) name else if (own %in% read) own else name
  if (!found %in% names(data)) {
    known <- index_names(cm)
    stop(sprintf("jaba: the data have no `%s`.%s The indexes of this model are %s; set `%s`", name, did_you_mean(name, known),
      paste0("`", known, "`", collapse = ", "), arg), call. = FALSE)
  }
  at <- cm$grid_cols[[k]]
  raw <- data[[found]]
  if (length(at) != 1 || length(raw) < max(at[[1]]) || !is.null(dim(raw))) {
    stop(sprintf("jaba: `%s` must have one value for each row of `%s`. Give the data in long format, one row per response", found, d$target),
      call. = FALSE)
  }
  axes <- index_axes(cm, found)
  if (length(axes) > 0) {
    v <- names(axes)[1]
    n <- (dim(cm$values[[v]]) %||% length(cm$values[[v]]))[axes[[1]]]
    labels <- if (length(cm$labels[[v]]) >= axes[[1]]) cm$labels[[v]][[axes[[1]]]]
    code <- get(found, envir = cm$input_env)[at[[1]]]
    return(list(name = found, code = as.integer(code), unit = if (length(labels) == n) as.character(labels) else seq_len(n)))
  }
  raw <- if (is.factor(raw)) as.character(raw)[at[[1]]] else raw[at[[1]]]
  if (anyNA(raw)) stop(sprintf("jaba: `%s` has missing values", found), call. = FALSE)
  unit <- sort(unique(raw))
  list(name = found, code = match(raw, unit), unit = unit)
}
