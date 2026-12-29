# 題目外洩的檢定（Sinharay, 2020）：速度與能力在外洩的題目上是不是比其他題目高。
# 不看參數名稱：速度的部分從時間的平均與標準差算，能力的部分直接對反應的對數機率求最大值。

#' Tests of item preknowledge
#'
#' Given a set of items that may have been known before the test, compares each
#' person's speed and ability on these items with those on the other items
#' (Sinharay, 2020). The item parameters are the estimates of [cond_ecm()], or
#' the posterior means of [cond_gibbs()].
#'
#' * `chi_pf`: person fit of the times. The sum of squared standardized
#'   residuals with the person's speed estimated from their times, chi-square
#'   with one degree of freedom less than the number of rows (`df`). It does not
#'   use the set of items.
#' * `Lambda_s`: the speed on the compromised items minus the speed on the other
#'   items, divided by its standard error. Large values mean faster on the
#'   compromised items.
#' * `L_s`: the signed root of the likelihood ratio of two abilities (one for each
#'   set of items) against one ability, estimated by maximum likelihood between -8
#'   and 8. Large values mean better on the compromised items.
#'
#' `Lambda_s` and `L_s` are compared with the upper tail of the standard normal
#' distribution, `chi_pf` with the upper tail of the chi-square distribution.
#'
#' The times need a normal or lognormal distribution in which a person's latent
#' variables move the mean of all items by the same amount, as in
#' `lam[item] - zeta[person]`. A model where ability has its own weight for each
#' item (`- rho[item] * theta[person]`) is refused. The responses may read one
#' latent variable of the persons; any response distribution works.
#'
#' @param fit A fit from [cond_ecm()] or draws from [cond_gibbs()].
#' @param compromised The compromised items: their labels, their numbers, or one
#'   `TRUE` or `FALSE` per item.
#' @param response,time The observed variables with the responses and the (log)
#'   times.
#' @param item,person The indexes in the data. When the declaration of the times
#'   reads `item_t` and `person_t`, these are used for it.
#' @return A data frame with one row per person: `unit`, `chi_pf`, `df`,
#'   `p_chi_pf`, `Lambda_s`, `p_Lambda_s`, `L_s` and `p_L_s`. A person without
#'   data on one of the two sets has `NA`.
#' @references
#' Sinharay, S. (2020). Detection of item preknowledge using response times.
#' *Applied Psychological Measurement*, 44, 376-392.
#' \doi{10.1177/0146621620909893}
#' @seealso [cond_person_fit()]
#' @examples
#' set.seed(1)
#' N <- 100
#' J <- 10
#' d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
#' d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - seq(-1, 1, length.out = J)[d$item]))
#' d$lt <- rnorm(N * J, 4 - rnorm(N, 0, 0.3)[d$person], 0.5)
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   lam ~ normal(0, 10, dim = J)
#'   s ~ half_t(3, 1, dim = J)
#'   v ~ half_t(3, 1)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   zeta ~ normal(0, v, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#'   lt ~ normal(lam[item] - zeta[person], s[item], observed = TRUE)
#' })
#' fit <- cond_ecm(cond_model(m, d))
#' cond_preknowledge(fit, compromised = 1:3)
#' @export
cond_preknowledge <- function(fit, compromised, response = "y", time = "lt", item = "item", person = "person") {
  what <- "cond_preknowledge()"
  gibbs <- inherits(fit, "jaba_cond_gibbs")
  if (gibbs) check_draws(fit, what) else need_fit(fit, what)
  if (missing(compromised)) stop("jaba: give the compromised items: cond_preknowledge(fit, compromised = c(1, 4))", call. = FALSE)
  cm <- fit$cm
  kt <- one_decl(normal_decls(cm, time, what, "time"), time)
  ky <- one_decl(observed_decls(cm, response, "response"), response)
  rt <- list(person = row_index(cm, kt, person, "person"), item = row_index(cm, kt, item, "item"))
  ry <- list(person = row_index(cm, ky, person, "person"), item = row_index(cm, ky, item, "item"))
  if (!identical(rt$person$unit, ry$person$unit)) {
    stop(sprintf("jaba: `%s` and `%s` do not have the same persons", response, time), call. = FALSE)
  }
  n <- length(ry$person$unit)
  set_t <- compromised_items(compromised, rt$item$unit)[rt$item$code]
  set_y <- compromised_items(compromised, ry$item$unit)[ry$item$code]
  latent <- union(person_variables(cm, ry$person$name), person_variables(cm, rt$person$name))
  values <- if (gibbs) {
    index <- draw_index(cm, colnames(fit$draws))
    check_monitored(cm, index, setdiff(variables_read(cm, c(kt, ky)), latent))
    values_from_draw(cm, draw_mean(fit), 1, index)
  } else fit$values

  s <- speed_parts(cm, kt, values, intersect(latent, variables_read(cm, kt)), rt$person$code, n)
  w <- s$weight
  sums <- function(x, rows) sum_by(x[rows], rt$person$code[rows], n)
  all_rows <- rep(TRUE, length(w))
  speed <- function(rows) sums(w * s$speed, rows) / sums(w, rows)
  chi <- sums(w * (s$speed - speed(all_rows)[rt$person$code])^2, all_rows)
  df <- tabulate(rt$person$code, n) - 1
  chi[df < 1] <- NA
  lambda <- (speed(set_t) - speed(!set_t)) / sqrt(1 / sums(w, set_t) + 1 / sums(w, !set_t))
  lambda[!is.finite(lambda)] <- NA

  l <- ability_ratio(cm, ky, values, intersect(latent, variables_read(cm, ky)), ry$person$code, set_y, n, response)
  out <- data.frame(unit = ry$person$unit, chi_pf = chi, df = pmax(df, 0), p_chi_pf = stats::pchisq(chi, pmax(df, 1), lower.tail = FALSE),
    Lambda_s = lambda, p_Lambda_s = stats::pnorm(lambda, lower.tail = FALSE), L_s = l, p_L_s = stats::pnorm(l, lower.tail = FALSE))
  as_cond_table(out, sprintf("Tests of item preknowledge (%d of %d items compromised)", sum(compromised_items(compromised, ry$item$unit)),
    length(ry$item$unit)))
}

one_decl <- function(ks, y) {
  if (length(ks) > 1) stop(sprintf("jaba: `%s` has several declarations. cond_preknowledge() needs one", y), call. = FALSE)
  ks
}

# 每題一個 TRUE／FALSE
compromised_items <- function(x, items) {
  J <- length(items)
  bad <- function(...) stop("jaba: `compromised` ", ..., call. = FALSE)
  if (is.factor(x)) x <- as.character(x)
  if (anyNA(x)) bad("has missing values")
  if (is.logical(x)) {
    if (length(x) != J) bad(sprintf("has %d values, and there are %d items", length(x), J))
    out <- x
  } else if (is.character(x)) {
    lost <- setdiff(x, as.character(items))
    if (length(lost) > 0) bad(sprintf("names `%s`, which is not an item.%s", lost[1], did_you_mean(lost[1], as.character(items))))
    out <- as.character(items) %in% x
  } else {
    if (!is.numeric(x) || any(x != round(x)) || any(x < 1 | x > J)) bad(sprintf("must be item numbers from 1 to %d, or item labels", J))
    out <- seq_len(J) %in% x
  }
  if (!any(out) || all(out)) bad("must hold some of the items, but not all")
  out
}

# 用索引 person 讀的估計變數：每個人的潛在變數
person_variables <- function(cm, person) names(index_axes(cm, person))

# 時間的平均裡屬於人的部分對每一題都要相同。回傳每一列的 (人的部分是 0 時的平均 - 對數時間) 與 1 / 變異數。
# speed 是速度加上誤差，符號使平均越低（越快）越大
speed_parts <- function(cm, k, values, latent, person, n) {
  fam <- cm$families[[k]]
  if (length(latent) == 0) {
    stop(sprintf("jaba: the mean of `%s` has no latent variable of the persons, so there is no speed to compare", cm$ir$decls[[k]]$target),
      call. = FALSE)
  }
  base <- values
  for (v in latent) base[[v]][] <- 0
  mu <- eval_decl(cm, k, fam$eta, base)
  sd <- eval_decl(cm, k, fam$scale, base)
  for (v in latent) {
    moved <- base
    moved[[v]][] <- 1 + cos(2.4 * seq_along(moved[[v]]))
    shift <- eval_decl(cm, k, fam$eta, moved) - mu
    middle <- sum_by(shift, person, n) / pmax(tabulate(person, n), 1)
    if (max(abs(shift - middle[person])) > 1e-8 * (1 + max(abs(shift)))) {
      stop(sprintf(paste0("jaba: `%s` moves the mean of `%s` by a different amount for each item, so there is no single speed per person. ",
        "cond_preknowledge() needs a model like %s ~ normal(lambda[item] - speed[person], ...)"), v, cm$ir$decls[[k]]$target,
        cm$ir$decls[[k]]$target), call. = FALSE)
    }
    if (max(abs(eval_decl(cm, k, fam$scale, moved) - sd)) > 1e-10) {
      stop(sprintf("jaba: the standard deviation of `%s` depends on `%s`. cond_preknowledge() needs one that does not", cm$ir$decls[[k]]$target, v),
        call. = FALSE)
    }
  }
  x <- decl_target(cm, k, values)
  if (isTRUE(fam$log_response)) x <- log(x)
  list(speed = mu - x, weight = 1 / sd^2)
}

# 兩組題目各一個能力對一個共同能力的帶號概似比
ability_ratio <- function(cm, k, values, latent, person, in_set, n, response) {
  if (length(latent) != 1 || length(values[[latent[1]]]) != n) {
    stop(sprintf("jaba: `%s` must read one latent variable with one value per person%s", response,
      if (length(latent) > 1) sprintf(", and it reads %s", paste0("`", latent, "`", collapse = " and ")) else ""), call. = FALSE)
  }
  loglik <- function(t, rows) {
    values[[latent]][] <- t
    sum_by(decl_loglik(cm, k, values)[rows], person[rows], n)
  }
  best <- lapply(list(all = rep(TRUE, length(in_set)), inside = in_set, outside = !in_set), \(rows) best_ability(\(t) loglik(t, rows), n))
  ratio <- 2 * (best$inside$value + best$outside$value - best$all$value)
  out <- sign(best$inside$at - best$outside$at) * sqrt(pmax(ratio, 0))
  empty <- tabulate(person[in_set], n) == 0 | tabulate(person[!in_set], n) == 0
  out[empty] <- NA
  out
}

# 每個人各自的最大值：先在格點上找最高的一格，再用黃金分割。所有人一起算
best_ability <- function(f, n, range = c(-8, 8), n_grid = 41, tol = 1e-8) {
  grid <- seq(range[1], range[2], length.out = n_grid)
  M <- matrix(vapply(grid, \(t) f(rep(t, n)), numeric(n)), n)
  at <- max.col(M, ties.method = "first")
  lo <- grid[pmax(at - 1, 1)]
  hi <- grid[pmin(at + 1, n_grid)]
  g <- (sqrt(5) - 1) / 2
  a <- hi - g * (hi - lo)
  b <- lo + g * (hi - lo)
  fa <- f(a)
  fb <- f(b)
  while (max(hi - lo) > tol) {
    up <- fa < fb
    lo <- ifelse(up, a, lo)
    hi <- ifelse(up, hi, b)
    na <- ifelse(up, b, hi - g * (hi - lo))
    nb <- ifelse(up, lo + g * (hi - lo), a)
    fna <- f(na)
    fnb <- f(nb)
    a <- na
    b <- nb
    fa <- fna
    fb <- fnb
  }
  mid <- (lo + hi) / 2
  # 極端分數的最大值在端點
  ends <- cbind(f(rep(range[1], n)), f(mid), f(rep(range[2], n)))
  best <- max.col(ends, ties.method = "first")
  list(at = cbind(range[1], mid, range[2])[cbind(seq_len(n), best)], value = ends[cbind(seq_len(n), best)])
}
